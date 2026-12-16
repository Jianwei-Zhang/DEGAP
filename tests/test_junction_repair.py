from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace
import json
import random
import shutil
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"bin"))
from ExtensionFamilies import AttemptResult, Connection, Family, FamilySearch, Version
from FamilyOverlap import MummerOverlap, joined_sequence, parse_coords, read_sequence as read_sequence_for_test
from JunctionRepair import (BoundaryVerifier, POLICY, load_plan, normalize_edit, operations,
                            original_edits, query_boundary, read_support, consensus_proposals,
                            unique_context_cut)


class JunctionLogicTests(unittest.TestCase):
    def test_cs_boundary_projection_and_inverted_edits(self):
        r = {"qs":0,"ts":10,"ops":list(operations("=AC*gt=AA+CC=GG-TT=CA"))}
        self.assertEqual(query_boundary(r, 0), 10)
        self.assertEqual(query_boundary(r, 2), 12)
        self.assertEqual(original_edits(r), [
            {"start0":2,"end0":3,"original":"T","proposed":"G"},
            {"start0":5,"end0":7,"original":"CC","proposed":""},
            {"start0":9,"end0":9,"original":"","proposed":"TT"}])
        with self.assertRaises(ValueError):list(operations("=AC~gt20ag"))

    def test_indels_left_normalize(self):
        self.assertEqual(normalize_edit("CAAAAG",4,4,"","A"),(1,1,"","A"))
        self.assertEqual(normalize_edit("CAAAAG",3,4,"A",""),(1,2,"A",""))

    def records(self, alternate=5, original=0, other=0, single_strand=False):
        values=[]
        for i in range(alternate+original+other):
            if i < alternate:cs=":5900*ac:4099"
            elif i < alternate+original:cs=":10000"
            else:cs=":5900*ag:4099"
            values.append(("ont",{"name":str(i),"primary":True,"mapq":60,"identity":.99,
                                  "ts":0,"te":10000,"strand":"+" if single_strand or i%2 else "-",
                                  "ops":list(operations(cs))}))
        return values

    def support(self, records):
        return read_support("A"*10000,[{"start0":5900,"end0":5901,"original":"A","proposed":"C"}],
                            records,side="L",left_length=6000,gap_length=1000)[0]

    def test_repair_requires_distinct_spanning_reads_and_both_strands(self):
        self.assertEqual(self.support(self.records())["status"],"accepted")
        self.assertEqual(self.support(self.records(alternate=4))["status"],"retained")
        self.assertEqual(self.support(self.records(single_strand=True))["status"],"retained")
        self.assertEqual(self.support(self.records(original=2))["status"],"retained")
        records=self.records(alternate=4);records.append(records[0])
        self.assertEqual(self.support(records)["status"],"retained")

    def test_non_proposed_alleles_count_against_support(self):
        result=self.support(self.records(other=3))
        self.assertEqual((result["status"],result["other_reads"]),("retained",3))

    def test_context_alignment_distinguishes_unique_cuts_from_ties(self):
        self.assertEqual(unique_context_cut("ACGTAC", "ACTGTACAA", 1), 7)
        # Deleting a base inside a run can have equivalent paths to one cut.
        self.assertEqual(unique_context_cut("ACCCGT", "ACCGTAA", 1), 5)
        # Deleting or substituting the last context base yields different cuts.
        self.assertIsNone(unique_context_cut("ACCCGT", "ACCGAA", 1))
        self.assertIsNone(unique_context_cut("ACCCGT", "AGGCAAA", 1))

    def test_context_differences_do_not_mask_exact_projection_votes(self):
        start, end = 5900, 5905
        ref = "".join(random.Random(7).choices("ACGT", k=10000))
        mutate = str.maketrans("ACGT", "CGTA")
        original = ref[start:end]
        proposed = original.translate(mutate)
        edit = {"start0": start, "end0": end, "original": original,
                "proposed": proposed, "candidate_source": "terminal_projection"}

        def record(i, allele, *, ambiguous=False):
            changes = {k: b for k, b in zip(range(start, end), allele) if ref[k] != b}
            for k in (start-12, end+12):
                changes[k] = ref[k].translate(mutate)
            if ambiguous:
                changes[start-1] = ""
                changes[start] = next(b for b in "ACGT" if b != ref[start-1] and b != ref[start])
            tokens, last = [], 0
            for k, alt in sorted(changes.items()):
                if k != last:
                    tokens.append(f":{k-last}")
                tokens.append(f"*{ref[k]}{alt}" if alt else f"-{ref[k]}")
                last = k+1
            tokens.append(f":{len(ref)-last}")
            return "hifi", {"name": str(i), "primary": True, "mapq": 60, "identity": .99,
                             "ts": 0, "te": len(ref), "strand": "+" if i % 2 else "-",
                             "ops": list(operations("".join(tokens)))}

        records = [record(i, proposed) for i in range(8)]
        records.extend((record(8, original), record(9, proposed[:-1]+original[-1])))
        accepted, = read_support(ref, [edit], records, side="L", left_length=6000, gap_length=1000)
        self.assertEqual((accepted["status"], accepted["alt_reads"], accepted["ref_reads"],
                          accepted["other_reads"], accepted["unresolved_context_reads"]),
                         ("accepted", 8, 1, 1, 0))
        records.append(record(10, proposed, ambiguous=True))
        rejected, = read_support(ref, [edit], records, side="L", left_length=6000, gap_length=1000)
        self.assertEqual((rejected["status"], rejected["alt_reads"], rejected["ref_reads"],
                          rejected["other_reads"], rejected["unresolved_context_reads"], rejected["spanning_reads"]),
                         ("retained", 8, 1, 2, 1, 11))

    def test_repeat_mapping_and_missing_interior_anchor_not_support(self):
        records=self.records()
        for _,r in records:r["mapq"]=0
        self.assertEqual(self.support(records)["spanning_reads"],0)
        records=self.records()
        for _,r in records:r["ts"]=4000
        self.assertEqual(self.support(records)["spanning_reads"],0)

    def test_small_and_recent_input_hashes_do_not_trust_stat_only_cache(self):
        import hashlib
        from FamilyTools import content_hash, stat_fingerprint, fast_file_fingerprint
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/"reads.fastq";p.write_bytes(b"AAAA")
            self.assertEqual(content_hash(p),hashlib.sha256(b"AAAA").hexdigest())
            p.write_bytes(b"CCCC")
            self.assertEqual(content_hash(p),hashlib.sha256(b"CCCC").hexdigest())
            big = b"G"*(1024*1024+1)
            p.write_bytes(big)
            expected_big = hashlib.sha256(big).hexdigest()
            self.assertEqual(content_hash(p), expected_big)
            # Second call on unchanged >=1 MiB file uses process-local memoization (no re-read)
            with patch("FamilyTools._read_hash",side_effect=AssertionError("must hit memoized sha256")):
                self.assertEqual(content_hash(p), expected_big)
                fp = fast_file_fingerprint(p)
            self.assertEqual(len(fp), 64)
            self.assertEqual(fp, stat_fingerprint(p))

    def test_boundary_verifier_accepts_unchanged_reads_both_sides_of_4mib_threshold(self):
        """Finding #2: BoundaryVerifier uses one fast stat algorithm on both sides of 4 MiB."""
        import subprocess
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            left_seed = root / "left.fa"; left_seed.write_text(">L\n" + "ACGT" * 200 + "\n")
            right_seed = root / "right.fa"; right_seed.write_text(">R\n" + "TGCA" * 200 + "\n")
            ref = root / "draft.fa"; ref.write_text(">draft\n" + "ACGT" * 200 + "\n")
            for label, n_bases in (("under_4mib", 1_048_576), ("over_4mib", 5_242_880)):
                with self.subTest(label=label):
                    reads = root / f"{label}.fa"
                    reads.write_bytes(b">r1\n" + (b"A" * n_bases) + b"\n")
                    base = SimpleNamespace(reads_info={"working_hifi": str(reads)}, thread=1)
                    bv = BoundaryVerifier(base, [("L", "rightward", str(left_seed)), ("R", "leftward", str(right_seed))], root / f"j_{label}")
                    bv.tool = "/fake/minimap2"
                    _, src_path, src_hash = bv.sources[0]
                    out_dir = root / f"run_{label}"; out_dir.mkdir()
                    def fake_run(cmd, stdout=None, **kw):
                        return subprocess.CompletedProcess(cmd, 0)
                    class FakePopen:
                        def __init__(self, *a, **kw): self.stdout = iter(())
                        def __enter__(self): return self
                        def __exit__(self, *a): return False
                        def wait(self): return 0
                    with patch("JunctionRepair.subprocess.run", side_effect=fake_run), \
                         patch("JunctionRepair.subprocess.Popen", FakePopen):
                        paf = bv._align_window(out_dir, "win", ref, src_path, "map-hifi", (0, 500), src_hash)
                    self.assertTrue(paf.is_file())
    def test_read_consensus_keeps_boundary_substitutions_but_not_ambiguous_indels(self):
        ref="A"*5999+"C"+"G"*4000
        records=[("hifi",{"name":str(i),"primary":True,"mapq":60,"identity":.99,"ts":0,"te":10000,
                          "strand":"+" if i%2 else "-","ops":list(operations(":5999*ca:4000"))}) for i in range(5)]
        proposed=consensus_proposals(ref,records,side="L",left_length=6000,gap_length=1000)
        self.assertEqual(len(proposed),1)
        for _,record in records:record['ops']=list(operations(":5999-c:4000"))
        self.assertEqual(consensus_proposals(ref,records,side="L",left_length=6000,gap_length=1000),[])
    def test_anchor_retry_is_budgeted_and_resumable(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);a=root/"a.fa";b=root/"b.fa"
            a.write_text(">a\n"+"A"*5000+"\n");b.write_text(">b\n"+"C"*5000+"\n")
            def extend(family,directory):
                if family.key=="L" and not family.anchor_backoff:return AttemptResult(retry_reason="terminal_anchor_backoff")
                return AttemptResult(stop_reason="no_extension_contigs")
            search=FamilySearch(root/"job",[("L","rightward",a),("R","leftward",b)],primary="L",context={},max_rounds=2)
            search.run(extend,lambda a,b:[])
            self.assertEqual((search.total_rounds,search.status),(2,"round_limit"))
            self.assertEqual(search.families["L"].anchor_backoff,2000)
            resumed=FamilySearch(root/"job",[("L","rightward",a),("R","leftward",b)],primary="L",context={},max_rounds=2)
            self.assertEqual(resumed.families["L"].anchor_backoff,2000)
            from FamilyResult import publish_search
            result=publish_search(search)
            self.assertEqual(result["anchor_retries"],[])
            self.assertEqual(result["anchor_backoff_requests"][0]["executed"],False)
            self.assertIn("no extra round charged",(search.directory/"process.log").read_text())
            actual=FamilySearch(root/"job3",[("L","rightward",a),("R","leftward",b)],primary="L",context={},max_rounds=3)
            actual.run(extend,lambda a,b:[])
            result=publish_search(actual)
            self.assertEqual(result["anchor_retries"][0]["attempt"],2)
            self.assertEqual(result["anchor_backoff_requests"][0]["executed"],True)
            self.assertEqual(result["total_rounds"],3)


@unittest.skipUnless(all(shutil.which(x) for x in ("nucmer","delta-filter","show-coords","minimap2")),"alignment tools required")
class JunctionToolTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup)
        self.root=Path(self.tmp.name);rng=random.Random(913)
        self.truth="".join(rng.choices("ACGT",k=150000))
    def write(self,name,text):
        path=self.root/(name+".fa");path.write_text(">"+name+"\n"+text+"\n");return path
    def test_large_overlap_uses_full_fallback(self):
        a=Version.capture("L",0,self.write("L",self.truth[:60000]))
        b=Version.capture("R",1,self.write("R",self.truth[30000:140000]))
        compare=MummerOverlap(self.root/"overlaps",500)
        hits=compare(a,b)
        self.assertTrue(hits)
        self.assertEqual(compare.diagnostic(a,b)["stages"][-1]["stage"],"full")
        self.assertEqual(joined_sequence(hits[0],a,b),self.truth[:140000])
    def test_contained_left_is_recognized_without_requiring_artificial_endpoints(self):
        a=Version.capture("L",0,self.write("L",self.truth[40000:80000]))
        b=Version.capture("R",1,self.write("R",self.truth[:140000]))
        compare=MummerOverlap(self.root/"overlaps",500)
        hits=compare(a,b)
        self.assertTrue(hits)
        self.assertEqual(joined_sequence(hits[0],a,b),self.truth[40000:140000])
    def test_already_full_short_inputs_can_use_containment_without_a_redundant_fallback(self):
        left=self.write("shortL",self.truth[3000:15000]);right=self.write("shortR",self.truth[17000:20000])
        a=Version.capture("L",0,left);b=Version.capture("R",1,self.write("shortExtendedR",self.truth[:20000]))
        compare=MummerOverlap(self.root/"overlaps",500)
        compare.configure_boundaries(SimpleNamespace(thread=1,reads_info={}),[("L","rightward",left),("R","leftward",right)])
        hit,=compare(a,b)
        self.assertEqual(joined_sequence(hit,a,b),self.truth[3000:20000])
        self.assertEqual(len(compare.diagnostic(a,b)["stages"]),1)
        self.assertEqual(compare.diagnostic(a,b)["stages"][0]["stage"],"fast")
    def test_original_overlap_is_explicit_deduplication_with_original_sources(self):
        left=self.write("overlapL",self.truth[:30000]);right=self.write("overlapR",self.truth[20000:50000])
        a=Version.capture("L",0,left);b=Version.capture("R",0,right)
        compare=MummerOverlap(self.root/"overlaps",500)
        compare.configure_boundaries(SimpleNamespace(thread=1,reads_info={}),[("L","rightward",left),("R","leftward",right)])
        hit,=compare(a,b);summary=load_plan(hit.evidence)["summary"]
        self.assertEqual(joined_sequence(hit,a,b),self.truth[:50000])
        self.assertEqual((summary["mode"],summary["gap_length"],summary["overlap_trim"]),("overlap",-10000,10000))
        self.assertEqual(summary["flank_length_delta"],0)
    def test_extension_can_pass_whole_opposite_flank_without_losing_connection(self):
        left=self.write("originL",self.truth[40000:80000]);right=self.write("originR",self.truth[100000:140000])
        a=Version.capture("L",0,left);b=Version.capture("R",1,self.write("overextendedR",self.truth[:140000]))
        compare=MummerOverlap(self.root/"overlaps",500)
        compare.configure_boundaries(SimpleNamespace(thread=1,reads_info={}),[("L","rightward",left),("R","leftward",right)])
        hit,=compare(a,b)
        self.assertEqual(joined_sequence(hit,a,b),self.truth[40000:140000])
        self.assertEqual(load_plan(hit.evidence)["summary"]["gap_length"],20000)
    def clipped_candidate(self, side, *, alt_count=10, ref_count=0, both_strands=True, clip=20):
        from Bio.Seq import Seq
        truth = self.truth[:80000]
        mutate = str.maketrans("ACGT", "CGTA")
        if side == "L":
            original_l = truth[:30000-clip]+truth[30000-clip:30000].translate(mutate)
            original_r = truth[50000:]
            extended_l, extended_r = truth[:65000], original_r
            replaced = original_l+truth[30000:]
            start = 20000
        else:
            original_l = truth[:30000]
            original_r = truth[50000:50000+clip].translate(mutate)+truth[50000+clip:]
            extended_l, extended_r = original_l, truth[15000:]
            replaced = truth[:50000]+original_r
            start = 40000
        label = f"{side}-{alt_count}-{ref_count}-{both_strands}-{clip}"
        left = self.write(label+"-L", original_l)
        right = self.write(label+"-R", original_r)
        a = Version.capture("L", int(side == "L"), self.write(label+"-extendedL", extended_l) if side == "L" else left)
        b = Version.capture("R", int(side == "R"), self.write(label+"-extendedR", extended_r) if side == "R" else right)
        reads = self.root/(label+"-reads.fa")
        with reads.open("w") as stream:
            for i in range(alt_count+ref_count):
                src = truth if i < alt_count else replaced
                seq = src[start+i*10:start+i*10+20000]
                if both_strands and i % 2:
                    seq = str(Seq(seq).reverse_complement())
                stream.write(f">read{i}\n{seq}\n")
        compare = MummerOverlap(self.root/("overlaps-"+label), 500)
        compare.configure_boundaries(SimpleNamespace(thread=1, reads_info={"working_hifi": str(reads)}),
                                     [("L", "rightward", left), ("R", "leftward", right)])
        return compare, a, b, truth

    def test_soft_clipped_ends_are_repaired_with_spanning_reads_on_either_side(self):
        for side in ("L", "R"):
            with self.subTest(side=side):
                compare,a,b,truth = self.clipped_candidate(side)
                hit, = compare(a,b)
                self.assertEqual(joined_sequence(hit,a,b), truth)
                summary = load_plan(hit.evidence)["summary"]
                edit, = [e for e in summary["repairs"] if e.get("candidate_source") == "terminal_projection"]
                self.assertEqual((edit["status"], edit["side"], edit["strands"]), ("accepted", side, ["+", "-"]))
                self.assertEqual((summary["gap_length"], summary["flank_length_delta"]), (20000, 0))
                self.assertGreater(summary["left_replace_bases" if side == "L" else "right_replace_bases"], 0)

    def test_clipped_boundaries_are_not_guessed_when_support_is_weak(self):
        for kwargs in ({"alt_count": 4}, {"both_strands": False}, {"ref_count": 3}):
            with self.subTest(**kwargs):
                compare,a,b,_ = self.clipped_candidate("L", **kwargs)
                self.assertEqual(compare(a,b), [])
                self.assertEqual(compare.diagnostic(a,b)["reason"],
                                 "insufficient_read_support_for_clipped_original_L_boundary")
                receipts = list(compare.directory.glob("junctions/*/terminal-projection-rejected.json"))
                self.assertTrue(receipts)
                for receipt in receipts:
                    [event] = json.loads(receipt.read_text())["repairs"]
                    self.assertEqual((event["side"], event["status"]), ("L", "retained"))
                    self.assertIn("unresolved_context_reads", event)

    def test_clipping_past_protected_window_is_not_repaired(self):
        compare,a,b,_ = self.clipped_candidate("R", clip=2010)
        self.assertEqual(compare(a,b), [])
        self.assertEqual(compare.diagnostic(a,b)["reason"], "ambiguous_or_unmapped_original_R_boundary")

    def test_collinear_blocks_combine_without_counting_unaligned_gaps(self):
        a=Version("L",1,"unused","unused",50000);b=Version("R",1,"unused","unused",40000)
        path=self.root/"coords"
        def row(a,b,c,d,identity):return "\t".join(map(str,(a,b,c,d,b-a+1,d-c+1,identity,20500,20500,0,0,"right","left")))+"\n"
        path.write_text(row(138,2975,1773,4639,95.16)+row(3089,18840,4744,20500,99.54))
        hits=parse_coords(path,a,b,left_offset=29500,left_tail_length=20500,right_tail_length=20500,edge=500)
        self.assertEqual(len(hits),1)
        self.assertEqual(hits[0].overlap,2838+15752)
        self.assertEqual(hits[0].evidence["blocks"],2)
        path.write_text(row(138,2975,1773,4639,95.16)+row(4089,18840,5744,20500,99.54))
        self.assertEqual(parse_coords(path,a,b,left_offset=29500,left_tail_length=20500,right_tail_length=20500,edge=500),[])
    def setup_candidate(self, *, error_in_original=False, support=False, edit_kind="sub"):
        truth=self.truth[:25000]
        left=truth[:8000];right=truth[13000:]
        wrong="C" if left[-100]!="C" else "G"
        if error_in_original:
            if edit_kind == "insertion":left=left[:-100]+wrong+left[-100:]
            elif edit_kind == "deletion":left=left[:-100]+left[-99:]
            else:left=left[:-100]+wrong+left[-99:]
        else:
            wrong="C" if right[500]!="C" else "G"
        a=self.write("originalL",left);b=self.write("originalR",right)
        proposed=truth[:24000]
        if not error_in_original:proposed=proposed[:13500]+wrong+proposed[13501:]
        av=Version.capture("L",1,self.write("extendedL",proposed));bv=Version.capture("R",0,b)
        reads={}
        if support:
            seq=truth[:24000]
            from Bio.Seq import Seq
            reads_path=self.root/"reads.fa"
            reads_path.write_text("".join(f">r{i}\n{seq if i%2 else str(Seq(seq).reverse_complement())}\n" for i in range(8)))
            reads={"working_hifi":str(reads_path)}
        base=SimpleNamespace(thread=1,reads_info=reads)
        compare=MummerOverlap(self.root/"comparisons",500)
        compare.configure_boundaries(base,[("L","rightward",a),("R","leftward",b)])
        return compare,av,bv,left,right,truth
    def test_no_read_evidence_preserves_original_flanks_and_gap_length(self):
        compare,a,b,left,right,truth=self.setup_candidate()
        hit,=compare(a,b)
        output=joined_sequence(hit,a,b)
        self.assertEqual(output,left+truth[8000:13000]+right)
        plan=load_plan(hit.evidence)
        self.assertEqual((plan["summary"]["gap_length"],plan["summary"]["flank_length_delta"]),(5000,0))
        self.assertTrue(any(r["status"]=="retained" for r in plan["summary"]["repairs"]))
    def test_read_backed_terminal_error_is_corrected(self):
        compare,a,b,left,right,truth=self.setup_candidate(error_in_original=True,support=True)
        hit,=compare(a,b)
        self.assertEqual(joined_sequence(hit,a,b),truth)
        plan=load_plan(hit.evidence)
        self.assertEqual(plan["summary"]["flanks"]["L"]["accepted_variants"],1)
        self.assertEqual(plan["summary"]["gap_length"],5000)
        self.assertGreaterEqual(plan["summary"]["repairs"][0]["alt_reads"],5)
    def test_inherited_seed_error_is_discovered_from_reads_not_assembly_difference(self):
        compare,a,b,left,right,truth=self.setup_candidate(error_in_original=True,support=True)
        proposed=list(read_sequence_for_test(a.path));proposed[7900]=left[7900]
        a=Version.capture("L",1,self.write("inherited-error","".join(proposed)))
        hit,=compare(a,b)
        self.assertEqual(joined_sequence(hit,a,b),truth)
        edits=[r for r in load_plan(hit.evidence)["summary"]["repairs"] if r["status"]=="accepted"]
        self.assertEqual(edits[0]["candidate_source"],"read_consensus")
    def test_right_seed_error_in_both_overlap_copies_is_also_repaired(self):
        compare,a,b,left,right,truth=self.setup_candidate(support=True)
        bad_right=list(right);bad_right[500]="C" if right[500]!="C" else "G"
        origin=self.write("wrong-originR","".join(bad_right));b=Version.capture("R",0,origin)
        compare.configure_boundaries(compare.validator.base,[("L","rightward",compare.validator.origins["L"].path),("R","leftward",origin)])
        hit,=compare(a,b)
        self.assertEqual(joined_sequence(hit,a,b),truth)
        edits=[r for r in load_plan(hit.evidence)["summary"]["repairs"] if r["status"]=="accepted"]
        self.assertEqual(edits[0]["side"],"R")
        self.assertEqual(edits[0]["candidate_source"],"read_consensus")
    def test_read_backed_indel_is_not_misreported_as_gap_length_change(self):
        for kind, delta in (("insertion",-1),("deletion",1)):
            with self.subTest(kind=kind), tempfile.TemporaryDirectory() as temp:
                old=self.root;self.root=Path(temp)
                try:
                    compare,a,b,left,right,truth=self.setup_candidate(error_in_original=True,support=True,edit_kind=kind)
                    hit,=compare(a,b)
                    self.assertEqual(joined_sequence(hit,a,b),truth)
                    summary=load_plan(hit.evidence)["summary"]
                    self.assertEqual((summary["gap_length"],summary["flank_length_delta"]),(5000,delta))
                finally:self.root=old
    def test_raw_reads_can_veto_an_incorrect_assembled_flank_change(self):
        compare,a,b,left,right,truth=self.setup_candidate(support=True)
        hit,=compare(a,b)
        self.assertEqual(joined_sequence(hit,a,b),truth)
        events=load_plan(hit.evidence)["summary"]["repairs"]
        self.assertEqual(events[0]["status"],"retained")
        self.assertGreaterEqual(events[0]["ref_reads"],5)
    def test_publication_exports_precise_integration_patch_and_portable_agp(self):
        from FamilyResult import publish_search, load_result
        compare,a,b,left,right,truth=self.setup_candidate(error_in_original=True,support=True)
        original_a=compare.validator.origins["L"]
        search=FamilySearch(self.root/"job",[("L","rightward",original_a.path),("R","leftward",b.path)],
                            primary="L",context=compare.contract,max_rounds=1)
        search.run(lambda family,directory:AttemptResult(a.path),compare)
        result=publish_search(search)
        self.assertEqual(result["junction"]["flanks"]["L"]["status"],"repaired")
        from Bio import SeqIO
        patch=str(SeqIO.read(search.directory/result["integration_sequence"],"fasta").seq)
        self.assertEqual(left[:-100]+patch+right,truth)
        with (search.directory/"family-components.fa").open() as stream:
            components={r.id:str(r.seq) for r in SeqIO.parse(stream,"fasta")}
        built=""
        for line in (search.directory/"process.agp").read_text().splitlines():
            row=line.split("\t");self.assertEqual(int(row[1])-1,len(built))
            built+=components[row[5]][int(row[6])-1:int(row[7])]
        self.assertEqual(built,truth)
        self.assertEqual(load_result(search.directory),result)
        self.assertIn("Gap-only length: 5000",(search.directory/"process.log").read_text())
    def test_composition_cache_is_bound_to_complete_version_content(self):
        compare,a,b,left,right,truth=self.setup_candidate()
        hit,=compare(a,b)
        old=joined_sequence(hit,a,b)
        alternate=list(self.truth[:24000]);alternate[10000]="C" if alternate[10000]!="C" else "G"
        # Keep the same overlap/flank change and version number: only a gap base differs.
        original=list(self.truth[:24000]);original[13500]=("C" if right[500]!="C" else "G")
        original[10000]=alternate[10000]
        other=Version.capture("L",a.number,self.write("different-version-content","".join(original)))
        newer,=compare(other,b)
        new=joined_sequence(newer,other,b)
        self.assertNotEqual(hit.evidence["plan_path"],newer.evidence["plan_path"])
        self.assertNotEqual(old,new)
        self.assertEqual(new[10000],alternate[10000])
    def test_cached_composition_tampering_is_not_rehashed_as_valid(self):
        compare,a,b,*_=self.setup_candidate();hit,=compare(a,b)
        path=Path(hit.evidence["plan_path"]);path.write_text(path.read_text()+" ")
        with self.assertRaisesRegex(ValueError,"composition changed"):compare(a,b)
    def test_composition_tampering_is_rejected(self):
        compare,a,b,*_=self.setup_candidate();hit,=compare(a,b)
        path=Path(hit.evidence["plan_path"]);path.write_text(path.read_text()+" ")
        with self.assertRaisesRegex(ValueError,"receipt changed"):joined_sequence(hit,a,b)


class TandemSeamTests(unittest.TestCase):
    def test_distinct_nonassembler_molecules_and_not_read_through_deletion(self):
        from JunctionRepair import exact_seam_witnesses

        ref = "ACGT" * 600
        rec = dict(
            name="x", primary=True, mapq=40, identity=0.99, ts=0, te=len(ref), ops=list(operations(":2400"))
        )
        rows = [("hifi", dict(rec, name=r)) for r in ("x", "y", "assembler", "dup", "dup")]
        rows.append(("hifi", dict(rec, name="del", ops=list(operations(":500-" + "A" * 1400 + ":500")))))
        self.assertEqual(exact_seam_witnesses(ref, rows, 1200, excluded={"assembler"}), {"x", "y"})

    def test_tandem_witnesses_require_placed_core_not_just_local_alignment(self):
        from JunctionRepair import exact_seam_witnesses
        import random

        seq = "".join(random.Random(338).choices("ACGT", k=8000))
        q = 4000
        rec = dict(
            name="a", primary=True, mapq=60, identity=1.0, ts=0, te=8000, ops=list(operations(":8000"))
        )
        probes = [(i, seq[q + i : q + i + 31]) for i in (-2900, -1800, -500)]
        self.assertEqual(exact_seam_witnesses(seq, [("ont", rec)], q, excluded=(), probes=probes), {"a"})
        self.assertFalse(exact_seam_witnesses(seq, [("ont", rec)], q, excluded=(), probes=probes[:2]))

    @unittest.skipUnless(shutil.which("minimap2"), "minimap2 required")
    def test_certified_overlap_requires_two_independent_molecules_and_publishes_original_pieces(self):
        from ExtensionFamilies import Connection, Version
        from FamilyOverlap import tandem_dovetail
        from JunctionRepair import BoundaryVerifier, plan_sequence, load_plan
        import random

        r = random.Random(857)
        dna = lambda n: "".join(r.choices("ACGT", k=n))
        left = dna(6200)
        gap = dna(1250)
        core = "C" + dna(11998) + "C"
        right = core + "TA" * 1300 + dna(6000)
        a = left + gap + core + "TA" * 4000
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)

            def fa(n, s):
                p = root / (n + ".fa")
                p.write_text(">" + n + "\n" + s + "\n")
                return p

            baseline = fa("chr", left + "N" * 100 + right)
            lp = fa("L", left)
            rp = fa("R", right)
            seeds = [("L", "rightward", str(lp)), ("R", "leftward", str(rp))]
            lv = Version.capture("L", 1, fa("lv1", a))
            rv = Version.capture("R", 0, rp)
            ls = len(left) + len(gap)
            le = ls + len(core)
            block = dict(
                strand="+", identity=100.0, left_start=ls, left_end=le, right_start=0, right_end=len(core)
            )
            e = tandem_dovetail(a, right, block, 500, baseline)
            c = Connection("L", 1, "R", 0, 100.0, len(core), len(a) - le, ls, le, 0, len(core), e)
            reads = root / "reads.fa"
            reads.write_text("".join(">r%d\n%s\n" % (i, right[4000 + i : 17000 + i]) for i in range(3)))
            verifier=BoundaryVerifier(SimpleNamespace(thread=1,tandem_baseline=str(baseline),reads_info={'working_hifi':str(reads)}),seeds,root/'verification');verifier.assembly_reads={'r0','r1'};hit,reason=verifier(c,lv,rv,root);self.assertIsNone(hit);self.assertEqual(reason,'insufficient_independent_tandem_seam_support');verifier.assembly_reads={'r0'};hit,reason=verifier(c,lv,rv,root);self.assertIsNotNone(hit,reason);plan=load_plan(hit.evidence);self.assertEqual(plan_sequence(plan),left+gap+right);self.assertEqual(plan['summary']['tandem_seam']['reads'],['r1','r2']);self.assertEqual([p['kind'] for p in plan['pieces']],['original','gap','original'])

    @unittest.skipUnless(shutil.which("minimap2"), "minimap2 required")
    def test_windowed_alignment_excludes_distant_reads_and_matches_single_pass(self):
        from JunctionRepair import BoundaryVerifier, paf_records

        rng = random.Random(911)
        ref_seq = "".join(rng.choices("ACGT", k=26000))
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            lp = root / "L.fa"
            rp = root / "R.fa"
            lp.write_text(">L\n" + ref_seq[:13000] + "\n")
            rp.write_text(">R\n" + ref_seq[13000:] + "\n")
            ref_path = root / "protected.fa"
            ref_path.write_text(">protected\n" + ref_seq + "\n")
            reads = root / "reads.fa"
            reads.write_text(
                f">distant_left\n{ref_seq[500:4500]}\n"
                f">junction_read\n{ref_seq[10500:15500]}\n"
                f">distant_right\n{ref_seq[21500:25500]}\n"
            )
            seeds = [("L", "rightward", str(lp)), ("R", "leftward", str(rp))]
            verifier = BoundaryVerifier(
                SimpleNamespace(thread=1, reads_info={"working_hifi": str(reads)}),
                seeds,
                root / "verification",
            )
            full_dir = root / "full"
            win_dir = root / "win"
            full_dir.mkdir()
            win_dir.mkdir()
            window = (11500, 14500)
            full_paf = verifier._align(full_dir, "support-hifi", ref_path, reads, "map-hifi")
            with (
                patch.object(BoundaryVerifier, "WINDOW_SCREEN_THRESHOLD_BYTES", 0),
                patch.object(BoundaryVerifier, "WINDOW_SCREEN_PAD_BP", 1000),
            ):
                win_paf = verifier._align_window(win_dir, "support-hifi", ref_path, reads, "map-hifi", window)
                # Cached receipt reuse must not invoke minimap2 again.
                with patch("JunctionRepair.subprocess.Popen", side_effect=AssertionError("unexpected rescreen")):
                    win_paf_cached = verifier._align_window(
                        win_dir, "support-hifi", ref_path, reads, "map-hifi", window
                    )
                self.assertEqual(win_paf_cached, win_paf)
            full_all = [r["name"] for r in paf_records(full_paf)]
            win_all = [r["name"] for r in paf_records(win_paf)]
            self.assertEqual(set(full_all), {"distant_left", "junction_read", "distant_right"})
            self.assertEqual(win_all, ["junction_read"])
            self.assertEqual(
                list(paf_records(win_paf, window=window)),
                list(paf_records(full_paf, window=window)),
            )
            # Tampering with cached PAF must still fail integrity validation.
            win_paf.write_text("")
            with (
                patch.object(BoundaryVerifier, "WINDOW_SCREEN_THRESHOLD_BYTES", 0),
                patch.object(BoundaryVerifier, "WINDOW_SCREEN_PAD_BP", 1000),
                self.assertRaisesRegex(ValueError, "Completed junction alignment changed"),
            ):
                verifier._align_window(win_dir, "support-hifi", ref_path, reads, "map-hifi", window)


class SeamOverlapOptimizationTests(unittest.TestCase):
    def _make_overlap_fixture(self, root):
        rng = random.Random(20261210)
        dna = lambda n: "".join(rng.choices("ACGT", k=n))
        u_left = dna(3000)
        shared = dna(3000)
        u_right = dna(3000)
        left_seq = u_left + shared
        right_seq = shared + u_right
        lp = root / "L.fa"
        rp = root / "R.fa"
        lp.write_text(">L\n" + left_seq + "\n")
        rp.write_text(">R\n" + right_seq + "\n")
        hifi = root / "hifi.fa"
        ont = root / "ont.fa"
        hifi.write_text(">h1\n" + left_seq[:2000] + "\n")
        ont.write_text(">o1\n" + right_seq[:2000] + "\n")
        lv = Version.capture("L", 0, lp)
        rv = Version.capture("R", 0, rp)
        cand = Connection(
            "L", 0, "R", 0, 100.0, 3000, 0, 3000, 6000, 0, 3000,
            {"requires_seam_read_support": True},
        )
        base = SimpleNamespace(
            thread=1,
            reads_info={"working_hifi": str(hifi), "working_ont": str(ont)},
        )
        verifier = BoundaryVerifier(
            base,
            [("L", "rightward", str(lp)), ("R", "leftward", str(rp))],
            root / "junctions",
        )
        verifier.tool = "/fake/minimap2"
        verifier.tool_hash = "fake-tool-hash"
        return verifier, cand, lv, rv, hifi, ont

    @staticmethod
    def _paf_row(name, qlen, qs, qe, tlen, ts, te, matches, block, mapq=60, tp="P", cs=None):
        cols = [
            name, str(qlen), str(qs), str(qe), "+", "seam",
            str(tlen), str(ts), str(te), str(matches), str(block), str(mapq),
        ]
        if tp is not None:
            cols.append(f"tp:A:{tp}")
        if cs is not None:
            cols.append(f"cs:Z:{cs}")
        return "\t".join(cols) + "\n"

    def _boundaries_paf(self):
        return (
            "L\t6000\t0\t6000\t+\tdraft\t9000\t0\t6000\t6000\t6000\t60\ttp:A:P\tcs:Z::6000\n"
            "R\t6000\t0\t6000\t+\tdraft\t9000\t3000\t9000\t6000\t6000\t60\ttp:A:P\tcs:Z::6000\n"
        )

    def _fake_minimap2(self, hifi_path, ont_path, hifi_paf, ont_paf):
        import subprocess

        calls = []

        def fake_run(cmd, stdout=None, stderr=None, check=False):
            calls.append(list(cmd))
            query = Path(cmd[-1]).resolve()
            if query.name == "originals.fa":
                payload = self._boundaries_paf()
            elif query == hifi_path.resolve():
                payload = hifi_paf
            elif query == ont_path.resolve():
                payload = ont_paf
            else:
                raise AssertionError(f"Unexpected query file: {query}")
            stdout.write(payload.encode())
            return subprocess.CompletedProcess(cmd, 0)

        return calls, fake_run

    def test_hifi_sufficient_short_circuits_and_skips_ont_and_cs_long(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            verifier, cand, lv, rv, hifi, ont = self._make_overlap_fixture(root)
            hifi_paf = (
                self._paf_row("r1", 2000, 0, 2000, 9000, 5000, 7000, 1960, 2000, mapq=60, tp="P")
                + self._paf_row("r2", 2000, 0, 2000, 9000, 5100, 7100, 1900, 2000, mapq=40, tp="P")
                + self._paf_row("r3", 2000, 0, 2000, 9000, 5200, 7200, 2000, 2000, mapq=60, tp="P")
            )
            calls, fake_run = self._fake_minimap2(hifi, ont, hifi_paf, "")
            with patch("JunctionRepair.subprocess.run", side_effect=fake_run):
                hit, reason = verifier(cand, lv, rv, root)
            self.assertIsNotNone(hit, reason)
            self.assertEqual(reason, "eligible_connection")
            self.assertEqual(len(calls), 2)
            # Boundaries alignment still runs with -c --cs=long
            self.assertIn("-c", calls[0])
            self.assertIn("--cs=long", calls[0])
            self.assertEqual(Path(calls[0][-1]).name, "originals.fa")
            # seam-hifi runs with -c and WITHOUT --cs=long
            self.assertIn("-c", calls[1])
            self.assertNotIn("--cs=long", calls[1])
            self.assertEqual(Path(calls[1][-1]).resolve(), hifi.resolve())
            # seam-ont was NEVER invoked or created
            self.assertEqual(list(verifier.directory.glob("*/seam-ont.paf")), [])
            self.assertEqual(len(list(verifier.directory.glob("*/seam-hifi.paf"))), 1)

    def test_one_hifi_plus_one_ont_passes_and_duplicate_hifi_name_does_not_short_circuit(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            verifier, cand, lv, rv, hifi, ont = self._make_overlap_fixture(root)
            # Duplicate alignments of the same HiFi molecule count as 1, not 2.
            hifi_paf = (
                self._paf_row("h_dup", 2000, 0, 2000, 9000, 5000, 7000, 1960, 2000, mapq=60, tp="P")
                + self._paf_row("h_dup", 2000, 0, 2000, 9000, 5100, 7100, 1960, 2000, mapq=60, tp="P")
            )
            ont_paf = self._paf_row("o1", 2000, 0, 2000, 9000, 5000, 7000, 1840, 2000, mapq=20, tp="P")
            calls, fake_run = self._fake_minimap2(hifi, ont, hifi_paf, ont_paf)
            with patch("JunctionRepair.subprocess.run", side_effect=fake_run):
                hit, reason = verifier(cand, lv, rv, root)
            self.assertIsNotNone(hit, reason)
            self.assertEqual(reason, "eligible_connection")
            self.assertEqual(len(calls), 3)
            for seam_cmd in calls[1:]:
                self.assertIn("-c", seam_cmd)
                self.assertNotIn("--cs=long", seam_cmd)
            self.assertEqual(len(list(verifier.directory.glob("*/seam-ont.paf"))), 1)

    def test_insufficient_combined_hifi_and_ont_hits_is_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            verifier, cand, lv, rv, hifi, ont = self._make_overlap_fixture(root)
            # 1 valid hifi hit + non-qualifying hits (secondary, low identity, low mapq, insufficient span)
            hifi_paf = (
                self._paf_row("h1", 2000, 0, 2000, 9000, 5000, 7000, 1900, 2000, mapq=60, tp="P")
                + self._paf_row("h_sec", 2000, 0, 2000, 9000, 5000, 7000, 2000, 2000, mapq=60, tp="S")
                + self._paf_row("h_lowid", 2000, 0, 2000, 9000, 5000, 7000, 1839, 2000, mapq=60, tp="P")
            )
            ont_paf = (
                self._paf_row("o_lowmq", 2000, 0, 2000, 9000, 5000, 7000, 2000, 2000, mapq=19, tp="P")
                + self._paf_row("o_short", 2000, 0, 2000, 9000, 5501, 7000, 2000, 2000, mapq=60, tp="P")
            )
            calls, fake_run = self._fake_minimap2(hifi, ont, hifi_paf, ont_paf)
            with patch("JunctionRepair.subprocess.run", side_effect=fake_run):
                hit, reason = verifier(cand, lv, rv, root)
            self.assertIsNone(hit)
            self.assertEqual(reason, "insufficient_spanning_reads_for_medium_overlap")
            self.assertEqual(len(calls), 3)

    def test_paf_records_and_align_cs_flags_validation_and_receipt_isolation(self):
        import subprocess
        from JunctionRepair import paf_records

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            # 1) require_cs=True (default) rejects missing and malformed cs tags
            no_cs = root / "no_cs.paf"
            no_cs.write_text(self._paf_row("r1", 2000, 0, 2000, 9000, 5000, 7000, 1840, 2000, mapq=60, tp="P"))
            with self.assertRaisesRegex(ValueError, "lacks its required cs"):
                list(paf_records(no_cs))
            bad_cs = root / "bad_cs.paf"
            bad_cs.write_text(self._paf_row("r1", 2000, 0, 2000, 9000, 5000, 7000, 1840, 2000, mapq=60, tp="P", cs="=AC~gt20ag"))
            with self.assertRaisesRegex(ValueError, "Unsupported or malformed cs"):
                list(paf_records(bad_cs))
            # 2) require_cs=False parses exact matches/block and tp without cs
            recs = list(paf_records(no_cs, require_cs=False))
            self.assertEqual(len(recs), 1)
            self.assertAlmostEqual(recs[0]["identity"], 1840 / 2000)
            self.assertTrue(recs[0]["primary"])
            self.assertIsNone(recs[0]["ops"])
            # 3) _align(include_cs=False) still rejects malformed rows (<12 cols or bad coords) without publishing receipt
            verifier, _, _, _, hifi, _ = self._make_overlap_fixture(root)
            ref = root / "ref.fa"
            ref.write_text(">seam\n" + "ACGT" * 500 + "\n")
            for label, bad_payload, err_re in (
                ("short_row", "r1\t2000\t0\t2000\t+\tseam\t2000\t0\t2000\n", "Malformed junction PAF"),
                ("bad_coords", self._paf_row("r1", 2000, 1500, 1000, 2000, 0, 1000, 900, 1000), "Inconsistent junction PAF"),
            ):
                out_dir = root / f"bad_{label}"
                out_dir.mkdir()
                def bad_run(cmd, stdout=None, stderr=None, check=False, payload=bad_payload):
                    stdout.write(payload.encode())
                    return subprocess.CompletedProcess(cmd, 0)
                with patch("JunctionRepair.subprocess.run", side_effect=bad_run), \
                     self.assertRaisesRegex(ValueError, err_re):
                    verifier._align(out_dir, "seam-hifi", ref, hifi, "map-hifi", include_cs=False)
                self.assertFalse((out_dir / "seam-hifi.paf").exists())
                self.assertFalse((out_dir / "seam-hifi.json").exists())
            # 4) Receipt identity for include_cs=True vs include_cs=False never collides
            iso_dir = root / "receipt_iso"
            iso_dir.mkdir()
            valid_cs = self._paf_row("r1", 1000, 0, 1000, 2000, 0, 1000, 1000, 1000, mapq=60, tp="P", cs=":1000")
            def ok_run(cmd, stdout=None, stderr=None, check=False):
                stdout.write(valid_cs.encode())
                return subprocess.CompletedProcess(cmd, 0)
            with patch("JunctionRepair.subprocess.run", side_effect=ok_run):
                verifier._align(iso_dir, "same-name", ref, hifi, "map-hifi", include_cs=True)
                with self.assertRaisesRegex(ValueError, "Completed junction alignment changed"):
                    verifier._align(iso_dir, "same-name", ref, hifi, "map-hifi", include_cs=False)

    def test_overlap_cut_outside_right_flank_alignment_rejects_cleanly(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            verifier, cand, lv, rv, hifi, ont = self._make_overlap_fixture(root)
            calls, fake_run = self._fake_minimap2(hifi, ont, "", "")
            with patch("JunctionRepair.subprocess.run", side_effect=fake_run), \
                 patch("JunctionRepair.target_boundary", side_effect=ValueError("Overlap cut is outside the original flank alignment")):
                hit, reason = verifier(cand, lv, rv, root)
                self.assertIsNone(hit)
                self.assertEqual(reason, "unresolved_original_overlap_cut")
                # Re-evaluating the same rejected candidate (rewriting originals.fa with fresh mtime) must reuse boundaries.paf cleanly!
                hit2, reason2 = verifier(cand, lv, rv, root)
            self.assertIsNone(hit2)
            self.assertEqual(reason2, "unresolved_original_overlap_cut")
            self.assertEqual(len(calls), 1)

    def test_align_window_slices_screen_ref_and_preserves_full_exact_ref(self):
        import io
        import subprocess
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            verifier, _, _, _, _, _ = self._make_overlap_fixture(root)
            ref = root / "protected.fa"
            full_seq = "A" * 50000 + "C" * 10000 + "G" * 50000
            ref.write_text(">protected\n" + full_seq + "\n")
            reads = root / "reads.fa"
            reads.write_text(">r_win\n" + "C" * 2000 + "\n>r_sine\n" + "C" * 14000 + "\n>r_far\n" + "G" * 2000 + "\n")
            seen = {"screen_len": None, "exact_ref": None, "cand_ids": []}

            class FakePopen:
                def __init__(self, cmd, stdout=None, stderr=None, text=True):
                    target = Path(cmd[-2])
                    lines = [l.strip() for l in target.read_text().splitlines() if l.strip() and not l.startswith(">")]
                    seen["screen_len"] = len("".join(lines))
                    self.stdout = io.StringIO(
                        "r_win\t2000\t0\t2000\t+\tprotected\t14000\t2000\t4000\t2000\t2000\t60\n"
                        "r_sine\t14000\t6720\t7312\t-\tprotected\t14000\t5000\t5592\t556\t593\t60\n"
                    )
                def __enter__(self):
                    return self
                def __exit__(self, *args):
                    return False
                def wait(self):
                    return 0

            valid_cs = self._paf_row("r_win", 2000, 0, 2000, len(full_seq), 50000, 52000, 2000, 2000, mapq=60, tp="P", cs=":2000")
            def fake_run(cmd, stdout=None, stderr=None, check=False):
                seen["exact_ref"] = Path(cmd[-2])
                seen["cand_ids"] = [l[1:].strip() for l in Path(cmd[-1]).read_text().splitlines() if l.startswith(">")]
                stdout.write(valid_cs.encode())
                return subprocess.CompletedProcess(cmd, 0)

            out_dir = root / "win_test"
            out_dir.mkdir()
            out_dir2 = root / "win_test_pair2"
            out_dir2.mkdir()
            with patch.object(BoundaryVerifier, "WINDOW_SCREEN_THRESHOLD_BYTES", 0), \
                 patch("JunctionRepair.subprocess.Popen", side_effect=FakePopen) as m_popen, \
                 patch("JunctionRepair.subprocess.run", side_effect=fake_run) as m_run:
                paf = verifier._align_window(out_dir, "support-hifi", ref, reads, "map-hifi", (50000, 60000))
                paf2 = verifier._align_window(out_dir2, "support-hifi", ref, reads, "map-hifi", (50000, 60000))
            self.assertEqual(seen["screen_len"], 10000 + 2 * BoundaryVerifier.WINDOW_SCREEN_PAD_BP)
            self.assertEqual(seen["exact_ref"], ref)
            self.assertEqual(seen["cand_ids"], ["r_win"])
            self.assertEqual(m_popen.call_count, 1)
            self.assertEqual(m_run.call_count, 1)
            self.assertEqual(paf.read_bytes(), paf2.read_bytes())
            self.assertFalse((out_dir / "support-hifi.screen_ref.fa.pending").exists())
            self.assertTrue(paf.exists())


if __name__ == "__main__":
    unittest.main()
