import gzip
import json
from pathlib import Path
import random
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from types import SimpleNamespace
from unittest.mock import patch

BIN = Path(__file__).resolve().parents[1] / "bin"
sys.path.insert(0, str(BIN))
from ExtensionFamilies import AttemptResult, Connection, FamilySearch
from GapFillDefaults import defaults
import DirectBridge as db
from FamilyResult import load_result, publish_search, render_family_report_from_data
from OutputRetention import clean_job
from AutoGapfillerPart3 import GapFillingAnalyzer, JobExecutor, JobManager
from AutoGapfillerVisualizer import GapFillingVisualizer


def fasta_records(path):
    records = {}
    key = None
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            key = line[1:].split()[0]
            records[key] = ""
        elif line:
            records[key] += line
    return records


class FamilyResultTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.left, self.right = self.root / "left.fa", self.root / "right.fa"
        self.left.write_text(">left\nAAAACCCC\n")
        self.right.write_text(">right\nCCCCGGGG\n")
        self.job = self.root / "03.gap_filling" / "chr1.gap1.bidirectional"

    def search(self, closed=True):
        search = FamilySearch(self.job, [("L", "rightward", self.left), ("R", "leftward", self.right)],
                              primary="L", context={"fixture": 1}, max_rounds=0)
        def compare(a, b):
            return [Connection("L", 0, "R", 0, 100, 4, 0, 4, 8, 0, 4)] if closed else []
        search.run(lambda f, d: self.fail("zero budget cannot extend"), compare)
        return search

    def assert_agp_reconstructs_fasta(self, directory, result):
        components = fasta_records(directory / "family-components.fa")
        reconstructed = {}
        for row in (directory / "process.agp").read_text().splitlines():
            obj, start, end, part, kind, component, first, last, orientation = row.split("\t")
            self.assertEqual((kind, orientation), ("W", "+"))
            sequence = components[component][int(first)-1:int(last)]
            self.assertEqual(len(sequence), int(end)-int(start)+1)
            existing = reconstructed.get(obj, "")
            self.assertEqual(len(existing)+1, int(start))
            reconstructed[obj] = existing + sequence
        self.assertEqual(reconstructed, fasta_records(directory / result["final_sequence"]))

    def test_closed_publication_and_agp_reconstruct_exact_sequence(self):
        result = publish_search(self.search())
        self.assertEqual(list(fasta_records(self.job / result["final_sequence"]).values()), ["AAAACCCCGGGG"])
        self.assertEqual((result["status"], result["gap_length"]), ("closed", -4))
        self.assert_agp_reconstructs_fasta(self.job, result)
        self.assertEqual(load_result(self.job), result)
        self.assertIn("L/0", (self.job / "family-report.html").read_text())

    def test_unclosed_publication_keeps_two_separate_sequences(self):
        result = publish_search(self.search(False))
        self.assertEqual(len(fasta_records(self.job / result["final_sequence"])), 2)
        self.assertIsNone(result["gap_length"])
        self.assertIsNone(result["winner"])
        self.assertNotIn("GAP can be closed!", (self.job / "process.log").read_text())
        self.assert_agp_reconstructs_fasta(self.job, result)

    def test_result_resume_reuses_verified_outputs(self):
        search = self.search()
        result = publish_search(search)
        path = self.job / result["final_sequence"]
        stamp = path.stat().st_mtime_ns
        self.assertEqual(publish_search(search), result)
        self.assertEqual(path.stat().st_mtime_ns, stamp)

    def test_corruption_is_not_success_even_if_log_claims_closed(self):
        search = self.search()
        result = publish_search(search)
        (self.job / result["final_sequence"]).write_text(">wrong\nNNNN\n")
        with self.assertRaisesRegex(ValueError, "artifact changed"):
            load_result(self.job)
        with self.assertRaises(ValueError):
            publish_search(search)
        executor = JobExecutor.__new__(JobExecutor)
        self.assertFalse(executor._check_job_success(self.job))

    def test_auto_analyzer_uses_manifest_not_single_side_log_rounds(self):
        result = publish_search(self.search())
        gap = {"chromosome": "chr1", "gap_id": "gap1", "left": None, "right": None,
               "bidirectional": {"job_dir": self.job, "job_name": self.job.name},
               "gap_info": {"start": 9, "end": 12, "left_len": 8, "right_len": 8, "gap_len": 4}}
        analyzer = GapFillingAnalyzer(self.root)
        analyzed = analyzer._analyze_single_gap(gap)
        self.assertTrue(analyzed["filled"])
        self.assertEqual((analyzed["fill_direction"], analyzed["report_direction"]), ("bidirectional", "bidirectional"))
        self.assertEqual((analyzed["rounds"], analyzed["fill_length"]), (0, -4))
        self.assertEqual(analyzed["final_sequence_file"], str(self.job / result["final_sequence"]))
        self.assertEqual((analyzed["replace_start"], analyzed["replace_end"]), (0, 19))
        from AutoGapfillerPart4 import GenomeIntegrator
        integrator = GenomeIntegrator.__new__(GenomeIntegrator)
        original = "AAAACCCC" + "N" * 4 + "CCCCGGGG"
        filled = (self.job / result["final_sequence"]).read_text().splitlines()[1]
        self.assertEqual(integrator._build_new_sequence(original, [analyzed], "chr1"), filled)
        internal = dict(analyzed, replace_start=2, replace_end=21)
        self.assertEqual(integrator._build_new_sequence("TT" + original + "AA", [internal], "chr1"),
                         "TT" + filled + "AA")

    def test_auto_job_generation_creates_one_job_without_flag(self):
        manager = JobManager.__new__(JobManager)
        manager.output_dir = self.root / "jobs"
        manager.output_dir.mkdir()
        manager.degap_script = BIN / "DEGAP.py"
        manager.degap_params = {"hifi": str(self.left), **defaults(gapfill=True)}
        manager.job_dirs = []
        with patch.object(manager, "_create_symlinks"), patch.object(manager, "_copy_flanking_sequences"):
            manager._create_working_directories({"chr1": {"count": 1, "gaps": [{"id": "gap1"}]}})
        self.assertEqual(len(manager.job_dirs), 1)
        job = manager.job_dirs[0]
        self.assertEqual(job["direction"], "bidirectional")
        script = (Path(job["job_dir"]) / "run.sh").read_text()
        self.assertNotIn("--flag", script)
        self.assertIn("--MaximumExtensionRound 20", script)
        self.assertIn("--MaximumExtensionLength 500000", script)
        from AutoGapfillerPart3 import JobExecutor
        executor = JobExecutor.__new__(JobExecutor)
        executor.job_config = {"jobs": manager.job_dirs}
        executor.job_list = []
        executor.workers = 1
        with patch.object(executor, "_is_job_completed", side_effect=AssertionError("must revalidate family job")):
            self.assertEqual(executor._collect_jobs(), 1)
        self.assertEqual(executor.job_list[0]["job"]["direction"], "bidirectional")
        self.assertFalse(executor.job_list[0]["has_right"])

    def test_auto_report_rebases_family_artifact_links(self):
        publish_search(self.search(False))
        visualizer = GapFillingVisualizer.__new__(GapFillingVisualizer)
        visualizer.main_output_dir = self.root
        visualizer.output_dir = self.root / "reports"
        visualizer.output_dir.mkdir()
        visualizer.gap_filling_results = {"gaps": [{"chromosome": "chr1", "gap_id": "gap1", "filled": False,
                                                   "fill_direction": "none", "report_direction": "bidirectional"}]}
        visualizer._copy_subtask_reports()
        copied = visualizer.output_dir / "chr1.gap1.bidirectional.html"
        for link in re.findall(r'href="([^"]+)"', copied.read_text()):
            self.assertTrue((copied.parent / link).exists(), link)

    def test_direct_bridge_publication_renders_visual_svg_report_and_rebases_links(self):
        candidate = {"seq": "TTTT", "length": 4}
        evidence = {
            "bridge_method": "external_contig_bridge",
            "support_reads": 0,
            "confidence_tier": "assembly_dual_anchor",
            "selection_reason": "best dual anchor",
            "source": {
                "id": "ext_ctg_1",
                "platform": "external",
                "strand": "+",
                "start": 8,
                "end": 12,
                "length": 4,
                "anchors": [
                    {"bp": 8, "identity": 1.0, "mapq": 60, "strand": "+", "clip": 0, "clip_mode": "exact",
                     "cut": 8, "query": [0, 8], "target": [0, 8], "cigar": "8="},
                    {"bp": 8, "identity": 1.0, "mapq": 60, "strand": "+", "clip": 0, "clip_mode": "exact",
                     "cut": 12, "query": [12, 20], "target": [0, 8], "cigar": "8="},
                ],
            },
            "alternative_candidates": [],
        }
        result = publish_search(self.search(False), bridge=(candidate, evidence))
        self.assertEqual(load_result(self.job), result)
        html = (self.job / "family-report.html").read_text()
        self.assertIn("chr1.gap1", html)
        self.assertIn('class="fr-status-plate is-closed"', html)
        self.assertIn('data-lang-switch', html)
        self.assertIn('data-theme-toggle="1"', html)
        self.assertIn("<svg", html)
        self.assertIn("ext_ctg_1", html)
        self.assertIn("Alignment coordinates", html)
        self.assertNotIn("Raw bridge evidence (JSON)", html)
        self.assertNotIn("Sequence history &amp; SHA-256", html)
        self.assertNotIn('class="overlap-bridge"', html)
        visualizer = GapFillingVisualizer.__new__(GapFillingVisualizer)
        visualizer.main_output_dir = self.root
        visualizer.output_dir = self.root / "reports_bridge"
        visualizer.output_dir.mkdir()
        visualizer.gap_filling_results = {"gaps": [{"chromosome": "chr1", "gap_id": "gap1", "filled": True,
                                                   "fill_direction": "bidirectional", "report_direction": "bidirectional"}]}
        visualizer._copy_subtask_reports()
        copied = visualizer.output_dir / "chr1.gap1.bidirectional.html"
        hrefs = re.findall(r'href="([^"]+)"', copied.read_text())
        self.assertGreaterEqual(len(hrefs), 3)
        for link in hrefs:
            self.assertTrue((copied.parent / link).exists(), link)

    def test_manifest_metadata_corruption_rejected(self):
        publish_search(self.search())
        path = self.job / "family-result.json"
        result = json.loads(path.read_text())
        result["total_rounds"] = 999
        path.write_text(json.dumps(result))
        with self.assertRaisesRegex(ValueError, "manifest"):
            load_result(self.job)


@unittest.skipUnless(all(shutil.which(t) for t in ("nucmer", "delta-filter", "show-coords")), "MUMmer required")
class PublicGapFillerTests(unittest.TestCase):
    def test_gapfiller_routes_to_families_and_resumes_zero_round_direct_closure(self):
        from Bio import SeqIO
        from GapFiller import GapFiller
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            rng = random.Random(193)
            truth = "".join(rng.choices("ACGT", k=22000))
            left, right, reads = root / "left.fa", root / "right.fa", root / "reads.fa"
            left.write_text(">left\n" + truth[:17000] + "\n")
            right.write_text(">right\n" + truth[5000:] + "\n")
            reads.write_text(">read\n" + truth + "\n")
            index = SeqIO.index(str(reads), "fasta")
            self.addCleanup(index.close)
            out = root / "gap"
            params = ["gapfiller", 2, 1, str(reads), str(out), str(left), str(right), "right", 500,
                      None, None, 0, 0, "hifi", None, index, 22000, 15000, None, None, None]
            gap = GapFiller(params, [41, 4, False])
            self.assertEqual(gap.Elongation.search.primary, "L")
            self.assertEqual(gap.Elongation.status, "closed")
            self.assertEqual(gap.Elongation.roundNum, 0)
            self.assertEqual(list(fasta_records(gap.Elongation.finalSeq).values()), [truth])
            again = GapFiller(params, [41, 4, False])
            self.assertEqual(again.Elongation.result, gap.Elongation.result)
            self.assertFalse((out / "process").exists())

    def test_cli_flag_is_ignored_with_notice(self):
        result = subprocess.run([sys.executable, str(BIN / "DEGAP.py"), "--flag", "right", "--help"],
                                capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("--flag is deprecated and ignored", result.stdout)

    def test_legacy_cli_output_rejected_before_preparation(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            old = root / "checkpoint.info"
            old.write_text("round:7")
            result = subprocess.run([sys.executable, str(BIN / "DEGAP.py"), "--mode", "gapfiller", "--out", str(root)],
                                    capture_output=True, text=True)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("Legacy single-sided output", result.stderr)
            self.assertEqual(list(root.iterdir()), [old])
            self.assertEqual(old.read_text(), "round:7")


# Dm lengths are vote metadata from the brief, not archived-read replays.
def row(name, length, mq=53):
    return dict(id=name, platform='ont', length=length, anchors=[dict(bp=3500, identity=.99, mapq=mq)] * 2,
                seq='A' * min(max(0, length), 633), molecule_id=name)


def dm_rows(w=4, n=28, mq=53):
    counts = [4] + [2] * 4 + [1] * 16 if (w, n) == (4, 28) else [w] + [1] * (n - w)
    rows = []
    for i, count in enumerate(counts):
        length = 83888 if i == len(counts) - 1 else round(633 * 1.2 ** i)
        for j in range(count):
            m = row(f'm{i}-{j}', length, mq)
            if j:
                m['seq'] = m['seq'][:-1] + 'T'
            rows.append(m)
    return rows


class SlippageTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.wings = ['A' * 1000, 'C' * 1000]
        self.base = SimpleNamespace(out=str(self.root), edge=500, thread=1,
                                    seqleft=self.root/'seqleft.fasta', seqright=self.root/'seqright.fasta')
        self.set_wings(self.wings)

    def set_wings(self, wings):
        self.wings = wings
        for path, wing in zip((self.base.seqleft, self.base.seqright), wings):
            path.write_text('>wing\n' + wing + '\n')

    def search(self):
        search = FamilySearch(self.root, [('L', 'rightward', self.base.seqleft), ('R', 'leftward', self.base.seqright)],
                              primary='L', context={'test': True}, max_rounds=0)
        search.run(lambda *args: self.fail('no round expected'), lambda *args: [])
        return search

    def assess(self, rows, method='low_complexity_not_polished', wings=None):
        seed, group, alt = db.choose_reads(rows)
        return db.assess_read_bridge(seed, group, alt, wings or self.wings, seed['seq'], method)

    def final(self, search, rows, method, proposal=None):
        # Inject mapper results at the standalone adapter. Never create a read-scale FASTA.
        pool = self.root/'reads.fa'
        pool.write_text('>placeholder\nACGT\n')
        self.base.reads_info = {'working_ont': pool}
        with patch.object(db, 'scan', return_value={'gap': rows}), patch.object(db, '_seek_record', return_value='ACGT'), \
             patch.object(db, '_recruit_polishing_pointers', return_value={}), \
             patch.object(db, 'polish', side_effect=lambda seed, *args: (proposal or seed['seq'], method)):
            return db.read_bridge(search, self.base, self.wings)

    def mapped(self, rows):
        return [dict(r, record_offset=0, molecule_sha256=db.sha('ACGT')) for r in rows]

    def test_dm_negative_publication_resume_cleanup_summary_and_reports(self):
        search = self.search()
        native_stop = search.status
        self.assertIsNone(self.final(search, self.mapped(dm_rows()), 'low_complexity_not_polished'))
        result = publish_search(search)
        d = result['diagnostic_bridge']
        a = d['assessment']
        self.assertEqual([a[k] for k in ('positive_voters','winner_votes','positive_clusters','singleton_clusters','min_bp','max_bp')],
                         [28, 4, 21, 16, 633, 83888])
        self.assertEqual((a['decision'], a['reason'], a['locus_proof']), ('diagnostic_only', db.SLIPPAGE_REASON, None))
        self.assertEqual((result['status'], result['winner'], result['junction'], result.get('bridge')), (native_stop,None,None,None))
        self.assertNotIn('delivered_insert_sha256', d)
        self.assertNotIn('integration_sequence', result)
        self.assertFalse((self.root/'junction-integration.fa').exists())
        self.assertEqual(len(list(db.fasta(self.root/result['final_sequence']))), 2)
        del search.diagnostic_bridge
        self.assertEqual(publish_search(search), result)
        clean_job(self.root, 1, 'gapfiller')
        self.assertEqual(load_result(self.root), result)
        for report in ((self.root/'family-report.html').read_text(), render_family_report_from_data(result)):
            self.assertIn('Read bridge withheld', report)
            self.assertIn('无法确定重复序列长度', report)
        analyzer = GapFillingAnalyzer(self.root)
        job = {'job_dir': self.root}
        gap = dict(chromosome='chr', gap_id=1, gap_info=dict(start=1001,end=1010,gap_len=10,left_len=1000,right_len=1000),
                   bidirectional=job, left=None, right=None)
        direction = analyzer._analyze_direction(job)
        self.assertEqual(direction['status'], native_stop)
        summary = analyzer._analyze_single_gap(gap)
        for r in (direction, summary):
            self.assertEqual(r['status'], native_stop)
            self.assertEqual(r['diagnostic_bridge'], d)
            self.assertFalse(r['filled'])
            self.assertFalse(r['final_sequence_file'])
        viz = GapFillingVisualizer.__new__(GapFillingVisualizer)
        viz.gap_filling_results = {'project_name':'test', 'gaps':[summary]}
        viz.integration_config = viz.preprocessing_config = {}
        viz.main_output_dir = self.root
        viz.gaps_by_chrom = {'chr': {'gaps':[summary]}}
        html = viz._create_full_html()
        self.assertIn('"read_bridge_withheld":true', html)
        self.assertIn('未填补 · 重复序列长度未确定', html)
        summary.pop('diagnostic_bridge')
        self.assertNotIn('"read_bridge_withheld":true', viz._create_full_html())

    def test_dm_positive_controls_close(self):
        for w,n,method in ((7,23,'anchored_poa'),(5,25,'racon')):
            with self.subTest(method=method), tempfile.TemporaryDirectory(dir=self.root) as out:
                self.root = Path(out)
                self.base.out = str(self.root)
                search = self.search()
                bridge = self.final(search, self.mapped(dm_rows(w,n,60)), method, 'GATTACA')
                result = publish_search(search, bridge=bridge)
                self.assertEqual(load_result(self.root), result)
                a = result['bridge']['assessment']
                self.assertEqual((result['status'], a['decision'], a['winner_votes'], a['positive_voters']), ('closed','pass',w,n))
                self.assertEqual(a['proposal_sha256'], result['bridge']['delivered_insert_sha256'])
                self.assertEqual(a['proposal_sha256'], db.sha('GATTACA'))
                self.assertNotIn('diagnostic_bridge', result)
                self.root = self.root.parent

    def test_integer_boundaries(self):
        for false, true in [((11,2,6,3,10,100),(12,2,6,3,10,100)),
                            ((14,3,6,3,10,100),(15,3,6,3,10,100)),
                            ((15,3,5,3,10,100),(15,3,6,3,10,100)),
                            ((15,3,7,3,10,100),(15,3,6,3,10,100)),
                            ((15,3,6,3,10,99),(15,3,6,3,10,100))]:
            with self.subTest(false=false):
                self.assertFalse(db._severely_dispersed(*false))
                self.assertTrue(db._severely_dispersed(*true))

    def test_wing_unknown_one_trapped_paired_mapq_and_positive_only(self):
        clean = ''.join(random.Random(9).choices('ACGT', k=1000))
        for wings, mq, expected, flags in [([clean, clean],54,'diagnostic_only',[False,False]),
                ([clean,clean],55,'pass',[False,False]), ([clean,'A'*1000],55,'pass',[False,True]),
                (['N'*1000+'A'*999, 'a'*1000],60,'pass',[None, True]),
                (['n'*1000+'c'*1000, 'a'*1000],60,'diagnostic_only',[True, True])]:
            rows = dm_rows(mq=mq) + [row('overlap',-2),row('zero',0)]
            rows[0]['anchors'] = [dict(rows[0]['anchors'][0],mapq=60),dict(rows[0]['anchors'][0],mapq=20)]
            a = self.assess(rows, wings=wings)
            self.assertEqual((a['decision'], a['wing_no_complex_block'], a['best_paired_mapq'],a['positive_voters']),
                             (expected,flags,mq,28))
            self.assertEqual(a['wing_sha256'], [db.sha(x.upper()) for x in wings])

    def test_complexity_threshold_uses_seed_not_final_proposal(self):
        seed, group, alt = db.choose_reads(dm_rows())
        for text, fraction, decision in [('AAAAAAAAAGAGTCTGTAGGGCTGGGGTG',14/25,'pass'),
                                          ('AAAAAAAAAATTTGAAGAGCGGTGCACAT',15/25,'diagnostic_only')]:
            a = db.assess_read_bridge(dict(seed,seq=text), group, alt, self.wings, 'g'*100, 'over_budget_consensus')
            self.assertEqual((a['seed_top10_5mer_fraction'],a['decision'],a['proposal_sha256']),
                             (fraction,decision,db.sha('G'*100)))

    def test_unanimous_fallback_singleton_and_two_alleles(self):
        rows = dm_rows()
        seed, group, _ = db.choose_reads(rows)
        for member in group:
            member['seq'] = seed['seq']
        text, method = db.polish(seed, group, {}, 1, self.root)
        self.assertEqual(method, 'unanimous_full_span_consensus')
        self.assertEqual(self.assess(rows,method)['decision'], 'pass')
        search = self.search()
        rows = [row(str(i), n) for i,n in enumerate([20,20,30,40,50,60,70,80,90,100,120,200])]
        rows[1]['seq'] = 'A'*19 + 'T'
        search.max_length = 200
        self.assertIsNone(self.final(search, self.mapped(rows), 'racon', 'G'*201))
        self.assertEqual(search.diagnostic_bridge['polish_method'], 'over_budget_consensus')
        self.assertEqual(search.diagnostic_bridge['assessment']['proposal_sha256'], db.sha('A'*20))
        for simple in ([row('one',200)], [row(str(i), 200 if i < 8 else 5000) for i in range(16)]):
            self.assertEqual(self.assess(simple)['decision'], 'pass')

    def test_original_id_dedup_and_shuffled_alternatives(self):
        prepared = self.root/'processed_reads'; prepared.mkdir()
        rows = dm_rows() + [row('duplicate', 633)]
        (prepared/'manifest.json').write_text(json.dumps({'normalized_ids':{'ont':'o'}}))
        with gzip.open(prepared/'read_ids.tsv.gz','wt') as f:
            f.write('converted_id\toriginal_id\n')
            for r in rows:
                orig = r['id'] if r['id'] != 'duplicate' else rows[0]['id']
                f.write(f"{r['id']}\torig-{orig} description\n")
        def choose():
            unique = db.original_molecules(rows, self.base)
            self.assertEqual(len(unique), 28)
            return db.choose_reads(unique)
        first = choose(); random.Random(42).shuffle(rows)
        self.assertEqual(first, choose())
        for alt in first[2]:
            self.assertEqual(alt['molecule_ids'], ['orig-'+k for k in alt['molecules']])

    def test_original_id_dedup_resolves_parent_map_from_subtracted_fasta(self):
        conv_dir = self.root / 'converted' / 'abc123'
        sub_dir = conv_dir / 'subtracted' / 'def456'
        sub_dir.mkdir(parents=True)
        parent_fa = conv_dir / 'reads_abc123.fa'
        parent_fa.write_text('>r1\nACGT\n')
        sub_fa = sub_dir / 'filtered_ont.fa'
        sub_fa.write_text('>r1\nACGT\n')
        (sub_dir / 'read-subtraction.json').write_text(
            json.dumps({'parent_fasta': {'path': str(parent_fa)}})
        )
        rows = dm_rows() + [row('duplicate', 633)]
        with gzip.open(conv_dir / 'read_ids.tsv.gz', 'wt') as f:
            f.write('converted_id\toriginal_id\n')
            for r in rows:
                orig = r['id'] if r['id'] != 'duplicate' else rows[0]['id']
                f.write(f"{r['id']}\torig-{orig} description\n")
        prepared = self.root / 'processed_reads'
        prepared.mkdir()
        (prepared / 'ont_reads.fa').symlink_to(sub_fa)
        (prepared / 'manifest.json').write_text(json.dumps({'normalized_ids': {'ont': 'o'}}))
        unique = db.original_molecules(rows, self.base)
        self.assertEqual(len(unique), 28)

    def test_resealed_contradictory_diagnostic_fails_load(self):
        from copy import deepcopy
        from ExtensionFamilies import fingerprint
        search = self.search()
        self.final(search, self.mapped(dm_rows()), 'low_complexity_not_polished')
        result = publish_search(search)
        for mutate in (lambda r: r.update(bridge=r['diagnostic_bridge']),
                       lambda r: r['diagnostic_bridge'].update(delivered_insert_sha256='a' * 64),
                       lambda r: r['diagnostic_bridge']['assessment'].update(positive_voters=29),
                       lambda r: r['diagnostic_bridge']['assessment'].pop('wing_sha256'),
                       lambda r: r['diagnostic_bridge'].update(polish_method='racon')):
            copy = deepcopy(result); del copy['payload_sha256']; mutate(copy)
            copy['payload_sha256'] = fingerprint(copy)
            (self.root/'family-result.json').write_text(json.dumps(copy))
            with self.assertRaises(ValueError):
                load_result(self.root)

    def test_legacy_unassessed_read_bridge_loads_without_new_authority(self):
        search = self.search()
        bridge = self.final(search, self.mapped([row('one',30)]), 'no_independent_polishing_reads')
        del bridge[1]['assessment']
        result = publish_search(search, bridge=bridge)
        self.assertEqual(result, load_result(self.root))
        self.assertNotIn('Read bridge withheld', render_family_report_from_data(result))
        self.assertNotIn('diagnostic_bridge', result)
        self.assertTrue(GapFillingAnalyzer(self.root)._analyze_direction({'job_dir':self.root})['filled'])

    def test_job_coordinates_are_zero_based_half_open(self):
        mgr = JobManager.__new__(JobManager)
        mgr.output_dir = self.root; mgr.degap_script = Path('bin/DEGAP.py'); mgr.degap_params = {}; mgr.job_dirs = []
        mgr.gap_config = {'genome_file':'genome.fa'}
        with patch.object(mgr, '_create_symlinks'), patch.object(mgr, '_copy_flanking_sequences'):
            mgr._create_working_directories({'chr': {'count':1,'gaps':[dict(id='g',start=1001,end=1100,internal_islands=[{}])]}})
        locus = json.loads((Path(mgr.job_dirs[0]['job_dir'])/'bridge-locus.json').read_text())
        self.assertEqual(locus, dict(chromosome='chr',gap_span0=[1000,1100],internal_islands=True,certify_locus=False))


if __name__ == "__main__":
    unittest.main()
