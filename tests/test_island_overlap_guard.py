import hashlib
import json
import random
import shutil
import subprocess
import sys
import tempfile
import tracemalloc
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
BIN = ROOT / "bin"
if str(BIN) not in sys.path:
    sys.path.insert(0, str(BIN))

CGAT_TOOLS = Path("/home/xbzhang/CGAT/GPM2.0/server/tools")


def _dna(rng, length):
    return "".join(rng.choices("ACGT", k=length))


def _mutate_snps(seq, step=120, start=100):
    arr = list(seq)
    for i in range(start, len(arr) - 100, step):
        arr[i] = "C" if arr[i] != "C" else "G"
    return "".join(arr)


def _write_family_publication(job_dir, *, closed, left_seq, right_seq, insert_seq="", overlap_trim=0,
                              bridge=None, status=None, total_rounds=1):
    """Create a schema-valid sealed DEGAP family-result.json and integration FASTA."""
    from JunctionRepair import POLICY

    def sha256_file(path):
        return hashlib.sha256(Path(path).read_bytes()).hexdigest()

    job_dir = Path(job_dir)
    job_dir.mkdir(parents=True, exist_ok=True)
    name = job_dir.name
    final_name = f"{name}.final.fa"
    if closed:
        mode = "overlap" if overlap_trim > 0 else "gap"
        delivered = (left_seq + right_seq[overlap_trim:]) if overlap_trim else (left_seq + insert_seq + right_seq)
        (job_dir / final_name).write_text(f">{name}\n{delivered}\n")
        (job_dir / "junction-integration.fa").write_text(f">integration\n{'' if overlap_trim else insert_seq}\n")
        junction = {
            "mode": mode,
            "policy": POLICY,
            "gap_length": -overlap_trim if overlap_trim else len(insert_seq),
            "left_replace_bases": 0,
            "right_replace_bases": overlap_trim if overlap_trim else 0,
            "overlap_trim": overlap_trim,
            "flank_length_delta": 0,
            "flanks": {},
            "repairs": [],
            "warnings": [],
        }
        (job_dir / "junction-evidence.json").write_text(json.dumps({"junction": junction}, indent=2))
    else:
        (job_dir / final_name).write_text(f">{name}\n{left_seq}\n")
        junction = None
    (job_dir / "family-components.fa").write_text(f">left\n{left_seq}\n>right\n{right_seq}\n")
    (job_dir / "process.agp").write_text(f"{name}\t1\t{len(left_seq)}\t1\tW\tleft\t1\t{len(left_seq)}\t+\n")
    (job_dir / "process.log").write_text("family log\n")
    (job_dir / "process.summary").write_text("summary\n")
    (job_dir / "family-report.html").write_text("<html></html>\n")
    (job_dir / "connection-diagnostics.json").write_text("[]\n")

    artifact_names = [
        final_name,
        "family-components.fa",
        "process.agp",
        "process.log",
        "process.summary",
        "family-report.html",
        "connection-diagnostics.json",
    ]
    if closed:
        artifact_names.extend(["junction-integration.fa", "junction-evidence.json"])
    artifacts = {fname: sha256_file(job_dir / fname) for fname in artifact_names}

    payload = {
        "schema": "degap-family-result-v1",
        "status": "closed" if closed else (status or "exhausted"),
        "final_sequence": final_name,
        "integration_sequence": "junction-integration.fa" if closed else None,
        "junction": junction,
        "winner": (
            {
                "left_family": "L",
                "right_family": "R",
                "left_version": 0,
                "right_version": 0,
                **({"bridge_method": bridge["bridge_method"]} if bridge else {}),
            }
            if closed
            else None
        ),
        "families": [
            {"key": "L", "stop_reason": None if closed else (status or "exhausted")},
            {"key": "R", "stop_reason": None if closed else (status or "exhausted")},
        ],
        "total_rounds": total_rounds,
        "gap_length": (-overlap_trim if overlap_trim else len(insert_seq)) if closed else 0,
        "artifacts": artifacts,
        "anchor_retries": [],
        "connection_diagnostics": [],
    }
    if bridge is not None:
        payload["bridge"] = bridge
    digest = hashlib.sha256(json.dumps(payload, sort_keys=True, allow_nan=False).encode()).hexdigest()
    payload["payload_sha256"] = digest
    (job_dir / "family-result.json").write_text(json.dumps(payload, indent=2))
    return payload


class Pillar1JunctionOverlapGuardTests(unittest.TestCase):
    """Pillar 1(a-b): All-round negative-overlap guard in JunctionRepair.BoundaryVerifier."""

    @staticmethod
    def _paf_row(name, qlen, qs, qe, tname, tlen, ts, te, matches, block, mapq=60, tp="P", cs=None):
        cols = [
            name, str(qlen), str(qs), str(qe), "+", tname,
            str(tlen), str(ts), str(te), str(matches), str(block), str(mapq),
        ]
        if tp is not None:
            cols.append(f"tp:A:{tp}")
        if cs is not None:
            cols.append(f"cs:Z:{cs}")
        return "\t".join(cols) + "\n"

    def _run_verifier(self, root, left_orig, right_orig, *, left_ext=None, right_ext=None,
                      left_ver=0, right_ver=0, trim=3000, requires_seam=True, internal_islands=False):
        from ExtensionFamilies import Connection, Version
        from JunctionRepair import BoundaryVerifier

        lp0 = root / "L0.fa"
        rp0 = root / "R0.fa"
        lp0.write_text(f">L0\n{left_orig}\n")
        rp0.write_text(f">R0\n{right_orig}\n")
        lp = lp0 if left_ext is None else (root / f"L{left_ver}.fa")
        rp = rp0 if right_ext is None else (root / f"R{right_ver}.fa")
        if left_ext is not None:
            lp.write_text(f">L{left_ver}\n{left_ext}\n")
        if right_ext is not None:
            rp.write_text(f">R{right_ver}\n{right_ext}\n")
        hifi = root / "hifi.fa"
        hifi.write_text(f">h1\n{left_orig[:2000]}\n")
        lv = Version.capture("L", left_ver, lp)
        rv = Version.capture("R", right_ver, rp)
        l_seq = left_orig if left_ext is None else left_ext
        r_seq = right_orig if right_ext is None else right_ext
        # Draft constructed by joined_sequence: l_seq[:left_end] + r_seq[right_end:]
        # With overlap = trim: draft_len = len(left_orig) + len(right_orig) - trim
        cand = Connection(
            "L", left_ver, "R", right_ver, 100.0, trim, 0,
            len(l_seq) - trim, len(l_seq), 0, trim,
            {"requires_seam_read_support": requires_seam},
        )
        base = SimpleNamespace(
            thread=1,
            reads_info={"working_hifi": str(hifi)},
            internal_islands=internal_islands,
        )
        verifier = BoundaryVerifier(
            base,
            [("L", "rightward", str(lp0)), ("R", "leftward", str(rp0))],
            root / "junctions",
        )
        verifier.tool = "/fake/minimap2"
        verifier.tool_hash = "fake-tool-hash"

        draft_len = len(l_seq) + len(r_seq) - trim
        # L aligns [0..len(left_orig)], R aligns [len(left_orig)-trim .. len(left_orig)-trim+len(right_orig)]
        # so left_cut = len(left_orig) > right_cut = len(left_orig) - trim, and trim = target_boundary(R, left_cut).
        boundaries_paf = (
            self._paf_row(
                "L", len(left_orig), 0, len(left_orig), "draft", draft_len,
                0, len(left_orig), len(left_orig), len(left_orig),
                cs=f":{len(left_orig)}",
            )
            + self._paf_row(
                "R", len(right_orig), 0, len(right_orig), "draft", draft_len,
                len(left_orig) - trim, len(left_orig) - trim + len(right_orig),
                len(right_orig), len(right_orig),
                cs=f":{len(right_orig)}",
            )
        )
        seam_len = min(draft_len, 30000)
        seam_rel = min(len(left_orig), 15000)
        seam_paf = (
            self._paf_row("h1", 2000, 0, 2000, "seam", seam_len, seam_rel - 1000, seam_rel + 1000, 1980, 2000, mapq=60)
            + self._paf_row("h2", 2000, 0, 2000, "seam", seam_len, seam_rel - 900, seam_rel + 1100, 1980, 2000, mapq=60)
        )

        calls = []

        def fake_run(cmd, stdout=None, stderr=None, check=False):
            calls.append(list(cmd))
            qname = Path(cmd[-1]).name
            payload = boundaries_paf if qname == "originals.fa" else seam_paf
            stdout.write(payload.encode())
            return subprocess.CompletedProcess(cmd, 0)

        with patch("JunctionRepair.subprocess.run", side_effect=fake_run):
            hit, reason = verifier(cand, lv, rv, root)
        return hit, reason, calls

    def test_round0_and_roundN_unproven_negative_overlap_rejected_before_seam_alignments(self):
        rng = random.Random(202612101)
        # 02_ZS11 A01 pattern: pure tandem repeat / unrelated overlap of 3,000 bp (no exact match, <8 unique 21-mers)
        monomer = _dna(rng, 177)
        rep_a = (monomer * 20)[:3000]
        rep_b = _mutate_snps(rep_a, step=60, start=20)
        left_orig = _dna(rng, 4000) + rep_a
        right_orig = rep_b + _dna(rng, 4000)

        # Round 0 (L v0 vs R v0)
        with tempfile.TemporaryDirectory() as tmp:
            hit, reason, calls = self._run_verifier(
                Path(tmp), left_orig, right_orig, left_ver=0, right_ver=0, trim=3000, requires_seam=True
            )
            self.assertIsNone(hit)
            self.assertEqual(reason, "unproven_original_overlap")
            # Only 1 minimap2 call (originals.fa -> boundaries); ZERO seam-hifi / seam-ont calls!
            self.assertEqual(len(calls), 1)
            self.assertEqual(Path(calls[0][-1]).name, "originals.fa")

        # Round N (L v2 vs R v1)
        with tempfile.TemporaryDirectory() as tmp:
            hit, reason, calls = self._run_verifier(
                Path(tmp), left_orig, right_orig,
                left_ext=left_orig, right_ext=right_orig,
                left_ver=2, right_ver=1, trim=3000, requires_seam=True,
            )
            self.assertIsNone(hit)
            self.assertEqual(reason, "unproven_original_overlap")
            self.assertEqual(len(calls), 1)
            self.assertEqual(Path(calls[0][-1]).name, "originals.fa")

    def test_genuine_exact_and_homologous_negative_overlaps_still_accepted(self):
        rng = random.Random(202612102)
        ov = _dna(rng, 3000)
        u_l, u_r = _dna(rng, 4000), _dna(rng, 4000)

        # 1) Exact original overlap
        with tempfile.TemporaryDirectory() as tmp:
            hit, reason, calls = self._run_verifier(
                Path(tmp), u_l + ov, ov + u_r, trim=3000, requires_seam=True
            )
            self.assertIsNotNone(hit, reason)
            self.assertEqual(reason, "eligible_connection")
            self.assertEqual(len(calls), 2)  # boundaries + seam-hifi

        # 2) Genuine homologous overlap (~99% identity with unique 21-mers)
        ov_hom = _mutate_snps(ov, step=140, start=100)
        with tempfile.TemporaryDirectory() as tmp:
            hit, reason, calls = self._run_verifier(
                Path(tmp), u_l + ov, ov_hom + u_r, trim=3000, requires_seam=True
            )
            self.assertIsNotNone(hit, reason)
            self.assertEqual(reason, "eligible_connection")
            self.assertEqual(len(calls), 2)

        # 3) Exact overlap on a merged short-island gap MUST be rejected before seam alignment
        with tempfile.TemporaryDirectory() as tmp:
            hit, reason, calls = self._run_verifier(
                Path(tmp), u_l + ov, ov + u_r, trim=3000, requires_seam=True, internal_islands=True
            )
            self.assertIsNone(hit)
            self.assertEqual(reason, "overlap_cannot_preserve_internal_island")
            self.assertEqual(len(calls), 1)

    def test_short_island_flank_interior_anchor_and_read_support(self):
        from JunctionRepair import POLICY, has_interior_anchor, read_support

        # 2,330 bp short island on L, 500 bp gap, 6,000 bp long flank on R.
        rng = random.Random(202612103)
        left_seq = _dna(rng, 2330)
        gap_seq = _dna(rng, 500)
        right_seq = _dna(rng, 6000)
        ref = left_seq + gap_seq + right_seq

        # Previously length - 2000 = 330 < 500 caused has_interior_anchor to ALWAYS fail on a 2,330 bp wing!
        rec_l = {"qs": 0, "qe": 2200, "ops": [("=", 2200, 2200, "", "")]}
        self.assertTrue(has_interior_anchor(rec_l, "L", 2330, POLICY))
        # Must still reject a read aligned only in the outer repair window (not >=500 bp into the 1,000 bp core).
        rec_weak = {"qs": 600, "qe": 2200, "ops": [("=", 1600, 1600, "", "")]}
        self.assertFalse(has_interior_anchor(rec_weak, "L", 2330, POLICY))

        # read_support on a 2,330 bp left flank must accept spanning reads anchored >=500 bp into the 1,000 bp core.
        edit_pos = 2000
        orig_base = left_seq[edit_pos]
        alt_base = "A" if orig_base != "A" else "T"
        edit = {"start0": edit_pos, "end0": edit_pos + 1, "original": orig_base, "proposed": alt_base}
        ops = [
            ("=", edit_pos - 100, edit_pos - 100, "", ""),
            ("X", 1, 1, orig_base, alt_base),
            ("=", 599, 599, "", ""),
        ]
        records = [
            (
                "hifi",
                {
                    "name": f"r{i}",
                    "primary": True,
                    "strand": "+" if i % 2 == 0 else "-",
                    "mapq": 60,
                    "identity": 0.99,
                    "ts": 100,
                    "te": edit_pos + 600,
                    "ops": ops,
                },
            )
            for i in range(6)
        ]
        res = read_support(ref, [edit], records, side="L", left_length=len(left_seq), gap_length=len(gap_seq))
        self.assertEqual(len(res), 1)
        self.assertEqual(res[0]["status"], "accepted")
        self.assertEqual(res[0]["alt_reads"], 6)


class Pillar1DirectBridgeGuardAndShortFlankTests(unittest.TestCase):
    """Pillar 1(c) & Pillar 2(d): DirectBridge overlap proof, conflict guard, and short-island wings."""

    def test_wing_minimizer_bounds_not_weakened(self):
        import DirectBridge as db
        self.assertEqual(db.WING_MINIMIZER_BOUNDS, "40,50")

    def test_satellite_negative_overlap_rejected_like_cgat_admission(self):
        """06_Mishima-AB NC_141022.1 regression: 177 bp satellite (~1,873 bp) has <8 unique 21-mers."""
        import DirectBridge as db

        rng = random.Random(202612104)
        sat177 = _dna(rng, 177)
        left_sat = (sat177 * 12)[:1871]
        right_sat = (sat177 * 12)[:1875]
        # Slight SNP so not exact match, mimicking NC_141022.1 (left_overlap=1871, right_trim=1875)
        right_sat = right_sat[:900] + ("A" if right_sat[900] != "A" else "T") + right_sat[901:]
        self.assertFalse(db.homologous_overlap(left_sat, right_sat))
        self.assertFalse(db.verified_original_overlap("G" * 5000 + left_sat, right_sat + "C" * 5000, 1875, 1871))

        # Genuine unique sequence with SNPs still passes both homologous_overlap and verified_original_overlap
        uniq = _dna(rng, 1875)
        uniq_mut = _mutate_snps(uniq, step=110, start=80)
        self.assertTrue(db.homologous_overlap(uniq, uniq_mut))
        self.assertTrue(db.verified_original_overlap(_dna(rng, 3000) + uniq, uniq_mut + _dna(rng, 3000), 1875, 1875))

    def test_negative_overlap_read_bridge_withheld_when_positive_clusters_contradict(self):
        """06_Mishima-AB NC_141022.1 regression: 1 negative HiFi read vs 4 positive ONT clusters -> None."""
        import DirectBridge as db

        rng = random.Random(202612105)
        ov = _dna(rng, 1875)
        left_wing = _dna(rng, 5000) + ov
        right_wing = ov + _dna(rng, 5000)

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            lpath = root / "seqleft.fasta"
            rpath = root / "seqright.fasta"
            lpath.write_text(f">L\n{left_wing}\n")
            rpath.write_text(f">R\n{right_wing}\n")
            hifi_pool = root / "hifi_reads.fa"
            ont_pool = root / "ont_reads.fa"
            neg_read = left_wing + right_wing[1875:]
            hifi_pool.write_text(f">hf_neg\n{neg_read}\n")
            pos_reads = [
                ("ont1", left_wing + _dna(rng, 8100) + right_wing),
                ("ont2", left_wing + _dna(rng, 13000) + right_wing),
                ("ont3", left_wing + _dna(rng, 18000) + right_wing),
                ("ont4", left_wing + _dna(rng, 35500) + right_wing),
            ]
            ont_pool.write_text("".join(f">{k}\n{s}\n" for k, s in pos_reads))

            # Construct plan rows matching the 1 negative HiFi read + 4 positive ONT clusters.
            def _make_plan_row(rid, plat, mol_seq, length, *, right_trim=None, left_overlap=None):
                a_len = len(left_wing)
                if length < 0:
                    start, end = a_len + length, a_len
                    seq = mol_seq[start:end]
                else:
                    start, end = a_len, a_len + length
                    seq = mol_seq[start:end]
                row = {
                    "id": rid,
                    "platform": plat,
                    "start": start,
                    "end": end,
                    "strand": "+",
                    "length": length,
                    "sha256": db.sha(seq),
                    "anchors": [
                        {"bp": 4500, "mapq": 60, "identity": 0.99, "clip": 0, "clip_mode": "exact"},
                        {"bp": 4500, "mapq": 60, "identity": 0.99, "clip": 0, "clip_mode": "exact"},
                    ],
                    "record_offset": 0,
                    "molecule_sha256": db.sha(mol_seq),
                    "molecule_length": len(mol_seq),
                }
                if right_trim is not None:
                    row["right_trim"] = right_trim
                    row["left_overlap"] = left_overlap
                return row

            # Compute exact record offsets in ont_reads.fa
            ont_offsets = {k: off for k, _, off in db.located_fasta(ont_pool)}
            candidates = [_make_plan_row("hf_neg", "hifi", neg_read, -1875, right_trim=1875, left_overlap=1875)]
            for k, s in pos_reads:
                r = _make_plan_row(k, "ont", s, len(s) - len(left_wing) - len(right_wing))
                r["record_offset"] = ont_offsets[k]
                candidates.append(r)

            plan_path = root / "read-bridge-plan.json"
            plan_path.write_text(json.dumps({
                "schema": "degap-read-bridge-plan-v2",
                "wings": [db.sha(left_wing), db.sha(right_wing)],
                "pools": {
                    "hifi": db._pool_binding(hifi_pool),
                    "ont": db._pool_binding(ont_pool),
                },
                "candidates": candidates,
                "polishing_reads": [],
            }))
            (root / "processed_reads").mkdir()
            (root / "processed_reads" / "hifi_reads.fa").symlink_to(hifi_pool)
            (root / "processed_reads" / "ont_reads.fa").symlink_to(ont_pool)

            search = SimpleNamespace(winner=None, status="round_limit", families={}, max_length=500000)
            base = SimpleNamespace(
                out=str(root),
                seqleft=str(lpath),
                seqright=str(rpath),
                edge=500,
                thread=1,
                read_bridge_plan=str(plan_path),
            )
            # 1) With 4 contradicting positive ONT clusters -> MUST return None (no false deletion, no invalid diagnostic_bridge)
            out = db.read_bridge(search, base, (left_wing, right_wing))
            self.assertIsNone(out)
            self.assertIsNone(getattr(search, "diagnostic_bridge", None))

            # 2) Without contradicting positive clusters -> genuine exact negative overlap STILL passes!
            plan_uncontested = json.loads(plan_path.read_text())
            plan_uncontested["candidates"] = [candidates[0]]
            plan_path.write_text(json.dumps(plan_uncontested))
            out_ok = db.read_bridge(search, base, (left_wing, right_wing))
            self.assertIsNotNone(out_ok)
            self.assertEqual(out_ok[0]["length"], -1875)

    @unittest.skipUnless(shutil.which("minimap2"), "minimap2 required")
    def test_short_island_wing_bridging_preserves_long_flank_discipline(self):
        """Pillar 2(d): 2,395 bp short island on R + 6,000 bp long flank on L bridges cleanly."""
        import DirectBridge as db

        rng = random.Random(202612106)
        long_left = _dna(rng, 6000)
        short_island = _dna(rng, 2395)
        insert_seq = _dna(rng, 1800)
        # Bridging read spans full 6 kb left + 1.8 kb gap + 2,395 bp island (minus 80 bp outer end)
        read_seq = long_left + insert_seq + short_island[:-80]

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            pool = root / "reads.fa"
            pool.write_text(f">r_span\n{read_seq}\n")
            found = db.scan(pool, {"gap1": (long_left, short_island)}, "hifi", 500, 500000, 1, root)
            self.assertEqual(len(found["gap1"]), 1)
            cand = found["gap1"][0]
            self.assertEqual(cand["seq"], insert_seq)
            self.assertEqual(cand["anchors"][1].get("wing_len"), 2395)

            # Single strong molecule must pass choose_reads (long flank >=3000, short island >=75% of 2395)
            choice = db.choose_reads(found["gap1"])
            self.assertIsNotNone(choice)
            self.assertEqual(choice[0]["seq"], insert_seq)

            # Short wing < 1,000 bp must still be rejected by project()!
            tiny_wing = _dna(rng, 800)
            tiny_read = long_left + insert_seq + tiny_wing
            pool_tiny = root / "tiny.fa"
            pool_tiny.write_text(f">r_tiny\n{tiny_read}\n")
            found_tiny = db.scan(pool_tiny, {"gap_tiny": (long_left, tiny_wing)}, "hifi", 500, 500000, 1, root)
            self.assertEqual(found_tiny.get("gap_tiny", []), [])

            # Long flank (>3500 bp) with weak <3000 bp anchor must still be rejected by choose_reads for single molecule
            weak_long = dict(
                id="weak", platform="ont", length=100,
                anchors=[
                    {"bp": 2400, "mapq": 60, "identity": 0.99, "clip": 0},
                    {"bp": 2300, "mapq": 60, "identity": 0.99, "clip": 0, "wing_len": 2395},
                ],
            )
            self.assertIsNone(db.choose_reads([weak_long]))


class Pillar2ShortIslandFallbackAndCGATAdmissionTests(unittest.TestCase):
    """Pillar 2(a-c): Part2 constituent metadata + Part3 safe fallback + Part4 integration + CGAT admission."""

    def _setup_pipeline_fixture(self, root, *, island_len=2395, include_normal_gap=True):
        """Create a synthetic genome with a short-island merged gap (+ optional normal gap) and Part1/Part2 outputs."""
        import AutoGapfillerPart2 as part2

        rng = random.Random(202612107 + island_len)
        flank_l = _dna(rng, 6000)
        island = _dna(rng, island_len)
        flank_mid = _dna(rng, 6000)
        flank_r = _dna(rng, 6000)
        # Chr1: [6000 bp L][100 N gap1][island_len bp island][100 N gap2][6000 bp R]
        # optionally + [100 N normal_gap][6000 bp tail]
        if include_normal_gap:
            chr1_seq = flank_l + ("N" * 100) + island + ("N" * 100) + flank_mid + ("N" * 100) + flank_r
        else:
            chr1_seq = flank_l + ("N" * 100) + island + ("N" * 100) + flank_r

        genome_path = root / "genome.fa"
        genome_path.write_text(f">chr1\n{chr1_seq}\n")

        preproc = root / "01.reads_preprocessor"
        (preproc / "processed_reads").mkdir(parents=True)
        (preproc / "preprocessing_config.json").write_text(json.dumps({
            "hifi_stats": {"SeedLength": 6000},
            "ont_stats": {"SeedLength": 6000},
        }))
        # Empty placeholder read files (non-empty only when we need prepared reads)
        detector = part2.GapDetector(str(genome_path), str(root))
        detector.detect()
        return {
            "genome_path": genome_path,
            "chr1_seq": chr1_seq,
            "flank_l": flank_l,
            "island": island,
            "flank_mid": flank_mid,
            "flank_r": flank_r,
            "gap_cfg": json.loads((root / "02.gap_detection" / "gap_detection_config.json").read_text()),
        }

    def _verify_cgat_admission(self, root, genome_path, results_json):
        """Verify accepted filled rows directly against read-only CGAT refinement_admission.py."""
        if not (CGAT_TOOLS / "refinement_admission.py").is_file():
            self.skipTest("CGAT refinement_admission.py not available")
        if str(CGAT_TOOLS) not in sys.path:
            sys.path.insert(0, str(CGAT_TOOLS))
        from post_lgz_degap import IndexedFasta, digest
        from refinement_admission import degap_family_proposal, exclude_conflicts, preserve_joint_sources
        from refinement_path import Gap
        from refinement_sources import FastaCatalog
        from JunctionRepair import POLICY

        # Detect original gaps directly on baseline genome
        chr_seq = "".join(line.strip() for line in genome_path.read_text().splitlines() if not line.startswith(">"))
        gaps = []
        idx = 0
        pos = 0
        while pos < len(chr_seq):
            if chr_seq[pos].upper() == "N":
                end = pos
                while end < len(chr_seq) and chr_seq[end].upper() == "N":
                    end += 1
                idx += 1
                gaps.append(Gap(f"gap-{idx}", "chr1", pos, end))
                pos = end
            else:
                pos += 1

        base_idx_dir = root / "cgat_base_idx"
        base_idx_dir.mkdir(exist_ok=True)
        baseline = IndexedFasta(genome_path, base_idx_dir / "baseline.fa")
        catalog = FastaCatalog(root, root / "cgat_catalog_idx")
        idx_dir = base_idx_dir

        edits = []
        rejected = []
        for i, row in enumerate(results_json["gaps"]):
            if row.get("filled") is not True:
                continue
            cand_path = Path(row["final_sequence_file"])
            manifest = json.loads((cand_path.parent / "family-result.json").read_text())
            full_path = cand_path.parent / manifest["final_sequence"]
            full = IndexedFasta(full_path, idx_dir / f"full-{i}.fa")
            with cand_path.open("rb") as fh:
                header = fh.readline()
                empty = header.startswith(b">") and not fh.read().strip()
            integration = None if empty else IndexedFasta(cand_path, idx_dir / f"int-{i}.fa")
            dataset = f"native_degap_{i}"
            edit, reason = degap_family_proposal(
                row,
                baseline,
                integration,
                full,
                gaps,
                source_dataset=dataset,
                native_job=f"gap-{i}",
                artifact_sha256=digest(cand_path),
                junction_policy=POLICY["version"],
                max_flank_replacement_bp=POLICY["repair_window"],
            )
            self.assertIsNotNone(edit, f"CGAT degap_family_proposal rejected row {row['gap_id']}: {reason}")
            self.assertEqual(reason, "accepted")
            if edit.replacement:
                catalog.register(dataset, edit.replacement["contig"], cand_path, origin="native:degap")
            edits.append(edit)

        edits, conflicts = exclude_conflicts(edits)
        self.assertEqual(conflicts, [], f"CGAT exclude_conflicts rejected edits: {conflicts}")
        accepted, ambiguous = preserve_joint_sources(edits, baseline, catalog, gaps)
        self.assertEqual(ambiguous, [], f"CGAT preserve_joint_sources rejected edits: {ambiguous}")
        return accepted, gaps

    def test_part2_records_constituent_gaps_only_for_merged_short_islands(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fx = self._setup_pipeline_fixture(root, island_len=2395, include_normal_gap=True)
            chr_gaps = fx["gap_cfg"]["gaps_by_chromosome"]["chr1"]["gaps"]
            self.assertEqual(len(chr_gaps), 2)

            merged = chr_gaps[0]
            self.assertEqual(len(merged["internal_islands"]), 1)
            self.assertEqual(merged["internal_islands"][0]["seq"], fx["island"])
            self.assertEqual(len(merged["constituent_gaps"]), 2)
            cg1, cg2 = merged["constituent_gaps"]
            self.assertEqual((cg1["start"], cg1["end"], cg1["gap_len"], cg1["left_len"], cg1["right_len"]),
                             (6001, 6100, 100, 6000, 2395))
            self.assertEqual((cg2["start"], cg2["end"], cg2["gap_len"], cg2["left_len"], cg2["right_len"]),
                             (8496, 8595, 100, 2395, 6000))

            # Normal non-merged gap has ZERO extra metadata!
            normal = chr_gaps[1]
            self.assertNotIn("internal_islands", normal)
            self.assertNotIn("constituent_gaps", normal)

    def test_fallback_on_failed_merged_gap_integrates_partial_closure_and_passes_cgat(self):
        """Incident A (02_ZS11 A01): merged gap fails -> fallback closes Gap 1, keeps 2,395 bp island bit-for-bit."""
        import AutoGapfillerPart3 as part3
        import AutoGapfillerPart4 as part4

        rng = random.Random(202612108)
        fill_gap1 = _dna(rng, 1400)
        fill_normal = _dna(rng, 450)

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fx = self._setup_pipeline_fixture(root, island_len=2395, include_normal_gap=True)
            manager = part3.JobManager(str(root), {"thread": "1"})
            manager.setup_jobs()
            executor = part3.JobExecutor(str(root), workers=1, total_cpu=1)

            executed_jobs = []

            def fake_run_single(job_info):
                job = job_info["job"]
                jdir = Path(job["job_dir"])
                jname = job["job_name"]
                executed_jobs.append(jname)
                from DirectBridge import fasta
                lseq = next(fasta(jdir / "seqleft.fasta"))[1]
                rseq = next(fasta(jdir / "seqright.fasta"))[1]

                if jname == "chr1.1.bidirectional":
                    # Merged gap fails (exhausted)
                    _write_family_publication(jdir, closed=False, left_seq=lseq, right_seq=rseq, status="exhausted")
                    return {"job_name": jname, "status": "failed", "elapsed_time": 0.1,
                            "job_dir": str(jdir), "error": "Family search ended: exhausted"}
                if jname == "chr1.2.bidirectional":
                    # Normal non-merged gap closes cleanly
                    _write_family_publication(jdir, closed=True, left_seq=lseq, right_seq=rseq, insert_seq=fill_normal)
                    return {"job_name": jname, "status": "success", "elapsed_time": 0.1, "job_dir": str(jdir)}
                if jname == "chr1.1_sub1.bidirectional":
                    # Constituent Gap 1 closes cleanly (right flank is the exact 2,395 bp island!)
                    self.assertEqual(rseq, fx["island"])
                    _write_family_publication(jdir, closed=True, left_seq=lseq, right_seq=rseq, insert_seq=fill_gap1)
                    return {"job_name": jname, "status": "success", "elapsed_time": 0.1, "job_dir": str(jdir)}
                if jname == "chr1.1_sub2.bidirectional":
                    # Constituent Gap 2 remains unfilled (left flank is the exact 2,395 bp island!)
                    self.assertEqual(lseq, fx["island"])
                    _write_family_publication(jdir, closed=False, left_seq=lseq, right_seq=rseq, status="exhausted")
                    return {"job_name": jname, "status": "failed", "elapsed_time": 0.1,
                            "job_dir": str(jdir), "error": "Family search ended: exhausted"}
                raise AssertionError(f"Unexpected job: {jname}")

            with patch.object(executor, "_run_single_job", side_effect=fake_run_single):
                exec_res = executor.execute_jobs()

            ran_names = [r["job_name"] for r in exec_res["completed_jobs"] + exec_res["failed_jobs"]]
            # Normal gap had ZERO extra fallback jobs; merged gap triggered exact 2 sub-jobs!
            self.assertEqual(
                sorted(ran_names),
                sorted(["chr1.1.bidirectional", "chr1.2.bidirectional", "chr1.1_sub1.bidirectional", "chr1.1_sub2.bidirectional"]),
            )
            self.assertEqual(exec_res["total_jobs"], 4)

            # Verify bridge-locus.json on sub-jobs has internal_islands=False and exact constituent span0
            sub1_locus = json.loads((root / "03.gap_filling" / "chr1.1_sub1.bidirectional" / "bridge-locus.json").read_text())
            self.assertEqual(sub1_locus, {"chromosome": "chr1", "gap_span0": [6000, 6100], "internal_islands": False, "certify_locus": False})
            sub2_locus = json.loads((root / "03.gap_filling" / "chr1.1_sub2.bidirectional" / "bridge-locus.json").read_text())
            self.assertEqual(sub2_locus, {"chromosome": "chr1", "gap_span0": [8495, 8595], "internal_islands": False, "certify_locus": False})

            # Verify Part 4 integration preserves the 2,395 bp island 100% bit-for-bit and keeps Gap 2 as 100 N!
            integrator = part4.GenomeIntegrator(str(root))
            integrator.integrate()
            filled_seq = "".join(
                line.strip()
                for line in (root / "04.genome_integration" / "genome.filled.fasta").read_text().splitlines()
                if not line.startswith(">")
            )
            expected_genome = (
                fx["flank_l"] + fill_gap1 + fx["island"] + ("N" * 100) + fx["flank_mid"] + fill_normal + fx["flank_r"]
            )
            self.assertEqual(filled_seq, expected_genome)

            # Verify CGAT refinement_admission.py accepts BOTH filled edits (Gap 1 and Normal Gap 3)!
            results_json = json.loads((root / "03.gap_filling" / "gap_filling_results.json").read_text())
            accepted, _ = self._verify_cgat_admission(root, fx["genome_path"], results_json)
            self.assertEqual(sorted(e.gap_ids for e in accepted), [("gap-1",), ("gap-3",)])

            # Verify CGAT validate_native_job_summary passes on job_manager_config.json + step3 summary!
            if (CGAT_TOOLS / "refinement_native_checkpoint.py").is_file():
                if str(CGAT_TOOLS) not in sys.path:
                    sys.path.insert(0, str(CGAT_TOOLS))
                from refinement_native_checkpoint import validate_native_job_summary
                jm_cfg = json.loads((root / "03.gap_filling" / "job_manager_config.json").read_text())
                validated = validate_native_job_summary({"steps": {"step3": {"result": exec_res}}}, jm_cfg)
                self.assertEqual(validated["hard_failures"], [])
                self.assertEqual(validated["total_jobs"], 4)

    def test_fallback_on_unpreserved_island_merged_closure_and_no_fallback_when_preserved(self):
        """Incident C (07_mhaESC CM115069.1): merged closure swallowing 2,330 bp island triggers fallback;
        merged closure preserving 2,330 bp island uniquely does NOT trigger fallback."""
        import AutoGapfillerPart3 as part3
        import AutoGapfillerPart4 as part4
        import DirectBridge as db

        rng = random.Random(202612109)
        swallowed_fill = _dna(rng, 2500)  # Does NOT contain the 2,330 bp island!
        gap2_fill = _dna(rng, 130)

        # Case 1: Merged job closed with external_contig_bridge swallowing the 2,330 bp island
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fx = self._setup_pipeline_fixture(root, island_len=2330, include_normal_gap=False)
            # First verify DirectBridge.bridge_preserves_or_proves_islands rejects external_contig_bridge swallowing island
            ext_bridge = (
                {"seq": swallowed_fill, "length": len(swallowed_fill)},
                {"bridge_method": "external_contig_bridge", "confidence_tier": "assembly_dual_anchor"},
            )
            self.assertFalse(db.bridge_preserves_or_proves_islands(ext_bridge, [fx["island"]]))
            # While an external_contig_bridge that uniquely preserves the island is accepted!
            preserving_fill = _dna(rng, 200) + fx["island"] + gap2_fill
            ext_bridge_ok = (
                {"seq": preserving_fill, "length": len(preserving_fill)},
                {"bridge_method": "external_contig_bridge", "confidence_tier": "assembly_dual_anchor"},
            )
            self.assertTrue(db.bridge_preserves_or_proves_islands(ext_bridge_ok, [fx["island"]]))

            # Case 1a: Stale/pre-patch merged directory with invalid closed family-result.json MUST fail closed!
            manager = part3.JobManager(str(root), {"thread": "1"})
            manager.setup_jobs()
            executor = part3.JobExecutor(str(root), workers=1, total_cpu=1)

            def fake_run_stale_invalid_closed(job_info):
                job = job_info["job"]
                jdir = Path(job["job_dir"])
                jname = job["job_name"]
                lseq = next(db.fasta(jdir / "seqleft.fasta"))[1]
                rseq = next(db.fasta(jdir / "seqright.fasta"))[1]
                _write_family_publication(
                    jdir, closed=True, left_seq=lseq, right_seq=rseq, insert_seq=swallowed_fill,
                    bridge={"bridge_method": "external_contig_bridge", "confidence_tier": "assembly_dual_anchor"},
                    total_rounds=0,
                )
                return {"job_name": jname, "status": "success", "elapsed_time": 0.1, "job_dir": str(jdir)}

            with patch.object(executor, "_run_single_job", side_effect=fake_run_stale_invalid_closed):
                with self.assertRaisesRegex(RuntimeError, "invalid closed family-result.json"):
                    executor.execute_jobs()

        # Case 1b: Island-swallowing external bridge is rejected inside FamilyGap -> parent ends non-closed,
        # triggers constituent fallback, preserves strict 1-to-1 job/report parity, and passes Part4 + CGAT!
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fx = self._setup_pipeline_fixture(root, island_len=2330, include_normal_gap=False)
            manager = part3.JobManager(str(root), {"thread": "1"})
            manager.setup_jobs()
            executor = part3.JobExecutor(str(root), workers=1, total_cpu=1)
            executed = []

            def fake_run_swallow_rejected(job_info):
                job = job_info["job"]
                jdir = Path(job["job_dir"])
                jname = job["job_name"]
                executed.append(jname)
                lseq = next(db.fasta(jdir / "seqleft.fasta"))[1]
                rseq = next(db.fasta(jdir / "seqright.fasta"))[1]
                if jname == "chr1.1.bidirectional":
                    _write_family_publication(jdir, closed=False, left_seq=lseq, right_seq=rseq, status="exhausted")
                    return {"job_name": jname, "status": "failed", "elapsed_time": 0.1,
                            "job_dir": str(jdir), "error": "Family search ended: exhausted"}
                if jname == "chr1.1_sub1.bidirectional":
                    _write_family_publication(jdir, closed=False, left_seq=lseq, right_seq=rseq, status="exhausted")
                    return {"job_name": jname, "status": "failed", "elapsed_time": 0.1,
                            "job_dir": str(jdir), "error": "Family search ended: exhausted"}
                if jname == "chr1.1_sub2.bidirectional":
                    _write_family_publication(jdir, closed=True, left_seq=lseq, right_seq=rseq, insert_seq=gap2_fill)
                    return {"job_name": jname, "status": "success", "elapsed_time": 0.1, "job_dir": str(jdir)}
                raise AssertionError(f"Unexpected job: {jname}")

            with patch.object(executor, "_run_single_job", side_effect=fake_run_swallow_rejected):
                exec_swallow = executor.execute_jobs()

            ran_swallow = [r["job_name"] for r in exec_swallow["completed_jobs"] + exec_swallow["failed_jobs"]]
            self.assertEqual(
                sorted(ran_swallow),
                sorted(["chr1.1.bidirectional", "chr1.1_sub1.bidirectional", "chr1.1_sub2.bidirectional"]),
            )
            jm_cfg = json.loads((root / "03.gap_filling" / "job_manager_config.json").read_text())
            results_json = json.loads((root / "03.gap_filling" / "gap_filling_results.json").read_text())
            # Strict 1-to-1 parity: parent (unfilled) + both constituent sub-jobs present!
            self.assertEqual([g["gap_id"] for g in results_json["gaps"]], [1, "1_sub1", "1_sub2"])
            self.assertEqual(len(jm_cfg["jobs"]), len(results_json["gaps"]))
            self.assertEqual(results_json["summary"]["total_gaps"], len(jm_cfg["jobs"]))
            self.assertFalse(results_json["gaps"][0]["filled"])
            self.assertFalse(results_json["gaps"][1]["filled"])
            self.assertTrue(results_json["gaps"][2]["filled"])

            integrator = part4.GenomeIntegrator(str(root))
            integrator.integrate()
            filled_seq = "".join(
                line.strip()
                for line in (root / "04.genome_integration" / "genome.filled.fasta").read_text().splitlines()
                if not line.startswith(">")
            )
            expected_genome = fx["flank_l"] + ("N" * 100) + fx["island"] + gap2_fill + fx["flank_r"]
            self.assertEqual(filled_seq, expected_genome)

            accepted, _ = self._verify_cgat_admission(root, fx["genome_path"], results_json)
            self.assertEqual([e.gap_ids for e in accepted], [("gap-2",)])

        # Case 2: Merged job closes AND uniquely preserves the 2,330 bp island -> ZERO fallback jobs!
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fx = self._setup_pipeline_fixture(root, island_len=2330, include_normal_gap=False)
            preserving_fill = _dna(rng, 250) + fx["island"] + gap2_fill
            manager = part3.JobManager(str(root), {"thread": "1"})
            manager.setup_jobs()
            executor = part3.JobExecutor(str(root), workers=1, total_cpu=1)
            executed = []

            def fake_run_preserve(job_info):
                job = job_info["job"]
                jdir = Path(job["job_dir"])
                jname = job["job_name"]
                executed.append(jname)
                lseq = next(db.fasta(jdir / "seqleft.fasta"))[1]
                rseq = next(db.fasta(jdir / "seqright.fasta"))[1]
                _write_family_publication(jdir, closed=True, left_seq=lseq, right_seq=rseq, insert_seq=preserving_fill)
                return {"job_name": jname, "status": "success", "elapsed_time": 0.1, "job_dir": str(jdir)}

            with patch.object(executor, "_run_single_job", side_effect=fake_run_preserve):
                exec_preserve = executor.execute_jobs()

            ran_preserve = [r["job_name"] for r in exec_preserve["completed_jobs"] + exec_preserve["failed_jobs"]]
            self.assertEqual(ran_preserve, ["chr1.1.bidirectional"])
            results_json = json.loads((root / "03.gap_filling" / "gap_filling_results.json").read_text())
            accepted, _ = self._verify_cgat_admission(root, fx["genome_path"], results_json)
            # CGAT preserve_joint_sources splits around the retained 2,330 bp island into 2 accepted edits!
            self.assertEqual([e.gap_ids for e in accepted], [("gap-1",), ("gap-2",)])

    def test_boundary_verifier_mode_gap_merged_island_check(self):
        """BoundaryVerifier rejects mode='gap' merged fills that drop internal islands and accepts ones that preserve them."""
        from ExtensionFamilies import Connection, Version
        from JunctionRepair import BoundaryVerifier

        rng = random.Random(202612110)
        left_orig = _dna(rng, 4000)
        island = _dna(rng, 2330)
        right_orig = _dna(rng, 4000)
        baseline_seq = left_orig + ("N" * 100) + island + ("N" * 100) + right_orig

        for label, insert_seq, expect_reason in (
            ("dropped_island", _dna(rng, 2600), "merged_gap_does_not_preserve_internal_islands"),
            ("preserved_island", _dna(rng, 150) + island + _dna(rng, 180), "eligible_connection"),
        ):
            with self.subTest(label=label), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                genome = root / "base.fa"
                genome.write_text(f">chr1\n{baseline_seq}\n")
                lp0 = root / "L0.fa"
                rp0 = root / "R0.fa"
                lp0.write_text(f">L0\n{left_orig}\n")
                rp0.write_text(f">R0\n{right_orig}\n")
                draft = left_orig + insert_seq + right_orig
                lp1 = root / "L1.fa"
                lp1.write_text(f">L1\n{left_orig + insert_seq + right_orig[:1000]}\n")
                lv = Version.capture("L", 1, lp1)
                rv = Version.capture("R", 0, rp0)
                cand = Connection(
                    "L", 1, "R", 0, 100.0, 1000, 0,
                    len(left_orig) + len(insert_seq), len(left_orig) + len(insert_seq) + 1000,
                    0, 1000, {},
                )
                base = SimpleNamespace(
                    thread=1,
                    reads_info={},
                    tandem_baseline=str(genome),
                    chromosome="chr1",
                    gap_span0=[4000, 4000 + 100 + 2330 + 100],
                    internal_islands=True,
                )
                verifier = BoundaryVerifier(
                    base, [("L", "rightward", str(lp0)), ("R", "leftward", str(rp0))], root / "junctions"
                )
                verifier.tool = "/fake/minimap2"
                verifier.tool_hash = "fake-tool-hash"
                paf = (
                    Pillar1JunctionOverlapGuardTests._paf_row(
                        "L", len(left_orig), 0, len(left_orig), "draft", len(draft),
                        0, len(left_orig), len(left_orig), len(left_orig), cs=f":{len(left_orig)}",
                    )
                    + Pillar1JunctionOverlapGuardTests._paf_row(
                        "R", len(right_orig), 0, len(right_orig), "draft", len(draft),
                        len(left_orig) + len(insert_seq), len(draft),
                        len(right_orig), len(right_orig), cs=f":{len(right_orig)}",
                    )
                )

                def fake_run(cmd, stdout=None, stderr=None, check=False, payload=paf):
                    stdout.write(payload.encode())
                    return subprocess.CompletedProcess(cmd, 0)

                with patch("JunctionRepair.subprocess.run", side_effect=fake_run):
                    hit, reason = verifier(cand, lv, rv, root)
                self.assertEqual(reason, expect_reason)
                if expect_reason == "eligible_connection":
                    self.assertIsNotNone(hit)
                else:
                    self.assertIsNone(hit)

    def test_constituent_flank_extraction_without_gapdatabase_and_overlap_or_certified_short_island(self):
        """Constituent flanks extract on demand from genome_file; overlap merged closure triggers fallback;
        certified >=3-molecule short_island bridge does NOT trigger fallback."""
        import AutoGapfillerPart3 as part3
        import DirectBridge as db

        rng = random.Random(202612111)
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fx = self._setup_pipeline_fixture(root, island_len=2330, include_normal_gap=False)
            # Remove gapDataBase completely to test on-demand genome extraction
            shutil.rmtree(root / "02.gap_detection" / "gapDataBase")
            manager = part3.JobManager(str(root), {"thread": "1"})
            manager.setup_jobs()
            parent = manager.job_dirs[0]
            sub_jobs = manager.setup_constituent_fallback_jobs([parent], setup_threads=1)
            self.assertEqual(len(sub_jobs), 2)
            self.assertEqual(next(db.fasta(Path(sub_jobs[0]["job_dir"]) / "seqleft.fasta"))[1], fx["flank_l"])
            self.assertEqual(next(db.fasta(Path(sub_jobs[0]["job_dir"]) / "seqright.fasta"))[1], fx["island"])
            self.assertEqual(next(db.fasta(Path(sub_jobs[1]["job_dir"]) / "seqleft.fasta"))[1], fx["island"])
            self.assertEqual(next(db.fasta(Path(sub_jobs[1]["job_dir"]) / "seqright.fasta"))[1], fx["flank_r"])

            # 1) Merged job closed with mode="overlap" -> MUST trigger fallback & replace invalid merged row
            pdir = Path(parent["job_dir"])
            _write_family_publication(
                pdir, closed=True, left_seq=fx["flank_l"], right_seq=fx["flank_r"], overlap_trim=500, total_rounds=0
            )
            self.assertEqual(part3._merged_job_needs_fallback(parent), (True, True))

            # 2) Merged job closed with certified >=3-molecule short-island bridge -> MUST NOT trigger fallback
            cert_fill = _dna(rng, 900)
            fill_sha = db.sha(cert_fill)
            gap_span0 = [6000, 6000 + 100 + 2330 + 100]
            mols = []
            proof_mols = []
            for i in range(1, 4):
                msha = db.sha(f"mol{i}")
                mols.append({
                    "id": f"r{i}",
                    "molecule_id": f"m{i}",
                    "platform": "hifi",
                    "strand": "+",
                    "start": 4000,
                    "end": 4000 + len(cert_fill),
                    "length": len(cert_fill),
                    "molecule_length": 10000,
                    "molecule_sha256": msha,
                    "sha256": fill_sha,
                    "anchors": [
                        {"bp": 3200, "mapq": 60, "identity": 0.99, "clip": 0, "clip_mode": "exact"},
                        {"bp": 3200, "mapq": 60, "identity": 0.99, "clip": 0, "clip_mode": "exact"},
                    ],
                })
                l_probes = [
                    {"word": _dna(rng, 31), "baseline_start0": 500 + p * 1200, "oriented_read_start0": 500 + p * 1200}
                    for p in range(3)
                ]
                r_probes = [
                    {"word": _dna(rng, 31), "baseline_start0": gap_span0[1] + 500 + p * 1200, "oriented_read_start0": 5500 + p * 1200}
                    for p in range(3)
                ]
                proof_mols.append({
                    "molecule_id": f"m{i}",
                    "molecule_sha256": msha,
                    "sides": [
                        {"wing_interval0": [0, gap_span0[0]], "anchors_bp": 3200, "mapq": 60, "identity": 0.99, "probes": l_probes},
                        {"wing_interval0": [gap_span0[1], gap_span0[1] + 6000], "anchors_bp": 3200, "mapq": 60, "identity": 0.99, "probes": r_probes},
                    ],
                })
            cert_bridge = {
                "bridge_method": "spanning_read_consensus",
                "confidence_tier": "multi_molecule",
                "polish_method": "anchored_poa",
                "support_reads": 3,
                "selection_reason": "test",
                "source": mols[0],
                "supporting_molecules": mols,
                "delivered_insert_sha256": fill_sha,
                "alternative_clusters": [{"lengths": [1200], "molecules": ["r_alt"], "molecule_ids": ["m_alt"]}],
                "assessment": {
                    "policy": "read-slippage-v1",
                    "decision": "pass",
                    "reason": None,
                    "severe_dispersion": False,
                    "positive_voters": 4,
                    "winner_votes": 3,
                    "positive_clusters": 2,
                    "singleton_clusters": 1,
                    "min_bp": 900,
                    "max_bp": 1200,
                    "seed_top10_5mer_fraction": 0.1,
                    "wing_no_complex_block": [False, False],
                    "best_paired_mapq": 60,
                    "proposal_sha256": fill_sha,
                    "wing_sha256": [db.sha(fx["flank_l"]), db.sha(fx["flank_r"])],
                    "locus_proof": {
                        "policy": "outer-probes-v1",
                        "baseline_sha256": db.sha("baseline"),
                        "chromosome": "chr1",
                        "gap_span0": gap_span0,
                        "molecules": proof_mols,
                    },
                },
            }
            _write_family_publication(
                pdir, closed=True, left_seq=fx["flank_l"], right_seq=fx["flank_r"],
                insert_seq=cert_fill, bridge=cert_bridge, total_rounds=0,
            )
            self.assertEqual(part3._merged_job_needs_fallback(parent), (False, False))

            # 3) Same consensus bridge with <3 locus_proof molecules -> MUST trigger fallback!
            cert_bridge["assessment"]["locus_proof"]["molecules"] = proof_mols[:2]
            _write_family_publication(
                pdir, closed=True, left_seq=fx["flank_l"], right_seq=fx["flank_r"],
                insert_seq=cert_fill, bridge=cert_bridge, total_rounds=0,
            )
            self.assertEqual(part3._merged_job_needs_fallback(parent), (True, True))


class CarbonReviewRound2RegressionTests(unittest.TestCase):
    """Regressions closing Carbon High review findings P1-1, P1-2, P1-3, and P2-1."""

    @staticmethod
    def _write_wrapped_fasta_with_optional_fai(path, records, *, wrap=80, write_fai=False):
        """Write multi-chromosome FASTA and optionally a standard .fai index."""
        fai_rows = []
        with open(path, "wb") as fh:
            for name, seq in records:
                fh.write(f">{name}\n".encode("utf-8"))
                seq_off = fh.tell()
                seq_bytes = seq.encode("utf-8")
                if wrap:
                    for i in range(0, len(seq_bytes), wrap):
                        fh.write(seq_bytes[i : i + wrap] + b"\n")
                    line_bases = wrap
                    line_bytes = wrap + 1
                else:
                    fh.write(seq_bytes + b"\n")
                    line_bases = len(seq_bytes)
                    line_bytes = len(seq_bytes) + 1
                fai_rows.append(f"{name}\t{len(seq_bytes)}\t{seq_off}\t{line_bases}\t{line_bytes}\n")
        if write_fai:
            Path(str(path) + ".fai").write_text("".join(fai_rows))

    def test_p1_1_bounded_memory_island_and_constituent_flank_extraction(self):
        """P1-1: <1 MB bounded RAM for extract_baseline_internal_islands (with/without .fai, wrapped/unwrapped)
        and JobManager constituent flank extraction across multi-chromosomes without _genome_cache."""
        import AutoGapfillerPart2 as part2
        import AutoGapfillerPart3 as part3
        import DirectBridge as db

        rng = random.Random(202612201)
        chrom_pad_len = 1_500_000  # 1.5 MB per chromosome (4 chroms = 6 MB total)
        pad_block = _dna(rng, 10_000)
        pad = pad_block * (chrom_pad_len // len(pad_block))

        flank_l2 = _dna(rng, 6000)
        island2 = _dna(rng, 2100)
        flank_r2 = _dna(rng, 6000)
        chr2_seq = pad + flank_l2 + ("N" * 100) + island2 + ("N" * 100) + flank_r2

        flank_l4 = _dna(rng, 6000)
        island4 = _dna(rng, 2200)
        flank_r4 = _dna(rng, 6000)
        chr4_seq = pad + flank_l4 + ("N" * 100) + island4 + ("N" * 100) + flank_r4

        records = [("chr1", pad), ("chr2", chr2_seq), ("chr3", pad), ("chr4", chr4_seq)]
        gap2_span0 = [len(pad) + 6000, len(pad) + 6000 + 100 + len(island2) + 100]
        gap4_span0 = [len(pad) + 6000, len(pad) + 6000 + 100 + len(island4) + 100]

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            genome_path = root / "genome.fa"
            self._write_wrapped_fasta_with_optional_fai(genome_path, records, wrap=80, write_fai=False)

            # 1) extract_baseline_internal_islands WITHOUT .fai: peak RAM << 1 chromosome (1.5 MB)
            tracemalloc.start()
            try:
                islands_no_fai = db.extract_baseline_internal_islands(genome_path, "chr4", gap4_span0)
                _, peak_no_fai = tracemalloc.get_traced_memory()
            finally:
                tracemalloc.stop()
            self.assertEqual(islands_no_fai, [island4])
            self.assertLess(peak_no_fai, 512 * 1024, f"Expected <512 KiB peak without .fai, got {peak_no_fai}")

            # 2) JobManager setup_constituent_fallback_jobs WITHOUT gapDataBase and WITHOUT .fai
            preproc = root / "01.reads_preprocessor"
            (preproc / "processed_reads").mkdir(parents=True)
            (preproc / "preprocessing_config.json").write_text(json.dumps({
                "hifi_stats": {"SeedLength": 6000},
                "ont_stats": {"SeedLength": 6000},
            }))
            part2.GapDetector(str(genome_path), str(root)).detect()
            shutil.rmtree(root / "02.gap_detection" / "gapDataBase")

            manager = part3.JobManager(str(root), {"thread": "1"})
            self.assertFalse(hasattr(manager, "_genome_cache"))
            manager.setup_jobs()
            parents = [j for j in manager.job_dirs if j["chromosome"] in ("chr2", "chr4")]
            self.assertEqual(len(parents), 2)

            tracemalloc.start()
            try:
                sub_jobs = manager.setup_constituent_fallback_jobs(parents, setup_threads=1)
                curr_fb, peak_fb = tracemalloc.get_traced_memory()
            finally:
                tracemalloc.stop()
            self.assertEqual(len(sub_jobs), 4)
            self.assertLess(peak_fb, 1024 * 1024, f"Expected <1 MiB peak for fallback setup, got {peak_fb}")
            self.assertLess(curr_fb, 512 * 1024, f"Expected no retained genome cache, got {curr_fb}")
            by_name = {j["job_name"]: Path(j["job_dir"]) for j in sub_jobs}
            self.assertEqual(next(db.fasta(by_name["chr2.1_sub1.bidirectional"] / "seqleft.fasta"))[1], flank_l2)
            self.assertEqual(next(db.fasta(by_name["chr2.1_sub1.bidirectional"] / "seqright.fasta"))[1], island2)
            self.assertEqual(next(db.fasta(by_name["chr2.1_sub2.bidirectional"] / "seqleft.fasta"))[1], island2)
            self.assertEqual(next(db.fasta(by_name["chr2.1_sub2.bidirectional"] / "seqright.fasta"))[1], flank_r2)
            self.assertEqual(next(db.fasta(by_name["chr4.1_sub1.bidirectional"] / "seqleft.fasta"))[1], flank_l4)
            self.assertEqual(next(db.fasta(by_name["chr4.1_sub1.bidirectional"] / "seqright.fasta"))[1], island4)
            self.assertEqual(next(db.fasta(by_name["chr4.1_sub2.bidirectional"] / "seqleft.fasta"))[1], island4)
            self.assertEqual(next(db.fasta(by_name["chr4.1_sub2.bidirectional"] / "seqright.fasta"))[1], flank_r4)

            # 3) WITH .fai: verify .fai fast-path is taken and peak RAM stays tiny (<256 KiB)
            self._write_wrapped_fasta_with_optional_fai(genome_path, records, wrap=80, write_fai=True)
            fai_hits = []
            orig_fai_fn = db._fetch_fasta_intervals_via_fai

            def spy_fai(path, by_chrom):
                res = orig_fai_fn(path, by_chrom)
                fai_hits.append(res is not None)
                return res

            with patch.object(db, "_fetch_fasta_intervals_via_fai", side_effect=spy_fai):
                tracemalloc.start()
                try:
                    islands_fai = db.extract_baseline_internal_islands(genome_path, "chr4", gap4_span0)
                    flanks_fai = manager._extract_constituent_flanks(
                        "chr2", parents[0]["gap_info"]["constituent_gaps"][0]
                    )
                    _, peak_fai = tracemalloc.get_traced_memory()
                finally:
                    tracemalloc.stop()
            self.assertEqual(fai_hits, [True, True])
            self.assertEqual(islands_fai, [island4])
            self.assertEqual(flanks_fai, (flank_l2, island2))
            self.assertLess(peak_fai, 256 * 1024, f"Expected <256 KiB peak with .fai, got {peak_fai}")

            # 4) Unwrapped single-line FASTA WITHOUT .fai: still strictly <512 KiB peak!
            unwrapped = root / "unwrapped.fa"
            self._write_wrapped_fasta_with_optional_fai(unwrapped, records, wrap=None, write_fai=False)
            tracemalloc.start()
            try:
                islands_unwrapped = db.extract_baseline_internal_islands(unwrapped, "chr2", gap2_span0)
                _, peak_unwrapped = tracemalloc.get_traced_memory()
            finally:
                tracemalloc.stop()
            self.assertEqual(islands_unwrapped, [island2])
            self.assertLess(peak_unwrapped, 512 * 1024, f"Expected <512 KiB peak on unwrapped FASTA, got {peak_unwrapped}")

    def test_p1_2_iupac_island_parity_and_strict_1to1_output_retention_and_cgat_capture(self):
        """P1-2: IUPAC 'R' inside a 2,000 bp island stays 1 island across Part2/DirectBridge/BoundaryVerifier/FamilyGap,
        refuses invalid closure, and preserves strict 1-to-1 job_manager_config <-> gap_filling_results parity for
        OutputRetention.clean_auto(level=2) AND CGAT refinement_native_checkpoint.capture()."""
        import AutoGapfillerPart2 as part2
        import AutoGapfillerPart3 as part3
        import AutoGapfillerPart4 as part4
        import DirectBridge as db
        import OutputRetention
        from ExtensionFamilies import Connection, Version
        from JunctionRepair import BoundaryVerifier

        rng = random.Random(202612202)
        flank_l = _dna(rng, 6000)
        island_r = _dna(rng, 1000) + "R" + _dna(rng, 999)
        flank_r = _dna(rng, 6000)
        island_resolved_a = island_r.replace("R", "A")
        chr1_seq = flank_l + ("N" * 100) + island_r + ("N" * 100) + flank_r
        gap_span0 = [6000, 6000 + 100 + len(island_r) + 100]

        with tempfile.TemporaryDirectory() as tmp:
            ws_root = Path(tmp)
            if (CGAT_TOOLS / "workspace_layout.py").is_file() and str(CGAT_TOOLS) not in sys.path:
                sys.path.insert(0, str(CGAT_TOOLS))
            run_id = "run_p1_2"
            if (CGAT_TOOLS / "workspace_layout.py").is_file():
                from workspace_layout import WorkspaceLayout, TOOL_DIRECTORIES
                rel_tool = WorkspaceLayout.detect(ws_root).relative("04_refinement/" + TOOL_DIRECTORIES["degap"])
                root = ws_root / rel_tool / "03_native" / run_id
                job_log = ws_root / rel_tool / "02_jobs" / run_id / "native.log"
            else:
                root = ws_root / "native"
                job_log = ws_root / "native.log"
            root.mkdir(parents=True, exist_ok=True)
            job_log.parent.mkdir(parents=True, exist_ok=True)
            job_log.write_text("native degap log\n")

            genome_path = root / "genome.fa"
            genome_path.write_text(f">chr1\n{chr1_seq}\n")
            preproc = root / "01.reads_preprocessor"
            (preproc / "processed_reads").mkdir(parents=True)
            (preproc / "preprocessing_config.json").write_text(json.dumps({
                "hifi_stats": {"SeedLength": 6000},
                "ont_stats": {"SeedLength": 6000},
            }))

            # 1) Part2 and DirectBridge MUST agree: 1 island of length 2,000 containing 'R'
            part2.GapDetector(str(genome_path), str(root)).detect()
            gap_cfg = json.loads((root / "02.gap_detection" / "gap_detection_config.json").read_text())
            merged = gap_cfg["gaps_by_chromosome"]["chr1"]["gaps"][0]
            self.assertEqual([i["length"] for i in merged["internal_islands"]], [2000])
            self.assertEqual(merged["internal_islands"][0]["seq"], island_r)

            extracted = db.extract_baseline_internal_islands(genome_path, "chr1", gap_span0)
            self.assertEqual(extracted, [island_r])

            # 2) Resolving 'R' -> 'A' MUST be rejected by BOTH DirectBridge and BoundaryVerifier!
            resolved_insert = _dna(rng, 120) + island_resolved_a + _dna(rng, 120)
            fake_consensus_bridge = (
                {"seq": resolved_insert, "length": len(resolved_insert)},
                {
                    "bridge_method": "spanning_read_consensus",
                    "confidence_tier": "multi_molecule",
                    "polish_method": "anchored_poa",
                    "alternative_clusters": [],
                    "assessment": {
                        "policy": "read-slippage-v1",
                        "decision": "pass",
                        "severe_dispersion": False,
                        "winner_votes": 5,
                        "locus_proof": {"molecules": [{"id": "m1"}, {"id": "m2"}, {"id": "m3"}]},
                    },
                },
            )
            self.assertFalse(db.bridge_preserves_or_proves_islands(fake_consensus_bridge, extracted))

            bv_dir = ws_root / "bv_check"
            bv_dir.mkdir()
            lp0 = bv_dir / "L0.fa"
            rp0 = bv_dir / "R0.fa"
            lp0.write_text(f">L0\n{flank_l}\n")
            rp0.write_text(f">R0\n{flank_r}\n")
            draft = flank_l + resolved_insert + flank_r
            lp1 = bv_dir / "L1.fa"
            lp1.write_text(f">L1\n{flank_l + resolved_insert + flank_r[:1000]}\n")
            lv = Version.capture("L", 1, lp1)
            rv = Version.capture("R", 0, rp0)
            cand = Connection(
                "L", 1, "R", 0, 100.0, 1000, 0,
                len(flank_l) + len(resolved_insert), len(flank_l) + len(resolved_insert) + 1000,
                0, 1000, {},
            )
            base = SimpleNamespace(
                thread=1,
                reads_info={},
                tandem_baseline=str(genome_path),
                chromosome="chr1",
                gap_span0=gap_span0,
                internal_islands=True,
            )
            verifier = BoundaryVerifier(
                base, [("L", "rightward", str(lp0)), ("R", "leftward", str(rp0))], bv_dir / "junctions"
            )
            verifier.tool = "/fake/minimap2"
            verifier.tool_hash = "fake-tool-hash"
            paf = (
                Pillar1JunctionOverlapGuardTests._paf_row(
                    "L", len(flank_l), 0, len(flank_l), "draft", len(draft),
                    0, len(flank_l), len(flank_l), len(flank_l), cs=f":{len(flank_l)}",
                )
                + Pillar1JunctionOverlapGuardTests._paf_row(
                    "R", len(flank_r), 0, len(flank_r), "draft", len(draft),
                    len(flank_l) + len(resolved_insert), len(draft),
                    len(flank_r), len(flank_r), cs=f":{len(flank_r)}",
                )
            )
            with patch(
                "JunctionRepair.subprocess.run",
                side_effect=lambda cmd, stdout=None, stderr=None, check=False: (
                    stdout.write(paf.encode()),
                    subprocess.CompletedProcess(cmd, 0),
                )[1],
            ):
                hit, reason = verifier(cand, lv, rv, bv_dir)
            self.assertIsNone(hit)
            self.assertEqual(reason, "merged_gap_does_not_preserve_internal_islands")

            # 3) End-to-end Part3 fallback + Part4 + OutputRetention.clean_auto(level=2) + CGAT capture()
            fill_sub1 = _dna(rng, 250)
            manager = part3.JobManager(str(root), {"thread": "1"})
            manager.setup_jobs()
            executor = part3.JobExecutor(str(root), workers=1, total_cpu=1)

            def fake_run(job_info):
                job = job_info["job"]
                jdir = Path(job["job_dir"])
                jname = job["job_name"]
                lseq = next(db.fasta(jdir / "seqleft.fasta"))[1]
                rseq = next(db.fasta(jdir / "seqright.fasta"))[1]
                if jname == "chr1.1.bidirectional":
                    _write_family_publication(jdir, closed=False, left_seq=lseq, right_seq=rseq, status="exhausted")
                    return {"job_name": jname, "status": "failed", "elapsed_time": 0.1,
                            "job_dir": str(jdir), "error": "Family search ended: exhausted"}
                if jname == "chr1.1_sub1.bidirectional":
                    self.assertEqual(rseq, island_r)
                    _write_family_publication(jdir, closed=True, left_seq=lseq, right_seq=rseq, insert_seq=fill_sub1)
                    return {"job_name": jname, "status": "success", "elapsed_time": 0.1, "job_dir": str(jdir)}
                if jname == "chr1.1_sub2.bidirectional":
                    self.assertEqual(lseq, island_r)
                    _write_family_publication(jdir, closed=False, left_seq=lseq, right_seq=rseq, status="exhausted")
                    return {"job_name": jname, "status": "failed", "elapsed_time": 0.1,
                            "job_dir": str(jdir), "error": "Family search ended: exhausted"}
                raise AssertionError(f"Unexpected job: {jname}")

            with patch.object(executor, "_run_single_job", side_effect=fake_run):
                exec_res = executor.execute_jobs()

            part4.GenomeIntegrator(str(root)).integrate()
            summary_payload = {
                "steps": {
                    "step3": {"status": "completed", "result": exec_res},
                    "step5": {"status": "skipped"},
                }
            }
            (root / "autogapfiller_summary.json").write_text(json.dumps(summary_payload, indent=2))

            jm_cfg = json.loads((root / "03.gap_filling" / "job_manager_config.json").read_text())
            results_json = json.loads((root / "03.gap_filling" / "gap_filling_results.json").read_text())
            self.assertEqual(len(jm_cfg["jobs"]), 3)
            self.assertEqual(len(results_json["gaps"]), 3)
            self.assertEqual(results_json["summary"]["total_gaps"], 3)
            self.assertEqual(
                {j["job_name"] for j in jm_cfg["jobs"]},
                {f"{g['chromosome']}.{g['gap_id']}.bidirectional" for g in results_json["gaps"]},
            )

            # OutputRetention.clean_auto(level=2) MUST succeed cleanly!
            OutputRetention.clean_auto(str(root), level=2)

            # CGAT validate_native_job_summary + capture() MUST both pass cleanly!
            if (CGAT_TOOLS / "refinement_native_checkpoint.py").is_file():
                from refinement_native_checkpoint import capture, validate_native_job_summary
                validated = validate_native_job_summary(summary_payload, jm_cfg)
                self.assertEqual(validated["hard_failures"], [])
                self.assertEqual(validated["total_jobs"], 3)
                invocation = SimpleNamespace(
                    required_outputs=[
                        "03.gap_filling/gap_filling_results.json",
                        "04.genome_integration/genome.filled.fasta",
                    ],
                    command=["degap"],
                )
                captured, _identities = capture(
                    ws_root, "degap", run_id, root, invocation, 0, job_log, ["chr1"], {}, [], None, require_units=False
                )
                self.assertEqual(captured["native_jobs"]["total_jobs"], 3)
                self.assertEqual(captured["native_jobs"]["hard_failures"], [])

    def test_p1_3_part2_extracts_internal_islands_across_micro_n_and_short_seed_length(self):
        """P1-3: Part2 preserves all non-N internal_islands when a <20 bp micro-N-run sits inside a <2,500 bp
        merged span AND when SeedLength < distance < 2,500."""
        import AutoGapfillerPart2 as part2
        import AutoGapfillerPart3 as part3
        import DirectBridge as db

        rng = random.Random(202612203)

        # Case A: 10 bp (<20 bp) micro-N-run between two 1,000 bp islands (distance = 2,010 < 2,500)
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            flank_l = _dna(rng, 4000)
            isl1 = _dna(rng, 1000)
            isl2 = _dna(rng, 1000)
            flank_r = _dna(rng, 4000)
            seq = flank_l + ("N" * 100) + isl1 + ("N" * 10) + isl2 + ("N" * 100) + flank_r
            genome = root / "genome.fa"
            genome.write_text(f">chr1\n{seq}\n")
            preproc = root / "01.reads_preprocessor"
            (preproc / "processed_reads").mkdir(parents=True)
            (preproc / "preprocessing_config.json").write_text(json.dumps({
                "hifi_stats": {"SeedLength": 4000},
                "ont_stats": {"SeedLength": 4000},
            }))

            part2.GapDetector(str(genome), str(root)).detect()
            cfg = json.loads((root / "02.gap_detection" / "gap_detection_config.json").read_text())
            gaps = cfg["gaps_by_chromosome"]["chr1"]["gaps"]
            self.assertEqual(len(gaps), 1)
            merged = gaps[0]
            self.assertEqual(len(merged["constituent_gaps"]), 2)
            self.assertEqual(len(merged["internal_islands"]), 2)
            self.assertEqual(merged["internal_islands"][0], {
                "start": 4101, "end": 5100, "length": 1000, "seq": isl1,
            })
            self.assertEqual(merged["internal_islands"][1], {
                "start": 5111, "end": 6110, "length": 1000, "seq": isl2,
            })
            self.assertEqual(
                [i["seq"] for i in merged["internal_islands"]],
                db.extract_baseline_internal_islands(genome, "chr1", [merged["start"] - 1, merged["end"]]),
            )
            # Verify Part3 bridge-locus.json marks internal_islands=True and fallback sub-jobs get exact flanks
            manager = part3.JobManager(str(root), {"thread": "1"})
            manager.setup_jobs()
            locus = json.loads((root / "03.gap_filling" / "chr1.1.bidirectional" / "bridge-locus.json").read_text())
            self.assertTrue(locus["internal_islands"])
            sub_jobs = manager.setup_constituent_fallback_jobs(manager.job_dirs, setup_threads=1)
            self.assertEqual(len(sub_jobs), 2)
            self.assertEqual(next(db.fasta(Path(sub_jobs[0]["job_dir"]) / "seqright.fasta"))[1], isl1)
            self.assertEqual(next(db.fasta(Path(sub_jobs[1]["job_dir"]) / "seqleft.fasta"))[1], isl2)

        # Case B: SeedLength (1,800) < distance (2,200) < 2,500
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            flank_l = _dna(rng, 4000)
            island = _dna(rng, 2200)
            flank_r = _dna(rng, 4000)
            seq = flank_l + ("N" * 100) + island + ("N" * 100) + flank_r
            genome = root / "genome.fa"
            genome.write_text(f">chr1\n{seq}\n")
            preproc = root / "01.reads_preprocessor"
            (preproc / "processed_reads").mkdir(parents=True)
            (preproc / "preprocessing_config.json").write_text(json.dumps({
                "hifi_stats": {"SeedLength": 1800},
                "ont_stats": {"SeedLength": 1800},
            }))

            part2.GapDetector(str(genome), str(root)).detect()
            cfg = json.loads((root / "02.gap_detection" / "gap_detection_config.json").read_text())
            gaps = cfg["gaps_by_chromosome"]["chr1"]["gaps"]
            self.assertEqual(len(gaps), 1)
            merged = gaps[0]
            self.assertEqual(len(merged["internal_islands"]), 1)
            self.assertEqual(merged["internal_islands"][0], {
                "start": 4101, "end": 6300, "length": 2200, "seq": island,
            })
            self.assertEqual(
                [i["seq"] for i in merged["internal_islands"]],
                db.extract_baseline_internal_islands(genome, "chr1", [merged["start"] - 1, merged["end"]]),
            )

    @unittest.skipUnless(shutil.which("minimap2"), "minimap2 required")
    def test_p2_1_batch_plan_excludes_island_swallowing_external_contig_and_keeps_read_scan(self):
        """P2-1: batch_plan() excludes external contigs that swallow a merged gap's internal island before
        external_winners(), keeps that gap out of external_closed, and allows batch_read_plan() to scan reads."""
        import DirectBridge as db

        rng = random.Random(202612204)
        flank_l = _dna(rng, 5000)
        island = _dna(rng, 2330)
        flank_r = _dna(rng, 5000)
        swallowed_fill = _dna(rng, 2500)
        preserving_fill = _dna(rng, 200) + island + _dna(rng, 200)

        norm_l = _dna(rng, 5000)
        norm_fill = _dna(rng, 600)
        norm_r = _dna(rng, 5000)

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            merged_dir = root / "chr1.1.bidirectional"
            norm_dir = root / "chr1.2.bidirectional"
            merged_dir.mkdir()
            norm_dir.mkdir()
            (merged_dir / "seqleft.fasta").write_text(f">L1\n{flank_l}\n")
            (merged_dir / "seqright.fasta").write_text(f">R1\n{flank_r}\n")
            (norm_dir / "seqleft.fasta").write_text(f">L2\n{norm_l}\n")
            (norm_dir / "seqright.fasta").write_text(f">R2\n{norm_r}\n")

            jobs = [
                {
                    "job_name": "chr1.1.bidirectional",
                    "job_dir": str(merged_dir),
                    "gap_info": {
                        "internal_islands": [{"start": 5101, "end": 7430, "length": len(island), "seq": island}]
                    },
                },
                {
                    "job_name": "chr1.2.bidirectional",
                    "job_dir": str(norm_dir),
                    "gap_info": {},
                },
            ]

            # External pool: ctg_swallow spans chr1.1 (dropping island); ctg_norm spans chr1.2 (normal gap)
            ext_pool = root / "external.fa"
            ext_pool.write_text(
                f">ctg_swallow\n{flank_l + swallowed_fill + flank_r}\n"
                f">ctg_norm\n{norm_l + norm_fill + norm_r}\n"
            )

            external_closed = db.batch_plan(jobs, ext_pool, 500, 500000, 1, root, parallel=False)
            self.assertNotIn("chr1.1.bidirectional", external_closed)
            self.assertIn("chr1.2.bidirectional", external_closed)

            plan1 = json.loads((merged_dir / "bridge-input.json").read_text())
            plan2 = json.loads((norm_dir / "bridge-input.json").read_text())
            self.assertIsNone(plan1["winner"])
            self.assertIsNotNone(plan2["winner"])

            # Verify batch_read_plan(..., skip_gaps=external_closed) DOES scan HiFi reads for chr1.1!
            preproc = root / "01.reads_preprocessor"
            (preproc / "processed_reads").mkdir(parents=True)
            hifi_pool = preproc / "processed_reads" / "hifi_reads.fa"
            hifi_pool.write_text(
                f">hifi_preserve_1\n{flank_l + preserving_fill + flank_r}\n"
                f">hifi_preserve_2\n{flank_l + preserving_fill + flank_r}\n"
            )
            db.batch_read_plan(jobs, preproc, 500, 500000, 1, root, skip_gaps=external_closed, parallel=False)
            rplan1 = json.loads((merged_dir / "read-bridge-plan.json").read_text())
            rplan2 = json.loads((norm_dir / "read-bridge-plan.json").read_text())
            self.assertEqual(len(rplan1["candidates"]), 2)
            self.assertEqual(rplan2["candidates"], [])

            # Also verify an external contig that DOES uniquely preserve the island IS accepted by batch_plan!
            ext_pool_ok = root / "external_ok.fa"
            ext_pool_ok.write_text(
                f">ctg_swallow\n{flank_l + swallowed_fill + flank_r}\n"
                f">ctg_preserve\n{flank_l + preserving_fill + flank_r}\n"
            )
            closed_ok = db.batch_plan([jobs[0]], ext_pool_ok, 500, 500000, 1, root, parallel=False)
            self.assertIn("chr1.1.bidirectional", closed_ok)
            plan1_ok = json.loads((merged_dir / "bridge-input.json").read_text())
            self.assertIsNotNone(plan1_ok["winner"])
            self.assertEqual(plan1_ok["winner"][0]["id"], "ctg_preserve")


if __name__ == "__main__":
    unittest.main()
