"""Dedicated unit tests for DirectBridge true-scale collinearity SVG reports & streamlined drawers."""

from html.parser import HTMLParser
import importlib.util
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import unittest

BIN = Path(__file__).resolve().parents[1] / "bin"
sys.path.insert(0, str(BIN))

import DirectBridge as db
from FamilyReport import _bridge_source_label, render_bridge
from FamilyResult import render_family_report_from_data


class _ParsedHTML(HTMLParser):
    def __init__(self, html):
        super().__init__()
        self.tags = []
        self.texts = []
        self.script = ""
        self._in_script = False
        self._in_style = False
        self.feed(html)

    def handle_starttag(self, tag, attrs):
        self.tags.append((tag, dict(attrs)))
        if tag == "script":
            self._in_script = True
        elif tag == "style":
            self._in_style = True

    def handle_endtag(self, tag):
        if tag == "script":
            self._in_script = False
        elif tag == "style":
            self._in_style = False

    def handle_data(self, data):
        if self._in_script:
            self.script += data
        elif not self._in_style:
            self.texts.append(data)


def _overview_html(html):
    m = re.search(r'<section class="chapter" id="fr-overview">.*?</section>', html, re.S)
    assert m is not None, "Missing #fr-overview section"
    return m.group(0)


def _evidence_html(html):
    m = re.search(r'<section class="chapter" id="fr-overview">.*?</section>(.*?)<footer>', html, re.S)
    assert m is not None, "Missing evidence chapter"
    return m.group(1)


def _external_bridge_fixture(*, with_display_id=False):
    long_cigar = "1500=1X1200=2I800=1D1500=1X200=5I100="
    src = {
        "id": "src_" + "a634ed9f" * 8,
        "platform": "external",
        "strand": "+",
        "start": 105200,
        "end": 130031,
        "length": 24831,
        "source_called_ppm": 999850,
        "sha256": "a" * 64,
        "anchors": [
            {
                "bp": 10496,
                "identity": 0.9983,
                "mapq": 22,
                "strand": "+",
                "clip": 0,
                "clip_mode": "exact",
                "cut": 105200,
                "query": [94704, 105200],
                "target": [39504, 50000],
                "cigar": long_cigar,
            },
            {
                "bp": 5705,
                "identity": 0.9989,
                "mapq": 60,
                "strand": "+",
                "clip": 140,
                "clip_mode": "tolerant_clip",
                "cut": 130031,
                "query": [130171, 135876],
                "target": [140, 5845],
                "cigar": "5695=10X",
            },
        ],
    }
    if with_display_id:
        src["display_id"] = "DS1_hifiasm_bp_p_ctg:ptg000065l"
    alt = {
        "id": "src_" + "b7210c4a" * 8,
        "display_id": "DS2_hifiasm:h2tg000091l",
        "platform": "external",
        "strand": "-",
        "length": 24810,
        "source_called_ppm": 995000,
        "anchors": [
            {"bp": 4100, "identity": 0.9910, "mapq": 48},
            {"bp": 3980, "identity": 0.9895, "mapq": 45},
        ],
    }
    evidence = {
        "bridge_method": "external_contig_bridge",
        "support_reads": 0,
        "confidence_tier": "assembly_dual_anchor",
        "selection_reason": "maximum cardinality, aggregate dual-anchor identity/bp/MAPQ, source called fraction",
        "competing_gaps": ["Chr09.2"],
        "source": src,
        "alternative_candidates": [alt],
    }
    return {
        "status": "closed",
        "family_search_status": "exhausted",
        "final_sequence": "Chr09.1.bidirectional.final.fa",
        "gap_length": 24831,
        "total_rounds": 0,
        "bridge_method": "external_contig_bridge",
        "winner": {
            "left_family": "L",
            "right_family": "R",
            "left_version": 0,
            "right_version": 0,
            "bridge_method": "external_contig_bridge",
        },
        "families": [
            {
                "key": "L",
                "direction": "rightward",
                "attempts": 0,
                "added_bases": 0,
                "stop_reason": None,
                "versions": [{"number": 0, "length": 50000, "sha256": "1" * 64}],
            },
            {
                "key": "R",
                "direction": "leftward",
                "attempts": 0,
                "added_bases": 0,
                "stop_reason": None,
                "versions": [{"number": 0, "length": 50000, "sha256": "2" * 64}],
            },
        ],
        "junction": {
            "mode": "gap",
            "gap_length": 24831,
            "overlap_trim": 0,
            "flank_length_delta": 0,
        },
        "connection_diagnostics": [],
        "bridge": evidence,
        "runtime": {"total_s": 4.25},
    }


def _chr10_overlap_rev_fixture():
    """Realistic Chr10-like -6,628 bp negative-gap overlap on reverse (-) strand."""
    data = _external_bridge_fixture(with_display_id=True)
    data["final_sequence"] = "Chr10.1.bidirectional.final.fa"
    data["gap_length"] = -6628
    data["junction"] = {
        "mode": "overlap",
        "gap_length": -6628,
        "overlap_trim": 6628,
        "flank_length_delta": 0,
    }
    data["bridge"]["source"] = {
        "id": "src_" + "c9912f01" * 8,
        "display_id": "DS1_hifiasm_bp_p_ctg:ptg000018l",
        "platform": "external",
        "strand": "-",
        "start": 78000,
        "end": 84628,
        "length": -6628,
        "molecule_length": 120000,
        "source_called_ppm": 1_000_000,
        "anchors": [
            {
                "bp": 12000,
                "identity": 0.9994,
                "mapq": 60,
                "strand": "-",
                "clip": 0,
                "clip_mode": "exact",
                "cut": 42000,
                "query": [78000, 90000],
                "target": [38000, 50000],
                "cigar": "11993=7X",
            },
            {
                "bp": 10628,
                "identity": 0.9991,
                "mapq": 60,
                "strand": "-",
                "clip": 0,
                "clip_mode": "exact",
                "cut": 35372,
                "query": [74000, 84628],
                "target": [0, 10628],
                "cigar": "10618=10X",
            },
        ],
    }
    data["bridge"]["alternative_candidates"] = []
    data["bridge"]["competing_gaps"] = []
    return data


def _read_consensus_fixture(*, n_support=3):
    seed = {
        "id": "m84001_read_seed",
        "molecule_id": "m84001_read_seed",
        "platform": "hifi",
        "strand": "-",
        "start": 8000,
        "end": 12400,
        "length": 4400,
        "molecule_length": 21500,
        "source_called_ppm": 1_000_000,
        "anchors": [
            {
                "bp": 3800,
                "identity": 0.9990,
                "mapq": 60,
                "strand": "-",
                "clip": 0,
                "clip_mode": "exact",
                "cut": 8000,
                "query": [13500, 17300],
                "target": [6200, 10000],
                "cigar": "3796=4X",
            },
            {
                "bp": 3650,
                "identity": 0.9980,
                "mapq": 60,
                "strand": "-",
                "clip": 0,
                "clip_mode": "exact",
                "cut": 12400,
                "query": [5450, 9100],
                "target": [0, 3650],
                "cigar": "3643=7X",
            },
        ],
    }
    supporting = [seed]
    for i in range(2, n_support + 1):
        supporting.append({
            "id": f"m84001_read_sup{i}",
            "molecule_id": f"m84001_read_sup{i}",
            "platform": "hifi",
            "strand": "+",
            "length": 4400 + (i % 3),
            "source_called_ppm": 1_000_000,
            "anchors": [
                {"bp": 3710 - i * 10, "identity": 0.9975, "mapq": 60},
                {"bp": 3590 - i * 10, "identity": 0.9970, "mapq": 60},
            ],
        })
    prop_sha = "b" * 64
    evidence = {
        "bridge_method": "spanning_read_consensus",
        "support_reads": n_support,
        "confidence_tier": "multi_molecule",
        "polish_method": "anchored_poa",
        "delivered_insert_sha256": prop_sha,
        "selection_reason": "HiFi support, independent molecules, mean identity, anchor bp, MAPQ",
        "source": seed,
        "supporting_molecules": supporting,
        "alternative_clusters": [
            {
                "lengths": [4120, 4135],
                "molecules": ["m84001_alt1", "m84001_alt2"],
                "molecule_ids": ["m84001_alt1", "m84001_alt2"],
            },
        ],
        "assessment": {
            "policy": "read-slippage-v1",
            "decision": "pass",
            "reason": None,
            "positive_voters": n_support + 2,
            "winner_votes": n_support,
            "positive_clusters": 2,
            "singleton_clusters": 0,
            "min_bp": 4120,
            "max_bp": 4402,
            "severe_dispersion": False,
            "seed_top10_5mer_fraction": 0.12,
            "wing_sha256": ["1" * 64, "2" * 64],
            "wing_no_complex_block": [False, False],
            "proposal_sha256": prop_sha,
            "best_paired_mapq": 60,
            "locus_proof": None,
        },
    }
    data = _external_bridge_fixture()
    data.update(
        final_sequence="Chr10.1.bidirectional.final.fa",
        gap_length=4400,
        bridge_method="spanning_read_consensus",
        bridge=evidence,
    )
    return data


class DirectBridgeReportTests(unittest.TestCase):
    def assert_shell_and_offline_safe(self, html):
        parsed = _ParsedHTML(html)
        self.assertTrue(any(t == "meta" and a.get("name") == "viewport" for t, a in parsed.tags))
        self.assertEqual(sum(t == "h1" for t, _ in parsed.tags), 1)
        html_attrs = dict(next(a for t, a in parsed.tags if t == "html"))
        self.assertEqual(html_attrs.get("lang"), "en")
        self.assertEqual(html_attrs.get("data-lang"), "en")
        self.assertEqual(html_attrs.get("data-theme"), "light")
        self.assertIn("data-lang-switch", html)
        self.assertIn('data-theme-toggle="1"', html)
        self.assertIn('html[data-theme="dark"]', html)
        self.assertEqual(sum(t == "script" for t, _ in parsed.tags), 1)
        visible_text = " ".join(parsed.texts)
        self.assertNotRegex(visible_text, r"/\s*[\u4e00-\u9fff]")
        for tag, attrs in parsed.tags:
            self.assertNotIn(tag, {"iframe", "object", "embed", "base", "form", "frameset"})
            for attr in ("src", "href", "xlink:href", "poster", "data", "action", "formaction"):
                val = attrs.get(attr, "")
                if not val:
                    continue
                self.assertFalse(val.startswith(("http://", "https://", "//", "javascript:")), (tag, attr, val))
        styles = "\n".join(re.findall(r"<style[^>]*>(.*?)</style>", html, re.S | re.I))
        self.assertNotRegex(styles, r"@import")
        for m in re.finditer(r"url\(\s*(?:'([^']*)'|\"([^\"]*)\"|([^)]*))\s*\)", styles, re.I):
            ref = next(v for v in m.groups() if v is not None).strip()
            self.assertTrue(ref.startswith("#"), ref)
        return parsed

    def test_external_contig_bridge_true_scale_collinearity_and_streamlined_drawers(self):
        data = _external_bridge_fixture(with_display_id=True)
        html = render_family_report_from_data(data)
        parsed = self.assert_shell_and_offline_safe(html)
        text = " ".join(parsed.texts)
        ov_html = _overview_html(html)
        ev_html = _evidence_html(html)
        ov_text_no_titles = " ".join(
            _ParsedHTML(re.sub(r"<title>.*?</title>", "", ov_html, flags=re.S)).texts
        )

        # Topbar + 3-column fr-ov-kpis
        self.assertIn("Chr09 · Gap 1", text)
        self.assertIn('class="fr-status-plate is-closed"', html)
        self.assertIn('class="fr-ov-kpis"', ov_html)
        self.assertEqual(len(re.findall(r'class="fr-ov-kpi(?:\s|")', ov_html)), 3)
        self.assertIn("Gap filled", ov_text_no_titles)
        self.assertIn("24,831 bp", ov_text_no_titles)
        self.assertIn("External contig bridge", ov_text_no_titles)
        self.assertIn("10,496 bp", ov_text_no_titles)
        self.assertIn("99.83%", ov_text_no_titles)
        self.assertIn("MAPQ 22", ov_text_no_titles)
        self.assertIn("5,705 bp", ov_text_no_titles)
        self.assertIn("99.89%", ov_text_no_titles)
        self.assertIn("MAPQ 60", ov_text_no_titles)

        # Collinearity heading + exact display_id (untruncated) + raw ID only in tooltip
        self.assertIn("Bridge collinearity", ov_text_no_titles)
        self.assertIn("跨桥共线图", ov_text_no_titles)
        self.assertNotIn("Bridge schematic", ov_text_no_titles)
        self.assertIn("DS1_hifiasm_bp_p_ctg:ptg000065l", ov_text_no_titles)
        self.assertNotIn(data["bridge"]["source"]["id"], ov_text_no_titles)
        self.assertIn(data["bridge"]["source"]["id"], ov_html)
        self.assertIn("maximum cardinality", ov_html)
        self.assertNotIn("maximum cardinality", ov_text_no_titles)

        # True-scale 2-track collinearity SVG (1120 x 216) with real bp ticks, break marks, and clip nub
        self.assertIn('viewBox="0 0 1120 216"', ov_html)
        self.assertIn("50 Kb", ov_text_no_titles)
        self.assertIn("94.7 Kb", ov_text_no_titles)
        self.assertIn("135.9 Kb", ov_text_no_titles)
        self.assertIn("24.8 kb", ov_text_no_titles)
        self.assertIn('class="seg-break"', ov_html)
        self.assertIn('class="br-clip-nub"', ov_html)
        self.assertNotIn('class="overlap-bridge"', html)
        self.assertIn("target [39,504, 50,000)", ov_html)
        self.assertIn("query [94,704, 105,200)", ov_html)
        self.assertIn("cut 105,200", ov_html)
        self.assertIn("clip 140 bp (tolerant_clip)", ov_html)

        # Runtime bar + dialog
        self.assertIn('data-rt-open="1"', ov_html)
        self.assertIn('id="frRuntimeDialog"', html)

        # Streamlined 01 Evidence & provenance: NO Raw JSON, NO 0-round Sequence history
        self.assertEqual(html.count('<section class="chapter"'), 2)
        self.assertNotIn("Raw bridge evidence (JSON)", text)
        self.assertNotIn("Sequence history & SHA-256", text)
        self.assertNotIn("Dual-anchor alignment", text)
        self.assertIn("Alignment coordinates", text)
        self.assertIn("Alternative candidates", text)
        self.assertIn("Artifacts", text)
        self.assertNotIn("Artifacts & provenance", text)

        # All drawers & inline CIGAR folds collapsed by default
        details_tags = [a for t, a in parsed.tags if t == "details"]
        self.assertTrue(all("open" not in a for a in details_tags))

        # Alignment coordinates table: ONLY Side, Target, Query, Cut, CIGAR (no duplicate Length/Identity/MAPQ)
        align_tbl = re.search(r'Alignment coordinates.*?</table>', ev_html, re.S)
        self.assertIsNotNone(align_tbl)
        align_headers = re.findall(r'<th scope="col">(.*?)</th>', align_tbl.group(0), re.S)
        self.assertEqual(len(align_headers), 5)
        align_head_txt = " ".join(_ParsedHTML(" ".join(align_headers)).texts)
        for col in ("Side", "Target", "Query", "Cut", "CIGAR"):
            self.assertIn(col, align_head_txt)
        for dup in ("Length", "Identity", "MAPQ"):
            self.assertNotIn(dup, align_head_txt)
        # Non-100% called note present; full metrics preserved in row tooltip; CIGAR inline inside cell
        self.assertIn("99.98%", ev_html)
        self.assertIn('class="br-cigar-cell"', align_tbl.group(0))
        self.assertIn('class="br-cigar-fold"', align_tbl.group(0))
        self.assertIn("=5,300 X2 I7 D1 (11 ops)", align_tbl.group(0))
        self.assertIn("1500=1X1200=2I800=1D1500=1X200=5I100=", align_tbl.group(0))
        self.assertIn("10,496 bp · 99.83% · MAPQ 22", align_tbl.group(0))

        # Alternative candidates uses display_id, omits uniform Platform column, keeps sub-100% called note
        alt_tbl = re.search(r'Alternative candidates.*?</table>', ev_html, re.S)
        self.assertIsNotNone(alt_tbl)
        alt_headers = re.findall(r'<th scope="col">(.*?)</th>', alt_tbl.group(0), re.S)
        alt_head_txt = " ".join(_ParsedHTML(" ".join(alt_headers)).texts)
        self.assertNotIn("Platform", alt_head_txt)
        self.assertIn("DS2_hifiasm:h2tg000091l", alt_tbl.group(0))
        self.assertIn(data["bridge"]["alternative_candidates"][0]["id"], alt_tbl.group(0))
        self.assertIn("called 99.50%", alt_tbl.group(0))
        self.assertIn("Chr09.2", text)

        # Core Artifacts only (no family-components.fa, families.json, or connection-diagnostics.json)
        links = {a["href"] for t, a in parsed.tags if t == "a" and "href" in a}
        self.assertEqual(
            links,
            {
                "Chr09.1.bidirectional.final.fa",
                "process.agp",
                "family-result.json",
                "junction-evidence.json",
            },
        )

    def test_chr10_reverse_strand_overlap_renders_three_track_collinearity(self):
        data = _chr10_overlap_rev_fixture()
        html = render_family_report_from_data(data)
        parsed = self.assert_shell_and_offline_safe(html)
        ov_html = _overview_html(html)
        ev_html = _evidence_html(html)
        ov_text_no_titles = " ".join(
            _ParsedHTML(re.sub(r"<title>.*?</title>", "", ov_html, flags=re.S)).texts
        )

        self.assertIn("Chr10 · Gap 1", ov_text_no_titles + " " + " ".join(parsed.texts))
        self.assertIn("Overlap trimmed", ov_text_no_titles)
        self.assertIn("6,628 bp", ov_text_no_titles)
        # 3-track collinearity SVG (1120 x 258): L flank, Bridge, R flank
        self.assertIn('viewBox="0 0 1120 258"', ov_html)
        self.assertIn("L flank", ov_text_no_titles)
        self.assertIn("Bridge", ov_text_no_titles)
        self.assertIn("R flank", ov_text_no_titles)
        self.assertIn('class="br-overlap-band"', ov_html)
        self.assertIn('class="br-overlap-seg"', ov_html)
        self.assertIn("DS1_hifiasm_bp_p_ctg:ptg000018l (-)", ov_text_no_titles)
        # Descending query coords for '-' strand: 90 Kb -> 74 Kb
        self.assertIn("90 Kb → 74 Kb", ov_text_no_titles)
        self.assertIn("-6.6 kb", ov_text_no_titles)
        # 100.00% called noise omitted everywhere
        self.assertNotIn("100.00%", ev_html)
        # Optional candidates drawer omitted when no alternatives/support/clusters/competing_gaps/assessment
        self.assertNotIn("Alternative candidates", ev_html)
        self.assertNotIn("Supporting reads", ev_html)

    def test_read_consensus_bridge_renders_stacked_support_track_and_supporting_reads_drawer(self):
        data = _read_consensus_fixture(n_support=3)
        html = render_family_report_from_data(data)
        parsed = self.assert_shell_and_offline_safe(html)
        text = " ".join(parsed.texts)
        ov_html = _overview_html(html)
        ev_html = _evidence_html(html)

        self.assertIn("Spanning read consensus", ov_html)
        self.assertIn("3 reads", ov_html)
        self.assertIn("4,400 bp", ov_html)
        # Base 216 + 3 * 20 + 8 = 284
        self.assertIn('viewBox="0 0 1120 284"', ov_html)
        self.assertIn('class="br-sup-seed"', ov_html)
        self.assertIn('class="br-sup-bar"', ov_html)
        self.assertIn("m84001_read_seed", ov_html)
        self.assertIn("m84001_read_sup2", ov_html)
        self.assertIn("m84001_read_sup3", ov_html)
        # '-' strand descending query ticks (17.3 Kb before 5.5 Kb)
        self.assertLess(ov_html.index("17.3 Kb"), ov_html.index("5.5 Kb"))

        # Streamlined drawer naming: Supporting reads (not Alternative candidates) when no alternatives
        self.assertIn("Supporting reads", ev_html)
        self.assertNotIn("Alternative candidates", ev_html)
        self.assertIn("Polish", ev_html)
        self.assertIn("anchored_poa", ev_html)
        self.assertNotIn("called 100.00%", ev_html)
        self.assertIn("4,120 – 4,135 bp", text)
        self.assertIn("m84001_alt1", text)
        self.assertIn("read-slippage-v1", text)
        self.assertIn("3/5", text)

        # >6 supporting reads renders capped 6 bars + "+2 more supporting reads" note
        many = _read_consensus_fixture(n_support=8)
        html_many = render_family_report_from_data(many)
        self.assert_shell_and_offline_safe(html_many)
        ov_many = _overview_html(html_many)
        self.assertIn("+2 more supporting reads", ov_many)
        self.assertIn("另有 2 条支持读段", ov_many)
        self.assertNotIn("m84001_read_sup7", ov_many)

    def test_source_label_preference_platform_column_and_multi_version_history(self):
        self.assertEqual(
            _bridge_source_label({"display_id": "DS1:ctg1", "molecule_id": "mol1", "id": "src_1"}),
            ("DS1:ctg1", "src_1"),
        )
        self.assertEqual(
            _bridge_source_label({"molecule_id": "mol1", "id": "src_1"}),
            ("mol1", "src_1"),
        )
        self.assertEqual(
            _bridge_source_label({"id": "src_1"}),
            ("src_1", "src_1"),
        )

        # Mixed platforms in candidates table -> Platform column IS shown; 100% called noise omitted
        data = _external_bridge_fixture(with_display_id=True)
        data["bridge"]["alternative_candidates"].append({
            "id": "ont_read_42",
            "molecule_id": "ont_orig_42",
            "platform": "ont",
            "length": 24800,
            "source_called_ppm": 1_000_000,
            "anchors": [{"bp": 3200, "identity": 0.98, "mapq": 50}, {"bp": 3100, "identity": 0.98, "mapq": 50}],
        })
        # Also include supporting_molecules to verify "Candidates & support" title
        data["bridge"]["supporting_molecules"] = [data["bridge"]["source"]]
        # Add a second version on L to confirm Sequence history appears ONLY when len(versions) > 1
        data["families"][0]["versions"].append({"number": 1, "length": 51000, "sha256": "3" * 64})
        html = render_bridge(data)
        self.assert_shell_and_offline_safe(html)
        ev_html = _evidence_html(html)
        self.assertIn("Candidates &amp; support", ev_html)
        self.assertIn("Platform", ev_html)
        self.assertIn("ont_orig_42", ev_html)
        self.assertNotIn("called 100.00%", ev_html)
        self.assertIn("Sequence history &amp; SHA-256", ev_html)

    def test_zero_length_direct_join_and_minimal_fallback(self):
        exact = _external_bridge_fixture(with_display_id=True)
        exact["gap_length"] = 0
        exact["bridge"]["source"]["length"] = 0
        exact["bridge"]["source"]["anchors"][0]["query"] = [94704, 105200]
        exact["bridge"]["source"]["anchors"][0]["target"] = [39504, 50000]
        exact["bridge"]["source"]["anchors"][0]["clip"] = 0
        exact["bridge"]["source"]["anchors"][1]["query"] = [105200, 110905]
        exact["bridge"]["source"]["anchors"][1]["target"] = [0, 5705]
        exact["bridge"]["source"]["anchors"][1]["clip"] = 0
        html_zero = render_bridge(exact)
        self.assert_shell_and_offline_safe(html_zero)
        self.assertIn("Direct join", html_zero)
        self.assertIn("Direct join · 0 bp", html_zero)

        minimal = {
            "status": "closed",
            "final_sequence": "chr1.gap1.final.fa",
            "gap_length": 750,
            "bridge": {
                "bridge_method": "read_direct_bridge",
                "selection_reason": "only candidate",
            },
        }
        html = render_bridge(minimal)
        parsed = self.assert_shell_and_offline_safe(html)
        text = " ".join(parsed.texts)
        self.assertIn("chr1.gap1", text)
        self.assertIn("Read direct bridge", text)
        self.assertIn("750 bp", text)
        self.assertIn("Anchor coordinates not recorded", html)
        self.assertIn("No per-anchor alignment coordinates recorded.", text)
        self.assertNotIn("Raw bridge evidence (JSON)", text)
        self.assertNotIn("Alternative candidates", text)
        links = {a["href"] for t, a in parsed.tags if t == "a" and "href" in a}
        self.assertEqual(links, {"chr1.gap1.final.fa", "process.agp", "family-result.json"})

        # Partial anchor without target/query falls back gracefully to schematic
        partial = {
            "status": "closed",
            "final_sequence": "chr2.gap3.final.fa",
            "gap_length": 1,
            "bridge": {
                "bridge_method": "external_contig_bridge",
                "source": {
                    "id": "contig_" + "x" * 60,
                    "anchors": [{"bp": 500, "identity": 99.4, "mapq": 40}],
                },
                "alternative_candidates": [{"id": "alt_minimal"}],
            },
        }
        html2 = render_bridge(partial)
        self.assert_shell_and_offline_safe(html2)
        self.assertIn("99.40%", html2)
        self.assertIn("alt_minimal", html2)
        self.assertIn("Anchor coordinates not recorded", html2)

    def test_xss_escaping_and_unsafe_final_sequence_href_rejected(self):
        evil = '<script>alert("xss")</script>&"'
        data = {
            "status": "closed",
            "final_sequence": evil,
            "gap_length": 100,
            "bridge": {
                "bridge_method": evil,
                "selection_reason": evil,
                "source": {
                    "id": evil,
                    "display_id": evil,
                    "platform": evil,
                    "anchors": [
                        {
                            "bp": 600,
                            "identity": 0.99,
                            "mapq": 50,
                            "strand": "+",
                            "clip": 0,
                            "clip_mode": evil,
                            "cut": 600,
                            "query": [0, 600],
                            "target": [0, 600],
                            "cigar": evil,
                        }
                    ],
                },
                "alternative_candidates": [{"id": evil, "note": evil}],
            },
        }
        html = render_bridge(data)
        parsed = self.assert_shell_and_offline_safe(html)
        self.assertNotIn("<script>alert", html)
        self.assertIn(evil, " ".join(parsed.texts))
        hrefs = [a["href"] for t, a in parsed.tags if t == "a" and "href" in a]
        self.assertFalse(any("alert" in h or "<" in h for h in hrefs))

    def test_defensive_non_numeric_and_boolean_fields_plus_clip_legend(self):
        data = _external_bridge_fixture()
        data["families"][0]["versions"][0]["length"] = "not-a-number"
        data["families"][1]["versions"][0]["length"] = True
        data["evidence_artifacts"] = ["unexpected-list"]
        data["bridge"]["source"]["start"] = True
        data["bridge"]["source"]["end"] = False
        data["bridge"]["source"]["anchors"][0]["mapq"] = True
        data["bridge"]["source"]["anchors"][0]["identity"] = "nan"
        data["bridge"]["source"]["anchors"][1]["mapq"] = "high"
        html = render_bridge(data)
        parsed = self.assert_shell_and_offline_safe(html)
        text = " ".join(parsed.texts)
        self.assertIn(".rt-badge.tone-neutral", html)
        self.assertIn("br-swatch-clip", html)
        self.assertNotIn("MAPQ True", text)
        self.assertNotIn("[1, 0)", text)
        self.assertIn("MAPQ —", text)

        no_clip = _read_consensus_fixture()
        html_no_clip = render_bridge(no_clip)
        self.assertNotIn('class="br-swatch-clip"', html_no_clip)

    def test_direct_bridge_load_external_display_ids_helper(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            pool_sha = "a1b2c3d4e5f6"
            pool = root / f"{pool_sha}.fa"
            pool.write_text(">src_1\nACGT\n>src_2\nTGCA\n")

            # Missing receipt -> empty dict
            self.assertEqual(db._load_external_display_ids(pool), {})

            # Corrupt JSON + non-matching sha256 -> ignored gracefully
            (root / "00_corrupt.json").write_text("{not valid json")
            (root / "01_wrong.json").write_text(json.dumps({
                "sha256": "other_sha",
                "members": {"src_1": {"dataset": "WRONG", "contig": "ctgX"}},
            }))
            self.assertEqual(db._load_external_display_ids(pool), {})

            # Matching receipt with valid + incomplete member entries
            (root / "02_receipt.json").write_text(json.dumps({
                "sha256": pool_sha,
                "members": {
                    "src_1": {"dataset": "DS1_hifiasm_bp_p_ctg", "contig": "ptg000065l"},
                    "src_2": {"dataset": "DS2", "contig": ""},
                    "src_3": "malformed",
                },
            }))
            self.assertEqual(
                db._load_external_display_ids(pool),
                {"src_1": "DS1_hifiasm_bp_p_ctg:ptg000065l"},
            )

            # Nonexistent path -> empty dict, no exception
            self.assertEqual(db._load_external_display_ids(root / "missing.fa"), {})
            self.assertEqual(db._load_external_display_ids(None), {})

    @unittest.skipUnless(shutil.which("node"), "Node required for bridge interactive control test")
    def test_bridge_script_controls_lang_theme_and_runtime_dialog(self):
        html = render_family_report_from_data(_external_bridge_fixture(with_display_id=True))
        script = _ParsedHTML(html).script
        subprocess.run(["node", "--check"], input=script, text=True, check=True)
        harness = """
const assert = require('node:assert/strict');
class El {
  constructor(attrs={}){this.attrs={...attrs};this.open=false;}
  getAttribute(k){return this.attrs[k] ?? null;}
  setAttribute(k,v){this.attrs[k]=String(v);}
  removeAttribute(k){delete this.attrs[k];}
  closest(sel){return this._closest && this._closest[sel] ? this._closest[sel] : null;}
  showModal(){this.open=true;}
  close(){this.open=false;}
}
const dlg=new El();
const docEl=new El({'data-lang':'en','data-theme':'light'});
const langZh=new El({'data-lang':'zh','aria-pressed':'false'}), langEn=new El({'data-lang':'en','aria-pressed':'true'});
const docHandlers={};
const document={
  documentElement:docEl,
  querySelector:()=>null,
  getElementById:id=>id==='frRuntimeDialog'?dlg:null,
  querySelectorAll:s=>s.includes('data-lang')?[langZh,langEn]:[],
  addEventListener:(k,f)=>{docHandlers[k]=f;},
};
"""
        assertions = """
const openTarget=new El(); openTarget._closest={'[data-rt-open]':openTarget};
docHandlers.click({target:openTarget});
assert.equal(dlg.open,true);
const closeTarget=new El(); closeTarget._closest={'[data-rt-close]':closeTarget};
docHandlers.click({target:closeTarget});
assert.equal(dlg.open,false);
docHandlers.click({target:openTarget});
assert.equal(dlg.open,true);
docHandlers.click({target:dlg});
assert.equal(dlg.open,false);
const themeBtn=new El(); themeBtn._closest={'[data-theme-toggle]':themeBtn};
docHandlers.click({target:themeBtn});
assert.equal(docEl.getAttribute('data-theme'),'dark');
assert.equal(themeBtn.getAttribute('aria-pressed'),'true');
langZh._closest={'[data-lang-switch] button[data-lang]':langZh};
docHandlers.click({target:langZh});
assert.equal(docEl.getAttribute('data-lang'),'zh');
assert.equal(docEl.lang,'zh-CN');
assert.equal(langZh.getAttribute('aria-pressed'),'true');
assert.equal(langEn.getAttribute('aria-pressed'),'false');
"""
        subprocess.run(["node"], input=harness + script + assertions, text=True, check=True)

    def test_cgat_refinement_native_reports_sanitizer_accepts_bridge_html(self):
        sanitizer_path = Path("/home/xbzhang/CGAT/GPM2.0/server/tools/refinement_native_reports.py")
        if not sanitizer_path.is_file():
            self.skipTest("CGAT refinement_native_reports.py not present on this host")
        spec = importlib.util.spec_from_file_location("cgat_refinement_native_reports", sanitizer_path)
        mod = importlib.util.module_from_spec(spec)
        sys.modules[spec.name] = mod
        spec.loader.exec_module(mod)

        for label, fixture in (
            ("external", _external_bridge_fixture(with_display_id=True)),
            ("overlap_rev", _chr10_overlap_rev_fixture()),
            ("read_consensus", _read_consensus_fixture()),
        ):
            with self.subTest(label=label):
                raw = render_family_report_from_data(fixture).encode("utf-8")
                job = fixture["final_sequence"][:-9]
                transformed, stats = mod.transform(raw, (), (), artifact_job=job)
                self.assertIn(b"Content-Security-Policy", transformed)
                self.assertEqual(stats["scripts"], 1)
                self.assertGreaterEqual(stats["detached_native_artifact_links"], 3)
                self.assertIn(b"<style>", transformed)
                self.assertIn(b"<svg", transformed)


if __name__ == "__main__":
    unittest.main()
