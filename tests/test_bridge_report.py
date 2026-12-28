"""Dedicated unit tests for DirectBridge visual HTML + inline SVG reports."""

from html.parser import HTMLParser
import importlib.util
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys
import unittest

BIN = Path(__file__).resolve().parents[1] / "bin"
sys.path.insert(0, str(BIN))

from FamilyReport import render_bridge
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


def _external_bridge_fixture():
    long_cigar = "1500=1X1200=2I800=1D1500=1X200=5I100="
    evidence = {
        "bridge_method": "external_contig_bridge",
        "support_reads": 0,
        "confidence_tier": "assembly_dual_anchor",
        "selection_reason": "maximum cardinality, aggregate dual-anchor identity/bp/MAPQ, source called fraction",
        "competing_gaps": ["Chr09.2"],
        "source": {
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
        },
        "alternative_candidates": [
            {
                "id": "h2tg000091l",
                "platform": "external",
                "strand": "-",
                "length": 24810,
                "source_called_ppm": 995000,
                "anchors": [
                    {"bp": 4100, "identity": 0.9910, "mapq": 48},
                    {"bp": 3980, "identity": 0.9895, "mapq": 45},
                ],
            }
        ],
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


def _read_consensus_fixture():
    seed = {
        "id": "m84001_read_seed",
        "molecule_id": "m84001_read_seed",
        "platform": "hifi",
        "strand": "-",
        "start": 8000,
        "end": 12400,
        "length": 4400,
        "molecule_length": 21500,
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
    sup2 = {
        "id": "m84001_read_sup2",
        "molecule_id": "m84001_read_sup2",
        "platform": "hifi",
        "strand": "+",
        "length": 4402,
        "anchors": [
            {"bp": 3710, "identity": 0.9975, "mapq": 60},
            {"bp": 3590, "identity": 0.9970, "mapq": 60},
        ],
    }
    sup3 = {
        "id": "m84001_read_sup3",
        "molecule_id": "m84001_read_sup3",
        "platform": "hifi",
        "strand": "+",
        "length": 4401,
        "anchors": [
            {"bp": 3680, "identity": 0.9970, "mapq": 60},
            {"bp": 3540, "identity": 0.9965, "mapq": 60},
        ],
    }
    prop_sha = "b" * 64
    evidence = {
        "bridge_method": "spanning_read_consensus",
        "support_reads": 3,
        "confidence_tier": "multi_molecule",
        "polish_method": "anchored_poa",
        "delivered_insert_sha256": prop_sha,
        "selection_reason": "HiFi support, independent molecules, mean identity, anchor bp, MAPQ",
        "source": seed,
        "supporting_molecules": [seed, sup2, sup3],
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
            "positive_voters": 5,
            "winner_votes": 3,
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
        # Same shell attributes & interactive controls as iterative render()
        html_attrs = dict(next(a for t, a in parsed.tags if t == "html"))
        self.assertEqual(html_attrs.get("lang"), "en")
        self.assertEqual(html_attrs.get("data-lang"), "en")
        self.assertEqual(html_attrs.get("data-theme"), "light")
        self.assertIn("data-lang-switch", html)
        self.assertIn('data-theme-toggle="1"', html)
        self.assertIn('html[data-theme="dark"]', html)
        self.assertEqual(sum(t == "script" for t, _ in parsed.tags), 1)
        # Zero duplicated "EN / 中文" slash labels anywhere in visible HTML text
        visible_text = " ".join(parsed.texts)
        self.assertNotRegex(visible_text, r"/\s*[\u4e00-\u9fff]")
        # Zero external links/scripts/images/fonts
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

    def test_external_contig_bridge_reuses_iterative_layout_and_cuts_clutter(self):
        data = _external_bridge_fixture()
        html = render_family_report_from_data(data)
        parsed = self.assert_shell_and_offline_safe(html)
        text = " ".join(parsed.texts)
        ov_html = _overview_html(html)
        ov_text_no_titles = " ".join(
            _ParsedHTML(re.sub(r"<title>.*?</title>", "", ov_html, flags=re.S)).texts
        )

        # Topbar matches iterative render(): format_display_title + single Closed badge
        self.assertIn("Chr09 · Gap 1", text)
        self.assertIn('class="fr-status-plate is-closed"', html)
        self.assertNotIn("br-banner", html)
        self.assertNotIn("br-kpis", html)

        # Exact 3-column fr-ov-kpis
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

        # Clutter & repetition removed from Overview visible text
        # 24,831 bp appears only in Col 1 (en+zh spans inside one KPI card), never in SVG text or banner
        self.assertNotIn("external_contig_bridge", ov_text_no_titles)
        self.assertNotIn("assembly_dual_anchor", ov_text_no_titles)
        self.assertNotIn("maximum cardinality", ov_text_no_titles)
        self.assertNotIn(data["bridge"]["source"]["id"], ov_text_no_titles)
        self.assertNotIn("Query [", ov_text_no_titles)
        self.assertNotIn("Target [", ov_text_no_titles)
        self.assertNotIn("L cut", ov_text_no_titles)

        # Clean compact SVG schematic + rich hover tooltips
        self.assertIn('class="graphic"', ov_html)
        self.assertIn('viewBox="0 0 1120 196"', ov_html)
        self.assertIn("L anchor · 10.5 kb", ov_html)
        self.assertIn("R anchor · 5.7 kb", ov_html)
        self.assertIn(">24.8 kb</text>", ov_html)
        self.assertIn('class="br-clip-nub"', ov_html)
        self.assertNotIn('class="overlap-bridge"', html)
        # Tooltips carry full coordinates, ID, cut, clip, and selection reason
        self.assertIn("10,496 bp · 99.83% · MAPQ 22", ov_html)
        self.assertIn("target [39,504, 50,000)", ov_html)
        self.assertIn("query [94,704, 105,200)", ov_html)
        self.assertIn("cut 105,200", ov_html)
        self.assertIn("clip 140 bp (tolerant_clip)", ov_html)
        self.assertIn(data["bridge"]["source"]["id"], ov_html)  # in title tooltips
        self.assertIn("maximum cardinality", ov_html)  # in tooltip, not main text

        # Runtime bar + dialog reused from render_runtime()
        self.assertIn('data-rt-open="1"', ov_html)
        self.assertIn('id="frRuntimeDialog"', html)

        # Only 2 chapters: Overview + 01 Evidence & provenance (all secondary details in collapsed drawers)
        self.assertEqual(html.count('<section class="chapter"'), 2)
        details_tags = [a for t, a in parsed.tags if t == "details"]
        self.assertGreaterEqual(len(details_tags), 5)
        self.assertTrue(all("open" not in a for a in details_tags))
        self.assertIn("Dual-anchor alignment", text)
        self.assertIn("Alternative candidates", text)
        self.assertIn("Sequence history & SHA-256", text)
        self.assertIn("Raw bridge evidence (JSON)", text)
        self.assertIn("Artifacts & provenance", text)

        # Secondary details preserved inside collapsed drawers
        self.assertIn("=5,300 X2 I7 D1 (11 ops)", text)
        self.assertIn("1500=1X1200=2I800=1D1500=1X200=5I100=", text)
        self.assertIn("h2tg000091l", text)
        self.assertIn("Chr09.2", text)
        self.assertIn(json.dumps(data["bridge"], indent=2), text)

        # Artifact links preserved
        links = {a["href"] for t, a in parsed.tags if t == "a" and "href" in a}
        self.assertTrue(
            {
                "Chr09.1.bidirectional.final.fa",
                "process.agp",
                "family-components.fa",
                "family-result.json",
                "families.json",
                "junction-evidence.json",
            }.issubset(links)
        )

    def test_read_consensus_bridge_renders_support_clusters_and_assessment_in_drawers(self):
        data = _read_consensus_fixture()
        html = render_family_report_from_data(data)
        parsed = self.assert_shell_and_offline_safe(html)
        text = " ".join(parsed.texts)
        ov_html = _overview_html(html)

        self.assertIn("Chr10 · Gap 1", text)
        self.assertIn("Spanning read consensus", ov_html)
        self.assertIn("3 reads", ov_html)
        self.assertIn("4,400 bp", ov_html)
        self.assertIn("4.4 kb", ov_html)
        # Secondary details inside collapsed drawers
        self.assertIn("anchored_poa", text)
        self.assertIn("21,500 bp", text)
        self.assertIn("m84001_read_seed", text)
        self.assertIn("m84001_read_sup2", text)
        self.assertIn("4,120 – 4,135 bp", text)
        self.assertIn("m84001_alt1", text)
        self.assertIn("read-slippage-v1", text)
        self.assertIn("3/5", text)

    def test_negative_overlap_and_zero_length_bridges(self):
        overlap = _external_bridge_fixture()
        overlap["gap_length"] = -1200
        overlap["bridge"]["source"]["length"] = -1200
        html_ov = render_bridge(overlap)
        self.assert_shell_and_offline_safe(html_ov)
        self.assertIn("Overlap trimmed", html_ov)
        self.assertIn("1,200 bp", html_ov)
        self.assertIn(">-1.2 kb</text>", html_ov)
        self.assertIn("Overlap", html_ov)

        exact = _external_bridge_fixture()
        exact["gap_length"] = 0
        exact["bridge"]["source"]["length"] = 0
        html_zero = render_bridge(exact)
        self.assert_shell_and_offline_safe(html_zero)
        self.assertIn("Direct join", html_zero)
        self.assertIn(">0 bp</text>", html_zero)

    def test_minimal_and_partial_evidence_fixtures_are_defensive(self):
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
        self.assertIn("Raw bridge evidence (JSON)", text)
        # Optional Alternative candidates drawer omitted when none exist
        self.assertNotIn("Alternative candidates", text)

        # Percent-scale identity (e.g. 99.4 instead of 0.994) and partial anchor dicts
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

        # No clip legend when neither anchor has a positive clip
        no_clip = _read_consensus_fixture()
        html_no_clip = render_bridge(no_clip)
        self.assertNotIn('class="br-swatch-clip"', html_no_clip)

    @unittest.skipUnless(shutil.which("node"), "Node required for bridge interactive control test")
    def test_bridge_script_controls_lang_theme_and_runtime_dialog(self):
        html = render_family_report_from_data(_external_bridge_fixture())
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
            ("external", _external_bridge_fixture()),
            ("read_consensus", _read_consensus_fixture()),
        ):
            with self.subTest(label=label):
                raw = render_family_report_from_data(fixture).encode("utf-8")
                job = fixture["final_sequence"][:-9]
                transformed, stats = mod.transform(raw, (), (), artifact_job=job)
                self.assertIn(b"Content-Security-Policy", transformed)
                self.assertEqual(stats["scripts"], 1)
                self.assertGreaterEqual(stats["detached_native_artifact_links"], 5)
                self.assertIn(b"<style>", transformed)
                self.assertIn(b"<svg", transformed)


if __name__ == "__main__":
    unittest.main()
