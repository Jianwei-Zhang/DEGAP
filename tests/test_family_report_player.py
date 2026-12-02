"""Offline bidirectional report, using real-schema evidence without sequence I/O."""

import copy
from html.parser import HTMLParser
from hashlib import sha256
import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
from FamilyResult import render_family_report_from_data as render
from ExtensionFamilies import fingerprint
from FamilyResult import SCHEMA
from render_family_report import write_preview


class Page(HTMLParser):
    def __init__(self, html):
        super().__init__()
        self.tags = []
        self.script = ""
        self.in_script = False
        self.feed(html)

    def handle_starttag(self, tag, attrs):
        self.tags.append((tag, dict(attrs)))
        if tag == "script":
            self.in_script = True

    def handle_endtag(self, tag):
        if tag == "script":
            self.in_script = False

    def handle_data(self, value):
        if self.in_script:
            self.script += value

    def attributes(self, tag):
        return [a for t, a in self.tags if t == tag]


def fixture(single=False, closed=True):
    counts = [1, 0] if single else [2, 1]
    families = [
        dict(
            key=s,
            direction=direction,
            attempts=n,
            added_bases=100 * n,
            stop_reason=None,
            versions=[
                dict(number=i, length=1000 + i * 100, sha256=str(i) * 64, path="/private/reads/sequence.fa")
                for i in range(n + 1)
            ],
        )
        for s, direction, n in zip("LR", ("rightward", "leftward"), counts)
    ]
    a, b = counts
    w = dict(
        left_family="L",
        right_family="R",
        left_version=a,
        right_version=b,
        left_start=900,
        left_end=1000 + 100 * a,
        right_start=2,
        right_end=130,
        overlap=127,
        identity=99.2,
        overhang=2,
        evidence={"stage": "full", "plan_path": "/private/plan"},
    )
    diagnostics = [
        dict(
            left_family="L",
            right_family="R",
            left_version=i,
            right_version=k,
            status="eligible" if closed and (i, k) == (a, b) else "rejected",
            reason="eligible_connection" if closed and (i, k) == (a, b) else "overlap_below_minimum",
            stages=[
                {
                    "stage": "fast",
                    "blocks": 2,
                    "rejections": {"blocks": 2, "short": 2},
                    "reason": "overlap_below_minimum",
                }
            ],
        )
        for i in range(a + 1)
        for k in range(b + 1)
    ]
    return dict(
        families=families,
        winner=w if closed else None,
        status="closed" if closed else "exhausted",
        gap_length=20 if closed else None,
        total_rounds=a + b,
        final_sequence="sample.final.fa",
        search_contract="fixture",
        connection_diagnostics=diagnostics,
        evidence_artifacts={"unsafe": "other.fa"},
    )


class FamilyPlayerTests(unittest.TestCase):
    def test_shared_round_chart_counts_each_gain_once(self):
        html = render(fixture())
        for value in (
            "Round 1 · L +100 bp cumulative",
            "Round 2 · R +100 bp cumulative",
            "Round 3 · L +200 bp cumulative",
            "L/v2 · 1,200 bp",
            "R/v1 · 1,100 bp",
        ):
            self.assertIn(value, html)
        self.assertNotIn("Round 2 · L +200 bp cumulative", html)

    def test_historical_winner_is_not_replaced_by_latest_peer(self):
        data = fixture()
        data["winner"]["right_version"] = 0
        data["connection_diagnostics"] = []
        html = render(data)
        self.assertIn("L/v2 × R/v0: Winner", html)
        self.assertIn("R/v1 · 1,100 bp", html)  # live round state
        self.assertIn("R/v0</text>", html)  # actual winning pair in full-sequence alignment
        self.assertIn("No diagnostic recorded", html)

    def test_signed_legacy_overlap_and_verified_right_flank_trim(self):
        data = fixture()
        data["gap_length"] = -12
        self.assertIn("Net length vs original flanks <b>-12 bp", render(data))
        data["junction"] = {"mode": "overlap", "gap_length": -12, "overlap_trim": 12}
        html = render(data)
        for value in ("Net gap-only fill <b>0 bp", "Right flank 988 bp", "original overlap trimmed: 12 bp"):
            self.assertIn(value, html)

    def test_preview_reads_only_json_and_never_overwrites_publication(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            data = fixture()
            raw = json.dumps(data["connection_diagnostics"]).encode()
            data.update(schema=SCHEMA, artifacts={"connection-diagnostics.json": sha256(raw).hexdigest()})
            data["payload_sha256"] = fingerprint(data)
            result = root / "family-result.json"
            result.write_text(json.dumps(data))
            original = root / "family-report.html"
            original.write_text("original")
            side = root / "connection-diagnostics.json"
            side.write_text("[]")
            with self.assertRaisesRegex(ValueError, "artifact changed"):
                write_preview(root)
            self.assertFalse((root / "family-report.preview.html").exists())
            side.write_bytes(raw)
            preview = write_preview(root)
            self.assertIn("L/v2 × R/v1: Winner", preview.read_text())
            with self.assertRaises(FileExistsError):
                write_preview(root)
            self.assertEqual(original.read_text(), "original")
            self.assertEqual(json.loads(result.read_text()), data)
            data["total_rounds"] = 42
            result.write_text(json.dumps(data))
            with self.assertRaisesRegex(ValueError, "Invalid family result"):
                write_preview(root)

    def test_stale_checkpoint_or_contradictory_outcome_cannot_supply_evidence(self):
        data = fixture()
        checkpoint = {"contract_id": data["search_contract"], "families": copy.deepcopy(data["families"])}
        checkpoint["families"][0]["versions"][1]["sha256"] = "changed"
        with self.assertRaisesRegex(ValueError, "history"):
            render(data, checkpoint)
        with self.assertRaisesRegex(ValueError, "outcome"):
            render(data, {"winner": None})
        with self.assertRaisesRegex(ValueError, "Closure status"):
            render(dict(data, status="exhausted"))

    def test_closed_multiround_final_view_exact_pair_intervals_and_rounds(self):
        data = fixture()
        before = copy.deepcopy(data)
        html = render(data)
        page = Page(html)
        self.assertEqual(data, before)
        self.assertNotIn("/private/", html)
        self.assertNotIn("other.fa", html)
        self.assertIn("L [900, 1,200) ↔ R [2, 130)", html)
        self.assertIn("Stage: full", html)
        self.assertIn("L→v2 · 闭合", html)
        self.assertIn("L/v2 × R/v1: Winner", html)
        self.assertIn("fast: 2 blocks · overlap_below_minimum · short: 2", html)
        self.assertEqual(
            [a["data-caption"] for a in page.attributes("div") if "data-caption" in a and "hidden" not in a],
            ["3"],
        )
        self.assertEqual(
            [a["data-step"] for a in page.attributes("button") if a.get("aria-current") == "step"], ["3"]
        )
        self.assertTrue(all("open" not in a for a in page.attributes("details")))
        self.assertEqual(html.count('class="overlap-bridge"'), 2)

    def test_one_round_and_zero_round_closures(self):
        data = fixture(single=True)
        html = render(data)
        self.assertIn("L→v1 · 闭合", html)
        self.assertNotIn("R→v1", html)
        self.assertIn('data-from="1"><path class="overlap-bridge"', html)
        data["families"][0].update(attempts=0, added_bases=0, versions=data["families"][0]["versions"][:1])
        data["winner"].update(left_version=0, left_end=1000)
        data.update(total_rounds=0, connection_diagnostics=[])
        page = Page(render(data))
        self.assertTrue(all("disabled" in a for a in page.attributes("button") if "class" in a))

    def test_exhausted_replays_backoff_without_inventing_growth_or_overlap(self):
        data = fixture(closed=False)
        data["families"][0].update(attempts=4, stop_reason="no_extension_contigs")
        data["anchor_backoff_requests"] = [dict(family="L", after_attempt=1)]
        data["total_rounds"] = 5
        html = render(data)
        self.assertIn("Round 1 · L/v0 · +0 bp", html)
        self.assertIn("Round 2 · R/v1 · +100 bp", html)
        self.assertIn("Round 5 · L/v2 · +0 bp", html)
        self.assertIn("no_extension_contigs", html)
        self.assertIn("url(#hatch)", html)
        self.assertNotIn('class="overlap-bridge"', html)
        self.assertNotIn("Final junction composition", html)
        self.assertIn("No eligible connection", html)

    def test_conflict_and_protection_do_not_change_fill_or_flank_length(self):
        data = fixture()
        summary = dict(
            mode="gap",
            gap_length=20,
            overlap_trim=0,
            flank_length_delta=0,
            flanks={
                "R": dict(status="conflict", accepted_variants=0, proposed_variants=1, protected_variants=1)
            },
            repairs=[dict(side="R", start0=4, end0=5, original="A", proposed="T", status="protected")],
            evidence_artifacts={"malicious": "other.html"},
            policy={"repair_window": 100},
        )
        html = render(
            data,
            junction_evidence={"summary": summary},
            connection_diagnostics=data["connection_diagnostics"],
        )
        self.assertIn("R [4, 5) · protected", html)
        self.assertIn("R: conflict (0 accepted / 1 proposed)", html)
        self.assertIn("Right flank 1,000 bp", html)
        self.assertIn("Net fill 20 bp", html)
        self.assertNotIn("other.html", html)
        data["junction"] = dict(summary, gap_length=100)
        with self.assertRaisesRegex(ValueError, "Conflicting junction"):
            render(data, junction_evidence={"summary": summary})
        with self.assertRaisesRegex(ValueError, "different family"):
            render(data, {"contract_id": "wrong"})

    @unittest.skipUnless(shutil.which("node"), "Node required for offline player control test")
    def test_js_syntax_and_controls(self):
        script = Page(render(fixture())).script
        subprocess.run(["node", "--check"], input=script, text=True, check=True)
        # Small DOM surface, real event handlers, deterministic timer; no browser/network needed.
        harness = """
const assert = require('node:assert/strict');
class El {constructor(){this.dataset={};this.attrs={};} setAttribute(k,v){this.attrs[k]=v;}
  toggleAttribute(k,v){this[k]=v;} addEventListener(k,f){this[k]=f;}}
const els=()=>Array.from({length:4},()=>new El());
const pills=els(),caps=els(),layers=els(),buttons={'.play':new El(),'.prev':new El(),'.next':new El()};
layers.forEach((e,i)=>e.dataset.from=i);
const root={querySelector:s=>buttons[s],querySelectorAll:s=>({'[data-step]':pills,'[data-from]':layers,'[data-caption]':caps})[s]};
const document={querySelector:()=>root}; let tick=null;
const setInterval=f=>{tick=f;return 1;}, clearInterval=()=>{tick=null;};
"""
        assertions = """
assert.equal(caps[3].hidden,false); buttons['.play'].click(); assert.equal(caps[0].hidden,false);
assert.equal(layers[3].hidden,true); tick(); assert.equal(caps[1].hidden,false);
buttons['.play'].click(); assert.equal(tick,null); pills[2].click(); assert.equal(caps[2].hidden,false);
buttons['.prev'].click(); assert.equal(caps[1].hidden,false); buttons['.next'].click();
buttons['.play'].click();tick();assert.equal(caps[3].hidden,false);assert.equal(tick,null);
"""
        subprocess.run(["node"], input=harness + script + assertions, text=True, check=True)

    @unittest.skipUnless(
        os.getenv("CGAT_NATIVE_REPORT_INSPECTOR"),
        "Set CGAT_NATIVE_REPORT_INSPECTOR to test the actual CGAT inspector",
    )
    def test_real_cgat_transform(self):
        spec = importlib.util.spec_from_file_location(
            "cgat_offline_view", os.environ["CGAT_NATIVE_REPORT_INSPECTOR"]
        )
        inspector = importlib.util.module_from_spec(spec)
        sys.modules[spec.name] = inspector
        spec.loader.exec_module(inspector)
        for closed in (True, False):
            raw = render(fixture(closed=closed)).encode()
            page, stats = inspector.transform(raw, (), (), artifact_job="sample")
            self.assertIn(b"Content-Security-Policy", page)
            self.assertEqual(stats["scripts"], 1)
            self.assertEqual(stats["detached_native_artifact_links"], 6)

    def test_overview_mode_and_runtime_modal(self):
        data = fixture(closed=True)
        data["runtime"] = {
            "total_s": 142.5,
            "started_at": "2026-12-01T10:00:00Z",
            "ended_at": "2026-12-01T10:02:22Z",
            "peak_rss_mb": 384.2,
            "params": {"threads": 8, "data_type": "hifi", "kmer_size": 41, "kmer_num": 20, "max_rounds": 10},
            "units": [
                {"stage": "prep", "label": "Prepare context", "elapsed_s": 1.2, "started_at": "2026-12-01T10:00:00Z", "ended_at": "2026-12-01T10:00:01Z", "peak_rss_mb": 120.0, "status": "completed"},
                {"stage": "round", "round_index": 1, "family": "L", "attempt": 1, "version": 1, "delta_bp": 400, "elapsed_s": 60.0, "started_at": "2026-12-01T10:00:01Z", "ended_at": "2026-12-01T10:01:01Z", "peak_rss_mb": 310.0, "status": "extended"},
                {"stage": "round", "round_index": 2, "family": "R", "attempt": 1, "version": 1, "delta_bp": 300, "elapsed_s": 50.0, "started_at": "2026-12-01T10:01:01Z", "ended_at": "2026-12-01T10:01:51Z", "peak_rss_mb": 350.0, "status": "extended"},
                {"stage": "round", "round_index": 3, "family": "L", "attempt": 2, "version": 2, "delta_bp": 200, "elapsed_s": 30.0, "started_at": "2026-12-01T10:01:51Z", "ended_at": "2026-12-01T10:02:21Z", "peak_rss_mb": 384.2, "status": "extended"},
                {"stage": "overlap_check", "label": "Overlap check", "pairs": 2, "elapsed_s": 1.1, "started_at": "2026-12-01T10:02:21Z", "ended_at": "2026-12-01T10:02:22Z", "peak_rss_mb": 384.2, "status": "completed"},
                {"stage": "publish", "label": "Publish & report", "elapsed_s": 0.2, "started_at": "2026-12-01T10:02:22Z", "ended_at": "2026-12-01T10:02:22Z", "peak_rss_mb": 384.2, "status": "completed"},
            ],
        }
        html = render(data)
        self.assertIn('id="fr-overview"', html)
        self.assertIn("2L + 1R", html)
        self.assertIn('data-rt-open="1"', html)
        self.assertIn('id="frRuntimeDialog"', html)
        self.assertIn("384.2 MB", html)
        self.assertIn("Unit Durations", html)
        self.assertIn("Execution Timeline", html)
        self.assertIn("R1 · L/v1 (+400 bp)", html)
        # Legacy total-only runtime must render honestly without inventing sub-stages
        legacy = fixture(closed=False)
        legacy["runtime"] = {"total_s": 87.1, "units": []}
        legacy_html = render(legacy)
        self.assertIn('data-rt-open="1"', legacy_html)
        self.assertIn('id="frRuntimeDialog"', legacy_html)
        self.assertIn("measured total job duration", legacy_html)
        # Zero-round closure WITH runtime must keep button[class] disabled invariant
        zero = fixture(closed=True)
        for fam in zero["families"]:
            fam["attempts"] = 0
            fam["added_bases"] = 0
            fam["versions"] = fam["versions"][:1]
        zero["total_rounds"] = 0
        zero["connection_diagnostics"] = []
        zero["winner"].update(left_version=0, right_version=0, left_start=800, left_end=1000, right_start=0, right_end=200)
        zero["runtime"] = {"total_s": 3.4, "units": []}
        zpage = Page(render(zero))
        self.assertTrue(all("disabled" in a for a in zpage.attributes("button") if "class" in a))

    @unittest.skipUnless(shutil.which("node"), "Node required for dialog control test")
    def test_runtime_dialog_and_theme_lang_controls_js(self):
        data = fixture(closed=True)
        data["runtime"] = {"total_s": 12.5, "units": []}
        script = Page(render(data)).script
        subprocess.run(["node", "--check"], input=script, text=True, check=True)
        harness = """
const assert = require('node:assert/strict');
class El {
  constructor(attrs={}){this.dataset={};this.attrs={...attrs};this.open=false;this.handlers={};}
  getAttribute(k){return this.attrs[k] ?? null;}
  setAttribute(k,v){this.attrs[k]=String(v);}
  removeAttribute(k){delete this.attrs[k];}
  toggleAttribute(k,v){this[k]=v;}
  addEventListener(k,f){this.handlers[k]=f;}
  closest(sel){return this._closest && this._closest[sel] ? this._closest[sel] : null;}
  showModal(){this.open=true;}
  close(){this.open=false;}
}
const els=()=>Array.from({length:4},()=>new El());
const pills=els(),caps=els(),layers=els(),buttons={'.play':new El(),'.prev':new El(),'.next':new El()};
layers.forEach((e,i)=>e.dataset.from=i);
const root={querySelector:s=>buttons[s],querySelectorAll:s=>({'[data-step]':pills,'[data-from]':layers,'[data-caption]':caps})[s]};
const dlg=new El();
const docEl=new El({'data-lang':'en','data-theme':'light'});
const langZh=new El({'data-lang':'zh','aria-pressed':'false'}), langEn=new El({'data-lang':'en','aria-pressed':'true'});
const docHandlers={};
const document={
  documentElement:docEl,
  querySelector:()=>root,
  getElementById:id=>id==='frRuntimeDialog'?dlg:null,
  querySelectorAll:s=>s.includes('data-lang')?[langZh,langEn]:[],
  addEventListener:(k,f)=>{docHandlers[k]=f;},
};
const setInterval=()=>1, clearInterval=()=>{};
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
langZh._closest={'[data-lang-switch] button[data-lang]':langZh};
docHandlers.click({target:langZh});
assert.equal(docEl.getAttribute('data-lang'),'zh');
assert.equal(langZh.getAttribute('aria-pressed'),'true');
"""
        subprocess.run(["node"], input=harness + script + assertions, text=True, check=True)

    def test_family_search_records_runtime_telemetry_and_validates(self):
        from ExtensionFamilies import AttemptResult, Connection, FamilySearch
        from FamilyResult import load_result, publish_search

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            l0 = root / "left.fa"
            r0 = root / "right.fa"
            l0.write_text(">L0\n" + "A" * 200 + "\n", encoding="utf-8")
            r0.write_text(">R0\n" + "C" * 200 + "\n", encoding="utf-8")
            search = FamilySearch(
                root / "work",
                [("L", "rightward", str(l0)), ("R", "leftward", str(r0))],
                primary="L",
                context={"objective": "gap"},
                max_rounds=4,
                max_length=5000,
            )
            search.prep_timing = {"kind": "prep", "label": "Prepare context", "elapsed_s": 0.05, "status": "completed"}
            search.runtime_params = {"threads": 4, "data_type": "hifi", "max_rounds": 4}

            def extend(family, directory):
                out = Path(directory) / f"{family.key}.ext.fa"
                base = "A" * 200 if family.key == "L" else "C" * 200
                seq = (base + "G" * 120) if family.key == "L" else ("G" * 120 + base)
                out.write_text(f">{family.key}\n{seq}\n", encoding="utf-8")
                return AttemptResult(str(out))

            def connect(lv, rv):
                if lv.number >= 1 and rv.number >= 1:
                    return [Connection("L", lv.number, "R", rv.number, 99.5, 120, 0, 200, 320, 0, 120, {"stage": "full"})]
                return []

            search.run(extend, connect)
            publish_search(search, name="demo.1.bidirectional")
            loaded = load_result(search.directory)
            self.assertIn("runtime", loaded)
            rt = loaded["runtime"]
            self.assertGreaterEqual(rt["total_s"], 0.0)
            kinds = [u["kind"] for u in rt["units"]]
            self.assertIn("prep", kinds)
            self.assertIn("round", kinds)
            self.assertIn("overlap_check", kinds)
            self.assertIn("publish", kinds)
            report_html = (search.directory / "family-report.html").read_text(encoding="utf-8")
            self.assertIn('data-rt-open="1"', report_html)
            self.assertIn('id="frRuntimeDialog"', report_html)
            self.assertIn("1L + 1R", report_html)
            self.assertIn("R1 · L/v1 (+120 bp)", report_html)
            self.assertIn("R2 · R/v1 (+120 bp)", report_html)
            self.assertIn("Unit Durations", report_html)
            self.assertIn("Execution Timeline", report_html)

    def test_multiblock_chained_and_secondary_synteny_rendering(self):
        data = fixture(closed=True)
        data["winner"]["evidence"] = {
            "stage": "full",
            "alignment_type": "collinear_chain",
            "blocks": 2,
            "unresolved_bases": 20,
            "chain_blocks": [
                {"left_start": 900, "left_end": 1040, "right_start": 2, "right_end": 62, "identity": 99.6},
                {"left_start": 1060, "left_end": 1200, "right_start": 72, "right_end": 130, "identity": 99.2},
            ],
            "alignment_blocks": [
                {"left_start": 900, "left_end": 1040, "right_start": 2, "right_end": 62, "identity": 99.6, "strand": "+"},
                {"left_start": 1060, "left_end": 1200, "right_start": 72, "right_end": 130, "identity": 99.2, "strand": "+"},
                {"left_start": 100, "left_end": 260, "right_start": 400, "right_end": 560, "identity": 94.0, "strand": "+"},
                {"left_start": 300, "left_end": 420, "right_start": 700, "right_end": 820, "identity": 92.5, "strand": "-"},
            ],
        }
        html = render(data)
        self.assertEqual(html.count('class="overlap-bridge"'), 2)
        self.assertIn('class="synteny-subblock"', html)
        self.assertIn('class="synteny-bg"', html)
        self.assertIn('class="synteny-inv"', html)
        self.assertIn('class="ribbon-edge"', html)
        self.assertIn("2 chained blocks (20 bp gap) + 2 secondary", html)

    def test_intermediate_step_synteny_and_honest_fallback_pills(self):
        # 1) Legacy diagnostics (blocks=2, no alignment_blocks): render honest pill, never fabricate ribbon
        legacy = fixture(closed=True)
        legacy_html = render(legacy, connection_diagnostics=legacy["connection_diagnostics"])
        self.assertIn('<g data-only-step="1" hidden>', legacy_html)
        self.assertIn('class="step-pill-bg"', legacy_html)
        self.assertIn("L/v1 × R/v0 · 2 blocks (Overlap too short)", legacy_html)
        self.assertNotIn('class="step-align-sub"', legacy_html)
        self.assertNotIn('class="step-align-inv"', legacy_html)
        self.assertEqual(legacy_html.count('class="overlap-bridge"'), 2)

        # 2) New diagnostics with real measured alignment_blocks (forward + inverted)
        rich = fixture(closed=True)
        for diag in rich["connection_diagnostics"]:
            if (diag["left_version"], diag["right_version"]) == (1, 0):
                diag["alignment_blocks"] = [
                    {"left_start": 940, "left_end": 1080, "right_start": 0, "right_end": 140, "identity": 98.1, "strand": "+"},
                    {"left_start": 980, "left_end": 1060, "right_start": 20, "right_end": 100, "identity": 93.4, "strand": "-"},
                ]
        rich_html = render(rich, connection_diagnostics=rich["connection_diagnostics"])
        self.assertIn('<g data-only-step="1" hidden>', rich_html)
        self.assertIn('class="step-align-sub"', rich_html)
        self.assertIn('class="step-align-inv"', rich_html)
        self.assertIn("2 blk · 140 bp · Overlap too short", rich_html)
        self.assertEqual(rich_html.count('class="overlap-bridge"'), 2)

        # 3) JS toggling of data-only-step layers across steps
        if shutil.which("node"):
            script = Page(rich_html).script
            harness = """
const assert = require('node:assert/strict');
class El {constructor(){this.dataset={};this.attrs={};this.hidden=true;} setAttribute(k,v){this.attrs[k]=v;}
  toggleAttribute(k,v){this[k]=v;} addEventListener(k,f){this[k]=f;}}
const els=()=>Array.from({length:4},()=>new El());
const pills=els(),caps=els(),layers=els(),stepLayers=[new El(),new El()];
layers.forEach((e,i)=>e.dataset.from=i);
stepLayers[0].dataset.onlyStep='1'; stepLayers[1].dataset.onlyStep='2';
const buttons={'.play':new El(),'.prev':new El(),'.next':new El()};
const root={querySelector:s=>buttons[s],querySelectorAll:s=>({
  '[data-step]':pills,'[data-from]':layers,'[data-caption]':caps,'[data-only-step]':stepLayers
})[s]};
const document={querySelector:()=>root};
const setInterval=()=>1, clearInterval=()=>{};
"""
            assertions = """
assert.equal(stepLayers[0].hidden,true); assert.equal(stepLayers[1].hidden,true);
pills[1].click();
assert.equal(stepLayers[0].hidden,false); assert.equal(stepLayers[1].hidden,true);
pills[2].click();
assert.equal(stepLayers[0].hidden,true); assert.equal(stepLayers[1].hidden,false);
pills[3].click();
assert.equal(stepLayers[0].hidden,true); assert.equal(stepLayers[1].hidden,true);
"""
            subprocess.run(["node"], input=harness + script + assertions, text=True, check=True)

    def test_unclosed_per_stage_stop_and_backoff_annotations(self):
        data = fixture(closed=False)
        data["families"][0].update(attempts=3, stop_reason="anchor_backoff_no_net_growth")
        data["families"][0]["versions"] = data["families"][0]["versions"][:2]
        data["families"][1].update(attempts=2, stop_reason="noExtensionReadsFoundAfterParameterRelaxation")
        data["connection_diagnostics"] = [d for d in data["connection_diagnostics"] if d["left_version"] <= 1]
        data["anchor_backoff_requests"] = [dict(family="L", after_attempt=1)]
        data["total_rounds"] = 5
        html = render(data)
        # Step pills carry semantic backoff/stop markers without adding class attrs
        self.assertIn('data-step="1" aria-current="false" data-outcome="backoff"', html)
        self.assertIn("L · #1 ↺", html)
        self.assertIn('data-outcome="stop"', html)
        # SVG track tips show transient backoff on step 1 and persistent stop pills on halting steps
        self.assertIn('class="backoff-cap"', html)
        self.assertIn("↺ Anchor backoff", html)
        self.assertIn('class="stop-cap"', html)
        self.assertIn("× Backoff · no growth", html)
        self.assertIn("× No ext reads", html)
        # Center unclosed pill & banner show human-readable EN/ZH reasons and exact halting round
        self.assertIn("Unclosed · Exhausted", html)
        self.assertIn("放宽参数后无延伸读长", html)
        self.assertIn("回退后无净增长", html)
        self.assertIn('class="unclosed-chip"', html)
        self.assertIn('class="cap-tag is-err"', html)
        self.assertIn('class="cap-tag is-warn"', html)
        # Button[class] invariant preserved
        page = Page(html)
        self.assertTrue(all("class" not in a for a in page.attributes("button") if "data-step" in a))
