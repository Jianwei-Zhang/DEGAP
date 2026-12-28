"""Offline bidirectional gap report. Coordinates below are zero-based, half-open."""

from collections import defaultdict
from datetime import datetime
import json
import math
import re
from urllib.parse import quote

from FamilyReportStyle import CSS, SCRIPT
from ReportStyle import badge_bi, bi, degap_logo_html, esc, report_css

LEFT, RIGHT, ORIGINAL, BRIDGE = "#2b6cb0", "#c97a16", "#cbd5e1", "#2b7a57"

_REASON_ZH = {
    "closed": "已闭合",
    "exhausted": "延伸耗尽",
    "round_limit": "达到轮次上限",
    "length_limit": "达到长度上限",
    "terminal": "末端终止",
    "no_extension_contigs": "无可用延伸序列",
    "no_extension_reads": "无可用延伸读长",
    "no_new_extension_reads": "无新增延伸读长",
    "no_growth": "无净延伸增长",
    "kmerFilterNoReads": "k-mer 过滤无匹配读长",
    "noExtensionReadsFoundAtMinimumThreshold": "最低阈值下无延伸读长",
    "noExtensionReadsFoundAfterParameterRelaxation": "放宽参数后无延伸读长",
    "terminal_anchor_backoff": "末端锚点回退",
    "anchor_backoff_no_net_growth": "锚点回退后无净增长",
    "overlap_below_minimum": "重叠长度不足",
    "non_terminal_alignment": "非末端比对",
    "inverted_alignment": "反向比对",
    "no_alignment": "无比对",
    "identity_below_minimum": "一致性不足",
    "overhang_above_maximum": "悬垂超限",
    "Winner": "胜出",
    "Eligible": "合格",
    "No alignment": "无比对",
    "No diagnostic recorded": "未记录诊断",
    "Rejected": "未通过",
    "preserved": "保持原序列",
    "repaired": "已修订",
    "conflict": "冲突保留",
    "fast": "快速筛选",
    "full": "全长比对",
}


_REASON_EN = {
    "closed": "Closed",
    "exhausted": "Exhausted",
    "round_limit": "Round limit",
    "length_limit": "Length limit",
    "terminal": "Terminal stop",
    "no_extension_contigs": "No ext contigs",
    "no_extension_reads": "No ext reads",
    "no_new_extension_reads": "No new ext reads",
    "no_growth": "No net growth",
    "kmerFilterNoReads": "No k-mer reads",
    "noExtensionReadsFoundAtMinimumThreshold": "No ext reads (min threshold)",
    "noExtensionReadsFoundAfterParameterRelaxation": "No ext reads (relaxed)",
    "terminal_anchor_backoff": "Anchor backoff",
    "anchor_backoff_no_net_growth": "Backoff (no growth)",
    "overlap_below_minimum": "Overlap too short",
    "non_terminal_alignment": "Non-terminal alignment",
    "inverted_alignment": "Inverted alignment",
    "no_alignment": "No alignment",
    "identity_below_minimum": "Low identity",
    "overhang_above_maximum": "High overhang",
}


_REASON_SVG = {
    "noExtensionReadsFoundAfterParameterRelaxation": "No ext reads",
    "noExtensionReadsFoundAtMinimumThreshold": "No ext reads (min)",
    "kmerFilterNoReads": "No k-mer reads",
    "no_extension_contigs": "No ext contigs",
    "no_extension_reads": "No ext reads",
    "no_new_extension_reads": "No new reads",
    "no_growth": "No net growth",
    "terminal_anchor_backoff": "Anchor backoff",
    "anchor_backoff_no_net_growth": "Backoff · no growth",
    "exhausted": "Exhausted",
    "round_limit": "Round limit",
    "length_limit": "Length limit",
    "terminal": "Terminal stop",
}


def en_term(code):
    if not code:
        return "—"
    return _REASON_EN.get(str(code), str(code).replace("_", " "))


def svg_reason(code):
    if not code:
        return "Stopped"
    s = _REASON_SVG.get(str(code)) or en_term(code)
    return s if len(s) <= 24 else s[:23] + "…"


def zh_term(code):
    if not code:
        return "—"
    return _REASON_ZH.get(str(code), str(code))


def format_display_title(name):
    """Turn 'OZ408684.1.1.bidirectional' into ('OZ408684.1 · Gap 1', 'OZ408684.1.1.bidirectional')."""
    m = re.fullmatch(r"(.+)\.(\d+)\.bidirectional", name)
    if m:
        return f"{m.group(1)} · Gap {m.group(2)}", name
    return name, ""


def bp(n):
    return "—" if n is None else f"{n:,} bp"


def bp_tick(n):
    sign = "-" if n < 0 else ("+" if n > 0 else "")
    v = abs(n)
    if v >= 1_000_000:
        return f"{sign}{v / 1_000_000:.2f} Mb"
    if v >= 1_000:
        return f"{sign}{v / 1_000:.1f} Kb" if v % 1_000 else f"{sign}{v // 1_000} Kb"
    return f"{sign}{int(round(v))} bp" if v else "0"


def nice_step(span, target=6):
    if span <= 0:
        return 1
    raw = span / max(1, target)
    mag = 10 ** max(0, len(str(int(raw))) - 1) if raw >= 1 else 1
    for mult in (1, 2, 2.5, 3, 4, 5, 10):
        step = mag * mult
        if step >= raw:
            return step
    return mag * 10


def rect(x, y, width, height, fill, title="", cls="", rx=0):
    cls_attr = f' class="{cls}"' if cls else ""
    rx_attr = f' rx="{rx}"' if rx else ""
    return (
        f'<rect x="{x:.3f}" y="{y}" width="{max(0, width):.3f}" height="{height}" fill="{fill}"{rx_attr}{cls_attr}>'
        f"<title>{esc(title)}</title></rect>"
    )


def text(x, y, label, anchor="start", cls=""):
    return f'<text x="{x:.3f}" y="{y}" text-anchor="{anchor}" class="{cls}">{esc(label)}</text>'


def svg(label, height, parts, width=1120):
    return (
        f'<div class="canvas"><svg class="graphic" viewBox="0 0 {width} {height}" role="img" '
        f'aria-label="{esc(label)}"><title>{esc(label)}</title>{"".join(parts)}</svg></div>'
    )


def ribbon(a, b, c, d, y1, y2, label="Winning overlap / 闭合重叠", fill=None,
           cls="overlap-bridge", edge_cls="ribbon-edge"):
    ym = (y1 + y2) / 2
    if fill:
        fill_attr = f'fill="{fill}"'
    elif cls == "overlap-bridge":
        fill_attr = f'fill="{BRIDGE}" fill-opacity=".20"'
    else:
        fill_attr = ""
    body = (
        f'<path class="{cls}" {fill_attr} stroke="none" '
        f'd="M{a:.3f},{y1} H{b:.3f} C{b:.3f},{ym} {d:.3f},{ym} {d:.3f},{y2} H{c:.3f} '
        f'C{c:.3f},{ym} {a:.3f},{ym} {a:.3f},{y1} Z"><title>{esc(label)}</title></path>'
    )
    if not edge_cls:
        return body
    edges = (
        f'<path class="{edge_cls}" '
        f'd="M{a:.3f},{y1} C{a:.3f},{ym} {c:.3f},{ym} {c:.3f},{y2} '
        f'M{b:.3f},{y1} C{b:.3f},{ym} {d:.3f},{ym} {d:.3f},{y2}"/>'
    )
    return body + edges


def arrow_block(a, b, y, h, direction, fill, title="", cls=""):
    """Draw a directional sequence block (beveled arrow front on the extension tip)."""
    w = max(0.0, b - a)
    if w < 14.0:
        return rect(a, y, w, h, fill, title, cls=cls, rx=2)
    tip = min(7.0, w * 0.32)
    ym = y + h / 2.0
    if direction == "right":
        pts = f"{a:.3f},{y} {b - tip:.3f},{y} {b:.3f},{ym:.2f} {b - tip:.3f},{y + h} {a:.3f},{y + h}"
    else:
        pts = f"{b:.3f},{y} {a + tip:.3f},{y} {a:.3f},{ym:.2f} {a + tip:.3f},{y + h} {b:.3f},{y + h}"
    cls_attr = f' class="{cls}"' if cls else ""
    return f'<polygon points="{pts}" fill="{fill}"{cls_attr}><title>{esc(title)}</title></polygon>'


def svg_pill(cx, cy, label, bg_cls="gap-pill-bg", txt_cls="gap-pill-txt", min_x=74.0, max_x=1084.0):
    pw = max(58.0, len(label) * 5.8 + 16.0)
    ph = 17.0
    px = max(min_x, min(max_x - pw, cx - pw / 2.0))
    py = cy - ph / 2.0
    return (
        f'<rect x="{px:.2f}" y="{py:.2f}" width="{pw:.2f}" height="{ph:.1f}" rx="8.5" class="{bg_cls}"/>'
        + text(px + pw / 2.0, cy + 3.2, label, "middle", txt_cls)
    )


def svg_tip_callout(tx, y, trk_h, side, label, cap_cls, bg_cls, txt_cls, title, x0_plot=64.0, x1_plot=1094.0):
    """Draw a vertical cap + compact reason pill right ahead of a halted/backed-off track tip."""
    pw = max(62.0, len(label) * 5.8 + 16.0)
    ph = 17.0
    cy = y + trk_h / 2.0
    py = cy - ph / 2.0
    px = min(x1_plot - pw, tx + 6.0) if side == "L" else max(x0_plot, tx - 6.0 - pw)
    cap = f'<path class="{cap_cls}" d="M{tx:.2f},{y - 2:.1f} V{y + trk_h + 2:.1f}"/>'
    box = (
        f'<rect x="{px:.2f}" y="{py:.2f}" width="{pw:.2f}" height="{ph:.1f}" rx="8.5" class="{bg_cls}"/>'
        + text(px + pw / 2.0, cy + 3.2, label, "middle", txt_cls)
    )
    return f"<g><title>{esc(title)}</title>{cap}{box}</g>"


def attempts(family, backoffs):
    """Backoff charges a round without adding a version. Terminal stops may do so too."""
    versions = family["versions"]
    current = 0
    records = []
    for attempt in range(1, family["attempts"] + 1):
        delta = 0
        if attempt in backoffs:
            reason = "terminal_anchor_backoff"
        else:
            if current + 1 < len(versions):
                delta = versions[current + 1]["length"] - versions[current]["length"]
                current += 1
            reason = family.get("stop_reason") if attempt == family["attempts"] else None
        records.append(
            dict(
                attempt=attempt,
                version=current,
                delta=delta,
                length=versions[current]["length"],
                reason=reason,
            )
        )
    return records


def timeline(rounds):
    # L is the primary in FamilyGap.run_gap; stopped sides are skipped by the scheduler.
    return [
        (side, records[i])
        for i in range(max(map(len, rounds.values()), default=0))
        for side, records in rounds.items()
        if i < len(records)
    ]


def pair(record):
    return record["left_version"], record["right_version"]


def cell_info(key, winner, diagnostic, eligible):
    if winner and key == pair(winner):
        return "win", "★", "Winner"
    if key in eligible or (diagnostic or {}).get("status") == "eligible":
        return "pass", "✓", "Eligible"
    if not diagnostic:
        return "unknown", "·", "No diagnostic recorded"
    if diagnostic.get("reason") == "no_alignment":
        return "none", "–", "No alignment"
    return "reject", "×", diagnostic.get("reason") or "Rejected"


def checks_by_step(events, diagnostics, eligible, winner):
    introduced = {"L": {0: 0}, "R": {0: 0}}
    for i, (side, event) in enumerate(events, 1):
        introduced[side].setdefault(event["version"], i)
    checks_en = defaultdict(list)
    checks_zh = defaultdict(list)
    for key in sorted(set(diagnostics) | eligible):
        left, right = key
        n = max(introduced["L"][left], introduced["R"][right])
        label = cell_info(key, winner, diagnostics.get(key), eligible)[2]
        checks_en[n].append(f"L/v{left} × R/v{right}: {label}")
        checks_zh[n].append(f"L/v{left} × R/v{right}：{zh_term(label)}")
    return checks_en, checks_zh


def coords(w):
    return w and all(
        isinstance(w.get(key), int) for key in ("left_start", "left_end", "right_start", "right_end")
    )


def scene(families, events, w, status="closed", diagnostics=None):
    base = {s: f["versions"][0]["length"] for s, f in families.items()}
    gains = {s: f["versions"][-1]["length"] - base[s] for s, f in families.items()}
    if coords(w):
        # Place the right original boundary using the *winning version*, not the latest peer.
        r_growth = families["R"]["versions"][w["right_version"]]["length"] - base["R"]
        boundary = w["left_start"] - base["L"] - w["right_start"] + r_growth
        ends = (
            w["left_start"] - base["L"],
            w["left_end"] - base["L"],
            boundary - r_growth + w["right_start"],
            boundary - r_growth + w["right_end"],
        )
    else:
        boundary = sum(gains.values()) + max(1, sum(gains.values()) * 0.22)
        ends = ()
    low = min(0, boundary - gains["R"], *ends)
    high = max(gains["L"], boundary, *ends)
    margin = max(1, (high - low) * 0.10)
    low, high = low - margin, high + margin

    x0_plot, x1_plot = 64.0, 1094.0
    span_px = x1_plot - x0_plot

    def x(n):
        return x0_plot + span_px * (n - low) / (high - low)

    def block(start, end, y, color, title, cls="", rx=3, h=20):
        a, b = x(max(low, start)), x(min(high, end))
        return rect(a, y, b - a, h, color, title, cls=cls, rx=rx)

    ly, ry, trk_h = 42, 108, 18
    # Top coordinate ruler: continuous axis when closed; honest local scale bar when unclosed (span unknown)
    step = nice_step(high - low, 7)
    ruler_parts = []
    if coords(w):
        t_start = int(low // step) * step
        ruler_parts.append(f'<path class="svg-grid" d="M{x0_plot:.0f},20 H{x1_plot:.0f}" stroke-width="0.8"/>')
        t_val = t_start
        seen_tx = []
        while t_val <= high + step * 0.01:
            if low <= t_val <= high:
                tx = x(t_val)
                if not seen_tx or abs(tx - seen_tx[-1]) > 84:
                    ruler_parts.append(f'<path class="svg-guide" d="M{tx:.2f},20 V136" stroke-dasharray="2 3" stroke-width="0.75"/>')
                    ruler_parts.append(f'<path class="svg-grid" d="M{tx:.2f},16 V21" stroke-width="0.9"/>')
                    ruler_parts.append(text(tx, 12, bp_tick(t_val), "middle", "tick"))
                    seen_tx.append(tx)
            t_val += step
    else:
        bar_bp = nice_step((high - low) * 0.20, 1)
        bar_px = span_px * bar_bp / (high - low)
        bx2 = x1_plot
        bx1 = max(x0_plot, bx2 - bar_px)
        ruler_parts += [
            f'<path class="svg-grid" d="M{bx1:.2f},17 H{bx2:.2f} M{bx1:.2f},14 V20 M{bx2:.2f},14 V20" stroke-width="1.1"/>',
            text((bx1 + bx2) / 2, 11, bp_tick(bar_bp).lstrip("+"), "middle", "tick"),
        ]

    l0_x, r0_x = x(0), x(boundary)
    # Crisp anchor markers for L0 (above L track) and R0 (below R track) — zero collision even on 0 bp gap
    anchors = [
        f'<path class="anchor-line" d="M{l0_x:.2f},36 V64" stroke-width="0.9" stroke-dasharray="2.5 2"/>',
        f'<polygon points="{l0_x - 2.6:.2f},36 {l0_x + 2.6:.2f},36 {l0_x:.2f},40" fill="var(--ink-muted)" fill-opacity="0.75"/>',
        text(l0_x, 33, "L0", "middle", "anchor-tag"),
        f'<path class="anchor-line" d="M{r0_x:.2f},104 V131" stroke-width="0.9" stroke-dasharray="2.5 2"/>',
        f'<polygon points="{r0_x - 2.6:.2f},131 {r0_x + 2.6:.2f},131 {r0_x:.2f},127" fill="var(--ink-muted)" fill-opacity="0.75"/>',
        text(r0_x, 143, "R0", "middle", "anchor-tag"),
    ]
    if coords(w) and abs(r0_x - l0_x) >= 18:
        anchors.append(
            f'<path class="svg-guide" d="M{l0_x:.2f},64 V108 M{r0_x:.2f},60 V104" stroke-dasharray="2 3" stroke-width="0.75"/>'
        )

    parts = ruler_parts + [
        f'<path class="svg-guide" d="M{x0_plot:.0f},{ly + trk_h / 2:.0f} H{x1_plot:.0f} M{x0_plot:.0f},{ry + trk_h / 2:.0f} H{x1_plot:.0f}" stroke-dasharray="3 3"/>',
        text(10, ly + 13, "L →", cls="label"),
        text(10, ry + 13, "R ←", cls="label"),
        block(-base["L"], 0, ly, ORIGINAL, "Left original flank / 左侧原始侧翼", cls="seg-orig", h=trk_h),
        block(boundary, boundary + base["R"], ry, ORIGINAL, "Right original flank / 右侧原始侧翼", cls="seg-orig", h=trk_h),
    ] + anchors

    last_growth = {}
    for i, (side, event) in enumerate(events, 1):
        if event["delta"]:
            last_growth[side] = i

    step_tip_callouts = {}
    for i, (side, event) in enumerate(events, 1):
        gain = event["length"] - base[side]
        y = ly if side == "L" else ry
        ev_reason = event.get("reason")
        tip_x = x(max(low, min(high, gain if side == "L" else boundary - gain)))
        item = ""
        if event["delta"]:
            delta = event["delta"]
            a, b = (gain - delta, gain) if side == "L" else (boundary - gain, boundary - gain + delta)
            xa, xb = x(max(low, a)), x(min(high, b))
            seg_w = xb - xa
            label = f"{side}/v{event['version']} · +{bp(delta)}"
            side_cls = "seg-bar seg-l" if side == "L" else "seg-bar seg-r"
            if last_growth.get(side) == i:
                item = arrow_block(xa, xb, y, trk_h, "right" if side == "L" else "left", LEFT if side == "L" else RIGHT, label, cls=side_cls)
            else:
                item = rect(xa, y, seg_w, trk_h, LEFT if side == "L" else RIGHT, label, cls=side_cls, rx=2)
            sep_x = xa if side == "L" else xb
            item += f'<path class="seg-sep" d="M{sep_x:.3f},{y} v{trk_h}" stroke-width="1.2"/>'
            mid_x = (xa + xb) / 2.0
            if seg_w >= 68:
                item += text(mid_x, y + 12.5, bp_tick(delta), "middle", "delta")
            # Version callout tag above L or below R (skip only if colliding with L0/R0 anchor label)
            anchor_x = l0_x if side == "L" else r0_x
            if seg_w >= 26 and abs(mid_x - anchor_x) >= 22:
                v_y = 35 if side == "L" else 142
                v_cls = "ver-tag ver-tag-l" if side == "L" else "ver-tag ver-tag-r"
                item += text(mid_x, v_y, f"v{event['version']}", "middle", v_cls)
        if ev_reason == "terminal_anchor_backoff":
            step_tip_callouts[i] = svg_tip_callout(
                tip_x, y, trk_h, side,
                f"↺ {svg_reason(ev_reason)}",
                "backoff-cap", "backoff-pill-bg", "backoff-pill-txt",
                f"Round {i} · {side} #{event['attempt']}: {en_term(ev_reason)} ({ev_reason})",
                x0_plot=x0_plot, x1_plot=x1_plot,
            )
        elif ev_reason:
            item += svg_tip_callout(
                tip_x, y, trk_h, side,
                f"× {svg_reason(ev_reason)}",
                "stop-cap", "stop-pill-bg", "stop-pill-txt",
                f"Round {i} · {side} stopped: {en_term(ev_reason)} ({ev_reason})",
                x0_plot=x0_plot, x1_plot=x1_plot,
            )
        if item:
            parts.append(f'<g data-from="{i}">{item}</g>')

    if ends:
        ex0, ex1, ex2, ex3 = (x(v) for v in ends)
        parts.insert(
            0,
            '<defs><linearGradient id="frRibScene" x1="0" y1="0" x2="0" y2="1">'
            '<stop offset="0%" stop-color="#2b7a57" stop-opacity="0.14"/>'
            '<stop offset="50%" stop-color="#2b7a57" stop-opacity="0.06"/>'
            '<stop offset="100%" stop-color="#2b7a57" stop-opacity="0.14"/>'
            '</linearGradient></defs>',
        )
        ev = w.get("evidence") or {}
        chain_blocks = [
            blk for blk in (ev.get("chain_blocks") or [])
            if isinstance(blk, dict) and all(isinstance(blk.get(k), int) for k in ("left_start", "left_end", "right_start", "right_end"))
        ]
        r_growth_w = families["R"]["versions"][w["right_version"]]["length"] - base["R"]
        if len(chain_blocks) >= 2:
            rib_parts = []
            for idx, blk in enumerate(chain_blocks):
                bx0 = x(blk["left_start"] - base["L"])
                bx1 = x(blk["left_end"] - base["L"])
                bx2 = x(boundary - r_growth_w + blk["right_start"])
                bx3 = x(boundary - r_growth_w + blk["right_end"])
                blk_lbl = f"Chain block {idx + 1}/{len(chain_blocks)}: L [{blk['left_start']:,}, {blk['left_end']:,}) ↔ R [{blk['right_start']:,}, {blk['right_end']:,}) · {blk.get('identity', '')}%"
                rib_parts.append(
                    ribbon(
                        bx0, bx1, bx2, bx3, ly + trk_h, ry,
                        label=blk_lbl,
                        fill="url(#frRibScene)",
                        cls="overlap-bridge" if idx == 0 else "synteny-subblock",
                    )
                )
            rib = "".join(rib_parts)
        else:
            rib = ribbon(ex0, ex1, ex2, ex3, ly + trk_h, ry, fill="url(#frRibScene)")

        # Highlight the true filled Gap Core [L0 .. R0] distinctly inside the broader anchor overlap
        ch_y0, ch_y1 = ly + trk_h, ry
        ch_h = ch_y1 - ch_y0
        mid_y = (ch_y0 + ch_y1) / 2.0
        gap_bp = int(round(boundary))
        gx0, gx1 = min(l0_x, r0_x), max(l0_x, r0_x)
        gw = gx1 - gx0
        core_parts = ""
        if gap_bp > 0:
            draw_w = max(2.5, gw)
            draw_x = (gx0 + gx1 - draw_w) / 2.0
            core_parts = (
                f'<rect x="{draw_x:.2f}" y="{ch_y0}" width="{draw_w:.2f}" height="{ch_h}" class="gap-core-band">'
                f'<title>Filled gap core L0–R0: +{esc(bp(gap_bp))}</title></rect>'
                f'<path class="gap-core-edge" d="M{l0_x:.2f},{ch_y0} V{ch_y1} M{r0_x:.2f},{ch_y0} V{ch_y1}"/>'
            )
        elif gap_bp < 0 and gw >= 2.0:
            core_parts = (
                f'<rect x="{gx0:.2f}" y="{ch_y0}" width="{gw:.2f}" height="{ch_h}" class="gap-trim-band">'
                f'<title>Direct flank overlap: {esc(bp(abs(gap_bp)))}</title></rect>'
                f'<path class="gap-trim-edge" d="M{l0_x:.2f},{ch_y0} V{ch_y1} M{r0_x:.2f},{ch_y0} V{ch_y1}"/>'
            )

        # Unaligned overhang caps on winning tips when overhang > 0
        ovh_parts = ""
        l_win_len = families["L"]["versions"][w["left_version"]]["length"]
        l_ovh = max(0, l_win_len - w["left_end"])
        r_ovh = max(0, w["right_start"])
        if l_ovh > 0:
            ox1 = x(l_win_len - base["L"])
            ovh_parts += rect(ex1, ly + trk_h - 2.5, max(2.5, ox1 - ex1), 2.5, "#b91c1c", f"L overhang {bp(l_ovh)}", cls="overhang-bar", rx=0.5)
        if r_ovh > 0:
            ox0 = x(boundary - r_growth_w)
            ow = max(2.5, ex2 - ox0)
            ovh_parts += rect(ex2 - ow, ry, ow, 2.5, "#b91c1c", f"R overhang {bp(r_ovh)}", cls="overhang-bar", rx=0.5)

        # Spatial label inside zoomed scene: highlight Gap Core position only (full overlap stats live in KPI Col 3)
        if gap_bp > 0:
            labels_html = svg_pill((gx0 + gx1) / 2.0, mid_y, f"Gap +{bp(gap_bp)}")
        elif gap_bp < 0 and gw >= 14.0:
            labels_html = svg_pill((gx0 + gx1) / 2.0, mid_y, f"Trim {bp(abs(gap_bp))}")
        else:
            labels_html = ""

        layer = rib + core_parts + ovh_parts + labels_html
    elif not w:
        a, b = x(gains["L"]), x(boundary - gains["R"])
        hw = b - a
        mid_u = (a + b) / 2.0
        mid_y = (ly + trk_h + ry) / 2.0
        break_mark = (
            f'<path d="M{mid_u - 4:.2f},{mid_y + 7:.1f} l5,-14 M{mid_u + 1:.2f},{mid_y + 7:.1f} l5,-14" '
            'stroke="var(--gen-gap)" stroke-opacity="0.5" stroke-width="1.3"/>'
            if hw < 74 else ""
        )
        u_status_lbl = f"Unclosed · {svg_reason(status)}" if status and status != "closed" else "Unclosed · span unknown"
        pill_u = (
            svg_pill(mid_u, mid_y, u_status_lbl, bg_cls="unclosed-pill-bg", txt_cls="unclosed-pill-txt")
            if hw >= 136
            else (svg_pill(mid_u, mid_y, "Unclosed", bg_cls="unclosed-pill-bg", txt_cls="unclosed-pill-txt") if hw >= 74 else "")
        )
        layer = (
            '<defs><pattern id="hatch" width="6" height="6" patternUnits="userSpaceOnUse">'
            '<path class="hatch-stroke" d="M0,6 L6,0" stroke="#b91c1c" stroke-opacity="0.40" stroke-width="1.1"/></pattern></defs>'
            + rect(a, ly + trk_h + 2, hw, ry - (ly + trk_h) - 4, "url(#hatch)", f"Unclosed ({en_term(status)}); span unknown / 未闭合（{zh_term(status)}，间距未知）", rx=2)
            + break_mark
            + pill_u
        )
    else:
        layer = ""
    parts.append(f'<g data-from="{len(events)}">{layer}</g>')

    # Per-step transient layers: intermediate alignment blocks/pills + transient backoff tip callouts
    step_versions = [(0, 0)]
    step_has_new_pair = [True]
    cur_v = {"L": 0, "R": 0}
    for side, ev_item in events:
        cur_v[side] = ev_item["version"]
        step_versions.append((cur_v["L"], cur_v["R"]))
        step_has_new_pair.append(bool(ev_item["delta"]))
    mid_y = (ly + trk_h + ry) / 2.0
    diag_map = diagnostics if isinstance(diagnostics, dict) else {}
    for i in range(len(events) + (0 if w else 1)):
        step_parts = []
        if i in step_tip_callouts:
            step_parts.append(step_tip_callouts[i])
        lv, rv = step_versions[i]
        diag = diag_map.get((lv, rv))
        if isinstance(diag, dict) and step_has_new_pair[i]:
            reason = diag.get("reason") or ((diag.get("stages") or [{}])[-1].get("reason") or "")
            raw_blks = [
                b for b in (diag.get("alignment_blocks") or [])
                if isinstance(b, dict) and all(isinstance(b.get(k), int) for k in ("left_start", "left_end", "right_start", "right_end"))
            ]
            align_parts = []
            if raw_blks:
                r_gain_cur = families["R"]["versions"][rv]["length"] - base["R"]
                best_blk = None
                best_span = -1
                for b in raw_blks[:12]:
                    bls, ble, brs, bre = b["left_start"], b["left_end"], b["right_start"], b["right_end"]
                    l_a, l_b = bls - base["L"], ble - base["L"]
                    r_a, r_b = boundary - r_gain_cur + brs, boundary - r_gain_cur + bre
                    if l_b < low or l_a > high or r_b < low or r_a > high:
                        continue
                    xa = max(x0_plot, min(x1_plot, x(l_a)))
                    xb = max(x0_plot, min(x1_plot, x(l_b)))
                    xc = max(x0_plot, min(x1_plot, x(r_a)))
                    xd = max(x0_plot, min(x1_plot, x(r_b)))
                    if xb - xa < 0.8 and xd - xc < 0.8:
                        continue
                    inv = b.get("strand") == "-"
                    bx2, bx3 = (xd, xc) if inv else (xc, xd)
                    blk_span = min(ble - bls, bre - brs)
                    tip = f"L/v{lv} [{bls:,}, {ble:,}) ↔ R/v{rv} [{brs:,}, {bre:,}) · {b.get('identity', '')}% · {en_term(reason)}"
                    align_parts.append(
                        ribbon(
                            xa, xb, bx2, bx3, ly + trk_h, ry,
                            label=tip,
                            cls="step-align-inv" if inv else "step-align-sub",
                            edge_cls="step-align-inv-edge" if inv else "step-align-edge",
                        )
                    )
                    if blk_span > best_span:
                        best_span = blk_span
                        best_blk = (xa, xb, xc, xd)
                if best_blk is not None:
                    cx = sum(best_blk) / 4.0
                    lbl = f"{bp(best_span)} · {en_term(reason)}" if reason else bp(best_span)
                    if len(raw_blks) > 1:
                        lbl = f"{len(raw_blks)} blk · {lbl}"
                    align_parts.append(svg_pill(cx, mid_y, lbl, bg_cls="step-pill-bg", txt_cls="step-pill-txt"))
            if not align_parts and i < len(events):
                st_list = diag.get("stages") or []
                n_blks = len(raw_blks) or (st_list[-1].get("blocks", 0) if st_list else 0)
                if isinstance(n_blks, int) and n_blks > 0:
                    l_tip = x(families["L"]["versions"][lv]["length"] - base["L"])
                    r_tip = x(boundary - (families["R"]["versions"][rv]["length"] - base["R"]))
                    cx = (l_tip + r_tip) / 2.0
                    blk_word = "1 block" if n_blks == 1 else f"{n_blks} blocks"
                    lbl = f"L/v{lv} × R/v{rv} · {blk_word}" + (f" ({en_term(reason)})" if reason else "")
                    align_parts.append(svg_pill(cx, mid_y, lbl, bg_cls="step-pill-bg", txt_cls="step-pill-txt"))
            step_parts.extend(align_parts)
        if step_parts:
            hid = "" if i == len(events) else " hidden"
            parts.append(f'<g data-only-step="{i}"{hid}>{"".join(step_parts)}</g>')

    return svg("Inward extension · zoomed terminal regions", 160, parts, width=1120)


def player(families, events, checks_en, checks_zh, w, status, legend_html="", diagnostics=None):
    pills, captions = [], []
    versions = {"L": 0, "R": 0}
    stop_rounds = {}
    for i, entry in enumerate([None, *events]):
        outcome = ""
        pill_tip = ""
        cap_tags = []
        if entry:
            s, e = entry
            versions[s] = e["version"]
            ev_reason = e.get("reason")
            if ev_reason == "terminal_anchor_backoff":
                outcome = "backoff"
                label_en = f"{s} · #{e['attempt']} ↺"
                pill_tip = f"Round {i} · {s} #{e['attempt']}: {en_term(ev_reason)} ({ev_reason})"
                cap_tags.append(
                    f'<span class="cap-tag is-warn" title="{esc(ev_reason)}">{bi(en_term(ev_reason), zh_term(ev_reason))}</span>'
                )
            elif ev_reason:
                outcome = "stop"
                stop_rounds[s] = (i, ev_reason)
                label_en = f"{s}→v{e['version']} ×" if e["delta"] else f"{s} · #{e['attempt']} ×"
                pill_tip = f"Round {i} · {s} stopped: {en_term(ev_reason)} ({ev_reason})"
                cap_tags.append(
                    f'<span class="cap-tag is-err" title="{esc(ev_reason)}">{bi(en_term(ev_reason), zh_term(ev_reason))}</span>'
                )
            else:
                label_en = f"{s}→v{e['version']}" if e["delta"] else f"{s} · #{e['attempt']}"
            label_zh = label_en
            cap_en = f"Round {i} · {s}/v{e['version']} · +{bp(e['delta'])} → {bp(e['length'])}"
            cap_zh = f"第 {i} 轮 · {s} 侧 v{e['version']}（+{bp(e['delta'])} → {bp(e['length'])}）"
        else:
            label_en = "Init v0"
            label_zh = "初始 v0"
            cap_en = "Initial · L/v0 × R/v0"
            cap_zh = "初始状态 · L/v0 × R/v0"
        last = i == len(events)
        if last:
            if w:
                label_en += " · Closed"
                label_zh += " · 闭合"
            else:
                outcome = "stop"
                if status in ("round_limit", "length_limit"):
                    label_en += f" · {en_term(status)}"
                    label_zh += f" · {zh_term(status)}"
                else:
                    label_en += " · Unclosed"
                    label_zh += " · 未闭合"
                cap_tags.append(
                    f'<span class="cap-tag is-err" title="{esc(status)}">{bi(en_term(status), zh_term(status))}</span>'
                )
        pill_label = bi(label_en, label_zh) if label_en != label_zh else esc(label_en)
        out_attr = f' data-outcome="{outcome}"' if outcome else ""
        tip_attr = f' title="{esc(pill_tip)}"' if pill_tip else ""
        pills.append(
            f'<button type="button" data-step="{i}" aria-current="{"step" if last else "false"}"{out_attr}{tip_attr}>{pill_label}</button>'
        )
        detail_en = "; ".join(checks_en[i]) or (
            "No new pair"
            if entry and not entry[1]["delta"]
            else ""
        )
        detail_zh = "；".join(checks_zh[i]) or (
            "无新增配对"
            if entry and not entry[1]["delta"]
            else ""
        )
        tracks_txt = " · ".join(
            f"{s}/v{v} · {bp(families[s]['versions'][v]['length'])}"
            for s, v in versions.items()
        )
        detail_html = f'<span class="cap-detail">{bi(detail_en, detail_zh)}</span>' if detail_en else ""
        tags_html = "".join(cap_tags)
        captions.append(
            f'<div data-caption="{i}"{"" if last else " hidden"}>'
            f'<div class="cap-line" title="{esc(tracks_txt)}"><span class="cap-main"><strong>{bi(cap_en, cap_zh)}</strong>{tags_html}</span>{detail_html}</div></div>'
        )
    disabled = "" if events else " disabled"
    unclosed_html = ""
    if not w:
        chips = []
        for s in ("L", "R"):
            sr = families[s].get("stop_reason")
            if sr:
                rd_no = stop_rounds.get(s, (None, None))[0]
                rd_en = f" (R{rd_no})" if rd_no else ""
                rd_zh = f" (第{rd_no}轮)" if rd_no else ""
                chips.append(
                    f'<span class="unclosed-chip" title="{esc(sr)}">'
                    f'{bi(f"{s}{rd_en}: {en_term(sr)}", f"{s} 侧{rd_zh}：{zh_term(sr)}")}</span>'
                )
        if not chips or status in ("round_limit", "length_limit"):
            chips.append(
                f'<span class="unclosed-chip" title="{esc(status)}">'
                f'{bi(en_term(status), zh_term(status))}</span>'
            )
        unclosed_html = (
            '<div class="unclosed-banner">'
            f'<b>{bi("No eligible connection.", "未找到合格连接，两侧序列保持分离。")}</b>'
            f'<span class="unclosed-chips">{"".join(chips)}</span>'
            '</div>'
        )
    missing_coords_note = (
        f'<p class="note">{bi("Winning interval coordinates not recorded.", "未记录胜出区间坐标。")}</p>'
        if (w and not coords(w))
        else ""
    )
    return (
        f'<div data-player>'
        f'<div class="ov-sub-head"><div class="ov-sub-left"><h3>{bi("Extension & closure", "延伸与闭合")}</h3>'
        f'<div class="controls">'
        f'<button type="button" class="play" aria-pressed="false"{disabled}>▶ Play</button>'
        f'<button type="button" data-speed="1" aria-pressed="false" aria-label="Playback speed" title="Toggle 1× / 2× speed"{disabled}>1×</button>'
        f'</div></div>{legend_html}</div>'
        f'<div class="fr-player-frame"><div class="player-bar">'
        f'<div class="pills">{"".join(pills)}</div></div>'
        f'<div class="scene">{scene(families, events, w, status=status, diagnostics=diagnostics)}</div>'
        f'<div class="caption" aria-live="polite">{"".join(captions)}</div></div>'
        f'{unclosed_html}{missing_coords_note}</div>'
    )


def alignment(families, w, diagnostics=None):
    if not w:
        return ""
    ev = w.get("evidence") or {}
    stage = ev.get("stage") or "not recorded"
    stage_zh = zh_term(stage)
    # Header already shows Overlap & Identity; keep non-duplicate alignment metrics here.
    summary = (
        f'<p class="callout">'
        f'<span><span class="t-zh">悬垂 <b>{esc(bp(w["overhang"]))}</b></span><span class="t-en"><b>{esc(bp(w["overhang"]))}</b> overhang</span></span>'
        f'<span><span class="t-zh">检测阶段 <b>{esc(stage_zh)}</b></span><span class="t-en">Stage: {esc(stage)}</span></span>'
        f'</p>'
    )
    if not coords(w):
        return summary + f'<p class="note">{bi("Matched coordinates were not recorded.", "未记录比对区间坐标。")}</p>'

    l_len = families["L"]["versions"][w["left_version"]]["length"]
    r_len = families["R"]["versions"][w["right_version"]]["length"]
    l_orig = families["L"]["versions"][0]["length"]
    r_orig = families["R"]["versions"][0]["length"]
    l_ext = max(0, l_len - l_orig)
    r_ext = max(0, r_len - r_orig)
    ls, le, rs, re_ = (w[k] for k in ("left_start", "left_end", "right_start", "right_end"))

    # Head-to-tail biological join coordinates: align L[ls..le) vertically above R[rs..re_)
    r_off = ls - rs
    min_pos = min(0, r_off)
    max_pos = max(l_len, r_off + r_len)
    span_bp = max(1, max_pos - min_pos)
    x0_plot, x1_plot = 78.0, 1094.0
    span_px = x1_plot - x0_plot

    def x(pos):
        return x0_plot + span_px * (pos - min_pos) / span_bp

    ly, ry, trk_h = 36, 98, 16
    win_lbl = f"Winning overlap L/{w['left_version']} × R/{w['right_version']} / 闭合重叠"
    parts = [
        '<defs><linearGradient id="frRibAlign" x1="0" y1="0" x2="0" y2="1">'
        '<stop offset="0%" stop-color="#2b7a57" stop-opacity="0.18"/>'
        '<stop offset="50%" stop-color="#2b7a57" stop-opacity="0.08"/>'
        '<stop offset="100%" stop-color="#2b7a57" stop-opacity="0.18"/>'
        '</linearGradient></defs>',
        f'<path class="svg-guide" d="M{x0_plot:.0f},{ly + trk_h / 2:.0f} H{x1_plot:.0f} M{x0_plot:.0f},{ry + trk_h / 2:.0f} H{x1_plot:.0f}" stroke-dasharray="3 3"/>',
    ]

    # Independent L (top) and R (bottom) sequence coordinate rulers
    def add_ruler(seq_off, seq_len, y_line, y_txt, above=True):
        xa, xb = x(seq_off), x(seq_off + seq_len)
        parts.append(f'<path class="svg-grid" d="M{xa:.2f},{y_line} H{xb:.2f}" stroke-width="0.8"/>')
        tick_h = -4 if above else 4
        if xb - xa < 104:
            parts.append(f'<path class="svg-grid" d="M{xa:.2f},{y_line} v{tick_h} M{xb:.2f},{y_line} v{tick_h}" stroke-width="0.9"/>')
            parts.append(text((xa + xb) / 2.0, y_txt, f"0–{bp(seq_len)}", "middle", "tick"))
            return
        parts.append(f'<path class="svg-grid" d="M{xa:.2f},{y_line} v{tick_h} M{xb:.2f},{y_line} v{tick_h}" stroke-width="0.9"/>')
        parts.append(text(xa, y_txt, "0", "start", "tick"))
        parts.append(text(xb, y_txt, bp_tick(seq_len).lstrip("+"), "end", "tick"))
        r_step = nice_step(seq_len, max(2, int((xb - xa) // 125)))
        t_val = r_step
        last_tx = xa
        while t_val < seq_len:
            tx = x(seq_off + t_val)
            if tx - last_tx >= 76 and xb - tx >= 78:
                parts.append(f'<path class="svg-grid" d="M{tx:.2f},{y_line} v{tick_h}" stroke-width="0.8"/>')
                parts.append(text(tx, y_txt, bp_tick(t_val).lstrip("+"), "middle", "tick"))
                last_tx = tx
            t_val += r_step

    add_ruler(0, l_len, 20, 12, above=True)
    add_ruler(r_off, r_len, 132, 144, above=False)

    # Real MUMmer blocks: optional chained sub-blocks + optional secondary/inverted hits
    chain_blocks = [
        blk for blk in (ev.get("chain_blocks") or [])
        if isinstance(blk, dict) and all(isinstance(blk.get(k), int) for k in ("left_start", "left_end", "right_start", "right_end"))
    ]
    all_blocks = [
        blk for blk in (ev.get("alignment_blocks") or [])
        if isinstance(blk, dict) and all(isinstance(blk.get(k), int) for k in ("left_start", "left_end", "right_start", "right_end"))
    ]
    primary_keys = (
        {(b["left_start"], b["left_end"], b["right_start"], b["right_end"]) for b in chain_blocks}
        if len(chain_blocks) >= 2
        else {(ls, le, rs, re_)}
    )
    sec_blocks = [
        b for b in all_blocks
        if (b["left_start"], b["left_end"], b["right_start"], b["right_end"]) not in primary_keys
    ]

    # Render secondary & inverted MUMmer blocks softly behind primary synteny
    for b in sec_blocks:
        bls, ble, brs, bre = b["left_start"], b["left_end"], b["right_start"], b["right_end"]
        if not (0 <= bls < ble <= l_len and 0 <= brs < bre <= r_len):
            continue
        inv = b.get("strand") == "-"
        bx0, bx1 = x(bls), x(ble)
        bx2, bx3 = (x(r_off + bre), x(r_off + brs)) if inv else (x(r_off + brs), x(r_off + bre))
        kind_lbl = "Inverted" if inv else "Secondary"
        sec_lbl = f"{kind_lbl} MUMmer block: L [{bls:,}, {ble:,}) ↔ R [{brs:,}, {bre:,}) · {b.get('identity', '')}%"
        parts.append(
            ribbon(
                bx0, bx1, bx2, bx3, ly + trk_h, ry,
                label=sec_lbl,
                cls="synteny-inv" if inv else "synteny-bg",
                edge_cls="synteny-inv-edge" if inv else "synteny-bg-edge",
            )
        )

    # Central synteny ribbon(s): vertical head-to-tail alignment, zero diagonal criss-cross
    xls, xle = x(ls), x(le)
    xrs, xre = x(r_off + rs), x(r_off + re_)
    if len(chain_blocks) >= 2:
        for idx, b in enumerate(chain_blocks):
            bx0, bx1 = x(b["left_start"]), x(b["left_end"])
            bx2, bx3 = x(r_off + b["right_start"]), x(r_off + b["right_end"])
            blk_lbl = (
                f"{win_lbl} · block {idx + 1}/{len(chain_blocks)} "
                f"L [{b['left_start']:,}, {b['left_end']:,}) ↔ R [{b['right_start']:,}, {b['right_end']:,}) · {b.get('identity', '')}%"
            )
            parts.append(
                ribbon(
                    bx0, bx1, bx2, bx3, ly + trk_h, ry,
                    label=blk_lbl,
                    fill="url(#frRibAlign)",
                    cls="overlap-bridge" if idx == 0 else "synteny-subblock",
                )
            )
    else:
        parts.append(ribbon(xls, xle, xrs, xre, ly + trk_h, ry, label=win_lbl, fill="url(#frRibAlign)"))

    # Top track: L/v{lv} (original flank -> L0 boundary -> blue extension)
    parts.append(text(10, ly + 12, f"L/v{w['left_version']}", cls="label"))
    parts.append(rect(x(0), ly, x(l_orig) - x(0), trk_h, ORIGINAL, f"Left original flank {bp(l_orig)}", cls="seg-orig", rx=2.5))
    if l_ext > 0:
        parts.append(arrow_block(x(l_orig), x(l_len), ly, trk_h, "right", LEFT, f"L extended +{bp(l_ext)}", cls="seg-l"))
        xl0 = x(l_orig)
        parts.append(f'<path class="anchor-line" d="M{xl0:.2f},{ly - 3} V{ly + trk_h + 2}" stroke-width="0.9" stroke-dasharray="2 2"/>')
        parts.append(text(xl0, ly - 5, "L0", "middle", "anchor-tag"))
    if l_len > le:
        parts.append(rect(xle, ly + trk_h - 2.5, max(2.5, x(l_len) - xle), 2.5, "#b91c1c", f"L overhang {bp(l_len - le)}", cls="overhang-bar", rx=0.5))

    # Bottom track: R/v{rv} (amber extension -> R0 boundary -> original flank)
    parts.append(text(10, ry + 12, f"R/v{w['right_version']}", cls="label"))
    if r_ext > 0:
        parts.append(arrow_block(x(r_off), x(r_off + r_ext), ry, trk_h, "left", RIGHT, f"R extended +{bp(r_ext)}", cls="seg-r"))
    parts.append(rect(x(r_off + r_ext), ry, x(r_off + r_len) - x(r_off + r_ext), trk_h, ORIGINAL, f"Right original flank {bp(r_orig)}", cls="seg-orig", rx=2.5))
    if r_ext > 0:
        xr0 = x(r_off + r_ext)
        parts.append(f'<path class="anchor-line" d="M{xr0:.2f},{ry - 2} V{ry + trk_h + 3}" stroke-width="0.9" stroke-dasharray="2 2"/>')
        parts.append(text(xr0, ry + trk_h + 11, "R0", "middle", "anchor-tag"))
    if rs > 0:
        ow = max(2.5, xrs - x(r_off))
        parts.append(rect(xrs - ow, ry, ow, 2.5, "#b91c1c", f"R overhang {bp(rs)}", cls="overhang-bar", rx=0.5))

    # Subtle Gap Core highlight inside full-sequence synteny when R0 > L0
    r0_pos = r_off + r_ext
    if r0_pos > l_orig:
        ax0, ax1 = x(l_orig), x(r0_pos)
        aw = max(2.0, ax1 - ax0)
        parts.append(
            f'<rect x="{(ax0 + ax1 - aw) / 2.0:.2f}" y="{ly + trk_h}" width="{aw:.2f}" height="{ry - (ly + trk_h)}" class="gap-core-band">'
            f'<title>Filled gap core L0–R0: +{esc(bp(r0_pos - l_orig))}</title></rect>'
        )

    # Smart alignment summary callout: centered inside wide ribbon; crisp side leader when ribbon is narrow
    pill_txt = f"{bp(w['overlap'])} · {w['identity']}%"
    if len(chain_blocks) >= 2:
        pill_txt += f" · {len(chain_blocks)} blk"
    elif w.get("overhang"):
        pill_txt += f" · {bp(w['overhang'])} ovh"
    pill_w = max(58.0, len(pill_txt) * 5.8 + 16.0)
    rib_w = min(xle - xls, xre - xrs)
    mid_y = (ly + trk_h + ry) / 2.0
    if rib_w >= pill_w + 14.0:
        parts.append(svg_pill((xls + xle + xrs + xre) / 4.0, mid_y, pill_txt))
    else:
        rib_r = max(xle, xre)
        rib_l = min(xls, xrs)
        if rib_r + 14.0 + pill_w <= x1_plot:
            parts.append(f'<path class="callout-leader" d="M{rib_r:.2f},{mid_y:.1f} H{rib_r + 12.0:.2f}"/>')
            parts.append(svg_pill(rib_r + 12.0 + pill_w / 2.0, mid_y, pill_txt))
        elif rib_l - 14.0 - pill_w >= x0_plot:
            parts.append(f'<path class="callout-leader" d="M{rib_l - 12.0:.2f},{mid_y:.1f} H{rib_l:.2f}"/>')
            parts.append(svg_pill(rib_l - 12.0 - pill_w / 2.0, mid_y, pill_txt))
        else:
            parts.append(svg_pill((xls + xle + xrs + xre) / 4.0, mid_y, pill_txt))

    # Honest MUMmer block count metadata
    block_meta_html = ""
    if len(chain_blocks) >= 2:
        unres = ev.get("unresolved_bases") or 0
        b_en = f"{len(chain_blocks)} chained blocks" + (f" ({bp(unres)} gap)" if unres else "")
        b_zh = f"{len(chain_blocks)} 段串联共线" + (f"（间隔 {bp(unres)}）" if unres else "")
        if sec_blocks:
            b_en += f" + {len(sec_blocks)} secondary"
            b_zh += f" + {len(sec_blocks)} 次级"
        block_meta_html = f'<span>{bi(f"Synteny <b>{esc(b_en)}</b>", f"共线块 <b>{esc(b_zh)}</b>")}</span>'
    else:
        n_total_blocks = len(all_blocks) if all_blocks else None
        if n_total_blocks is None and isinstance(diagnostics, dict):
            w_diag = diagnostics.get(pair(w)) or {}
            st_list = w_diag.get("stages") or []
            if st_list and isinstance(st_list[-1].get("blocks"), int):
                n_total_blocks = st_list[-1]["blocks"]
        if n_total_blocks:
            if sec_blocks:
                b_en = f"1 primary + {len(sec_blocks)} secondary"
                b_zh = f"1 主共线 + {len(sec_blocks)} 次级"
            elif n_total_blocks == 1:
                b_en, b_zh = "1 continuous block", "1 条连续共线块"
            else:
                b_en, b_zh = f"{n_total_blocks} MUMmer blocks", f"{n_total_blocks} 条 MUMmer 比对块"
            block_meta_html = f'<span>{bi(f"Synteny <b>{esc(b_en)}</b>", f"共线块 <b>{esc(b_zh)}</b>")}</span>'

    ovh_meta_html = (
        f'<span><span class="t-zh">悬垂 <b>{esc(bp(w["overhang"]))}</b></span>'
        f'<span class="t-en">Overhang <b>{esc(bp(w["overhang"]))}</b></span></span>'
        if w.get("overhang")
        else ""
    )
    return (
        '<div class="scene">' + svg("Full-sequence synteny of the winning pair", 150, parts, width=1120) + "</div>"
        + f'<div class="fr-meta-row">'
        f'<span><span class="t-zh">比对区间 <b>L [{ls:,}, {le:,}) ↔ R [{rs:,}, {re_:,})</b></span>'
        f'<span class="t-en">Matched: <b>L [{ls:,}, {le:,}) ↔ R [{rs:,}, {re_:,})</b></span></span>'
        f'{block_meta_html}'
        f'{ovh_meta_html}'
        f'<span class="fr-stage-chip"><span class="t-zh">阶段：{esc(stage_zh)}</span><span class="t-en">Stage: {esc(stage)}</span></span>'
        f'</div>'
    )


def composition(families, j):
    if not j or j.get("gap_length") is None:
        return ""
    repairs = j.get("repairs") or []
    gap, trim = max(0, j["gap_length"]), j.get("overlap_trim", 0)
    accepted = {
        s: sorted(
            (r for r in repairs if r["side"] == s and r["status"] == "accepted"), key=lambda r: r["start0"]
        )
        for s in ("L", "R")
    }

    def delta(edit):
        return len(edit["proposed"]) - len(edit["original"])

    sizes = {s: f["versions"][0]["length"] + sum(map(delta, accepted[s])) for s, f in families.items()}
    sizes["R"] -= trim
    right = sizes["L"] + gap
    total = right + sizes["R"]

    canvas_w = 1084.0
    x0 = 18.0
    linear_gap_w = canvas_w * gap / max(1, total)
    compressed = gap > 0 and linear_gap_w < 74.0 and (sizes["L"] > 0 or sizes["R"] > 0)
    if compressed:
        gap_w = 78.0
        rem_w = canvas_w - gap_w
        flank_sum = max(1, sizes["L"] + sizes["R"])
        lw = rem_w * sizes["L"] / flank_sum
        rw = rem_w * sizes["R"] / flank_sum
        l_x, g_x, r_x = x0, x0 + lw, x0 + lw + gap_w
    else:
        lw = canvas_w * sizes["L"] / max(1, total)
        gap_w = linear_gap_w
        rw = canvas_w * sizes["R"] / max(1, total)
        l_x, g_x, r_x = x0, x0 + lw, x0 + lw + gap_w

    def map_pos(side, pos):
        if side == "L":
            return l_x + (pos / max(1, sizes["L"])) * lw
        return r_x + ((pos - trim) / max(1, sizes["R"])) * rw

    parts = [
        rect(l_x, 24, lw, 18, "#8fa3b8", f"Left flank {bp(sizes['L'])}", cls="seg-flank-l", rx=3),
        rect(g_x, 24, gap_w, 18, BRIDGE, f"Net fill {bp(gap)}", cls="seg-bridge", rx=2),
        rect(r_x, 24, rw, 18, "#a3b5c7", f"Right flank {bp(sizes['R'])}", cls="seg-flank-r", rx=3),
        f'<path d="M{g_x:.3f},20 v26 M{r_x:.3f},20 v26" stroke="{BRIDGE}" stroke-width="1.2"/>',
    ]
    l_lbl = f"Left flank {bp(sizes['L'])}"
    r_lbl = f"Right flank {bp(sizes['R'])}"
    if compressed:
        if lw >= 165:
            parts.append(text(l_x + 12, 36.5, l_lbl, "start", "delta"))
        elif lw >= 90:
            parts.append(text(l_x + 10, 36.5, "L flank", "start", "delta"))
        if rw >= 165:
            parts.append(text(r_x + rw - 12, 36.5, r_lbl, "end", "delta"))
        elif rw >= 90:
            parts.append(text(r_x + rw - 10, 36.5, "R flank", "end", "delta"))
    else:
        if lw >= 150:
            parts.append(text(l_x + lw / 2, 36.5, l_lbl, "middle", "delta"))
        elif lw >= 64:
            parts.append(text(l_x + lw / 2, 36.5, "L flank", "middle", "delta"))
        if rw >= 150:
            parts.append(text(r_x + rw / 2, 36.5, r_lbl, "middle", "delta"))
        elif rw >= 64:
            parts.append(text(r_x + rw / 2, 36.5, "R flank", "middle", "delta"))
    if gap_w >= 54:
        parts.append(text(g_x + gap_w / 2, 36.5, f"+{bp(gap)}", "middle", "delta"))
    if compressed:
        for bx in (l_x + lw * 0.5, r_x + rw * 0.5):
            if bx > x0 + 18 and bx < x0 + canvas_w - 18:
                parts.append(
                    f'<path class="seg-break" d="M{bx - 3:.2f},43 l4,-20 M{bx + 1:.2f},43 l4,-20" stroke-width="1.5"/>'
                )

    dense = len(repairs) > 24
    if not dense:
        for r in repairs:
            side, pos, status = r["side"], r.get("start0"), r["status"]
            if pos is None or side not in sizes:
                continue
            shift = sum(delta(a) for a in accepted[side] if a["end0"] <= pos and a["start0"] < pos)
            at = map_pos(side, pos + shift)
            y, color = {"accepted": (10, BRIDGE), "protected": (52, "#64748b")}.get(status, (60, "#c97a16"))
            parts.append(
                f"<g><title>{esc(side)} [{pos}, {r.get('end0', pos)}) · {esc(status)}</title>"
                f'<path d="M{at:.3f},{y} V{24 if y < 24 else 42}" stroke="{color}"/>'
                f'<circle cx="{at:.3f}" cy="{y}" r="2.6" fill="{color}"/></g>'
            )
    else:
        buckets = defaultdict(list)
        for r in repairs:
            side, pos, status = r["side"], r.get("start0"), r["status"]
            if pos is None or side not in sizes:
                continue
            shift = sum(delta(a) for a in accepted[side] if a["end0"] <= pos and a["start0"] < pos)
            at = map_pos(side, pos + shift)
            key = (side, status, round(at / 10.0))
            buckets[key].append((at, r))
        for (side, status, _bin), group in buckets.items():
            at = sum(p for p, _ in group) / len(group)
            y, color = {"accepted": (10, BRIDGE), "protected": (52, "#64748b")}.get(status, (60, "#c97a16"))
            tip = "; ".join(f"{side} [{r.get('start0')}, {r.get('end0', r.get('start0'))}) · {status}" for _, r in group[:8])
            if len(group) > 8:
                tip += f" (+{len(group) - 8} more)"
            radius = min(5.0, 2.3 + 0.55 * min(len(group), 5))
            parts.append(
                f"<g><title>{esc(tip)}</title>"
                f'<path d="M{at:.3f},{y} V{24 if y < 24 else 42}" stroke="{color}" stroke-opacity="0.7"/>'
                f'<circle cx="{at:.3f}" cy="{y}" r="{radius:.1f}" fill="{color}" fill-opacity="0.82"/></g>'
            )

    flank_badges = []
    for s, info in j.get("flanks", {}).items():
        st = str(info.get("status") or "").lower()
        tone = "ok" if st == "preserved" else ("info" if st == "repaired" else ("warn" if st == "conflict" else "muted"))
        acc_v = info.get("accepted_variants", 0)
        prop_v = info.get("proposed_variants", 0)
        en_lbl = f"{s}: {info['status']} ({acc_v} accepted / {prop_v} proposed)" if prop_v else f"{s}: {info['status']}"
        zh_lbl = f"{s} 侧：{zh_term(info['status'])}（{acc_v}/{prop_v}）" if prop_v else f"{s} 侧：{zh_term(info['status'])}"
        flank_badges.append(badge_bi(en_lbl, zh_lbl, tone))
    flank_badges_html = "".join(flank_badges)
    trim_html = (
        f'<span class="fr-trim-tag">{bi(f"original overlap trimmed: {bp(trim)}", f"重叠裁剪：{bp(trim)}")}</span>'
        if trim
        else f'<span class="fr-sr-only">original overlap trimmed: {esc(bp(trim))}</span>'
    )
    comp_legend = (
        '<div class="fr-legend">'
        f'<span class="fr-leg-item"><span class="fr-swatch is-flank-l"></span>{bi("Original flanks", "原始侧翼")}</span>'
        f'<span class="fr-leg-item"><span class="fr-swatch is-bridge"></span>{bi("Net fill", "净填补")}</span>'
        + (
            f'<span class="fr-leg-item"><span class="fr-dot is-acc"></span>{bi("Accepted", "已采用")}</span>'
            f'<span class="fr-leg-item"><span class="fr-dot is-prot"></span>{bi("Protected", "受保护")}</span>'
            f'<span class="fr-leg-item"><span class="fr-dot is-ret"></span>{bi("Retained/conflict", "保留/冲突")}</span>'
            if repairs else ""
        )
        + '</div>'
    )
    meta_items = []
    if flank_badges_html:
        meta_items.append(flank_badges_html)
    meta_items.append(trim_html)
    if compressed:
        meta_items.append(f'<span class="fr-trim-tag">{bi("Long flanks compressed", "长侧翼已示意压缩")}</span>')
    return (
        f'<div class="subfig"><div class="subhead-row"><h3>{bi("Final junction composition", "最终拼接组成")}</h3>{comp_legend}</div>'
        f'<div class="scene">{svg("Final sequence composition and terminal edit markers", 68, parts, width=1120)}</div>'
        f'<div class="fr-meta-row">{"".join(meta_items)}</div></div>'
    )


def table(headers, rows, *, raw_cols=(), cls=""):
    raw_set = set(raw_cols)
    cls_attr = f' class="{cls}"' if cls else ""
    return (
        f'<div class="well" tabindex="0"><table{cls_attr}><thead><tr>'
        + "".join(f'<th scope="col">{c}</th>' for c in headers)
        + "</tr></thead><tbody>"
        + "".join(
            "<tr>" + "".join(f"<td>{c if idx in raw_set else esc(c)}</td>" for idx, c in enumerate(row)) + "</tr>"
            for row in rows
        )
        + "</tbody></table></div>"
    )


def growth_chart(events):
    """Compare cumulative added bases on one shared round axis, not two local attempt axes."""
    gain = {"L": 0, "R": 0}
    series = {s: [(0, 0)] for s in gain}
    for i, (side, event) in enumerate(events, 1):
        gain[side] += event["delta"]
        series[side].append((i, gain[side]))
    peak = max(gain.values())
    header = (
        f'<div class="subhead-row"><h3>{bi("Cumulative extension", "累计延伸曲线")}</h3>'
        f'<div class="track-key"><span class="track-L">{bi("L", "L 侧")}</span>'
        f'<span class="track-R">{bi("R", "R 侧")}</span></div></div>'
    )
    if not peak:
        msg = (
            bi("No extension rounds.", "未进行延伸。")
            if not events
            else bi("No bases added across rounds.", "各轮均未产生净延伸。")
        )
        return f'<div class="fr-chart-card">{header}<div class="fr-chart-body"><p class="note">{msg}</p></div></div>'

    svg_w, svg_h = 560, 178
    left_x, right_x = 76.0, 536.0
    top_y, bot_y = 20.0, 148.0

    def x(i):
        return left_x + (right_x - left_x) * i / len(events)

    def y(n):
        return bot_y - (bot_y - top_y) * n / peak

    marks = []
    for label, value, dash in [(bp_tick(peak).lstrip("+"), peak, ""), (bp_tick(peak // 2).lstrip("+"), peak // 2, ' stroke-dasharray="3 3"'), ("0", 0, "")]:
        marks += [
            text(left_x - 10, y(value) + 3.5, label, "end", "tick"),
            f'<path class="svg-grid" d="M{left_x:.1f},{y(value):.2f} H{right_x:.1f}"{dash} stroke-width="0.9"/>',
        ]
    n_ev = len(events)
    if n_ev <= 10:
        tick_idxs = list(range(0, n_ev + 1))
    else:
        step = max(1, (n_ev + 5) // 6)
        tick_idxs = sorted(set(range(0, n_ev, step)) | {n_ev})
    for idx in tick_idxs:
        tx = x(idx)
        anchor = "start" if idx == 0 else ("end" if idx == n_ev else "middle")
        if 0 < idx < n_ev:
            marks.append(f'<path class="svg-guide" d="M{tx:.2f},{top_y:.1f} V{bot_y:.1f}" stroke-dasharray="2 3" stroke-width="0.8"/>')
        marks.append(text(tx, bot_y + 18, f"R{idx}", anchor, "tick"))
    for side, lcls, acls, dcls in [("L", "line-l", "area-l", "dot-l"), ("R", "line-r", "area-r", "dot-r")]:
        points = series[side]
        segments = "".join(f"H{x(i):.2f} V{y(n):.2f} " for i, n in points[1:])
        dash = ' stroke-dasharray="6 3"' if side == "R" else ""
        marks.append(f'<path class="{acls}" d="M{left_x:.1f},{bot_y:.1f} {segments}H{right_x:.1f} V{bot_y:.1f} Z" fill-opacity="0.08"/>')
        marks.append(f'<path class="{lcls}" d="M{left_x:.1f},{bot_y:.1f} {segments}H{right_x:.1f}" fill="none" stroke-width="2.2"{dash}/>')
        for i, n in points[1:]:
            marks.append(
                f'<circle class="{dcls} dot-ring" cx="{x(i):.2f}" cy="{y(n):.2f}" r="3.4" stroke-width="1.4"><title>'
                f"Round {i} · {side} +{bp(n)} cumulative</title></circle>"
            )
    return (
        f'<div class="fr-chart-card">{header}'
        f'<div class="fr-chart-body">{svg("Cumulative L and R gain by shared round", svg_h, marks, width=svg_w)}</div></div>'
    )


def ledger(families, rounds):
    rows = []
    for i in range(max(map(len, rounds.values()), default=0)):
        row = [str(i + 1)]
        for s in ("L", "R"):
            e = rounds[s][i] if i < len(rounds[s]) else None
            if not e:
                row.append('<span class="muted">—</span>')
            else:
                base_txt = esc(f"v{e['version']} · {bp(e['length'])} (+{e['delta']:,})")
                tag = ""
                if e.get("reason") == "terminal_anchor_backoff":
                    tag = f'<span class="att-tag is-warn">{bi("Backoff", "回退")}</span>'
                elif e.get("reason"):
                    tag = f'<span class="att-tag is-muted" title="{esc(e["reason"])}">{bi(en_term(e["reason"]), zh_term(e["reason"]))}</span>'
                row.append(f'<span class="mono">{base_txt}</span>{tag}')
        rows.append(row)
    if not rows:
        return ""
    headers = [bi("Attempt", "轮次"), bi("L → length (+gain)", "L 侧长度 (+净增)"), bi("R ← length (+gain)", "R 侧长度 (+净增)")]
    return f'<div class="fr-ledger-wrap"><h3>{bi("Extension by attempt", "分侧轮次")}</h3>{table(headers, rows, raw_cols=(1, 2), cls="ledger-tbl")}</div>'


def matrix(families, w, diagnostics, eligible):
    ls, rs = [f["versions"] for f in families.values()]
    parts = ['<span class="m-corner">L × R</span>'] + [f'<span class="m-head">v{v["number"]}</span>' for v in rs]
    for left in ls:
        parts.append(f'<span class="m-head">v{left["number"]}</span>')
        for right in rs:
            key = left["number"], right["number"]
            d = diagnostics.get(key, {})
            cls, symbol, label = cell_info(key, w, d, eligible)
            desc = [f"L/v{key[0]} × R/v{key[1]}: {label}"]
            for stage in d.get("stages", []):
                counts = ", ".join(
                    f"{k}: {v}" for k, v in stage.get("rejections", {}).items() if k != "blocks"
                )
                desc.append(
                    f"{stage['stage']}: {stage.get('blocks', 0)} blocks · {stage.get('reason', '—')} · {counts}"
                )
            tip = esc("; ".join(desc))
            parts.append(
                f'<span class="cell {cls}" tabindex="0" title="{tip}" aria-label="{tip}">{symbol}</span>'
            )
    m_leg = (
        '<div class="m-legend">'
        f'<span>★ {bi("win", "胜")}</span>'
        f'<span>✓ {bi("ok", "合")}</span>'
        f'<span>× {bi("rej", "拒")}</span>'
        f'<span>– {bi("none", "无")}</span>'
        '</div>'
    )
    return (
        f'<div class="fr-chart-card"><div class="subhead-row"><h3>{bi("Pair checks", "连接矩阵")}</h3>{m_leg}</div>'
        f'<div class="fr-chart-body"><div class="matrix-scroll"><div class="matrix" style="grid-template-columns:auto repeat({len(rs)},minmax(42px,1fr))">'
        f'{"".join(parts)}</div></div></div></div>'
    )


def _short_seq(seq, limit=18):
    if seq in (None, ""):
        return '<span class="muted">∅</span>'
    s = str(seq)
    if len(s) <= limit:
        return f'<code>{esc(s)}</code>'
    short = f"{s[:8]}…{s[-6:]} ({len(s)})"
    return f'<code title="{esc(s)}">{esc(short)}</code>'


def terminal_edits_content(j, retries_data):
    """Flat, single-table terminal edit & retry evidence with zero nested cards/drawers."""
    parts = []
    j_obj = j if isinstance(j, dict) else {}
    raw_warnings = j_obj.get("warnings")
    warnings = (
        [raw_warnings.strip()]
        if isinstance(raw_warnings, str) and raw_warnings.strip()
        else ([str(x) for x in raw_warnings if x not in (None, "")] if isinstance(raw_warnings, (list, tuple)) else [])
    )
    if warnings:
        parts.append(
            '<div class="fr-warn-line">'
            + " · ".join(esc(item) for item in warnings)
            + '</div>'
        )
    flank_delta = j_obj.get("flank_length_delta")
    if isinstance(flank_delta, int) and flank_delta != 0:
        parts.append(
            f'<p class="note">{bi(f"Flank length delta: {flank_delta:+,} bp", f"侧翼净变化：{flank_delta:+,} bp")}</p>'
        )

    repairs = [r for r in (j_obj.get("repairs") or []) if isinstance(r, dict)]
    if repairs:
        rows = []
        for rep in repairs:
            st = str(rep.get("status") or "").strip().lower()
            if st == "accepted":
                st_html = f'<span class="rt-badge tone-info">{bi("Accepted", "已采用")}</span>'
            elif st == "retained":
                st_html = f'<span class="rt-badge tone-warn">{bi("Retained", "保留")}</span>'
            elif st == "protected":
                st_html = f'<span class="rt-badge tone-muted">{bi("Protected", "受保护")}</span>'
            else:
                st_html = f'<span class="rt-badge tone-muted">{esc(st or "—")}</span>'
            s0 = rep.get("start0") if "start0" in rep else rep.get("start")
            e0 = rep.get("end0") if "end0" in rep else rep.get("end")
            coord_txt = f"{s0:,}..{e0:,}" if isinstance(s0, int) and isinstance(e0, int) else "—"
            change_html = f'{_short_seq(rep.get("original"))} → {_short_seq(rep.get("proposed"))}'
            alt_r, ref_r, span_r = rep.get("alt_reads"), rep.get("ref_reads"), rep.get("spanning_reads")
            if isinstance(alt_r, int) and isinstance(span_r, int):
                sup = f"{alt_r}/{span_r}" + (f" (ref {ref_r})" if isinstance(ref_r, int) else "")
            elif isinstance(alt_r, int):
                sup = str(alt_r)
            else:
                sup = "—"
            reason = str(rep.get("reason") or "—")
            rows.append((
                f'<span class="mono">{esc(rep.get("side") or "—")}</span>',
                f'<span class="mono">{esc(coord_txt)}</span>',
                st_html,
                change_html,
                f'<span class="mono">{esc(sup)}</span>',
                f'<span class="mono muted">{esc(reason)}</span>',
            ))
        parts.append(
            table(
                [bi("Side", "侧翼"), bi("Coords", "坐标"), bi("Status", "状态"), bi("Original → Proposed", "原序列 → 提议"), bi("Alt / Span", "支持读长"), bi("Reason", "原因")],
                rows,
                raw_cols=(0, 1, 2, 3, 4, 5),
                cls="edit-tbl",
            )
        )

    retries = [r for r in (retries_data or []) if isinstance(r, dict)]
    if retries:
        r_rows = [
            (
                f'<span class="mono">{esc(r.get("family") or "—")}</span>',
                f'<span class="mono">#{esc(r.get("attempt") if r.get("attempt") is not None else "—")}</span>',
                f'<span class="mono">{esc(bp(r.get("backoff_bases")) if isinstance(r.get("backoff_bases"), int) else "—")}</span>',
                f'<span class="mono muted">{esc(r.get("reason") or "—")}</span>',
            )
            for r in retries
        ]
        parts.append(
            f'<p class="note">{bi("Anchor backoff retries", "末端锚点回退记录")}</p>'
            + table([bi("Side", "侧翼"), bi("Attempt", "轮次"), bi("Backoff", "回退步长"), bi("Reason", "原因")], r_rows, raw_cols=(0, 1, 2, 3), cls="hist-tbl")
        )

    policy = j_obj.get("policy")
    if parts and isinstance(policy, dict) and policy:
        p_txt = " · ".join(f"{k} {v}" for k, v in policy.items() if v is not None)
        if p_txt:
            parts.append(f'<p class="note">{bi("Policy: ", "策略参数：")}{esc(p_txt)}</p>')
    return "".join(parts), len(repairs) + len(retries)


def drawer(label_html, content, count=None):
    cnt_html = f'<span class="drawer-cnt">{count}</span>' if count is not None else ""
    return f'<details class="drawer"><summary>{label_html}{cnt_html}</summary>{content}</details>'


def chapter(n, label_html, content, right_html=""):
    return (
        f'<section class="chapter"><div class="section-title">'
        f'<div class="section-head-left"><span class="card-num">{n:02}</span><h2>{label_html}</h2></div>'
        f'{right_html}</div><div class="chapter-body">{content}</div></section>'
    )


def _finite_float(val):
    if isinstance(val, bool) or val is None:
        return None
    try:
        f = float(val)
    except (TypeError, ValueError):
        return None
    return f if math.isfinite(f) else None


def fmt_duration(seconds):
    sec = _finite_float(seconds)
    if sec is None or sec < 0:
        return "—"
    if sec < 0.1:
        return f"{int(round(sec * 1000))} ms"
    if sec < 10:
        return f"{sec:.2f}s"
    if sec < 60:
        return f"{sec:.1f}s"
    if sec < 3600:
        mins = int(sec // 60)
        rem = int(round(sec % 60))
        if rem == 60:
            mins += 1
            rem = 0
        return f"{mins}m {rem}s" if rem else f"{mins}m"
    hours = int(sec // 3600)
    mins = int(round((sec % 3600) / 60))
    if mins == 60:
        hours += 1
        mins = 0
    return f"{hours}h {mins}m" if mins else f"{hours}h"


def fmt_memory(mb):
    val = _finite_float(mb)
    if val is None or val <= 0:
        return "—"
    if val >= 1024:
        return f"{val / 1024:.2f} GB"
    return f"{val:.1f} MB"


def _parse_iso_epoch(ts):
    if not ts or not isinstance(ts, str):
        return None
    try:
        return datetime.fromisoformat(ts.strip().replace("Z", "+00:00")).timestamp()
    except ValueError:
        return None


def _short_time(ts):
    if not ts or not isinstance(ts, str):
        return ""
    s = ts.strip().replace("T", " ")
    if len(s) >= 19:
        return s[11:19]
    return s


_RT_STAGE_ORDER = ("prep", "extend_l", "extend_r", "check", "publish")
_RT_STAGE_META = {
    "prep": ("Prep", "预处理", "var(--ds-0)"),
    "extend_l": ("L ext", "L 侧延伸", "var(--fr-left)"),
    "extend_r": ("R ext", "R 侧延伸", "var(--fr-right)"),
    "check": ("Check", "重叠检测", "var(--ds-2)"),
    "publish": ("Publish", "生成报告", "var(--gen-closed)"),
}


def _normalize_rt_unit(u):
    if not isinstance(u, dict):
        return None
    sec = _finite_float(u.get("elapsed_s"))
    if sec is None or sec < 0:
        return None
    stage = str(u.get("kind") or u.get("stage") or "").strip().lower()
    fam = str(u.get("family") or "").upper()
    st_raw = str(u.get("status") or "completed").strip().lower()
    reason = u.get("reason")

    if stage == "round":
        skey = "extend_l" if fam == "L" else "extend_r"
        r_idx = u.get("round_index")
        att = u.get("attempt")
        ver = u.get("version")
        delta = u.get("delta_bp") or 0
        prefix = f"R{r_idx} · " if r_idx is not None else ""
        if delta:
            lbl = f"{prefix}{fam}/v{ver} (+{int(delta):,} bp)"
            svg_lbl = f"{prefix}{fam}/v{ver}"
        else:
            lbl = f"{prefix}{fam} #{att}" if att is not None else f"{prefix}{fam}"
            svg_lbl = lbl
        if st_raw == "extended":
            st_en, st_zh, tone = "Extended", "已延伸", "tone-ok"
        elif st_raw == "backoff":
            st_en, st_zh, tone = "Backoff", "锚点回退", "tone-warn"
        elif st_raw == "stopped":
            st_en, st_zh, tone = en_term(reason or "stopped"), zh_term(reason or "stopped"), "tone-muted"
        else:
            st_en, st_zh, tone = en_term(st_raw), zh_term(st_raw), "tone-info"
    elif stage in ("direct_check", "overlap_check"):
        skey = "check"
        pairs = u.get("pairs")
        if stage == "direct_check":
            lbl = f"Direct check ({pairs}p)" if pairs else "Direct check"
            svg_lbl = "Direct check"
        else:
            lbl = f"Overlap check ({pairs}p)" if pairs else "Overlap check"
            svg_lbl = f"Check ({pairs}p)" if pairs else "Check"
        if st_raw == "closed":
            st_en, st_zh, tone = "Closed", "已闭合", "tone-ok"
        else:
            st_en, st_zh, tone = "Checked", "已检测", "tone-info"
    elif stage == "prep":
        skey = "prep"
        lbl = str(u.get("label") or "Prepare context")
        svg_lbl = "Prepare"
        st_en, st_zh, tone = "Done", "完成", "tone-info"
    elif stage == "publish":
        skey = "publish"
        lbl = str(u.get("label") or "Publish & report")
        svg_lbl = "Publish"
        st_en, st_zh, tone = "Done", "完成", "tone-ok"
    else:
        skey = "prep"
        lbl = str(u.get("label") or stage or "Step")
        svg_lbl = lbl[:14]
        st_en, st_zh, tone = "Done", "完成", "tone-info"

    stage_en, stage_zh, color = _RT_STAGE_META[skey]
    return {
        "stage_key": skey,
        "stage_en": stage_en,
        "stage_zh": stage_zh,
        "color": color,
        "label": lbl,
        "svg_label": svg_lbl if len(svg_lbl) <= 15 else svg_lbl[:14] + "…",
        "elapsed_s": sec,
        "start_ep": _parse_iso_epoch(u.get("started_at")),
        "end_ep": _parse_iso_epoch(u.get("ended_at")),
        "peak_rss_mb": _finite_float(u.get("peak_rss_mb")),
        "status_en": st_en,
        "status_zh": st_zh,
        "tone": tone,
    }


def render_runtime(runtime, *, display_title, w, status, mode_str, total_rounds):
    if not isinstance(runtime, dict):
        return "", ""
    total_s = _finite_float(runtime.get("total_s"))
    if total_s is None:
        total_s = _finite_float(runtime.get("elapsed_seconds"))
    units = [
        nu
        for nu in (_normalize_rt_unit(u) for u in (runtime.get("units") or []))
        if nu is not None
    ]
    if total_s is None:
        if not units:
            return "", ""
        total_s = sum(u["elapsed_s"] for u in units)

    rss_candidates = [v for v in [_finite_float(runtime.get("peak_rss_mb")), *(u["peak_rss_mb"] for u in units)] if v and v > 0]
    peak_rss = max(rss_candidates) if rss_candidates else None
    t_start_str = runtime.get("started_at") or runtime.get("start_time")
    t_end_str = runtime.get("ended_at") or runtime.get("end_time")
    t0_ep = _parse_iso_epoch(t_start_str)
    t1_ep = _parse_iso_epoch(t_end_str)

    # --- Clickable Runtime Bar (no `class` on <button> to preserve test contract) ---
    clock_ico = (
        '<svg width="13" height="13" viewBox="0 0 24 24" fill="none" stroke="currentColor" '
        'stroke-width="2" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true">'
        '<circle cx="12" cy="12" r="9"/><polyline points="12 7 12 12 15 14"/></svg>'
    )
    if units:
        by_stage = defaultdict(float)
        for u in units:
            by_stage[u["stage_key"]] += u["elapsed_s"]
        seg_sum = max(0.001, sum(by_stage.values()))
        segs_html = []
        leg_html = []
        for skey in _RT_STAGE_ORDER:
            if skey not in by_stage:
                continue
            sec = by_stage[skey]
            share = sec / seg_sum * 100.0
            s_en, s_zh, color = _RT_STAGE_META[skey]
            segs_html.append(
                f'<span class="ov-rt-seg" style="width:{max(1.5, share):.2f}%;background:{color};" '
                f'title="{esc(s_en)}: {esc(fmt_duration(sec))} ({share:.1f}%)"></span>'
            )
            leg_html.append(
                f'<span class="ov-rt-item"><i class="ov-rt-dot" style="background:{color}"></i>'
                f'{bi(s_en, s_zh)} <b>{esc(fmt_duration(sec))}</b></span>'
            )
        track_html = f'<span class="ov-rt-track" aria-hidden="true">{"".join(segs_html)}</span>'
        legend_html = f'<span class="ov-rt-legend">{"".join(leg_html)}</span>'
    else:
        bar_col = "var(--gen-closed)" if w else "var(--gen-gap)"
        track_html = (
            f'<span class="ov-rt-track" aria-hidden="true">'
            f'<span class="ov-rt-seg" style="width:100%;background:{bar_col};"></span></span>'
        )
        leg_items = []
        if peak_rss is not None:
            leg_items.append(
                f'<span class="ov-rt-item">{bi("Peak RSS", "峰值内存")} <b>{esc(fmt_memory(peak_rss))}</b></span>'
            )
        legend_html = f'<span class="ov-rt-legend">{"".join(leg_items)}</span>' if leg_items else ""

    rt_bar_html = (
        f'<button type="button" data-rt-open="1" aria-label="Open runtime details">'
        f'<span class="ov-rt-head">{clock_ico}{bi("Runtime", "运行耗时")} <b>{esc(fmt_duration(total_s))}</b></span>'
        f'{track_html}{legend_html}'
        f'<span class="ov-rt-more">{bi("Details ↗", "详情 ↗")}</span>'
        f'</button>'
    )

    # --- Modal Dialog (3-block CGAT/AutoGap layout) ---
    strip_items = [
        f'<span>{bi("Total wall time", "总运行耗时")} <b>{esc(fmt_duration(total_s))}</b></span>',
        f'<span>{bi("Mode", "填补方式")} <b>{esc(mode_str)} ({total_rounds})</b></span>',
    ]
    if peak_rss is not None:
        strip_items.append(
            f'<span>{bi("Peak RSS", "峰值内存")} <b style="color:var(--gen-closed)">{esc(fmt_memory(peak_rss))}</b></span>'
        )
    else:
        strip_items.append(
            f'<span class="fr-ov-sub-muted">{bi("Memory: not recorded (captured on new runs)", "内存：未采集（新运行自动记录）")}</span>'
        )
    if t_start_str and t_end_str:
        win_txt = f"{_short_time(t_start_str)} – {_short_time(t_end_str)}"
        strip_items.append(f'<span>{bi("Window", "时段")} <b>{esc(win_txt)}</b></span>')
    strip_html = f'<div class="story-meta-strip ov-rt-strip">{"".join(strip_items)}</div>'

    params = runtime.get("params") if isinstance(runtime.get("params"), dict) else {}
    p_parts = []
    if params.get("threads") is not None:
        p_parts.append(f"threads {params['threads']}")
    if params.get("data_type"):
        p_parts.append(f"data {params['data_type']}")
    if params.get("kmer_size") is not None:
        ks = f"k-mer {params['kmer_size']}"
        if params.get("kmer_num") is not None:
            ks += f" × {params['kmer_num']}"
        p_parts.append(ks)
    if params.get("max_rounds") is not None:
        p_parts.append(f"max rounds {params['max_rounds']}")
    if params.get("max_length") is not None:
        p_parts.append(f"max ext {bp(params['max_length'])}")
    if params.get("edge") is not None:
        p_parts.append(f"edge {params['edge']}")
    param_html = (
        f'<div class="ov-rt-params">{bi("Parameters: ", "运行参数：")}{esc(" · ".join(p_parts))}</div>'
        if p_parts
        else ""
    )

    if units:
        sum_u = max(0.001, sum(u["elapsed_s"] for u in units))
        max_u = max(0.001, max(u["elapsed_s"] for u in units))
        row_h, svg_w = 20, 460
        d_svg_h = len(units) * row_h + 14
        dur_parts = []
        for idx, u in enumerate(units):
            y = 6 + idx * row_h
            pct = u["elapsed_s"] / sum_u * 100.0
            bw = max(3.0, (u["elapsed_s"] / max_u) * 204.0)
            dur_parts.append(
                f'<g><title>{esc(u["label"])}: {esc(fmt_duration(u["elapsed_s"]))} ({pct:.1f}%)</title>'
                f'<text class="ov-bar-lbl" x="116" y="{y + 13:.1f}" text-anchor="end">{esc(u["svg_label"])}</text>'
                f'<rect x="124" y="{y + 4.5:.1f}" width="204" height="9" rx="2" fill="var(--surface-muted)"/>'
                f'<rect x="124" y="{y + 4.5:.1f}" width="{bw:.1f}" height="9" rx="2" fill="{u["color"]}" opacity="0.9"/>'
                f'<text class="ov-bar-val" x="334" y="{y + 13:.1f}">{esc(fmt_duration(u["elapsed_s"]))} · {pct:.1f}%</text>'
                f'</g>'
            )
        dur_card = (
            f'<div class="fr-chart-card"><div class="subhead-row"><h3>{bi("Unit Durations", "单元耗时分布")}</h3>'
            f'<span class="fr-trim-tag">{bi(f"{len(units)} units", f"{len(units)} 个单元")}</span></div>'
            f'<div class="ov-svg-scroll"><svg class="ov-svg" viewBox="0 0 {svg_w} {d_svg_h}" role="img" '
            f'aria-label="Unit durations">{"".join(dur_parts)}</svg></div></div>'
        )

        # Gantt execution timeline
        has_all_ts = t0_ep is not None and t1_ep is not None and t1_ep > t0_ep and all(
            u["start_ep"] is not None and u["end_ep"] is not None for u in units
        )
        span_s = (t1_ep - t0_ep) if has_all_ts else max(total_s, sum_u, 0.001)
        g_svg_h = len(units) * row_h + 26
        tx, tw = 124.0, 318.0
        g_parts = [
            f'<line x1="{tx:.0f}" y1="4" x2="{tx:.0f}" y2="{len(units) * row_h + 8}" stroke="var(--border-subtle)"/>',
            f'<line x1="{tx + tw / 2:.1f}" y1="4" x2="{tx + tw / 2:.1f}" y2="{len(units) * row_h + 8}" stroke="var(--border-subtle)" stroke-dasharray="2.5 3"/>',
            f'<line x1="{tx + tw:.0f}" y1="4" x2="{tx + tw:.0f}" y2="{len(units) * row_h + 8}" stroke="var(--border-subtle)"/>',
        ]
        cursor_s = 0.0
        for idx, u in enumerate(units):
            y = 6 + idx * row_h
            if has_all_ts:
                off = max(0.0, min(1.0, (u["start_ep"] - t0_ep) / span_s))
                dur_f = max(0.0, min(1.0, (u["end_ep"] - u["start_ep"]) / span_s))
            else:
                off = max(0.0, min(1.0, cursor_s / span_s))
                dur_f = max(0.0, min(1.0, u["elapsed_s"] / span_s))
                cursor_s += u["elapsed_s"]
            gx = tx + off * tw
            gw = max(3.0, min(dur_f * tw, tx + tw - gx))
            g_parts.append(
                f'<g><title>{esc(u["label"])}: {esc(fmt_duration(u["elapsed_s"]))}</title>'
                f'<text class="ov-bar-lbl" x="116" y="{y + 13:.1f}" text-anchor="end">{esc(u["svg_label"])}</text>'
                f'<rect x="{tx:.0f}" y="{y + 4.5:.1f}" width="{tw:.0f}" height="9" rx="2" fill="var(--surface-muted)"/>'
                f'<rect x="{gx:.1f}" y="{y + 4.5:.1f}" width="{gw:.1f}" height="9" rx="2" fill="{u["color"]}" opacity="0.9"/>'
                f'</g>'
            )
        axis_y = len(units) * row_h + 20
        g_parts.append(
            f'<text x="{tx:.0f}" y="{axis_y}" class="ov-ax-txt">0s</text>'
            f'<text x="{tx + tw / 2:.1f}" y="{axis_y}" text-anchor="middle" class="ov-ax-txt">{esc(fmt_duration(span_s / 2))}</text>'
            f'<text x="{tx + tw:.0f}" y="{axis_y}" text-anchor="end" class="ov-ax-txt">{esc(fmt_duration(span_s))}</text>'
        )
        gantt_meta = bi("wall clock", "真实起止时间") if has_all_ts else bi("sequential", "按顺序累计")
        gantt_card = (
            f'<div class="fr-chart-card"><div class="subhead-row"><h3>{bi("Execution Timeline", "执行时间轴")}</h3>'
            f'<span class="fr-trim-tag">{gantt_meta}</span></div>'
            f'<div class="ov-svg-scroll"><svg class="ov-svg" viewBox="0 0 {svg_w} {g_svg_h}" role="img" '
            f'aria-label="Execution timeline">{"".join(g_parts)}</svg></div></div>'
        )
        charts_or_note = f'<div class="fr-rt-charts">{dur_card}{gantt_card}</div>'

        rows_html = []
        for u in units:
            pct = f"{u['elapsed_s'] / sum_u * 100.0:.1f}%"
            rows_html.append(
                f'<tr>'
                f'<th scope="row" title="{esc(u["label"])}"><i class="ov-rt-dot" style="display:inline-block;margin-right:6px;background:{u["color"]};vertical-align:middle"></i><code>{esc(u["label"])}</code></th>'
                f'<td class="col-stage">{bi(u["stage_en"], u["stage_zh"])}</td>'
                f'<td class="col-num"><b>{esc(fmt_duration(u["elapsed_s"]))}</b></td>'
                f'<td class="col-num muted">{pct}</td>'
                f'<td class="col-num muted">{esc(fmt_memory(u["peak_rss_mb"]))}</td>'
                f'<td class="col-status"><span class="rt-badge {u["tone"]}">{bi(u["status_en"], u["status_zh"])}</span></td>'
                f'</tr>'
            )
    else:
        charts_or_note = (
            f'<div class="fr-rt-empty">'
            f'{bi("Per-round timing and memory telemetry are recorded automatically on new DEGAP runs. This legacy run provides the measured total job duration.", "新版本 DEGAP 运行将自动采集每轮延伸与重叠检测的耗时及峰值内存。当前报告展示该历史任务的实测总运行耗时。")}'
            f'</div>'
        )
        dot_col = "var(--gen-closed)" if w else "var(--gen-gap)"
        st_tone = "tone-ok" if w else "tone-err"
        st_lbl = bi("Closed", "已闭合") if w else bi(en_term(status), zh_term(status))
        rows_html = [
            f'<tr>'
            f'<th scope="row"><i class="ov-rt-dot" style="display:inline-block;margin-right:6px;background:{dot_col};vertical-align:middle"></i><code>{esc(display_title)}</code></th>'
            f'<td class="col-stage">{bi("Gap job", "单 Gap 任务")}</td>'
            f'<td class="col-num"><b>{esc(fmt_duration(total_s))}</b></td>'
            f'<td class="col-num muted">100.0%</td>'
            f'<td class="col-num muted">{esc(fmt_memory(peak_rss))}</td>'
            f'<td class="col-status"><span class="rt-badge {st_tone}">{st_lbl}</span></td>'
            f'</tr>'
        ]

    rt_table = (
        f'<div class="ov-rt-table-wrap"><table class="ov-rt-table"><thead><tr>'
        f'<th scope="col" class="col-unit">{bi("Unit", "执行单元")}</th>'
        f'<th scope="col" class="col-stage">{bi("Stage", "阶段")}</th>'
        f'<th scope="col" class="col-num">{bi("Duration", "耗时")}</th>'
        f'<th scope="col" class="col-num">{bi("Share", "占比")}</th>'
        f'<th scope="col" class="col-num">{bi("Peak RSS", "峰值内存")}</th>'
        f'<th scope="col" class="col-status">{bi("Status", "状态")}</th>'
        f'</tr></thead><tbody>{"".join(rows_html)}</tbody></table></div>'
    )
    rt_dialog_html = (
        f'<dialog id="frRuntimeDialog" class="story-dialog" aria-labelledby="frRtDlgTitle">'
        f'<div class="dlg-head"><h3 id="frRtDlgTitle">{bi("Runtime & Resource Details", "运行耗时与资源详情")}</h3>'
        f'<button type="button" data-rt-close="1" aria-label="Close">×</button></div>'
        f'<div class="dlg-body">{strip_html}{charts_or_note}{param_html}{rt_table}</div>'
        f'</dialog>'
    )
    return rt_bar_html, rt_dialog_html


def render(result, checked):
    lookup = {f["key"]: f for f in result["families"]}
    if set(lookup) != {"L", "R"} or len(result["families"]) != 2:
        raise ValueError("Expected a bidirectional L/R gap result")
    families = {s: lookup[s] for s in ("L", "R")}
    w = result.get("winner")
    status = result["status"]
    j = result.get("junction")
    if (status == "closed") != (w is not None):
        raise ValueError("Closure status disagrees with the recorded winner")
    diags = result.get("connection_diagnostics") or []
    diagnostics = {pair(d): d for d in diags}
    candidates = [c for group in (checked or {}).values() for c in group]
    if w and w not in candidates:
        candidates.append(w)
    eligible = {pair(c) for c in candidates}
    requests = result.get("anchor_backoff_requests", result.get("anchor_retries", []))
    rounds = {
        s: attempts(f, {r["after_attempt"] for r in requests if r["family"] == s})
        for s, f in families.items()
    }
    events = timeline(rounds)
    checks_en, checks_zh = checks_by_step(events, diagnostics, eligible, w)
    final = result.get("final_sequence", "")
    # Only link a plain basename, never a URL, traversal, drive path or HTML fragment.
    safe_final = bool(re.fullmatch(r"[\w.\-+]+\.final\.fa", final))
    raw_name = final[:-9] if safe_final else "Bidirectional gap"
    display_title, sub_id = format_display_title(raw_name)
    gap = (j or {}).get("gap_length", result.get("gap_length"))
    if j or gap is None:
        gap_val = bp(max(0, gap)) if gap is not None else "—"
        gap_en, gap_zh = "Net gap-only fill", "净填补长度"
    else:
        gap_val = bp(gap)
        gap_en, gap_zh = "Net length vs original flanks", "相对原侧翼净变化"

    # Effective extension rounds (mL + nR) & total attempted rounds
    eff_l = max(0, len(families["L"]["versions"]) - 1)
    eff_r = max(0, len(families["R"]["versions"]) - 1)
    mode_str = f"{eff_l}L + {eff_r}R"
    total_rounds = int(result["total_rounds"])
    backoff_cnt = sum(1 for _, e in events if e.get("reason") == "terminal_anchor_backoff")
    l_add = int(families["L"].get("added_bases") or 0)
    r_add = int(families["R"].get("added_bases") or 0)

    # Column 1: Net Fill & closure mechanism (no duplicate Closed/Unclosed word — topbar nameplate already states it)
    if w:
        if total_rounds == 0:
            c1_sub = f'<span class="fr-ov-sub-ok">{bi("Direct connection", "直接连接")}</span>'
        elif eff_l > 0 and eff_r > 0:
            c1_sub = f'<span class="fr-ov-sub-ok">{bi("Bidirectional extension", "双向延伸闭合")}</span>'
        elif eff_l > 0:
            c1_sub = f'<span class="fr-ov-sub-ok">{bi("L-side extension", "L 侧延伸闭合")}</span>'
        elif eff_r > 0:
            c1_sub = f'<span class="fr-ov-sub-ok">{bi("R-side extension", "R 侧延伸闭合")}</span>'
        else:
            c1_sub = f'<span class="fr-ov-sub-ok">{bi("Closure verified", "闭合验证通过")}</span>'
        c1_tone = "is-ok"
    else:
        stop_codes = [f.get("stop_reason") for f in families.values() if f.get("stop_reason")]
        uniq_stops = list(dict.fromkeys(stop_codes))
        if len(uniq_stops) == 1:
            sr_en = f"{en_term(status)} · {en_term(uniq_stops[0])}"
            sr_zh = f"{zh_term(status)} · {zh_term(uniq_stops[0])}"
        elif len(uniq_stops) > 1:
            sr_en = f"{en_term(status)} · {svg_reason(uniq_stops[0])} / {svg_reason(uniq_stops[1])}"
            sr_zh = f"{zh_term(status)} · 双侧终止"
        else:
            sr_en, sr_zh = en_term(status), zh_term(status)
        c1_sub = f'<span class="fr-ov-sub-err">{bi(sr_en, sr_zh)}</span>'
        c1_tone = "is-muted"
    col1_html = (
        f'<div class="fr-ov-kpi {c1_tone}">'
        f'<span class="t-zh">{esc(gap_zh)} <b>{esc(gap_val)}</b></span>'
        f'<span class="t-en">{esc(gap_en)} <b>{esc(gap_val)}</b></span>'
        f'<div class="fr-ov-sub">{c1_sub}</div>'
        f'</div>'
    )

    # Column 2: Extension Mode (mL + nR) & Rounds + compact L/R proportion micro-bar
    rd_en = f"{total_rounds} round" if total_rounds == 1 else f"{total_rounds} rounds"
    rd_zh = f"共 {total_rounds} 轮"
    if backoff_cnt:
        rd_en += f" · {backoff_cnt} backoff"
        rd_zh += f" · {backoff_cnt} 次回退"
    total_add = l_add + r_add
    if total_add > 0:
        l_pct = l_add / total_add * 100.0
        r_pct = r_add / total_add * 100.0
        lr_bar = (
            '<div class="fr-lr-track" aria-hidden="true">'
            + (f'<span class="fr-lr-seg-l" style="width:{l_pct:.2f}%"></span>' if l_add else "")
            + (f'<span class="fr-lr-seg-r" style="width:{r_pct:.2f}%"></span>' if r_add else "")
            + '</div>'
        )
        lr_sub = f'<span class="fr-ov-sub-muted">L {esc(bp_tick(l_add))} · R {esc(bp_tick(r_add))}</span>'
    else:
        lr_bar = '<div class="fr-lr-track" aria-hidden="true"></div>'
        lr_sub = f'<span class="fr-ov-sub-muted">{bi("No extension", "无延伸")}</span>'
    col2_html = (
        f'<div class="fr-ov-kpi">'
        f'<span class="t-zh">填补方式 <b>{esc(mode_str)}</b></span>'
        f'<span class="t-en">Extension mode <b>{esc(mode_str)}</b></span>'
        f'<div class="fr-ov-sub"><b>{bi(rd_en, rd_zh)}</b>{lr_sub}</div>'
        f'{lr_bar}'
        f'</div>'
    )

    # Column 3: Closure Overlap (omit 0 bp overhang noise)
    if w:
        id_num = _finite_float(w.get("identity"))
        id_pct = max(0.0, min(100.0, id_num)) if id_num is not None else 0.0
        id_bar = (
            '<div class="fr-lr-track" aria-hidden="true">'
            f'<span class="fr-id-fill" style="width:{id_pct:.1f}%"></span></div>'
        )
        overhang_bp = bp(w.get("overhang") or 0)
        ovh_note = (
            f' · {bi(f"{overhang_bp} overhang", f"悬垂 {overhang_bp}")}'
            if w.get("overhang")
            else ""
        )
        col3_html = (
            f'<div class="fr-ov-kpi">'
            f'<span class="t-zh">闭合重叠 <b>{esc(bp(w["overlap"]))}</b></span>'
            f'<span class="t-en">Closure overlap <b>{esc(bp(w["overlap"]))}</b></span>'
            f'<div class="fr-ov-sub"><b>{esc(str(w["identity"]))}%</b> {bi("identity", "一致性")}{ovh_note}</div>'
            f'{id_bar}'
            f'</div>'
        )
    else:
        checked_pairs = len(set(diagnostics) | eligible)
        if checked_pairs:
            ov_sub = bi(f"{checked_pairs} pairs checked · 0 eligible", f"已检测 {checked_pairs} 对 · 0 对合格")
        else:
            ov_sub = bi("0 eligible connections", "无合格闭合连接")
        col3_html = (
            f'<div class="fr-ov-kpi is-muted">'
            f'<span class="t-zh">闭合重叠 <b>无</b></span>'
            f'<span class="t-en">Closure overlap <b>None</b></span>'
            f'<div class="fr-ov-sub"><span class="fr-ov-sub-muted">{ov_sub}</span></div>'
            f'</div>'
        )

    plate_cls = "is-closed" if w else "is-unclosed"
    badge = f'<span class="fr-status-plate {plate_cls}">{bi("Closed", "已闭合") if w else bi("Unclosed", "未闭合")}</span>'

    p1_legend = (
        '<div class="fr-legend">'
        f'<span class="fr-leg-item"><span class="fr-swatch is-orig"></span>{bi("Original flank", "原始侧翼")}</span>'
        f'<span class="fr-leg-item"><span class="fr-swatch is-l"></span>{bi("L →", "L 侧")}</span>'
        f'<span class="fr-leg-item"><span class="fr-swatch is-r"></span>{bi("R ←", "R 侧")}</span>'
        + (
            f'<span class="fr-leg-item"><span class="fr-swatch is-bridge"></span>{bi("Winning overlap", "闭合重叠")}</span>'
            if w
            else f'<span class="fr-leg-item"><span class="fr-swatch is-unclosed"></span>{bi("Unclosed span", "未闭合区")}</span>'
        )
        + '</div>'
    )
    first = player(families, events, checks_en, checks_zh, w, status, legend_html=p1_legend, diagnostics=diagnostics)
    rt_bar_html, rt_dialog_html = render_runtime(
        result.get("runtime"),
        display_title=display_title,
        w=w,
        status=status,
        mode_str=mode_str,
        total_rounds=total_rounds,
    )

    overview_section = (
        f'<section class="chapter" id="fr-overview">'
        f'<div class="section-title">'
        f'<div class="section-head-left"><h2>{bi("Overview", "总览")}</h2></div>'
        f'</div>'
        f'<div class="chapter-body">'
        f'<div class="fr-ov-kpis">{col1_html}{col2_html}{col3_html}</div>'
        f'<div class="fr-ov-subblock">'
        f'{first}'
        f'</div>'
        f'{rt_bar_html}'
        f'</div></section>'
    )

    sections = [overview_section]
    sec_no = 1

    # Only render Alignment & composition chapter when closed (avoid empty redundant card on unclosed).
    if w:
        second = (
            f'<div class="subfig"><h3>{bi("Winning pair", "闭合版本对")}</h3>'
            + alignment(families, w, diagnostics=diagnostics)
            + "</div>"
            + composition(families, j)
        )
        sections.append(chapter(sec_no, bi("Alignment & composition", "比对与拼接"), second))
        sec_no += 1

    if events:
        third = (
            '<div class="fr-charts-grid">'
            + growth_chart(events)
            + matrix(families, w, diagnostics, eligible)
            + "</div>"
            + ledger(families, rounds)
        )
    else:
        third = matrix(families, w, diagnostics, eligible)
    sections.append(chapter(sec_no, bi("Rounds & connection checks", "延伸轮次与连接矩阵"), third))
    sec_no += 1

    # Flat single-level Evidence drawers (no nested cards or nested drawers)
    retries_data = result.get("anchor_retries")
    edits_html, edits_cnt = terminal_edits_content(j, retries_data)
    details = (
        drawer(bi("Terminal edits & retries", "末端修订与回退"), edits_html, count=edits_cnt or None)
        if edits_html
        else ""
    )
    # Only render Eligible connections when there are alternative candidates (> 1); a single winner is already in KPI & 02.
    if len(candidates) > 1:
        comparisons = [
            (
                f"L/{c['left_version']}",
                f"R/{c['right_version']}",
                c["identity"],
                c["overlap"],
                c["overhang"],
                badge_bi("Selected", "已采用", "ok") if c == w else badge_bi("Not selected", "未采用", "muted"),
            )
            for c in candidates
        ]
        details += drawer(
            bi("Eligible connections", "合格连接候选"),
            (f'<p class="note">{bi("Individual alternatives require families.json.", "完整候选项需依赖 families.json。")}</p>' if checked is None else "")
            + f'<p class="note">{bi("Rank: identity, overlap, overhang, fixed version order.", "排序规则：一致性、重叠长度、悬垂长度、固定版本序。")}</p>'
            + table(
                [bi("Left", "左侧"), bi("Right", "右侧"), bi("Identity %", "一致性 %"), bi("Overlap (bp)", "重叠 (bp)"), bi("Overhang (bp)", "悬垂 (bp)"), bi("Selection", "状态")],
                comparisons,
                raw_cols=(5,),
                cls="elig-tbl",
            ),
            count=len(candidates),
        )
    history = [
        (s, f"v{v['number']}", bp(v["length"]), f'<span class="hash hash-short" title="{esc(v["sha256"])}">{esc(v["sha256"])}</span>')
        for s, f in families.items()
        for v in f["versions"]
    ]
    details += drawer(
        bi("Sequence history & SHA-256", "版本历史与校验值"),
        table([bi("Family", "侧别"), bi("Version", "版本"), bi("Length", "长度"), "SHA-256"], history, raw_cols=(3,), cls="hist-tbl"),
        count=len(history),
    )
    links = ([final] if safe_final else []) + [
        "process.agp",
        "family-components.fa",
        "family-result.json",
        "families.json",
    ]
    if diags or "connection-diagnostics.json" in (result.get("evidence_artifacts") or {}).values():
        links.append("connection-diagnostics.json")
    if j:
        links.append("junction-evidence.json")
    details += drawer(
        bi("Artifacts & provenance", "输出文件与溯源"),
        '<nav class="links">'
        + "".join(f'<a href="{esc(quote(link))}">{esc(link)}</a>' for link in links)
        + "</nav>",
        count=len(links),
    )
    sections.append(chapter(sec_no, bi("Evidence & provenance", "证据与溯源"), details))

    lang_ctrl = (
        '<div class="lang-switch" data-lang-switch role="group" aria-label="Language Switcher">'
        '<button type="button" data-lang="zh" aria-pressed="false">中文</button>'
        '<button type="button" data-lang="en" aria-pressed="true">EN</button>'
        '</div>'
    )
    theme_ctrl = (
        '<div class="fr-theme-wrap">'
        '<button type="button" data-theme-toggle="1" aria-label="Switch to dark theme" title="Switch to dark theme" aria-pressed="false">'
        '<svg class="ico-moon" width="15" height="15" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true"><path d="M12 3a6 6 0 0 0 9 9 9 9 0 1 1-9-9Z"/></svg>'
        '<svg class="ico-sun" width="15" height="15" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true"><circle cx="12" cy="12" r="4"/><path d="M12 2v2M12 20v2m-7.07-14.93 1.41 1.41m11.32 11.32 1.41 1.41M2 12h2m16 0h2M6.34 17.66l-1.41 1.41M19.07 4.93l-1.41 1.41"/></svg>'
        '</button>'
        '</div>'
    )
    brand_icon = degap_logo_html(24)
    rt_obj = result.get("runtime") if isinstance(result.get("runtime"), dict) else {}
    raw_time = (
        result.get("generated_at")
        or result.get("finished_at")
        or result.get("timestamp")
        or rt_obj.get("ended_at")
        or rt_obj.get("end_time")
    )
    current_time = str(raw_time).strip() if raw_time else datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    header_time = current_time.replace("T", " ")[:16]
    time_html = (
        f'<time class="degap-time" datetime="{esc(current_time)}" title="{esc(current_time)}">{esc(header_time)}</time>'
        '<span class="hdr-sep" aria-hidden="true"></span>'
    )
    heading_prefix = bi("DEGAP (GapFiller) Report: ", "DEGAP（GapFiller）报告：")
    heading_proj = f'<span class="degap-heading-project" title="{esc(display_title)}">{esc(display_title)}</span>'
    footer_id = f" · {esc(sub_id)}" if sub_id else ""
    return f"""<!doctype html>
<html lang="en" data-lang="en" data-theme="light"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>DEGAP (GapFiller) Report: {esc(display_title)}</title><style>{report_css(CSS)}</style></head>
<body><header class="degap-topbar"><div class="degap-topbar-inner"><div class="degap-topbar-left">{brand_icon}<h1><span class="degap-heading-prefix">{heading_prefix}</span>{heading_proj}</h1>{badge}</div><div class="degap-topbar-right">{time_html}{lang_ctrl}{theme_ctrl}</div></div></header>
<main class="sheet">
{"".join(sections)}
<footer>{bi("DEGAP · GapFiller bidirectional extension report", "DEGAP · GapFiller 双向延伸报告")}{footer_id}</footer>
</main>{rt_dialog_html}<script>{SCRIPT}</script></body></html>"""


# ---------------------------------------------------------------------------
# DirectBridge visual SVG report (pure HTML + inline CSS + inline SVG, 0 JS)
# ---------------------------------------------------------------------------

_BRIDGE_CSS = """
:root {
  --br-mol-bg:#eef2f7;--br-mol-line:#64748b;--br-cut:#0f766e;--br-clip:#d97706;
}
@media (prefers-color-scheme: dark) {
  :root {
    --fr-left:#5c98d4;--fr-right:#e09c44;--flank-orig:#475569;
    --flank-l:#4d6078;--flank-r:#5d728a;
    --svg-guide:#263240;--svg-grid:#344354;
    --br-mol-bg:#1e293b;--br-mol-line:#94a3b8;--br-cut:#2dd4bf;--br-clip:#f59e0b;
  }
}
.br-banner {display:flex;flex-direction:column;gap:8px;padding:12px 14px;margin-bottom:14px;border:1px solid var(--border);border-left:3px solid var(--gen-closed);border-radius:var(--radius-sm);background:var(--surface-subtle)}
.br-banner-top {display:flex;align-items:center;justify-content:space-between;flex-wrap:wrap;gap:6px 12px}
.br-banner-badges {display:flex;align-items:center;flex-wrap:wrap;gap:6px}
.br-banner-span {font-family:var(--font-mono);font-size:13px;font-weight:700;color:var(--tone-ok-ink);font-variant-numeric:tabular-nums;white-space:nowrap}
.br-banner-reason {font-size:12px;color:var(--ink-secondary);line-height:1.45}
.br-banner-reason strong {color:var(--ink);font-weight:600}
.br-source-strip {display:flex;flex-wrap:wrap;align-items:center;gap:5px 14px;padding-top:7px;border-top:1px solid var(--border);font-size:11.5px;color:var(--ink-secondary);font-variant-numeric:tabular-nums}
.br-source-strip b {color:var(--ink);font-family:var(--font-mono);font-weight:600}
.br-kpis {display:grid;grid-template-columns:repeat(5,minmax(0,1fr));border:1px solid var(--border);border-radius:var(--radius-sm);background:var(--surface-subtle);overflow:hidden}
.br-kpis .fr-ov-kpi {padding:10px 13px}
.br-kpis .fr-ov-kpi > span b {font-size:16px}
.br-kpis .fr-ov-kpi.is-l > span b {color:var(--fr-left)}
.br-kpis .fr-ov-kpi.is-r > span b {color:var(--fr-right)}
.br-kpis .fr-ov-kpi .br-method-val {font-size:13px;line-height:1.3;word-break:break-word}
.br-svg-box {margin-top:14px;padding-top:14px;border-top:1px solid var(--border)}
.br-swatch-cut {display:inline-block;width:10px;height:10px;border-left:2px dashed var(--br-cut);flex-shrink:0}
.br-swatch-mol {display:inline-block;width:12px;height:7px;border-radius:2px;background:var(--br-mol-bg);border:1px solid var(--br-mol-line);flex-shrink:0}
.br-swatch-clip {display:inline-block;width:8px;height:7px;border-radius:2px;background:var(--br-clip);flex-shrink:0}
.graphic .br-wing-outer {fill:var(--flank-orig)}
.graphic .br-anchor-l {fill:var(--fr-left)}
.graphic .br-anchor-r {fill:var(--fr-right)}
.graphic .br-fill-seg {fill:var(--gen-closed)}
.graphic .br-overlap-seg {fill:var(--fr-left)}
.graphic .br-clip-nub {fill:var(--br-clip);fill-opacity:.88}
.graphic .br-rib-l {fill:var(--fr-left);fill-opacity:.14;stroke:none}
.graphic .br-rib-l-edge {fill:none;stroke:var(--fr-left);stroke-width:.85;stroke-opacity:.52}
.graphic .br-rib-r {fill:var(--fr-right);fill-opacity:.14;stroke:none}
.graphic .br-rib-r-edge {fill:none;stroke:var(--fr-right);stroke-width:.85;stroke-opacity:.52}
.graphic .br-rib-fill {fill:var(--gen-closed);fill-opacity:.16;stroke:none}
.graphic .br-rib-overlap {fill:var(--fr-left);fill-opacity:.16;stroke:none}
.graphic .br-cut-line {fill:none;stroke:var(--br-cut);stroke-width:1.4;stroke-dasharray:4 3}
.graphic .br-cut-tri {fill:var(--br-cut)}
.graphic .br-cut-tag {font-size:9.5px;font-weight:650;font-family:var(--font-mono);fill:var(--br-cut)}
.graphic .br-mol-bar {fill:var(--br-mol-bg);stroke:var(--br-mol-line);stroke-width:1.1}
.graphic .br-gap-void {fill:none;stroke:var(--border-strong);stroke-width:1.15;stroke-dasharray:4 3}
.graphic .br-seg-txt {font-size:10px;font-weight:650;font-family:var(--font-mono);fill:#ffffff}
.graphic .br-coord-txt {font-size:9.5px;font-family:var(--font-mono);fill:var(--ink-secondary)}
.graphic .br-sub-txt {font-size:9.5px;font-family:var(--font-mono);fill:var(--ink-muted)}
.graphic .br-overlap-pill-bg {fill:var(--tone-info-bg);fill-opacity:.96;stroke:var(--tone-info-line);stroke-width:.8}
.graphic .br-overlap-pill-txt {font-size:9.5px;font-weight:650;font-family:var(--font-mono);fill:var(--tone-info-ink)}
.br-side-pill {display:inline-flex;align-items:center;gap:6px;font-family:var(--font-mono);font-weight:650;white-space:nowrap}
.br-side-dot {display:inline-block;width:8px;height:8px;border-radius:2px;flex-shrink:0}
.br-side-dot.is-l {background:var(--fr-left)}
.br-side-dot.is-r {background:var(--fr-right)}
.br-cigar-ops {font-family:var(--font-mono);font-size:11px;color:var(--ink-secondary);white-space:nowrap}
.br-cigar-fold {margin-top:3px}
.br-cigar-fold > summary {cursor:pointer;list-style:none;font-size:11px;color:var(--accent);display:inline-flex;align-items:center;gap:4px}
.br-cigar-fold > summary::-webkit-details-marker {display:none}
.br-cigar-fold > summary::before {content:"\\25B8";font-size:.65rem;color:var(--ink-muted)}
.br-cigar-fold[open] > summary::before {content:"\\25BE"}
.br-cigar-full {display:block;margin-top:4px;padding:5px 7px;max-width:340px;max-height:110px;overflow:auto;word-break:break-all;font-size:10.5px;background:var(--surface-subtle);border:1px solid var(--border);border-radius:var(--radius-sm)}
.br-tbl th,.br-tbl td {white-space:nowrap}
.rt-badge.tone-neutral {color:var(--tone-neutral-ink);background:var(--tone-neutral-bg);border-color:var(--tone-neutral-line)}
.br-assess-strip {display:flex;flex-wrap:wrap;align-items:center;gap:6px 14px;padding:8px 12px;margin-bottom:12px;border:1px solid var(--border);border-radius:var(--radius-sm);background:var(--surface-subtle);font-size:12px;color:var(--ink-secondary);font-variant-numeric:tabular-nums}
.br-assess-strip b {color:var(--ink);font-family:var(--font-mono);font-weight:600}
.br-json-pre {margin:4px 0 10px;padding:12px 14px;max-height:460px;overflow:auto;background:var(--surface-subtle);border:1px solid var(--border);border-radius:var(--radius-sm);font-family:var(--font-mono);font-size:11.5px;line-height:1.45;color:var(--ink);white-space:pre;tab-size:2}
.br-subblock {margin-top:14px}
.br-subblock h3 {margin-bottom:8px}
@media(max-width:960px){
  .br-kpis{grid-template-columns:repeat(2,minmax(0,1fr))}
  .br-kpis .fr-ov-kpi{border-bottom:1px solid var(--border)}
  .br-kpis .fr-ov-kpi:nth-child(2n){border-right:0}
  .br-kpis .fr-ov-kpi:last-child{grid-column:1 / -1;border-right:0;border-bottom:0}
}
@media(max-width:600px){
  .br-kpis{grid-template-columns:1fr}
  .br-kpis .fr-ov-kpi{border-right:0;border-bottom:1px solid var(--border)}
  .br-kpis .fr-ov-kpi:last-child{grid-column:auto;border-bottom:0}
}
@media print {
  .br-json-pre{max-height:none;white-space:pre-wrap;word-break:break-word}
}
"""

_BRIDGE_METHOD_LABELS = {
    "external_contig_bridge": ("External Contig Bridge", "外部 Contig 跨桥"),
    "spanning_read_consensus": ("Spanning Read Consensus", "跨越读长共识跨桥"),
    "spanning_read_single": ("Single Spanning Read", "单条跨越读长跨桥"),
    "read_direct_bridge": ("Read Direct Bridge", "读长直接跨桥"),
}

_CIGAR_OP_RE = re.compile(r"(\d+)([=XMIDNSHP])")


def _bridge_method_label(code):
    key = str(code or "").strip()
    if key in _BRIDGE_METHOD_LABELS:
        return _BRIDGE_METHOD_LABELS[key]
    if not key:
        return ("Direct Bridge", "直接跨桥")
    return (key.replace("_", " ").title(), key)


def _bridge_ident(val):
    """Normalize bridge anchor identity (0..1 fraction or 0..100 percent) -> (pct_float, formatted_str)."""
    num = _finite_float(val)
    if num is None or num < 0:
        return None, "—"
    pct = num * 100.0 if num <= 1.0 else num
    pct = max(0.0, min(100.0, pct))
    return pct, f"{pct:.2f}%"


def _is_int(val):
    return isinstance(val, int) and not isinstance(val, bool)


def _fmt_int(val, suffix=""):
    if isinstance(val, bool) or val is None:
        return "—"
    try:
        n = int(val)
    except (TypeError, ValueError):
        return "—"
    return f"{n:,}{suffix}"


def _fmt_interval(pair_val):
    if isinstance(pair_val, (list, tuple)) and len(pair_val) == 2:
        a, b = pair_val
        if _is_int(a) and _is_int(b):
            return f"[{a:,}, {b:,})"
    return "—"


def _short_id(val, limit=28):
    s = str(val or "").strip()
    if not s:
        return "—"
    if len(s) <= limit:
        return s
    head = max(8, limit // 2 - 1)
    tail = max(6, limit - head - 1)
    return f"{s[:head]}…{s[-tail:]}"


def _clip_mode_badge(mode):
    if not mode:
        return ""
    m = str(mode).strip()
    tone = {
        "exact": "tone-ok",
        "tolerant_clip": "tone-info",
        "repeat_tail": "tone-warn",
    }.get(m, "tone-muted")
    return f' <span class="rt-badge {tone}">{esc(m)}</span>'


def _bridge_cigar_html(cigar):
    if not cigar or not isinstance(cigar, str):
        return '<span class="muted">—</span>'
    ops = _CIGAR_OP_RE.findall(cigar)
    if ops:
        totals = defaultdict(int)
        for n_str, op in ops:
            totals[op] += int(n_str)
        order = ("=", "M", "X", "I", "D", "S", "H", "N", "P")
        parts = [f"{op}{totals[op]:,}" for op in order if totals.get(op)]
        summary = f'{" ".join(parts)} ({len(ops)} ops)'
    else:
        summary = f"{len(cigar)} chars"
    if len(cigar) <= 32:
        return (
            f'<div class="br-cigar-ops" title="{esc(cigar)}">{esc(summary)}</div>'
            f'<div><code>{esc(cigar)}</code></div>'
        )
    preview = cigar[:26] + "…"
    return (
        f'<div class="br-cigar-ops" title="{esc(cigar)}">{esc(summary)}</div>'
        f'<details class="br-cigar-fold"><summary title="{esc(cigar)}"><code>{esc(preview)}</code></summary>'
        f'<code class="br-cigar-full">{esc(cigar)}</code></details>'
    )


def _anchor_inline_summary(anchor):
    if not isinstance(anchor, dict):
        return "—"
    bp_s = _fmt_int(anchor.get("bp"), " bp")
    _, id_s = _bridge_ident(anchor.get("identity"))
    mq_s = f"MAPQ {anchor['mapq']}" if _is_int(anchor.get("mapq")) else "MAPQ —"
    return f"{bp_s} / {id_s} / {mq_s}"


def _bridge_svg(source, left_anchor, right_anchor, gap_length, left_wing_len, right_wing_len):
    """Render a crisp, responsive inline SVG dual-anchor bridge schematic with zero label overlap."""
    width, height = 1120, 266
    y_top, h_top = 66, 24
    y_bot, h_bot = 166, 26

    # Schematic bounded horizontal slots (generous fixed pixel widths guarantee zero text collision)
    wing_l_x0, wing_l_x1 = 92.0, 206.0
    anc_l_x0, anc_l_x1 = 206.0, 446.0
    l_clip = left_anchor.get("clip") if isinstance(left_anchor, dict) else 0
    r_clip = right_anchor.get("clip") if isinstance(right_anchor, dict) else 0
    has_l_clip = isinstance(l_clip, int) and not isinstance(l_clip, bool) and l_clip > 0
    has_r_clip = isinstance(r_clip, int) and not isinstance(r_clip, bool) and r_clip > 0
    clip_w = 12.0
    cut_l_x = anc_l_x1 + (clip_w if has_l_clip else 0.0)
    cut_r_x = 714.0 - (clip_w if has_r_clip else 0.0)
    anc_r_x0, anc_r_x1 = 714.0, 954.0
    wing_r_x0, wing_r_x1 = 954.0, 1068.0
    mol_x0, mol_x1 = 148.0, 1012.0

    is_overlap = isinstance(gap_length, int) and not isinstance(gap_length, bool) and gap_length < 0
    is_zero = isinstance(gap_length, int) and not isinstance(gap_length, bool) and gap_length == 0
    fill_cls = "br-overlap-seg" if is_overlap else "br-fill-seg"
    rib_fill_cls = "br-rib-overlap" if is_overlap else "br-rib-fill"

    l_strand = (left_anchor or {}).get("strand") or source.get("strand") or "+"
    r_strand = (right_anchor or {}).get("strand") or source.get("strand") or "+"
    l_dir = "left" if l_strand == "-" else "right"
    r_dir = "left" if r_strand == "-" else "right"

    parts = [
        # Subtle horizontal track baselines
        f'<path class="svg-guide" d="M84,{y_top + h_top / 2:.1f} H1078 M84,{y_bot + h_bot / 2:.1f} H1078" stroke-dasharray="3 3" stroke-width="0.9"/>',
        # Left track row labels
        text(14, y_top + 11, "Flanks", cls="label"),
        text(14, y_top + 23, "目标侧翼", cls="br-sub-txt"),
        text(14, y_bot + 11, "Bridge", cls="label"),
        text(14, y_bot + 23, "跨桥分子", cls="br-sub-txt"),
    ]

    # --- Top track: Flanking wings + Left & Right Target Anchors ---
    lw_ok = _is_int(left_wing_len) and left_wing_len > 0
    rw_ok = _is_int(right_wing_len) and right_wing_len > 0
    lw_title = f"Left flanking wing ({_fmt_int(left_wing_len, ' bp')})" if lw_ok else "Left flanking wing"
    rw_title = f"Right flanking wing ({_fmt_int(right_wing_len, ' bp')})" if rw_ok else "Right flanking wing"
    parts.append(rect(wing_l_x0, y_top, wing_l_x1 - wing_l_x0, h_top, ORIGINAL, lw_title, cls="br-wing-outer", rx=3))
    parts.append(text((wing_l_x0 + wing_l_x1) / 2.0, y_top + 15.5, "L wing" + (f" · {bp_tick(left_wing_len).lstrip('+')}" if lw_ok else ""), "middle", "br-coord-txt"))
    parts.append(rect(wing_r_x0, y_top, wing_r_x1 - wing_r_x0, h_top, ORIGINAL, rw_title, cls="br-wing-outer", rx=3))
    parts.append(text((wing_r_x0 + wing_r_x1) / 2.0, y_top + 15.5, "R wing" + (f" · {bp_tick(right_wing_len).lstrip('+')}" if rw_ok else ""), "middle", "br-coord-txt"))

    # Original gap dashed void on top track between L cut and R cut
    void_label = "Homologous overlap" if is_overlap else "Gap region"
    parts.append(
        f'<rect x="{cut_l_x + 2:.2f}" y="{y_top + 2}" width="{max(4.0, cut_r_x - cut_l_x - 4):.2f}" '
        f'height="{h_top - 4}" rx="3" class="br-gap-void"><title>{esc(void_label)}</title></rect>'
    )
    parts.append(text((cut_l_x + cut_r_x) / 2.0, y_top + 15.5, void_label, "middle", "br-sub-txt"))

    # Connector ribbons between top (target) and bottom (source molecule)
    y1, y2 = y_top + h_top, y_bot
    ym = (y1 + y2) / 2.0

    def _conn_ribbon(a, b, c, d, cls_fill, cls_edge, title):
        path_fill = (
            f'<path class="{cls_fill}" d="M{a:.2f},{y1} H{b:.2f} C{b:.2f},{ym:.1f} {d:.2f},{ym:.1f} {d:.2f},{y2} '
            f'H{c:.2f} C{c:.2f},{ym:.1f} {a:.2f},{ym:.1f} {a:.2f},{y1} Z"><title>{esc(title)}</title></path>'
        )
        if not cls_edge:
            return path_fill
        path_edge = (
            f'<path class="{cls_edge}" d="M{a:.2f},{y1} C{a:.2f},{ym:.1f} {c:.2f},{ym:.1f} {c:.2f},{y2} '
            f'M{b:.2f},{y1} C{b:.2f},{ym:.1f} {d:.2f},{ym:.1f} {d:.2f},{y2}"/>'
        )
        return path_fill + path_edge

    l_rib_title = f"Left anchor alignment: {_anchor_inline_summary(left_anchor)}" if left_anchor else "Left anchor alignment"
    r_rib_title = f"Right anchor alignment: {_anchor_inline_summary(right_anchor)}" if right_anchor else "Right anchor alignment"
    parts.append(_conn_ribbon(anc_l_x0, anc_l_x1, anc_l_x0, anc_l_x1, "br-rib-l", "br-rib-l-edge", l_rib_title))
    parts.append(_conn_ribbon(anc_r_x0, anc_r_x1, anc_r_x0, anc_r_x1, "br-rib-r", "br-rib-r-edge", r_rib_title))

    # Bridged fill ribbon connecting L cut .. R cut
    if is_overlap:
        fill_title = f"Overlap trim: {abs(gap_length):,} bp"
    elif is_zero:
        fill_title = "Exact join: 0 bp"
    elif isinstance(gap_length, int) and not isinstance(gap_length, bool):
        fill_title = f"Bridged fill span: {gap_length:,} bp"
    else:
        fill_title = "Bridged span"
    parts.append(_conn_ribbon(cut_l_x, cut_r_x, cut_l_x, cut_r_x, rib_fill_cls, "", fill_title))

    # Left & Right Anchor blocks on top track
    if left_anchor:
        _, l_id_s = _bridge_ident(left_anchor.get("identity"))
        l_bp_s = _fmt_int(left_anchor.get("bp"), " bp")
        l_mq_s = f"MAPQ {left_anchor['mapq']}" if _is_int(left_anchor.get("mapq")) else "MAPQ —"
        l_tgt = _fmt_interval(left_anchor.get("target"))
        l_top_title = f"Left Anchor · {l_bp_s} · {l_id_s} · {l_mq_s} · strand {l_strand} · T {l_tgt}"
        parts.append(arrow_block(anc_l_x0, anc_l_x1, y_top, h_top, l_dir, LEFT, l_top_title, cls="br-anchor-l"))
        parts.append(text((anc_l_x0 + anc_l_x1) / 2.0, y_top + 15.5, f"L Anchor · {l_bp_s} ({l_id_s})", "middle", "br-seg-txt"))
        parts.append(text((anc_l_x0 + anc_l_x1) / 2.0, 32, f"Target {l_tgt}", "middle", "br-coord-txt"))
        parts.append(text((anc_l_x0 + anc_l_x1) / 2.0, 48, f"{l_mq_s} · strand {l_strand}", "middle", "br-sub-txt"))
        if has_l_clip:
            l_cm = left_anchor.get("clip_mode") or "clip"
            parts.append(rect(anc_l_x1, y_top + 3, clip_w, h_top - 6, "#d97706", f"Left clip: {l_clip:,} bp ({l_cm})", cls="br-clip-nub", rx=1.5))
    else:
        parts.append(rect(anc_l_x0, y_top, anc_l_x1 - anc_l_x0, h_top, LEFT, "Left anchor (coordinates not recorded)", cls="br-anchor-l", rx=3))
        parts.append(text((anc_l_x0 + anc_l_x1) / 2.0, y_top + 15.5, "L Anchor", "middle", "br-seg-txt"))
        parts.append(text((anc_l_x0 + anc_l_x1) / 2.0, 48, "Coordinates not recorded", "middle", "br-sub-txt"))

    if right_anchor:
        _, r_id_s = _bridge_ident(right_anchor.get("identity"))
        r_bp_s = _fmt_int(right_anchor.get("bp"), " bp")
        r_mq_s = f"MAPQ {right_anchor['mapq']}" if _is_int(right_anchor.get("mapq")) else "MAPQ —"
        r_tgt = _fmt_interval(right_anchor.get("target"))
        r_top_title = f"Right Anchor · {r_bp_s} · {r_id_s} · {r_mq_s} · strand {r_strand} · T {r_tgt}"
        parts.append(arrow_block(anc_r_x0, anc_r_x1, y_top, h_top, r_dir, RIGHT, r_top_title, cls="br-anchor-r"))
        parts.append(text((anc_r_x0 + anc_r_x1) / 2.0, y_top + 15.5, f"R Anchor · {r_bp_s} ({r_id_s})", "middle", "br-seg-txt"))
        parts.append(text((anc_r_x0 + anc_r_x1) / 2.0, 32, f"Target {r_tgt}", "middle", "br-coord-txt"))
        parts.append(text((anc_r_x0 + anc_r_x1) / 2.0, 48, f"{r_mq_s} · strand {r_strand}", "middle", "br-sub-txt"))
        if has_r_clip:
            r_cm = right_anchor.get("clip_mode") or "clip"
            parts.append(rect(cut_r_x, y_top + 3, clip_w, h_top - 6, "#d97706", f"Right clip: {r_clip:,} bp ({r_cm})", cls="br-clip-nub", rx=1.5))
    else:
        parts.append(rect(anc_r_x0, y_top, anc_r_x1 - anc_r_x0, h_top, RIGHT, "Right anchor (coordinates not recorded)", cls="br-anchor-r", rx=3))
        parts.append(text((anc_r_x0 + anc_r_x1) / 2.0, y_top + 15.5, "R Anchor", "middle", "br-seg-txt"))
        parts.append(text((anc_r_x0 + anc_r_x1) / 2.0, 48, "Coordinates not recorded", "middle", "br-sub-txt"))

    # --- Bottom track: Source Bridging Molecule ---
    src_id_full = str(source.get("id") or "Bridging molecule")
    src_plat = str(source.get("platform") or "")
    src_strand = str(source.get("strand") or "")
    src_meta = ", ".join(p for p in (src_plat, f"strand {src_strand}" if src_strand else "") if p)
    mol_title = f"Source molecule: {src_id_full}" + (f" ({src_meta})" if src_meta else "")
    parts.append(
        f'<rect x="{mol_x0:.1f}" y="{y_bot}" width="{mol_x1 - mol_x0:.1f}" height="{h_bot}" rx="6" class="br-mol-bar">'
        f'<title>{esc(mol_title)}</title></rect>'
    )
    # Left & Right Anchor segments on source molecule bar
    parts.append(arrow_block(anc_l_x0, anc_l_x1, y_bot + 2, h_bot - 4, l_dir, LEFT, l_rib_title, cls="br-anchor-l"))
    parts.append(arrow_block(anc_r_x0, anc_r_x1, y_bot + 2, h_bot - 4, r_dir, RIGHT, r_rib_title, cls="br-anchor-r"))
    if has_l_clip:
        parts.append(rect(anc_l_x1, y_bot + 4, clip_w, h_bot - 8, "#d97706", f"Left clip: {l_clip:,} bp", cls="br-clip-nub", rx=1.5))
    if has_r_clip:
        parts.append(rect(cut_r_x, y_bot + 4, clip_w, h_bot - 8, "#d97706", f"Right clip: {r_clip:,} bp", cls="br-clip-nub", rx=1.5))

    # Bridged fill bar on source molecule connecting L cut -> R cut
    parts.append(rect(cut_l_x, y_bot + 2, max(6.0, cut_r_x - cut_l_x), h_bot - 4, BRIDGE, fill_title, cls=fill_cls, rx=2))
    if is_overlap:
        bar_lbl = f"Overlap -{abs(gap_length):,} bp"
        center_pill = svg_pill((cut_l_x + cut_r_x) / 2.0, ym, f"Overlap trim · {abs(gap_length):,} bp", bg_cls="br-overlap-pill-bg", txt_cls="br-overlap-pill-txt")
    elif is_zero:
        bar_lbl = "0 bp"
        center_pill = svg_pill((cut_l_x + cut_r_x) / 2.0, ym, "Exact join · 0 bp")
    elif isinstance(gap_length, int) and not isinstance(gap_length, bool):
        bar_lbl = f"+{gap_length:,} bp"
        center_pill = svg_pill((cut_l_x + cut_r_x) / 2.0, ym, f"Bridged fill · {gap_length:,} bp")
    else:
        bar_lbl = "Bridge"
        center_pill = svg_pill((cut_l_x + cut_r_x) / 2.0, ym, "Bridged span")
    parts.append(text((cut_l_x + cut_r_x) / 2.0, y_bot + 16.5, bar_lbl, "middle", "br-seg-txt"))
    parts.append(center_pill)

    # Strand labels inside source molecule anchor blocks
    parts.append(text((anc_l_x0 + anc_l_x1) / 2.0, y_bot + 16.5, f"L ({l_strand})", "middle", "br-seg-txt"))
    parts.append(text((anc_r_x0 + anc_r_x1) / 2.0, y_bot + 16.5, f"R ({r_strand})", "middle", "br-seg-txt"))

    # Cut position vertical markers spanning top track -> bottom track
    l_cut_val = (left_anchor or {}).get("cut")
    r_cut_val = (right_anchor or {}).get("cut")
    l_cut_lbl = f"L cut {l_cut_val:,}" if isinstance(l_cut_val, int) and not isinstance(l_cut_val, bool) else "L cut"
    r_cut_lbl = f"R cut {r_cut_val:,}" if isinstance(r_cut_val, int) and not isinstance(r_cut_val, bool) else "R cut"
    for cx, lbl, anchor_align, tx_off in (
        (cut_l_x, l_cut_lbl, "end", -6.0),
        (cut_r_x, r_cut_lbl, "start", 6.0),
    ):
        parts.append(
            f'<g><title>{esc(lbl)}</title>'
            f'<path class="br-cut-line" d="M{cx:.2f},{y_top - 4} V{y_bot + h_bot + 28}"/>'
            f'<polygon class="br-cut-tri" points="{cx - 3.5:.2f},{y_top - 6} {cx + 3.5:.2f},{y_top - 6} {cx:.2f},{y_top - 1}"/>'
            f'<polygon class="br-cut-tri" points="{cx - 3.5:.2f},{y_bot + h_bot + 6} {cx + 3.5:.2f},{y_bot + h_bot + 6} {cx:.2f},{y_bot + h_bot + 1}"/>'
            f'{text(cx + tx_off, y_bot + h_bot + 36, lbl, anchor_align, "br-cut-tag")}'
            f'</g>'
        )

    # Bottom query ranges (row 1: y=208), cut tags (row 2: y=228), source ID (row 3: y=248)
    l_qry = _fmt_interval((left_anchor or {}).get("query"))
    r_qry = _fmt_interval((right_anchor or {}).get("query"))
    if l_qry != "—":
        parts.append(text((anc_l_x0 + anc_l_x1) / 2.0, y_bot + h_bot + 16, f"Query {l_qry}", "middle", "br-coord-txt"))
    if r_qry != "—":
        parts.append(text((anc_r_x0 + anc_r_x1) / 2.0, y_bot + h_bot + 16, f"Query {r_qry}", "middle", "br-coord-txt"))
    src_caption = _short_id(src_id_full, 28)
    if src_plat:
        src_caption = f"{src_caption} ({src_plat})"
    parts.append(
        f'<g><title>{esc(mol_title)}</title>'
        f'{text((cut_l_x + cut_r_x) / 2.0, y_bot + h_bot + 56, src_caption, "middle", "br-coord-txt")}'
        f'</g>'
    )
    if left_anchor is None and right_anchor is None:
        parts.append(text((cut_l_x + cut_r_x) / 2.0, y_top - 16, "Anchor coordinates not recorded", "middle", "br-sub-txt"))

    return svg("DirectBridge dual-anchor alignment schematic", height, parts, width=width)


def _bridge_anchor_table(left_anchor, right_anchor):
    rows = []
    for side_key, side_lbl, dot_cls, anchor in (
        ("L", "Left (L)", "is-l", left_anchor),
        ("R", "Right (R)", "is-r", right_anchor),
    ):
        if not isinstance(anchor, dict):
            continue
        _, id_s = _bridge_ident(anchor.get("identity"))
        clip_v = anchor.get("clip")
        clip_txt = _fmt_int(clip_v, " bp") if clip_v is not None else "—"
        clip_html = f'<span class="mono">{esc(clip_txt)}</span>{_clip_mode_badge(anchor.get("clip_mode"))}'
        strand_v = anchor.get("strand") or "—"
        rows.append((
            f'<span class="br-side-pill"><i class="br-side-dot {dot_cls}"></i>{esc(side_lbl)}</span>',
            f'<span class="mono">{esc(_fmt_int(anchor.get("bp"), " bp"))}</span>',
            f'<span class="mono">{esc(id_s)}</span>',
            f'<span class="mono">{esc(_fmt_int(anchor.get("mapq")))}</span>',
            f'<span class="mono">{esc(str(strand_v))}</span>',
            clip_html,
            f'<span class="mono">{esc(_fmt_int(anchor.get("cut")))}</span>',
            f'<span class="mono">{esc(_fmt_interval(anchor.get("query")))}</span>',
            f'<span class="mono">{esc(_fmt_interval(anchor.get("target")))}</span>',
            _bridge_cigar_html(anchor.get("cigar")),
        ))
    if not rows:
        return (
            '<p class="note">No per-anchor alignment coordinates recorded in bridge evidence. '
            '<span class="bilingual-zh">/ 跨桥证据中未记录单翼比对坐标。</span></p>'
        )
    headers = [
        'Side <span class="bilingual-zh">/ 侧翼</span>',
        'Anchor <span class="bilingual-zh">/ 长度</span>',
        'Identity <span class="bilingual-zh">/ 一致性</span>',
        'MAPQ',
        'Strand <span class="bilingual-zh">/ 链向</span>',
        'Clip &amp; Mode <span class="bilingual-zh">/ 裁剪</span>',
        'Cut <span class="bilingual-zh">/ 切点</span>',
        'Query [s, e)',
        'Target [s, e)',
        'CIGAR Summary <span class="bilingual-zh">/ 比对摘要</span>',
    ]
    return table(headers, rows, raw_cols=tuple(range(len(headers))), cls="br-tbl")


def _bridge_candidates_table(candidates, *, selected_id=None, default_status="Not selected / 未采用"):
    rows = []
    for cand in candidates:
        if not isinstance(cand, dict):
            continue
        cid = str(cand.get("id") or "—")
        plat = str(cand.get("platform") or "—")
        length_s = _fmt_int(cand.get("length"), " bp")
        strand_s = str(cand.get("strand") or "—")
        c_anchors = cand.get("anchors") if isinstance(cand.get("anchors"), list) else []
        la = c_anchors[0] if len(c_anchors) >= 1 and isinstance(c_anchors[0], dict) else None
        ra = c_anchors[1] if len(c_anchors) >= 2 and isinstance(c_anchors[1], dict) else None
        notes = []
        if selected_id and cid == selected_id:
            status_html = '<span class="rt-badge tone-ok">Selected / 已采用</span>'
        elif cand.get("status"):
            status_html = f'<span class="rt-badge tone-info">{esc(str(cand["status"]))}</span>'
        else:
            status_html = f'<span class="rt-badge tone-muted">{esc(default_status)}</span>'
        if cand.get("note"):
            notes.append(str(cand["note"]))
        elif cand.get("reason"):
            notes.append(str(cand["reason"]))
        if isinstance(cand.get("source_called_ppm"), int) and not isinstance(cand.get("source_called_ppm"), bool):
            notes.append(f"called {cand['source_called_ppm'] / 10000:.2f}%")
        if isinstance(cand.get("length"), int) and cand["length"] < 0:
            notes.append("overlap")
        note_html = f' <span class="muted">{" · ".join(esc(n) for n in notes)}</span>' if notes else ""
        rows.append((
            f'<code>{esc(cid)}</code>',
            f'<span class="rt-badge tone-neutral">{esc(plat)}</span>' if plat != "—" else '<span class="muted">—</span>',
            f'<span class="mono">{esc(length_s)}</span>',
            f'<span class="mono">{esc(strand_s)}</span>',
            f'<span class="mono">{esc(_anchor_inline_summary(la))}</span>',
            f'<span class="mono">{esc(_anchor_inline_summary(ra))}</span>',
            status_html + note_html,
        ))
    if not rows:
        return ""
    headers = [
        'Candidate ID <span class="bilingual-zh">/ 候选分子</span>',
        'Platform <span class="bilingual-zh">/ 平台</span>',
        'Length <span class="bilingual-zh">/ 跨桥长度</span>',
        'Strand <span class="bilingual-zh">/ 链向</span>',
        'Left Anchor (bp / id / MAPQ)',
        'Right Anchor (bp / id / MAPQ)',
        'Status &amp; Note <span class="bilingual-zh">/ 状态与备注</span>',
    ]
    return table(headers, rows, raw_cols=tuple(range(len(headers))), cls="br-tbl")


def _bridge_clusters_table(clusters):
    rows = []
    for idx, cl in enumerate(clusters, 1):
        if not isinstance(cl, dict):
            continue
        lengths = [x for x in (cl.get("lengths") or []) if isinstance(x, int) and not isinstance(x, bool)]
        mols = [str(m) for m in (cl.get("molecules") or cl.get("molecule_ids") or []) if m is not None]
        if lengths:
            span_s = f"{min(lengths):,} bp" if min(lengths) == max(lengths) else f"{min(lengths):,} – {max(lengths):,} bp"
        else:
            span_s = _fmt_int(cl.get("length"), " bp")
        votes = len(lengths) or len(mols) or cl.get("votes")
        mol_preview = ", ".join(mols[:4]) + (f" (+{len(mols) - 4})" if len(mols) > 4 else "")
        rows.append((
            f'<span class="mono">#{idx}</span>',
            f'<span class="mono">{esc(span_s)}</span>',
            f'<span class="mono">{esc(_fmt_int(votes))}</span>',
            f'<code>{esc(mol_preview or "—")}</code>',
        ))
    if not rows:
        return ""
    headers = [
        'Cluster <span class="bilingual-zh">/ 簇</span>',
        'Length Range <span class="bilingual-zh">/ 长度范围</span>',
        'Votes <span class="bilingual-zh">/ 支持数</span>',
        'Molecules <span class="bilingual-zh">/ 读长</span>',
    ]
    return table(headers, rows, raw_cols=tuple(range(len(headers))), cls="br-tbl")


def render_bridge(result):
    """Render a self-contained, CSP-safe (zero-JS) visual HTML + SVG report for DirectBridge closures."""
    evidence = result.get("bridge") if isinstance(result.get("bridge"), dict) else {}
    final_seq = str(result.get("final_sequence") or "")
    safe_final = bool(re.fullmatch(r"[\w.\-+]+\.final\.fa", final_seq))
    raw_name = final_seq[:-9] if safe_final else (final_seq or "DirectBridge")
    display_title, sub_id = format_display_title(raw_name)

    bridge_method = str(evidence.get("bridge_method") or result.get("bridge_method") or "direct_bridge")
    method_en, method_zh = _bridge_method_label(bridge_method)
    confidence_tier = str(evidence.get("confidence_tier") or result.get("confidence_tier") or "")
    polish_method = str(evidence.get("polish_method") or "")
    selection_reason = str(evidence.get("selection_reason") or result.get("selection_reason") or "")
    support_reads = evidence.get("support_reads", result.get("support_reads"))

    source = evidence.get("source") if isinstance(evidence.get("source"), dict) else {}
    anchors = source.get("anchors") if isinstance(source.get("anchors"), list) else []
    left_anchor = anchors[0] if len(anchors) >= 1 and isinstance(anchors[0], dict) else None
    right_anchor = anchors[1] if len(anchors) >= 2 and isinstance(anchors[1], dict) else None

    gap_length = result.get("gap_length")
    if gap_length is None:
        gap_length = source.get("length")
    if gap_length is None and isinstance(result.get("junction"), dict):
        gap_length = result["junction"].get("gap_length")

    families_list = result.get("families") if isinstance(result.get("families"), list) else []
    fam_map = {f["key"]: f for f in families_list if isinstance(f, dict) and "key" in f}
    left_wing_len = None
    right_wing_len = None
    if "L" in fam_map and (fam_map["L"].get("versions") or []):
        left_wing_len = fam_map["L"]["versions"][0].get("length")
    if "R" in fam_map and (fam_map["R"].get("versions") or []):
        right_wing_len = fam_map["R"]["versions"][0].get("length")

    alternatives = [c for c in (evidence.get("alternative_candidates") or []) if isinstance(c, dict)]
    alt_clusters = [c for c in (evidence.get("alternative_clusters") or []) if isinstance(c, dict)]
    supporting_mols = [c for c in (evidence.get("supporting_molecules") or []) if isinstance(c, dict)]
    competing_gaps = [str(g) for g in (evidence.get("competing_gaps") or []) if g is not None]
    assessment = evidence.get("assessment") if isinstance(evidence.get("assessment"), dict) else None

    # --- Header & Status Banner ---
    if isinstance(gap_length, int) and not isinstance(gap_length, bool):
        if gap_length < 0:
            gap_display = f"{gap_length:,} bp"
            gap_mode_html = f'Overlap trim ({abs(gap_length):,} bp) <span class="bilingual-zh">/ 重叠裁剪</span>'
        elif gap_length == 0:
            gap_display = "0 bp"
            gap_mode_html = 'Exact join <span class="bilingual-zh">/ 精确衔接</span>'
        else:
            gap_display = f"{gap_length:,} bp"
            gap_mode_html = 'Gap fill <span class="bilingual-zh">/ 缺口填补</span>'
    else:
        gap_display = "—"
        gap_mode_html = 'DirectBridge <span class="bilingual-zh">/ 直接跨桥</span>'

    banner_badges = [
        f'<span class="rt-badge tone-info"><code>{esc(bridge_method)}</code></span>',
        f'<span class="rt-badge tone-ok">{esc(method_en)} / {esc(method_zh)}</span>',
    ]
    if confidence_tier:
        banner_badges.append(f'<span class="rt-badge tone-neutral">{esc(confidence_tier)}</span>')
    if polish_method:
        banner_badges.append(f'<span class="rt-badge tone-neutral">polish: {esc(polish_method)}</span>')
    if isinstance(support_reads, int) and not isinstance(support_reads, bool) and support_reads > 0:
        banner_badges.append(f'<span class="rt-badge tone-ok">{support_reads:,} support read{"s" if support_reads != 1 else ""}</span>')

    src_items = []
    if source.get("id") is not None:
        src_items.append(f'<span>Source <span class="bilingual-zh">/ 跨桥分子</span>: <code>{esc(str(source["id"]))}</code></span>')
    if source.get("platform"):
        src_items.append(f'<span>Platform <span class="bilingual-zh">/ 平台</span>: <b>{esc(str(source["platform"]))}</b></span>')
    if source.get("strand"):
        src_items.append(f'<span>Strand <span class="bilingual-zh">/ 链向</span>: <b>{esc(str(source["strand"]))}</b></span>')
    if source.get("molecule_length") is not None:
        src_items.append(f'<span>Molecule length <span class="bilingual-zh">/ 分子长度</span>: <b>{esc(_fmt_int(source.get("molecule_length"), " bp"))}</b></span>')
    elif source.get("length") is not None:
        src_items.append(f'<span>Bridged span <span class="bilingual-zh">/ 跨桥长度</span>: <b>{esc(_fmt_int(source.get("length"), " bp"))}</b></span>')
    if _is_int(source.get("start")) and _is_int(source.get("end")):
        src_items.append(f'<span>Source interval <span class="bilingual-zh">/ 分子区间</span>: <b>[{source["start"]:,}, {source["end"]:,})</b></span>')
    if _is_int(source.get("source_called_ppm")):
        src_items.append(f'<span>Called bases: <b>{source["source_called_ppm"] / 10000:.2f}%</b></span>')
    rt_obj = result.get("runtime") if isinstance(result.get("runtime"), dict) else {}
    rt_total = _finite_float(rt_obj.get("total_s"))
    if rt_total is not None and rt_total >= 0:
        src_items.append(f'<span>Runtime <span class="bilingual-zh">/ 耗时</span>: <b>{esc(fmt_duration(rt_total))}</b></span>')

    banner_html = (
        '<div class="br-banner">'
        f'<div class="br-banner-top"><div class="br-banner-badges">{"".join(banner_badges)}</div>'
        f'<span class="br-banner-span">{esc(gap_display)}</span></div>'
        + (
            f'<div class="br-banner-reason"><strong>Selection reason <span class="bilingual-zh">/ 选择依据</span>:</strong> {esc(selection_reason)}</div>'
            if selection_reason
            else ""
        )
        + (f'<div class="br-source-strip">{"".join(src_items)}</div>' if src_items else "")
        + '</div>'
    )

    # --- KPI Summary Strip (5 cards) ---
    l_pct, l_id_s = _bridge_ident((left_anchor or {}).get("identity"))
    r_pct, r_id_s = _bridge_ident((right_anchor or {}).get("identity"))
    l_bp_s = _fmt_int((left_anchor or {}).get("bp"), " bp")
    r_bp_s = _fmt_int((right_anchor or {}).get("bp"), " bp")
    l_mq_s = f"MAPQ {left_anchor['mapq']}" if _is_int((left_anchor or {}).get("mapq")) else "MAPQ —"
    r_mq_s = f"MAPQ {right_anchor['mapq']}" if _is_int((right_anchor or {}).get("mapq")) else "MAPQ —"

    kpi1 = (
        '<div class="fr-ov-kpi is-ok">'
        f'<span>Bridge Length <span class="bilingual-zh">/ 跨桥长度</span> <b>{esc(gap_display)}</b></span>'
        f'<div class="fr-ov-sub"><span class="fr-ov-sub-ok">{gap_mode_html}</span></div>'
        '</div>'
    )
    kpi2 = (
        '<div class="fr-ov-kpi is-l">'
        f'<span>Left Anchor <span class="bilingual-zh">/ 左侧锚定</span> <b>{esc(l_bp_s)}</b></span>'
        f'<div class="fr-ov-sub"><b>{esc(l_id_s)}</b><span class="fr-ov-sub-muted">{esc(l_mq_s)}</span></div>'
        + (
            f'<div class="fr-lr-track" aria-hidden="true"><span class="fr-lr-seg-l" style="width:{l_pct:.1f}%"></span></div>'
            if l_pct is not None
            else ""
        )
        + '</div>'
    )
    kpi3 = (
        '<div class="fr-ov-kpi is-r">'
        f'<span>Right Anchor <span class="bilingual-zh">/ 右侧锚定</span> <b>{esc(r_bp_s)}</b></span>'
        f'<div class="fr-ov-sub"><b>{esc(r_id_s)}</b><span class="fr-ov-sub-muted">{esc(r_mq_s)}</span></div>'
        + (
            f'<div class="fr-lr-track" aria-hidden="true"><span class="fr-lr-seg-r" style="width:{r_pct:.1f}%"></span></div>'
            if r_pct is not None
            else ""
        )
        + '</div>'
    )
    alt_count = len(alternatives)
    alt_sub_parts = []
    if alt_clusters:
        alt_sub_parts.append(f"{len(alt_clusters)} alt cluster{'s' if len(alt_clusters) != 1 else ''}")
    if competing_gaps:
        alt_sub_parts.append(f"{len(competing_gaps)} competing gap{'s' if len(competing_gaps) != 1 else ''}")
    if not alt_sub_parts:
        alt_sub_parts.append("Unique winner / 唯一胜出" if alt_count == 0 else f"{alt_count} non-selected / 未采用")
    kpi4 = (
        '<div class="fr-ov-kpi">'
        f'<span>Alternative Candidates <span class="bilingual-zh">/ 备选数量</span> <b>{alt_count:,}</b></span>'
        f'<div class="fr-ov-sub"><span class="fr-ov-sub-muted">{esc(" · ".join(alt_sub_parts))}</span></div>'
        '</div>'
    )
    kpi5 = (
        '<div class="fr-ov-kpi">'
        f'<span>Bridge Method <span class="bilingual-zh">/ 跨桥方式</span> <b class="br-method-val">{esc(bridge_method)}</b></span>'
        f'<div class="fr-ov-sub"><span class="fr-ov-sub-muted">{esc(confidence_tier or method_zh)}</span></div>'
        '</div>'
    )
    kpi_strip = f'<div class="br-kpis">{kpi1}{kpi2}{kpi3}{kpi4}{kpi5}</div>'

    # --- Inline SVG Dual-Anchor Bridge Schematic ---
    has_clip_legend = any(
        _is_int((anc or {}).get("clip")) and anc["clip"] > 0
        for anc in (left_anchor, right_anchor)
    )
    clip_leg_html = (
        '<span class="fr-leg-item"><span class="br-swatch-clip"></span>Clip / 裁剪</span>'
        if has_clip_legend
        else ""
    )
    svg_legend = (
        '<div class="fr-legend">'
        '<span class="fr-leg-item"><span class="fr-swatch is-orig"></span>Flanking wing / 原始侧翼</span>'
        '<span class="fr-leg-item"><span class="fr-swatch is-l"></span>Left anchor / 左锚定</span>'
        '<span class="fr-leg-item"><span class="fr-swatch is-bridge"></span>Bridged fill / 跨桥填补</span>'
        '<span class="fr-leg-item"><span class="fr-swatch is-r"></span>Right anchor / 右锚定</span>'
        f'{clip_leg_html}'
        '<span class="fr-leg-item"><span class="br-swatch-cut"></span>Cut site / 切点</span>'
        '<span class="fr-leg-item"><span class="br-swatch-mol"></span>Source molecule / 跨桥分子</span>'
        '</div>'
    )
    schematic_svg = _bridge_svg(source, left_anchor, right_anchor, gap_length, left_wing_len, right_wing_len)
    overview_section = (
        '<section class="chapter" id="fr-overview">'
        '<div class="section-title"><div class="section-head-left">'
        '<h2>Overview <span class="bilingual-zh">/ 总览</span></h2>'
        '</div></div>'
        '<div class="chapter-body">'
        f'{banner_html}{kpi_strip}'
        '<div class="br-svg-box">'
        f'<div class="ov-sub-head"><div class="ov-sub-left"><h3>Dual-Anchor Bridge Schematic <span class="bilingual-zh">/ 双翼跨桥示意图</span></h3></div>{svg_legend}</div>'
        f'<div class="scene">{schematic_svg}</div>'
        '</div></div></section>'
    )

    sections = [overview_section]
    sec_no = 1

    # --- Chapter 01: Dual-Anchor Details ---
    anchor_body = _bridge_anchor_table(left_anchor, right_anchor)
    sections.append(
        chapter(
            sec_no,
            'Dual-Anchor Alignment Details <span class="bilingual-zh">/ 双翼锚定详情</span>',
            anchor_body,
        )
    )
    sec_no += 1

    # --- Chapter 02 (optional): Alternative Candidates & Read Support / Assessment ---
    alt_blocks = []
    if assessment:
        dec = str(assessment.get("decision") or "—")
        dec_tone = "tone-ok" if dec == "pass" else "tone-warn"
        a_items = [
            f'<span class="rt-badge {dec_tone}">Assessment: {esc(dec)}</span>',
        ]
        if assessment.get("policy"):
            a_items.append(f'<span>Policy: <b>{esc(str(assessment["policy"]))}</b></span>')
        if assessment.get("winner_votes") is not None and assessment.get("positive_voters") is not None:
            a_items.append(f'<span>Votes: <b>{esc(_fmt_int(assessment["winner_votes"]))}/{esc(_fmt_int(assessment["positive_voters"]))}</b></span>')
        if assessment.get("best_paired_mapq") is not None:
            a_items.append(f'<span>Best paired MAPQ: <b>{esc(_fmt_int(assessment["best_paired_mapq"]))}</b></span>')
        if assessment.get("reason"):
            a_items.append(f'<span>Reason: <code>{esc(str(assessment["reason"]))}</code></span>')
        alt_blocks.append(f'<div class="br-assess-strip">{"".join(a_items)}</div>')

    if alternatives:
        alt_blocks.append(
            f'<div class="br-subblock"><h3>Alternative Candidates ({len(alternatives)}) <span class="bilingual-zh">/ 备选跨桥候选</span></h3>'
            + _bridge_candidates_table(alternatives, default_status="Alternative / 备选")
            + '</div>'
        )
    if supporting_mols:
        alt_blocks.append(
            f'<div class="br-subblock"><h3>Supporting Molecules ({len(supporting_mols)}) <span class="bilingual-zh">/ 支持跨桥读长</span></h3>'
            + _bridge_candidates_table(supporting_mols, selected_id=str(source.get("id") or ""), default_status="Support / 支持")
            + '</div>'
        )
    if alt_clusters:
        alt_blocks.append(
            f'<div class="br-subblock"><h3>Alternative Length Clusters ({len(alt_clusters)}) <span class="bilingual-zh">/ 备选长度簇</span></h3>'
            + _bridge_clusters_table(alt_clusters)
            + '</div>'
        )
    if competing_gaps:
        alt_blocks.append(
            '<p class="note">Competing gaps sharing this contig <span class="bilingual-zh">/ 共享该 Contig 的竞争缺口</span>: '
            + ", ".join(f"<code>{esc(g)}</code>" for g in competing_gaps)
            + '</p>'
        )

    if alt_blocks:
        sections.append(
            chapter(
                sec_no,
                'Alternative Candidates &amp; Supporting Evidence <span class="bilingual-zh">/ 双翼证据与备选</span>',
                "".join(alt_blocks),
            )
        )
        sec_no += 1

    # --- Final Chapter: Evidence & Provenance (Raw JSON drawer + Sequence history + Artifacts) ---
    raw_json_str = json.dumps(evidence, indent=2, default=str)
    drawers = [
        drawer(
            'Raw Bridge Evidence JSON / 原始跨桥证据 JSON',
            f'<pre class="br-json-pre">{esc(raw_json_str)}</pre>',
            count=len(evidence),
        )
    ]

    if fam_map:
        history = [
            (
                s,
                f"v{v.get('number', 0)}",
                _fmt_int(v.get("length"), " bp"),
                f'<span class="hash hash-short" title="{esc(str(v.get("sha256") or ""))}">{esc(str(v.get("sha256") or "—"))}</span>',
            )
            for s in ("L", "R")
            if s in fam_map
            for v in (fam_map[s].get("versions") or [])
            if isinstance(v, dict)
        ]
        if history:
            drawers.append(
                drawer(
                    'Sequence History &amp; SHA-256 <span class="bilingual-zh">/ 序列版本与校验值</span>',
                    table(
                        ['Family / 侧别', 'Version / 版本', 'Length / 长度', 'SHA-256'],
                        history,
                        raw_cols=(3,),
                        cls="hist-tbl",
                    ),
                    count=len(history),
                )
            )

    links = ([final_seq] if safe_final else []) + [
        "process.agp",
        "family-components.fa",
        "family-result.json",
        "families.json",
    ]
    ev_artifacts = result.get("evidence_artifacts")
    if result.get("connection_diagnostics") or (isinstance(ev_artifacts, dict) and "connection-diagnostics.json" in ev_artifacts.values()):
        links.append("connection-diagnostics.json")
    if result.get("junction"):
        links.append("junction-evidence.json")
    drawers.append(
        drawer(
            'Artifacts &amp; Provenance <span class="bilingual-zh">/ 输出文件与溯源</span>',
            '<nav class="links" aria-label="Artifacts">'
            + "".join(f'<a href="{esc(quote(link))}">{esc(link)}</a>' for link in links)
            + "</nav>",
            count=len(links),
        )
    )
    sections.append(
        chapter(
            sec_no,
            'Evidence &amp; Provenance <span class="bilingual-zh">/ 证据与溯源</span>',
            "".join(drawers),
        )
    )

    brand_icon = degap_logo_html(24)
    raw_time = (
        result.get("generated_at")
        or result.get("finished_at")
        or result.get("timestamp")
        or rt_obj.get("ended_at")
        or rt_obj.get("end_time")
    )
    current_time = str(raw_time).strip() if raw_time else datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    header_time = current_time.replace("T", " ")[:16]
    time_html = f'<time class="degap-time" datetime="{esc(current_time)}" title="{esc(current_time)}">{esc(header_time)}</time>'
    title_target = final_seq or display_title
    heading_proj = f'<span class="degap-heading-project" title="Closed · {esc(title_target)}">Closed · {esc(title_target)}</span>'
    status_plate = '<span class="fr-status-plate is-closed">DirectBridge · 已闭合</span>'
    footer_id = f" · {esc(sub_id)}" if sub_id else ""

    return f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>DEGAP DirectBridge Report: {esc(title_target)}</title><style>{report_css(CSS + _BRIDGE_CSS)}</style></head>
<body><header class="degap-topbar"><div class="degap-topbar-inner"><div class="degap-topbar-left">{brand_icon}<h1><span class="degap-heading-prefix">DEGAP (GapFiller) Report: </span>{heading_proj}</h1>{status_plate}</div><div class="degap-topbar-right">{time_html}</div></div></header>
<main class="sheet">
{"".join(sections)}
<footer>DEGAP · DirectBridge gap closure report / 直接跨桥闭合报告{footer_id}</footer>
</main></body></html>"""
