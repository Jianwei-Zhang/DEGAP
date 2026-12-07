"""Experimental whole-library routing; shadow never changes the evidence pool."""

from bisect import bisect_left
from collections import Counter
from contextlib import ExitStack
from itertools import groupby
import gzip
import json
import math
import os
from pathlib import Path
import re
import shutil
from statistics import median
import subprocess
import tempfile

from FamilyTools import content_hash
from ReadStore import FaiReadStore, iter_fasta_range

SCHEMA = "degap.read-subtraction.v1"
BIN = 10_000


def targets(path):
    lengths, gaps = {}, {}
    # A chromosome may occupy a single unwrapped line. Do not allocate it.
    name = None
    beginning = True
    with open(path, "rb") as stream:
        while block := stream.readline(1 << 20):
            if beginning and block.startswith(b">"):
                if not block.endswith(b"\n") and len(block) == 1 << 20:
                    raise ValueError("Oversized reference header")
                name = block[1:].split()[0].decode()
                if name in lengths:
                    raise ValueError("Duplicate baseline target: " + name)
                lengths[name], gaps[name] = 0, []
            else:
                seq = block.rstrip(b"\r\n")
                if name is None or re.search(rb"\s", seq):
                    raise ValueError("Invalid baseline FASTA")
                pos = lengths[name]
                for match in re.finditer(b"[Nn]+", seq):
                    lo, hi = pos + match.start(), pos + match.end()
                    if gaps[name] and gaps[name][-1][1] == lo:
                        lo = gaps[name].pop()[0]
                    gaps[name].append((lo, hi))
                lengths[name] += len(seq)
            beginning = block.endswith(b"\n")
    if not lengths:
        raise ValueError("Empty baseline")
    return lengths, gaps


def paf(path):
    with open(path) as stream:
        for line in stream:
            f = line.rstrip().split("\t")
            q, ql, qs, qe, strand, t, tl, ts, te, _, _, mq = f[:12]
            tags = {}
            for tag in f[12:]:
                k, typ, v = tag.split(":", 2)
                if k in tags:
                    raise ValueError("Duplicate PAF tag: " + k)
                tags[k] = int(v) if typ == "i" else float(v) if typ == "f" else v
            yield dict(
                q=q,
                ql=int(ql),
                qs=int(qs),
                qe=int(qe),
                strand=strand,
                t=t,
                tl=int(tl),
                ts=int(ts),
                te=int(te),
                mq=int(mq),
                tags=tags,
            )


def _valid(r, lengths):
    return (
        lengths.get(r["t"]) == r["tl"]
        and 0 <= r["ts"] < r["te"] <= r["tl"]
        and 0 <= r["qs"] < r["qe"] <= r["ql"]
        and r["strand"] in ("+", "-")
        and 0 <= r["mq"] <= 255
    )


def _weighted_median(histogram):
    """Exact order statistics without a Python float allocation per primary read."""
    n = sum(histogram.values())
    seen = 0
    middle = []
    for value, weight in sorted(histogram.items()):
        for rank in ((n - 1) // 2, n // 2):
            if seen <= rank < seen + weight:
                middle.append(value)
        seen += weight
        if len(middle) == 2:
            return sum(middle) / 2
    return 0.0


def context(baseline, alignments):
    lengths, gaps = targets(baseline)
    bins = {t: [0] * ((n + BIN - 1) // BIN) for t, n in lengths.items()}
    dvs = Counter()
    for r in paf(alignments):
        if not _valid(r, lengths):
            raise ValueError("Invalid alignment coordinates/target: " + r["q"])
        if r["tags"].get("tp") != "P":
            continue
        t, lo, hi = r["t"], r["ts"], r["te"]
        for i in range(lo // BIN, (hi - 1) // BIN + 1):
            bins[t][i] += min(hi, (i + 1) * BIN) - max(lo, i * BIN)
        dv = r["tags"].get("dv")
        if dv is not None and 0 <= dv <= 1:
            dvs[dv] += 1
    for t, depths in bins.items():
        for i, n in enumerate(depths):
            depths[i] = n / min(BIN, lengths[t] - i * BIN)
    genome = median([d for depths in bins.values() for d in depths if d] or [0])
    summary, protected = {}, {}
    for t, depths in bins.items():
        nz = [v for v in depths if v]
        m = median(nz) if nz else genome
        mask = bytearray(lengths[t] < 200_000 or v > 1.5 * m or v < 0.5 * m or not m for v in depths)
        protected[t] = mask
        summary[t] = dict(
            median=m, mad=median([abs(v - m) for v in nz] or [0]), protected=sum(mask), bins=len(mask)
        )
    m = _weighted_median(dvs)
    deviations = Counter()
    for value, weight in dvs.items():
        deviations[abs(value - m)] += weight
    mad = _weighted_median(deviations)
    n = sum(dvs.values())
    return dict(
        lengths=lengths,
        gaps=gaps,
        protected=protected,
        summary=summary,
        ont_dv=min(0.04, max(0.015, m + 2 * mad)) if n >= 100 else 0.025,
        dv_summary=dict(count=n, median=m, mad=mad),
    )


def thresholds(platform, ctx, seed_len, edge, min_gap_dist, motif, tel_n=100, tel_r=0.6, tel_mm=0):
    hifi = platform == "hifi"
    floor = 100000 if hifi else 300000
    return dict(
        coverage=0.99 if hifi else 0.97,
        clip=200 if hifi else 1000,
        indel=50 if hifi else 150,
        divergence=0.005 if hifi else ctx["ont_dv"],
        min_distance=max(floor, min_gap_dist or 0),
        seed_len=int(seed_len),
        edge=int(edge),
        motif=motif,
        tel_n=tel_n,
        tel_r=tel_r,
        tel_mm=tel_mm,
        mapq=60,
        score_ratio=0.80,
        max_secondaries=5,
        depth_bin=BIN,
        depth_low=0.5,
        depth_high=1.5,
        short_scaffold=200000,
    )


def is_safely_interior_explained(read_id, seq, records, ctx, limits, index_parts=1):
    """Return (decision, first failed predicate). Unavailable evidence never votes yes."""
    if index_parts != 1:
        return False, "multipart_index_detected"
    if not records:
        return False, "unmapped"
    n = len(seq)
    if any(r["q"] != read_id or r["ql"] != n or not _valid(r, ctx["lengths"]) for r in records):
        return False, "length_or_coordinates"
    prim = [r for r in records if r["tags"].get("tp") == "P"]
    sec = [r for r in records if r["tags"].get("tp") == "S"]
    if (
        len(prim) != 1
        or len(sec) > 5
        or len(records) != 1 + len(sec)
        or any("SA" in r["tags"] for r in records)
    ):
        return False, "split_or_ambiguous"
    r = prim[0]
    tag = r["tags"]
    aligned = r["qe"] - r["qs"]
    t, lo, hi = r["t"], r["ts"], r["te"]
    if aligned / n < limits["coverage"] or max(r["qs"], n - r["qe"]) > limits["clip"]:
        return False, "clipped"
    if abs(aligned - (hi - lo)) > limits["indel"]:
        return False, "indel"
    if not limits["mapq"] <= r["mq"] < 255:
        return False, "mapq"
    s1, s2 = tag.get("s1", 0), tag.get("s2", -1)
    if s1 <= 0 or not 0 <= s2 <= 0.8 * s1 or any(not 0 <= s["tags"].get("s1", -1) < 0.8 * s1 for s in sec):
        return False, "chain_competition"
    if not 0 <= tag.get("dv", -1) <= limits["divergence"]:
        return False, "divergence"
    dist = max(limits["min_distance"], limits["seed_len"] + limits["edge"] + 50000 + n)
    if min(lo, r["tl"] - hi) < dist:
        return False, "chromosome_end"
    gaps = ctx["gaps"][t]
    i = bisect_left(gaps, (hi + dist,))
    if i and gaps[i - 1][1] > lo - dist:
        return False, "gap"
    if any(ctx["protected"][t][lo // BIN : (hi - 1) // BIN + 1]):
        return False, "depth"
    if limits["motif"]:
        from TelSeekerPart1 import (
            _strand_patterns,
            _exact_units,
            _one_mismatch_units,
            classify_read_by_terminal_telomere,
        )

        motif = limits["motif"].upper()
        if classify_read_by_terminal_telomere(seq, motif, limits["tel_n"], limits["tel_r"], limits["tel_mm"])[
            "passed"
        ]:
            return False, "telomere_motif"
        # An interstitial tract may contain either orientation or imperfect units.
        # Retain even a pair of units separated by one damaged unit.
        upper = seq.upper()
        matcher = _one_mismatch_units if limits["tel_mm"] else _exact_units
        for patterns in _strand_patterns(motif):
            previous = -len(seq) - len(motif) - 1
            for hit in matcher(patterns, len(motif)).finditer(upper):
                if hit.start() - previous <= len(motif):
                    return False, "telomere_motif"
                previous = hit.end()
    return True, "interior"


def artifact(path, final=None):
    return dict(
        path=str(Path(final or path).resolve()), size=Path(path).stat().st_size, sha256=content_hash(path)
    )


def verify(receipt, *, platform, output=None, baseline=None, parent=None):
    if (
        receipt["schema"] != SCHEMA
        or receipt["platform"] != platform
        or receipt["mode"] not in ("shadow", "auto")
    ):
        raise ValueError("Invalid subtraction receipt")
    for key, expected in [
        ("baseline_fasta", baseline),
        ("parent_fasta", parent),
        ("output_fasta", output),
        ("output_fai", None),
        ("subtracted_ids", None),
    ]:
        info = receipt[key]
        if key == "output_fai" and info is None and receipt["mode"] == "shadow":
            continue
        if expected and Path(info["path"]).resolve() != Path(expected).resolve():
            raise ValueError("Mismatched subtraction binding: " + key)
        if artifact(info["path"]) != info:
            raise ValueError("Changed subtraction artifact: " + key)
    path = Path(receipt["output_fasta"]["path"])
    if receipt["mode"] == "auto" and (
        receipt["output_fai"]["path"] != str(path) + ".fai" or path.name != "filtered_" + platform + ".fa"
    ):
        raise ValueError("Invalid subtraction FASTA/index pair")
    if receipt["mode"] == "shadow" and receipt["output_fasta"] != receipt["parent_fasta"]:
        raise ValueError("Shadow receipt must return full parent")
    return str(path)


def run(
    parent,
    baseline,
    platform,
    directory,
    *,
    mode="off",
    threads=1,
    seed_len=0,
    edge=500,
    motif=None,
    min_gap_dist=None,
    tel_n=100,
    tel_r=0.6,
    tel_mm=0,
):
    if mode == "off":
        return parent
    if min_gap_dist is not None and min_gap_dist < 0 or int(edge) < 0 or int(seed_len) < 0:
        raise ValueError("Distances must be nonnegative")
    if mode not in ("auto", "shadow") or platform not in ("ont", "hifi") or not baseline:
        raise ValueError("Subtraction requires a whole-genome baseline and known platform/mode")
    if motif and not re.fullmatch("[ACGT]+", motif.upper()):
        raise ValueError("Invalid subtraction motif")
    directory = Path(directory).resolve()
    parent, baseline = Path(parent).resolve(strict=True), Path(baseline).resolve(strict=True)
    opts = dict(
        seed_len=int(seed_len),
        edge=int(edge),
        motif=motif,
        min_gap_dist=min_gap_dist,
        tel_n=tel_n,
        tel_r=tel_r,
        tel_mm=tel_mm,
    )
    if directory.exists():
        receipt = json.loads((directory / "read-subtraction.json").read_text())
        if receipt["mode"] != mode or receipt["options"] != opts:
            raise ValueError("Subtraction settings changed; use a fresh output")
        return verify(receipt, platform=platform, parent=parent, baseline=baseline)
    directory.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=directory.parent) as work:
        tmp = Path(work)
        publish = tmp / "publish"
        publish.mkdir()
        parent_info, baseline_info = artifact(parent), artifact(baseline)
        mapper = shutil.which("minimap2")
        if not mapper:
            raise FileNotFoundError("minimap2")
        version = subprocess.check_output([mapper, "--version"], text=True).strip()
        argv = [
            mapper,
            "-x",
            "map-" + platform,
            "--secondary=yes",
            "-N",
            "5",
            "-I",
            str(max(8, math.ceil(baseline.stat().st_size / 1e9) + 1)) + "G",
            "-t",
            str(threads),
            str(baseline),
            str(parent),
        ]
        alignments = tmp / "whole.paf"
        with alignments.open("wb") as out, (tmp / "mapper.log").open("w+b") as log:
            subprocess.run(argv, stdout=out, stderr=log, check=True)
            log.seek(0)
            lines = log.read().decode()
        parts = max(
            len(re.findall(r"loaded/built the index for \d+ target sequence", lines)),
            len(re.findall(r"^\[M::mm_idx_stat[^\]]*\] kmer size:", lines, re.M)),
        )
        # Per-part alignments have no global uniqueness evidence. Do not even
        # parse them as a depth profile (or assume grouping by parent order).
        ctx = (
            context(baseline, alignments)
            if parts == 1
            else dict(summary={}, dv_summary={"count": 0}, ont_dv=0.025)
        )
        lim = thresholds(platform, ctx, seed_len, edge, min_gap_dist, motif, tel_n, tel_r, tel_mm)
        groups = groupby(paf(alignments), lambda r: r["q"]) if parts == 1 else iter(())
        group = next(groups, None)
        reasons = Counter()
        total = total_bp = sub = sub_bp = 0
        output = publish / ("filtered_" + platform + ".fa")
        audit = publish / "subtracted_ids.txt.gz"
        with ExitStack() as stack:
            store = stack.enter_context(FaiReadStore(parent, directory=tmp))
            dest = stack.enter_context(output.open("w")) if mode == "auto" else None
            audit_stream = stack.enter_context(audit.open("wb"))
            ids = stack.enter_context(gzip.GzipFile(filename="", fileobj=audit_stream, mode="wb", mtime=0))
            for key, desc, seq in iter_fasta_range(parent, 0, parent.stat().st_size):
                if len(seq) != store.record_length(key):
                    raise ValueError("Parent index length mismatch: " + key)
                records = []
                if group and group[0] == key:
                    records = list(group[1])
                    group = next(groups, None)
                yes, why = is_safely_interior_explained(key, seq, records, ctx, lim, parts)
                total += 1
                total_bp += len(seq)
                if yes:
                    sub += 1
                    sub_bp += len(seq)
                    ids.write((key + "\n").encode())
                else:
                    reasons[why] += 1
                    if dest:
                        dest.write(">" + desc + "\n" + seq + "\n")
            if group or total != len(store):
                raise ValueError("PAF not grouped in parent order or inconsistent library")
        if mode == "auto":
            with FaiReadStore(output, directory=publish):
                pass
            out_info = artifact(output, directory / output.name)
            fai = Path(str(output) + ".fai")
            fai_info = artifact(fai, directory / fai.name)
        else:
            out_info = parent_info
            fai = Path(str(parent) + ".fai")
            if fai.is_file():
                fai_info = artifact(fai)
            elif (tmp / fai.name).is_file():
                (tmp / fai.name).rename(publish / fai.name)
                fai_info = artifact(publish / fai.name, directory / fai.name)
            else:
                fai_info = None  # Irregular wrapping cannot be encoded by a standard FAI.
        if artifact(parent) != parent_info or artifact(baseline) != baseline_info:
            raise ValueError("Inputs changed during subtraction")
        retained_bp = total_bp - sub_bp
        receipt = dict(
            schema=SCHEMA,
            mode=mode,
            platform=platform,
            options=opts,
            parent_fasta=parent_info,
            baseline_fasta=baseline_info,
            minimap2=dict(path=mapper, version=version, argv=argv, sha256=content_hash(mapper)),
            index_parts=parts,
            fail_closed_reason=None if parts == 1 else "multipart_index_detected",
            thresholds=lim,
            depth_summary=ctx["summary"],
            dv_summary=ctx["dv_summary"],
            counts=dict(
                total=total,
                retained=total - sub,
                subtracted=sub,
                output_reads=total if mode == "shadow" else total - sub,
                output_bp=total_bp if mode == "shadow" else retained_bp,
                retention_reasons=dict(reasons),
                total_bp=total_bp,
                retained_bp=retained_bp,
                retained_bp_fraction=retained_bp / total_bp if total_bp else 1,
            ),
            output_fasta=out_info,
            output_fai=fai_info,
            subtracted_ids=artifact(audit, directory / audit.name),
        )
        (publish / "read-subtraction.json").write_text(json.dumps(receipt, sort_keys=True, indent=2) + "\n")
        os.rename(publish, directory)
        print(
            f"Read subtraction ({mode}, {platform}): {sub}/{total} classified interior; "
            f"{receipt['counts']['output_reads']} reads in effective pool. Receipt: {directory}/read-subtraction.json"
        )
        return out_info["path"]


def route(options, parent, platform, root, seed_len):
    mode = options.get("read_subtraction", "off")
    directory = Path(root) / "read-subtraction" / platform
    if mode == "off":
        if directory.exists():
            raise ValueError("Existing subtraction pool; use matching settings or a fresh output")
        return parent
    if (
        mode == "auto"
        and not directory.exists()
        and any(
            (Path(root) / name).exists()
            for name in (
                "reads.idx",
                platform + "_reads.idx",
                platform + "_reads_part",
                "families.json",
                "part1.telo.reads",
            )
        )
    ):
        raise ValueError("Cannot change the pool underneath existing artifacts; use a fresh output")
    effective = run(
        parent,
        options.get("baseline"),
        platform,
        directory,
        mode=mode,
        threads=options.get("thread") or 1,
        seed_len=seed_len,
        edge=500 if options.get("edge") is None else options["edge"],
        min_gap_dist=options.get("read_subtraction_min_gap_dist_" + platform),
        motif=options.get("read_subtraction_motif") or options.get("motif"),
        tel_n=options.get("tel_n", 100),
        tel_r=options.get("tel_r", 0.6),
        tel_mm=options.get("tel_mm", 0),
    )
    parts = Path(root) / (platform + "_reads_part")
    if mode == "auto" and parts.is_dir() and any(parts.glob("*.fa*")):
        verify_parts(effective, parts)
    return effective


def parts_binding(pool, parts):
    """Bind local rough-screen input to precisely the classified pool, not its parent."""
    receipt = Path(pool).resolve().parent / "read-subtraction.json"
    return {
        "receipt_sha256": content_hash(receipt),
        "pool_sha256": content_hash(pool),
        "files": {part.name: content_hash(part) for part in sorted(Path(parts).glob("*.fa*"))},
    }


def verify_parts(pool, parts):
    marker = Path(parts) / "subtraction-parts.json"
    if not marker.is_file() or json.loads(marker.read_text()) != parts_binding(pool, parts):
        raise ValueError("Changed or unbound subtracted FASTA parts: " + str(parts))
