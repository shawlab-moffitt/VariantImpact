#!/usr/bin/env python3
"""
vcf-to-splice-table.py — turn an annotated VCF into the sparse table the web
application reads.

    python3 tools/cluster/vcf-to-splice-table.py \
        --vcf BRAF.scored.vcf --meta BRAF.vcf.meta.json \
        --model "OpenSpliceAI OSAI-MANE 10000nt, 5-model ensemble" \
        --out data/splice/BRAF.json

WHY SPARSE
Delta scores are near zero for the overwhelming majority of variants. Storing
every one of the ~5.9 M SNVs across the cached loci would come to roughly
47 MB; keeping only those at or above a threshold brings it to a couple of
megabytes, which a static site can serve.

WHY THE SCORED INTERVALS ARE RECORDED
Dropping a variant because it scored low and never scoring it at all are
completely different statements, and the application must not confuse them.
The intervals say what was examined, so a position inside them that is absent
from the table means "scored, below threshold" -- a real negative -- while a
position outside them means "not assessed".
"""
import argparse, json, pathlib, re, sys, datetime

# INFO field, read off openspliceai/variant/variant.py rather than assumed:
#   OpenSpliceAI=ALLELE|SYMBOL|DS_AG|DS_AL|DS_DG|DS_DL|DP_AG|DP_AL|DP_DG|DP_DL
# The original SpliceAI key is accepted too, so scores from either tool load.
FIELD = re.compile(r"(?:OpenSpliceAI|SpliceAI)=([^;\t]+)")
COLUMNS = ["pos", "alt", "DS_AG", "DS_AL", "DS_DG", "DS_DL", "DP_AG", "DP_AL", "DP_DG", "DP_DL"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--meta", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--model", required=True, help="exact model identity, recorded in the table")
    ap.add_argument("--threshold", type=float, default=0.01,
                    help="keep a variant when any delta score reaches this (default 0.01)")
    ap.add_argument("--computed-on", default="", help="machine or cluster, recorded for provenance")
    a = ap.parse_args()

    meta = json.loads(pathlib.Path(a.meta).read_text())
    entries, seen, parsed, unparsed = [], 0, 0, 0

    with open(a.vcf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            seen += 1
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 8:
                continue
            pos, alt, info = int(cols[1]), cols[4], cols[7]
            m = FIELD.search(info)
            if not m:
                unparsed += 1
                continue
            # One record can carry several pipe-groups separated by commas.
            best = None
            for group in m.group(1).split(","):
                f = group.split("|")
                if len(f) < 10:
                    continue
                try:
                    ds = [float(x) for x in f[2:6]]
                    dp = [int(float(x)) for x in f[6:10]]
                except ValueError:
                    continue
                if best is None or max(ds) > max(best[0]):
                    best = (ds, dp)
            if best is None:
                unparsed += 1
                continue
            parsed += 1
            ds, dp = best
            if max(ds) >= a.threshold:
                entries.append([pos, alt, *[round(x, 2) for x in ds], *dp])

    if parsed == 0:
        sys.exit("no SpliceAI annotations were parsed; check the VCF and the INFO key")

    entries.sort(key=lambda e: (e[0], e[1]))
    table = {
        "schemaVersion": 1,
        "symbol": meta["symbol"],
        "chrom": meta["chrom"],
        "assembly": meta["assembly"],
        "transcript": meta["transcript"],
        "columns": COLUMNS,
        "provenance": {
            "model": a.model,
            "computedAt": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
            "computedOn": a.computed_on or "unspecified",
            "scope": meta["scope"],
            "threshold": a.threshold,
            "note": ("Precomputed delta scores. A position inside scoredIntervals but "
                     "absent from entries was scored and fell below the threshold; a "
                     "position outside scoredIntervals was not scored at all."),
        },
        "scoredIntervals": meta["scoredIntervals"],
        "variantsScored": parsed,
        "variantsRetained": len(entries),
        "entries": entries,
    }
    out = pathlib.Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(table, separators=(",", ":")))
    kb = out.stat().st_size / 1024
    pct = 100 * len(entries) / parsed
    print(f"{meta['symbol']}: scored {parsed:,}, retained {len(entries):,} "
          f"({pct:.1f}%) -> {a.out} ({kb:,.0f} KB)")
    if unparsed:
        print(f"  {unparsed:,} record(s) carried no parsable annotation")


if __name__ == "__main__":
    main()
