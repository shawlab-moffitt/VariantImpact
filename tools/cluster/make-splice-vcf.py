#!/usr/bin/env python3
"""
make-splice-vcf.py — enumerate every SNV to be scored for one cached gene.

Reads the gene record this repository already commits (data/genes/<SYM>.json),
which carries the exon model and the locus coordinates, and writes a VCF of
all three alternative alleles at every position in the chosen scope.

    python3 tools/cluster/make-splice-vcf.py BRAF --scope locus --out BRAF.vcf

Scopes
  locus      every position of the cached locus (the default; ~1.95 Mb across
             the 24 cached genes, about 5.9 M SNVs in total)
  exons      exonic sequence plus 50 nt either side of each junction
  junctions  only 50 nt either side of each junction

The reference base at each position comes from the locus sequence stored in
the gene record, so the VCF is internally consistent with it. Positions whose
reference base is not A, C, G or T are skipped and counted.
"""
import argparse, json, pathlib, sys

BASES = ("A", "C", "G", "T")


def scored_intervals(model, scope, flank=50):
    exons = sorted(model["exons"], key=lambda e: e["start"])
    lo, hi = model["locus"]["start"], model["locus"]["end"]
    if scope == "locus":
        return [(lo, hi)]
    out = []
    if scope == "exons":
        for e in exons:
            out.append((e["start"], e["end"]))
    # junction flanks, both scopes
    for i, e in enumerate(exons):
        if i > 0:
            out.append((e["start"] - flank, e["start"] + flank))
        if i < len(exons) - 1:
            out.append((e["end"] - flank, e["end"] + flank))
    # clamp and merge
    out = [(max(lo, a), min(hi, b)) for a, b in out]
    out = [x for x in out if x[0] <= x[1]]
    out.sort()
    merged = []
    for a, b in out:
        if merged and a <= merged[-1][1] + 1:
            merged[-1][1] = max(merged[-1][1], b)
        else:
            merged.append([a, b])
    return [tuple(x) for x in merged]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("symbol")
    ap.add_argument("--genes-dir", default="data/genes")
    ap.add_argument("--scope", default="locus", choices=["locus", "exons", "junctions"])
    ap.add_argument("--flank", type=int, default=50)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    path = pathlib.Path(a.genes_dir) / f"{a.symbol.upper()}.json"
    rec = json.loads(path.read_text())
    model, gene = rec["model"], rec["gene"]
    if not model.get("locus"):
        sys.exit(f"{a.symbol}: the cached record holds no locus sequence")

    seq = model["locus"]["seq"]
    start = model["locus"]["start"]
    intervals = scored_intervals(model, a.scope, a.flank)

    n, skipped = 0, 0
    with open(a.out, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        fh.write(f"##source=VariantImpact make-splice-vcf.py scope={a.scope}\n")
        fh.write(f"##reference={rec['provenance']['assembly']}\n")
        fh.write(f"##contig=<ID=chr{gene['chrom']}>\n")
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for lo, hi in intervals:
            for pos in range(lo, hi + 1):
                ref = seq[pos - start]
                if ref not in BASES:
                    skipped += 1
                    continue
                for alt in BASES:
                    if alt == ref:
                        continue
                    fh.write(f"chr{gene['chrom']}\t{pos}\t.\t{ref}\t{alt}\t.\t.\t.\n")
                    n += 1

    meta = {
        "symbol": rec["symbol"],
        "chrom": gene["chrom"],
        "assembly": rec["provenance"]["assembly"],
        "transcript": model["id"],
        "scope": a.scope,
        "flank": a.flank,
        "scoredIntervals": [list(x) for x in intervals],
        "variants": n,
        "skippedNonACGT": skipped,
    }
    pathlib.Path(a.out + ".meta.json").write_text(json.dumps(meta, indent=1))
    print(f"{rec['symbol']}: {n:,} SNVs over {len(intervals)} interval(s) -> {a.out}")
    if skipped:
        print(f"  {skipped:,} position(s) skipped (reference base not ACGT)")


if __name__ == "__main__":
    main()
