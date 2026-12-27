#!/usr/bin/env python3
"""
make-splice-vcf.py — enumerate every SNV to be scored for one cached gene.

Reads the gene record this repository already commits (data/genes/<SYM>.json),
which carries the exon model and the locus coordinates, and writes a VCF of
all three alternative alleles at every position in the chosen scope.

    python3 tools/cluster/make-splice-vcf.py BRAF --scope locus --out BRAF.vcf

Scopes
  stored     every position the cache actually holds (the default: exon
             neighbourhoods, each exon widened by the record's flank)
             the 24 cached genes, about 5.9 M SNVs in total)
  exons      exonic sequence plus 50 nt either side of each junction
  junctions  only 50 nt either side of each junction

The reference base at each position comes from the locus sequence stored in
the gene record, so the VCF is internally consistent with it. Positions whose
reference base is not A, C, G or T are skipped and counted.
"""
import argparse, json, pathlib, sys

BASES = ("A", "C", "G", "T")


def scored_intervals(model, segs, scope, flank=50):
    exons = sorted(model["exons"], key=lambda e: e["start"])
    lo, hi = segs[0]["start"], segs[-1]["end"]
    stored = [(g["start"], g["end"]) for g in segs]
    if scope == "stored":
        # The SEGMENTS, not the span that encloses them. Returning the outer
        # span would assert that the gaps between segments had been scored,
        # which is the precise confusion -- absence reported as a negative --
        # that scoredIntervals exists to prevent.
        return stored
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
    # Clamp to what is actually stored: a junction flank can reach past the
    # end of a segment, and those positions cannot be enumerated at all.
    clipped = []
    for a, b in out:
        for sa, sb in stored:
            x, y = max(a, sa), min(b, sb)
            if x <= y:
                clipped.append((x, y))
    out = clipped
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
    ap.add_argument("--scope", default="stored", choices=["stored", "exons", "junctions"])
    ap.add_argument("--flank", type=int, default=50)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    path = pathlib.Path(a.genes_dir) / f"{a.symbol.upper()}.json"
    rec = json.loads(path.read_text())
    model, gene = rec["model"], rec["gene"]
    segs = (model.get("sequence") or {}).get("segments")
    if not segs:
        # Schema 1 held one contiguous block; accept it so an older cache
        # still works, but say which shape was found.
        legacy = model.get("locus")
        if not legacy:
            sys.exit(f"{a.symbol}: the cached record holds no sequence")
        segs = [legacy]

    # Index the stored segments so a position can be resolved to its base, and
    # so a position in a GAP can be told apart from one with a reference base.
    # Enumerating a variant whose REF we do not know would put a wrong allele
    # in the VCF, which the scorer would happily accept.
    skipped_gap = 0

    for g in segs:
        declared = g["end"] - g["start"] + 1
        if len(g["seq"]) != declared:
            sys.exit(f"{a.symbol}: segment {g['start']}-{g['end']} declares {declared} nt "
                     f"but holds {len(g['seq'])}; refusing to emit variants whose "
                     f"reference allele would be read from the wrong offset")

    def ref_at(pos):
        for g in segs:
            if g["start"] <= pos <= g["end"]:
                return g["seq"][pos - g["start"]]
        return None
    intervals = scored_intervals(model, segs, a.scope, a.flank)

    n, skipped = 0, 0
    with open(a.out, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        fh.write(f"##source=VariantImpact make-splice-vcf.py scope={a.scope}\n")
        fh.write(f"##reference={rec['provenance']['assembly']}\n")
        fh.write(f"##contig=<ID=chr{gene['chrom']}>\n")
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for lo, hi in intervals:
            for pos in range(lo, hi + 1):
                ref = ref_at(pos)
                if ref is None:
                    skipped_gap += 1
                    continue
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
        "skippedNotStored": skipped_gap,
        "skippedNotStoredNote": ("positions inside the requested scope whose reference base is "
                                 "not in the cache; they are absent from the VCF and were not "
                                 "scored, which is not the same as scoring as harmless"),
    }
    pathlib.Path(a.out + ".meta.json").write_text(json.dumps(meta, indent=1))
    print(f"{rec['symbol']}: {n:,} SNVs over {len(intervals)} interval(s) -> {a.out}")
    if skipped:
        print(f"  {skipped:,} position(s) skipped (reference base not ACGT)")


if __name__ == "__main__":
    main()
