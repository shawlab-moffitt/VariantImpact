# Precomputing SpliceAI scores: measured feasibility

Prompted by CD33 rs12459419 (`chr19:g.51225221C>T`), which the consensus
matrix cannot assess. A real splice model is needed; this records what it
would actually cost, measured rather than estimated.

## Why OpenSpliceAI and not SpliceAI

Illumina's SpliceAI2 terms treat public prediction tools built on its models
or outputs as commercial use. [OpenSpliceAI][osai] is a PyTorch
reimplementation from Johns Hopkins, GPLv3, published in eLife (2025), and
reported as highly concordant with SpliceAI. It installs with
`pip install openspliceai` and has a `variant` subcommand that emits delta
scores.

[osai]: https://github.com/Kuanhao-Chao/openspliceai

## Why it cannot run in the browser

It is PyTorch, and the full-context model carries ~697k parameters over a
10,000 nt receptive field. Scores must therefore be precomputed and
committed, exactly as the Ensembl records already are.

## Measured cost

Benchmarked with `tools/bench-spliceai.py` on **2 CPU threads**, which is what
a standard GitHub-hosted runner provides, so these transfer directly to CI.

| Flanking context | Parameters | Input nt | sec / sequence |
|---|---|---|---|
| 80 | 93,251 | 181 | 0.0010 |
| 400 | 185,187 | 501 | 0.0043 |
| 2,000 | 359,043 | 2,101 | 0.0157 |
| **10,000** (matches published SpliceAI) | **696,739** | **10,101** | **0.116** |

Batching does not help: throughput rises only 1.1x from batch 1 to batch 16,
because two threads are already saturated. A larger output window does not
help either — every variant needs its own forward pass, since its sequence
differs.

### What that means per gene

CD33 is small: 7 exons, 1,462 nt of exonic sequence, 12 internal junctions.
At full 10,000 nt context:

| Scope | Ensemble | Time |
|---|---|---|
| exons ±50 nt (7,986 variants) | 5 models | **74 min** |
| exons ±50 nt | single model | 15 min |
| junctions ±50 nt only (3,600 variants) | 5 models | 34 min |
| junctions ±50 nt only | single model | **6.7 min** |

The cached set averages roughly six times CD33's footprint, so scoring all
exonic positions of 25 genes with the ensemble would take on the order of
**185 hours** on one runner. That is not viable.

## The configuration that is viable

- **Scope: ±50 nt around each annotated junction.** This is where splice
  effects concentrate, and it is where the CD33 variant sits (4th base of
  exon 2). It is roughly 2.2x cheaper than scoring every exonic position.
- **Full 10,000 nt context**, so the scores are comparable to published
  SpliceAI rather than to a weaker short-context model.
- **One GitHub Actions job per gene, run as a matrix.** Each gene then costs
  minutes to a few hours and stays inside the 6-hour job limit, and the
  genes run concurrently.

## What this would NOT cover, and must be said in the report

- Deep-intronic variants beyond ±50 nt of a junction, which is where some of
  the most interesting splice variants live.
- Distal exonic enhancers and silencers.
- Any gene not in the cache.

A precomputed table makes those positions *absent*, not *benign*. The
application must continue to distinguish "not assessed" from "no effect",
which is what `src/modules/spliceproximity.js` exists to do.

## Unresolved

The trained weights could not be obtained in the environment where this was
benchmarked: the OpenSpliceAI repository is not reachable from it and
huggingface.co is blocked. The architecture and its cost are measured; the
weights source must be confirmed before building the job. CI has open
network access, so this is a question of where to fetch from, not whether
it is possible.

---

# Running it on a cluster (the chosen route)

CI was the wrong place. A GPU node does the whole thing comfortably, and the
result ships as a table.

## Scale, measured against the committed cache

24 cached genes, **1,954,568 nt** of locus, **5,863,704** possible SNVs.

| Scope | Positions | SNVs | Dense (8 B) | Sparse (~3% kept) |
|---|---|---|---|---|
| whole loci | 1,954,568 | 5,863,704 | 47 MB | **~1.8 MB** |
| exons ±50 nt | 195,797 | 587,391 | 5 MB | 0.2 MB |
| junctions ±50 nt | 86,000 | 258,000 | 2 MB | 0.1 MB |

Dense storage is impractical for a static site; sparse is not. Delta scores
are near zero for almost every variant, so keeping only those at or above a
threshold costs a couple of megabytes for the **whole locus** of every cached
gene — which means deep-intronic positions can be covered too, not just the
junctions CI would have forced us to settle for.

Extrapolating the measured CPU rate (8.6 sequences/s on two threads at full
context), one GPU at a conservative 150x gives roughly **6 GPU-hours** for the
whole-locus 5-model ensemble, and the array job splits that across genes.

## Procedure

```bash
export REPO=/path/to/VariantImpact
export REF=/path/to/GRCh38.primary_assembly.genome.fa    # indexed
export MODELS=/path/to/openspliceai/10000nt              # .pth weights
sbatch tools/cluster/slurm-spliceai.sh                   # one array task per gene
```

Each task runs three steps:

1. `make-splice-vcf.py` enumerates every SNV in scope from the committed gene
   record, so the VCF matches the exon model the site already serves.
2. `openspliceai variant -f 10000 -D 50` scores them.
3. `vcf-to-splice-table.py` keeps what clears the threshold and writes
   `data/splice/<SYMBOL>.json`.

Then add the gene to `data/splice/index.json`, commit, and push: the Pages
deploy picks it up like any other data file.

Scoring reads sequence from `REF`, not from the cached locus, because the
model needs 5,000 nt of context either side and the cache stores only 300.

## What the table changes

Before it, every splice answer was an absence dressed as a negative. With it
the application can say three different things, and `src/data/splicetable.js`
keeps them apart:

| Situation | Reported as |
|---|---|
| in `scoredIntervals`, in `entries` | the delta scores, banded against the published cut-offs |
| in `scoredIntervals`, not in `entries` | **scored, no appreciable effect** — a real negative |
| outside `scoredIntervals`, or no table | **not assessed** — unavailable, with the reason |

That middle row is the point of the exercise. It is the first time the tool
can say a variant is unlikely to affect splicing and mean it.

## Still to confirm

The weights source. OpenSpliceAI is `pip install openspliceai`, but the
trained `.pth` files are distributed separately and could not be fetched from
the environment this was written in. Point `MODELS` at them once located.
