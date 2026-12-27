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
