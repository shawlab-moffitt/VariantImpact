# VariantImpact

Browser-based multimodal analysis of a coding variant: transcript mapping,
protein consequence, domain and structural context, post-translational
modification motifs, and splice-site strength — computed in the browser, with
**no application server**, deployable as a static site on GitHub Pages.

Its organising principle is that **every value states where it came from**, and
a quantity with no trustworthy source is reported as *Unavailable* with a
reason rather than filled in with a plausible number.

**Live: <https://shawlab-moffitt.github.io/VariantImpact/>**

Worked examples on the site, each chosen because it shows something the tool
would otherwise get wrong:

| Example | What it demonstrates |
|---|---|
| BRAF V600E | the ordinary path: missense, domains, structure, recurrence |
| CD33 rs12459419 | a published splicing variant 3 nt inside an exon, reported as **not assessed** rather than benign |
| MAPT +16C>T | pre-mRNA folding, destabilising the exon 10 hairpin |
| MAPT +19C>G | the same hairpin rearranged, and a folding value whose size depends on the window |

Research use only; not for clinical interpretation.

---

## Why the provenance machinery exists

The usual failure of variant-interpretation web tools is presenting a
deterministic fact, a regular-expression match and a benchmarked model
prediction side by side in the same table, so the reader cannot tell which is
which. A user then cites "phosphorylation propensity 0.87" as though it were
measured.

Every value in VariantImpact is wrapped in an `Evidence` envelope
(`src/core/evidence.js`) carrying one of six provenance classes:

| Class | Meaning | Example |
|---|---|---|
| **Computed** | Deterministic; reproducible by hand | translating a codon; genomic→cDNA mapping |
| **Annotated** | Copied verbatim from an external record | a UniProt `MOD_RES` feature; an exon boundary |
| **Motif match** | A published consensus pattern matches | an N-X-S/T sequon is present |
| **Derived model** | Fitted here, from data shown alongside | a PWM fit on *n* annotated splice sites |
| **Model inference** | A pretrained third-party model | an ESM-2 masked-marginal score |
| **Unavailable** | No trustworthy source exists | folding ΔΔG; PTM probability |

The constructor **throws** if a non-unavailable value is created without a
`source` string, so a sourceless number cannot be rendered. `unavailable()`
requires a reason. This is enforced, not advisory — see
`tests/evidence.test.mjs`.

### Quantities this tool deliberately refuses

These are the fields a user most wants, and precisely the ones that cannot be
produced honestly without a benchmarked predictor. Each is returned as
`Unavailable` with an explanation of what would be required:

- **Folding stability (ΔΔG)** — needs FoldX, Rosetta or a trained ΔΔG model.
- **Surface / membrane expression** — depends on folding, trafficking and
  degradation; no validated predictor of it is bundled.
- **PTM probability** — would need CLASPP, PDeepPP or similar, exported to
  ONNX *and* benchmarked on held-out sites.
- **Calibrated splice delta-scores** — see the splicing section below.
- **Intrinsic functional activity** — protein-specific; requires assay data
  (e.g. MaveDB) rather than a general model.

Refusing these is the point, not a gap to be filled later with a guess.

---

## The four phases

### Phase 1 — Transcript mapping and protein consequence

Pure arithmetic on the fetched reference. Parses genomic, coding and protein
notation; reconstructs the spliced cDNA and CDS from the exon model; translates
both alleles; classifies the consequence; and for truncating variants reports
the distance from the premature stop to the last exon–exon junction.

Two details worth noting:

- **A protein-level input is treated as underspecified.** `BRAF V600E` does not
  determine a nucleotide change, so the app resolves it against the *real*
  codon via `codonRoutesTo()` and reports every single-nucleotide route,
  refusing when the substitution needs two changes. It never invents a base.
- **NMD is reported as geometry, not as an outcome.** The 50-nucleotide rule is
  a heuristic and escape is transcript-specific, so the report states where the
  stop sits relative to the final junction and explicitly declines to assert an
  NMD call.

The coordinate engine is verified on both strands: the test fixture builds a
minus-strand twin of a synthetic minigene with an identical genomic footprint,
and asserts it reconstructs the *same* CDS and protein.

### Phase 2 — Domains and 3D structure

UniProt features are grouped (domain / topology / site / modification) and drawn
as a track. Contacts within 5 Å and a 10 Å neighbour count are measured on
coordinates.

**A measured structure is preferred to a predicted one.** `src/data/rcsb.js`
asks the RCSB index about the protein's PDB entries, best resolution first, and
uses one only if the residue was resolved, is wild type, and sits at 3.5 Å or
better. Having entries is not enough: flexible loops are often missing from the
coordinates, and many constructs are engineered. Among entries within 1 Å of the
best resolution, the most complete one around the residue is used, then the one
with the fewest substitutions. The chosen chain is renumbered
to UniProt from its own DBREF records, shifted if UniProt has revised the
sequence since (as it did for AR), and rejected if the result does not
reproduce the UniProt sequence. Ligands, waters and partner chains are not
counted, and the report says so. Entries that resolve the *variant* residue are
listed with links.

AlphaFold DB is the fallback, and the report states why it was needed. Its pLDDT
is read from the B-factor column and banded at the published cut-points. **Below
pLDDT 50 the contact list and neighbour count are withheld**, because the model
does not claim to know where the residue is.

**Numbering is cross-checked before any geometry is reported.** If residue *n*
of the structure is not the residue the variant claims, every structural result
is withheld — a silent numbering offset would otherwise corrupt all of it. The
neighbour count is explicitly labelled as *not* solvent-accessible surface area.

### Phase 3 — Post-translational modification

Strictly two separated classes:

1. **Annotated sites** — if UniProt records a modification at the substituted
   residue, its loss is a fact about the annotation and needs no model. This is
   reported first and is the strongest evidence available.
2. **Motif matches** — rules in `data/motifs.json`, each carrying its own
   citation and caveat. A rule that is enabled without a `source` or a `caveat`
   is **refused at load time**.

Only three well-attested rules ship enabled (N-glycosylation sequon,
proline-directed minimal motif, N-myristoylation Gly2 requirement). The rule set
is deliberately small: populate it from a curated resource such as ELM or
PhosphoSitePlus and record the accession in `source` before enabling more.

### Phase 4 — Splicing

**This is not SpliceAI, and does not pretend to be.** SpliceAI is a deep CNN
using ~10 kb of flanking context; it cannot be reimplemented from memory, and
Illumina's SpliceAI2 terms treat public tools relying on its models or outputs
as commercial use.

Instead the module fits a transparent **position weight matrix from real
annotated splice sites** fetched at runtime (9 nt donor window: 3 exonic + 6
intronic; 23 nt acceptor window: 20 intronic + 3 exonic), then:

- reports `n`, the fitted matrix, its consensus, and a sequence logo;
- **refuses to score at all** when fewer than 12 unique sites are available
  (`MIN_TRAINING_SITES`), rather than emitting a meaningless number;
- de-duplicates sites by genomic position, so isoforms sharing a site do not
  inflate `n`;
- calibrates the "cryptic site" threshold to the *weakest authentic site in the
  training set*, so cryptic means "as strong as a real site here" rather than an
  arbitrary cut;
- reports loss of the invariant GT/AG dinucleotide as **Computed**, because that
  is direct inspection of sequence, not a prediction.

`scoreWithOnnxModel()` is a declared slot for a properly licensed model (e.g. an
OpenSpliceAI ONNX export). Until one is configured it returns *Unavailable* —
the PWM is never silently substituted under a calibrated model's name.

---

## Hugging Face integration

`src/modules/esm.js` runs **ESM-2** in the browser via Transformers.js and ONNX
Runtime Web, scoring a substitution by the masked-marginal method of Meier et
al. (2021):

```
score = log p(mutant residue) − log p(wild-type residue)
```

at the masked variant position. Three sizes are selectable:

| Model | Repo | Download |
|---|---|---|
| ESM-2 8M | `Xenova/esm2_t6_8M_UR50D` | ~30 MB (15 MB fp16) |
| ESM-2 35M | `Xenova/esm2_t12_35M_UR50D` | ~130 MB |
| ESM-2 150M | `Xenova/esm2_t30_150M_UR50D` | ~600 MB (WebGPU recommended) |

ESM-2 weights are **MIT-licensed by Meta**, so they are safe to use from a
public static site — in contrast to the SpliceAI2 restriction above.

It is **off by default and opt-in**, reported as *Model inference*, and labelled
uncalibrated and thresholdless. Proteins longer than the 1022-residue context
limit are windowed around the variant, and the report says so, because
windowing changes the result. The full predicted distribution over all 20
residues is shown so the model's actual expectation is visible rather than
summarised into one number.

---

## Architecture

No build step, no bundler, no dependencies — plain ES modules, which GitHub
Pages serves directly. Whoever edits this next reads the same files that ship.

```
index.html            entry point
app.css               light/dark stylesheet
src/
  core/
    evidence.js       provenance envelope; enforces the no-fabrication rule
    seq.js            genetic code, translation, reverse complement
    hgvs.js           variant parsing; codon route resolution
    transcript.js     exon model; genomic ↔ cDNA ↔ CDS ↔ protein mapping
  data/
    http.js           fetch with explicit failures + IndexedDB cache
    ensembl.js        transcript models and genomic sequence (GRCh38)
    uniprot.js        protein features, PDB cross-references
    rcsb.js           choice of experimental structure, UniProt renumbering
    structure.js      AlphaFold fetch, PDB parsing, contact geometry
  modules/
    consequence.js    Phase 1
    structure.js      Phase 2
    ptm.js            Phase 3
    splice.js         Phase 4
    esm.js            Hugging Face ESM-2
  ui/
    render.js         evidence rows, exon/domain tracks, sequence logo, Mol*
    main.js           page wiring
  app.js              pipeline orchestration
data/motifs.json      motif rules, each with a citation and caveat
tests/                offline suite (no network) + live suite (network)
```

### Where the computation happens

| Work | Runs |
|---|---|
| Variant parsing, coordinate mapping, translation | browser |
| Splice PWM fitting and scoring | browser |
| Motif scanning, contact geometry | browser |
| ESM-2 inference | browser (WASM / WebGPU) |
| Reference sequence, annotations, structures | fetched from public APIs |
| Large protein language models, structure prediction | not attempted here |

## Precomputed splice scores

The consensus matrix in Phase 4 covers only the core donor and acceptor
windows. Anything outside them -- exonic enhancers, branch points, deep
intronic sites -- it cannot assess, and an unassessed variant must never read
as an unaffected one.

A deep-learning splice model closes that gap but cannot run in a browser, so
scores are precomputed on a cluster and committed as a sparse table. The
whole locus of every cached gene comes to roughly 1.8 MB. See
[docs/SPLICEAI-FEASIBILITY.md](docs/SPLICEAI-FEASIBILITY.md) for the measured
costs and the runbook.

With a table present the application distinguishes **scored and flagged**,
**scored and cleared** (a real negative) and **not assessed**. Without one it
reports the last of those, which is what it does today.

## The independent reference layer

The application originally fetched every reference record from Ensembl REST at
page load. Measured against the live service in December 2026, cold gene
lookups took **10–21 seconds** and roughly **half of all requests returned 500
or 503** from the load balancer — with rate-limit headroom completely untouched
(54,976 of 55,000 remaining), so this was the service, not the client. A static
site whose every query depends on that is not usable.

So the repository carries its own copy. `tools/build-cache.mjs` fetches each
gene once and writes it to `data/genes/<SYMBOL>.json`; the deployed site reads
from its own origin and never touches a third party on the common path.

```bash
node tools/build-cache.mjs                 # every gene in data/genes/genes.txt
node tools/build-cache.mjs BRAF PTEN TP53  # specific genes
```

A scheduled GitHub Action (`.github/workflows/refresh-cache.yml`) rebuilds it
monthly and commits any changes. GitHub Actions reaches Ensembl reliably, so
the website does not have to.

**This is a cache, not a second authority.** Every record stores the endpoints
it came from, the assembly and a retrieval timestamp, and the application
reports it as *Annotated — Ensembl GRCh38, retrieved <date>* with the
snapshot's age, flagging anything older than 180 days. Nothing is synthesised:
if a fetch fails the gene is skipped and reported, never written with partial
content. A gene that is not cached still works — it falls back to a live
lookup, and says so.

The build script verifies each record before writing it: exons must not
overlap, the locus must cover every exon and be pure ACGTN of exactly the
requested length, and the stored protein length must match. Loci above
600 kb are cached without sequence and fall back to a live fetch.

Reference data is fetched from [Ensembl REST](https://rest.ensembl.org),
[UniProt](https://rest.uniprot.org) and
[RCSB PDB](https://www.rcsb.org),
[AlphaFold DB](https://alphafold.ebi.ac.uk) — all public, CORS-enabled and
key-free. **Nothing biological is bundled with the page**, which is deliberate:
bundling would have meant writing sequence data I could not verify. Responses
are cached in IndexedDB.

---

## Running it

```bash
git clone https://github.com/<you>/variantimpact.git
cd variantimpact
node tools/serve.mjs          # http://localhost:8080
```

Opening `index.html` directly over `file://` will not work — ES modules require
a server. Any static server will do.

`demo.html` renders a complete report from the synthetic test minigene with
**no network access at all**, which is the quickest way to see the interface
and to confirm the rendering path works in isolation. The data there is a
200 nt test construct, labelled as such on the page.

### Tests

```bash
npm test                                     # offline suite, no network needed
npm install --no-save jsdom && node tests/dom.mjs   # rendering tests
node tests/live.mjs                          # end-to-end against the live APIs
```

The offline suite (**187 assertions**) is dependency-free and covers the coordinate engine on both
strands, consequence classification, the PWM mathematics, motif rules,
contact geometry, context windowing, and the provenance guarantees themselves.
It is dependency-free and runs in CI on every push.

The live suite separates **self-verifying** checks — e.g. our reconstructed
protein must equal the translation Ensembl itself serves for the same
transcript, and every intron must begin GT and end AG — from **known-value**
checks such as the GRCh38 coordinate of BRAF V600E. A known-value mismatch may
mean the assembly or MANE transcript changed rather than that the code broke,
and is reported separately so it is not misread.

> **Note on validation status:** the offline suite is fully green. The API
> response schemas in `src/data/` **have** been checked against live Ensembl,
> UniProt and AlphaFold DB responses, and that check found two real bugs, both
> of which failed silently (see `tests/apishape.test.mjs`):
>
> - UniProt’s JSON API reports feature types as display names
>   (`Modified residue`), not flat-file short codes (`MOD_RES`). The original
>   filter matched nothing, so Phase 3 reported every protein as having no
>   annotated modification sites.
> - Ensembl’s `lookup/symbol` omits the MANE field entirely unless
>   `mane=1` is passed, so no transcript was ever recognised as MANE.
>
> Both are fixed and pinned by regression tests built from the recorded
> responses. `tests/live.mjs` itself has still not been executed end to end;
> run it once after cloning.

### Deploying to GitHub Pages

1. Push to `main`.
2. Settings → Pages → Source: **GitHub Actions**.
3. `.github/workflows/pages.yml` runs the test suite and deploys on green.

`.nojekyll` is included so paths beginning with an underscore are served.

---

## Limitations

- **Research use only. Not for clinical interpretation.**
- GRCh38 only; no liftover.
- Indel handling covers the coordinate shift and frameshift accounting, but not
  repeat-aware 3′ normalisation — align complex indels before entering them.
- The splice PWM models only the core consensus: no branch point, no
  enhancers/silencers, no secondary structure, no competition between sites.
- UniProt residue numbering follows the canonical isoform. If the chosen
  transcript translates to a different sequence, the app says so and withholds
  structural results rather than mapping across isoforms.
- One structure is one state. A flexible loop can sit differently in another
  entry, so contacts from a single experiment are not the only answer.
- Entries too large for the PDB file format are skipped; mmCIF is not parsed.
- Phases 5–7 of the original plan (membrane trafficking, intrinsic activity,
  integrated mechanistic interpretation) are **not implemented**, because they
  have no validated models behind them. The refusal fields in Phase 2 mark
  exactly where they would attach.

## Licence

BSD 3-Clause, Copyright 2026 Moffitt Cancer Center. See `LICENSE`.

This covers **this repository's own code only**. Everything else keeps the
terms it came with, and those terms are not all alike:

| Component | Terms |
|---|---|
| ESM-2 weights | MIT (Meta AI) — usable here |
| AlphaMissense table | CC BY-NC-SA 4.0 — **non-commercial only** |
| Illumina SpliceAI2 | restricts use in public prediction tools — which is why `scoreWithOnnxModel()` refuses rather than falling back |
| Ensembl, UniProt, RCSB PDB, AlphaFold DB, gnomAD, cBioPortal | each source's own terms; records are cached verbatim, not modified |

A permissive licence on this repository cannot relicense any of those, and
the third BSD clause cuts the other way too: nothing here grants the right
to use the Moffitt Cancer Center name to endorse a derived product.
