/**
 * app.test.mjs — pipeline-level rules that no single module owns.
 *
 * These drive the real Pipeline against the committed cache on disk, so the
 * gene records and the folding engine are the ones the application uses.
 *
 * The stub is installed per call, not at module scope: suites that restore
 * `realFetch` when their own tests run would otherwise clobber a stub set at
 * import time, and every assertion here would quietly fall back to the live
 * API. Anything outside data/ and public/ throws, so a cache miss fails the
 * test instead of silently going to the network.
 */
import { readFileSync, existsSync } from 'node:fs';
import { describe, itAsync, eq, ok } from './harness.mjs';
import { Pipeline } from '../src/app.js';
import { resetCacheMemo } from '../src/data/genecache.js';

const fromDisk = async (url) => {
  const path = String(url).replace(/^.*?(?=(?:\.\/)?(?:data|public)\/)/, '').replace(/^\.\//, '');
  if (!/^(data|public)\//.test(path) || !existsSync(path)) {
    throw new Error(`test tried to reach the network: ${String(url).slice(0, 80)}`);
  }
  const buf = readFileSync(path);
  return {
    ok: true, status: 200,
    json: async () => JSON.parse(buf.toString('utf8')),
    text: async () => buf.toString('utf8'),
    arrayBuffer: async () => buf.buffer.slice(buf.byteOffset, buf.byteOffset + buf.length),
  };
};

/** Run the pipeline with the cache served from disk, whatever else has run. */
const run = async (input, gene) => {
  const saved = globalThis.fetch;
  globalThis.fetch = fromDisk;
  // An earlier suite may have memoised an index fetched through its own
  // stub; without this the lookup never refetches and falls to the network.
  resetCacheMemo();
  try { return await new Pipeline().run(input, { gene }); }
  finally { globalThis.fetch = saved; resetCacheMemo(); }
};

describe('Folding needs a stated nucleotide', () => {
  // A protein-level input names a residue. The base behind it is inferred
  // from the transcript, and for many substitutions several bases are
  // equally consistent -- BRAF S5R has three, at two different positions.
  // A structure diagram marks one base and a ddG is the difference one base
  // makes, so neither may be computed from an inferred one.
  itAsync('refuses to fold a protein-level input', async () => {
    const r = await run('BRAF V600E', 'BRAF');
    ok(!r.fatal, `should resolve from cache: ${r.fatal}`);
    const f = r.stages.rnaFolding;
    ok(f, 'the stage must be reported, not silently omitted');
    eq(f.provenance, 'unavailable');
    eq(f.detail.reasonCode, 'nucleotide-not-specified');
    eq(f.value, null, 'no folding value may be reported');
    ok(/exact nucleotide/.test(f.reason), `the reason should say why: ${f.reason}`);
  });

  itAsync('refuses even where exactly one route exists', async () => {
    // V600E has a single route, so the base follows from the codon -- but
    // from the transcript this run chose, not from what the user stated.
    const r = await run('BRAF V600E', 'BRAF');
    ok(r.nucleotideFromProtein, `expected a protein-level resolution: ${r.fatal || ''}`);
    eq(r.nucleotideFromProtein.routes, 1);
    eq(r.stages.rnaFolding.provenance, 'unavailable');
  });

  itAsync('names the alternatives when the input is ambiguous', async () => {
    const r = await run('BRAF S5R', 'BRAF');
    ok(r.nucleotideFromProtein, `expected a protein-level resolution: ${r.fatal || ''}`);
    ok(r.nucleotideFromProtein.routes > 1, 'S5R should have several routes');
    const why = r.stages.rnaFolding.reason;
    for (const a of r.nucleotideFromProtein.alternatives) {
      ok(why.includes(a), `the refusal should list the alternative ${a}`);
    }
  });

  itAsync('still folds a genomic input', async () => {
    const r = await run('chr17:g.46010421C>G', 'MAPT');
    ok(!r.fatal, `should resolve: ${r.fatal}`);
    eq(r.nucleotideFromProtein, undefined, 'a genomic input is not inferred');
    ok(r.stages.rnaFolding, 'folding should be attempted');
    ok(r.stages.rnaFolding.detail?.reasonCode !== 'nucleotide-not-specified',
      'a stated nucleotide must not be refused');
  });
});


describe('NMD prediction', () => {
  // Rules and percentages: Lindeboom, Supek & Lehner 2016, Nat Genet
  // 48:1112-1118 (doi:10.1038/ng.3664). Each case below takes a different
  // branch, so a change to one rule cannot pass unnoticed behind another.
  const nmd = async (q, g) => {
    const r = await run(q, g);
    ok(!r.fatal, `${q} should resolve from cache: ${r.fatal}`);
    const n = r.stages.consequence?.truncation?.nmdPrediction;
    ok(n, `${q} should produce an NMD prediction`);
    return n;
  };

  itAsync('triggers on the canonical EJC geometry', async () => {
    const n = await nmd('chr10:g.87933147C>T', 'PTEN');   // PTEN R130*
    eq(n.value, 'triggered');
    eq(n.provenance, 'derived-model', 'a rule set is a model, not a measurement');
    ok(n.detail.caveat, 'a prediction from geometry must carry its caveat');
  });

  itAsync('spares a stop inside the last 50 nt', async () => {
    const n = await nmd('TP53 K351*', 'TP53');
    eq(n.value, 'escape');
    ok(n.detail.distanceToLastJunction < 50);
  });

  itAsync('spares a stop close to the start codon', async () => {
    // Downstream EJC present, so the EJC rule alone would say triggered.
    const n = await nmd('TP53 E2*', 'TP53');
    eq(n.value, 'escape');
    ok(n.detail.codingNtFromStart <= 100);
    ok(n.detail.distanceToLastJunction >= 50,
      'this case must override the EJC rule, not merely agree with it');
  });

  itAsync('is uncertain in a long exon', async () => {
    const n = await nmd('AR Q68*', 'AR');        // AR exon 1 is 2742 nt
    eq(n.value, 'uncertain');
    ok(n.detail.exonLength > 400);
  });

  itAsync('does not invent the rule it cannot apply', async () => {
    // Distance from the PTC to the normal stop also attenuates NMD, but the
    // published effect is defined against a cohort distribution. Encoding a
    // threshold for it would be making one up.
    const n = await nmd('chr10:g.87933147C>T', 'PTEN');
    ok(/cohort distribution/.test(n.detail.notApplied));
  });
});

describe('A protein name must match the coordinate beside it', () => {
  itAsync('accepts a correct pairing and folds it', async () => {
    const r = await run('BRAF V600E chr7:g.140753336A>T', 'BRAF');
    ok(!r.fatal, `should resolve: ${r.fatal}`);
    eq(r.stages.consequence.proteinChange.value, 'p.Val600Glu');
    ok(r.stages.rnaFolding.detail?.reasonCode !== 'nucleotide-not-specified',
      'the nucleotide is stated here, so folding must not be refused');
  });

  itAsync('refuses a protein name paired with another variant coordinate', async () => {
    // chr17:g.7675088C>T is TP53 R175H. Pairing it with "BRAF V600E" would
    // otherwise produce a confident report on a variant nobody asked about.
    const r = await run('BRAF V600E chr17:g.7675088C>T', 'TP53');
    ok(r.fatal, 'a mismatched pairing must stop the run');
    ok(/Val600Glu/.test(r.fatal) && /Arg175His/.test(r.fatal),
      `the refusal should name both readings: ${r.fatal}`);
    eq(r.stages.rnaFolding, undefined, 'nothing downstream may be reported');
  });
});
