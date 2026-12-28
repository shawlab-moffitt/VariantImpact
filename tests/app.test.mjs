/**
 * app.test.mjs — pipeline-level rules that no single module owns.
 *
 * These drive the real Pipeline with fetch served from the committed cache
 * on disk, so the gene records and the folding engine are the ones the
 * application uses. Network calls that the pipeline makes for optional
 * enrichment (cBioPortal, gnomAD) fail closed and are not asserted on.
 */
import { readFileSync, existsSync } from 'node:fs';
import { describe, itAsync, eq, ok } from './harness.mjs';
import { Pipeline } from '../src/app.js';

const realFetch = globalThis.fetch;

/** Serve ./data and ./public from disk; refuse everything else. */
globalThis.fetch = async (url) => {
  const u = String(url).replace(/^.*?(?=(?:\.\/)?(?:data|public)\/)/, '');
  const path = u.replace(/^\.\//, '');
  if (/^(data|public)\//.test(path) && existsSync(path)) {
    const buf = readFileSync(path);
    return {
      ok: true, status: 200,
      json: async () => JSON.parse(buf.toString('utf8')),
      text: async () => buf.toString('utf8'),
      arrayBuffer: async () => buf.buffer.slice(buf.byteOffset, buf.byteOffset + buf.length),
    };
  }
  return { ok: false, status: 404, json: async () => ({}), text: async () => '' };
};

const run = async (input, gene) => new Pipeline().run(input, { gene });

describe('Folding needs a stated nucleotide', () => {
  // A protein-level input names a residue. The base behind it is inferred
  // from the transcript, and for many substitutions several bases are
  // equally consistent -- BRAF S5R has three, at two different positions.
  // A structure diagram marks one base and a ddG is the difference one base
  // makes, so neither may be computed from an inferred one.
  itAsync('refuses to fold a protein-level input', async () => {
    const r = await run('BRAF V600E', 'BRAF');
    if (r.fatal) return;                       // cache lacks BRAF in this tree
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
    if (r.fatal || !r.nucleotideFromProtein) return;
    eq(r.nucleotideFromProtein.routes, 1);
    eq(r.stages.rnaFolding.provenance, 'unavailable');
  });

  itAsync('names the alternatives when the input is ambiguous', async () => {
    const r = await run('BRAF S5R', 'BRAF');
    if (r.fatal || !r.nucleotideFromProtein) return;
    ok(r.nucleotideFromProtein.routes > 1, 'S5R should have several routes');
    const why = r.stages.rnaFolding.reason;
    for (const a of r.nucleotideFromProtein.alternatives) {
      ok(why.includes(a), `the refusal should list the alternative ${a}`);
    }
  });

  itAsync('still folds a genomic input', async () => {
    const r = await run('chr17:g.46010421C>G', 'MAPT');
    if (r.fatal) return;
    eq(r.nucleotideFromProtein, undefined, 'a genomic input is not inferred');
    ok(r.stages.rnaFolding, 'folding should be attempted');
    ok(r.stages.rnaFolding.detail?.reasonCode !== 'nucleotide-not-specified',
      'a stated nucleotide must not be refused');
  });
});

export const restoreFetch = () => { globalThis.fetch = realFetch; };
