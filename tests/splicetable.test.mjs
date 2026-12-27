/**
 * splicetable.test.mjs — precomputed splice scores.
 *
 * The behaviour under test is a three-way distinction the rest of the
 * application depends on: scored and flagged, scored and cleared, and never
 * scored. Collapsing the last two is the bug that let CD33 rs12459419 pass
 * without comment.
 */
import { describe, it, itAsync, eq, ok, close } from './harness.mjs';
import { lookup, wasScored, bandFor, BANDS, loadIndex, loadTable } from '../src/data/splicetable.js';
import { isUnavailable, Provenance } from '../src/core/evidence.js';

const TABLE = (() => {
  const entries = [
    [51225221, 'T', 0.91, 0.03, 0.00, 0.02, -4, 11, 0, 6],
    [51225221, 'G', 0.15, 0.00, 0.00, 0.00, -4, 0, 0, 0],
    [51225400, 'A', 0.00, 0.62, 0.00, 0.00, 0, -9, 0, 0],
  ];
  const byPos = new Map();
  for (const e of entries) {
    if (!byPos.has(e[0])) byPos.set(e[0], []);
    byPos.get(e[0]).push(e);
  }
  return {
    schemaVersion: 1, symbol: 'CD33', chrom: '19', assembly: 'GRCh38',
    provenance: {
      model: 'OpenSpliceAI 10000nt OSAI-MANE', computedAt: '2026-12-27T00:00:00Z',
      computedOn: 'test cluster', scope: 'locus', threshold: 0.01,
    },
    scoredIntervals: [[51225000, 51225600]],
    variantsScored: 1800, variantsRetained: 3,
    entries, byPos,
  };
})();

describe('Scored and flagged', () => {
  const e = lookup(TABLE, { pos: 51225221, alt: 'T' });

  it('is model inference, with the model named', () => {
    eq(e.provenance, Provenance.MODEL_INFERENCE);
    ok(e.source.includes('OpenSpliceAI'));
    ok(e.source.includes('test cluster'));
  });

  it('reports the strongest event and its delta', () => {
    close(e.value, 0.91, 1e-9);
    eq(e.detail.top.kind, 'acceptor gain');
    eq(e.detail.top.offset, -4);
  });

  it('ranks all four event types', () => {
    eq(e.detail.all.length, 4);
    ok(e.detail.all[0].delta >= e.detail.all[3].delta);
  });

  it('bands the score against the published cut-offs', () => {
    eq(e.detail.band, 'high precision');
    eq(bandFor(0.55).label, 'recommended');
    eq(bandFor(0.25).label, 'high recall');
    eq(bandFor(0.05).label, 'below the usual cut-offs');
  });

  it('says the cut-offs are conventions, not probabilities', () =>
    ok(e.detail.caveat.includes('not probabilities')));

  it('distinguishes alternative alleles at the same position', () => {
    const g = lookup(TABLE, { pos: 51225221, alt: 'G' });
    close(g.value, 0.15, 1e-9);
    eq(g.detail.band, 'below the usual cut-offs');
  });
});

describe('Scored and cleared is a real negative, not a gap', () => {
  // Inside the scored interval, absent from the entries.
  const e = lookup(TABLE, { pos: 51225100, alt: 'A' });

  it('is reported as model inference, not as unavailable', () => {
    ok(!isUnavailable(e), 'a scored negative must not be an absence');
    eq(e.provenance, Provenance.MODEL_INFERENCE);
  });

  it('says the model looked and found nothing', () => {
    eq(e.detail.belowThreshold, true);
    ok(e.detail.interpretation.includes('negative result, not a gap'));
  });

  it('still records the threshold it was judged against', () =>
    eq(e.detail.threshold, 0.01));

  it('does not overclaim: a low score is not proof', () =>
    ok(e.detail.caveat.includes('not proof of none')));
});

describe('Never scored is an absence, and says so', () => {
  const e = lookup(TABLE, { pos: 51230000, alt: 'A' });

  it('is unavailable', () => ok(isUnavailable(e)));

  it('states that it was not assessed and why that differs from no effect', () => {
    ok(e.reason.includes('not assessed'));
    ok(e.reason.includes('not the same as having no effect'));
  });

  it('names the scope that was processed', () => eq(e.detail.notScored, true));

  it('knows which positions were covered', () => {
    eq(wasScored(TABLE, 51225221), true);
    eq(wasScored(TABLE, 51225600), true);
    eq(wasScored(TABLE, 51225601), false);
    eq(wasScored(null, 1), false);
  });
});

describe('Absent table', () => {
  it('explains that the gene has not been processed', () => {
    const e = lookup(null, { pos: 1, alt: 'A' });
    ok(isUnavailable(e));
    ok(e.reason.includes('has not been processed'));
  });

  it('refuses an incomplete variant', () =>
    ok(isUnavailable(lookup(TABLE, { pos: 51225221 }))));
});

describe('Index handling', () => {
  const realFetch = globalThis.fetch;
  itAsync('treats a missing index as no tables, without throwing', async () => {
    globalThis.fetch = async () => ({ ok: false, status: 404, json: async () => ({}) });
    const idx = await loadIndex({ force: true });
    eq(idx.available, false);
    eq(Object.keys(idx.genes).length, 0);
    globalThis.fetch = realFetch;
  });

  itAsync('returns null for a gene with no table', async () => {
    globalThis.fetch = async () => ({ ok: true, status: 200, json: async () => ({ schemaVersion: 1, genes: {} }) });
    await loadIndex({ force: true });
    eq(await loadTable('NOPE'), null);
    globalThis.fetch = realFetch;
  });

  it('declares every band with a note', () => {
    for (const b of BANDS) { ok(b.label); ok(b.note); }
  });
});
