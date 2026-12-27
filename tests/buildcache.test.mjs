/**
 * buildcache.test.mjs — the cache builder's transformation and verification
 * logic, with fetch stubbed.
 *
 * This script runs unattended in CI and writes the data the whole site
 * depends on, so its logic is tested rather than trusted. Response shapes
 * below match live Ensembl responses observed in December 2026.
 */
import { describe, it, itAsync, eq, ok } from './harness.mjs';
import { buildGene, verify, setRetryPolicy, retryPolicy, shouldSkip } from '../tools/build-cache.mjs';

// Exercise the failure paths without sleeping through the real backoff.
setRetryPolicy({ attempts: 2, baseDelayMs: 0, maxDelayMs: 0, politeDelayMs: 0 });

const realFetch = globalThis.fetch;

/**
 * A three-exon minus-strand gene on chr9, shaped exactly as Ensembl returns:
 *   exon  5001-5100, 5301-5400, 5601-5700   (300 nt spliced)
 *   CDS   5050 .. 5650  (genomic order, as Ensembl reports Translation)
 */
const EXONS = [{ start: 5001, end: 5100 }, { start: 5301, end: 5400 }, { start: 5601, end: 5700 }];
const LOCUS_START = 5001 - 300, LOCUS_END = 5700 + 300;
const LOCUS_SEQ = 'ACGT'.repeat(Math.ceil((LOCUS_END - LOCUS_START + 1) / 4))
  .slice(0, LOCUS_END - LOCUS_START + 1);

function routes(overrides = {}) {
  return {
    'lookup/symbol': {
      id: 'ENSG_TEST', display_name: 'TESTG', seq_region_name: '9', strand: -1,
      start: 5001, end: 5700, assembly_name: 'GRCh38', biotype: 'protein_coding',
      description: 'test gene', canonical_transcript: 'ENST_TEST.3',
      Transcript: [
        { id: 'ENST_OTHER', is_canonical: 0, biotype: 'protein_coding', length: 200,
          MANE: [], display_name: 'TESTG-202',
          Translation: { id: 'ENSP_OTHER', start: 5050, end: 5650, length: 50 },
          Exon: EXONS },
        { id: 'ENST_TEST', is_canonical: 1, biotype: 'protein_coding', length: 300,
          MANE: [{ type: 'MANE_Select', refseq_match: 'NM_000000.1' }], display_name: 'TESTG-201',
          Translation: { id: 'ENSP_TEST', start: 5050, end: 5650, length: 100 },
          Exon: [...EXONS].reverse() },   // Ensembl returns descending on the minus strand
      ],
    },
    'sequence/region': { id: 'chr9', molecule: 'dna', seq: LOCUS_SEQ },
    'sequence/id': { id: 'ENSP_TEST', molecule: 'protein', seq: 'M'.repeat(100) },
    ...overrides,
  };
}

function stub(r, { fail = null } = {}) {
  const calls = [];
  globalThis.fetch = async (url) => {
    calls.push(String(url));
    if (fail && String(url).includes(fail)) {
      return { ok: false, status: 500, statusText: 'Server Error',
               headers: { get: () => null }, json: async () => ({}) };
    }
    const key = Object.keys(r).find((k) => String(url).includes(k));
    if (!key) return { ok: false, status: 404, statusText: 'Not Found',
                       headers: { get: () => null }, json: async () => ({}) };
    return { ok: true, status: 200, headers: { get: () => null }, json: async () => r[key] };
  };
  return calls;
}
const restore = () => { globalThis.fetch = realFetch; };

describe('Cache builder', () => {
  itAsync('selects the MANE Select transcript, not merely the first', async () => {
    stub(routes());
    const rec = await buildGene('TESTG');
    eq(rec.primary, 'ENST_TEST');
    eq(rec.transcripts[0].isManeSelect, true);
    restore();
  });

  itAsync('sorts exons ascending even though Ensembl returns them descending', async () => {
    stub(routes());
    const rec = await buildGene('TESTG');
    eq(rec.model.exons, EXONS);
    restore();
  });

  itAsync('stores CDS bounds in genomic order', async () => {
    stub(routes());
    const rec = await buildGene('TESTG');
    ok(rec.model.cdsStart < rec.model.cdsEnd);
    eq(rec.model.cdsStart, 5050);
    restore();
  });

  itAsync('records provenance: source, assembly, timestamp and endpoints', async () => {
    stub(routes());
    const rec = await buildGene('TESTG');
    eq(rec.provenance.assembly, 'GRCh38');
    ok(rec.provenance.source.includes('Ensembl'));
    ok(Date.parse(rec.provenance.retrievedAt) > 0, 'timestamp must parse');
    ok(rec.provenance.endpoints.length >= 2, 'endpoints must be listed');
    ok(rec.provenance.endpoints.every((u) => u.startsWith('https://rest.ensembl.org')));
    restore();
  });

  itAsync('reuses the exon model from the expanded gene lookup', async () => {
    // The gene lookup already carries Exon and Translation, so no second
    // per-transcript request should be made for them.
    const calls = stub(routes());
    await buildGene('TESTG');
    eq(calls.filter((u) => u.includes('lookup/id')).length, 0);
    restore();
  });

  itAsync('fetches the locus with flank and checks its length', async () => {
    stub(routes());
    const rec = await buildGene('TESTG');
    eq(rec.model.locus.start, LOCUS_START);
    eq(rec.model.locus.end, LOCUS_END);
    eq(rec.model.locus.seq.length, LOCUS_END - LOCUS_START + 1);
    restore();
  });

  itAsync('refuses a sequence whose length disagrees with the request', async () => {
    stub(routes({ 'sequence/region': { seq: 'ACGT' } }));
    let msg = '';
    try { await buildGene('TESTG'); } catch (e) { msg = e.message; }
    ok(msg.includes('length'), msg);
    restore();
  });

  itAsync('stores the reference protein for offline cross-checking', async () => {
    stub(routes());
    const rec = await buildGene('TESTG');
    eq(rec.model.proteinSeq.length, 100);
    eq(rec.model.translationId, 'ENSP_TEST');
    restore();
  });

  itAsync('throws rather than writing a partial record when a fetch fails', async () => {
    stub(routes(), { fail: 'sequence/region' });
    let threw = false;
    try { await buildGene('TESTG'); } catch { threw = true; }
    ok(threw, 'a failed fetch must not yield a record');
    restore();
  });

  itAsync('computes checksums for the stored sequences', async () => {
    stub(routes());
    const rec = await buildGene('TESTG');
    ok(/^[0-9a-f]{16}$/.test(rec.checksums.locus), rec.checksums.locus);
    ok(/^[0-9a-f]{16}$/.test(rec.checksums.protein));
    restore();
  });
});

describe('Cache record verification', () => {
  const good = () => ({
    model: {
      exons: [{ start: 10, end: 20 }, { start: 31, end: 40 }],
      cdsStart: 12, cdsEnd: 38,
      locus: { start: 5, end: 45, seq: 'A'.repeat(41) },
      proteinSeq: 'MKP', proteinLength: 3,
    },
  });

  it('accepts a coherent record', () => eq(verify(good()), []));

  it('rejects overlapping exons', () => {
    const r = good(); r.model.exons = [{ start: 10, end: 20 }, { start: 20, end: 30 }];
    ok(verify(r).some((p) => p.includes('overlap')), JSON.stringify(verify(r)));
  });

  it('rejects inverted CDS bounds', () => {
    const r = good(); r.model.cdsStart = 99;
    ok(verify(r).some((p) => p.includes('cdsStart')));
  });

  it('rejects a locus that does not cover every exon', () => {
    const r = good(); r.model.locus = { start: 15, end: 45, seq: 'A'.repeat(31) };
    ok(verify(r).some((p) => p.includes('cover')), JSON.stringify(verify(r)));
  });

  it('rejects a locus whose length disagrees with its coordinates', () => {
    const r = good(); r.model.locus.seq = 'A'.repeat(10);
    ok(verify(r).some((p) => p.includes('length mismatch')));
  });

  it('rejects non-nucleotide characters in the locus', () => {
    const r = good(); r.model.locus.seq = 'A'.repeat(40) + 'Z';
    ok(verify(r).some((p) => p.includes('non-ACGTN')));
  });

  it('rejects a protein length that disagrees with the stored sequence', () => {
    const r = good(); r.model.proteinLength = 99;
    ok(verify(r).some((p) => p.includes('protein length')));
  });

  it('rejects a record with no exons', () => {
    const r = good(); r.model.exons = [];
    ok(verify(r).some((p) => p.includes('no exons')));
  });
});

describe('Time budgets', () => {
  itAsync('abandons a gene once its budget is spent, instead of retrying forever', async () => {
    // Real (small) delays, so the budget is what stops it rather than
    // the attempt limit.
    setRetryPolicy({ attempts: 99, baseDelayMs: 50, maxDelayMs: 50 });
    const calls = stub(routes(), { fail: 'lookup/symbol' });
    const t0 = Date.now();
    let err = null;
    try {
      await buildGene('TESTG', { deadline: Date.now() + 120 });
    } catch (e) { err = e; }
    ok(err, 'should throw');
    eq(err.budget, true, 'must be flagged as a budget failure, not a data failure');
    ok(err.message.includes('time budget exhausted'), err.message);
    ok(Date.now() - t0 < 5000, 'must give up promptly rather than exhausting 99 attempts');
    ok(calls.length < 99, `made ${calls.length} calls; should have stopped early`);
    setRetryPolicy({ attempts: 2, baseDelayMs: 0, maxDelayMs: 0, politeDelayMs: 0 });
    restore();
  });

  itAsync('refuses to start a request when the deadline has already passed', async () => {
    const calls = stub(routes());
    let err = null;
    try { await buildGene('TESTG', { deadline: Date.now() - 1 }); } catch (e) { err = e; }
    eq(err?.budget, true);
    eq(calls.length, 0, 'no request should be made past the deadline');
    restore();
  });

  itAsync('distinguishes a budget timeout from a genuine data problem', async () => {
    // A malformed response is a data failure, not a budget failure.
    stub(routes({ 'sequence/region': { seq: 'ACGT' } }));
    let err = null;
    try { await buildGene('TESTG'); } catch (e) { err = e; }
    ok(err, 'should throw');
    ok(!err.budget, 'a length mismatch is not a budget failure');
    restore();
  });

  it('declares budgets that bound the whole job', () => {
    ok(retryPolicy.perGeneBudgetMs > 0, 'per-gene budget must be set');
    ok(retryPolicy.totalBudgetMs >= retryPolicy.perGeneBudgetMs);
    // 25 genes x the per-gene budget must not exceed the job budget by much,
    // or the later genes would never be attempted on a bad night.
    ok(retryPolicy.totalBudgetMs >= 10 * 60_000, 'job budget should allow a real run');
  });
});

describe('Deciding what to leave alone', () => {
  const DAY = 86400000;
  const now = Date.parse('2026-12-27T00:00:00Z');
  const index = { genes: {
    BRAF: { retrievedAt: new Date(now - 2 * DAY).toISOString() },
    PTEN: { retrievedAt: new Date(now - 90 * DAY).toISOString() },
    ODD:  { retrievedAt: 'not a date' },
  } };

  it('rebuilds everything by default', () => {
    for (const g of ['BRAF', 'PTEN', 'NEW']) {
      eq(shouldSkip(g, index, { now }).skip, false, g);
    }
  });

  it('always builds a gene that has never been cached', () => {
    eq(shouldSkip('NEW', index, { onlyMissing: true, now }).skip, false);
    eq(shouldSkip('NEW', index, { maxAgeDays: 365, now }).skip, false);
  });

  it('--only-missing leaves any cached gene alone, however old', () => {
    eq(shouldSkip('BRAF', index, { onlyMissing: true, now }).skip, true);
    eq(shouldSkip('PTEN', index, { onlyMissing: true, now }).skip, true);
    ok(shouldSkip('BRAF', index, { onlyMissing: true, now }).reason.includes('already cached'));
  });

  it('--max-age leaves fresh records alone but rebuilds stale ones', () => {
    eq(shouldSkip('BRAF', index, { maxAgeDays: 30, now }).skip, true, 'BRAF is 2 days old');
    eq(shouldSkip('PTEN', index, { maxAgeDays: 30, now }).skip, false, 'PTEN is 90 days old');
  });

  it('reports how old a skipped record is', () => {
    const r = shouldSkip('BRAF', index, { maxAgeDays: 30, now });
    ok(r.reason.includes('2 day'), r.reason);
  });

  it('rebuilds a record whose timestamp cannot be read', () => {
    eq(shouldSkip('ODD', index, { maxAgeDays: 30, now }).skip, false);
  });

  it('is case-insensitive about the symbol', () => {
    eq(shouldSkip('braf', index, { onlyMissing: true, now }).skip, true);
  });

  it('copes with no previous index at all', () => {
    eq(shouldSkip('BRAF', {}, { onlyMissing: true, now }).skip, false);
    eq(shouldSkip('BRAF', null, { onlyMissing: true, now }).skip, false);
  });
});
