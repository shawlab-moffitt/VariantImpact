/**
 * genecache.test.mjs — the repository's own reference store.
 *
 * Runs offline: fetch is stubbed, so these exercise the cache logic itself
 * rather than the network.
 */
import { describe, it, itAsync, eq, ok } from './harness.mjs';
import { plusTranscript, ORF } from './fixtures.mjs';
import {
  loadIndex, loadGeneRecord, transcriptFromRecord, geneFromRecord,
  verifyAgainstRecord, notCached, ageDays, STALE_AFTER_DAYS,
} from '../src/data/genecache.js';
import { isUnavailable } from '../src/core/evidence.js';
import { peptide } from '../src/core/seq.js';

/** A cache record describing the synthetic minigene, in the real format. */
function makeRecord({ retrievedAt = new Date().toISOString(), locus = true } = {}) {
  const tx = plusTranscript();
  const prot = peptide(tx.proteinSequence().protein);
  return {
    schemaVersion: 1,
    symbol: 'MINI',
    provenance: {
      source: 'Ensembl REST GRCh38', assembly: 'GRCh38', retrievedAt,
      endpoints: ['https://rest.ensembl.org/lookup/symbol/homo_sapiens/MINI'],
    },
    gene: { id: 'ENSG_TEST', chrom: 'chrTest', start: 1001, end: 1200, strand: 1, description: 'test' },
    primary: 'MINI_PLUS',
    transcripts: [{ id: 'MINI_PLUS', isManeSelect: true, isCanonical: true, hasTranslation: true, biotype: 'protein_coding', length: 100 }],
    model: {
      id: 'MINI_PLUS',
      exons: [{ start: 1001, end: 1030 }, { start: 1081, end: 1110 }, { start: 1161, end: 1200 }],
      cdsStart: 1011, cdsEnd: 1191,
      translationId: 'ENSP_TEST', proteinLength: prot.length, proteinSeq: prot,
      locus: locus ? { start: 1001, end: 1200, seq: tx.genomicSeq } : null,
      locusOmittedBecause: locus ? null : 'locus span exceeds the cache limit',
    },
    checksums: { locus: 'abc', protein: 'def' },
  };
}

const realFetch = globalThis.fetch;
const stub = (routes) => {
  globalThis.fetch = async (url) => {
    const key = Object.keys(routes).find((k) => String(url).includes(k));
    if (!key) return { ok: false, status: 404, json: async () => ({}) };
    const v = routes[key];
    if (v === 'throw') throw new Error('network down');
    return { ok: true, status: 200, json: async () => v };
  };
};
const restore = () => { globalThis.fetch = realFetch; };

describe('Rebuilding a transcript from a cache record', () => {
  const rec = makeRecord();

  it('reconstructs the identical CDS', () => {
    const built = transcriptFromRecord(rec);
    ok(built, 'should build');
    eq(built.tx.cdsSequence(), ORF);
  });

  it('reconstructs the identical protein', () => {
    const built = transcriptFromRecord(rec);
    eq(built.tx.proteinSequence().protein, 'MKPGFDHSSALKPGFDHSSALIVTRE*');
  });

  it('labels the source as a cache with its retrieval date', () => {
    const built = transcriptFromRecord(rec);
    ok(built.tx.source.includes('repository cache'), built.tx.source);
    ok(built.provenance.source.includes('retrieved'), built.provenance.source);
    eq(built.provenance.value.mode, 'repository cache');
  });

  it('records the endpoints the data originally came from', () => {
    const built = transcriptFromRecord(rec);
    ok(built.provenance.value.endpoints[0].includes('rest.ensembl.org'));
  });

  it('refuses a transcript the cache does not hold', () =>
    eq(transcriptFromRecord(rec, { transcriptId: 'ENST_OTHER' }), null));

  it('refuses a record whose locus was too large to cache', () =>
    eq(transcriptFromRecord(makeRecord({ locus: false })), null));

  it('exposes the gene summary in the live client\u2019s shape', () => {
    const g = geneFromRecord(rec);
    eq(g.symbol, 'MINI');
    eq(g.fromCache, true);
    eq(g.canonicalTranscript, 'MINI_PLUS');
  });
});

describe('Snapshot age', () => {
  it('reports a fresh snapshot as not stale', () => {
    const built = transcriptFromRecord(makeRecord());
    eq(built.provenance.detail.stale, false);
    eq(built.provenance.detail.staleNote, null);
  });

  it('flags an old snapshot and says how to refresh it', () => {
    const old = new Date(Date.now() - (STALE_AFTER_DAYS + 40) * 86400000).toISOString();
    const built = transcriptFromRecord(makeRecord({ retrievedAt: old }));
    eq(built.provenance.detail.stale, true);
    ok(built.provenance.detail.staleNote.includes('build-cache'));
  });

  it('computes age in whole days', () => {
    const d = new Date(Date.now() - 3 * 86400000).toISOString();
    eq(ageDays(d), 3);
  });

  it('returns null for an unparsable date', () => eq(ageDays('not a date'), null));
});

describe('Verification against the cached reference translation', () => {
  it('accepts a matching reconstruction', () => {
    const rec = makeRecord();
    const built = transcriptFromRecord(rec);
    const v = verifyAgainstRecord(rec, built.tx);
    ok(v.ok, v.reason);
    eq(v.length, 26);
  });

  it('catches a coordinate error that changes the protein', () => {
    const rec = makeRecord();
    const built = transcriptFromRecord(rec);
    // Corrupt the stored reference so the two disagree.
    rec.model.proteinSeq = 'MKPGFDHSSALKPGFDHSSALIVTRQ';
    const v = verifyAgainstRecord(rec, built.tx);
    eq(v.ok, false);
    eq(v.firstDiff, 26);
  });

  it('refuses when the record carries no reference translation', () => {
    const rec = makeRecord();
    const built = transcriptFromRecord(rec);
    rec.model.proteinSeq = null;
    eq(verifyAgainstRecord(rec, built.tx).ok, false);
  });
});

describe('Cache lookup and graceful absence', () => {
  itAsync('reads a gene listed in the index', async () => {
    stub({ 'index.json': { schemaVersion: 1, genes: { MINI: { file: 'MINI.json' } } },
           'MINI.json': makeRecord() });
    await loadIndex({ force: true });
    const rec = await loadGeneRecord('MINI');
    ok(rec, 'record should load');
    eq(rec.symbol, 'MINI');
    restore();
  });

  itAsync('returns null for a gene not in the index, without throwing', async () => {
    stub({ 'index.json': { schemaVersion: 1, genes: {} } });
    await loadIndex({ force: true });
    eq(await loadGeneRecord('NOPE'), null);
    restore();
  });

  itAsync('treats a missing index as an empty cache rather than an error', async () => {
    globalThis.fetch = async () => ({ ok: false, status: 404, json: async () => ({}) });
    const idx = await loadIndex({ force: true });
    eq(idx.available, false);
    eq(Object.keys(idx.genes).length, 0);
    restore();
  });

  itAsync('survives a network failure reading the index', async () => {
    globalThis.fetch = async () => { throw new Error('offline'); };
    const idx = await loadIndex({ force: true });
    eq(idx.available, false);
    restore();
  });

  it('explains the fallback when a gene is not cached', () => {
    const e = notCached('XYZ');
    ok(isUnavailable(e));
    ok(e.reason.includes('genes.txt'), e.reason);
    ok(e.reason.includes('falling back'));
  });
});

describe('Non-AUG initiation is a convention, not a mismatch', () => {
  // MYC, VEGFA and WT1 all start at a near-cognate codon. The initiator tRNA
  // loads methionine whatever the codon reads, so Ensembl's reference begins
  // with M while a literal translation of the genome gives L. Three genes
  // failing verification for being annotated correctly would teach a reader
  // to ignore the check, which is worse than not having one.
  const recFor = (proteinSeq) => ({
    model: { translationId: 'ENSP_TEST', proteinSeq },
  });
  const txFor = (protein) => ({ proteinSequence: () => ({ protein }) });

  it('accepts a first residue that differs only by the initiator convention', () => {
    const v = verifyAgainstRecord(recFor('MDFFRVVE'), txFor('LDFFRVVE*'));
    eq(v.ok, true);
    eq(v.nonCanonicalStart, true);
    ok(v.note.includes('near-cognate'));
    ok(v.note.includes('Every other residue is identical'));
  });

  it('still rejects a difference anywhere past residue 1', () => {
    const v = verifyAgainstRecord(recFor('MDFFRVVE'), txFor('LDFFRVVQ*'));
    eq(v.ok, false);
    eq(v.nonCanonicalStart, undefined);
  });

  it('still rejects a length difference', () => {
    eq(verifyAgainstRecord(recFor('MDFFRVVE'), txFor('LDFFRVV*')).ok, false);
  });

  it('does not excuse a reference that itself lacks the initiator', () => {
    // Only the ours-is-not-M / theirs-is-M direction is the convention.
    eq(verifyAgainstRecord(recFor('LDFFRVVE'), txFor('MDFFRVVE*')).ok, false);
  });

  it('reports an exact match without the note', () => {
    const v = verifyAgainstRecord(recFor('MDFFRVVE'), txFor('MDFFRVVE*'));
    eq(v.ok, true);
    eq(v.note, undefined);
  });
});
