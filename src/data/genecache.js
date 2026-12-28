/**
 * genecache.js — the repository's own reference store.
 *
 * Reference records are fetched once by tools/build-cache.mjs and committed
 * into data/genes/. At page load they are served from the application's own
 * origin, so the common path touches no third-party service.
 *
 * This is a cache, not a separate authority. Every record carries the
 * endpoints it came from, the assembly and the retrieval timestamp, and this
 * module reports it as "Ensembl GRCh38, retrieved <date>" with the snapshot's
 * age attached. A stale cache is still labelled honestly rather than being
 * passed off as current, and anything not cached falls back to a live lookup.
 */

import { annotated, unavailable } from '../core/evidence.js';
import { Transcript } from '../core/transcript.js';
import { normalizeChrom } from '../core/hgvs.js';

export const CACHE_DIR = new URL('../../data/genes/', import.meta.url).href;

/** Age beyond which the UI should say the snapshot is old. */
export const STALE_AFTER_DAYS = 180;

let indexPromise = null;
const recordCache = new Map();

/**
 * Drop the memoised index and records. The application never needs this --
 * the cache is immutable for the life of a page -- but a test that installs
 * its own fetch inherits whatever an earlier one memoised, and a poisoned
 * index silently sends every lookup to the network instead.
 */
export function resetCacheMemo() {
  indexPromise = null;
  recordCache.clear();
}

/** The manifest of cached genes. Absent or unreadable means "no cache". */
export async function loadIndex({ force = false } = {}) {
  if (indexPromise && !force) return indexPromise;
  indexPromise = (async () => {
    try {
      const res = await fetch(`${CACHE_DIR}index.json`, { headers: { Accept: 'application/json' } });
      if (!res.ok) return { genes: {}, available: false, reason: `index.json returned ${res.status}` };
      const data = await res.json();
      return { ...data, genes: data.genes || {}, available: true };
    } catch (e) {
      return { genes: {}, available: false, reason: e.message };
    }
  })();
  return indexPromise;
}

export async function isCached(symbol) {
  const idx = await loadIndex();
  return !!idx.genes[String(symbol || '').toUpperCase()];
}

export function ageDays(retrievedAt) {
  const t = Date.parse(retrievedAt);
  if (!Number.isFinite(t)) return null;
  return Math.max(0, Math.round((Date.now() - t) / 86400000));
}

/** Fetch one cached gene record, or null when it is not cached. */
export async function loadGeneRecord(symbol) {
  const key = String(symbol || '').toUpperCase();
  if (recordCache.has(key)) return recordCache.get(key);
  const idx = await loadIndex();
  const entry = idx.genes[key];
  if (!entry) return null;
  try {
    // Fall back to the conventional name. An index written without `file`
    // would otherwise disable the cache for every gene, silently, with the
    // only symptom being that every lookup goes to the network.
    const name = entry.file || `${key}.json`;
    const res = await fetch(`${CACHE_DIR}${name}`, { headers: { Accept: 'application/json' } });
    if (!res.ok) return null;
    const rec = await res.json();
    if (!rec || ![1, 2].includes(rec.schemaVersion) || !rec.model) return null;
    recordCache.set(key, rec);
    return rec;
  } catch {
    return null;   // a cache miss must never be fatal; the caller falls back
  }
}

/**
 * Build a Transcript from a cached record.
 * @returns {{tx:Transcript, meta:Object, provenance:Object}|null}
 */
/**
 * Flatten a record's stored sequence into one string for Transcript.
 *
 * Schema 2 stores exon neighbourhoods, not a contiguous block, so the gaps
 * between them are filled with N. That is the whole mechanism by which
 * "beyond the stored flank" stays distinguishable from sequence: N is not a
 * base, so anything that reads one can tell it has nothing, and the splice
 * scorer refuses windows containing them instead of scoring noise. Padding
 * with a real base, or silently shifting coordinates to close the gaps,
 * would turn an absence into a confident wrong answer.
 *
 * Schema 1 records hold a single contiguous block and pass through unchanged.
 */
export function assembleSequence(model) {
  if (model?.locus?.seq) {                                  // schema 1
    return { seq: model.locus.seq, start: model.locus.start, gaps: 0 };
  }
  const segs = model?.sequence?.segments;
  if (!Array.isArray(segs) || !segs.length) return null;
  const start = segs[0].start;
  let seq = '';
  let cursor = start;
  let gaps = 0;
  for (const g of segs) {
    if (g.start > cursor) { seq += 'N'.repeat(g.start - cursor); gaps++; }
    seq += g.seq;
    cursor = g.end + 1;
  }
  return { seq, start, gaps, storedNt: model.sequence.storedNt, flank: model.sequence.flank };
}

export function transcriptFromRecord(rec, { transcriptId = null } = {}) {
  const m = rec.model;
  if (transcriptId && transcriptId !== m.id) return null;   // only the primary is cached
  const assembled = assembleSequence(m);
  if (!assembled) return null;                              // no sequence in this record
  const age = ageDays(rec.provenance.retrievedAt);
  const tx = new Transcript({
    id: m.id,
    gene: rec.symbol,
    chrom: normalizeChrom(rec.gene.chrom),
    strand: rec.gene.strand,
    exons: m.exons,
    cdsStart: m.cdsStart,
    cdsEnd: m.cdsEnd,
    genomicSeq: assembled.seq,
    genomicSeqStart: assembled.start,
    source:
      `${rec.provenance.source} ${m.id}, retrieved ${rec.provenance.retrievedAt.slice(0, 10)} ` +
      `(repository cache)`,
  });
  return {
    tx,
    meta: {
      id: m.id,
      gene: rec.gene.id,
      displayName: rec.symbol,
      chrom: normalizeChrom(rec.gene.chrom),
      strand: rec.gene.strand,
      assembly: rec.provenance.assembly,
      exons: m.exons,
      translation: m.translationId
        ? { id: m.translationId, start: m.cdsStart, end: m.cdsEnd, length: m.proteinLength }
        : null,
      source: tx.source,
    },
    provenance: annotated(
      {
        mode: 'repository cache',
        retrievedAt: rec.provenance.retrievedAt,
        ageDays: age,
        assembly: rec.provenance.assembly,
        endpoints: rec.provenance.endpoints,
      },
      {
        source: `${rec.provenance.source}, retrieved ${rec.provenance.retrievedAt.slice(0, 10)}`,
        method:
          'read from this repository\u2019s committed copy of the public Ensembl ' +
          'record rather than from a live request',
        detail: {
          stale: age !== null && age > STALE_AFTER_DAYS,
          ageDays: age,
          staleNote: age !== null && age > STALE_AFTER_DAYS
            ? `this snapshot is ${age} days old; rerun tools/build-cache.mjs to refresh it`
            : null,
        },
      }
    ),
  };
}

/** Gene-level summary shaped like the live Ensembl client's, for one cached gene. */
export function geneFromRecord(rec) {
  return {
    id: rec.gene.id,
    symbol: rec.symbol,
    chrom: normalizeChrom(rec.gene.chrom),
    start: rec.gene.start,
    end: rec.gene.end,
    strand: rec.gene.strand,
    description: rec.gene.description,
    assembly: rec.provenance.assembly,
    canonicalTranscript: rec.primary,
    transcripts: rec.transcripts || [],
    fromCache: true,
    source: `${rec.provenance.source} gene ${rec.gene.id} (repository cache)`,
  };
}

/** Cached reference translation, for the self-check the live path also runs. */
export function verifyAgainstRecord(rec, tx) {
  const ours = tx.proteinSequence();
  const theirs = rec.model.proteinSeq;
  if (!ours || !theirs) {
    return { ok: false, reason: 'no reference translation in the cached record' };
  }
  const mine = ours.protein.replace(/\*$/, '');
  const ref = theirs.replace(/\*$/, '');
  if (mine === ref) {
    return { ok: true, length: mine.length, reference: rec.model.translationId };
  }
  // Non-AUG initiation. A near-cognate start codon (CUG, GUG, UUG) still
  // loads initiator methionine, so Ensembl writes M at residue 1 while a
  // literal translation of the genomic sequence gives the codon's own amino
  // acid. MYC, VEGFA and WT1 all do this. Reporting it as a mismatch would
  // mean three genes permanently failing verification for being annotated
  // correctly, which teaches the reader to ignore the check.
  if (mine.length === ref.length && ref[0] === 'M' && mine[0] !== 'M' &&
      mine.slice(1) === ref.slice(1)) {
    return {
      ok: true,
      length: mine.length,
      reference: rec.model.translationId,
      note:
        `residue 1 translates as ${mine[0]} from a near-cognate start codon; ` +
        `initiator methionine is loaded regardless, so the reference reads M. ` +
        `Every other residue is identical.`,
      nonCanonicalStart: true,
    };
  }
  let firstDiff = -1;
  for (let i = 0; i < Math.max(mine.length, theirs.length); i++) {
    if (mine[i] !== theirs[i]) { firstDiff = i + 1; break; }
  }
  return {
    ok: false,
    reason:
      `reconstructed protein differs from the cached ${rec.model.translationId}: ` +
      `lengths ${mine.length} vs ${theirs.length}, first difference at residue ${firstDiff}`,
    firstDiff,
  };
}

/** Reported when a gene is absent from the cache, before falling back. */
export function notCached(symbol) {
  return unavailable(
    `${symbol} is not in the repository cache; falling back to a live Ensembl ` +
    `lookup, which is slower and occasionally unavailable. Add it to ` +
    `data/genes/genes.txt and rerun tools/build-cache.mjs to cache it.`
  );
}
