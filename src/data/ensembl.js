/**
 * ensembl.js — transcript models and genomic sequence from the Ensembl REST API.
 *
 * https://rest.ensembl.org — public, CORS-enabled, no key required.
 * Coordinates returned are 1-based inclusive on the forward strand, which is
 * exactly the convention Transcript expects.
 */

import { getURL, FetchError } from './http.js';
import { Transcript } from '../core/transcript.js';
import { normalizeChrom } from '../core/hgvs.js';

export const ENSEMBL_BASE = 'https://rest.ensembl.org';
export const ASSEMBLY = 'GRCh38';

const j = '?content-type=application/json';

/** All transcripts of a gene symbol, with MANE/canonical flags where present. */
export async function lookupGene(symbol, { species = 'homo_sapiens' } = {}) {
  const url = `${ENSEMBL_BASE}/lookup/symbol/${species}/${encodeURIComponent(symbol)}${j}&expand=1`;
  const { data, fromCache } = await getURL(url);
  if (!data || !data.id) throw new FetchError(`no gene record returned for "${symbol}"`, { url });
  const transcripts = (data.Transcript || []).map((t) => ({
    id: t.id,
    displayName: t.display_name,
    biotype: t.biotype,
    isCanonical: t.is_canonical === 1 || t.is_canonical === true,
    isMane: Array.isArray(t.MANE) ? t.MANE.length > 0 : false,
    length: t.length,
    hasTranslation: !!t.Translation,
    start: t.start, end: t.end,
  }));
  // Protein-coding first, MANE/canonical at the top.
  transcripts.sort((a, b) =>
    (b.isMane - a.isMane) || (b.isCanonical - a.isCanonical) ||
    ((b.biotype === 'protein_coding') - (a.biotype === 'protein_coding')) ||
    (b.length - a.length)
  );
  return {
    id: data.id, symbol: data.display_name || symbol,
    chrom: normalizeChrom(data.seq_region_name),
    start: data.start, end: data.end, strand: data.strand,
    description: data.description, assembly: data.assembly_name || ASSEMBLY,
    transcripts, fromCache,
    source: `Ensembl ${data.assembly_name || ASSEMBLY} gene ${data.id}`,
  };
}

/** A single transcript's exon/CDS structure. */
export async function lookupTranscript(transcriptId) {
  const url = `${ENSEMBL_BASE}/lookup/id/${encodeURIComponent(transcriptId)}${j}&expand=1`;
  const { data } = await getURL(url);
  if (!data || !data.id) throw new FetchError(`no transcript record for "${transcriptId}"`, { url });
  if (!Array.isArray(data.Exon) || !data.Exon.length) {
    throw new FetchError(`transcript ${transcriptId} returned no exons`, { url });
  }
  return {
    id: data.id,
    gene: data.Parent,
    displayName: data.display_name,
    biotype: data.biotype,
    chrom: normalizeChrom(data.seq_region_name),
    strand: data.strand === -1 ? -1 : 1,
    start: data.start, end: data.end,
    assembly: data.assembly_name || ASSEMBLY,
    exons: data.Exon.map((e) => ({ start: e.start, end: e.end })),
    translation: data.Translation
      ? { id: data.Translation.id, start: data.Translation.start, end: data.Translation.end,
          length: data.Translation.length }
      : null,
    source: `Ensembl ${data.assembly_name || ASSEMBLY} transcript ${data.id}`,
  };
}

/** Forward-strand genomic sequence for a region. */
export async function fetchRegionSequence(chrom, start, end, { species = 'human' } = {}) {
  if (end < start) throw new Error('fetchRegionSequence: end < start');
  const span = end - start + 1;
  if (span > 2_000_000) {
    throw new Error(`refusing to fetch ${span} nt in one request; narrow the region`);
  }
  const url =
    `${ENSEMBL_BASE}/sequence/region/${species}/${normalizeChrom(chrom)}:${start}..${end}:1` +
    `${j}&coord_system_version=${ASSEMBLY}`;
  const { data } = await getURL(url);
  if (!data || !data.seq) throw new FetchError(`no sequence returned for ${chrom}:${start}-${end}`, { url });
  if (data.seq.length !== span) {
    throw new FetchError(
      `sequence length mismatch: requested ${span} nt, received ${data.seq.length} nt`, { url }
    );
  }
  return { seq: data.seq.toUpperCase(), start, end, chrom: normalizeChrom(chrom), source: `Ensembl ${ASSEMBLY}` };
}

/**
 * Build a fully populated Transcript, fetching the locus sequence with flank.
 */
export async function buildTranscript(transcriptId, { flank = 300 } = {}) {
  const t = await lookupTranscript(transcriptId);
  const lo = Math.max(1, t.start - flank);
  const hi = t.end + flank;
  const region = await fetchRegionSequence(t.chrom, lo, hi);
  const tx = new Transcript({
    id: t.id, gene: t.displayName || t.gene, chrom: t.chrom, strand: t.strand,
    exons: t.exons,
    cdsStart: t.translation ? t.translation.start : null,
    cdsEnd: t.translation ? t.translation.end : null,
    genomicSeq: region.seq, genomicSeqStart: lo,
    source: t.source,
  });
  return { tx, meta: t, region };
}

/**
 * Verify the reconstructed protein against Ensembl's own translation.
 * This is a genuine correctness check of the coordinate model against an
 * independent source, and its result is reported rather than assumed.
 */
export async function verifyTranslation(tx, translationId) {
  const url = `${ENSEMBL_BASE}/sequence/id/${encodeURIComponent(translationId)}${j}&type=protein`;
  const { data } = await getURL(url);
  if (!data || !data.seq) return { ok: false, reason: 'no reference translation returned' };
  const ours = tx.proteinSequence();
  if (!ours) return { ok: false, reason: 'local translation unavailable' };
  const mine = ours.protein.replace(/\*$/, '');
  const theirs = String(data.seq).toUpperCase().replace(/\*$/, '');
  if (mine === theirs) {
    return { ok: true, length: mine.length, reference: translationId };
  }
  let firstDiff = -1;
  for (let i = 0; i < Math.max(mine.length, theirs.length); i++) {
    if (mine[i] !== theirs[i]) { firstDiff = i + 1; break; }
  }
  return {
    ok: false,
    reason:
      `reconstructed protein differs from Ensembl ${translationId}: ` +
      `lengths ${mine.length} vs ${theirs.length}, first difference at residue ${firstDiff}`,
    firstDiff, ourLength: mine.length, refLength: theirs.length,
  };
}
