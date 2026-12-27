/**
 * transcript.js — exon model and coordinate mapping.
 *
 * Coordinate conventions, stated explicitly because mixing them is the usual
 * source of off-by-one errors in variant tools:
 *   - Genomic positions are 1-based inclusive (Ensembl/VCF convention).
 *   - Exons are {start, end} 1-based inclusive, always start <= end in
 *     GENOMIC order regardless of strand.
 *   - cDNA positions are 1-based from the transcript 5' end (spliced).
 *   - CDS positions are 1-based from the A of the initiator ATG.
 *   - Protein positions are 1-based.
 *   - strand is +1 or -1.
 */

import { reverseComplement, normalizeDNA, translate, cdsPosToCodon } from './seq.js';

export class Transcript {
  /**
   * @param {Object} o
   * @param {string} o.id              e.g. ENST00000646891
   * @param {string} o.gene
   * @param {string} o.chrom
   * @param {1|-1} o.strand
   * @param {Array<{start:number,end:number}>} o.exons  genomic, any order
   * @param {number} [o.cdsStart]      genomic position of first coding base
   * @param {number} [o.cdsEnd]        genomic position of last coding base
   *                                   (cdsStart/cdsEnd given in GENOMIC order:
   *                                    cdsStart <= cdsEnd always)
   * @param {string} [o.genomicSeq]    sequence of the locus
   * @param {number} [o.genomicSeqStart] genomic position of genomicSeq[0]
   * @param {string} [o.source]
   */
  constructor(o) {
    if (o.strand !== 1 && o.strand !== -1) {
      throw new Error('Transcript: strand must be +1 or -1');
    }
    if (!Array.isArray(o.exons) || o.exons.length === 0) {
      throw new Error('Transcript: at least one exon required');
    }
    for (const e of o.exons) {
      if (!Number.isInteger(e.start) || !Number.isInteger(e.end) || e.start > e.end) {
        throw new Error(`Transcript: bad exon ${JSON.stringify(e)}`);
      }
    }
    this.id = o.id;
    this.gene = o.gene;
    this.chrom = o.chrom;
    this.strand = o.strand;
    this.source = o.source;
    // Store ascending genomic, and also transcription order.
    this.exons = [...o.exons].sort((a, b) => a.start - b.start);
    this._overlapCheck();
    this.exonsTx = this.strand === 1 ? [...this.exons] : [...this.exons].reverse();
    this.cdsStart = o.cdsStart ?? null;
    this.cdsEnd = o.cdsEnd ?? null;
    this.genomicSeq = o.genomicSeq ? normalizeDNA(o.genomicSeq) : null;
    this.genomicSeqStart = o.genomicSeqStart ?? null;
  }

  _overlapCheck() {
    for (let i = 1; i < this.exons.length; i++) {
      if (this.exons[i].start <= this.exons[i - 1].end) {
        throw new Error('Transcript: exons overlap or touch; check the model');
      }
    }
  }

  get isCoding() { return this.cdsStart !== null && this.cdsEnd !== null; }

  /** Introns in genomic ascending order. */
  get introns() {
    const out = [];
    for (let i = 1; i < this.exons.length; i++) {
      out.push({ start: this.exons[i - 1].end + 1, end: this.exons[i].start - 1 });
    }
    return out;
  }

  /** Spliced transcript length. */
  get cdnaLength() {
    return this.exons.reduce((n, e) => n + (e.end - e.start + 1), 0);
  }

  /** Base at a genomic position, from the loaded locus sequence. */
  baseAt(genomicPos) {
    if (!this.genomicSeq) return null;
    const i = genomicPos - this.genomicSeqStart;
    if (i < 0 || i >= this.genomicSeq.length) return null;
    return this.genomicSeq[i];
  }

  /** Genomic slice, 1-based inclusive, in genomic (+) orientation. */
  genomicSlice(start, end) {
    if (!this.genomicSeq) return null;
    const a = start - this.genomicSeqStart;
    const b = end - this.genomicSeqStart;
    if (a < 0 || b >= this.genomicSeq.length || a > b) return null;
    return this.genomicSeq.slice(a, b + 1);
  }

  /** Which exon (index into exonsTx) contains a genomic position, else -1. */
  exonIndexAt(genomicPos) {
    return this.exonsTx.findIndex(
      (e) => genomicPos >= e.start && genomicPos <= e.end
    );
  }

  /**
   * Genomic -> cDNA (1-based). Returns null for intronic/outside positions,
   * with the offset to the nearest exon so callers can report c.N+k notation.
   */
  genomicToCdna(genomicPos) {
    let acc = 0;
    for (const e of this.exonsTx) {
      const len = e.end - e.start + 1;
      if (genomicPos >= e.start && genomicPos <= e.end) {
        const within = this.strand === 1
          ? genomicPos - e.start
          : e.end - genomicPos;
        return { cdna: acc + within + 1, intronOffset: 0 };
      }
      acc += len;
    }
    return { cdna: null, intronOffset: this._intronOffset(genomicPos) };
  }

  _intronOffset(genomicPos) {
    for (const intron of this.introns) {
      if (genomicPos >= intron.start && genomicPos <= intron.end) {
        const fromPrevExonEnd = genomicPos - (intron.start - 1);
        const fromNextExonStart = intron.end + 1 - genomicPos;
        // Report signed distance in transcription orientation.
        if (this.strand === 1) {
          return fromPrevExonEnd <= fromNextExonStart
            ? fromPrevExonEnd : -fromNextExonStart;
        }
        return fromNextExonStart <= fromPrevExonEnd
          ? fromNextExonStart : -fromPrevExonEnd;
      }
    }
    return null;
  }

  /** cDNA (1-based) -> genomic position. */
  cdnaToGenomic(cdnaPos) {
    if (!Number.isInteger(cdnaPos) || cdnaPos < 1) return null;
    let acc = 0;
    for (const e of this.exonsTx) {
      const len = e.end - e.start + 1;
      if (cdnaPos <= acc + len) {
        const within = cdnaPos - acc - 1;
        return this.strand === 1 ? e.start + within : e.end - within;
      }
      acc += len;
    }
    return null;
  }

  /** cDNA position of the first coding base. */
  get cdsStartCdna() {
    if (!this.isCoding) return null;
    const atgGenomic = this.strand === 1 ? this.cdsStart : this.cdsEnd;
    return this.genomicToCdna(atgGenomic).cdna;
  }

  get cdsEndCdna() {
    if (!this.isCoding) return null;
    const lastGenomic = this.strand === 1 ? this.cdsEnd : this.cdsStart;
    return this.genomicToCdna(lastGenomic).cdna;
  }

  /** Genomic -> CDS position (1-based), null if non-coding/intronic. */
  genomicToCds(genomicPos) {
    if (!this.isCoding) return null;
    const { cdna } = this.genomicToCdna(genomicPos);
    if (cdna === null) return null;
    const s = this.cdsStartCdna, e = this.cdsEndCdna;
    if (cdna < s || cdna > e) return null;   // UTR
    return cdna - s + 1;
  }

  /** CDS position (1-based) -> genomic. */
  cdsToGenomic(cdsPos) {
    if (!this.isCoding) return null;
    return this.cdnaToGenomic(this.cdsStartCdna + cdsPos - 1);
  }

  /** Spliced cDNA sequence, in transcript orientation. */
  cdnaSequence() {
    if (!this.genomicSeq) return null;
    let out = '';
    for (const e of this.exonsTx) {
      const g = this.genomicSlice(e.start, e.end);
      if (g === null) return null;           // locus seq does not cover it
      out += this.strand === 1 ? g : reverseComplement(g);
    }
    return out;
  }

  /** Coding sequence, in transcript orientation. */
  cdsSequence() {
    const cdna = this.cdnaSequence();
    if (cdna === null || !this.isCoding) return null;
    return cdna.slice(this.cdsStartCdna - 1, this.cdsEndCdna);
  }

  proteinSequence() {
    const cds = this.cdsSequence();
    if (cds === null) return null;
    return translate(cds);
  }

  /**
   * Exon/intron structure summary with phases, used by the exon track and by
   * the splicing module.
   */
  structure() {
    const out = [];
    let acc = 0;
    this.exonsTx.forEach((e, i) => {
      const len = e.end - e.start + 1;
      const cdnaStart = acc + 1, cdnaEnd = acc + len;
      acc += len;
      out.push({
        kind: 'exon',
        number: i + 1,
        genomicStart: e.start,
        genomicEnd: e.end,
        length: len,
        cdnaStart,
        cdnaEnd,
        // Donor/acceptor sites bounding this exon, in transcription order.
        acceptorGenomic: i === 0 ? null
          : (this.strand === 1 ? e.start : e.end),
        donorGenomic: i === this.exonsTx.length - 1 ? null
          : (this.strand === 1 ? e.end : e.start),
      });
    });
    return out;
  }

  /** Describe where a genomic position sits, for the report header. */
  locate(genomicPos) {
    const exonIdx = this.exonIndexAt(genomicPos);
    if (exonIdx >= 0) {
      const st = this.structure()[exonIdx];
      const cds = this.genomicToCds(genomicPos);
      const distToDonor = st.donorGenomic === null ? null
        : Math.abs(genomicPos - st.donorGenomic);
      const distToAcceptor = st.acceptorGenomic === null ? null
        : Math.abs(genomicPos - st.acceptorGenomic);
      return {
        region: cds === null ? 'UTR' : 'CDS',
        exonNumber: exonIdx + 1,
        cdsPos: cds,
        protein: cds === null ? null : cdsPosToCodon(cds),
        distToDonor, distToAcceptor,
      };
    }
    const off = this._intronOffset(genomicPos);
    if (off === null) return { region: 'outside' };
    // Which intron, in transcription order
    const asc = this.introns.findIndex(
      (i) => genomicPos >= i.start && genomicPos <= i.end
    );
    const txIdx = this.strand === 1 ? asc : this.introns.length - 1 - asc;
    return { region: 'intron', intronNumber: txIdx + 1, intronOffset: off };
  }
}

/** Apply a substitution/indel to the locus sequence, returning a new Transcript. */
export function applyGenomicVariant(tx, { pos, ref, alt }) {
  if (!tx.genomicSeq) throw new Error('applyGenomicVariant: locus sequence not loaded');
  const refN = normalizeDNA(ref || '');
  const altN = normalizeDNA(alt || '');
  const i = pos - tx.genomicSeqStart;
  if (i < 0 || i + refN.length > tx.genomicSeq.length) {
    throw new Error('applyGenomicVariant: position outside loaded locus');
  }
  const observed = tx.genomicSeq.slice(i, i + refN.length);
  if (refN && observed !== refN) {
    const err = new Error(
      `reference mismatch at ${tx.chrom}:${pos} — ` +
      `variant states REF=${refN}, loaded reference has ${observed}`
    );
    err.code = 'REF_MISMATCH';
    err.observed = observed;
    throw err;
  }
  const mutSeq =
    tx.genomicSeq.slice(0, i) + altN + tx.genomicSeq.slice(i + refN.length);

  const delta = altN.length - refN.length;
  // Shift exon/CDS coordinates downstream of an indel so the mutant model
  // stays consistent with the mutant sequence.
  const shift = (p) => (p > pos + Math.max(refN.length - 1, 0) ? p + delta : p);
  return new Transcript({
    id: tx.id + ':mut',
    gene: tx.gene,
    chrom: tx.chrom,
    strand: tx.strand,
    exons: tx.exons.map((e) => ({ start: shift(e.start), end: shift(e.end) })),
    cdsStart: tx.cdsStart === null ? null : shift(tx.cdsStart),
    cdsEnd: tx.cdsEnd === null ? null : shift(tx.cdsEnd),
    genomicSeq: mutSeq,
    genomicSeqStart: tx.genomicSeqStart,
    source: tx.source,
  });
}
