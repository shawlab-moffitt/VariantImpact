/**
 * A synthetic minigene with every coordinate derivable by hand, so the
 * coordinate tests do not depend on any network fetch or remembered sequence.
 *
 * Layout (genomic, 1-based, plus strand):
 *   exon1  1001-1030  (30 nt)   cDNA   1- 30
 *   intron 1031-1080  (50 nt)   GT..AG
 *   exon2  1081-1110  (30 nt)   cDNA  31- 60
 *   intron 1111-1160  (50 nt)   GT..AG
 *   exon3  1161-1200  (40 nt)   cDNA  61-100
 *
 *   CDS: cDNA 11..91  (81 nt, 27 codons incl. stop)
 *        genomic first coding base 1011, last coding base 1191
 */
import { Transcript } from '../src/core/transcript.js';
import { reverseComplement } from '../src/core/seq.js';

export const LAYOUT = {
  exons: [
    { start: 1001, end: 1030 },
    { start: 1081, end: 1110 },
    { start: 1161, end: 1200 },
  ],
  cdsStart: 1011,
  cdsEnd: 1191,
  seqStart: 1001,
};

/** A 27-codon ORF: ATG, 25 sense codons, TAA. */
export const ORF =
  'ATG' +
  'AAA CCC GGG TTT GAT CAT AGT TCA GCA CTA'.replace(/ /g, '') + // 10 codons
  'AAG CCG GGT TTC GAC CAC AGC TCG GCG CTG'.replace(/ /g, '') + // 10 codons
  'ATC GTC ACC AGG GAA'.replace(/ /g, '') +                      // 5 codons
  'TAA';                                                         // stop

/** Build the plus-strand locus sequence: UTRs, ORF split across exons, introns. */
export function buildPlusLocus() {
  if (ORF.length !== 81) throw new Error(`ORF must be 81 nt, got ${ORF.length}`);
  const utr5 = 'CAGTCAGTCA';                 // 10 nt, cDNA 1-10
  const utr3 = 'GCTAGCTAG';                  // 9 nt,  cDNA 92-100
  const cdna = utr5 + ORF + utr3;
  if (cdna.length !== 100) throw new Error(`cDNA must be 100 nt, got ${cdna.length}`);

  const ex1 = cdna.slice(0, 30);
  const ex2 = cdna.slice(30, 60);
  const ex3 = cdna.slice(60, 100);

  // Introns: canonical GT...AG, with a branch-point adenosine and a
  // polypyrimidine tract positioned as in a real U2-type intron.
  //   GT (2) + spacer (26) + polypyrimidine (20) + AG (2) = 50 nt
  const intron =
    'GT' +
    'AAGTACTGACTGACTGACTGACTGAC' +
    'TTTTCTTTTCTTTTCTTTTC' +
    'AG';
  if (intron.length !== 50) throw new Error(`intron must be 50 nt, got ${intron.length}`);
  if (!intron.startsWith('GT') || !intron.endsWith('AG')) {
    throw new Error('intron must be canonical GT..AG');
  }

  return { seq: ex1 + intron + ex2 + intron + ex3, cdna, utr5, utr3, intron };
}

export function plusTranscript() {
  const { seq } = buildPlusLocus();
  return new Transcript({
    id: 'MINI_PLUS', gene: 'MINI', chrom: 'chrTest', strand: 1,
    exons: LAYOUT.exons, cdsStart: LAYOUT.cdsStart, cdsEnd: LAYOUT.cdsEnd,
    genomicSeq: seq, genomicSeqStart: LAYOUT.seqStart,
    source: 'synthetic test fixture',
  });
}

/**
 * Minus-strand twin: identical genomic footprint, but the locus sequence is
 * the reverse complement, so the transcript reads from 1200 down to 1001.
 * The ATG is therefore at the HIGH genomic coordinate.
 */
export function minusTranscript() {
  const { seq } = buildPlusLocus();
  const rc = reverseComplement(seq);
  // In the plus fixture the ORF occupies cDNA 11..91. Mirroring the locus
  // mirrors every genomic coordinate about the locus midpoint:
  //   g' = 1001 + 1200 - g
  const mirror = (g) => 1001 + 1200 - g;
  const exons = LAYOUT.exons
    .map((e) => ({ start: mirror(e.end), end: mirror(e.start) }))
    .sort((a, b) => a.start - b.start);
  return new Transcript({
    id: 'MINI_MINUS', gene: 'MINI', chrom: 'chrTest', strand: -1,
    exons,
    cdsStart: mirror(LAYOUT.cdsEnd),
    cdsEnd: mirror(LAYOUT.cdsStart),
    genomicSeq: rc, genomicSeqStart: LAYOUT.seqStart,
    source: 'synthetic test fixture',
  });
}
