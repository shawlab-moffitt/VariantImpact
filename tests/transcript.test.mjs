import { describe, it, eq, ok, throws } from './harness.mjs';
import { plusTranscript, minusTranscript, buildPlusLocus, ORF, LAYOUT } from './fixtures.mjs';
import { applyGenomicVariant, Transcript } from '../src/core/transcript.js';
import { translate, reverseComplement, cdsPosToCodon } from '../src/core/seq.js';

describe('Transcript structure', () => {
  const tx = plusTranscript();

  it('computes spliced length from exons', () => eq(tx.cdnaLength, 100));

  it('derives introns between exons', () =>
    eq(tx.introns, [{ start: 1031, end: 1080 }, { start: 1111, end: 1160 }]));

  it('rejects overlapping exons', () =>
    throws(() => new Transcript({
      id: 'x', gene: 'g', chrom: 'c', strand: 1,
      exons: [{ start: 10, end: 20 }, { start: 20, end: 30 }],
    }), 'overlap'));

  it('rejects a bad strand', () =>
    throws(() => new Transcript({
      id: 'x', gene: 'g', chrom: 'c', strand: 0, exons: [{ start: 1, end: 2 }],
    }), 'strand'));

  it('locates the CDS start in cDNA space', () => eq(tx.cdsStartCdna, 11));
  it('locates the CDS end in cDNA space', () => eq(tx.cdsEndCdna, 91));
  it('reconstructs the CDS exactly', () => eq(tx.cdsSequence(), ORF));
  it('translates to the expected 26-mer plus stop', () => {
    const p = tx.proteinSequence();
    eq(p.protein, 'MKPGFDHSSALKPGFDHSSALIVTRE*');
    eq(p.protein.length, 27);
    eq(p.stopIndex, 26);
  });
});

describe('Plus-strand coordinate mapping', () => {
  const tx = plusTranscript();

  it('maps first exonic base to cDNA 1', () =>
    eq(tx.genomicToCdna(1001).cdna, 1));

  it('maps the last base of exon 1 to cDNA 30', () =>
    eq(tx.genomicToCdna(1030).cdna, 30));

  it('maps the first base of exon 2 to cDNA 31 (skipping 50 nt of intron)', () =>
    eq(tx.genomicToCdna(1081).cdna, 31));

  it('maps the last transcribed base to cDNA 100', () =>
    eq(tx.genomicToCdna(1200).cdna, 100));

  it('returns null cDNA for an intronic base', () =>
    eq(tx.genomicToCdna(1050).cdna, null));

  it('round-trips every exonic base', () => {
    for (let c = 1; c <= tx.cdnaLength; c++) {
      const g = tx.cdnaToGenomic(c);
      eq(tx.genomicToCdna(g).cdna, c, `cDNA ${c} -> g ${g} -> back`);
    }
  });

  it('maps the initiator ATG to CDS 1', () =>
    eq(tx.genomicToCds(1011), 1));

  it('returns null in the 5\u2032 UTR', () =>
    eq(tx.genomicToCds(1005), null));

  it('round-trips every CDS position', () => {
    for (let p = 1; p <= 81; p++) {
      eq(tx.genomicToCds(tx.cdsToGenomic(p)), p, `CDS ${p}`);
    }
  });

  it('reports exon number and codon for a coding base', () => {
    const loc = tx.locate(1011);
    eq(loc.region, 'CDS');
    eq(loc.exonNumber, 1);
    eq(loc.cdsPos, 1);
    eq(loc.protein.proteinPos, 1);
  });

  it('reports intron number and offset for an intronic base', () => {
    eq(tx.locate(1032), { region: 'intron', intronNumber: 1, intronOffset: 2 });
    // last base of intron 1 is 1 nt before exon 2 -> negative offset
    eq(tx.locate(1080), { region: 'intron', intronNumber: 1, intronOffset: -1 });
  });

  it('reports distance to the donor site for an exonic base', () => {
    const loc = tx.locate(1030);
    eq(loc.distToDonor, 0);
  });
});

describe('Minus-strand coordinate mapping', () => {
  const tx = minusTranscript();

  it('keeps the same genomic footprint', () =>
    eq(tx.exons, [{ start: 1001, end: 1040 }, { start: 1091, end: 1120 }, { start: 1171, end: 1200 }]));

  it('reads the first cDNA base from the highest genomic coordinate', () =>
    eq(tx.cdnaToGenomic(1), 1200));

  it('has the same spliced length as its plus-strand twin', () =>
    eq(tx.cdnaLength, 100));

  it('places the CDS at the same cDNA offsets', () => {
    eq(tx.cdsStartCdna, 11);
    eq(tx.cdsEndCdna, 91);
  });

  it('reconstructs the identical CDS despite opposite orientation', () =>
    eq(tx.cdsSequence(), ORF));

  it('translates to the identical protein', () =>
    eq(tx.proteinSequence().protein, 'MKPGFDHSSALKPGFDHSSALIVTRE*'));

  it('round-trips every exonic base', () => {
    for (let c = 1; c <= tx.cdnaLength; c++) {
      eq(tx.genomicToCdna(tx.cdnaToGenomic(c)).cdna, c, `cDNA ${c}`);
    }
  });

  it('round-trips every CDS position', () => {
    for (let p = 1; p <= 81; p++) eq(tx.genomicToCds(tx.cdsToGenomic(p)), p, `CDS ${p}`);
  });

  it('orders introns in transcription direction', () => {
    // Genomic-ascending intron list is reversed relative to transcription.
    const loc = tx.locate(1160);   // inside the genomically-later intron
    eq(loc.region, 'intron');
    eq(loc.intronNumber, 1);       // but it is intron 1 of the transcript
  });
});

describe('Variant application', () => {
  const tx = plusTranscript();

  it('refuses a variant whose REF disagrees with the loaded reference', () => {
    const base = tx.baseAt(1011);
    const wrong = base === 'A' ? 'C' : 'A';
    throws(() => applyGenomicVariant(tx, { pos: 1011, ref: wrong, alt: 'G' }),
      'reference mismatch');
  });

  it('accepts a variant whose REF matches and changes one base', () => {
    const ref = tx.baseAt(1014);
    const alt = ref === 'A' ? 'T' : 'A';
    const mut = applyGenomicVariant(tx, { pos: 1014, ref, alt });
    eq(mut.baseAt(1014), alt);
    eq(mut.cdnaLength, 100, 'SNV must not change spliced length');
  });

  it('shifts downstream exon coordinates after a deletion', () => {
    // Delete 3 intronic bases; exon 2 and 3 must move 3 nt left.
    const ref = tx.genomicSlice(1050, 1052);
    const mut = applyGenomicVariant(tx, { pos: 1050, ref, alt: ref[0] });
    eq(mut.exons[1], { start: 1081 - 2, end: 1110 - 2 });
    eq(mut.exons[2], { start: 1161 - 2, end: 1200 - 2 });
    eq(mut.cdnaLength, 100, 'intronic deletion leaves spliced length intact');
    eq(mut.cdsSequence(), ORF, 'intronic deletion leaves the CDS intact');
  });

  it('produces a frameshifted protein for a single-base coding deletion', () => {
    const cdsPos = 10;                       // inside codon 4
    const g = tx.cdsToGenomic(cdsPos);
    const ref = tx.genomicSlice(g, g + 1);
    const mut = applyGenomicVariant(tx, { pos: g, ref, alt: ref[0] });
    const wt = tx.proteinSequence().protein;
    const mp = mut.proteinSequence().protein;
    ok(mp !== wt, 'protein must change');
    ok(mp.slice(0, 3) === wt.slice(0, 3), 'residues before the deletion are preserved');
  });
});

describe('Genetic code primitives', () => {
  it('translates a stop immediately', () => {
    const r = translate('ATGTAAATG');
    eq(r.protein, 'M*');
    eq(r.stopIndex, 1);
  });

  it('flags an incomplete trailing codon', () => {
    const r = translate('ATGAA');
    eq(r.incomplete, true);
    eq(r.partialCodon, 'AA');
  });

  it('reverse-complements with strand symmetry', () => {
    const s = 'ATGCGTNA';
    eq(reverseComplement(reverseComplement(s)), s);
  });

  it('maps CDS position to codon correctly at boundaries', () => {
    eq(cdsPosToCodon(1), { codonIndex: 0, codonPos: 1, proteinPos: 1 });
    eq(cdsPosToCodon(3), { codonIndex: 0, codonPos: 3, proteinPos: 1 });
    eq(cdsPosToCodon(4), { codonIndex: 1, codonPos: 1, proteinPos: 2 });
  });
});
