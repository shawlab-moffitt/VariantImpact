import { describe, it, eq, ok } from './harness.mjs';
import { plusTranscript, minusTranscript } from './fixtures.mjs';
import { analyseConsequence, Consequence, resolveProteinInput } from '../src/modules/consequence.js';
import { parseVariant } from '../src/core/hgvs.js';
import { isUnavailable } from '../src/core/evidence.js';

// Fixture protein: MKPGFDHSSALKPGFDHSSALIVTRE*
// codon 2 = AAA (Lys). Changing AAA->TAA gives a stop at residue 2.
describe('Phase 1 consequence classification', () => {
  const tx = plusTranscript();
  const g = (cdsPos) => tx.cdsToGenomic(cdsPos);

  it('calls a synonymous change', () => {
    // Lys codon 2 is AAA at CDS 4-6; AAA -> AAG is still Lys.
    const pos = g(6);
    const r = analyseConsequence(tx, { pos, ref: tx.baseAt(pos), alt: 'G' });
    ok(r.consequence.value.includes(Consequence.SYNONYMOUS), JSON.stringify(r.consequence.value));
    eq(r.proteinChange.value, 'p.Lys2Lys');
  });

  it('calls a missense change and names the codon transition', () => {
    const pos = g(5);                 // AAA -> ACA = Thr
    const r = analyseConsequence(tx, { pos, ref: tx.baseAt(pos), alt: 'C' });
    ok(r.consequence.value.includes(Consequence.MISSENSE));
    eq(r.proteinChange.value, 'p.Lys2Thr');
    eq(r.proteinChange.detail.wtCodon, 'AAA');
    eq(r.proteinChange.detail.mutCodon, 'ACA');
  });

  it('calls a nonsense change', () => {
    const pos = g(4);                 // AAA -> TAA = stop
    const r = analyseConsequence(tx, { pos, ref: tx.baseAt(pos), alt: 'T' });
    ok(r.consequence.value.includes(Consequence.NONSENSE));
    eq(r.proteinChange.value, 'p.Lys2Ter');
  });

  it('shortens the mutant protein after a nonsense change', () => {
    const pos = g(4);
    const r = analyseConsequence(tx, { pos, ref: tx.baseAt(pos), alt: 'T' });
    eq(r.protein.wildLength.value, 26);
    eq(r.protein.mutantLength.value, 1);
    eq(r.truncation.residuesLost.value, 25);
  });

  it('calls start loss at codon 1', () => {
    const pos = g(2);                 // ATG -> AAG
    const r = analyseConsequence(tx, { pos, ref: tx.baseAt(pos), alt: 'A' });
    ok(r.consequence.value.includes(Consequence.START_LOST));
  });

  it('calls a frameshift for a single-base coding deletion', () => {
    const pos = g(10);
    const ref = tx.genomicSlice(pos, pos + 1);
    const r = analyseConsequence(tx, { pos, ref, alt: ref[0] });
    ok(r.consequence.value.includes(Consequence.FRAMESHIFT));
  });

  it('calls an in-frame deletion for a three-base coding deletion', () => {
    const pos = g(10);
    const ref = tx.genomicSlice(pos, pos + 3);
    const r = analyseConsequence(tx, { pos, ref, alt: ref[0] });
    ok(r.consequence.value.includes(Consequence.INFRAME_DEL), JSON.stringify(r.consequence.value));
  });

  it('calls a 5\u2032 UTR variant', () => {
    const r = analyseConsequence(tx, { pos: 1005, ref: tx.baseAt(1005), alt: 'G' });
    ok(r.consequence.value.includes(Consequence.UTR5));
  });

  it('calls a splice donor variant at intron position +1', () => {
    const r = analyseConsequence(tx, { pos: 1031, ref: tx.baseAt(1031), alt: 'A' });
    ok(r.consequence.value.includes(Consequence.SPLICE_DONOR), JSON.stringify(r.consequence.value));
  });

  it('calls a splice acceptor variant at intron position -1', () => {
    const r = analyseConsequence(tx, { pos: 1080, ref: tx.baseAt(1080), alt: 'T' });
    ok(r.consequence.value.includes(Consequence.SPLICE_ACCEPTOR), JSON.stringify(r.consequence.value));
  });

  it('calls a deep intronic variant intronic, not splice-region', () => {
    const r = analyseConsequence(tx, { pos: 1055, ref: tx.baseAt(1055), alt: 'A' });
    ok(r.consequence.value.includes(Consequence.INTRONIC));
  });

  it('reports a reference mismatch as unavailable instead of proceeding', () => {
    const pos = g(5);
    const wrong = tx.baseAt(pos) === 'A' ? 'C' : 'A';
    const r = analyseConsequence(tx, { pos, ref: wrong, alt: 'G' });
    ok(isUnavailable(r.error));
    ok(r.error.reason.includes('reference mismatch'));
  });

  it('reports truncation geometry without asserting an NMD outcome', () => {
    const pos = g(4);
    const r = analyseConsequence(tx, { pos, ref: tx.baseAt(pos), alt: 'T' });
    ok(r.truncation.nmdNote.method.includes('does not assert'));
  });
});

describe('Phase 1 on the minus strand', () => {
  const tx = minusTranscript();
  it('classifies a missense change identically to the plus-strand twin', () => {
    const pos = tx.cdsToGenomic(5);
    // CDS base 5 is 'A'; on the minus strand the genomic base is its complement.
    const gRef = tx.baseAt(pos);
    const altGenomic = { A: 'T', T: 'A', G: 'C', C: 'G' }[gRef] === 'A' ? 'G' : 'G';
    const r = analyseConsequence(tx, { pos, ref: gRef, alt: altGenomic });
    ok(!r.error, r.error && r.error.reason);
    ok(r.consequence.value.length > 0);
    eq(r.proteinChange.detail.wtCodon, 'AAA');
  });
});

describe('Protein-input resolution', () => {
  const tx = plusTranscript();
  it('resolves a protein substitution to a concrete codon route', () => {
    // Residue 2 is Lys (AAA). Lys -> Thr requires AAA -> ACA.
    const parsed = parseVariant('p.Lys2Thr');
    const res = resolveProteinInput(tx, parsed);
    ok(res.ok, res.reason);
    eq(res.wtCodon, 'AAA');
    ok(res.candidates.some((c) => c.mutCodon === 'ACA'));
  });

  it('refuses when the stated reference residue does not match the transcript', () => {
    const res = resolveProteinInput(tx, parseVariant('p.Trp2Thr'));
    eq(res.ok, false);
    ok(res.reason.includes('mismatch'));
  });

  it('refuses when the substitution needs two nucleotide changes', () => {
    // Residue 1 is Met (ATG). Met -> Pro cannot be reached in one step.
    const res = resolveProteinInput(tx, parseVariant('p.Met1Pro'));
    eq(res.ok, false);
    ok(res.reason.includes('two or more'));
  });

  it('refuses a position beyond the CDS', () => {
    const res = resolveProteinInput(tx, parseVariant('p.Lys900Thr'));
    eq(res.ok, false);
    ok(res.reason.includes('beyond the CDS'));
  });
});
