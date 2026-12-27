/**
 * gaps.test.mjs — the cache no longer stores whole introns, so sequence has
 * holes, and a hole must never read as a scanned negative.
 *
 * Schema 2 keeps exon neighbourhoods and the reader fills the rest with N.
 * That makes "not stored" visible to anything reading sequence, but only if
 * the consumers act on it. Before this, scanCrypticSites skipped unscorable
 * windows with a bare `continue` and still reported `scanned` as the number
 * of windows it had ATTEMPTED -- so a scan that could read almost none of its
 * window came back looking like a clean result.
 */
import { describe, it, eq, ok } from './harness.mjs';
import { assembleSequence } from '../src/data/genecache.js';
import { scoreWindow, scanCrypticSites, fitPWM, WINDOWS } from '../src/modules/splice.js';
import { computed } from '../src/core/evidence.js';
import { plusTranscript } from './fixtures.mjs';
import { Transcript } from '../src/core/transcript.js';

describe('Gaps are N, and N is not a base', () => {
  it('fills the space between segments with exactly the right number of Ns', () => {
    const a = assembleSequence({ sequence: { segments: [
      { start: 10, end: 12, seq: 'ACG' },
      { start: 20, end: 21, seq: 'TT' },
    ] } });
    eq(a.seq, 'ACGNNNNNNNTT');
    eq(a.seq.length, 21 - 10 + 1);
    eq(a.gaps, 1);
  });

  it('does not shift coordinates to close a gap', () => {
    // Closing the gap would make every position after it wrong, which is far
    // worse than a hole: it is a hole that looks like an answer.
    const a = assembleSequence({ sequence: { segments: [
      { start: 100, end: 100, seq: 'A' },
      { start: 200, end: 200, seq: 'C' },
    ] } });
    eq(a.seq[200 - a.start], 'C');
  });

  it('returns null rather than inventing sequence when there is none', () => {
    eq(assembleSequence({ sequence: { segments: [] } }), null);
    eq(assembleSequence({}), null);
  });

  it('refuses to score a window containing N', () => {
    // Built directly rather than from the fixture gene, which has too few
    // donor sites to fit a matrix -- the refusal under test is in the scorer,
    // not in the training step.
    const pwm = fitPWM(Array.from({ length: 16 }, () => 'CAGGTAAGT'));
    const good = 'CAGGTAAGT';
    ok(scoreWindow(good, pwm) !== null, 'a clean window must score');
    eq(scoreWindow('NAGGTAAGT', pwm), null, 'leading N');
    eq(scoreWindow('CAGGTAAGN', pwm), null, 'trailing N');
    eq(scoreWindow('N'.repeat(9), pwm), null, 'all N');
  });
});

describe('A scan that could not read its window says so', () => {
  // Same fixture gene, but with the sequence beyond the exons removed, which
  // is what schema 2 does to a real gene.
  const build = (seq) => {
    const base = plusTranscript();
    return new Transcript({
      id: base.id, gene: base.gene, chrom: base.chrom, strand: base.strand,
      exons: base.exons, cdsStart: base.cdsStart, cdsEnd: base.cdsEnd,
      genomicSeq: seq, genomicSeqStart: base.genomicSeqStart,
      source: 'fixture with sequence withheld',
    });
  };

  const whole = plusTranscript();
  const variantPos = whole.exons[1].start + 10;
  // Matrices fitted directly, so the scan definitely runs: this block is
  // about what the scan REPORTS, not about whether a model could be trained.
  const mk = (win, consensus) => computed(
    fitPWM(Array.from({ length: 16 }, () => consensus)),
    { source: 'synthetic fixture matrix', method: 'fitted from repeated consensus' });
  const models = {
    donor: mk(WINDOWS.donor, 'CAGGTAAGT'),
    acceptor: mk(WINDOWS.acceptor, 'T'.repeat(18) + 'TTTCAGGTA'.slice(0, 5)),
  };

  it('counts the windows it could not score instead of dropping them', () => {
    const masked = whole.genomicSeq.slice(0, 40) + 'N'.repeat(whole.genomicSeq.length - 40);
    const tx = build(masked);
    const mut = build(masked);
    const out = scanCrypticSites(tx, mut, { pos: variantPos }, models, { flank: 60 });
    let exercised = 0;
    for (const kind of ['donor', 'acceptor']) {
      const d = out[kind]?.detail;
      // A kind can legitimately come back unavailable here -- with the
      // sequence withheld there may be no authentic site left to calibrate a
      // threshold against -- but if NEITHER kind ran, this test asserts
      // nothing, so the count is checked below.
      if (!d || d.windowsAttempted === undefined) continue;
      exercised++;
      ok(d.windowsUnscorable > 0, `${kind}: masked sequence must produce unscorable windows`);
      ok(d.scanned < d.windowsAttempted, `${kind}: scanned must not equal attempted`);
      eq(d.incomplete, true);
      ok(/NOT.*assessed|not.*assessed/.test(d.caveat), `${kind}: must say the positions were not assessed`);
      ok(d.caveat.includes('not evidence against'),
        `${kind}: must refuse to read an empty result as a negative`);
    }
    ok(exercised > 0, 'no scan ran, so this test checked nothing');
  });

  it('reports full coverage when nothing is withheld', () => {
    const out = scanCrypticSites(whole, whole, { pos: variantPos }, models, { flank: 20 });
    let exercised = 0;
    for (const kind of ['donor', 'acceptor']) {
      const d = out[kind]?.detail;
      if (!d || d.windowsAttempted === undefined) continue;
      exercised++;
      eq(d.windowsUnscorable, 0);
      eq(d.coverage, 1);
      eq(d.incomplete, undefined, 'a complete scan must not be flagged incomplete');
    }
    ok(exercised > 0, 'no scan ran, so this test checked nothing');
  });
});
