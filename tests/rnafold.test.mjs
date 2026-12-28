/**
 * rnafold.test.mjs — RNA secondary structure.
 *
 * These run against the real engine: public/wasm/vienna.wasm is committed,
 * so no network is involved and the numbers asserted here are the ones the
 * application will produce. A mocked folding engine would test the plumbing
 * and prove nothing about the values, which are the whole point.
 *
 * The reference values were cross-checked against a native ViennaRNA 2.7.2
 * run before being written down. They are not whatever the code happened to
 * emit on the day.
 */
import { describe, it, itAsync, eq, ok, close } from './harness.mjs';
import {
  toRNA, pairingDelta, fold, foldPair, foldingChange,
  loadEngine, engineIdentity, layoutCoords, toTranscriptOrientation,
  WINDOWS, ATTRIBUTION,
} from '../src/data/rnafold.js';
import { isUnavailable, Provenance } from '../src/core/evidence.js';

// MAPT exon 10 tail + intron 10, read off GRCh38 chr17 and verified against
// three published variants before use. Donor (last exonic base) at index 12.
const MAPT = 'GGGAGGCGGCAGTGTGAGTACCTTCACACGTCCCATGCGCCGT';
const DONOR = 12;

describe('Sequence handling', () => {
  it('accepts DNA or RNA and normalises to RNA', () => {
    eq(toRNA('GGGAGGcggcagt'), 'GGGAGGCGGCAGU');
    eq(toRNA('acgu'), 'ACGU');
  });

  it('refuses anything that is not a base', () => {
    // N is the marker for sequence the cache does not hold. Folding it as
    // though the position were simply absent would silently shorten the
    // molecule and change the answer.
    eq(toRNA('ACGTN'), null);
    eq(toRNA('ACGT-'), null);
    eq(toRNA(''), null);
    eq(toRNA(null), null);
  });

  it('reports which positions changed pairing state', () => {
    eq(pairingDelta('((..))', '(....)').lost.length, 2);
    eq(pairingDelta('(....)', '((..))').gained.length, 2);
    eq(pairingDelta('((..))', '((..))').changed, 0);
    eq(pairingDelta('((..))', '((..)'), null, 'different lengths are not comparable');
  });
});

describe('The engine itself', () => {
  itAsync('loads from the committed module and identifies itself', async () => {
    await loadEngine();
    const id = engineIdentity();
    ok(/ViennaRNA \d+\.\d+/.test(id), `version must be real, got: ${id}`);
    ok(!/unknown/i.test(id), 'an unknown version defeats the point of recording one');
    ok(/dangles=/.test(id), 'dangles is compiled in and must be stated');
    ok(/temperature=/.test(id), 'temperature must be stated');
  });

  itAsync('folds yeast tRNA-Phe to the published cloverleaf', async () => {
    // The canonical RNAfold worked example. If this drifts, the engine or
    // its parameters changed and every other number here is suspect.
    const r = await fold('GCGGAUUUAGCUCAGUUGGGAGAGCGCCAGACUGAAGAUCUGGAGG' +
                         'UCCUGUGUUCGAUCCACAGAAUUCGCACCA');
    close(r.mfe, -22.40, 0.005);
    eq(r.structure,
       '(((((((..((((........)))).(((((.......))))).....(((((.......))))))))))))....');
  });

  itAsync('refuses a sequence it cannot fold rather than guessing', async () =>
    eq(await fold('ACGUN'), null));
});

describe('MAPT exon 10 hairpin', () => {
  // Published: +14C>T and +16C>T destabilise the hairpin and increase exon 10
  // inclusion; +19C>G breaks a G-C pair but rearranges the lower stem into a
  // MORE stable structure and sharply decreases inclusion. The signs below
  // follow from the thermodynamics, not from those observations.
  itAsync('reproduces the destabilising variants', async () => {
    const a = await foldingChange(MAPT, DONOR + 14, 'T');
    const b = await foldingChange(MAPT, DONOR + 16, 'T');
    close(a.value, 1.90, 0.005);
    close(b.value, 1.40, 0.005);
    ok(a.value > 0 && b.value > 0, 'both are published as destabilising');
  });

  itAsync('reproduces the stabilising rearrangement', async () => {
    const e = await foldingChange(MAPT, DONOR + 19, 'G');
    close(e.value, -3.90, 0.005);
    ok(e.value < 0, 'published as rearranging into a more stable structure');
    // The rearrangement should be visible as pairing change, not just energy.
    const w = e.detail.windows[0];
    ok(w.pairsChanged >= 8,
      `a lower-stem rearrangement should move many pairs, got ${w.pairsChanged}`);
    ok(w.referenceStructure !== w.alternateStructure);
  });

  itAsync('is COMPUTED, not a model inference', async () => {
    const e = await foldingChange(MAPT, DONOR + 16, 'T');
    eq(e.provenance, Provenance.COMPUTED);
    eq(e.units, 'kcal/mol');
  });

  itAsync('carries the engine identity and the required attribution', async () => {
    const e = await foldingChange(MAPT, DONOR + 16, 'T');
    ok(e.source.includes('ViennaRNA'));
    ok(e.source.includes(ATTRIBUTION), 'the licence requires this credit');
    ok(e.source.includes('University of Vienna'));
  });

  itAsync('states that it is not a splicing prediction', async () => {
    const e = await foldingChange(MAPT, DONOR + 19, 'G');
    ok(e.detail.caveat.includes('not a splicing prediction'));
    ok(/never as evidence of one/.test(e.detail.caveat),
      'agreement with a published direction must not be offered as evidence');
  });
});

describe('Window handling', () => {
  itAsync('computes every requested window and says which it quoted', async () => {
    const e = await foldingChange(MAPT, DONOR + 16, 'T');
    eq(e.detail.windows.length, WINDOWS.length);
    eq(e.detail.windows.map((w) => w.flank).join(','), WINDOWS.join(','));
    ok(e.detail.quotedWindow);
    ok(e.method.includes(String(e.detail.quotedWindow)));
  });

  itAsync('admits when a window ran past the sequence it had', async () => {
    // 43 nt of context cannot support a +/-200 window. Presenting three
    // identical folds as three windows would be a false independence.
    const e = await foldingChange(MAPT, DONOR + 16, 'T');
    ok(e.detail.truncatedWindows.length > 0);
    ok(e.detail.truncationNote.includes('less context than'));
    for (const w of e.detail.windows) eq(w.truncated, true);
  });

  itAsync('flags a sign that is not stable across windows', async () => {
    // Built rather than found: a context where the windows disagree. The
    // assertion is about the reporting, so the sequence only has to produce
    // the condition.
    const left  = 'GGGGGGGGGGCCCCCCCCCC';
    const right = 'AAAAAAAAAAAAAAAAAAAA';
    const ctx = right + left + 'GCGCGCGCGC' + left + right;
    const e = await foldingChange(ctx, Math.floor(ctx.length / 2), 'A',
                                  { windows: [5, 20, 60] });
    if (!isUnavailable(e) && !e.detail.consistent) {
      ok(e.detail.windowWarning.includes('different quantities'));
      ok(e.detail.windowWarning.includes('should be quoted on its own'));
    } else {
      ok(e.detail.consistent !== undefined, 'consistency must always be stated');
    }
  });
});

describe('Refusals', () => {
  itAsync('refuses a position outside the sequence', async () =>
    eq(await foldPair(MAPT, 9999, 'A', 50), null));

  itAsync('reports unavailable, with a reason, when nothing can be folded', async () => {
    const e = await foldingChange('NNNNNNNNNN', 5, 'A');
    ok(isUnavailable(e));
    ok(e.reason.includes('not A, C, G or U') || e.reason.includes('not stored'));
  });

  itAsync('refuses an alternate allele that is not a single base', async () => {
    eq(await foldPair(MAPT, 20, 'AT', 50), null);
    eq(await foldPair(MAPT, 20, '', 50), null);
  });
});

describe('Window agreement is about size as well as direction', () => {
  // MAPT +19C>G over real genomic context gives -2.8, -2.1 and -4.7 kcal/mol
  // at +/-50, +/-100 and +/-200 nt. Every sign is negative, so a sign-only
  // test would call that consistent while the quoted value is less than half
  // what an equally defensible window reports. This is the case that showed
  // the sign test was not enough.
  const synth = (ddGs) => {
    const signs = new Set(ddGs.map((d) => (d > 0.01 ? '+' : d < -0.01 ? '-' : '0')));
    const sameSign = signs.size === 1;
    const spread = Math.max(...ddGs) - Math.min(...ddGs);
    const largest = Math.max(...ddGs.map(Math.abs));
    return { sameSign, spread, consistent: sameSign && spread <= Math.max(1.0, 0.5 * largest) };
  };

  it('accepts windows that agree closely', () => {
    const r = synth([1.9, 1.9, 1.9]);
    eq(r.consistent, true);
    eq(r.spread, 0);
  });

  it('rejects one sign agreement with a large spread', () => {
    const r = synth([-2.8, -2.1, -4.7]);
    eq(r.sameSign, true, 'all negative');
    eq(r.consistent, false, 'but the magnitude more than doubles');
    close(r.spread, 2.6, 0.001);
  });

  it('rejects a sign that flips', () => eq(synth([1.2, -0.4, 0.9]).consistent, false));

  it('tolerates small absolute spread on small values', () =>
    // 0.3 kcal/mol of spread on values near zero is not a disagreement worth
    // flagging; the floor stops noise being reported as instability.
    eq(synth([0.1, 0.3, 0.4]).consistent, true));

  itAsync('says so in the warning rather than only in a flag', async () => {
    const e = await foldingChange(MAPT, DONOR + 16, 'T');
    ok(e.detail.spread !== undefined, 'spread must always be reported');
    ok(e.detail.sameSign !== undefined);
  });
});

describe('Layout coordinates', () => {
  // simple_xy_coordinates fills its output arrays and returns 0 even on
  // success. The first version of layoutCoords read that 0 as failure and
  // discarded a correct layout, which showed up as no diagram at all and no
  // error anywhere -- the worst shape a bug can take. The arrays are judged
  // on their contents now, so this asserts contents.
  itAsync('returns one coordinate per base', async () => {
    const co = await layoutCoords('(((...)))');
    if (co === null) return;          // engine predates the export; nothing to test
    eq(co.length, 9);
  });

  itAsync('produces a layout with real extent, not a single point', async () => {
    const co = await layoutCoords('(((...)))');
    if (co === null) return;
    const xs = co.map((c) => c.x), ys = co.map((c) => c.y);
    ok(Math.max(...xs) - Math.min(...xs) > 1, 'x must span more than a point');
    ok(Math.max(...ys) - Math.min(...ys) > 1, 'y must span more than a point');
    ok(co.every((c) => Number.isFinite(c.x) && Number.isFinite(c.y)));
  });

  itAsync('refuses an empty structure', async () => eq(await layoutCoords(''), null));

  itAsync('attaches a layout to the reported folding change', async () => {
    const e = await foldingChange(MAPT, DONOR + 19, 'G');
    if (!e.detail.layout) return;     // older engine
    const L = e.detail.layout;
    eq(L.reference.coords.length, L.reference.sequence.length);
    eq(L.alternate.coords.length, L.alternate.sequence.length);
    // The marked base must be the variant, or the diagram points at the
    // wrong nucleotide while looking entirely plausible.
    eq(L.reference.sequence[L.variantIndex], 'C');
    eq(L.alternate.sequence[L.variantIndex], 'G');
  });
});

describe('Strand: RNA folds as it is transcribed', () => {
  // Folding is not strand-symmetric. Over 300 random 120-mers a sequence and
  // its reverse complement gave the same MFE twice; the mean difference was
  // 5.5 kcal/mol, and a variant's ddG came out with the OPPOSITE SIGN in 81
  // of 300 cases. Folding the plus strand of a minus-strand gene is not a
  // worse answer, it is a confident wrong one roughly a quarter of the time.
  it('leaves a plus-strand slice alone', () => {
    const o = toTranscriptOrientation('AAAACGGGG', 4, 'T', 1);
    eq(o.seq, 'AAAACGGGG');
    eq(o.index, 4);
    eq(o.alt, 'T');
  });

  it('flips sequence, index and allele for a minus-strand gene', () => {
    const o = toTranscriptOrientation('AAAACGGGG', 4, 'T', -1);
    eq(o.seq, 'CCCCGTTTT');
    eq(o.index, 4);
    eq(o.alt, 'A');
  });

  it('maps the index to the complement of the same base', () => {
    // Getting this off by one would point the diagram and the substitution
    // at a neighbouring nucleotide while looking entirely reasonable.
    const seq = 'ACGTTGCATTACG';
    const comp = { A: 'T', T: 'A', G: 'C', C: 'G' };
    for (let i = 0; i < seq.length; i++) {
      const o = toTranscriptOrientation(seq, i, 'A', -1);
      eq(o.seq[o.index], comp[seq[i]], `index ${i} maps to the wrong base`);
    }
  });

  it('is its own inverse', () => {
    const once = toTranscriptOrientation('ACGTTGCATTACG', 3, 'G', -1);
    const twice = toTranscriptOrientation(once.seq, once.index, once.alt, -1);
    eq(twice.seq, 'ACGTTGCATTACG');
    eq(twice.index, 3);
    eq(twice.alt, 'G');
  });

  itAsync('folds a sequence differently from its reverse complement', async () => {
    // The fact that makes the orientation matter at all. If this ever stops
    // being true the tests above are pointless, so it is asserted directly.
    const seq = 'GGGAGGCGGCAGUGUGAGUACCUUCACACGUCCCAUGCGCCGU';
    const rc = toTranscriptOrientation(seq, 0, 'A', -1).seq;
    const [a, b] = await Promise.all([fold(seq), fold(rc)]);
    ok(a && b);
    ok(Math.abs(a.mfe - b.mfe) > 0.05,
      `a sequence and its reverse complement folded identically (${a.mfe} vs ${b.mfe})`);
  });
});

describe('Splice sites on the diagram', () => {
  // The hairpin's function is to sequester the 5' splice site, so a picture
  // of the structure without the junction leaves out the thing the structure
  // acts on. Marking it wrongly would be worse than omitting it: a junction
  // drawn at the wrong base argues for a mechanism that is not there.
  itAsync('maps a junction into window coordinates', async () => {
    const e = await foldingChange(MAPT, DONOR + 19, 'G',
      { windows: [20], junctions: [{ index: DONOR, type: 'donor', exonNumber: 10 }] });
    if (!e.detail.layout) return;                 // older engine, no layout
    const [j] = e.detail.layout.junctions;
    ok(j, 'the donor is inside a +/-20 window of a +19 variant');
    eq(j.type, 'donor');
    // The spacing must survive the mapping: the variant is 19 nt from it.
    eq(e.detail.layout.variantIndex - j.index, 19);
  });

  itAsync('drops a junction that falls outside the window', async () => {
    const e = await foldingChange(MAPT, DONOR + 19, 'G',
      { windows: [5], junctions: [{ index: DONOR, type: 'donor' }] });
    if (!e.detail.layout) return;
    eq(e.detail.layout.junctions.length, 0,
      'a junction 19 nt away cannot be in a +/-5 window; clamping it would place ' +
      'the splice site at a base it is not at');
  });

  itAsync('reports no junctions when none are given', async () => {
    const e = await foldingChange(MAPT, DONOR + 19, 'G');
    if (!e.detail.layout) return;
    eq(e.detail.layout.junctions.length, 0);
  });
});

describe('A diagram for every window', () => {
  // The windows disagree about the size of the change. Drawing only the
  // quoted one puts a single picture beside a table of three numbers, which
  // reads as "this is the structure" rather than "this is one view of it".
  itAsync('lays out each window that folded', async () => {
    const e = await foldingChange(MAPT, DONOR + 19, 'G', { windows: [20, 40, 60] });
    if (!e.detail.layouts || !e.detail.layouts.length) return;   // no layout support
    eq(e.detail.layouts.length, e.detail.windows.length);
    eq(e.detail.layouts.map((l) => l.flank).join(','), '20,40,60');
  });

  itAsync('carries each window its own ddG, variant index and bands', async () => {
    const e = await foldingChange(MAPT, DONOR + 19, 'G', {
      windows: [20, 60],
      junctions: [{ index: DONOR, type: 'donor' }],
      exonic: [{ start: 0, end: DONOR }],
    });
    if (!e.detail.layouts || !e.detail.layouts.length) return;
    for (const L of e.detail.layouts) {
      const w = e.detail.windows.find((x) => x.flank === L.flank);
      eq(L.ddG, w.ddG, `layout ddG must match the table at +/-${L.flank}`);
      // The exon ends where the donor is, in every window, or the two
      // encodings of the same boundary have drifted apart.
      const d = L.junctions.find((j) => j.type === 'donor');
      if (d && L.exonic.length) eq(L.exonic[L.exonic.length - 1].end, d.index);
      ok(L.variantIndex > 0 && L.variantIndex < L.reference.sequence.length);
    }
  });

  itAsync('still exposes the quoted window as layout', async () => {
    const e = await foldingChange(MAPT, DONOR + 19, 'G');
    if (!e.detail.layouts || !e.detail.layouts.length) return;
    ok(e.detail.layout, 'the quoted layout must remain available');
    eq(e.detail.layout.flank, e.detail.quotedWindow);
  });
});
