import { describe, it, eq, ok } from './harness.mjs';
import { windowSequence, MAX_CONTEXT, ESM_MODELS, scoreSubstitution } from '../src/modules/esm.js';
import { isUnavailable } from '../src/core/evidence.js';

describe('ESM-2 model registry', () => {
  it('declares an MIT licence for every bundled option', () => {
    for (const [k, m] of Object.entries(ESM_MODELS)) {
      ok(m.licence.includes('MIT'), `${k} licence: ${m.licence}`);
    }
  });

  it('names the Hugging Face repo for every option', () => {
    for (const m of Object.values(ESM_MODELS)) ok(m.id.startsWith('Xenova/esm2_'));
  });
});

describe('Context windowing', () => {
  it('leaves a short protein untouched', () => {
    const w = windowSequence('ACDEFGHIK', 5);
    eq(w.windowed, false); eq(w.seq, 'ACDEFGHIK'); eq(w.localPos, 5);
  });

  it('windows a long protein to the context limit', () => {
    const long = 'A'.repeat(3000);
    const w = windowSequence(long, 1500);
    eq(w.windowed, true);
    eq(w.seq.length, MAX_CONTEXT);
  });

  it('keeps the variant inside the window', () => {
    const long = 'A'.repeat(3000);
    for (const pos of [1, 2, 500, 1500, 2999, 3000]) {
      const w = windowSequence(long, pos);
      ok(w.localPos >= 1 && w.localPos <= w.seq.length,
        `position ${pos} fell outside the window at local ${w.localPos}`);
    }
  });

  it('preserves the residue at the variant position after windowing', () => {
    const seq = 'A'.repeat(1500) + 'W' + 'A'.repeat(1500);
    const pos = 1501;
    const w = windowSequence(seq, pos);
    eq(w.seq[w.localPos - 1], 'W');
  });

  it('clamps the window to the end of the protein', () => {
    const long = 'A'.repeat(2000);
    const w = windowSequence(long, 1999);
    eq(w.end, 2000);
    eq(w.seq.length, MAX_CONTEXT);
  });
});

describe('Input validation before any model is loaded', () => {
  it('refuses incomplete input', async () => {
    ok(isUnavailable(await scoreSubstitution({ peptide: 'ACDE' })));
  });

  it('refuses a wild-type residue that disagrees with the peptide', async () => {
    const r = await scoreSubstitution({
      peptide: 'ACDEFG', position: 2, wtResidue: 'W', mutResidue: 'A',
    });
    ok(isUnavailable(r));
    ok(r.reason.includes('sequence mismatch'));
  });
});
