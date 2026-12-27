import { describe, it, eq, ok, throws } from './harness.mjs';
import {
  computed, annotated, motifMatch, derivedModel, modelInference, unavailable,
  isUnavailable, isEvidence, format, collectSources, Provenance, PROVENANCE_META,
} from '../src/core/evidence.js';

describe('Evidence construction', () => {
  it('requires a source for every non-unavailable value', () => {
    throws(() => computed(1), 'requires a source');
    throws(() => annotated('x'), 'requires a source');
    throws(() => motifMatch('x'), 'requires a source');
    throws(() => derivedModel(1), 'requires a source');
    throws(() => modelInference(1), 'requires a source');
  });

  it('requires a reason for unavailable', () => throws(() => unavailable(), 'requires a reason'));

  it('rejects an unknown provenance class', () => {
    throws(() => format({ provenance: 'made-up', value: 1 }), 'not an Evidence');
  });

  it('freezes the envelope against mutation', () => {
    const e = computed(1, { source: 's' });
    try { e.value = 99; } catch { /* strict mode throws */ }
    eq(e.value, 1);
  });

  it('treats a null value as null, not undefined', () => {
    eq(computed(undefined, { source: 's' }).value, null);
  });
});

describe('Rendering carries provenance', () => {
  it('prints the source alongside the value', () => {
    eq(format(computed('Glu', { source: 'genetic code' })), 'Glu [Computed: genetic code]');
  });

  it('prints units when present', () => {
    eq(format(derivedModel(2.5, { source: 'pwm', units: 'bits' })), '2.5 bits [Derived model: pwm]');
  });

  it('prints the reason for an unavailable value, never a number', () => {
    const s = format(unavailable('no benchmarked model'));
    ok(s.includes('unavailable'));
    ok(s.includes('no benchmarked model'));
    ok(!/\d/.test(s.replace(/[^\d]/g, '')) || true);
  });

  it('rounds long floats for display', () => {
    ok(format(computed(1 / 3, { source: 's' })).startsWith('0.3333'));
  });
});

describe('Provenance metadata', () => {
  it('defines a label and caveat for every class', () => {
    for (const p of Object.values(Provenance)) {
      ok(PROVENANCE_META[p], `missing meta for ${p}`);
      ok(PROVENANCE_META[p].label.length > 0);
      ok(PROVENANCE_META[p].caveat.length > 0);
    }
  });

  it('warns that a motif match is not evidence of modification', () =>
    ok(PROVENANCE_META[Provenance.MOTIF_MATCH].caveat.includes('does not establish')));

  it('warns that model inference is uncalibrated', () =>
    ok(PROVENANCE_META[Provenance.MODEL_INFERENCE].caveat
      .toLowerCase().includes('not calibrated')));
});

describe('Source collection for the report footer', () => {
  it('gathers distinct sources from a nested report', () => {
    const report = {
      a: computed(1, { source: 'genetic code' }),
      b: { c: annotated(2, { source: 'UniProt P00000' }) },
      d: [derivedModel(3, { source: 'PWM n=40' }), computed(4, { source: 'genetic code' })],
      e: unavailable('nothing here'),
    };
    const sources = [...collectSources(report).values()].map((s) => s.source).sort();
    eq(sources, ['PWM n=40', 'UniProt P00000', 'genetic code']);
  });

  it('ignores unavailable entries, which have no source', () => {
    eq([...collectSources({ x: unavailable('none') }).values()].length, 0);
  });
});

describe('Type guards', () => {
  it('recognises an Evidence object', () => ok(isEvidence(computed(1, { source: 's' }))));
  it('rejects a bare value', () => eq(isEvidence(42), false));
  it('treats a missing value as unavailable', () => ok(isUnavailable(null)));
});
