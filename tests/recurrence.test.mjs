/**
 * recurrence.test.mjs — somatic recurrence (cBioPortal) and population
 * frequency (gnomAD). Response shapes below match live responses observed
 * in December 2026.
 */
import { describe, it, eq, ok, close } from './harness.mjs';
import { tally, recurrence, hotspots, COHORTS } from '../src/data/cbioportal.js';
import {
  combined, describeFrequency, variantEvidence, constraintEvidence, variantId,
} from '../src/data/gnomad.js';
import { isUnavailable, Provenance } from '../src/core/evidence.js';

/* cBioPortal /mutations?projection=SUMMARY record shape, trimmed. */
const mk = (sample, change, pos) =>
  ({ uniqueSampleKey: sample, sampleId: sample, proteinChange: change, proteinPosStart: pos });

const MUTS = [
  ...Array.from({ length: 5 }, (_, i) => mk(`s${i}`, 'V600E', 600)),
  mk('s5', 'V600K', 600),
  ...Array.from({ length: 3 }, (_, i) => mk(`g${i}`, 'G469A', 469)),
  mk('d0', 'D594N', 594),
  // the same sample reported twice: must not be double counted
  mk('s0', 'V600E', 600),
];

describe('Tallying tumour mutations', () => {
  const t = tally(MUTS);

  it('counts distinct samples, not rows', () => {
    eq(t.changeCounts.find((c) => c.change === 'V600E').samples, 5);
  });

  it('aggregates every substitution at a residue', () => {
    eq(t.residueCounts.find((r) => r.position === 600).samples, 6);
  });

  it('ranks residues by sample count', () => {
    eq(t.residueCounts[0].position, 600);
    eq(t.residueCounts[1].position, 469);
  });
});

describe('Recurrence report', () => {
  const t = tally(MUTS);
  const cohort = COHORTS.msk_impact_2017;

  it('reports the exact substitution and the residue separately', () => {
    const e = recurrence(t, { position: 600, from: 'V', to: 'E' }, cohort, 1000);
    eq(e.value.exactSamples, 5);
    eq(e.value.residueSamples, 6);
  });

  it('gives a denominator and a percentage', () => {
    const e = recurrence(t, { position: 600, from: 'V', to: 'E' }, cohort, 1000);
    eq(e.value.cohortSize, 1000);
    close(e.value.percentOfCohort, 0.6, 1e-9);
  });

  it('ranks the residue within the gene', () => {
    const e = recurrence(t, { position: 600, from: 'V', to: 'E' }, cohort, 1000);
    eq(e.value.residueRank, 1);
    ok(e.detail.interpretation.includes('most frequently mutated residue'));
  });

  it('lists other changes seen at the same residue', () => {
    const e = recurrence(t, { position: 600, from: 'V', to: 'E' }, cohort, 1000);
    eq(e.value.otherChangesHere.map((c) => c.change), ['V600K']);
  });

  it('is tagged annotated: it is a count, not a prediction', () => {
    const e = recurrence(t, { position: 600, from: 'V', to: 'E' }, cohort, 1000);
    eq(e.provenance, Provenance.ANNOTATED);
  });

  it('warns that recurrence is not causation', () => {
    const e = recurrence(t, { position: 600, from: 'V', to: 'E' }, cohort, 1000);
    ok(e.detail.warning.includes('not causation'));
    ok(e.detail.warning.includes('passenger'));
  });

  it('carries the cohort caveat, so a count is never read as population data', () => {
    const e = recurrence(t, { position: 600, from: 'V', to: 'E' }, cohort, 1000);
    ok(e.detail.cohortCaveat.includes('targeted panel'));
    ok(e.method.includes('not from a population'));
  });

  it('treats an unobserved residue as an absence in one cohort, not as evidence', () => {
    const e = recurrence(t, { position: 123, from: 'A', to: 'T' }, cohort, 1000);
    eq(e.value.residueSamples, 0);
    ok(e.detail.interpretation.includes('not evidence'));
  });

  it('lists the top residues for context', () => {
    const h = hotspots(tally(MUTS), 2);
    eq(h.value.length, 2);
    eq(h.value[0].position, 600);
  });
});

describe('gnomAD frequency', () => {
  it('builds a variant id without a chr prefix', () =>
    eq(variantId('chr7', 140753336, 'A', 'T'), '7-140753336-A-T'));

  it('combines exome and genome call sets', () => {
    const c = combined({ exome: { ac: 2, an: 1000 }, genome: { ac: 1, an: 500 } });
    eq(c.ac, 3); eq(c.an, 1500); close(c.af, 0.002, 1e-9);
  });

  it('handles a variant present in only one call set', () => {
    const c = combined({ exome: { ac: 2, an: 1460618 }, genome: null });
    eq(c.ac, 2);
    close(c.af, 2 / 1460618, 1e-12);
  });

  it('bands a common polymorphism and says it argues against pathogenicity', () => {
    const d = describeFrequency({ observed: true, af: 0.05 });
    eq(d.band, 'common');
    ok(d.note.includes('against'));
  });

  it('bands a rare variant without overclaiming', () => {
    const d = describeFrequency({ observed: true, af: 1e-6 });
    eq(d.band, 'rare');
    ok(d.note.includes('not evidence of either'));
  });

  it('treats absence as weak evidence and says why', () => {
    const d = describeFrequency({ observed: false, af: 0 });
    eq(d.band, 'absent');
    ok(d.note.includes('weak evidence'));
    ok(d.note.includes('common polymorphism'), d.note);
  });

  it('states the asymmetry of the evidence on every report', () => {
    const e = variantEvidence({ id: '7-140753336-A-T',
      variant: { rsids: ['rs113488022'], exome: { ac: 2, an: 1460618, af: 1.37e-6 }, genome: null } });
    ok(e.detail.asymmetry.includes('argues only weakly for it'));
    eq(e.value.rsids[0], 'rs113488022');
  });

  it('notes that gnomAD is not a healthy cohort', () => {
    const e = variantEvidence({ id: 'x', variant: null });
    ok(e.detail.populationNote.includes('not a healthy cohort'));
  });
});

describe('gnomAD gene constraint', () => {
  const BRAF = { pLI: 0.9999, oe_mis: 0.5772, oe_mis_lower: 0.538, oe_mis_upper: 0.6197,
                 mis_z: 5.5203, obs_mis: 541, exp_mis: 937.26 };

  it('flags a missense-intolerant gene', () => {
    const e = constraintEvidence(BRAF, 'BRAF');
    eq(e.detail.missenseIntolerant, true);
    ok(e.detail.interpretation.includes('depleted of missense variation'));
  });

  it('does not flag a tolerant gene', () => {
    const e = constraintEvidence({ ...BRAF, mis_z: 0.4, oe_mis: 1.02 }, 'XYZ');
    eq(e.detail.missenseIntolerant, false);
    ok(e.detail.interpretation.includes('close to the expected rate'));
  });

  it('says plainly that constraint is gene-level, not residue-level', () => {
    const e = constraintEvidence(BRAF, 'BRAF');
    ok(e.detail.scope.includes('nothing about this residue'));
  });

  it('is unavailable when gnomAD has no record', () =>
    ok(isUnavailable(constraintEvidence(null, 'XYZ'))));
});
