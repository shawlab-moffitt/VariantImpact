/**
 * spliceproximity.test.mjs
 *
 * Written from a real miss: CD33 rs12459419 (chr19:51225221C>T) is the 4th
 * base of exon 2, one nucleotide outside the 23 nt acceptor window, and is
 * reported in the literature to cause exon 2 skipping. The application
 * scored nothing for it while a protein-level predictor called it likely
 * benign. Silence in the splicing section must never read as "no effect".
 */
import { describe, it, eq, ok } from './harness.mjs';
import { plusTranscript, minusTranscript } from './fixtures.mjs';
import { spliceProximity, proteinPredictorCaveat, ZONES } from '../src/modules/spliceproximity.js';
import { isUnavailable, Provenance } from '../src/core/evidence.js';

// Fixture: exons 1001-1030, 1081-1110, 1161-1200 on the plus strand.
describe('Distance to the nearest junction', () => {
  const tx = plusTranscript();

  it('is computed, not predicted', () =>
    eq(spliceProximity(tx, 1031).provenance, Provenance.COMPUTED));

  it('identifies the invariant dinucleotide at intron +1', () => {
    const e = spliceProximity(tx, 1031);
    eq(e.value.zone, 'canonical-dinucleotide');
    eq(e.value.assessable, true);
    eq(e.value.nearestJunction.type, 'donor');
  });

  it('identifies the intronic splice region at +5', () => {
    const e = spliceProximity(tx, 1035);
    eq(e.value.zone, 'splice-region-intronic');
    eq(e.value.assessable, true);
  });

  it('identifies the last bases of an exon as covered', () => {
    const e = spliceProximity(tx, 1030);   // final exonic base, donor side
    eq(e.value.side, 'exonic');
    eq(e.value.zone, 'splice-region-exonic');
    eq(e.value.assessable, true);
  });

  it('flags the CD33 zone \u2014 exonic, close to a junction, NOT assessable', () => {
    // 4th base of exon 2 is 1084; the acceptor boundary base is 1081.
    const e = spliceProximity(tx, 1084);
    eq(e.value.side, 'exonic');
    eq(e.value.distance, 3);
    eq(e.value.zone, 'near-junction-exonic');
    eq(e.value.assessable, false);
    ok(e.detail.warning.includes('not assessed'), e.detail.warning);
  });

  it('says a deep-learning model is needed for that zone', () => {
    const e = spliceProximity(tx, 1084);
    ok(e.detail.interpretation.includes('deep-learning splice model'));
    ok(e.detail.interpretation.includes('enhancers and silencers'));
  });

  it('flags deep intronic positions as unassessable too', () => {
    const e = spliceProximity(tx, 1050);
    eq(e.value.side, 'intronic');
    eq(e.value.zone, 'deep-intronic');
    eq(e.value.assessable, false);
    ok(e.detail.interpretation.includes('Branch points'));
  });

  it('reports the correct junction on the minus strand', () => {
    // Minus-strand exons are 1001-1040, 1091-1120, 1171-1200, and the
    // transcript reads downwards, so 1001-1040 is its LAST exon and its
    // acceptor is at the high coordinate, 1040.
    const e = spliceProximity(minusTranscript(), 1031);
    eq(e.value.nearestJunction.type, 'acceptor');
    eq(e.value.nearestJunction.genomic, 1040);
    eq(e.value.distance, 9);
    eq(e.value.side, 'exonic');
    eq(e.value.zone, 'near-junction-exonic');
  });

  it('picks the nearer of two junctions flanking the variant', () => {
    const tx = plusTranscript();
    // 1035 is 5 nt past the donor at 1030 and 46 nt before the acceptor at 1081.
    eq(spliceProximity(tx, 1035).value.nearestJunction.genomic, 1030);
    // 1078 is 48 nt past that donor and 3 nt before the acceptor.
    eq(spliceProximity(tx, 1078).value.nearestJunction.genomic, 1081);
  });

  it('refuses without a transcript or position', () => {
    ok(isUnavailable(spliceProximity(null, 100)));
    ok(isUnavailable(spliceProximity(plusTranscript(), NaN)));
  });

  it('every zone declares whether the consensus model covers it', () => {
    for (const z of ZONES) {
      eq(typeof z.assessable, 'boolean', z.id);
      ok(z.note.length > 0, z.id);
    }
  });
});

describe('Warning that protein predictors are blind to splicing', () => {
  const tx = plusTranscript();

  it('warns for a substitution close to a junction', () => {
    const c = proteinPredictorCaveat(spliceProximity(tx, 1084));
    ok(c, 'expected a caveat');
    ok(c.includes('blind to splicing'));
    ok(c.includes('not evidence that the variant is harmless'));
  });

  it('names the distance and the junction so the reader can judge', () => {
    const c = proteinPredictorCaveat(spliceProximity(tx, 1084));
    ok(c.includes('3 nt'));
    ok(c.includes('acceptor'));
  });

  it('still warns anywhere within 50 nt of a junction', () => {
    // 1180 is 19 nt from the acceptor at 1161.
    ok(proteinPredictorCaveat(spliceProximity(tx, 1180)));
  });

  it('does not warn beyond 50 nt', () => {
    // The fixture is too small to hold such a position, so the threshold is
    // exercised directly on the shape the function consumes.
    const far = { provenance: 'computed', value: {
      nearestJunction: { type: 'donor', exonNumber: 1 }, distance: 51 } };
    eq(proteinPredictorCaveat(far), null);
  });

  it('returns nothing when proximity is unavailable', () =>
    eq(proteinPredictorCaveat(spliceProximity(null, 1)), null));
});
