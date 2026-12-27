/**
 * cd33.test.mjs — regression lock for the variant that exposed the bug.
 *
 * chr19:g.51225221C>T (rs12459419, CD33 p.Ala14Val) is a published splicing
 * variant. The tool mishandled it three ways at once:
 *
 *   1. it sits at the 4th base of exon 2, one base outside the 23 nt acceptor
 *      window, so no site was scored;
 *   2. CD33 has too few donor sites to fit a matrix, so Phase 4 refused;
 *   3. AlphaMissense scored the protein change 0.1529, "likely benign" --
 *      correct about the protein and actively misleading about the variant.
 *
 * Nothing in the report said the splicing question had gone unanswered. The
 * three-state logic exists so it has to say so, and these tests hold it to
 * that.
 *
 * NOTE ON THE FIXTURE
 * No delta score here is a prediction. The weights have not been obtained, so
 * the tool has never scored this variant, and inventing a number that looked
 * like one would be the exact failure this project is built to avoid. The
 * table below is a SHAPE fixture: it proves the lookup routes the three states
 * to the right place. Its scores stand for "a hit", not for CD33's hit. The
 * coordinates and exon geometry, by contrast, are the real published ones.
 */
import { describe, it, eq, ok } from './harness.mjs';
import { lookup, wasScored } from '../src/data/splicetable.js';
import { isUnavailable, Provenance } from '../src/core/evidence.js';
import { spliceProximity } from '../src/modules/spliceproximity.js';
import { Transcript } from '../src/core/transcript.js';

const CD33_POS = 51225221;   // published; GRCh38
const EXON2_START = 51225218; // published; variant is the 4th exonic base

describe('CD33 rs12459419 with no table — the state the tool is in today', () => {
  const e = lookup(null, { pos: CD33_POS, alt: 'T' });

  it('reports the splicing question as unanswered, not as answered "no"', () => {
    ok(isUnavailable(e), 'with no table this must be an absence');
    ok(!/no effect|benign|unaffected/i.test(e.reason),
      'an absence must never be worded as a negative finding');
  });

  it('says why it is absent rather than leaving it blank', () =>
    ok(e.reason.includes('has not been processed')));
});

describe('CD33 rs12459419 against a table that does not cover it', () => {
  // A junctions-only run that stops short of this position: the honest
  // outcome is "not assessed", and getting this wrong is the original bug.
  const narrow = {
    schemaVersion: 1, symbol: 'CD33', chrom: '19', assembly: 'GRCh38',
    provenance: { model: 'shape fixture, not a prediction', computedAt: '2026-12-27T00:00:00Z',
                  computedOn: 'test', scope: 'junctions', threshold: 0.01 },
    scoredIntervals: [[51225100, 51225210]],   // ends before the variant
    entries: [], byPos: new Map(),
  };
  const e = lookup(narrow, { pos: CD33_POS, alt: 'T' });

  it('is unavailable, not a negative', () => {
    ok(isUnavailable(e));
    eq(e.detail.notScored, true);
  });

  it('spells out that not assessed differs from no effect', () =>
    ok(e.reason.includes('not the same as having no effect')));

  it('names the scope, so the gap is attributable', () =>
    ok(e.reason.includes('junctions')));

  it('agrees with the interval arithmetic', () => {
    eq(wasScored(narrow, CD33_POS), false);
    eq(wasScored(narrow, 51225210), true);
  });
});

describe('CD33 rs12459419 once a whole-locus run covers it', () => {
  const pos = CD33_POS;
  const entry = [pos, 'T', 0.71, 0.04, 0.00, 0.01, -3, 14, 0, 7]; // shape only
  const covered = {
    schemaVersion: 1, symbol: 'CD33', chrom: '19', assembly: 'GRCh38',
    provenance: { model: 'shape fixture, not a prediction', computedAt: '2026-12-27T00:00:00Z',
                  computedOn: 'test', scope: 'locus', threshold: 0.01 },
    scoredIntervals: [[51224000, 51230000]],
    entries: [entry], byPos: new Map([[pos, [entry]]]),
  };

  it('returns a scored result rather than an absence', () => {
    const e = lookup(covered, { pos, alt: 'T' });
    ok(!isUnavailable(e));
    eq(e.provenance, Provenance.MODEL_INFERENCE);
  });

  it('a neighbouring position inside the run reads as a real negative', () => {
    const e = lookup(covered, { pos: pos + 1, alt: 'A' });
    ok(!isUnavailable(e), 'inside the scored region this is a finding, not a gap');
    eq(e.detail.belowThreshold, true);
  });

  it('a position outside the run still reads as unassessed', () =>
    ok(isUnavailable(lookup(covered, { pos: 51231000, alt: 'A' }))));

  it('the three states are mutually exclusive at a single position', () => {
    const hit = lookup(covered, { pos, alt: 'T' });
    const cleared = lookup(covered, { pos, alt: 'G' });      // scored, not retained
    const absent = lookup(covered, { pos: 51231000, alt: 'T' });
    eq(isUnavailable(hit), false);
    eq(isUnavailable(cleared), false);
    eq(cleared.detail.belowThreshold, true);
    eq(hit.detail?.belowThreshold, undefined);
    eq(isUnavailable(absent), true);
  });
});

describe('The protein-level caveat that should have fired all along', () => {
  // CD33 is plus-strand on chr19. Only the exon boundaries matter here, and
  // exon 2's start is the published one, so the 3 nt offset is real.
  const tx = new Transcript({
    id: 'ENST00000262262', gene: 'CD33', chrom: '19', strand: 1,
    exons: [
      { start: 51224500, end: 51225100 },
      { start: EXON2_START, end: 51225400 },
    ],
    source: 'published CD33 exon 2 boundary; neighbouring exon simplified',
  });

  it('measures the published 3 nt offset into exon 2', () => {
    const { value: p } = spliceProximity(tx, CD33_POS);
    eq(p.distance, 3);
    eq(p.side, 'exonic');
    eq(p.nearestJunction.type, 'acceptor');
    eq(p.nearestJunction.exonNumber, 2);
    eq(p.nearestJunction.genomic, EXON2_START);
  });

  it('declares the zone unassessable by a consensus matrix', () => {
    const e = spliceProximity(tx, CD33_POS);
    eq(e.value.zone, 'near-junction-exonic');
    eq(e.value.assessable, false);
    eq(e.detail.coveredByConsensusModel, false);
  });

  it('warns in so many words that a null here is not a negative', () => {
    const { detail } = spliceProximity(tx, CD33_POS);
    ok(detail.warning.includes('not assessed, not no effect'),
      'the warning must say this outright, since the whole bug was the inference that it meant no effect');
  });

  it('names what would be needed instead of implying nothing is', () =>
    ok(/deep-learning splice model/i.test(spliceProximity(tx, CD33_POS).detail.interpretation)));
});
