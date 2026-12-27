/**
 * spliceproximity.js — where a variant sits relative to the nearest splice
 * junction, and what is and is not knowable about that zone.
 *
 * WHY THIS EXISTS
 * The position weight matrix scores a 9 nt donor and 23 nt acceptor window.
 * A variant one base outside those windows gets no splice signal at all, and
 * the report then says nothing about splicing — which reads as "no splicing
 * effect" rather than "not assessed".
 *
 * CD33 rs12459419 (chr19:51225221C>T) is the case that exposed this. It is
 * the 4th base of exon 2, one base beyond the acceptor window, reported in
 * the literature as causing exon 2 skipping. The application scored nothing,
 * while a protein-level predictor called it likely benign, because the
 * substitution it models (A14V) is not where the effect lies.
 *
 * This module is deterministic arithmetic on the exon model, so it is
 * COMPUTED. It makes no prediction: it says how far the variant is from a
 * junction and which methods can and cannot speak to that distance.
 */

import { computed, unavailable } from '../core/evidence.js';

/**
 * Zones, in nucleotides from the exon/intron boundary.
 * Exonic distances are 0-based from the terminal exon base; intronic
 * distances are 1-based into the intron, the usual HGVS convention.
 */
export const ZONES = Object.freeze([
  {
    id: 'canonical-dinucleotide', side: 'intronic', min: 1, max: 2,
    label: 'the invariant GT/AG dinucleotide',
    assessable: true,
    note: 'disruption here almost always abolishes the site; this is read ' +
          'directly from the sequence, not predicted',
  },
  {
    id: 'splice-region-intronic', side: 'intronic', min: 3, max: 8,
    label: 'the intronic splice region',
    assessable: true,
    note: 'within the scored window; frequently disruptive, and the position ' +
          'weight matrix covers it',
  },
  {
    id: 'splice-region-exonic', side: 'exonic', min: 0, max: 2,
    label: 'the last three bases of the exon',
    assessable: true,
    note: 'within the scored window; part of the core consensus',
  },
  {
    id: 'near-junction-exonic', side: 'exonic', min: 3, max: 50,
    label: 'exonic sequence close to the junction',
    assessable: false,
    note: 'OUTSIDE the scored window. Splicing can still be disrupted here, ' +
          'through exonic splicing enhancers and silencers and through ' +
          'acceptor context, and consensus models do not cover any of it. ' +
          'A deep-learning splice model is required to assess this zone.',
  },
  {
    id: 'deep-intronic', side: 'intronic', min: 9, max: 200,
    label: 'intronic sequence beyond the consensus',
    assessable: false,
    note: 'OUTSIDE the scored window. Branch points, polypyrimidine tract ' +
          'and cryptic sites live here and none is modelled by the ' +
          'consensus matrix. A deep-learning splice model is required.',
  },
]);

function classify(side, distance) {
  for (const z of ZONES) {
    if (z.side === side && distance >= z.min && distance <= z.max) return z;
  }
  return null;
}

/**
 * @param {Transcript} tx
 * @param {number} variantPos  genomic position
 */
export function spliceProximity(tx, variantPos) {
  if (!tx || !Number.isFinite(variantPos)) {
    return unavailable('no transcript or position for a proximity check');
  }
  const st = tx.structure();
  let best = null;
  for (const ex of st) {
    for (const [kind, g] of [['acceptor', ex.acceptorGenomic], ['donor', ex.donorGenomic]]) {
      if (g === null || g === undefined) continue;
      const d = Math.abs(variantPos - g);
      if (!best || d < best.distance) {
        best = { kind, exonNumber: ex.number, genomic: g, distance: d };
      }
    }
  }
  if (!best) {
    return computed(
      { nearestJunction: null, singleExon: true },
      { source: 'exon model of the loaded transcript',
        method: 'single-exon transcript: there is no splice junction to be near' }
    );
  }

  const loc = tx.locate(variantPos);
  const side = loc.region === 'intron' ? 'intronic' : 'exonic';
  // For an exonic base the distance to the boundary base is 0 at the very
  // edge; for an intronic base the first intronic base is +1.
  const distance = best.distance;
  const zone = classify(side, distance);

  return computed(
    {
      nearestJunction: { type: best.kind, exonNumber: best.exonNumber, genomic: best.genomic },
      distance, side,
      zone: zone ? zone.id : 'distant',
      assessable: zone ? zone.assessable : true,
    },
    {
      source: 'exon coordinates of the loaded transcript',
      method:
        `distance from the variant to the nearest annotated splice junction ` +
        `(${best.kind} of exon ${best.exonNumber})`,
      detail: {
        zoneLabel: zone ? zone.label : 'away from any junction',
        interpretation: zone
          ? `${distance} nt ${side === 'intronic' ? 'into the intron' : 'inside the exon'} ` +
            `from the ${best.kind} site of exon ${best.exonNumber} \u2014 ${zone.label}. ${zone.note}`
          : `${distance} nt from the nearest junction; local splice signals are ` +
            `unlikely to be affected, though deep-intronic and distal elements ` +
            `are not modelled here either`,
        coveredByConsensusModel: zone ? zone.assessable : false,
        warning: zone && !zone.assessable
          ? 'The splicing section of this report cannot assess this variant. ' +
            'A null result there means not assessed, not no effect.'
          : null,
      },
    }
  );
}

/**
 * Whether a protein-level predictor should be read with caution here.
 * A substitution close to a junction may act through splicing rather than
 * through the amino-acid change, and models of the latter are blind to it.
 */
export function proteinPredictorCaveat(proximity) {
  if (!proximity || proximity.provenance === 'unavailable') return null;
  const v = proximity.value;
  if (!v.nearestJunction) return null;
  if (v.distance > 50) return null;
  return (
    `This variant lies ${v.distance} nt from the ${v.nearestJunction.type} site ` +
    `of exon ${v.nearestJunction.exonNumber}. Predictors of amino-acid ` +
    `substitution effects, including AlphaMissense and the protein language ` +
    `model, score the protein change only and are blind to splicing. A low ` +
    `score from them is not evidence that the variant is harmless.`
  );
}
