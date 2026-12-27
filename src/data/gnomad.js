/**
 * gnomad.js — how common the variant is in the general population.
 *
 * Public GraphQL API, no key: https://gnomad.broadinstitute.org/api
 *
 * This is the counterweight to a somatic recurrence count. A change seen
 * repeatedly in tumours but absent from hundreds of thousands of apparently
 * healthy people looks very different from one carried by 1% of them.
 *
 * Direction of evidence is asymmetric, and the application says so:
 *   - A HIGH allele frequency is strong evidence AGAINST pathogenicity.
 *   - A LOW or absent frequency is weak evidence FOR it: most possible
 *     variants are absent from gnomAD simply because they are rare.
 */

import { annotated, unavailable } from '../core/evidence.js';

export const ENDPOINT = 'https://gnomad.broadinstitute.org/api';
export const DATASET = 'gnomad_r4';

async function query(gql, variables = {}, { timeoutMs = 20000 } = {}) {
  const ctrl = new AbortController();
  const timer = setTimeout(() => ctrl.abort(), timeoutMs);
  try {
    const res = await fetch(ENDPOINT, {
      method: 'POST', signal: ctrl.signal,
      headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify({ query: gql, variables }),
    });
    clearTimeout(timer);
    if (!res.ok) throw new Error(`${res.status} ${res.statusText}`);
    const json = await res.json();
    if (json.errors?.length) throw new Error(json.errors[0].message);
    return json.data;
  } catch (e) {
    clearTimeout(timer);
    throw e;
  }
}

/** gnomAD variant id: CHROM-POS-REF-ALT, no "chr" prefix. */
export const variantId = (chrom, pos, ref, alt) =>
  `${String(chrom).replace(/^chr/i, '')}-${pos}-${ref}-${alt}`;

export async function fetchVariant(chrom, pos, ref, alt) {
  const id = variantId(chrom, pos, ref, alt);
  const data = await query(`{
    variant(variantId: "${id}", dataset: ${DATASET}) {
      variant_id rsids
      genome { ac an af }
      exome  { ac an af }
    }
  }`);
  return { id, variant: data?.variant || null };
}

export async function fetchConstraint(geneSymbol) {
  const data = await query(`{
    gene(gene_symbol: "${geneSymbol}", reference_genome: GRCh38) {
      gene_id
      gnomad_constraint { pLI oe_mis oe_mis_lower oe_mis_upper mis_z obs_mis exp_mis }
    }
  }`);
  return data?.gene?.gnomad_constraint || null;
}

/** Combine exome and genome call sets into one allele count. */
export function combined(v) {
  if (!v) return { ac: 0, an: 0, af: 0, observed: false };
  const ac = (v.exome?.ac || 0) + (v.genome?.ac || 0);
  const an = (v.exome?.an || 0) + (v.genome?.an || 0);
  return { ac, an, af: an ? ac / an : 0, observed: ac > 0 };
}

export function describeFrequency(c) {
  if (!c.observed) {
    return {
      band: 'absent',
      note:
        'not observed in gnomAD. Most possible variants are absent simply ' +
        'because they are rare, so this is weak evidence on its own \u2014 but it ' +
        'does rule out a common polymorphism.',
    };
  }
  if (c.af >= 0.01) {
    return { band: 'common', note:
      'at 1% or more of the population this is a common polymorphism, which ' +
      'is strong evidence against a highly penetrant disease role.' };
  }
  if (c.af >= 1e-4) {
    return { band: 'low frequency', note:
      'present but uncommon; too frequent for a highly penetrant dominant ' +
      'disease allele in most contexts.' };
  }
  return { band: 'rare', note:
    'seen in very few individuals; consistent with a somatic or ' +
    'severely deleterious germline change, but not evidence of either by itself.' };
}

export function variantEvidence(result) {
  if (!result) return unavailable('no gnomAD response');
  const c = combined(result.variant);
  const d = describeFrequency(c);
  return annotated(
    { ...c, band: d.band, rsids: result.variant?.rsids || [],
      exome: result.variant?.exome || null, genome: result.variant?.genome || null },
    {
      source: `gnomAD ${DATASET} (${result.id})`,
      method:
        'allele count and number over the combined exome and genome call sets',
      detail: {
        interpretation: d.note,
        asymmetry:
          'A high frequency argues strongly against pathogenicity; a low one ' +
          'argues only weakly for it.',
        populationNote:
          'gnomAD excludes individuals with severe paediatric disease but is ' +
          'not a healthy cohort, and its ancestry composition is uneven.',
      },
    }
  );
}

export function constraintEvidence(con, geneSymbol) {
  if (!con) return unavailable(`gnomAD has no constraint record for ${geneSymbol}`);
  const intolerant = typeof con.mis_z === 'number' && con.mis_z >= 3.09;
  return annotated(
    con,
    {
      source: `gnomAD ${DATASET} constraint, ${geneSymbol}`,
      method:
        'observed versus expected missense variation across the gene in the ' +
        'population; o/e below 1 means fewer missense changes are seen than ' +
        'the mutational model predicts',
      detail: {
        missenseIntolerant: intolerant,
        interpretation:
          typeof con.oe_mis === 'number'
            ? `observed/expected missense ${con.oe_mis.toFixed(2)} ` +
              `(90% CI ${con.oe_mis_lower?.toFixed(2)}\u2013${con.oe_mis_upper?.toFixed(2)}), ` +
              `Z = ${con.mis_z?.toFixed(2)}` +
              (intolerant ? ' \u2014 this gene is depleted of missense variation in the population'
                          : ' \u2014 this gene tolerates missense variation at close to the expected rate')
            : 'constraint statistics incomplete',
        scope:
          'A gene-level statistic. It says nothing about this residue in ' +
          'particular, and a constrained gene still carries tolerated positions.',
      },
    }
  );
}
