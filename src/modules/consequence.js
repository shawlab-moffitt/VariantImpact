/**
 * consequence.js — Phase 1: mutation -> transcript -> protein consequence.
 *
 * Everything here is deterministic arithmetic on a fetched reference sequence,
 * so it is emitted as Provenance.COMPUTED. Nothing in this module predicts
 * anything; it reports what the genetic code entails.
 */

import { computed, annotated, unavailable, derivedModel } from '../core/evidence.js';
import { applyGenomicVariant } from '../core/transcript.js';
import {
  translate, peptide, cdsPosToCodon, CODON_TABLE, AA1_TO_3, normalizeDNA,
} from '../core/seq.js';
import { codonRoutesTo, formatProteinChange, VariantKind } from '../core/hgvs.js';

export const Consequence = Object.freeze({
  SYNONYMOUS: 'synonymous_variant',
  MISSENSE: 'missense_variant',
  NONSENSE: 'stop_gained',
  STOP_LOST: 'stop_lost',
  START_LOST: 'start_lost',
  FRAMESHIFT: 'frameshift_variant',
  INFRAME_DEL: 'inframe_deletion',
  INFRAME_INS: 'inframe_insertion',
  SPLICE_REGION: 'splice_region_variant',
  SPLICE_DONOR: 'splice_donor_variant',
  SPLICE_ACCEPTOR: 'splice_acceptor_variant',
  INTRONIC: 'intron_variant',
  UTR5: '5_prime_UTR_variant',
  UTR3: '3_prime_UTR_variant',
  OUTSIDE: 'outside_transcript',
});

/**
 * Resolve a protein-level input (e.g. V600E) to a concrete genomic change by
 * reading the real codon. Returns the candidate routes; it does not pick one
 * silently when several exist.
 */
export function resolveProteinInput(tx, parsed) {
  const cds = tx.cdsSequence();
  if (cds === null) {
    return { ok: false, reason: 'transcript has no loaded coding sequence' };
  }
  const codonStart = (parsed.pos - 1) * 3;
  const wtCodon = cds.slice(codonStart, codonStart + 3);
  if (wtCodon.length < 3) {
    return { ok: false, reason: `protein position ${parsed.pos} is beyond the CDS` };
  }
  const wtAA = CODON_TABLE[wtCodon] ?? 'X';
  if (wtAA !== parsed.from) {
    return {
      ok: false,
      reason:
        `reference residue mismatch: input states ${AA1_TO_3[parsed.from] ?? parsed.from}` +
        `${parsed.pos}, but ${tx.id} codon ${parsed.pos} is ${wtCodon} = ` +
        `${AA1_TO_3[wtAA] ?? wtAA}. Check the transcript/isoform.`,
      wtCodon, wtAA,
    };
  }
  if (parsed.to === null) {
    return { ok: false, reason: 'frameshift input cannot be resolved to a substitution' };
  }
  const routes = codonRoutesTo(wtCodon, parsed.to, CODON_TABLE);
  if (!routes.length) {
    return {
      ok: false, wtCodon, wtAA,
      reason:
        `no single-nucleotide change converts ${wtCodon} (${AA1_TO_3[wtAA]}) to ` +
        `${AA1_TO_3[parsed.to] ?? parsed.to}; this substitution requires ` +
        `two or more nucleotide changes.`,
    };
  }
  const cdsBase = codonStart + 1;   // 1-based CDS pos of codon base 1
  const candidates = routes.map((r) => {
    const cdsPos = cdsBase + r.codonPos - 1;
    const g = tx.cdsToGenomic(cdsPos);
    // On the minus strand the genomic base is the complement of the CDS base.
    const genomicRef = tx.baseAt(g);
    return {
      ...r, cdsPos, genomicPos: g, genomicRef,
      // alt in genomic orientation
      genomicAlt: tx.strand === 1 ? r.alt : complement(r.alt),
      genomicRefFromCds: tx.strand === 1 ? r.ref : complement(r.ref),
    };
  });
  return { ok: true, wtCodon, wtAA, candidates };
}

const COMP = { A: 'T', T: 'A', G: 'C', C: 'G', N: 'N' };
const complement = (b) => COMP[b] ?? 'N';

/**
 * Full Phase-1 analysis for a concrete genomic variant.
 * @returns {Object} evidence-wrapped report
 */
export function analyseConsequence(tx, variant) {
  const out = { variant, transcript: {} };

  out.transcript.id = annotated(tx.id, { source: tx.source || 'loaded annotation' });
  out.transcript.strand = annotated(tx.strand, { source: tx.source || 'loaded annotation' });
  out.transcript.exonCount = computed(tx.exonsTx.length, {
    source: 'exon list of the loaded transcript', method: 'count of exons',
  });
  out.transcript.cdnaLength = computed(tx.cdnaLength, {
    units: 'nt', source: 'sum of exon lengths', method: 'Σ(exon end − exon start + 1)',
  });

  const loc = tx.locate(variant.pos);
  out.location = computed(loc, {
    source: 'exon coordinates of the loaded transcript',
    method: 'interval lookup of the variant position against the exon model',
  });

  // ---- reference check ----
  const observedRef = variant.ref
    ? tx.genomicSlice(variant.pos, variant.pos + variant.ref.length - 1)
    : null;
  if (variant.ref && observedRef !== normalizeDNA(variant.ref)) {
    out.error = unavailable(
      `reference mismatch at ${tx.chrom}:${variant.pos} — input REF=${variant.ref}, ` +
      `loaded reference has ${observedRef ?? 'no coverage'}`,
      { detail: { observedRef } }
    );
    return out;
  }

  // ---- mutant transcript ----
  let mutTx;
  try { mutTx = applyGenomicVariant(tx, variant); }
  catch (e) { out.error = unavailable(e.message); return out; }

  const wtP = tx.proteinSequence();
  const mutP = mutTx.proteinSequence();
  if (!wtP || !mutP) {
    out.error = unavailable('coding sequence could not be reconstructed from the loaded locus');
    return out;
  }

  out.protein = {
    wild: computed(peptide(wtP.protein), {
      source: 'translation of the reconstructed CDS',
      method: 'NCBI translation table 1',
    }),
    mutant: computed(peptide(mutP.protein), {
      source: 'translation of the reconstructed mutant CDS',
      method: 'NCBI translation table 1',
    }),
    wildLength: computed(peptide(wtP.protein).length, { units: 'aa', source: 'translation' }),
    mutantLength: computed(peptide(mutP.protein).length, { units: 'aa', source: 'translation' }),
  };

  // ---- classification ----
  const cls = classify(tx, mutTx, variant, loc, wtP, mutP);
  out.consequence = computed(cls.terms, {
    source: 'genetic code and the loaded exon model',
    method: cls.method,
    detail: cls.detail,
  });

  if (cls.proteinChange) {
    out.proteinChange = computed(cls.proteinChange.hgvs, {
      source: 'translation of wild-type and mutant codons',
      method: `codon ${cls.proteinChange.wtCodon} \u2192 ${cls.proteinChange.mutCodon}`,
      detail: cls.proteinChange,
    });
  }

  // ---- truncation accounting, relevant to NMD reasoning ----
  if (cls.terms.includes(Consequence.FRAMESHIFT) || cls.terms.includes(Consequence.NONSENSE)) {
    const newStop = peptide(mutP.protein).length + 1;
    const lastJunctionCdna = lastExonJunctionCdna(mutTx);
    const stopCdna = mutTx.cdsStartCdna + newStop * 3 - 1;
    const distance = lastJunctionCdna === null ? null : lastJunctionCdna - stopCdna;
    out.truncation = {
      newStopResidue: computed(newStop, {
        source: 'position of the first mutant stop codon', method: 'translation',
      }),
      residuesLost: computed(peptide(wtP.protein).length - peptide(mutP.protein).length, {
        units: 'aa', source: 'length difference of the two translations',
      }),
      distanceToLastJunction: distance === null
        ? unavailable('single-exon transcript: no exon–exon junction downstream')
        : computed(distance, {
            units: 'nt',
            source: 'mutant exon model',
            method: 'cDNA distance from the premature stop to the last exon–exon junction',
          }),
      // Deliberately not asserting NMD status: the 50-nt rule is a heuristic,
      // and escape depends on transcript-specific factors we cannot verify.
      nmdNote: distance === null || distance < 50
        ? computed('premature stop lies within 50 nt of the final junction or in the last exon; ' +
                   'transcripts of this configuration frequently escape NMD', {
            source: 'positional arithmetic only',
            method: 'reports geometry; does not assert an NMD outcome',
          })
        : computed('premature stop lies more than 50 nt upstream of the final junction', {
            source: 'positional arithmetic only',
            method: 'reports geometry; does not assert an NMD outcome',
          }),
      nmdPrediction: predictNmd({ mutTx, newStop, stopCdna, distance }),
    };
  }

  out.mutantTranscript = mutTx;
  return out;
}

/**
 * Rule-based NMD prediction.
 *
 * The rules and their numbers are Lindeboom, Supek & Lehner 2016 (Nat Genet
 * 48:1112-1118, doi:10.1038/ng.3664), which fitted them to 9,769 tumours
 * with matched exome and transcriptome. The percentages below are theirs,
 * quoted so the reader can see how far from certain each rule is.
 *
 * This returns a prediction, not a fact. NMD efficiency is continuous and
 * these rules explain roughly three quarters of its non-random variance, so
 * a verdict of "triggered" means the geometry is the kind that is usually
 * degraded, not that this transcript is. The provenance tag says
 * derived-model for exactly that reason.
 *
 * One of the paper's rules is deliberately not implemented: NMD is also less
 * efficient for PTCs very far from the normal stop codon, but the effect is
 * defined against the distribution across a cohort (their top 20%), and we
 * have no cohort here. Encoding a threshold for it would be inventing one.
 */
function predictNmd({ mutTx, newStop, stopCdna, distance }) {
  const rules = [];
  let verdict;

  // 1. The EJC rule. A PTC at least 50 nt upstream of the last junction
  //    leaves an EJC in place after the pioneer round; inside the last exon
  //    there is none to leave.
  if (distance === null) {
    rules.push('single-exon transcript: no downstream exon junction complex, so the ' +
               'canonical trigger is absent');
    verdict = 'escape';
  } else if (distance < 50) {
    rules.push(`premature stop is ${distance} nt from the final exon-exon junction, ` +
               'inside the last 50 nt where no EJC remains downstream');
    verdict = 'escape';
  } else {
    rules.push(`premature stop is ${distance} nt upstream of the final exon-exon ` +
               'junction, leaving a downstream EJC (the canonical trigger)');
    verdict = 'triggered';
  }

  // 2. Start-codon proximity. 35% vs 93% NMD efficiency within 200 nt of the
  //    start codon vs beyond it; the first 100 coding nt are rarely targeted.
  const codingNt = (newStop - 1) * 3;
  if (verdict === 'triggered' && codingNt <= 100) {
    rules.push(`but it is only ${codingNt} coding nt from the start codon, and PTCs in ` +
               'the first 100 coding nt are rarely degraded (translation can reinitiate ' +
               'downstream)');
    verdict = 'escape';
  } else if (verdict === 'triggered' && codingNt <= 200) {
    rules.push(`but it is ${codingNt} coding nt from the start codon: within 200 nt the ` +
               'reported efficiency falls to 35%, against 93% beyond it');
    verdict = 'uncertain';
  }

  // 3. Long exons. 61% vs 98% efficiency for PTCs in exons over 400 nt.
  const ex = mutTx.structure().find(
    (e) => e.cdnaStart != null && stopCdna >= e.cdnaStart && stopCdna <= e.cdnaEnd);
  const exLen = ex ? ex.cdnaEnd - ex.cdnaStart + 1 : null;
  if (verdict === 'triggered' && exLen !== null && exLen > 400) {
    rules.push(`but it lies in a ${exLen} nt exon, and efficiency falls to 61% in exons ` +
               'over 400 nt, against 98% in shorter ones');
    verdict = 'uncertain';
  }

  const summary = {
    triggered: 'the geometry is the kind usually degraded',
    escape: 'the geometry is the kind usually spared',
    uncertain: 'the rules disagree; efficiency is reported as intermediate',
  }[verdict];

  return derivedModel(verdict, {
    source: 'Lindeboom, Supek & Lehner 2016, Nat Genet 48:1112-1118 ' +
            '(doi:10.1038/ng.3664), fitted to 9,769 tumours',
    method: 'rule set applied to transcript geometry: EJC position, distance from the ' +
            'start codon, and exon length. No sequence or expression data is used.',
    detail: {
      rules,
      distanceToLastJunction: distance,
      codingNtFromStart: codingNt,
      exonLength: exLen,
      notApplied: 'distance from the PTC to the normal stop codon also attenuates NMD, ' +
                  'but the published effect is defined against a cohort distribution ' +
                  'rather than a fixed threshold, so it is not applied here.',
      // Evidence keeps free text under detail; a top-level caveat would be
      // dropped by make() and vanish from the report without a word.
      caveat: `A prediction from geometry alone: ${summary}. The published rules explain ` +
              'about three quarters of the non-random variance in NMD efficiency, so ' +
              'this does not establish what happens to this transcript.',
    },
  });
}

function lastExonJunctionCdna(tx) {
  if (tx.exonsTx.length < 2) return null;
  const st = tx.structure();
  return st[st.length - 2].cdnaEnd;    // end of the penultimate exon
}

function classify(tx, mutTx, variant, loc, wtP, mutP) {
  const terms = [];
  const detail = {};
  const refLen = (variant.ref || '').length;
  const altLen = (variant.alt || '').length;
  const delta = altLen - refLen;

  // Splice-site proximity, using the exon model only.
  if (loc.region === 'intron') {
    const off = loc.intronOffset;
    if (off !== null) {
      detail.intronOffset = off;
      if (off >= 1 && off <= 2) terms.push(Consequence.SPLICE_DONOR);
      else if (off <= -1 && off >= -2) terms.push(Consequence.SPLICE_ACCEPTOR);
      else if (Math.abs(off) <= 8) terms.push(Consequence.SPLICE_REGION);
      else terms.push(Consequence.INTRONIC);
    }
    return { terms, detail, method: 'intronic offset relative to the flanking exon boundaries' };
  }
  if (loc.region === 'outside') {
    return { terms: [Consequence.OUTSIDE], detail, method: 'position lies outside every exon' };
  }
  if (loc.region === 'UTR') {
    const cdna = tx.genomicToCdna(variant.pos).cdna;
    terms.push(cdna < tx.cdsStartCdna ? Consequence.UTR5 : Consequence.UTR3);
    return { terms, detail, method: 'exonic position outside the CDS bounds' };
  }

  // Coding.
  if (delta !== 0) {
    if (delta % 3 !== 0) terms.push(Consequence.FRAMESHIFT);
    else terms.push(delta > 0 ? Consequence.INFRAME_INS : Consequence.INFRAME_DEL);
  }

  const wtPep = peptide(wtP.protein), mutPep = peptide(mutP.protein);
  const cdsPos = loc.cdsPos;
  const { proteinPos } = cdsPosToCodon(cdsPos);
  const codonStart = (proteinPos - 1) * 3;
  const wtCodon = tx.cdsSequence().slice(codonStart, codonStart + 3);
  const mutCodon = mutTx.cdsSequence().slice(codonStart, codonStart + 3);
  const wtAA = CODON_TABLE[wtCodon] ?? 'X';
  const mutAA = CODON_TABLE[mutCodon] ?? 'X';
  detail.wtCodon = wtCodon; detail.mutCodon = mutCodon;

  let proteinChange = null;
  if (delta === 0) {
    if (proteinPos === 1 && mutAA !== 'M') terms.push(Consequence.START_LOST);
    else if (wtAA === '*' && mutAA !== '*') terms.push(Consequence.STOP_LOST);
    else if (mutAA === '*' && wtAA !== '*') terms.push(Consequence.NONSENSE);
    else if (wtAA === mutAA) terms.push(Consequence.SYNONYMOUS);
    else terms.push(Consequence.MISSENSE);
    proteinChange = {
      hgvs: formatProteinChange(wtAA, proteinPos, mutAA),
      position: proteinPos, from: wtAA, to: mutAA, wtCodon, mutCodon,
    };
  } else {
    proteinChange = {
      hgvs: `p.${AA1_TO_3[wtAA] ?? wtAA}${proteinPos}${delta % 3 !== 0 ? 'fs' : 'delins'}`,
      position: proteinPos, from: wtAA, to: mutAA, wtCodon, mutCodon,
    };
  }

  // Exonic variants near a boundary also affect splicing.
  if (loc.distToDonor !== null && loc.distToDonor <= 2) terms.push(Consequence.SPLICE_REGION);
  if (loc.distToAcceptor !== null && loc.distToAcceptor <= 2) terms.push(Consequence.SPLICE_REGION);

  return {
    terms: [...new Set(terms)], detail, proteinChange,
    method: 'comparison of wild-type and mutant codon translations',
  };
}
