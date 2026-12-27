/**
 * structure.js (module) — Phase 2: structural context of a substitution.
 *
 * Reports geometry measured on real coordinates, each statement carrying the
 * model's per-residue confidence. Deliberately does NOT report ΔΔG: a folding
 * stability change requires a benchmarked predictor (FoldX, Rosetta, a trained
 * ΔΔG model), none of which is bundled, so that field is refused.
 */

import { annotated, computed, unavailable } from '../core/evidence.js';
import {
  parsePDBAtoms, plddtByResidue, plddtBand, residueContacts, neighbourCount,
} from '../data/structure.js';
import { AA1_TO_3 } from '../core/seq.js';

const THREE_TO_ONE_LOCAL = {
  ALA:'A',ARG:'R',ASN:'N',ASP:'D',CYS:'C',GLN:'Q',GLU:'E',GLY:'G',HIS:'H',
  ILE:'I',LEU:'L',LYS:'K',MET:'M',PHE:'F',PRO:'P',SER:'S',THR:'T',TRP:'W',
  TYR:'Y',VAL:'V',
};

/**
 * @param {string} pdbText
 * @param {Object} change  { position, from, to }
 * @param {Object} meta    { source, isPredicted }
 */
export function analyseStructure(pdbText, change, meta = {}) {
  const out = {};
  if (!pdbText) {
    out.available = unavailable('no structure was loaded for this protein');
    return out;
  }
  const atoms = parsePDBAtoms(pdbText);
  if (!atoms.length) {
    out.available = unavailable('the structure file contained no parsable ATOM records');
    return out;
  }
  out.atomCount = computed(atoms.length, {
    source: meta.source || 'loaded structure file', method: 'count of ATOM/HETATM records',
  });

  if (!change || !change.position) {
    out.residue = unavailable('no protein-level position to inspect');
    return out;
  }
  const pos = change.position;

  // --- residue identity cross-check: catches numbering offsets silently
  //     ruining every downstream structural claim ---
  const ca = atoms.find((a) => a.resSeq === pos && a.name === 'CA');
  if (!ca) {
    out.residue = unavailable(
      `residue ${pos} is not present in the loaded structure ` +
      `(the model may cover only part of the chain)`
    );
    return out;
  }
  const structureAA = THREE_TO_ONE_LOCAL[ca.resName] ?? 'X';
  if (change.from && structureAA !== change.from) {
    out.residue = unavailable(
      `residue numbering mismatch: the variant states ` +
      `${AA1_TO_3[change.from] ?? change.from}${pos}, but residue ${pos} of the ` +
      `loaded structure is ${ca.resName}. Structural results are withheld ` +
      `because the numbering does not correspond.`,
      { detail: { structureResidue: ca.resName, expected: change.from, position: pos } }
    );
    return out;
  }
  out.residue = annotated(`${ca.resName}${pos}`, {
    source: meta.source || 'loaded structure file',
    method: 'residue identity read from the structure, cross-checked against the variant',
  });

  // --- confidence ---
  const plddt = plddtByResidue(atoms).get(pos);
  if (meta.isPredicted) {
    const band = plddtBand(plddt);
    out.confidence = band
      ? annotated({ plddt, ...band }, {
          source: meta.source || 'AlphaFold model',
          method: 'per-residue pLDDT read from the B-factor column',
          detail: { interpretation: band.note },
        })
      : unavailable('no pLDDT value for this residue');
  } else {
    out.confidence = annotated(
      { experimental: true, bFactor: plddt },
      { source: meta.source || 'experimental structure',
        method: 'B-factor of the CA atom (crystallographic, not a confidence score)' }
    );
  }

  // --- geometry ---
  const contacts = residueContacts(atoms, pos, { cutoff: 5.0 });
  if (contacts === null) {
    out.contacts = unavailable('no heavy atoms found for this residue');
  } else {
    const nonLocal = contacts.filter((c) => !c.isLocal);
    out.contacts = computed(contacts, {
      source: meta.source || 'loaded structure file',
      method:
        'residues with any heavy atom within 5.0 \u00c5 of any heavy atom of the ' +
        'target residue',
      detail: {
        cutoffAngstrom: 5.0, count: contacts.length,
        localCount: contacts.length - nonLocal.length, nonLocalCount: nonLocal.length,
      },
    });
    out.nonLocalContacts = computed(nonLocal, {
      source: meta.source || 'loaded structure file',
      method:
        'contacts more than two residues away in sequence. Neighbours at ' +
        'i\u00b11 and i\u00b12 are close because the backbone joins them \u2014 the ' +
        'contact to i+1 is the peptide bond itself \u2014 so only these say ' +
        'anything about the fold',
      detail: { cutoffAngstrom: 5.0, count: nonLocal.length },
    });
  }

  const nb = neighbourCount(atoms, pos, { radius: 10 });
  out.neighbourCount = nb === null
    ? unavailable('centroid could not be computed')
    : computed(nb, {
        units: 'residues',
        source: meta.source || 'loaded structure file',
        method: 'residues with any atom within 10 \u00c5 of the target residue centroid',
        detail: {
          note:
            'A neighbour count is a crude burial proxy. It is not ' +
            'solvent-accessible surface area and must not be read as one.',
        },
      });

  // --- explicitly refused quantities ---
  out.ddG = unavailable(
    'no folding-stability predictor is bundled. A \u0394\u0394G value requires a ' +
    'benchmarked method (FoldX, Rosetta ddg_monomer, or a trained \u0394\u0394G ' +
    'model) and cannot be obtained from coordinates alone.',
    { detail: { wouldRequire: ['FoldX', 'Rosetta', 'trained \u0394\u0394G model'] } }
  );
  out.surfaceExpression = unavailable(
    'surface expression cannot be predicted from structure. It depends on ' +
    'folding, trafficking and degradation, and no validated sequence- or ' +
    'structure-based predictor of it is bundled.'
  );

  return out;
}

/** Residues to highlight in the viewer: the variant plus its contact shell. */
export function viewerSelection(structureReport) {
  const sel = [];
  if (structureReport?.residue?.value) {
    const m = /(\d+)$/.exec(structureReport.residue.value);
    if (m) sel.push({ resSeq: Number(m[1]), role: 'variant' });
  }
  const contacts = structureReport?.contacts?.value;
  if (Array.isArray(contacts)) {
    for (const c of contacts.slice(0, 20)) sel.push({ resSeq: c.resSeq, role: 'contact' });
  }
  return sel;
}
