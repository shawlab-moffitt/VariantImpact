/**
 * structure.js — experimental and predicted structures.
 *
 * AlphaFold DB: https://alphafold.ebi.ac.uk/api/prediction/{accession}
 * Public and CORS-enabled. Experimental entries are chosen in rcsb.js; the
 * parser and geometry below serve both.
 *
 * AlphaFold models carry a per-residue pLDDT confidence. That number is
 * reported with every structural statement, because a contact computed from a
 * low-confidence region is not evidence of anything.
 */

import { getURL, FetchError } from './http.js';

export const ALPHAFOLD_API = 'https://alphafold.ebi.ac.uk/api/prediction';

export async function fetchAlphaFoldMeta(accession) {
  const url = `${ALPHAFOLD_API}/${encodeURIComponent(accession)}`;
  const { data } = await getURL(url);
  if (!Array.isArray(data) || !data.length) {
    throw new FetchError(`AlphaFold has no model for ${accession}`, { url });
  }
  const m = data[0];
  return {
    accession,
    entryId: m.entryId,
    cifUrl: m.cifUrl, pdbUrl: m.pdbUrl, paeUrl: m.paeImageUrl,
    version: m.latestVersion,
    modelCreatedDate: m.modelCreatedDate,
    uniprotStart: m.uniprotStart, uniprotEnd: m.uniprotEnd,
    source: `AlphaFold DB ${m.entryId} v${m.latestVersion}`,
  };
}

export async function fetchStructureText(url) {
  const { data } = await getURL(url, { as: 'text' });
  if (!data || data.length < 100) throw new FetchError(`structure file looks empty: ${url}`, { url });
  return data;
}

/**
 * Minimal PDB-format parser: CA/all-atom coordinates plus B-factor, which for
 * AlphaFold models holds pLDDT.
 */
export function parsePDBAtoms(pdbText, { chain = null } = {}) {
  const atoms = [];
  for (const line of pdbText.split('\n')) {
    if (!line.startsWith('ATOM') && !line.startsWith('HETATM')) continue;
    const ch = line.slice(21, 22).trim();
    if (chain && ch !== chain) continue;
    const resSeq = parseInt(line.slice(22, 26).trim(), 10);
    if (!Number.isFinite(resSeq)) continue;
    atoms.push({
      record: line.slice(0, 6).trim(),
      serial: parseInt(line.slice(6, 11).trim(), 10),
      name: line.slice(12, 16).trim(),
      resName: line.slice(17, 20).trim(),
      chain: ch,
      resSeq,
      x: parseFloat(line.slice(30, 38)),
      y: parseFloat(line.slice(38, 46)),
      z: parseFloat(line.slice(46, 54)),
      bFactor: parseFloat(line.slice(60, 66)),
      element: line.slice(76, 78).trim() || null,
    });
  }
  return atoms;
}

/** Per-residue pLDDT from an AlphaFold PDB (B-factor of the CA atom). */
export function plddtByResidue(atoms) {
  const out = new Map();
  for (const a of atoms) {
    if (a.name === 'CA') out.set(a.resSeq, a.bFactor);
  }
  return out;
}

/** Below this pLDDT the coordinates do not support measuring anything. */
export const MIN_PLDDT_FOR_GEOMETRY = 50;

export function plddtBand(v) {
  if (v === null || v === undefined || !Number.isFinite(v)) return null;
  if (v >= 90) return { band: 'very high', note: 'backbone and side-chain placement generally reliable' };
  if (v >= 70) return { band: 'confident', note: 'backbone generally reliable; side chains less so' };
  if (v >= 50) return { band: 'low', note: 'treat with caution; often flexible or poorly packed' };
  return { band: 'very low', note: 'frequently disordered; structural inferences are not supported' };
}

/**
 * Residues with any heavy atom within `cutoff` Å of any heavy atom of the
 * target residue. Pure geometry on the loaded coordinates.
 */
export function residueContacts(atoms, targetResSeq, { cutoff = 5.0 } = {}) {
  const target = atoms.filter((a) => a.resSeq === targetResSeq && a.element !== 'H');
  if (!target.length) return null;
  const c2 = cutoff * cutoff;
  const best = new Map();
  for (const a of atoms) {
    if (a.resSeq === targetResSeq || a.element === 'H') continue;
    for (const t of target) {
      const dx = a.x - t.x, dy = a.y - t.y, dz = a.z - t.z;
      const d2 = dx * dx + dy * dy + dz * dz;
      if (d2 <= c2) {
        const prev = best.get(a.resSeq);
        const d = Math.sqrt(d2);
        if (!prev || d < prev.distance) {
          const separation = Math.abs(a.resSeq - targetResSeq);
          best.set(a.resSeq, {
            resSeq: a.resSeq, resName: a.resName, chain: a.chain,
            distance: d, atomPair: [t.name, a.name],
            separation,
            // Residues within two positions in sequence are close because the
            // backbone joins them: the 1.33 A "contact" to residue i+1 is the
            // peptide bond. Only non-local contacts say anything about fold.
            isLocal: separation <= 2,
          });
        }
      }
    }
  }
  return [...best.values()].sort((a, b) => a.distance - b.distance);
}

/** Centroid distance between two residues, for a quick burial proxy. */
export function residueCentroid(atoms, resSeq) {
  const r = atoms.filter((a) => a.resSeq === resSeq);
  if (!r.length) return null;
  const n = r.length;
  return {
    x: r.reduce((s, a) => s + a.x, 0) / n,
    y: r.reduce((s, a) => s + a.y, 0) / n,
    z: r.reduce((s, a) => s + a.z, 0) / n,
    resName: r[0].resName,
  };
}

/**
 * Crude burial proxy: number of residues whose centroid lies within 10 Å.
 * Reported as a neighbour count, NOT as solvent-accessible surface area,
 * which would require a proper SASA implementation.
 */
export function neighbourCount(atoms, resSeq, { radius = 10 } = {}) {
  const c = residueCentroid(atoms, resSeq);
  if (!c) return null;
  const seen = new Set();
  let n = 0;
  const r2 = radius * radius;
  for (const a of atoms) {
    if (a.resSeq === resSeq || seen.has(a.resSeq)) continue;
    const dx = a.x - c.x, dy = a.y - c.y, dz = a.z - c.z;
    if (dx * dx + dy * dy + dz * dz <= r2) { seen.add(a.resSeq); n++; }
  }
  return n;
}
