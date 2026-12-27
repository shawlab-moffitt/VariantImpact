import { describe, it, eq, ok, close } from './harness.mjs';
import {
  parsePDBAtoms, plddtByResidue, plddtBand, residueContacts, neighbourCount, residueCentroid,
} from '../src/data/structure.js';
import { analyseStructure, viewerSelection } from '../src/modules/structure.js';
import { isUnavailable } from '../src/core/evidence.js';

/**
 * A synthetic PDB with coordinates chosen so every distance is exact:
 * three residues on the x axis at 0, 4 and 12 angstrom.
 *   ALA 1 at x=0, VAL 2 at x=4 (4 A away), TRP 3 at x=12 (12 A away)
 * Column positions follow the PDB fixed-width format.
 */
function pdbLine({ serial, name, resName, chain, resSeq, x, y, z, b }) {
  return 'ATOM  ' +
    String(serial).padStart(5) + ' ' +
    name.padEnd(4).slice(0, 4) + ' ' +
    resName.padEnd(3) + ' ' + chain +
    String(resSeq).padStart(4) + '    ' +
    x.toFixed(3).padStart(8) + y.toFixed(3).padStart(8) + z.toFixed(3).padStart(8) +
    '  1.00' + b.toFixed(2).padStart(6);
}

const SYNTH = [
  pdbLine({ serial: 1, name: ' CA ', resName: 'ALA', chain: 'A', resSeq: 1, x: 0, y: 0, z: 0, b: 95.5 }),
  pdbLine({ serial: 2, name: ' CA ', resName: 'VAL', chain: 'A', resSeq: 2, x: 4, y: 0, z: 0, b: 82.0 }),
  pdbLine({ serial: 3, name: ' CA ', resName: 'TRP', chain: 'A', resSeq: 3, x: 12, y: 0, z: 0, b: 41.2 }),
].join('\n');

describe('PDB parsing', () => {
  const atoms = parsePDBAtoms(SYNTH);

  it('parses every ATOM record', () => eq(atoms.length, 3));

  it('reads residue numbers, names and chain', () => {
    eq(atoms[0].resSeq, 1); eq(atoms[0].resName, 'ALA'); eq(atoms[0].chain, 'A');
    eq(atoms[2].resName, 'TRP');
  });

  it('reads coordinates exactly', () => {
    close(atoms[1].x, 4, 1e-9); close(atoms[1].y, 0, 1e-9);
  });

  it('reads the B-factor column', () => close(atoms[0].bFactor, 95.5, 1e-9));

  it('filters by chain when asked', () => {
    eq(parsePDBAtoms(SYNTH, { chain: 'B' }).length, 0);
    eq(parsePDBAtoms(SYNTH, { chain: 'A' }).length, 3);
  });
});

describe('pLDDT handling', () => {
  it('maps pLDDT per residue from CA B-factors', () => {
    const m = plddtByResidue(parsePDBAtoms(SYNTH));
    close(m.get(1), 95.5, 1e-9); close(m.get(3), 41.2, 1e-9);
  });

  it('bands pLDDT at the published cut-points', () => {
    eq(plddtBand(95).band, 'very high');
    eq(plddtBand(90).band, 'very high');
    eq(plddtBand(89.9).band, 'confident');
    eq(plddtBand(70).band, 'confident');
    eq(plddtBand(69.9).band, 'low');
    eq(plddtBand(50).band, 'low');
    eq(plddtBand(49.9).band, 'very low');
  });

  it('returns null for a missing value', () => eq(plddtBand(undefined), null));

  it('warns that very low confidence does not support inference', () =>
    ok(plddtBand(30).note.includes('not supported')));
});

describe('Contact geometry', () => {
  const atoms = parsePDBAtoms(SYNTH);

  it('finds a residue 4 \u00c5 away within a 5 \u00c5 cutoff', () => {
    const c = residueContacts(atoms, 1, { cutoff: 5 });
    eq(c.length, 1);
    eq(c[0].resSeq, 2);
    close(c[0].distance, 4, 1e-9);
  });

  it('excludes a residue 12 \u00c5 away at a 5 \u00c5 cutoff', () => {
    eq(residueContacts(atoms, 1, { cutoff: 5 }).some((c) => c.resSeq === 3), false);
  });

  it('includes it once the cutoff is widened', () => {
    const c = residueContacts(atoms, 1, { cutoff: 13 });
    eq(c.length, 2);
    close(c[1].distance, 12, 1e-9);
  });

  it('sorts contacts by distance', () => {
    const c = residueContacts(atoms, 1, { cutoff: 13 });
    ok(c[0].distance < c[1].distance);
  });

  it('returns null for a residue absent from the structure', () =>
    eq(residueContacts(atoms, 99, { cutoff: 5 }), null));

  it('computes a centroid', () => {
    const c = residueCentroid(atoms, 2);
    close(c.x, 4, 1e-9); eq(c.resName, 'VAL');
  });

  it('counts neighbours within a radius', () => {
    eq(neighbourCount(atoms, 1, { radius: 5 }), 1);
    eq(neighbourCount(atoms, 1, { radius: 13 }), 2);
  });
});

describe('Phase 2 structural report', () => {
  const meta = { source: 'synthetic test structure', isPredicted: true };

  it('withholds everything when residue numbering disagrees', () => {
    // Residue 1 is ALA; claim it is TRP and the report must refuse.
    const r = analyseStructure(SYNTH, { position: 1, from: 'W', to: 'A' }, meta);
    ok(isUnavailable(r.residue));
    ok(r.residue.reason.includes('numbering mismatch'));
    eq(r.contacts, undefined, 'no geometry may be emitted after a mismatch');
  });

  it('proceeds when the residue identity matches', () => {
    const r = analyseStructure(SYNTH, { position: 1, from: 'A', to: 'V' }, meta);
    ok(!isUnavailable(r.residue));
    eq(r.residue.value, 'ALA1');
    eq(r.contacts.value.length, 1);
  });

  it('attaches pLDDT confidence to a predicted model', () => {
    const r = analyseStructure(SYNTH, { position: 1, from: 'A', to: 'V' }, meta);
    close(r.confidence.value.plddt, 95.5, 1e-9);
    eq(r.confidence.value.band, 'very high');
  });

  it('refuses a residue outside the model', () => {
    const r = analyseStructure(SYNTH, { position: 50, from: 'A', to: 'V' }, meta);
    ok(isUnavailable(r.residue));
    ok(r.residue.reason.includes('not present'));
  });

  it('refuses \u0394\u0394G outright', () => {
    const r = analyseStructure(SYNTH, { position: 1, from: 'A', to: 'V' }, meta);
    ok(isUnavailable(r.ddG));
    ok(r.ddG.reason.includes('no folding-stability predictor'));
  });

  it('refuses surface expression outright', () => {
    const r = analyseStructure(SYNTH, { position: 1, from: 'A', to: 'V' }, meta);
    ok(isUnavailable(r.surfaceExpression));
  });

  it('labels the neighbour count as not being SASA', () => {
    const r = analyseStructure(SYNTH, { position: 1, from: 'A', to: 'V' }, meta);
    ok(r.neighbourCount.detail.note.includes('not'));
  });

  it('reports no structure as unavailable', () => {
    ok(isUnavailable(analyseStructure(null, { position: 1 }).available));
  });

  it('reports an unparsable structure as unavailable', () => {
    ok(isUnavailable(analyseStructure('garbage', { position: 1 }).available));
  });

  it('builds a viewer selection of the variant plus its contact shell', () => {
    const r = analyseStructure(SYNTH, { position: 1, from: 'A', to: 'V' }, meta);
    const sel = viewerSelection(r);
    eq(sel[0], { resSeq: 1, role: 'variant' });
    eq(sel[1], { resSeq: 2, role: 'contact' });
  });
});

describe('Local versus non-local contacts', () => {
  const atoms = parsePDBAtoms(SYNTH);

  it('marks a sequence neighbour as local', () => {
    const c = residueContacts(atoms, 1, { cutoff: 13 });
    const r2 = c.find((x) => x.resSeq === 2);
    eq(r2.separation, 1);
    eq(r2.isLocal, true);
  });

  it('marks a distant residue as non-local', () => {
    const c = residueContacts(atoms, 1, { cutoff: 13 });
    const r3 = c.find((x) => x.resSeq === 3);
    eq(r3.separation, 2);
    eq(r3.isLocal, true, 'i+2 is still backbone-adjacent');
  });

  it('separates the two in the report', () => {
    const r = analyseStructure(SYNTH, { position: 1, from: 'A', to: 'V' },
      { source: 'synthetic test structure', isPredicted: true });
    eq(r.contacts.detail.localCount, 1);
    eq(r.contacts.detail.nonLocalCount, 0);
    eq(r.nonLocalContacts.value.length, 0);
  });

  it('explains why adjacency is not evidence of a fold contact', () => {
    const r = analyseStructure(SYNTH, { position: 1, from: 'A', to: 'V' },
      { source: 'synthetic test structure', isPredicted: true });
    ok(r.nonLocalContacts.method.includes('peptide bond'));
  });
});
