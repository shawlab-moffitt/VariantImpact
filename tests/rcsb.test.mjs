import { describe, it, itAsync, eq, ok, close } from './harness.mjs';
import {
  parseChainRanges, parseResolution, coveringEntries, residueInEntry, dbrefSegments,
  chainInUniProtNumbering, chooseExperimental, rankUsable, MAX_RESOLUTION,
} from '../src/data/rcsb.js';
import { parsePDBAtoms, residueContacts } from '../src/data/structure.js';
import {
  analyseStructure, structureChoice, variantStructures, viewerSelection,
} from '../src/modules/structure.js';
import { isUnavailable } from '../src/core/evidence.js';

/* A synthetic 12-residue protein. Author numbering in the file runs 101-112. */
const SEQ = 'MKTAYVAKQRSG';
const THREE = { A: 'ALA', E: 'GLU', G: 'GLY', K: 'LYS', M: 'MET', Q: 'GLN', R: 'ARG', S: 'SER', T: 'THR', V: 'VAL', Y: 'TYR' };
const atom = (serial, name, res, chain, n, x, { alt = ' ', occ = 1, el = 'C', rec = 'ATOM  ', icode = ' ', y = 0 } = {}) =>
  rec + String(serial).padStart(5) + ' ' + name.padEnd(4) + alt + res + ' ' + chain +
  String(n).padStart(4) + icode + '   ' + x.toFixed(3).padStart(8) + y.toFixed(3).padStart(8) + '   0.000' +
  occ.toFixed(2).padStart(6) + ' 20.00          ' + el.padStart(2);
const dbref = (chain, a, b, acc, ua, ub) =>
  `DBREF  9XYZ ${chain} ${String(a).padStart(4)}  ${String(b).padStart(4)}  UNP    ${acc.padEnd(8)} ` +
  `${'TEST_HUMAN'.padEnd(12)} ${String(ua).padStart(5)}  ${String(ub).padStart(5)} `;
const chainAtoms = (chain, seq = SEQ, { skip = [], from = 101 } = {}) =>
  [...seq].flatMap((aa, i) => skip.includes(i + 1) ? [] :
    [atom(i + 1, ' CA', THREE[aa], chain, from + i, i * 3.8)]);
const file = (seq, opts) => [dbref('A', 101, 112, 'P00001', 1, 12), ...chainAtoms('A', seq, opts)].join('\n');
const CTX = { chain: 'A', accession: 'P00001', sequence: SEQ, position: 6 };

const indexEntry = (id, aa, { observed = true, chain = 'A' } = {}) => ({
  rcsb_id: id,
  polymer_entities: [{
    // two-residue expression tag, so entity numbering differs from UniProt
    entity_poly: { pdbx_seq_one_letter_code_can: 'GS' + SEQ.slice(0, 5) + aa + SEQ.slice(6) },
    rcsb_polymer_entity_align: [{ reference_database_accession: 'P00001',
      aligned_regions: [{ entity_beg_seq_id: 3, ref_beg_seq_id: 1, length: 12 }] }],
    polymer_entity_instances: [{
      rcsb_polymer_entity_instance_container_identifiers: { auth_asym_id: chain },
      rcsb_polymer_instance_feature: observed ? null
        : [{ type: 'UNOBSERVED_RESIDUE_XYZ', feature_positions: [{ beg_seq_id: 7, end_seq_id: 9 }] }],
    }],
  }],
});
const ref = (id, resolution, chains = 'A=1-12') => ({ id, method: 'X-ray', resolution, chains });

/** Serve an index and files from memory; anything else fails the test. */
const withRCSB = async (index, files, fn) => {
  const saved = globalThis.fetch, asked = [];
  globalThis.fetch = async (url) => {
    asked.push(String(url));
    const reply = (body, status = 200) => ({ ok: status < 400, status, statusText: '', headers: new Map(),
      text: async () => body });
    if (String(url).includes('/graphql')) {
      return reply(JSON.stringify(index ? { data: { entries: index } } : { errors: [] }));
    }
    const id = /download\/(\w+)\.pdb/.exec(url)?.[1];
    return files[id] ? reply(files[id]) : reply('', 404);
  };
  try { return { out: await fn(), asked }; } finally { globalThis.fetch = saved; }
};
const choose = (pdbRefs) => chooseExperimental({ pdbRefs, accession: 'P00001', sequence: SEQ,
  change: { position: 6, from: 'V', to: 'E' } });

describe('Reading UniProt PDB cross-references', () => {
  it('parses shared and separate chain ranges', () => eq(parseChainRanges('A/B=448-723, C=1-20'), [
    { chains: ['A', 'B'], start: 448, end: 723 }, { chains: ['C'], start: 1, end: 20 }]));
  it('reads resolution, and treats a dash as none', () => {
    close(parseResolution('1.90 A'), 1.9, 1e-9); eq(parseResolution('-'), null);
  });
  it('keeps covering entries, best resolution first, unresolved methods last', () => {
    const got = coveringEntries([ref('NMR1', '-'), ref('LOW1', '3.10 A'), ref('BEST', '1.50 A'),
      ref('ELSE', '1.00 A', 'A=7-12'), ref('BLUR', `${MAX_RESOLUTION + 1} A`)], 6);
    eq(got.map((x) => x.id), ['BEST', 'LOW1', 'NMR1']);
  });
});

describe('Reading the RCSB index', () => {
  it('maps through an expression tag to the right residue', () =>
    eq(residueInEntry(indexEntry('A', 'V'), 'P00001', 6, SEQ),
      [{ chain: 'A', aa: 'V', observed: true, gaps: 0, substitutions: 0 }]));
  it('counts substitutions and unresolved neighbours', () => {
    const r = residueInEntry(indexEntry('A', 'E', { observed: false }), 'P00001', 6, SEQ)[0];
    eq([r.substitutions, r.gaps], [1, 2]);
  });
  it('sees an engineered or disease residue', () =>
    eq(residueInEntry(indexEntry('A', 'E'), 'P00001', 6)[0].aa, 'E'));
  it('sees that a residue was not resolved', () =>
    eq(residueInEntry(indexEntry('A', 'V', { observed: false }), 'P00001', 6)[0].observed, false));
  it('ignores other proteins in the entry', () =>
    eq(residueInEntry(indexEntry('A', 'V'), 'Q99999', 6), []));
  it('survives a missing entry', () => eq(residueInEntry(undefined, 'P00001', 6), []));
});

describe('Renumbering a chain to UniProt', () => {
  it('reads the offset from DBREF', () =>
    eq(dbrefSegments(file(SEQ), 'A', 'P00001'), [{ start: 101, end: 112, offset: -100 }]));
  it('reads two-line DBREF records for long accessions', () => {
    const l1 = 'DBREF1 9XYZ A  101   112  UNP                  A0A000TEST';
    const l2 = 'DBREF2 9XYZ A     ' + 'A0A0000001'.padEnd(27) + '         1' + '  ' + '        12';
    eq(dbrefSegments([l1, l2].join('\n'), 'A', 'A0A0000001'), [{ start: 101, end: 112, offset: -100 }]);
  });
  it('puts UniProt numbers in the output', () => {
    const r = chainInUniProtNumbering(file(SEQ), CTX);
    const v = parsePDBAtoms(r.pdbText).find((a) => a.resSeq === 6);
    eq(v.resName, 'VAL'); eq(r.hasTarget, true); eq(r.differences, []);
  });
  it('drops partner chains, waters, hydrogens, tags and later models', () => {
    const text = [dbref('A', 101, 112, 'P00001', 1, 12),
      atom(1, ' CA', 'GLY', 'A', 99, -9), ...chainAtoms('A'),
      atom(50, ' H', 'VAL', 'A', 106, 19, { el: 'H' }), ...chainAtoms('B'),
      atom(90, ' O', 'HOH', 'A', 106, 19, { rec: 'HETATM', el: 'O' }),
      'ENDMDL', ...chainAtoms('A')].join('\n');
    eq(parsePDBAtoms(chainInUniProtNumbering(text, CTX).pdbText).length, 12);
  });
  it('keeps the better-occupied alternate position', () => {
    const text = file(SEQ, { skip: [6] }) + '\n' +
      atom(60, ' CA', 'VAL', 'A', 106, 1, { alt: 'A', occ: 0.3 }) + '\n' +
      atom(61, ' CA', 'VAL', 'A', 106, 2, { alt: 'B', occ: 0.7 });
    const at = parsePDBAtoms(chainInUniProtNumbering(text, CTX).pdbText).filter((a) => a.resSeq === 6);
    eq(at.length, 1); close(at[0].x, 2, 1e-9);
  });
  it('reports engineered differences', () => {
    const r = chainInUniProtNumbering(file('MKTAYVAKQRSA'), CTX);
    eq(r.differences, [{ position: 12, from: 'G', to: 'A' }]);
  });
  it('names unresolved neighbours', () =>
    eq(chainInUniProtNumbering(file(SEQ, { skip: [7, 8] }), CTX).missingNearby, [7, 8]));
  it('corrects a file deposited before UniProt renumbered the protein', () => {
    const r = chainInUniProtNumbering(file(SEQ, { from: 101 }).replace('    1     12 ', '   21     32 '), CTX);
    eq(r.shift, -20); eq(r.differences, []); eq(r.hasTarget, true); eq(r.missingNearby, []);
    eq(chainInUniProtNumbering(file(SEQ), CTX).shift, 0);
  });
  it('refuses numbering that does not reproduce UniProt', () => {
    let msg = '';
    try { chainInUniProtNumbering(file('GGGGGVGGGGGG'), CTX); } catch (e) { msg = e.message; }
    ok(msg.includes('does not reproduce'));
  });
  it('refuses a chain with no DBREF for this protein', () => {
    let msg = '';
    try { chainInUniProtNumbering(file(SEQ), { ...CTX, accession: 'Q99999' }); } catch (e) { msg = e.message; }
    ok(msg.includes('no DBREF'));
  });
});

describe('Ranking usable entries', () => {
  const e = (id, resolution, gaps, substitutions) => ({ id, resolution, gaps, substitutions });
  const order = (...x) => rankUsable(x).map((y) => y.id);
  it('prefers a wild-type construct to a slightly sharper mutant', () =>
    eq(order(e('MUT', 1.2, 0, 1), e('WT', 1.6, 0, 0)), ['WT', 'MUT']));
  it('puts a complete neighbourhood before fewer substitutions', () =>
    eq(order(e('GAP', 1.5, 3, 0), e('FULL', 2.0, 0, 9)), ['FULL', 'GAP']));
  it('does not trade away more than the resolution window', () =>
    eq(order(e('FAR', 3.4, 0, 0), e('SHARP', 1.5, 2, 5)), ['SHARP', 'FAR']));
  it('uses resolution to break a tie, and orders entries without one', () => {
    eq(order(e('B', 2.0, 0, 0), e('A', 1.5, 0, 0)), ['A', 'B']);
    eq(order(e('N2', null, 0, 1), e('N1', null, 0, 0)), ['N1', 'N2']);
  });
});

describe('Choosing an experimental structure', () => {
  itAsync('skips better-resolved entries that lack or mutate the residue', async () => {
    const { out, asked } = await withRCSB(
      [indexEntry('1AAA', 'V', { observed: false }), indexEntry('2BBB', 'E'), indexEntry('3CCC', 'V')],
      { '3CCC': file(SEQ) },
      () => choose([ref('3CCC', '2.50 A'), ref('1AAA', '1.10 A'), ref('2BBB', '1.80 A')]));
    eq(out.chosen.id, '3CCC'); eq(out.chosen.chain, 'A');
    eq([out.checked, out.resolved, out.wildType], [3, 2, 1]);
    eq(out.variantEntries.map((x) => x.id), ['2BBB']);
    eq(asked.filter((u) => u.includes('download')).length, 1, 'only the chosen file is downloaded');
  });
  itAsync('moves on when a file is missing', async () => {
    const { out } = await withRCSB([indexEntry('4AAA', 'V'), indexEntry('4BBB', 'V')],
      { '4BBB': file(SEQ) }, () => choose([ref('4AAA', '1.10 A'), ref('4BBB', '1.80 A')]));
    eq(out.chosen.id, '4BBB'); eq(out.skipped[0].id, '4AAA');
  });
  itAsync('says why nothing was chosen', async () => {
    const { out } = await withRCSB([indexEntry('5AAA', 'E')], {}, () => choose([ref('5AAA', '1.10 A')]));
    eq(out.chosen, null); ok(out.reason.includes('resolves the wild-type residue'));
  });
  itAsync('needs no request when the protein has no covering entry', async () => {
    const { out, asked } = await withRCSB([], {}, () => choose([ref('6AAA', '1.10 A', 'A=8-12')]));
    eq(out.chosen, null); eq(asked.length, 0);
    ok((await choose([])).reason.includes('no entry'));
  });
  itAsync('throws on an index reply it cannot read', async () => {
    let msg = '';
    try { await withRCSB(null, {}, () => choose([ref('7AAA', '1.10 A')])); } catch (e) { msg = e.message; }
    ok(msg.includes('unexpected shape'));
  });
});

describe('Reporting which structure was used', () => {
  const change = { position: 6, from: 'V', to: 'E' };
  const exp = { chosen: { id: '3CCC', method: 'X-ray', resolution: 2.5, chain: 'A', source: 'RCSB PDB 3CCC, chain A',
    differences: [{ position: 12, from: 'G', to: 'A' }], missingNearby: [7, 8] }, total: 9, checked: 5, wildType: 2, variantEntries: [] };
  it('names the entry, method, resolution and engineered positions', () => {
    const c = structureChoice(exp, null);
    ok(c.value.includes('3CCC') && c.value.includes('2.5')); ok(c.detail.caveat.includes('G12A'));
    ok(c.detail.caveat.includes('7, 8'), 'unresolved neighbours are stated');
  });
  it('gives the reason for falling back to a prediction', () => {
    const af = { entryId: 'AF-P00001-F1', source: 'AlphaFold DB' };
    ok(structureChoice({ chosen: null, reason: 'nothing covers it' }, af).detail.caveat.includes('nothing covers it'));
    ok(structureChoice(null, af, 'timed out').detail.caveat.includes('could not be checked: timed out'));
  });
  it('lists variant structures, or says none was found', () => {
    ok(isUnavailable(variantStructures(exp, change)));
    eq(variantStructures({ ...exp, variantEntries: [{ id: '2BBB' }] }, change).value.length, 1);
  });
  it('measures an experimental chain and states its scope', () => {
    const r = analyseStructure(chainInUniProtNumbering(file(SEQ), CTX).pdbText, change,
      { source: 'x', isPredicted: false, experiment: { id: '3CCC', method: 'X-ray', resolution: 2.5, chain: 'A' } });
    eq(r.contacts.value.map((c) => c.resSeq).sort(), [5, 7]);
    ok(r.contacts.method.includes('ligands')); eq(r.confidence.value.id, '3CCC');
  });
});

describe('Very low confidence predictions', () => {
  const model = (b) => chainAtoms('A', SEQ, { from: 1 }).map((l) => l.slice(0, 60) + b.toFixed(2).padStart(6)).join('\n');
  const change = { position: 6, from: 'V', to: 'E' };
  it('withholds contacts and neighbour count below pLDDT 50', () => {
    const r = analyseStructure(model(49.1), change, { source: 'AF', isPredicted: true });
    ok(isUnavailable(r.contacts)); ok(isUnavailable(r.neighbourCount));
    eq(r.nonLocalContacts, undefined); ok(r.contacts.reason.includes('49.1'));
    eq(r.confidence.value.band, 'very low', 'the confidence itself is still reported');
    eq(viewerSelection(r), [{ resSeq: 6, role: 'variant' }]);
  });
  it('still measures at pLDDT 50', () => {
    ok(!isUnavailable(analyseStructure(model(50), change, { source: 'AF', isPredicted: true }).contacts));
  });
});

describe('Closest atom pair', () => {
  it('reports the shortest distance, not the first within range', () => {
    const atoms = parsePDBAtoms([atom(1, ' CA', 'ALA', 'A', 1, 0), atom(2, ' CB', 'ALA', 'A', 1, 2),
      atom(3, ' CA', 'VAL', 'A', 5, 4.5)].join('\n'));
    close(residueContacts(atoms, 1)[0].distance, 2.5, 1e-9);
  });
});
