/**
 * rcsb.js — choose an experimental structure for one residue.
 *
 * RCSB index:  https://data.rcsb.org/graphql
 * RCSB files:  https://files.rcsb.org/download/{id}.pdb
 * Both are public, key-free and CORS-enabled.
 *
 * Having PDB entries for a protein does not mean having a structure of the
 * residue in question. Flexible loops are often missing from the coordinates,
 * many constructs carry engineered substitutions, and author numbering need not
 * follow UniProt. So an entry is used only when:
 *   1. the residue lies in the part of the protein that was crystallised,
 *   2. its atoms were actually resolved,
 *   3. it is the wild-type residue, not an engineered or disease variant, and
 *   4. the numbering, taken from the file's own DBREF records and shifted if
 *      UniProt has renumbered the protein since, reproduces its sequence.
 * Resolution alone is a poor way to rank what is left: the sharpest TP53 entry
 * carries R249S, a cancer mutation. So among entries within RESOLUTION_WINDOW of
 * the best, the one with the fewest unresolved neighbours wins, then the one
 * with the fewest substitutions, then the better resolution.
 */

import { getURL, FetchError } from './http.js';

export const RCSB_GRAPHQL = 'https://data.rcsb.org/graphql';
export const RCSB_FILES = 'https://files.rcsb.org/download';

/** Coarser than this, side-chain positions do not support a 5 Å contact list. */
export const MAX_RESOLUTION = 3.5;
/** Entries this close to the best resolution (Å) are ranked on completeness first. */
export const RESOLUTION_WINDOW = 1.0;
/** Residues either side of the variant whose absence would distort a contact list. */
export const NEIGHBOURHOOD = 5;
/** Entries asked about per request, best resolution first. */
export const BATCH = 40;
/** Files opened before giving up and falling back to a predicted model. */
export const MAX_DOWNLOADS = 4;
/** Share of modelled residues that must match UniProt for numbering to be trusted. */
export const MIN_IDENTITY = 0.8;

/** Largest DBREF-to-UniProt shift looked for. */
export const MAX_SHIFT = 60;

const QUICK = { timeoutMs: 20000, retries: 1 };

const AA3 = {
  ALA: 'A', ARG: 'R', ASN: 'N', ASP: 'D', CYS: 'C', GLN: 'Q', GLU: 'E', GLY: 'G',
  HIS: 'H', ILE: 'I', LEU: 'L', LYS: 'K', MET: 'M', PHE: 'F', PRO: 'P', SER: 'S',
  THR: 'T', TRP: 'W', TYR: 'Y', VAL: 'V', MSE: 'M',
};

/** UniProt writes chain coverage as "A/B=448-723, C=1-20". */
export function parseChainRanges(text) {
  const out = [];
  for (const part of String(text || '').split(',')) {
    const m = /^\s*([^=]+)=(\d+)-(\d+)\s*$/.exec(part);
    if (m) out.push({ chains: m[1].trim().split('/'), start: Number(m[2]), end: Number(m[3]) });
  }
  return out;
}

/** "1.90 A" → 1.9; "-" (NMR) → null. */
export function parseResolution(text) {
  const n = parseFloat(text);
  return Number.isFinite(n) && n > 0 ? n : null;
}

/** Entries whose construct spans the residue, best resolution first. */
export function coveringEntries(pdbRefs, position) {
  return (pdbRefs || [])
    .map((x) => ({ id: x.id, method: x.method || null, resolution: parseResolution(x.resolution),
                   ranges: parseChainRanges(x.chains) }))
    .filter((x) => x.ranges.some((r) => position >= r.start && position <= r.end))
    .filter((x) => x.resolution === null || x.resolution <= MAX_RESOLUTION)
    .sort((a, b) => (a.resolution ?? Infinity) - (b.resolution ?? Infinity) || a.id.localeCompare(b.id));
}

export function indexURL(ids) {
  const q = `{entries(entry_ids:${JSON.stringify(ids)}){rcsb_id polymer_entities{` +
    'entity_poly{pdbx_seq_one_letter_code_can}' +
    'rcsb_polymer_entity_align{reference_database_accession aligned_regions{entity_beg_seq_id ref_beg_seq_id length}}' +
    'polymer_entity_instances{rcsb_polymer_entity_instance_container_identifiers{auth_asym_id}' +
    'rcsb_polymer_instance_feature{type feature_positions{beg_seq_id end_seq_id}}}}}}';
  return `${RCSB_GRAPHQL}?query=${encodeURIComponent(q)}`;
}

/**
 * What one index record says about a residue, chain by chain.
 * `gaps` counts unresolved residues within NEIGHBOURHOOD of it; `substitutions`
 * counts differences from UniProt over the aligned part of the construct.
 * @returns {Array<{chain:string, aa:string, observed:boolean, gaps:number, substitutions:number}>}
 */
export function residueInEntry(entry, accession, position, sequence = '') {
  const out = [];
  for (const ent of entry?.polymer_entities || []) {
    const seq = ent.entity_poly?.pdbx_seq_one_letter_code_can || '';
    for (const al of ent.rcsb_polymer_entity_align || []) {
      if (al.reference_database_accession !== accession) continue;
      const reg = (al.aligned_regions || []).find((r) =>
        position >= r.ref_beg_seq_id && position < r.ref_beg_seq_id + r.length);
      if (!reg) continue;
      const seqId = reg.entity_beg_seq_id + position - reg.ref_beg_seq_id;
      const aa = seq[seqId - 1] || 'X';
      let substitutions = 0;
      for (const r of sequence ? al.aligned_regions : []) {
        for (let k = 0; k < r.length; k++) {
          if (seq[r.entity_beg_seq_id - 1 + k] !== sequence[r.ref_beg_seq_id - 1 + k]) substitutions++;
        }
      }
      for (const inst of ent.polymer_entity_instances || []) {
        const unobserved = (inst.rcsb_polymer_instance_feature || [])
          .filter((f) => f.type === 'UNOBSERVED_RESIDUE_XYZ')
          .flatMap((f) => f.feature_positions || []);
        const missing = (n) => unobserved.some((p) => n >= p.beg_seq_id && n <= (p.end_seq_id ?? p.beg_seq_id));
        let gaps = 0;
        for (let n = seqId - NEIGHBOURHOOD; n <= seqId + NEIGHBOURHOOD; n++) {
          if (n !== seqId && n >= reg.entity_beg_seq_id && n < reg.entity_beg_seq_id + reg.length && missing(n)) gaps++;
        }
        out.push({
          chain: inst.rcsb_polymer_entity_instance_container_identifiers?.auth_asym_id || '',
          aa, observed: !missing(seqId), gaps, substitutions,
        });
      }
    }
  }
  return out;
}

/** Author-to-UniProt numbering, one record per segment, from DBREF lines. */
export function dbrefSegments(pdbText, chain, accession) {
  const segs = [], open = {};
  const int = (l, a, b) => parseInt(l.slice(a, b), 10);
  for (const l of String(pdbText).split('\n')) {
    if (l.startsWith('ATOM')) break;
    if (!l.startsWith('DBREF') || l.slice(12, 13) !== chain) continue;
    if (l.startsWith('DBREF ')) {
      if (l.slice(33, 41).trim() !== accession) continue;
      segs.push({ start: int(l, 14, 18), end: int(l, 20, 24), offset: int(l, 55, 60) - int(l, 14, 18) });
    } else if (l.startsWith('DBREF1')) {
      open.start = int(l, 14, 18); open.end = int(l, 20, 24);       // long accessions span two lines
    } else if (l.startsWith('DBREF2') && l.slice(18, 40).trim() === accession) {
      segs.push({ start: open.start, end: open.end, offset: int(l, 45, 55) - open.start });
    }
  }
  return segs.filter((s) => [s.start, s.end, s.offset].every(Number.isFinite));
}

/**
 * One protein chain, renumbered to UniProt.
 *
 * Keeps the first model, the best-occupied alternate position of each residue
 * and heavy atoms only. Ligands, waters, tags and partner chains are left out,
 * and the caller must say so. Throws when the result does not reproduce the
 * UniProt sequence, because every later number depends on that.
 */
export function chainInUniProtNumbering(pdbText, { chain, accession, sequence, position }) {
  let segs = dbrefSegments(pdbText, chain, accession);
  if (!segs.length) throw new Error(`chain ${chain} has no DBREF record for ${accession}`);

  let byRes = new Map();
  for (const l of String(pdbText).split('\n')) {
    if (l.startsWith('ENDMDL')) break;
    if (!(l.startsWith('ATOM') || (l.startsWith('HETATM') && l.slice(17, 20) === 'MSE'))) continue;
    if (l.slice(21, 22) !== chain || l.slice(26, 27) !== ' ') continue;   // skip inserted residues
    const el = l.slice(76, 78).trim() || l.slice(12, 16).trim().replace(/^\d+/, '')[0];
    if (el === 'H' || el === 'D') continue;
    const auth = parseInt(l.slice(22, 26), 10);
    const seg = segs.find((s) => auth >= s.start && auth <= s.end);
    if (!seg) continue;
    const n = auth + seg.offset;
    if (!byRes.has(n)) byRes.set(n, []);
    byRes.get(n).push(l);
  }

  if (!byRes.size) throw new Error(`chain ${chain} has no coordinates for ${accession}`);

  // DBREF is frozen at deposition. When UniProt later revises a sequence, as it
  // did for the androgen receptor, every older file is off by a constant. The
  // shift is found by matching residues, never assumed.
  const letters = [...byRes].map(([n, ls]) => [n, AA3[ls[0].slice(17, 20)] || 'X']);
  const agree = (d) => letters.filter(([n, aa]) => sequence[n + d - 1] === aa).length / letters.length;
  let shift = 0;
  for (let k = 1; k <= MAX_SHIFT && agree(shift) < MIN_IDENTITY; k++) {
    shift = agree(k) >= MIN_IDENTITY ? k : agree(-k) >= MIN_IDENTITY ? -k : 0;
  }
  if (shift) {
    byRes = new Map([...byRes].map(([n, ls]) => [n + shift, ls]));
    segs = segs.map((s) => ({ ...s, offset: s.offset + shift }));
  }

  const missingNearby = [];
  for (let n = position - NEIGHBOURHOOD; n <= position + NEIGHBOURHOOD; n++) {
    const built = segs.some((s) => n >= s.start + s.offset && n <= s.end + s.offset);
    if (built && !byRes.has(n)) missingNearby.push(n);
  }

  const lines = [], differences = [];
  let compared = 0, nearCompared = 0, nearMatched = 0, hasTarget = false;
  for (const [n, all] of [...byRes].sort((a, b) => a[0] - b[0])) {
    const occ = new Map();
    for (const l of all) {
      const alt = l.slice(16, 17);
      if (alt !== ' ') occ.set(alt, Math.max(occ.get(alt) || 0, parseFloat(l.slice(54, 60)) || 0));
    }
    const best = [...occ].sort((a, b) => b[1] - a[1] || a[0].localeCompare(b[0]))[0]?.[0];
    const kept = all.filter((l) => l.slice(16, 17) === ' ' || l.slice(16, 17) === best);
    const aa = AA3[kept[0].slice(17, 20)] || 'X', want = sequence[n - 1];
    compared++;
    if (n === position) hasTarget = aa === want && kept.some((l) => l.slice(12, 16).trim() === 'CA');
    if (aa !== want) differences.push({ position: n, from: want || '-', to: aa });
    if (n !== position && Math.abs(n - position) <= 8) { nearCompared++; if (aa === want) nearMatched++; }
    for (const l of kept) {
      lines.push(`ATOM  ${l.slice(6, 16)} ${l.slice(17, 22)}${String(n).padStart(4)} ${l.slice(27)}`);
    }
  }
  const identity = 1 - differences.length / compared;
  // The second test catches an engineered deletion that shifts numbering in one
  // stretch while the chain as a whole still agrees.
  if (identity < MIN_IDENTITY || (nearCompared && nearMatched / nearCompared < 0.6)) {
    throw new Error(`numbering of chain ${chain} does not reproduce the UniProt sequence`);
  }
  return { pdbText: lines.join('\n') + '\nEND\n', compared, identity, differences, hasTarget, missingNearby, shift };
}

/** The most complete resolved chain whose name fits the one-letter column of a PDB file. */
const usableChain = (rows) => rows
  .filter((r) => r.observed && /^[A-Za-z0-9]$/.test(r.chain))
  .sort((a, b) => a.gaps - b.gaps)[0];

/** Completeness, then fidelity to wild type, then resolution — see the header. */
export function rankUsable(list) {
  const res = (x) => x.resolution ?? Infinity;
  const limit = Math.min(...list.map(res)) + RESOLUTION_WINDOW;
  const near = (x) => (res(x) <= limit ? 0 : 1);
  return [...list].sort((a, b) =>
    near(a) - near(b) ||
    (near(a) === 0 ? a.gaps - b.gaps || a.substitutions - b.substitutions : 0) ||
    (res(a) === res(b) ? 0 : res(a) - res(b)));
}

/**
 * Pick the experimental structure to measure.
 *
 * @param {Object} o  { pdbRefs, accession, sequence, change:{position,from,to} }
 * @returns chosen structure or null, with the counts and reason to report.
 */
export async function chooseExperimental({ pdbRefs, accession, sequence, change }) {
  const total = (pdbRefs || []).length;
  const covering = coveringEntries(pdbRefs, change.position);
  const out = { chosen: null, total, covering: covering.length, checked: 0, resolved: 0,
                wildType: 0, variantEntries: [], skipped: [], reason: null };
  if (!total) { out.reason = 'the PDB holds no entry for this protein'; return out; }
  if (!covering.length) {
    out.reason = `none of the ${total} PDB entries covers residue ${change.position} ` +
      `at ${MAX_RESOLUTION} \u00c5 or better`;
    return out;
  }

  let downloads = 0;
  for (let i = 0; i < covering.length && !out.chosen && downloads < MAX_DOWNLOADS; i += BATCH) {
    const batch = covering.slice(i, i + BATCH);
    const { data } = await getURL(indexURL(batch.map((x) => x.id)), QUICK);
    const entries = data?.data?.entries;
    if (!Array.isArray(entries)) {
      throw new FetchError('the RCSB index returned an unexpected shape', { url: RCSB_GRAPHQL });
    }
    const byId = new Map(entries.map((e) => [String(e.rcsb_id).toUpperCase(), e]));

    // Read the whole batch before opening files, so the counts and the list of
    // variant structures do not depend on which file happens to load first.
    const usable = [];
    for (const c of batch) {
      const rows = residueInEntry(byId.get(c.id.toUpperCase()), accession, change.position, sequence);
      out.checked++;
      if (rows.some((r) => r.observed)) out.resolved++;
      if (change.to && rows.some((r) => r.observed && r.aa === change.to)) out.variantEntries.push(c);
      const wt = rows.filter((r) => r.aa === change.from);
      if (wt.some((r) => r.observed)) out.wildType++;
      const pick = usableChain(wt);
      if (pick) usable.push({ ...c, ...pick });
    }

    for (const u of rankUsable(usable)) {
      if (downloads >= MAX_DOWNLOADS) break;
      downloads++;
      try {
        const { data: text } = await getURL(`${RCSB_FILES}/${u.id}.pdb`, { as: 'text', ...QUICK });
        const n = chainInUniProtNumbering(text,
          { chain: u.chain, accession, sequence, position: change.position });
        if (!n.hasTarget) throw new Error(`the file holds no wild-type residue ${change.position}`);
        out.chosen = { id: u.id, method: u.method, resolution: u.resolution, chain: u.chain, ...n,
                       source: `RCSB PDB ${u.id}, chain ${u.chain}` };
        break;
      } catch (e) { out.skipped.push({ id: u.id, reason: e.message }); }
    }
  }

  if (!out.chosen) {
    out.reason = out.wildType
      ? `${out.wildType} PDB entries resolve the wild-type residue, but none of the ` +
        `${downloads} opened could be read with trustworthy numbering`
      : `none of the ${out.checked} PDB entries checked resolves the wild-type residue ` +
        `at position ${change.position}`;
  }
  return out;
}
