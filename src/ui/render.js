/**
 * render.js — DOM rendering. Every value is rendered through evidenceRow(),
 * which attaches the provenance chip, so an un-sourced number cannot appear.
 */

import { PROVENANCE_META, Provenance, isUnavailable, round } from '../core/evidence.js';

export const el = (tag, attrs = {}, ...children) => {
  const n = document.createElement(tag);
  for (const [k, v] of Object.entries(attrs)) {
    if (k === 'class') n.className = v;
    else if (k === 'html') n.innerHTML = v;
    else if (k.startsWith('on') && typeof v === 'function') n.addEventListener(k.slice(2), v);
    else if (v !== null && v !== undefined) n.setAttribute(k, v);
  }
  for (const c of children.flat()) {
    if (c === null || c === undefined || c === false) continue;
    n.append(c instanceof Node ? c : document.createTextNode(String(c)));
  }
  return n;
};

const svgEl = (tag, attrs = {}, ...children) => {
  const n = document.createElementNS('http://www.w3.org/2000/svg', tag);
  for (const [k, v] of Object.entries(attrs)) {
    if (v !== null && v !== undefined) n.setAttribute(k, v);
  }
  for (const c of children.flat()) if (c) n.append(c);
  return n;
};

export function provenanceChip(e) {
  const meta = PROVENANCE_META[e.provenance];
  return el('span', {
    class: `chip chip-${e.provenance}`,
    title: `${meta.caveat}${e.source ? `\n\nSource: ${e.source}` : ''}${e.method ? `\n\nMethod: ${e.method}` : ''}`,
  }, meta.label);
}

function formatValue(v) {
  if (typeof v === 'number') return String(round(v, 3));
  if (Array.isArray(v)) return `${v.length} item${v.length === 1 ? '' : 's'}`;
  if (v && typeof v === 'object') return JSON.stringify(v);
  return String(v);
}

/**
 * One labelled row. `render` optionally formats the value; unavailable values
 * always render as the refusal and its reason.
 */
export function evidenceRow(label, e, render) {
  if (!e) {
    return el('div', { class: 'row row-absent' },
      el('div', { class: 'row-label' }, label),
      el('div', { class: 'row-value muted' }, 'not evaluated'));
  }
  if (isUnavailable(e)) {
    return el('div', { class: 'row row-absent' },
      el('div', { class: 'row-label' }, label),
      el('div', { class: 'row-value' },
        el('span', { class: 'unavailable' }, 'Unavailable'),
        el('div', { class: 'reason' }, e.reason)));
  }
  const body = render ? render(e.value, e) : formatValue(e.value);
  return el('div', { class: 'row' },
    el('div', { class: 'row-label' }, label),
    el('div', { class: 'row-value' },
      body instanceof Node ? body : el('span', { class: 'val' }, body),
      provenanceChip(e),
      // The source is rendered as text, not only as a tooltip: a citation
      // hidden in a title attribute is invisible on touch devices and in
      // print, which would defeat the point of the provenance tagging.
      e.source ? el('div', { class: 'srcline' },
        el('span', { class: 'srckey' }, 'Source: '), e.source) : null,
      e.method ? el('div', { class: 'method' }, e.method) : null));
}

export function section(title, subtitle, ...children) {
  return el('section', { class: 'panel' },
    el('header', { class: 'panel-head' },
      el('h2', {}, title),
      subtitle ? el('p', { class: 'sub' }, subtitle) : null),
    el('div', { class: 'panel-body' }, children.flat()));
}

/* ------------------------------------------------------------------ */
/* Exon / intron track                                                  */
/* ------------------------------------------------------------------ */

export function exonTrack(tx, variantPos, { width = 760, height = 92 } = {}) {
  const st = tx.structure();
  const gLo = Math.min(...tx.exons.map((e) => e.start));
  const gHi = Math.max(...tx.exons.map((e) => e.end));
  const span = gHi - gLo || 1;
  const pad = 14;
  const innerW = width - pad * 2;
  const x = (g) => pad + ((g - gLo) / span) * innerW;
  const yMid = 46;

  const kids = [
    svgEl('line', { x1: pad, y1: yMid, x2: width - pad, y2: yMid, class: 'intron-line' }),
  ];

  // Intron chevrons indicating transcription direction.
  for (const intr of tx.introns) {
    const xa = x(intr.start), xb = x(intr.end);
    const xm = (xa + xb) / 2;
    const dir = tx.strand === 1 ? 1 : -1;
    kids.push(svgEl('path', {
      d: `M ${xm - 4 * dir} ${yMid - 5} L ${xm + 4 * dir} ${yMid} L ${xm - 4 * dir} ${yMid + 5}`,
      class: 'chevron',
    }));
  }

  for (const ex of st) {
    const xa = x(ex.genomicStart), xb = x(ex.genomicEnd);
    const w = Math.max(2, xb - xa);
    const coding = tx.isCoding &&
      ex.genomicEnd >= tx.cdsStart && ex.genomicStart <= tx.cdsEnd;
    kids.push(svgEl('rect', {
      x: xa, y: yMid - (coding ? 13 : 8), width: w, height: coding ? 26 : 16,
      rx: 2, class: coding ? 'exon exon-coding' : 'exon exon-utr',
    }));
    if (w > 16) {
      kids.push(svgEl('text', {
        x: xa + w / 2, y: yMid + 4, class: 'exon-label', 'text-anchor': 'middle',
      }, document.createTextNode(String(ex.number))));
    }
  }

  if (variantPos !== null && variantPos !== undefined && variantPos >= gLo && variantPos <= gHi) {
    const vx = x(variantPos);
    kids.push(svgEl('line', { x1: vx, y1: 12, x2: vx, y2: yMid + 22, class: 'variant-mark' }));
    kids.push(svgEl('circle', { cx: vx, cy: 10, r: 4, class: 'variant-dot' }));
  }

  kids.push(svgEl('text', { x: pad, y: height - 6, class: 'axis' },
    document.createTextNode(`${tx.chrom}:${gLo.toLocaleString()}`)));
  kids.push(svgEl('text', { x: width - pad, y: height - 6, class: 'axis', 'text-anchor': 'end' },
    document.createTextNode(`${gHi.toLocaleString()}  (${tx.strand === 1 ? '+' : '\u2212'} strand)`)));

  return svgEl('svg', {
    viewBox: `0 0 ${width} ${height}`, class: 'track', role: 'img',
    'aria-label': `Exon structure of ${tx.id}`,
  }, kids);
}

/* ------------------------------------------------------------------ */
/* Protein feature track                                                */
/* ------------------------------------------------------------------ */

const GROUP_ORDER = ['domain', 'topology', 'site', 'modification'];

export function domainTrack(features, proteinLength, position, { width = 760 } = {}) {
  const rows = GROUP_ORDER.filter((g) => features.some((f) => f.group === g));
  const rowH = 20, top = 26;
  const height = top + rows.length * rowH + 30;
  // The row names get a column of their own. Drawn over the track they had to
  // be cut to four letters, and a band starting at residue 1 still hid them.
  const gutter = 78, pad = 14, innerW = width - gutter - pad;
  const x = (p) => gutter + ((p - 1) / Math.max(1, proteinLength - 1)) * innerW;

  const kids = [
    svgEl('rect', { x: gutter, y: top - 8, width: innerW, height: 6, rx: 3, class: 'backbone' }),
  ];

  rows.forEach((g, i) => {
    const y = top + i * rowH + 4;
    kids.push(svgEl('text', { x: 2, y: y + 9, class: 'group-label' },
      document.createTextNode(g)));
    for (const f of features.filter((ff) => ff.group === g)) {
      const s = f.start ?? f.position, e2 = f.end ?? f.position;
      if (s === null || e2 === null) continue;
      const xa = x(s), xb = x(e2);
      kids.push(svgEl('rect', {
        x: xa, y, width: Math.max(2, xb - xa), height: 12, rx: 2,
        class: `feat feat-${g}${f.hasExperimentalEvidence ? ' feat-exp' : ''}` +
               `${position != null && position >= s && position <= e2 ? ' feat-hit' : ''}`,
      }, svgEl('title', {}, document.createTextNode(
        `${f.type} ${s}${e2 !== s ? '-' + e2 : ''}: ${f.description || '(no description)'}` +
        `${f.evidence ? `\nEvidence: ${f.evidence}` : ''}`))));
    }
  });

  if (position) {
    const vx = x(position);
    kids.push(svgEl('line', { x1: vx, y1: 8, x2: vx, y2: height - 24, class: 'variant-mark' }));
    kids.push(svgEl('circle', { cx: vx, cy: 8, r: 4, class: 'variant-dot' }));
    kids.push(svgEl('text', { x: vx, y: height - 10, class: 'axis', 'text-anchor': 'middle' },
      document.createTextNode(String(position))));
  }
  kids.push(svgEl('text', { x: gutter, y: height - 10, class: 'axis' }, document.createTextNode('1')));
  kids.push(svgEl('text', { x: width - pad, y: height - 10, class: 'axis', 'text-anchor': 'end' },
    document.createTextNode(`${proteinLength} aa`)));

  return svgEl('svg', { viewBox: `0 0 ${width} ${height}`, class: 'track' }, kids);
}

/* ------------------------------------------------------------------ */
/* Sequence logo for a fitted PWM                                       */
/* ------------------------------------------------------------------ */

const BASE_COLOR = { A: '#2e7d32', C: '#1565c0', G: '#ef6c00', T: '#c62828' };

/**
 * Sequence logo. A base never observed at a position is omitted: the Laplace
 * pseudocount gives it a nonzero frequency, but that is a smoothing device,
 * not an observation, and it would render as an illegible sliver on the axis.
 * The caption says so, rather than omitting silently.
 */
export function sequenceLogo(pwm, { width = 760, height = 128, boundaryAt = null } = {}) {
  const pad = 20, innerW = width - pad * 2;
  const colW = innerW / pwm.length;
  const maxBits = 2, axisY = height - 22;
  const plotH = axisY - 16;
  const kids = [];

  for (let i = 0; i < pwm.length; i++) {
    const ic = pwm.informationContent[i];
    const order = ['A', 'C', 'G', 'T']
      .map((b) => ({ b, f: pwm.freq[i][b], observed: pwm.counts[i][b] }))
      .filter((x) => x.observed > 0)
      .sort((a, b) => a.f - b.f);
    let yCursor = axisY;
    for (const { b, f } of order) {
      const h = (f * ic / maxBits) * plotH;
      if (h < 1.5) continue;
      yCursor -= h;
      const g = svgEl('g', {
        transform: `translate(${pad + i * colW + colW / 2} ${yCursor + h}) scale(${colW / 11} ${h / 11})`,
      }, svgEl('text', {
        x: 0, y: 0, 'text-anchor': 'middle', class: 'logo-base',
        fill: BASE_COLOR[b], style: 'font:bold 15px ui-monospace,monospace',
      }, document.createTextNode(b)));
      kids.push(g);
    }
  }

  if (boundaryAt !== null) {
    const bx = pad + boundaryAt * colW;
    kids.push(svgEl('line', { x1: bx, y1: 10, x2: bx, y2: axisY + 4, class: 'boundary-line' }));
  }
  kids.push(svgEl('line', { x1: pad, y1: axisY, x2: width - pad, y2: axisY, class: 'axis-line' }));
  kids.push(svgEl('text', { x: pad, y: height - 6, class: 'axis' },
    document.createTextNode(
      `n = ${pwm.n} sites · unobserved bases omitted`)));
  kids.push(svgEl('text', { x: width - pad, y: height - 6, class: 'axis', 'text-anchor': 'end' },
    document.createTextNode(`consensus ${pwm.consensus}`)));
  return svgEl('svg', { viewBox: `0 0 ${width} ${height}`, class: 'track logo' }, kids);
}

/* ------------------------------------------------------------------ */
/* Sequence comparison                                                  */
/* ------------------------------------------------------------------ */

export function seqCompare(wt, mut, { highlight = null, context = 24 } = {}) {
  const lo = highlight ? Math.max(0, highlight - 1 - context) : 0;
  const hi = highlight ? Math.min(Math.max(wt.length, mut.length), highlight + context) : wt.length;
  const mk = (s, other) => {
    const frag = document.createDocumentFragment();
    for (let i = lo; i < hi; i++) {
      const ch = s[i] ?? '\u00b7';
      const diff = (other[i] ?? '\u00b7') !== ch;
      frag.append(el('span', {
        class: `res${diff ? ' res-diff' : ''}${highlight && i === highlight - 1 ? ' res-mark' : ''}`,
      }, ch));
    }
    return frag;
  };
  return el('div', { class: 'seqcmp' },
    el('div', { class: 'seqrow' }, el('span', { class: 'seqlab' }, 'WT'),
      el('code', {}, mk(wt, mut))),
    el('div', { class: 'seqrow' }, el('span', { class: 'seqlab' }, 'Mut'),
      el('code', {}, mk(mut, wt))),
    el('div', { class: 'seqcoord' }, `residues ${lo + 1}\u2013${hi}`));
}

/* ------------------------------------------------------------------ */
/* Mol* viewer                                                          */
/* ------------------------------------------------------------------ */

let molstarPromise = null;

export async function loadMolstar() {
  if (molstarPromise) return molstarPromise;
  molstarPromise = (async () => {
    if (window.molstar) return window.molstar;
    await new Promise((resolve, reject) => {
      const css = document.createElement('link');
      css.rel = 'stylesheet';
      css.href = 'https://cdn.jsdelivr.net/npm/molstar@4.9.1/build/viewer/molstar.css';
      document.head.append(css);
      const s = document.createElement('script');
      s.src = 'https://cdn.jsdelivr.net/npm/molstar@4.9.1/build/viewer/molstar.js';
      s.onload = resolve;
      s.onerror = () => reject(new Error('could not load the Mol* viewer from the CDN'));
      document.head.append(s);
    });
    if (!window.molstar) throw new Error('Mol* loaded but did not register');
    return window.molstar;
  })();
  return molstarPromise;
}

/**
 * Extract only the given residues from a PDB, as a standalone PDB string.
 *
 * The Mol* viewer bundle exports only `Viewer`: its selection language is not
 * reachable from outside. Loading a filtered copy as a second structure gets
 * the same result — a distinctly rendered subset — without needing it.
 */
export function filterResidues(pdbText, resSeqs, { chain = null } = {}) {
  const want = new Set(resSeqs.map(Number));
  const kept = [];
  for (const line of String(pdbText).split('\n')) {
    if (!line.startsWith('ATOM') && !line.startsWith('HETATM')) continue;
    if (chain && line.slice(21, 22).trim() !== chain) continue;
    const n = parseInt(line.slice(22, 26).trim(), 10);
    if (want.has(n)) kept.push(line);
  }
  return kept.length ? kept.join('\n') + '\nEND\n' : null;
}

/**
 * Render a structure, marking the variant residue and its contact shell.
 * Each is loaded as its own structure so Mol* gives it a separate
 * representation, and the camera finishes focused on the variant.
 */
export async function renderStructure(container, pdbText, selection = [], opts = {}) {
  const molstar = await loadMolstar();
  container.innerHTML = '';
  const viewer = await molstar.Viewer.create(container, {
    layoutIsExpanded: false, layoutShowControls: false, layoutShowSequence: true,
    layoutShowLog: false, layoutShowLeftPanel: false, viewportShowExpand: true,
    viewportShowSelectionMode: false, pdbProvider: 'rcsb',
  });

  await viewer.loadStructureFromData(pdbText, 'pdb', {
    dataLabel: opts.label || 'structure',
  });

  const contacts = selection.filter((x) => x.role === 'contact').map((x) => x.resSeq);
  const variant = selection.find((x) => x.role === 'variant');

  // Contact shell first, so the variant is loaded last and keeps the focus.
  if (contacts.length) {
    const sub = filterResidues(pdbText, contacts);
    if (sub) {
      await viewer.loadStructureFromData(sub, 'pdb', { dataLabel: `contacts (${contacts.length})` });
    }
  }

  let focused = false;
  if (variant) {
    const sub = filterResidues(pdbText, [variant.resSeq]);
    if (sub) {
      await viewer.loadStructureFromData(sub, 'pdb', { dataLabel: `variant ${variant.resSeq}` });
      try {
        const list = viewer.plugin.managers.structure.hierarchy.current.structures;
        const last = list[list.length - 1]?.cell?.obj?.data;
        if (last) {
          // Structure.Loci is { kind, structure }; the type itself is not exported.
          viewer.plugin.managers.camera.focusLoci({ kind: 'structure-loci', structure: last });
          focused = true;
        }
      } catch { /* a failed focus must not lose the viewer */ }
    }
  }
  return { viewer, focused, variantResidue: variant?.resSeq ?? null, contactCount: contacts.length };
}

/* ------------------------------------------------------------------ */
/* Membrane topology                                                    */
/* ------------------------------------------------------------------ */

/**
 * Which side of the membrane a UniProt topological domain lies on.
 * Returns 'out', 'in', or null when the description does not say. Null is
 * drawn neutrally rather than guessed: for an antibody or CAR epitope the
 * side is the whole question, and a confident guess at it would be worse
 * than an honest gap.
 */
export function membraneSide(description = '') {
  const d = String(description).toLowerCase();
  if (/extracellular|lumenal|luminal|exoplasmic|periplasmic|intravacuolar|vesicular/.test(d)) return 'out';
  if (/cytoplasmic|cytosolic|matrix|nuclear|stromal/.test(d)) return 'in';
  return null;
}

const TM_TYPES = new Set(['TRANSMEM', 'Transmembrane', 'INTRAMEM', 'Intramembrane']);
const TOPO_TYPES = new Set(['TOPO_DOM', 'Topological domain']);
const SIGNAL_TYPES = new Set(['SIGNAL', 'Signal']);

/**
 * A linear membrane-topology diagram: extracellular above the bilayer,
 * cytoplasmic below, transmembrane segments crossing it. The x axis is
 * residue number, so it lines up with the other tracks.
 *
 * Returns null when the protein has no membrane annotation at all -- an
 * empty bilayer drawn for a soluble protein would assert a membrane that
 * is not there.
 */
export function membraneTopology(features, proteinLength, position, { width = 760 } = {}) {
  const tm = features.filter((f) => TM_TYPES.has(f.type) && f.start != null);
  const topo = features.filter((f) => TOPO_TYPES.has(f.type) && f.start != null);
  const signal = features.filter((f) => SIGNAL_TYPES.has(f.type) && f.start != null);
  if (!tm.length && !topo.length) return null;

  const pad = 16, innerW = width - pad * 2;
  const height = 150;
  const midY = 74, memH = 26;                 // the bilayer band
  const outY = midY - memH / 2 - 20;          // extracellular lane
  const inY = midY + memH / 2 + 8;            // cytoplasmic lane
  const x = (p) => pad + ((p - 1) / Math.max(1, proteinLength - 1)) * innerW;

  const kids = [];
  const sided = topo.map((f) => ({ ...f, side: membraneSide(f.description) }));
  const anySide = sided.some((f) => f.side);

  // The bilayer
  kids.push(svgEl('rect', { x: pad, y: midY - memH / 2, width: innerW, height: memH,
                            class: 'mem-bilayer' }));
  // Labels at the right edge: a signal peptide sits at the N-terminus and
  // would otherwise be drawn straight through the left-hand label.
  kids.push(svgEl('text', { x: width - pad - 2, y: outY - 6, class: 'mem-label',
                            'text-anchor': 'end' },
    document.createTextNode(anySide ? 'extracellular' : 'one side (not annotated)')));
  kids.push(svgEl('text', { x: width - pad - 2, y: inY + 24, class: 'mem-label',
                            'text-anchor': 'end' },
    document.createTextNode(anySide ? 'cytoplasmic' : 'other side (not annotated)')));

  // Topological domains, placed by side
  for (const f of sided) {
    const xa = x(f.start), xb = x(f.end ?? f.start);
    const y = f.side === 'out' ? outY : f.side === 'in' ? inY : midY - 4;
    kids.push(svgEl('rect', {
      x: xa, y, width: Math.max(2, xb - xa), height: 12, rx: 2,
      class: `mem-topo mem-${f.side || 'unknown'}${f.hasExperimentalEvidence ? ' feat-exp' : ''}`,
    }, svgEl('title', {}, document.createTextNode(
      `${f.description || 'topological domain'} ${f.start}-${f.end ?? f.start}` +
      `${f.side ? '' : '\nside not stated in the annotation'}` +
      `${f.evidence ? `\nEvidence: ${f.evidence}` : ''}`))));
  }

  // Transmembrane segments, crossing the bilayer
  for (const f of tm) {
    const xa = x(f.start), xb = x(f.end ?? f.start);
    kids.push(svgEl('rect', {
      x: xa, y: midY - memH / 2 - 4, width: Math.max(3, xb - xa), height: memH + 8, rx: 2,
      class: `mem-tm${f.hasExperimentalEvidence ? ' feat-exp' : ''}`,
    }, svgEl('title', {}, document.createTextNode(
      `${f.type} ${f.start}-${f.end ?? f.start}: ${f.description || 'helical'}` +
      `${f.evidence ? `\nEvidence: ${f.evidence}` : ''}`))));
  }

  // Signal peptide, which is cleaved and so is drawn apart from the chain
  for (const f of signal) {
    kids.push(svgEl('rect', {
      x: x(f.start), y: outY - 16, width: Math.max(3, x(f.end ?? f.start) - x(f.start)),
      height: 10, rx: 2, class: 'mem-signal',
    }, svgEl('title', {}, document.createTextNode(
      `signal peptide ${f.start}-${f.end ?? f.start} (cleaved)`))));
  }

  // The variant, in whichever compartment it falls
  if (position) {
    const vx = x(position);
    const inTM = tm.some((f) => position >= f.start && position <= (f.end ?? f.start));
    const dom = sided.find((f) => position >= f.start && position <= (f.end ?? f.start));
    const where = inTM ? 'in a transmembrane segment'
      : dom && dom.side === 'out' ? 'on the extracellular side'
      : dom && dom.side === 'in' ? 'on the cytoplasmic side'
      : dom ? 'in a topological domain whose side is not annotated'
      : 'outside any annotated topological domain';
    kids.push(svgEl('line', { x1: vx, y1: 14, x2: vx, y2: height - 22, class: 'variant-mark' }));
    kids.push(svgEl('circle', { cx: vx, cy: 14, r: 4, class: 'variant-dot' },
      svgEl('title', {}, document.createTextNode(`residue ${position}: ${where}`))));
    kids.push(svgEl('text', { x: vx, y: height - 8, class: 'axis', 'text-anchor': 'middle' },
      document.createTextNode(`${position} \u2014 ${where}`)));
  }

  const svg = svgEl('svg', { viewBox: `0 0 ${width} ${height}`, class: 'track mem-track',
                             role: 'img' }, kids);
  svg.setAttribute('aria-label',
    `Membrane topology over ${proteinLength} residues: ${tm.length} transmembrane ` +
    `segment(s), ${topo.length} topological domain(s)`);
  return svg;
}

/* ------------------------------------------------------------------ */
/* Subcellular localisation                                             */
/* ------------------------------------------------------------------ */

/**
 * Which compartment of the schematic a UniProt location name belongs to.
 * Returns null for a name the schematic does not draw, so it can be listed
 * in words instead of being forced into the nearest box.
 */
export function compartmentOf(name = '') {
  const n = String(name).toLowerCase();
  if (/secreted|extracellular/.test(n)) return 'secreted';
  if (/cell membrane|plasma membrane|cell surface|^membrane$/.test(n)) return 'plasmaMembrane';
  if (/nucleus|nuclear|nucleoplasm|nucleolus/.test(n)) return 'nucleus';
  if (/mitochond/.test(n)) return 'mitochondrion';
  if (/endoplasmic reticulum|sarcoplasmic/.test(n)) return 'er';
  if (/golgi/.test(n)) return 'golgi';
  if (/cytoplasm|cytosol|cytoskeleton/.test(n)) return 'cytoplasm';
  return null;
}

const COMPARTMENT_LABEL = {
  secreted: 'secreted', plasmaMembrane: 'cell membrane', cytoplasm: 'cytoplasm',
  nucleus: 'nucleus', mitochondrion: 'mitochondrion', er: 'ER', golgi: 'Golgi',
};

/**
 * A schematic cell with the annotated compartments highlighted.
 *
 * This says where the PROTEIN is annotated to be, not where the variant puts
 * it: a residue change does not relocate a protein unless something says so.
 * The caption carries that, because a cell diagram beside a variant invites
 * the opposite reading.
 *
 * Returns null when nothing is annotated, rather than an empty cell.
 */
export function localizationFigure(locations, { width = 420 } = {}) {
  if (!locations || !locations.length) return null;
  const hit = new Map();
  const unplaced = [];
  for (const l of locations) {
    const c = compartmentOf(l.location);
    if (c) { if (!hit.has(c) || l.hasExperimentalEvidence) hit.set(c, l); }
    else unplaced.push(l);
  }

  const height = 240;
  const on = (c) => (hit.has(c) ? ' on' : '');
  const kids = [];
  const cx = width / 2 - 10, cy = 112, rx = width / 2 - 70, ry = 80;

  // Every compartment is labelled, whether or not it is annotated. Colour
  // alone carried this before, which left the figure unreadable in grey and
  // told a screen reader nothing.
  const label = (x, y, text, c, anchor = 'middle') =>
    kids.push(svgEl('text', { x, y, 'text-anchor': anchor,
      class: `cell-name${on(c)}` }, document.createTextNode(text)));

  kids.push(svgEl('rect', { x: 0, y: 0, width, height, class: `cell-outside${on('secreted')}` }));
  kids.push(svgEl('ellipse', { cx, cy, rx, ry, class: `cell-body${on('cytoplasm')}` }));
  kids.push(svgEl('ellipse', { cx, cy, rx, ry, fill: 'none',
                               class: `cell-membrane${on('plasmaMembrane')}` }));
  kids.push(svgEl('circle', { cx: cx - 18, cy, r: 34, class: `cell-organelle nucleus${on('nucleus')}` }));
  kids.push(svgEl('ellipse', { cx: cx + 60, cy: cy - 40, rx: 22, ry: 11,
                               class: `cell-organelle mito${on('mitochondrion')}` }));
  kids.push(svgEl('path', { d: `M ${cx - 86} ${cy - 44} q 18 -12 36 0 q 18 12 36 0`,
                            fill: 'none', class: `cell-organelle er${on('er')}` }));
  kids.push(svgEl('path', { d: `M ${cx + 16} ${cy + 50} q 24 -9 48 0 M ${cx + 22} ${cy + 58} q 24 -9 48 0`,
                            fill: 'none', class: `cell-organelle golgi${on('golgi')}` }));

  label(cx - 18, cy + 4, 'nucleus', 'nucleus');
  label(cx + 60, cy - 58, 'mitochondrion', 'mitochondrion');
  label(cx - 50, cy - 54, 'ER', 'er');
  label(cx + 40, cy + 76, 'Golgi', 'golgi');
  label(cx - 18, cy + 64, 'cytoplasm', 'cytoplasm');
  label(width - 6, 30, 'cell membrane', 'plasmaMembrane', 'end');
  label(8, 18, 'extracellular', 'secreted', 'start');

  const named = [...hit.keys()].map((c) => COMPARTMENT_LABEL[c]);
  let ly = height - 10;
  if (unplaced.length) {
    kids.push(svgEl('text', { x: 8, y: ly, class: 'cell-caption muted' },
      document.createTextNode(`not drawn: ${unplaced.map((l) => l.location).join(', ')}`)));
    ly -= 13;
  }
  kids.push(svgEl('text', { x: 8, y: ly, class: 'cell-caption' },
    document.createTextNode(named.length ? `annotated: ${named.join(', ')}`
                                         : 'no drawn compartment is annotated')));

  const svg = svgEl('svg', { viewBox: `0 0 ${width} ${height}`,
                             class: 'track cell-track', role: 'img' }, kids);
  svg.setAttribute('aria-label',
    `Schematic cell. Annotated subcellular locations: ${named.join(', ') || 'none drawn'}` +
    (unplaced.length ? `; also ${unplaced.map((l) => l.location).join(', ')}` : ''));
  return svg;
}

/* ------------------------------------------------------------------ */
/* Features at a residue, as rows rather than one run-on line           */
/* ------------------------------------------------------------------ */

const DBSNP = /dbSNP:(rs\d+)/g;

/**
 * One row per feature, narrowest first.
 *
 * Every feature listed contains the residue, so "contains the variant" marks
 * nothing. What distinguishes them is span: CHAIN 1-393 contains residue 175
 * trivially, DNA BINDING 102-292 says something. Ordering by width puts the
 * informative features at the top, and each row says where in its range the
 * residue falls, so the mutation's place inside the domain is visible rather
 * than inferred from two numbers.
 */
export function featureList(features, { position = null } = {}) {
  if (!features || !features.length) {
    return el('div', { class: 'muted' }, 'none annotated at this residue');
  }
  const span = (f) => (f.end ?? f.start) - (f.start ?? 0);
  const ordered = [...features].sort((a, b) => span(a) - span(b));

  const wrap = el('div', { class: 'featlist' });
  for (const f of ordered) {
    const start = f.start, end = f.end ?? f.start;
    const range = start === end ? `${start}` : `${start}\u2013${end}`;
    const rsids = [...String(f.description || '').matchAll(DBSNP)].map((m) => m[1]);
    const text = String(f.description || '')
      .replace(/;?\s*dbSNP:rs\d+/g, '').replace(/\s+;/g, ';').trim();

    const inside = position != null && start != null && position >= start && position <= end;
    const wide = end > start;
    const row = el('div', {
      class: `featrow feat-${f.group || 'other'}${inside ? ' hit' : ''}` +
             `${inside && wide ? ' hit-wide' : ''}`,
    },
      el('span', { class: 'feattype' }, f.type),
      el('span', { class: 'featrange' }, range),
      el('span', { class: 'featdesc' }, text || '(no description)'));

    // Where in the feature the residue lies, for a feature wide enough for
    // that to mean anything. A bar is easier to read than two numbers.
    if (inside && wide) {
      const frac = (position - start) / (end - start);
      const bar = el('span', { class: 'featwhere', title:
        `residue ${position} of ${start}\u2013${end}` });
      bar.appendChild(el('span', { class: 'featwhere-mark',
        style: `left:${(frac * 100).toFixed(1)}%` }));
      row.appendChild(bar);
      row.appendChild(el('span', { class: 'featpos' },
        `${position - start + 1}/${end - start + 1}`));
    }
    for (const rs of rsids) row.appendChild(el('span', { class: 'featrs' }, rs));
    if (f.hasExperimentalEvidence) {
      row.appendChild(el('span', { class: 'featexp', title: f.evidence || '' }, 'experimental'));
    }
    wrap.appendChild(row);
  }
  return wrap;
}
