/**
 * rnaplot.js — draw a secondary structure, with the variant marked.
 *
 * WHY DRAW IT AT ALL
 * Dot-bracket is a faithful representation and an unreadable one. Two
 * 400-character strings of brackets tell a reader nothing about what moved,
 * which is the only question they have. The picture is not decoration; it is
 * the difference between a result that can be checked and one that can only
 * be taken on trust.
 *
 * WHERE THE GEOMETRY COMES FROM
 * ViennaRNA's own naview layout, via the same compiled engine that produced
 * the energies. A layout written here would be a different algorithm under
 * the same name, and the picture would drift from the structure the numbers
 * describe.
 *
 * WHAT IT DOES NOT DO
 * It draws the MFE structure. That is one member of an ensemble, not the
 * shape the molecule holds, and a clean diagram invites the opposite
 * conclusion -- so callers are expected to keep the ensemble caveat beside
 * it rather than letting the picture speak alone.
 */

const SVG_NS = 'http://www.w3.org/2000/svg';

const svgEl = (name, attrs = {}) => {
  const e = document.createElementNS(SVG_NS, name);
  for (const [k, v] of Object.entries(attrs)) if (v !== null && v !== undefined) e.setAttribute(k, String(v));
  return e;
};

/** Pair list from dot-bracket. Unbalanced input yields no pairs, not a guess. */
export function pairsFromStructure(structure) {
  const stack = [], pairs = [];
  for (let i = 0; i < structure.length; i++) {
    const c = structure[i];
    if (c === '(') stack.push(i);
    else if (c === ')') {
      const j = stack.pop();
      if (j === undefined) return [];
      pairs.push([j, i]);
    }
  }
  return stack.length ? [] : pairs;
}

/**
 * @param {Object} o
 * @param {string} o.sequence
 * @param {string} o.structure   dot-bracket, same length as sequence
 * @param {Array<{x:number,y:number}>} o.coords  one per base
 * @param {number} [o.highlight] 0-based index of the variant
 * @param {Array<{index:number,type:string}>} [o.junctions] splice sites to mark
 * @param {string} [o.title]
 * @param {number} [o.size]      px for the longer edge
 */
export function drawStructure({ sequence, structure, coords, highlight = -1,
                                junctions = [], exonic = [], title = '', size = 320 }) {
  if (!sequence || !structure || !coords || coords.length !== sequence.length) return null;

  const xs = coords.map((c) => c.x), ys = coords.map((c) => c.y);
  const minX = Math.min(...xs), maxX = Math.max(...xs);
  const minY = Math.min(...ys), maxY = Math.max(...ys);
  const w = Math.max(maxX - minX, 1), h = Math.max(maxY - minY, 1);
  const pad = Math.max(w, h) * 0.08 + 8;

  const svg = svgEl('svg', {
    xmlns: SVG_NS,
    viewBox: `${minX - pad} ${minY - pad} ${w + 2 * pad} ${h + 2 * pad}`,
    width: size, height: Math.round(size * (h + 2 * pad) / (w + 2 * pad)),
    class: 'rnaplot',
    role: 'img',
    'aria-label': title || 'RNA secondary structure',
  });
  if (title) svg.appendChild(svgEl('title')).textContent = title;

  // Backbone first, so pairs and bases sit on top of it.
  const d = coords.map((c, i) => `${i ? 'L' : 'M'}${c.x.toFixed(2)},${c.y.toFixed(2)}`).join(' ');
  svg.appendChild(svgEl('path', { d, class: 'rna-backbone', fill: 'none' }));

  // Base pairs.
  const g = svgEl('g', { class: 'rna-pairs' });
  for (const [i, j] of pairsFromStructure(structure)) {
    g.appendChild(svgEl('line', {
      x1: coords[i].x.toFixed(2), y1: coords[i].y.toFixed(2),
      x2: coords[j].x.toFixed(2), y2: coords[j].y.toFixed(2),
    }));
  }
  svg.appendChild(g);

  // Bases. The scale follows base spacing rather than a fixed radius, so a
  // long structure does not become a solid blob of overlapping circles.
  let spacing = 0;
  for (let i = 1; i < coords.length; i++) {
    spacing += Math.hypot(coords[i].x - coords[i - 1].x, coords[i].y - coords[i - 1].y);
  }
  spacing = coords.length > 1 ? spacing / (coords.length - 1) : 10;
  const r = Math.max(spacing * 0.32, 0.8);
  const showLetters = coords.length <= 120;

  // A base is exonic only where a band says so. An unknown base (N, from a
  // gap in the cached sequence) is in no band, so it is drawn neutral rather
  // than guessed into one side or the other.
  const isExonic = new Array(coords.length).fill(false);
  for (const b of exonic) {
    for (let i = Math.max(0, b.start); i <= Math.min(coords.length - 1, b.end); i++) {
      if ((sequence[i] || 'N').toUpperCase() !== 'N') isExonic[i] = true;
    }
  }

  const junctionAt = new Map(
    junctions.filter((j) => j.index >= 0 && j.index < coords.length)
             .map((j) => [j.index, j.type || 'junction']));

  const bases = svgEl('g', { class: 'rna-bases' });
  coords.forEach((c, i) => {
    const isVar = i === highlight;
    const jt = junctionAt.get(i);
    bases.appendChild(svgEl('circle', {
      cx: c.x.toFixed(2), cy: c.y.toFixed(2),
      r: (isVar ? r * 1.5 : r).toFixed(2),
      class: `rna-base${structure[i] === '.' ? ' unpaired' : ' paired'}` +
             `${isExonic[i] && !isVar ? ' exonic' : ''}` +
             `${jt && !isVar ? ' junction ' + jt : ''}${isVar ? ' variant' : ''}`,
    }));
    // A junction is marked even when the variant sits on it: the variant
    // keeps the filled base and the ring, the junction adds an outer arc, so
    // neither fact is hidden by the other.
    if (jt) {
      const mark = svgEl('circle', {
        cx: c.x.toFixed(2), cy: c.y.toFixed(2), r: (r * 1.9).toFixed(2),
        class: `rna-junction-mark ${jt}`, fill: 'none',
      });
      mark.appendChild(svgEl('title')).textContent =
        `${jt} splice site${structure[i] === '.' ? ', unpaired' : ', base-paired'}`;
      bases.appendChild(mark);
    }
    if (showLetters) {
      const t = svgEl('text', {
        x: c.x.toFixed(2), y: c.y.toFixed(2),
        'font-size': (r * 1.3).toFixed(2),
        class: `rna-letter${isVar ? ' variant' : ''}`,
        'text-anchor': 'middle', 'dominant-baseline': 'central',
      });
      t.textContent = sequence[i];
      bases.appendChild(t);
    }
  });
  svg.appendChild(bases);

  // A ring around the variant, drawn last so nothing covers it. Without this
  // the one position the reader is looking for is a slightly larger dot
  // among four hundred.
  if (highlight >= 0 && highlight < coords.length) {
    const c = coords[highlight];
    svg.appendChild(svgEl('circle', {
      cx: c.x.toFixed(2), cy: c.y.toFixed(2), r: (r * 2.6).toFixed(2),
      class: 'rna-variant-ring', fill: 'none',
    }));
  }
  return svg;
}

/**
 * A key for the marks in a structure diagram. Only the marks actually drawn
 * are listed: a key naming an acceptor that is not in the window would have
 * the reader hunting for something that is not there.
 * @param {object} o
 * @param {boolean} o.variant whether a variant is marked
 * @param {string[]} o.junctionTypes which junction types are marked
 */
export function structureLegend({ variant = true, junctionTypes = [], regions = false } = {}) {
  const items = [];
  if (variant) items.push(['variant', 'variant']);
  if (regions) { items.push(['exonic', 'exon']); items.push(['intronic', 'intron']); }
  for (const t of ['donor', 'acceptor']) {
    if (junctionTypes.includes(t)) items.push([t, `${t} splice site`]);
  }
  if (!items.length) return null;

  const wrap = document.createElement('p');
  wrap.className = 'rna-legend';
  for (const [kind, label] of items) {
    const item = document.createElement('span');
    item.className = 'rna-legend-item';

    const svg = svgEl('svg', { viewBox: '0 0 14 14', class: 'rna-legend-swatch',
                               'aria-hidden': 'true', focusable: 'false' });
    if (kind === 'variant') {
      // Exactly how it is drawn: a filled base inside a ring.
      svg.appendChild(svgEl('circle', { cx: 7, cy: 7, r: 3, class: 'rna-base variant' }));
      svg.appendChild(svgEl('circle', { cx: 7, cy: 7, r: 5.2,
                                        class: 'rna-variant-ring', fill: 'none' }));
    } else if (kind === 'exonic' || kind === 'intronic') {
      svg.appendChild(svgEl('circle', { cx: 7, cy: 7, r: 3.4,
                                        class: `rna-base paired${kind === 'exonic' ? ' exonic' : ''}` }));
    } else {
      svg.appendChild(svgEl('circle', { cx: 7, cy: 7, r: 3,
                                        class: `rna-base junction ${kind}` }));
      svg.appendChild(svgEl('circle', { cx: 7, cy: 7, r: 5.2,
                                        class: `rna-junction-mark ${kind}`, fill: 'none' }));
    }
    item.appendChild(svg);
    item.appendChild(document.createTextNode(label));
    wrap.appendChild(item);
  }
  return wrap;
}
