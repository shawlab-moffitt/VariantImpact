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
                                junctions = [], title = '', size = 320 }) {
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
             `${jt && !isVar ? ' junction' : ''}${isVar ? ' variant' : ''}`,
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
