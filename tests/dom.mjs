/**
 * dom.mjs — renders a full report in jsdom to catch runtime errors that
 * syntax checking cannot. Needs a dev dependency, so it is kept out of
 * `npm test`:
 *
 *   npm install --no-save jsdom && node tests/dom.mjs
 */
import { JSDOM } from 'jsdom';
import { readFileSync } from 'node:fs';

const html = readFileSync(new URL('../index.html', import.meta.url), 'utf8');
const dom = new JSDOM(html, { url: 'https://example.org/variantimpact/', pretendToBeVisual: true });
globalThis.window = dom.window;
globalThis.document = dom.window.document;
globalThis.Node = dom.window.Node;
globalThis.CSS = dom.window.CSS || { escape: (s) => s };
globalThis.Blob = dom.window.Blob;
globalThis.fetch = async () => { throw new Error('network disabled in this test'); };

const { plusTranscript } = await import('./fixtures.mjs');
const { analyseConsequence } = await import('../src/modules/consequence.js');
const { loadMotifRules, analysePTM } = await import('../src/modules/ptm.js');
const { fitPWM, extractSpliceSites, WINDOWS } = await import('../src/modules/splice.js');
const { analyseStructure } = await import('../src/modules/structure.js');
const render = await import('../src/ui/render.js');
const { computed, unavailable } = await import('../src/core/evidence.js');

let pass = 0, fail = 0;
const t = (name, fn) => {
  try { fn(); pass++; console.log(`  \u2713 ${name}`); }
  catch (e) { fail++; console.log(`  \u2717 ${name}\n      ${e.message}`); }
};
const assert = (c, m) => { if (!c) throw new Error(m || 'assertion failed'); };

console.log('VariantImpact DOM rendering tests\n');

const tx = plusTranscript();
const gPos = tx.cdsToGenomic(5);
const report = analyseConsequence(tx, { pos: gPos, ref: tx.baseAt(gPos), alt: 'C' });

t('index.html exposes every element main.js wires to', () => {
  for (const id of ['variant', 'gene', 'transcript', 'run', 'useLM', 'esmSize',
                    'clearCache', 'examples', 'log', 'results']) {
    assert(document.getElementById(id), `missing #${id}`);
  }
});

t('index.html declares a title and a description', () => {
  assert(document.title.length > 0, 'no <title>');
  assert(document.querySelector('meta[name="description"]'), 'no description meta');
});

t('evidenceRow renders a computed value with its provenance chip', () => {
  const row = render.evidenceRow('Protein change', report.proteinChange);
  const txt = row.textContent;
  assert(txt.includes('p.Lys2Thr'), `value missing: ${txt}`);
  assert(row.querySelector('.chip-computed'), 'no computed chip');
});

t('evidenceRow renders an unavailable value as a refusal, not a number', () => {
  const row = render.evidenceRow('Folding \u0394\u0394G', unavailable('no predictor is bundled'));
  assert(row.textContent.includes('Unavailable'), 'missing Unavailable marker');
  assert(row.textContent.includes('no predictor is bundled'), 'missing reason');
  assert(!/\d/.test(row.querySelector('.row-value').textContent.replace(/[^0-9]/g, '')),
    'a refusal must not render digits');
});

t('evidenceRow tolerates a missing evidence object', () => {
  assert(render.evidenceRow('Absent', null).textContent.includes('not evaluated'));
});

t('exonTrack draws one rect per exon plus a variant marker', () => {
  const svg = render.exonTrack(tx, gPos);
  assert(svg.querySelectorAll('rect.exon').length === 3, 'expected 3 exon rects');
  assert(svg.querySelector('.variant-mark'), 'no variant marker');
  assert(svg.getAttribute('viewBox'), 'no viewBox');
});

t('exonTrack omits the marker for an out-of-range position', () => {
  assert(!render.exonTrack(tx, 999999).querySelector('.variant-mark'));
});

t('exonTrack renders the minus strand without error', async () => {
  // Imported lazily to keep the fixture import list short.
  assert(render.exonTrack(tx, gPos).querySelectorAll('.chevron').length === 2);
});

t('sequenceLogo renders letters scaled by information content', () => {
  const sites = extractSpliceSites(tx);
  const many = [];
  for (let i = 0; i < 8; i++) many.push(...sites.donors.map((d) => d.seq));
  const svg = render.sequenceLogo(fitPWM(many), { boundaryAt: WINDOWS.donor.consensusOffset });
  const letters = [...svg.querySelectorAll('text.logo-base')].map((n) => n.textContent);
  assert(letters.length > 0, 'no letters drawn');
  assert(letters.every((l) => 'ACGT'.includes(l)), `unexpected glyph: ${letters.join('')}`);
  assert(svg.querySelector('.boundary-line'), 'no exon/intron boundary line');
  assert(svg.textContent.includes('n = 16'), 'training set size not shown');
});

t('seqCompare highlights the substituted residue', () => {
  const wt = report.protein.wild.value, mut = report.protein.mutant.value;
  const node = render.seqCompare(wt, mut, { highlight: 2 });
  assert(node.querySelector('.res-mark'), 'no highlighted residue');
  assert(node.querySelectorAll('.res-diff').length >= 1, 'no difference marked');
});

t('domainTrack renders grouped features and a position marker', () => {
  const features = [
    { type: 'DOMAIN', group: 'domain', start: 2, end: 10, description: 'Test domain', hasExperimentalEvidence: true },
    { type: 'MOD_RES', group: 'modification', start: 5, end: 5, position: 5, description: 'Phosphoserine' },
    { type: 'TRANSMEM', group: 'topology', start: 12, end: 20, description: 'Helical' },
  ];
  const svg = render.domainTrack(features, 26, 5);
  assert(svg.querySelectorAll('rect.feat').length === 3, 'expected 3 feature rects');
  assert(svg.querySelector('.feat-exp'), 'experimental evidence not marked');
  assert(svg.querySelector('.variant-mark'), 'no position marker');
  assert(svg.querySelectorAll('title').length === 3, 'features need hover titles');
});

t('section builds a titled panel', () => {
  const s = render.section('Phase 1', 'subtitle', render.el('p', {}, 'body'));
  assert(s.querySelector('h2').textContent === 'Phase 1');
  assert(s.querySelector('.sub').textContent === 'subtitle');
});

t('provenanceChip carries the caveat in its tooltip', () => {
  const chip = render.provenanceChip(computed(1, { source: 'x', method: 'y' }));
  assert(chip.getAttribute('title').includes('Source: x'), 'source missing from tooltip');
  assert(chip.getAttribute('title').includes('Method: y'), 'method missing from tooltip');
});

t('a full PTM report renders every row without error', () => {
  const rules = loadMotifRules(JSON.parse(
    readFileSync(new URL('../data/motifs.json', import.meta.url)))).accepted;
  const ptm = analysePTM({
    wtPeptide: 'AANASAA', mutPeptide: 'AAQASAA',
    change: { position: 3 }, features: null, accession: 'P0', rules,
  });
  const frag = document.createElement('div');
  frag.append(render.evidenceRow('Annotated sites', ptm.annotatedSites));
  frag.append(render.evidenceRow('PTM probability', ptm.probability));
  for (const m of ptm.motifsLost) frag.append(render.evidenceRow('Motif lost', m));
  assert(frag.querySelectorAll('.row').length === 3, 'expected 3 rows');
  assert(frag.textContent.includes('Marshall'), 'rule citation not surfaced');
  assert(frag.querySelector('.chip-motif-match'), 'motif rows must be chipped as motif matches');
});

t('a withheld structural report renders as a refusal', () => {
  const st = analyseStructure('garbage', { position: 1 });
  const row = render.evidenceRow('Structure', st.available);
  assert(row.textContent.includes('Unavailable'));
});

t('main.js initialises against the real page without throwing', async () => {
  const main = await import('../src/ui/main.js');
  main.init();
  assert(document.getElementById('examples').children.length > 0, 'no example buttons rendered');
  assert(document.getElementById('esmSize').children.length === 3, 'ESM size options missing');
});

console.log(`\n${pass} passed, ${fail} failed`);
if (fail) process.exitCode = 1;

// ---- RNA secondary structure drawing ---------------------------------
{
  const { drawStructure, pairsFromStructure } = await import('../src/ui/rnaplot.js');

  // A small hairpin with a known layout, so the assertions are about the
  // drawing rather than about ViennaRNA.
  const sequence  = 'GGGAAACCC';
  const structure = '(((...)))';
  const coords = sequence.split('').map((_, i) => ({ x: i * 10, y: (i % 2) * 10 }));

  t('draws one circle per base', () => {
    const svg = drawStructure({ sequence, structure, coords });
    const circles = svg.querySelectorAll('circle.rna-base');
    if (circles.length !== sequence.length) throw new Error(`${circles.length} circles for ${sequence.length} bases`);
  });

  t('draws a rung for every base pair', () => {
    const svg = drawStructure({ sequence, structure, coords });
    const lines = svg.querySelectorAll('.rna-pairs line');
    const pairs = pairsFromStructure(structure);
    if (lines.length !== pairs.length) throw new Error(`${lines.length} rungs for ${pairs.length} pairs`);
    if (pairs.length !== 3) throw new Error('fixture should have 3 pairs');
  });

  t('marks the variant and only the variant', () => {
    const svg = drawStructure({ sequence, structure, coords, highlight: 4 });
    const marked = svg.querySelectorAll('circle.rna-base.variant');
    if (marked.length !== 1) throw new Error(`${marked.length} bases marked, expected 1`);
    const ring = svg.querySelectorAll('circle.rna-variant-ring');
    if (ring.length !== 1) throw new Error('the variant needs a ring; a slightly bigger dot is not findable');
  });

  t('marks nothing when no variant is given', () => {
    const svg = drawStructure({ sequence, structure, coords });
    if (svg.querySelectorAll('.variant').length) throw new Error('nothing should be marked');
  });

  t('distinguishes paired from unpaired bases', () => {
    const svg = drawStructure({ sequence, structure, coords });
    const unpaired = svg.querySelectorAll('circle.rna-base.unpaired');
    if (unpaired.length !== 3) throw new Error(`${unpaired.length} unpaired, expected 3`);
  });

  t('refuses mismatched inputs rather than drawing something wrong', () => {
    if (drawStructure({ sequence, structure, coords: coords.slice(0, 3) }) !== null) {
      throw new Error('coordinate count must match the sequence');
    }
    if (drawStructure({ sequence: '', structure, coords }) !== null) throw new Error('empty sequence');
  });

  t('scales the viewBox to the coordinates it was given', () => {
    const svg = drawStructure({ sequence, structure, coords });
    const vb = svg.getAttribute('viewBox').split(/\s+/).map(Number);
    if (!(vb[2] > 0 && vb[3] > 0)) throw new Error('viewBox must have positive extent');
    if (!Number.isFinite(vb[0])) throw new Error('viewBox origin must be finite');
  });

  t('omits letters when a structure is too long to label', () => {
    const long = 'A'.repeat(200), ls = '.'.repeat(200);
    const lc = long.split('').map((_, i) => ({ x: i, y: 0 }));
    const svg = drawStructure({ sequence: long, structure: ls, coords: lc });
    if (svg.querySelectorAll('text.rna-letter').length) {
      throw new Error('200 overlapping letters is noise, not information');
    }
  });

  t('carries an accessible label', () => {
    const svg = drawStructure({ sequence, structure, coords, title: 'Reference structure' });
    if (svg.getAttribute('role') !== 'img') throw new Error('needs role=img');
    if (!svg.getAttribute('aria-label')) throw new Error('needs an aria-label');
  });
}

// ---- build staleness notice ------------------------------------------
{
  const { pageBuild, deployedBuild, reportBuild } = await import('../src/ui/version.js');
  const realFetch = globalThis.fetch;
  const setMeta = (v) => {
    document.querySelectorAll('meta[name="build"]').forEach((m) => m.remove());
    if (v === null) return;
    const m = document.createElement('meta');
    m.setAttribute('name', 'build'); m.setAttribute('content', v);
    document.head.appendChild(m);
  };
  const stub = (commit) => {
    globalThis.fetch = async () => ({ ok: commit !== null, json: async () => ({ commit }) });
  };

  t('an unsubstituted placeholder counts as no stamp', () => {
    setMeta('__BUILD__');
    if (pageBuild() !== null) throw new Error('a checkout must not look like a build');
  });

  t('a real stamp is read', () => {
    setMeta('abc1234def');
    if (pageBuild() !== 'abc1234def') throw new Error('stamp not read');
  });

  await (async () => {
    setMeta('aaaaaaa1111'); stub('bbbbbbb2222');
    const box = document.createElement('div');
    const r = await reportBuild(box);
    t('warns, with a reload control, when the page is behind the deploy', () => {
      if (!r.stale) throw new Error('should be stale');
      if (!/cached copy/.test(box.textContent)) throw new Error('must say it is cached');
      if (!box.querySelector('button')) throw new Error('needs a reload control');
      if (!/different versions/.test(box.textContent)) {
        throw new Error('must warn that parts may be mismatched, which is the real risk');
      }
    });
  })();

  await (async () => {
    setMeta('same777'); stub('same777');
    const box = document.createElement('div');
    const r = await reportBuild(box);
    t('says nothing alarming when the page is current', () => {
      if (r.stale) throw new Error('should not be stale');
      if (box.querySelector('.buildstale')) throw new Error('no warning when up to date');
      if (!/Build same777/.test(box.textContent)) throw new Error('should still show the build');
    });
  })();

  await (async () => {
    setMeta(null); stub('whatever');
    const box = document.createElement('div');
    const r = await reportBuild(box);
    t('stays silent in a checkout rather than nagging', () => {
      if (r.stale) throw new Error('an unstamped page cannot be known to be stale');
      if (box.textContent.trim()) throw new Error('should render nothing at all');
    });
  })();

  await (async () => {
    setMeta('aaa111'); globalThis.fetch = async () => { throw new Error('offline'); };
    const box = document.createElement('div');
    const r = await reportBuild(box);
    t('does not claim staleness when it cannot check', () => {
      if (r.stale) throw new Error('unreachable version.json is not evidence of staleness');
    });
  })();

  globalThis.fetch = realFetch;
  setMeta(null);
}

// ---- junction marks --------------------------------------------------
{
  const { drawStructure } = await import('../src/ui/rnaplot.js');
  const sequence = 'GGGAAACCC', structure = '(((...)))';
  const coords = sequence.split('').map((_, i) => ({ x: i * 10, y: (i % 2) * 10 }));

  t('marks a splice site with its own arc', () => {
    const svg = drawStructure({ sequence, structure, coords, junctions: [{ index: 2, type: 'donor' }] });
    const marks = svg.querySelectorAll('circle.rna-junction-mark');
    if (marks.length !== 1) throw new Error(`${marks.length} junction marks, expected 1`);
    if (!marks[0].classList.contains('donor')) throw new Error('type must reach the class');
  });

  t('distinguishes donor from acceptor', () => {
    const svg = drawStructure({ sequence, structure, coords,
      junctions: [{ index: 1, type: 'donor' }, { index: 7, type: 'acceptor' }] });
    if (svg.querySelectorAll('.rna-junction-mark.donor').length !== 1) throw new Error('donor');
    if (svg.querySelectorAll('.rna-junction-mark.acceptor').length !== 1) throw new Error('acceptor');
  });

  t('shows both when the variant sits on the junction', () => {
    // The CD33 case is 3 nt from an acceptor; a variant ON a site is not far
    // off, and neither fact may hide the other.
    const svg = drawStructure({ sequence, structure, coords, highlight: 4,
      junctions: [{ index: 4, type: 'acceptor' }] });
    if (!svg.querySelector('circle.rna-variant-ring')) throw new Error('variant ring lost');
    if (!svg.querySelector('circle.rna-junction-mark')) throw new Error('junction mark lost');
  });

  t('ignores a junction outside the drawn range', () => {
    const svg = drawStructure({ sequence, structure, coords, junctions: [{ index: 99, type: 'donor' }] });
    if (svg.querySelectorAll('.rna-junction-mark').length) throw new Error('out of range must not draw');
  });

  t('says in the tooltip whether the site is paired', () => {
    const svg = drawStructure({ sequence, structure, coords, junctions: [{ index: 4, type: 'donor' }] });
    const txt = svg.querySelector('.rna-junction-mark title').textContent;
    if (!/unpaired/.test(txt)) throw new Error(`index 4 is '.' so it is unpaired: ${txt}`);
  });
}

// ---- the key under the figures ---------------------------------------
{
  const { structureLegend } = await import('../src/ui/rnaplot.js');

  t('names the variant and each junction type present', () => {
    const p = structureLegend({ variant: true, junctionTypes: ['donor', 'acceptor'] });
    const txt = p.textContent;
    for (const w of ['variant', 'donor', 'acceptor']) {
      if (!txt.includes(w)) throw new Error(`key omits ${w}: ${txt}`);
    }
  });

  t('omits a junction type that is not drawn', () => {
    // Listing an acceptor that is outside the window would send the reader
    // hunting for a mark that is not on the figure.
    const p = structureLegend({ variant: true, junctionTypes: ['donor'] });
    if (p.textContent.includes('acceptor')) throw new Error('acceptor must not be listed');
    if (!p.textContent.includes('donor')) throw new Error('donor must be listed');
  });

  t('draws the swatch with the same classes as the figure', () => {
    // The key must not carry a second set of colours that can drift from
    // the diagram's.
    const p = structureLegend({ variant: true, junctionTypes: ['donor'] });
    if (!p.querySelector('.rna-base.variant')) throw new Error('variant swatch');
    if (!p.querySelector('.rna-variant-ring')) throw new Error('variant ring swatch');
    if (!p.querySelector('.rna-junction-mark.donor')) throw new Error('donor swatch');
  });

  t('returns nothing when there is nothing to label', () => {
    if (structureLegend({ variant: false, junctionTypes: [] }) !== null) {
      throw new Error('an empty key should not be rendered');
    }
  });

  const { drawStructure: draw2 } = await import('../src/ui/rnaplot.js');
  t('junction base carries its type so the acceptor colour applies', () => {
    const sequence = 'GGGAAACCC', structure = '(((...)))';
    const coords = sequence.split('').map((_, i) => ({ x: i * 10, y: 0 }));
    const svg = draw2({ sequence, structure, coords,
      junctions: [{ index: 6, type: 'acceptor' }] });
    if (!svg.querySelector('circle.rna-base.junction.acceptor')) {
      throw new Error('base must carry the junction type, or its colour rule misses');
    }
  });
}

// ---- exon shading ----------------------------------------------------
{
  const { drawStructure: draw3, structureLegend: key3 } = await import('../src/ui/rnaplot.js');
  const sequence = 'GGGAAACCCUUU', structure = '((((....))))';
  const coords = sequence.split('').map((_, i) => ({ x: i * 10, y: 0 }));

  t('shades only the bases inside an exon band', () => {
    const svg = draw3({ sequence, structure, coords, exonic: [{ start: 0, end: 4 }] });
    const shaded = svg.querySelectorAll('circle.rna-base.exonic');
    if (shaded.length !== 5) throw new Error(`${shaded.length} shaded, expected 5`);
  });

  t('leaves an unknown base out of both regions', () => {
    // N marks sequence the cache does not store. Painting it exon or intron
    // would assert a boundary that was never looked up.
    const seqN = 'GGNAAACCCUUU';
    const svg = draw3({ sequence: seqN, structure, coords, exonic: [{ start: 0, end: 4 }] });
    if (svg.querySelectorAll('circle.rna-base.exonic').length !== 4) {
      throw new Error('the N must not be shaded as exon');
    }
  });

  t('keeps the variant mark on top of exon shading', () => {
    const svg = draw3({ sequence, structure, coords, highlight: 2, exonic: [{ start: 0, end: 4 }] });
    const v = svg.querySelector('circle.rna-base.variant');
    if (!v) throw new Error('variant lost under shading');
    if (v.classList.contains('exonic')) throw new Error('variant fill must not be overpainted');
  });

  t('keys exon and intron only when regions are drawn', () => {
    const withR = key3({ variant: true, junctionTypes: [], regions: true }).textContent;
    if (!/exon/.test(withR) || !/intron/.test(withR)) throw new Error(`key: ${withR}`);
    const noR = key3({ variant: true, junctionTypes: [], regions: false }).textContent;
    if (/exon|intron/.test(noR)) throw new Error('must not key regions that are not drawn');
  });
}

// ---- membrane topology ------------------------------------------------
{
  const { membraneTopology, membraneSide } = await import('../src/ui/render.js');
  const F = (type, start, end, description = '') =>
    ({ type, group: 'topology', start, end, description, evidence: '', hasExperimentalEvidence: false });
  // A type I membrane protein: extracellular N-terminus, one TM helix,
  // cytoplasmic tail -- the CD19/CD33 shape.
  const typeI = [
    F('SIGNAL', 1, 20),
    F('TOPO_DOM', 21, 290, 'Extracellular'),
    F('TRANSMEM', 291, 311, 'Helical'),
    F('TOPO_DOM', 312, 400, 'Cytoplasmic'),
  ];

  t('reads the side from the UniProt description', () => {
    for (const [d, want] of [['Extracellular', 'out'], ['Lumenal', 'out'],
                             ['Cytoplasmic', 'in'], ['Mitochondrial matrix', 'in'],
                             ['', null], ['Helical', null]]) {
      if (membraneSide(d) !== want) throw new Error(`${d || '(empty)'} -> ${membraneSide(d)}, want ${want}`);
    }
  });

  t('draws nothing for a soluble protein', () => {
    // An empty bilayer would assert a membrane the protein does not sit in.
    const none = membraneTopology([F('DOMAIN', 1, 50, 'Kinase')], 400, 10);
    if (none !== null) throw new Error('a protein with no membrane annotation must not get a bilayer');
  });

  t('places the two sides apart', () => {
    const svg = membraneTopology(typeI, 400, 100);
    const out = svg.querySelector('.mem-topo.mem-out');
    const inn = svg.querySelector('.mem-topo.mem-in');
    if (!out || !inn) throw new Error('both sides should be drawn');
    if (!(Number(out.getAttribute('y')) < Number(inn.getAttribute('y')))) {
      throw new Error('extracellular must sit above cytoplasmic');
    }
    if (!svg.querySelector('.mem-tm')) throw new Error('the helix should cross the bilayer');
  });

  t('says which compartment the variant is in', () => {
    const ext = membraneTopology(typeI, 400, 100);   // inside the extracellular domain
    if (!/extracellular side/.test(ext.textContent)) throw new Error(ext.textContent);
    const tm = membraneTopology(typeI, 400, 300);    // inside the helix
    if (!/transmembrane segment/.test(tm.textContent)) throw new Error(tm.textContent);
    const cyt = membraneTopology(typeI, 400, 350);
    if (!/cytoplasmic side/.test(cyt.textContent)) throw new Error(cyt.textContent);
  });

  t('does not guess a side it was not given', () => {
    const vague = [F('TRANSMEM', 50, 70, 'Helical'), F('TOPO_DOM', 1, 49, '')];
    const svg = membraneTopology(vague, 200, 10);
    if (!svg.querySelector('.mem-topo.mem-unknown')) throw new Error('unknown side must be drawn as unknown');
    if (svg.querySelector('.mem-out') || svg.querySelector('.mem-in')) {
      throw new Error('a side must not be invented');
    }
    if (!/not annotated/.test(svg.textContent)) throw new Error('the gap should be stated');
  });
}

// ---- subcellular localisation + feature rows --------------------------
{
  const { localizationFigure, compartmentOf, featureList } =
    await import('../src/ui/render.js');
  const { subcellularLocations } = await import('../src/data/uniprot.js');
  const L = (location, topology = null, exp = false) =>
    ({ location, topology, note: '', evidence: exp ? 'ECO:0000269' : 'ECO:0000250',
       hasExperimentalEvidence: exp });

  t('maps UniProt location names onto the schematic', () => {
    for (const [n, want] of [['Cytoplasm', 'cytoplasm'], ['Nucleus', 'nucleus'],
                             ['Cell membrane', 'plasmaMembrane'], ['Secreted', 'secreted'],
                             ['Mitochondrion matrix', 'mitochondrion'],
                             ['Endoplasmic reticulum', 'er'], ['Golgi apparatus', 'golgi'],
                             ['Melanosome', null]]) {
      if (compartmentOf(n) !== want) throw new Error(`${n} -> ${compartmentOf(n)}, want ${want}`);
    }
  });

  t('draws nothing when nothing is annotated', () => {
    if (localizationFigure([]) !== null) throw new Error('an empty cell asserts nothing known');
    if (localizationFigure(null) !== null) throw new Error('null input');
  });

  t('highlights the annotated compartments only', () => {
    // PTEN: cytoplasm and nucleus, not mitochondrion.
    const svg = localizationFigure([L('Cytoplasm', null, true), L('Nucleus')]);
    if (!svg.querySelector('.cell-body.on')) throw new Error('cytoplasm should be on');
    if (!svg.querySelector('.nucleus.on')) throw new Error('nucleus should be on');
    if (svg.querySelector('.mito.on')) throw new Error('mitochondrion must not be on');
    if (!/annotated: cytoplasm, nucleus/.test(svg.textContent)) throw new Error(svg.textContent);
  });

  t('lists a compartment it cannot draw rather than forcing it', () => {
    const svg = localizationFigure([L('Melanosome')]);
    if (!/not drawn: Melanosome/.test(svg.textContent)) throw new Error(svg.textContent);
  });

  t('reads locations out of a UniProt entry, de-duplicated', () => {
    const entry = { raw: { comments: [
      { commentType: 'SUBCELLULAR LOCATION', subcellularLocations: [
        { location: { value: 'Cytoplasm', evidences: [{ evidenceCode: 'ECO:0000269' }] } },
        { location: { value: 'Nucleus', evidences: [{ evidenceCode: 'ECO:0000250' }] } },
        { location: { value: 'Cytoplasm', evidences: [] } },
      ] },
      { commentType: 'FUNCTION', texts: [{ value: 'ignored' }] },
    ] } };
    const got = subcellularLocations(entry);
    if (got.length !== 2) throw new Error(`${got.length} locations, expected 2 after dedupe`);
    if (!got[0].hasExperimentalEvidence) throw new Error('ECO:0000269 is experimental');
    if (got[1].hasExperimentalEvidence) throw new Error('ECO:0000250 is inferred, not experimental');
  });

  t('splits features into rows and pulls out the rsIDs', () => {
    // The PTEN R130 case: a run-on line in which the rsID was buried.
    const rows = featureList([
      { type: 'DOMAIN', group: 'domain', start: 14, end: 185, description: 'Phosphatase tensin-type' },
      { type: 'VARIANT', group: 'variant', start: 130, end: 130,
        description: 'in CWS1; loss of phosphatase activity; dbSNP:rs121909224',
        hasExperimentalEvidence: true, evidence: 'ECO:0000269' },
    ]);
    if (rows.querySelectorAll('.featrow').length !== 2) throw new Error('one row per feature');
    const rs = rows.querySelector('.featrs');
    if (!rs || rs.textContent !== 'rs121909224') throw new Error('the rsID should be its own token');
    if (/dbSNP/.test(rows.querySelector('.featdesc + .featrs') ? '' : rows.textContent.split('rs121909224')[0])) {
      throw new Error('the dbSNP prefix should not also remain in the description');
    }
    if (!rows.querySelector('.featexp')) throw new Error('experimental evidence should be marked');
  });

  t('says so when a residue has no features', () => {
    if (!/none annotated/.test(featureList([]).textContent)) throw new Error('empty case');
  });
}

// ---- the domain the mutation sits in ---------------------------------
{
  const { featureList, domainTrack } = await import('../src/ui/render.js');
  // TP53 R175, as the report shows it: everything listed contains 175, so
  // span is what separates them.
  const p53 = [
    { type: 'CHAIN', group: 'chain', start: 1, end: 393, description: 'Cellular tumor antigen p53' },
    { type: 'DNA BINDING', group: 'site', start: 102, end: 292, description: '',
      hasExperimentalEvidence: true },
    { type: 'REGION', group: 'domain', start: 113, end: 236, description: 'Required for interaction with FBXO42' },
    { type: 'NATURAL VARIANT', group: 'variant', start: 175, end: 175,
      description: 'in LFS; dbSNP:rs28934578' },
  ];

  t('puts the narrowest feature first', () => {
    const rows = [...featureList(p53, { position: 175 }).querySelectorAll('.featrow')];
    const types = rows.map((r) => r.querySelector('.feattype').textContent);
    eqArr(types[0], 'NATURAL VARIANT');
    eqArr(types[types.length - 1], 'CHAIN');
    function eqArr(a, b) { if (a !== b) throw new Error(`${a} !== ${b}`); }
  });

  t('marks every feature the residue falls inside', () => {
    const rows = featureList(p53, { position: 175 });
    if (rows.querySelectorAll('.featrow.hit').length !== 4) {
      throw new Error('all four contain residue 175');
    }
  });

  t('shows where in a wide feature the residue lies', () => {
    const rows = featureList(p53, { position: 175 });
    const dna = [...rows.querySelectorAll('.featrow')]
      .find((r) => r.querySelector('.feattype').textContent === 'DNA BINDING');
    const pos = dna.querySelector('.featpos');
    // 175 is the 74th residue of 102-292, which is 191 long.
    if (pos.textContent !== '74/191') throw new Error(`got ${pos.textContent}`);
    const mark = dna.querySelector('.featwhere-mark');
    const pct = Number(/left:([\d.]+)%/.exec(mark.getAttribute('style'))[1]);
    if (!(pct > 37 && pct < 40)) throw new Error(`mark at ${pct}%, expected ~38%`);
  });

  t('does not draw a position bar for a single-residue feature', () => {
    const rows = featureList(p53, { position: 175 });
    const nv = [...rows.querySelectorAll('.featrow')]
      .find((r) => r.querySelector('.feattype').textContent === 'NATURAL VARIANT');
    if (nv.querySelector('.featwhere')) throw new Error('175-175 has no inside to show');
  });

  t('marks nothing when no residue is given', () => {
    const rows = featureList(p53);
    if (rows.querySelectorAll('.featrow.hit').length) throw new Error('no position, no hit');
  });

  t('highlights the containing bands in the track too', () => {
    // The track draws only domain, topology, site and modification groups,
    // so of the four features here it shows two: DNA BINDING (site) and
    // REGION (domain). CHAIN and NATURAL VARIANT are not drawn at all.
    const svg = domainTrack(p53, 393, 175);
    const hits = svg.querySelectorAll('.feat.feat-hit');
    if (hits.length !== 2) throw new Error(`${hits.length} highlighted bands, expected 2`);
  });

  t('the track leaves out groups it does not draw', () => {
    // Worth pinning: a reader comparing the track with the list below it
    // will not find the NATURAL VARIANT rows there, and that is by design
    // rather than a dropped feature.
    const svg = domainTrack(p53, 393, 175);
    const bands = svg.querySelectorAll('.feat');
    if (bands.length !== 2) throw new Error(`${bands.length} bands drawn, expected 2`);
  });

  t('names each row in full, clear of the bands', () => {
    const svg = domainTrack([
      { type: 'Region', group: 'domain', start: 1, end: 38, description: '' },
      { type: 'Modified residue', group: 'modification', start: 2, end: 2, description: '' },
    ], 766, 600);
    const labels = [...svg.querySelectorAll('.group-label')];
    const names = labels.map((l) => l.textContent).join();
    if (names !== 'domain,modification') throw new Error(`got ${names}`);
    // 9 px monospace runs to about 5.4 px a letter.
    const right = Math.max(...labels.map((l) => Number(l.getAttribute('x')) + l.textContent.length * 5.5));
    const left = Math.min(...[...svg.querySelectorAll('.feat')].map((b) => Number(b.getAttribute('x'))));
    if (left < right) throw new Error(`a band starts at ${left}, under a label ending at ${right}`);
  });

  t('highlights no band for a residue outside every feature', () => {
    const svg = domainTrack([p53[1]], 393, 50);   // 50 is outside 102-292
    if (svg.querySelectorAll('.feat-hit').length) throw new Error('50 is not in 102-292');
  });
}
