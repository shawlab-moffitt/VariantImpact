#!/usr/bin/env node
/**
 * build-panel-list.mjs — regenerate data/panels/clinical-panel-genes.json.
 *
 *   node tools/build-panel-list.mjs [--threshold=7] [--min=100] [--max=1000]
 *
 * The gene list is a RULE over published panel definitions, not a curated
 * set: "symbols appearing on at least --threshold of the clinical-scale
 * targeted panels cBioPortal publishes". Stating it as a rule means anyone
 * can re-derive it, disagree with the threshold, and see exactly which
 * panels produced which gene.
 *
 * WHY THE SIZE FILTER
 * cBioPortal publishes panel definitions ranging from a few dozen genes to
 * 4,047. The large ones are research or exome-scale captures; counting them
 * as equal votes inflates membership for genes that no clinical assay
 * actually targets. --min/--max bound the definitions treated as clinical
 * assays. Both bounds are recorded in the output.
 *
 * WHAT THIS FILE IS NOT
 * Panel membership is a statement about what laboratories assay, not about
 * clinical actionability or how well a gene is understood. Nothing
 * downstream should read a high count as evidence of either.
 */
const API = 'https://www.cbioportal.org/api';

const arg = (name, dflt) => {
  const hit = process.argv.find((a) => a.startsWith(`--${name}=`));
  return hit ? Number(hit.split('=')[1]) : dflt;
};

async function getJSON(url, attempts = 4) {
  let last;
  for (let i = 0; i < attempts; i++) {
    try {
      const res = await fetch(url, { headers: { Accept: 'application/json' } });
      if (res.ok) return res.json();
      if (res.status === 404) throw new Error(`404 ${url}`);
      last = new Error(`${res.status} ${res.statusText}`);
    } catch (e) { last = e; }
    await new Promise((r) => setTimeout(r, 1000 * 2 ** i));
  }
  throw last;
}

export async function build({ threshold = 7, min = 100, max = 1000 } = {}) {
  const panels = await getJSON(`${API}/gene-panels`);
  const sizes = {}, sets = {};
  for (const p of panels) {
    const id = p.genePanelId;
    let d;
    try { d = await getJSON(`${API}/gene-panels/${encodeURIComponent(id)}`); }
    catch { continue; }
    const g = [...new Set((d.genes || []).map((x) => x.hugoGeneSymbol).filter(Boolean))];
    if (g.length >= min && g.length <= max) { sizes[id] = g.length; sets[id] = g; }
  }
  const ids = Object.keys(sets).sort();
  if (!ids.length) throw new Error('no panels matched the size filter; refusing to write an empty list');

  const counts = {};
  for (const id of ids) for (const s of sets[id]) counts[s] = (counts[s] || 0) + 1;
  const genes = Object.fromEntries(
    Object.entries(counts).filter(([, n]) => n >= threshold)
      .sort((a, b) => b[1] - a[1] || a[0].localeCompare(b[0])));

  return {
    schemaVersion: 1,
    description:
      'Gene symbols appearing on at least THRESHOLD of the clinical-scale targeted ' +
      'sequencing panels that cBioPortal publishes. Selection is a rule over published ' +
      'panel definitions, not a hand-curated list, so it can be regenerated and audited.',
    selection: {
      source: `cBioPortal gene-panel API, ${API}/gene-panels`,
      retrievedAt: new Date().toISOString(),
      panelFilter: `panels whose definition lists ${min} to ${max} genes, taken as the ` +
        'clinical-assay size range; larger definitions are research or exome-scale and ' +
        'would inflate membership counts',
      panelsConsidered: ids.length,
      threshold,
      thresholdMeaning: 'a symbol is kept when it appears on at least this many of the considered panels',
      note: 'Counts are panel membership, not evidence of clinical actionability. A gene ' +
        'on many panels is widely assayed; that is not the same as being well understood, ' +
        'and this file makes no claim about either.',
    },
    panelSizes: sizes,
    geneCount: Object.keys(genes).length,
    genes,
  };
}

if (import.meta.url === `file://${process.argv[1]}`) {
  const { writeFileSync, mkdirSync } = await import('node:fs');
  const out = await build({ threshold: arg('threshold', 7), min: arg('min', 100), max: arg('max', 1000) });
  mkdirSync('data/panels', { recursive: true });
  writeFileSync('data/panels/clinical-panel-genes.json', JSON.stringify(out, null, 1));
  console.log(`${out.geneCount} genes from ${out.selection.panelsConsidered} panels ` +
    `at threshold ${out.selection.threshold}`);
}
