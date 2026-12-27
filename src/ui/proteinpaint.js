/**
 * proteinpaint.js — embed St. Jude ProteinPaint to show the mutation
 * landscape of the whole gene.
 *
 * The recurrence counts elsewhere in the report answer "how often is this
 * residue mutated" as a number. This answers it as a picture: every mutation
 * in the cohort laid out along the protein, so a hotspot is obvious next to
 * the domains it sits in.
 *
 * WHAT THIS IS
 * A third-party embed. The script is loaded from proteinpaint.stjude.org and
 * the plot is drawn by their code against their copy of the data; this
 * application neither fetches nor computes any of it. Two consequences the
 * interface states plainly:
 *
 *   1. The gene being viewed is sent to St. Jude. Nothing else about the
 *      session is, but the request happens, so the embed is opt-in and never
 *      loads unless the reader asks for it.
 *   2. The counts shown come from the selected dataset (GDC by default) and
 *      will not match the cBioPortal cohort used elsewhere in the report.
 *      Different cohorts, different denominators; neither is "the" answer.
 */

export const PP_HOST = 'https://proteinpaint.stjude.org';
export const PP_BUNDLE = `${PP_HOST}/bin/proteinpaint.js`;

export const DATASETS = Object.freeze({
  GDC: {
    label: 'GDC (NCI Genomic Data Commons)',
    note: 'harmonised somatic mutations across TCGA and other NCI programmes',
  },
  ClinVar: {
    label: 'ClinVar',
    note: 'submitted clinical interpretations, not a cohort frequency',
  },
});

let bundlePromise = null;

/** Load the ProteinPaint bundle once, on demand. */
export function loadProteinPaint({ host = PP_HOST } = {}) {
  if (bundlePromise) return bundlePromise;
  bundlePromise = new Promise((resolve, reject) => {
    if (typeof window.runproteinpaint === 'function') return resolve(window.runproteinpaint);
    const s = document.createElement('script');
    s.src = `${host}/bin/proteinpaint.js`;
    s.async = true;
    s.onload = () => {
      if (typeof window.runproteinpaint === 'function') resolve(window.runproteinpaint);
      else reject(new Error('ProteinPaint loaded but did not register runproteinpaint'));
    };
    s.onerror = () => reject(new Error(`could not load ProteinPaint from ${host}`));
    document.head.append(s);
  });
  return bundlePromise;
}

/**
 * Build the runproteinpaint configuration. Pure, so it can be tested without
 * a browser or a network.
 *
 * @param {Object} o
 * @param {HTMLElement} o.holder
 * @param {string} o.gene          HGNC symbol
 * @param {string} [o.aaChange]    e.g. "V600E", highlighted when given
 * @param {string} [o.dataset]     key of DATASETS
 * @param {string} [o.genome]      assembly; this application is GRCh38 only
 */
export function buildConfig({ holder, gene, aaChange = null, dataset = 'GDC', genome = 'hg38', host = PP_HOST }) {
  if (!gene) throw new Error('buildConfig: a gene symbol is required');
  if (!DATASETS[dataset]) throw new Error(`buildConfig: unknown dataset "${dataset}"`);
  const cfg = {
    host,
    holder,
    nobox: 1,
    noheader: 1,
    genome,
    gene,
    tracks: [{ type: 'mds3', dslabel: dataset }],
  };
  // Highlighting is best-effort: ProteinPaint ignores an unknown change
  // rather than failing, so a mismatch costs nothing.
  if (aaChange) cfg.hlaachange = aaChange;
  return cfg;
}

/**
 * Render the lollipop plot.
 * @returns {{dataset:string, gene:string, highlighted:string|null}}
 */
export async function renderLollipop(container, opts) {
  const run = await loadProteinPaint({ host: opts.host });
  container.innerHTML = '';
  const cfg = buildConfig({ ...opts, holder: container });
  await run(cfg);
  return { dataset: cfg.tracks[0].dslabel, gene: cfg.gene, highlighted: cfg.hlaachange || null };
}

/** One-letter protein change string for the highlight, or null. */
export function aaChangeOf(change) {
  if (!change?.position || !change.from || !change.to) return null;
  if (change.to === '*') return `${change.from}${change.position}X`;
  return `${change.from}${change.position}${change.to}`;
}
