/**
 * main.js — wires the pipeline to the page.
 */

import { Pipeline } from '../app.js';
import { drawStructure, structureLegend } from './rnaplot.js';
import {
  el, section, evidenceRow, provenanceChip, exonTrack, domainTrack, membraneTopology,
  localizationFigure, featureList,
  sequenceLogo,
  seqCompare, renderStructure,
} from './render.js';
import { PROVENANCE_META, Provenance, isUnavailable, round } from '../core/evidence.js';
import { viewerSelection } from '../modules/structure.js';
import { renderLollipop, aaChangeOf, DATASETS, PP_HOST } from './proteinpaint.js';
import { WINDOWS } from '../modules/splice.js';
import { clearCache } from '../data/http.js';
import { ESM_MODELS } from '../modules/esm.js';

const $ = (id) => document.getElementById(id);

const EXAMPLES = [
  // Both namings in one input: the genomic half states the nucleotide so
  // folding can run, and the protein half is checked against it.
  { label: 'BRAF V600E (chr7:g.140753336A>T)',
    variant: 'BRAF V600E chr7:g.140753336A>T', gene: 'BRAF' },
  { label: 'PTEN R130*', variant: 'PTEN R130*', gene: 'PTEN' },
  { label: 'TP53 R175H', variant: 'TP53 R175H', gene: 'TP53' },
  { label: 'LDLR c.1A>G (start lost)', variant: 'c.1A>G', gene: 'LDLR' },
  { label: 'FGD1 R443H', variant: 'FGD1 R443H', gene: 'FGD1' },
  // A variant whose published effect is on splicing, not on the protein
  // change it also causes. It sits 3 nt inside exon 2, outside the
  // consensus window, so the splicing section says it cannot assess it
  // rather than staying silent.
  { label: 'CD33 rs12459419 (splicing)', variant: 'chr19:g.51225221C>T', gene: 'CD33' },
  { label: 'MAPT +16C>T (hairpin)', variant: 'chr17:g.46010418C>T', gene: 'MAPT' },
  { label: 'MAPT +19C>G (rearranges)', variant: 'chr17:g.46010421C>G', gene: 'MAPT' },
  // Premature stops, written as genomic changes rather than p. notation, so
  // the nucleotide is stated and folding can run. All but AR Q68* lie within
  // 200 nt of a junction; Q68* sits 1414 nt inside AR's 2742 nt first exon,
  // so folding is correctly declined for it and it is here for the NMD
  // long-exon rule instead.
  { label: 'AR Q799* (NMD triggered)', variant: 'chrX:g.67721909C>T', gene: 'AR' },
  { label: 'AR Q68* (long exon, no fold)', variant: 'chrX:g.67545348C>T', gene: 'AR' },
  { label: 'AR R841C (lit. R840C)', variant: 'chrX:g.67722898C>T', gene: 'AR' },
  { label: 'PTEN R130* (NMD)', variant: 'chr10:g.87933147C>T', gene: 'PTEN' },
  { label: 'TP53 R213* (NMD)', variant: 'chr17:g.7674894G>A', gene: 'TP53' },
  { label: 'TP53 K351* (escapes NMD)', variant: 'chr17:g.7670658T>A', gene: 'TP53' },
];

let pipeline = null;
let lastReport = null;

function logStep({ name, status, detail }) {
  const log = $('log');
  let item = log.querySelector(`[data-step="${CSS.escape(name)}"]`);
  const mark = { ok: '\u2713', failed: '\u2717', warning: '!', running: '\u00b7' }[status] || '\u00b7';
  if (!item) {
    item = el('div', { class: 'log-item', 'data-step': name });
    log.append(item);
  }
  item.innerHTML = '';
  item.append(
    el('span', { class: `st-${status}` }, mark),
    el('span', { class: 'log-name' }, name),
    el('span', { class: 'log-detail' }, detail || status)
  );
}

async function populateTranscripts(gene) {
  const sel = $('transcript');
  sel.innerHTML = '';
  sel.append(el('option', { value: '' }, 'auto (MANE / canonical)'));
  for (const t of gene.transcripts) {
    const tags = [t.isMane ? 'MANE' : null, t.isCanonical ? 'canonical' : null, t.biotype]
      .filter(Boolean).join(', ');
    sel.append(el('option', { value: t.id }, `${t.id} — ${tags}`));
  }
  sel.disabled = false;
}

async function run() {
  const variant = $('variant').value.trim();
  const gene = $('gene').value.trim() || null;
  const transcriptId = $('transcript').value || null;
  const runLM = $('useLM').checked;
  const esmSize = $('esmSize').value;

  if (!variant) { $('variant').focus(); return; }

  $('run').disabled = true;
  $('log').innerHTML = '';
  $('results').innerHTML = '';
  $('log').hidden = false;

  pipeline = new Pipeline({ onStep: logStep });
  await pipeline.loadMotifRules(new URL('../../data/motifs.json', import.meta.url).href);

  let report;
  try {
    report = await pipeline.run(variant, {
      gene, transcriptId, runLanguageModel: runLM, esmSize,
      onProgress: (p) => {
        if (p && p.status === 'progress' && p.file && p.total) {
          logStep({
            name: 'language model', status: 'running',
            detail: `downloading ${p.file} — ${Math.round((p.loaded / p.total) * 100)}%`,
          });
        }
      },
    });
  } catch (e) {
    logStep({ name: 'pipeline', status: 'failed', detail: e.message });
    $('results').append(el('div', { class: 'err' }, `Unexpected failure: ${e.message}`));
    $('run').disabled = false;
    return;
  }

  lastReport = report;
  if (report.gene) await populateTranscripts(report.gene);
  renderReport(report);
  $('run').disabled = false;
}

function renderReport(r) {
  const out = $('results');
  out.innerHTML = '';

  if (r.fatal) {
    out.append(section('Analysis stopped', 'The pipeline refused to continue rather than report an uncertain result.',
      el('div', { class: 'err' }, r.fatal)));
    return;
  }

  // ---------- legend ----------
  out.append(section('How to read this report',
    'Every value below carries a provenance tag. Nothing is reported without one, and a quantity with no trustworthy source is shown as Unavailable rather than filled in.',
    el('div', { class: 'legend' },
      Object.values(Provenance).map((p) =>
        el('div', {},
          el('span', { class: `chip chip-${p}`, title: PROVENANCE_META[p].caveat }, PROVENANCE_META[p].label),
          el('span', { class: 'muted' }, ` ${PROVENANCE_META[p].caveat}`))))));

  // ---------- overview ----------
  const tx = r.stages.consequence?.mutantTranscript;
  const c = r.stages.consequence;
  const overview = [];
  overview.push(evidenceRow('Transcript', c?.transcript?.id));
  overview.push(evidenceRow('Exons', c?.transcript?.exonCount));
  overview.push(evidenceRow('Spliced length', c?.transcript?.cdnaLength));
  if (r.variant) {
    overview.push(el('div', { class: 'row' },
      el('div', { class: 'row-label' }, 'Genomic change'),
      el('div', { class: 'row-value' },
        el('span', { class: 'val' },
          `${r.transcriptMeta?.chrom}:g.${r.variant.pos}${r.variant.ref}>${r.variant.alt}`))));
  }
  if (r.dataSource) {
    overview.push(evidenceRow('Reference data', r.dataSource, (v, e) =>
      el('div', {},
        el('span', { class: 'val' },
          `${v.mode} — ${v.assembly}, snapshot ${String(v.retrievedAt).slice(0, 10)}` +
          (v.ageDays !== null && v.ageDays !== undefined
            ? ` (${v.ageDays} day${v.ageDays === 1 ? '' : 's'} old)` : '')),
        e.detail?.staleNote
          ? el('div', { class: 'reason' }, e.detail.staleNote) : null)));
  }
  if (r.translationCheck) overview.push(evidenceRow('Translation cross-check', r.translationCheck));
  if (r.sequenceReconciliation) overview.push(evidenceRow('UniProt agreement', r.sequenceReconciliation));
  out.append(section('Overview', r.gene ? `${r.gene.symbol} — ${r.gene.description || ''}` : null, overview));

  // ---------- Phase 1 ----------
  if (c && !c.error) {
    const body = [];
    body.push(evidenceRow('Consequence', c.consequence, (v) => v.join(', ')));
    if (c.proteinChange) body.push(evidenceRow('Protein change', c.proteinChange));
    body.push(evidenceRow('Location', c.location, (v) =>
      v.region === 'CDS' ? `exon ${v.exonNumber}, CDS position ${v.cdsPos}, residue ${v.protein?.proteinPos}`
      : v.region === 'intron' ? `intron ${v.intronNumber}, offset ${v.intronOffset > 0 ? '+' : ''}${v.intronOffset}`
      : v.region));
    body.push(evidenceRow('Wild-type length', c.protein?.wildLength));
    body.push(evidenceRow('Mutant length', c.protein?.mutantLength));
    if (c.truncation) {
      body.push(evidenceRow('New stop at residue', c.truncation.newStopResidue));
      body.push(evidenceRow('Residues lost', c.truncation.residuesLost));
      body.push(evidenceRow('Distance to last junction', c.truncation.distanceToLastJunction));
      body.push(evidenceRow('NMD geometry', c.truncation.nmdNote));
      body.push(evidenceRow('NMD prediction', c.truncation.nmdPrediction, (v, e) =>
        el('div', {},
          el('div', {}, el('span', { class: `val ${v === 'triggered' ? 'neg' : ''}` }, v)),
          el('ul', { class: 'method' },
            ...(e.detail.rules || []).map((r) => el('li', {}, r))),
          el('div', { class: 'reason' }, e.detail.caveat))));
    }
    if (tx) body.push(exonTrack(tx, r.variant?.pos));
    const wtP = c.protein?.wild?.value, mutP = c.protein?.mutant?.value;
    if (wtP && mutP) {
      body.push(seqCompare(wtP, mutP, { highlight: c.proteinChange?.detail?.position }));
    }
    out.append(section('Phase 1 — Transcript mapping and protein consequence',
      'Deterministic arithmetic on the fetched reference sequence. No prediction is involved.', body));
  }

  // ---------- Phase 2 ----------
  const p2 = [];
  if (r.stages.domains) {
    // One row per feature. Joined into a single line these ran to a
    // paragraph of prose in which the reader had to find the range, the
    // description and the dbSNP id by eye.
    p2.push(evidenceRow('Features at this residue', r.stages.domains,
      (v) => featureList(v, { position: c.proteinChange.detail.position })));
  }
  if (r.stages.allFeatures && r.uniprot && c?.proteinChange) {
    // Membrane topology first, when there is any: the flat feature track puts
    // an extracellular loop, a cytoplasmic tail and a transmembrane helix in
    // one undifferentiated row, and which side of the membrane a residue sits
    // on is the whole question for an antibody or CAR epitope.
    // Where the protein sits in the cell, beside where in the protein the
    // variant sits.
    if (r.stages.localization) {
      p2.push(evidenceRow('Subcellular localisation', r.stages.localization, (v) => {
        const fig = localizationFigure(v);
        return el('div', {},
          fig || el('div', { class: 'muted' }, 'no compartment to draw'),
          el('div', { class: 'method' },
            'Where UniProt annotates the protein, not where this variant puts ' +
            'it: a residue change does not relocate a protein unless something ' +
            'says so. Compartments marked "experimental" have observed ' +
            'evidence; the rest are inferred.'));
      }));
    }
    const memFig = membraneTopology(r.stages.allFeatures, r.uniprot.length,
                                    c.proteinChange.detail.position);
    if (memFig) {
      p2.push(el('div', { class: 'row' },
        el('div', { class: 'row-label' }, 'Membrane topology'),
        el('div', { class: 'row-value' }, memFig,
          el('div', { class: 'method' },
            'Sides are UniProt topological-domain annotations, not a prediction ' +
            'made here. A segment whose annotation does not state a side is ' +
            'drawn on the membrane rather than guessed onto one.'))));
    }
    p2.push(domainTrack(r.stages.allFeatures, r.uniprot.length, c.proteinChange.detail.position));
  }
  const st = r.stages.structure || {};
  if (st.available) p2.push(evidenceRow('Structure', st.available));
  if (st.choice) p2.push(evidenceRow('Structure used', st.choice, (v, e) =>
    el('div', {}, el('span', { class: 'val' }, v),
      el('div', { class: 'reason' }, e.detail.caveat))));
  if (st.residue) p2.push(evidenceRow('Residue in structure', st.residue));
  if (st.confidence) p2.push(evidenceRow(
    st.confidence.value?.experimental ? 'Experiment' : 'Model confidence', st.confidence, (v) =>
      v.experimental
        ? [v.method, v.resolution ? `${v.resolution} \u00c5 resolution` : null,
           `B-factor ${round(v.bFactor, 1)} at this residue`].filter(Boolean).join(', ')
        : `pLDDT ${round(v.plddt, 1)} — ${v.band}`));
  if (st.contacts && isUnavailable(st.contacts)) {
    p2.push(evidenceRow('Contacts within 5 \u00c5', st.contacts));
  } else if (st.contacts) {
    p2.push(evidenceRow('Contacts within 5 \u00c5', st.contacts, (v, e) =>
      `${v.length} residues (${e.detail.nonLocalCount} non-local, ` +
      `${e.detail.localCount} backbone-adjacent)`));
    if (st.nonLocalContacts) {
      p2.push(evidenceRow('Non-local contacts', st.nonLocalContacts, (v) =>
        v.length ? `${v.length} residues more than two positions away in sequence`
                 : 'none \u2014 every contact at this residue is a sequence neighbour'));
    }
    if (v2(st.contacts).length) {
      p2.push(el('table', { class: 'data' },
        el('thead', {}, el('tr', {},
          ['Residue', 'Distance (\u00c5)', 'Sequence gap', 'Atom pair'].map((h) => el('th', {}, h)))),
        el('tbody', {}, v2(st.contacts).slice(0, 12).map((ct) =>
          el('tr', { class: ct.isLocal ? 'muted' : null },
            el('td', {}, `${ct.resName}${ct.resSeq}`),
            el('td', {}, round(ct.distance, 2)),
            el('td', {}, ct.isLocal ? `${ct.separation} (adjacent)` : String(ct.separation)),
            el('td', {}, ct.atomPair.join(' \u2013 ')))))));
    }
  }
  if (st.neighbourCount) p2.push(evidenceRow('Neighbour count (10 \u00c5)', st.neighbourCount));
  if (st.variantStructures) p2.push(evidenceRow('Structures of the variant', st.variantStructures, (v) =>
    el('div', {}, v.slice(0, 8).map((x) =>
      el('a', { href: `https://www.rcsb.org/structure/${x.id}`, target: '_blank', rel: 'noopener', class: 'val' },
        `${x.id}${x.resolution ? ` (${x.resolution} \u00c5)` : ''}  `)),
      v.length > 8 ? el('span', { class: 'muted' }, `and ${v.length - 8} more`) : null)));
  if (st.ddG) p2.push(evidenceRow('Folding stability \u0394\u0394G', st.ddG));
  if (st.surfaceExpression) p2.push(evidenceRow('Surface expression', st.surfaceExpression));
  if (r.structureText) {
    p2.push(el('div', { id: 'viewer' }));
    const sel = viewerSelection(st);
    const variantRes = sel.find((x) => x.role === 'variant');
    p2.push(el('div', { class: 'examples' },
      el('button', {
        onclick: async (ev) => {
          ev.target.disabled = true; ev.target.textContent = 'loading viewer\u2026';
          try {
            const res = await renderStructure($('viewer'), r.structureText, sel,
              { label: r.structureMeta?.entryId || 'structure' });
            ev.target.replaceWith(el('div', { class: 'method' },
              res.variantResidue
                ? `Marked: residue ${res.variantResidue} (the substituted position, shown ` +
                  `as spheres and sticks) and its ${res.contactCount} contacting residues. ` +
                  `The camera is focused on the variant; drag to rotate, scroll to zoom, ` +
                  `and use the icons at the right to reset the view or take a snapshot.`
                : 'Structure loaded; no residue could be marked.'));
          } catch (e2) { ev.target.textContent = `viewer failed: ${e2.message}`; }
        },
      }, variantRes
          ? `Load 3D viewer and mark residue ${variantRes.resSeq} (Mol*, ~3 MB)`
          : 'Load 3D viewer (Mol*, ~3 MB)')));
  }
  out.append(section('Phase 2 — Protein domains and 3D structure',
    'Annotations are copied from UniProt. Geometry is measured on an experimental structure when one resolves this residue, and on an AlphaFold prediction otherwise. Folding stability and surface expression are refused because no benchmarked predictor is bundled.',
    p2));

  // ---------- Phase 3 ----------
  const p3 = [];
  const ptm = r.stages.ptm || {};
  p3.push(evidenceRow('Annotated modification sites', ptm.annotatedSites, (v, e) =>
    el('div', {},
      el('span', { class: 'val' },
        v.direct.length ? `${v.direct.length} annotated modification(s) at this residue`
                        : `none at this residue; ${v.nearby.length} within 5 residues`),
      el('div', { class: 'method' }, e.detail.interpretation),
      v.direct.length ? el('table', { class: 'data' },
        el('thead', {}, el('tr', {}, ['Type', 'Position', 'Description', 'Evidence'].map((h) => el('th', {}, h)))),
        el('tbody', {}, v.direct.map((f) => el('tr', {},
          el('td', {}, f.type), el('td', {}, f.position),
          el('td', { class: 'txt' }, f.description || '\u2014'),
          el('td', {}, f.evidence || '\u2014'))))) : null)));
  if (ptm.motifSummary) p3.push(evidenceRow('Motif rules applied', ptm.motifSummary, (v) =>
    `${v.rulesApplied} cited rule(s); ${v.lost} lost, ${v.gained} gained`));
  for (const m of (ptm.motifsLost || [])) p3.push(evidenceRow('Motif lost', m));
  for (const m of (ptm.motifsGained || [])) p3.push(evidenceRow('Motif gained', m));
  if (ptm.probability) p3.push(evidenceRow('PTM probability', ptm.probability));
  out.append(section('Phase 3 — Post-translational modification',
    'Annotated sites come from UniProt and need no model. Motif matches are sequence patterns only: a match is not evidence that the modification occurs, and a probability is refused outright.',
    p3));

  // ---------- Phase 4 ----------
  const p4 = [];
  if (r.stages.spliceProximity) {
    p4.push(evidenceRow('Distance to nearest junction', r.stages.spliceProximity, (v, e) =>
      el('div', {},
        el('span', { class: `val ${v.assessable === false ? 'neg' : ''}` },
          v.nearestJunction
            ? `${v.distance} nt from the ${v.nearestJunction.type} site of exon ${v.nearestJunction.exonNumber}`
            : 'single-exon transcript'),
        el('div', { class: 'method' }, e.detail.interpretation),
        e.detail.warning ? el('div', { class: 'reason' }, e.detail.warning) : null)));
  }
  const models = r.stages.spliceModels || {};
  p4.push(evidenceRow('Donor model', models.donor, (v, e) =>
    el('div', {},
      el('span', { class: 'val' }, `PWM over ${v.length} nt, consensus ${v.consensus}`),
      el('div', { class: 'method' }, e.method),
      sequenceLogo(v, { boundaryAt: WINDOWS.donor.consensusOffset }))));
  p4.push(evidenceRow('Acceptor model', models.acceptor, (v, e) =>
    el('div', {},
      el('span', { class: 'val' }, `PWM over ${v.length} nt, consensus ${v.consensus}`),
      el('div', { class: 'method' }, e.method),
      sequenceLogo(v, { boundaryAt: WINDOWS.acceptor.consensusOffset }))));

  const auth = r.stages.spliceAuthentic || [];
  if (auth.length) {
    for (const a of auth) {
      p4.push(el('div', { class: 'row' },
        el('div', { class: 'row-label' }, `Authentic ${a.kind}, exon ${a.exonNumber}`),
        el('div', { class: 'row-value' },
          a.score ? el('div', {}, el('span', { class: 'unavailable' }, 'Unavailable'),
            el('div', { class: 'reason' }, a.score.reason))
          : el('div', {},
              el('div', { class: 'seqcmp' },
                el('div', { class: 'seqrow' }, el('span', { class: 'seqlab' }, 'WT'), el('code', {}, a.wtSeq.value)),
                el('div', { class: 'seqrow' }, el('span', { class: 'seqlab' }, 'Mut'), el('code', {}, a.mutSeq.value))),
              el('span', {
                class: `val ${a.delta.value < 0 ? 'neg' : 'pos'}`,
              }, `${round(a.wtScore.value, 2)} \u2192 ${round(a.mutScore.value, 2)} bits ` +
                 `(\u0394 ${a.delta.value > 0 ? '+' : ''}${round(a.delta.value, 2)})`),
              provenanceChip(a.delta),
              el('div', { class: 'method' }, a.canonicalDinucleotide.value),
              el('div', { class: 'method' }, a.delta.method)))));
    }
  } else {
    p4.push(el('div', { class: 'row' },
      el('div', { class: 'row-label' }, 'Authentic sites'),
      el('div', { class: 'row-value muted' },
        'the variant does not fall within the scored window of any annotated splice site')));
  }

  for (const kind of ['donor', 'acceptor']) {
    const cry = r.stages.spliceCryptic?.[kind];
    if (!cry) continue;
    p4.push(evidenceRow(`Candidate cryptic ${kind}s`, cry, (v, e) =>
      v.length === 0 ? el('span', { class: 'val' }, 'none above the calibrated threshold')
      : el('div', {},
          el('div', { class: 'method' }, e.method),
          el('table', { class: 'data' },
            el('thead', {}, el('tr', {}, ['Position', 'Window', 'WT', 'Mut', 'Gain'].map((h) => el('th', {}, h)))),
            el('tbody', {}, v.slice(0, 6).map((h) => el('tr', {},
              el('td', {}, h.genomicPos),
              el('td', {}, h.window),
              el('td', {}, round(h.wtScore, 2)),
              el('td', {}, round(h.mutScore, 2)),
              el('td', { class: 'pos' }, `+${round(h.gain, 2)}`))))))));
  }
  if (r.stages.spliceDeepModel) {
    p4.push(evidenceRow('Deep-learning splice score', r.stages.spliceDeepModel, (v, e) =>
      el('div', {},
        e.detail.belowThreshold
          ? el('div', {},
              el('span', { class: 'val pos' }, 'scored \u2014 no appreciable effect predicted'),
              el('div', { class: 'method' }, e.detail.interpretation))
          : el('div', {},
              el('span', { class: `val ${v >= 0.5 ? 'neg' : ''}` },
                `${v.toFixed(2)} — ${e.detail.top.kind} (${e.detail.band})`),
              el('div', { class: 'method' }, e.detail.interpretation),
              el('table', { class: 'data' },
                el('thead', {}, el('tr', {}, ['Event', 'Delta', 'Offset (nt)'].map((h) => el('th', {}, h)))),
                el('tbody', {}, e.detail.all.map((x) => el('tr',
                  { class: x.delta >= 0.2 ? null : 'muted' },
                  el('td', {}, x.kind), el('td', {}, x.delta.toFixed(2)),
                  el('td', {}, x.offset)))))),
        el('div', { class: 'reason' }, e.detail.caveat))));
  }
  if (r.stages.rnaFolding) {
    p4.push(evidenceRow('Pre-mRNA folding change', r.stages.rnaFolding, (v, e) =>
      el('div', {},
        el('div', {},
          el('span', { class: `val ${v < 0 ? 'neg' : v > 0 ? 'pos' : ''}` },
            `${v >= 0 ? '+' : ''}${v.toFixed(2)} kcal/mol`),
          el('span', { class: 'method' },
            ` over \u00b1${e.detail.quotedWindow} nt — ${e.detail.interpretation}`)),

        // Every window, because the quoted one is a choice and the reader
        // should see what the others said.
        el('table', { class: 'data' },
          el('thead', {}, el('tr', {},
            ['Window', 'Reference', 'Alternate', '\u0394\u0394G', 'Pairs moved'].map((h) => el('th', {}, h)))),
          el('tbody', {}, e.detail.windows.map((w) => el('tr',
            { class: w.flank === e.detail.quotedWindow ? 'hit' : null },
            el('td', {}, `\u00b1${w.flank}${w.truncated ? ' (short)' : ''}`),
            el('td', {}, w.referenceMfe.toFixed(2)),
            el('td', {}, w.alternateMfe.toFixed(2)),
            el('td', {}, `${w.ddG >= 0 ? '+' : ''}${w.ddG.toFixed(2)}`),
            el('td', {}, w.pairsChanged === null ? '\u2014' : String(w.pairsChanged)))))),

        // Draw the structures when the engine can lay them out, and fall
        // back to dot-bracket when it cannot. Two walls of brackets are a
        // faithful representation of nothing a reader can use; the variant's
        // position in them is exactly what they are trying to find.
        (() => {
          const Ls = e.detail.layouts && e.detail.layouts.length
            ? e.detail.layouts
            : (e.detail.layout ? [e.detail.layout] : []);
          if (Ls.length) {
            const panel = (L, side, label) => {
              const svg = drawStructure({
                sequence: L[side].sequence,
                structure: L[side].structure,
                coords: L[side].coords,
                highlight: L.variantIndex,
                junctions: L.junctions || [],
                exonic: L.exonic || [],
                title: `${label} structure at \u00b1${L.flank} nt, variant marked`,
                size: 300,
              });
              const box = el('figure', { class: 'rnafig' },
                el('figcaption', {}, label));
              if (svg) box.appendChild(svg);
              return box;
            };

            const box = el('div', {});
            // One row per window. Showing all three is the point: they
            // disagree about the size of the change, and a single picture
            // beside a table of three numbers reads as the structure.
            for (const L of Ls) {
              const dd = Number.isFinite(L.ddG) ? ` \u2014 \u0394\u0394G ${L.ddG.toFixed(2)} kcal/mol` : '';
              box.appendChild(el('p', { class: 'rnafigs-head' },
                `\u00b1${L.flank} nt${dd}`));
              box.appendChild(el('div', { class: 'rnafigs' },
                panel(L, 'reference', 'Reference'), panel(L, 'alternate', 'Alternate')));
            }

            // The key goes directly under the figures, not inside the caveat
            // below: a reader looking at a coloured mark should not have to
            // read a paragraph to learn what it is.
            const any = Ls[0];
            const key = structureLegend({
              variant: any.variantIndex >= 0,
              junctionTypes: [...new Set(Ls.flatMap((L) => (L.junctions || []).map((j) => j.type)))],
              regions: Ls.some((L) => (L.exonic || []).length > 0),
            });
            if (key) box.appendChild(key);
            box.appendChild(el('div', { class: 'method' },
              'Minimum free energy structure only. That is one member of an ' +
              'ensemble, not the shape the molecule holds \u2014 a clean diagram ' +
              'invites the opposite conclusion. The windows are nested views of ' +
              'the same site, not three independent estimates of one structure.'));
            return box;
          }
          const w = e.detail.windows.find((x) => x.flank === e.detail.quotedWindow)
                 || e.detail.windows[0];
          return el('div', { class: 'seqcmp' },
            el('div', {}, el('span', { class: 'lbl' }, 'ref '), el('code', {}, w.referenceStructure)),
            el('div', {}, el('span', { class: 'lbl' }, 'alt '), el('code', {}, w.alternateStructure)));
        })(),

        e.detail.windowWarning ? el('div', { class: 'reason' }, e.detail.windowWarning) : null,
        e.detail.truncationNote ? el('div', { class: 'reason' }, e.detail.truncationNote) : null,
        el('div', { class: 'reason' }, e.detail.caveat))));
  }
  if (r.stages.spliceOnnx) p4.push(evidenceRow('In-browser splice model', r.stages.spliceOnnx));

  out.append(section('Phase 4 — Splicing',
    'A position weight matrix fitted here from real annotated splice sites, with its training set size and matrix shown. This is a consensus model, not SpliceAI: it reports whether a motif got weaker, never whether an exon is skipped.',
    p4));

  // ---------- pathogenicity and curated knowledge ----------
  const p5a = [];
  p5a.push(evidenceRow('Curated variants at this residue', r.stages.curatedVariants, (v, e) =>
    el('div', {},
      el('div', { class: 'method' }, e.detail.interpretation),
      ...v.map((rec) => el('div', { class: 'seqcmp' },
        el('div', {},
          el('span', { class: 'val' },
            `${rec.from}${rec.position}${rec.to.join('/')}`),
          rec.isThisVariant
            ? el('span', { class: 'chip chip-annotated' }, 'this variant') : null,
          rec.dbSnp ? el('span', { class: 'method' }, ` ${rec.dbSnp}`) : null),
        el('div', { class: 'reason' }, rec.description),
        rec.citations.length
          ? el('ul', { class: 'sources' }, rec.citations.map((c) =>
              el('li', {}, el('a', { href: c.url, target: '_blank', rel: 'noopener' },
                c.title ? `${c.title}` : `PMID ${c.pmid}`),
                c.journal ? el('span', { class: 'muted' }, ` — ${c.journal}${c.year ? ' ' + c.year : ''}`) : null)))
          : el('div', { class: 'muted' }, 'no citation recorded for this record'))))));

  p5a.push(evidenceRow('AlphaMissense score', r.stages.alphaMissense, (v, e) =>
    el('div', {},
      el('span', { class: `val ${v >= 0.564 ? 'neg' : 'pos'}` },
        `${round(v, 4)} — ${e.detail.classLabel}`),
      el('div', { class: 'method' }, e.detail.classNote),
      r.stages.curatedVariants?.detail?.exactMatch
        ? el('div', { class: 'reason' },
            'UniProt curates this exact substitution above. Weigh that before this score.') : null,
      el('div', { class: 'reason' }, e.detail.caveat),
      el('div', { class: 'method' }, `Licence: ${e.detail.licence}`))));

  if (r.stages.proteinPredictorCaveat) {
    p5a.push(el('div', { class: 'row' },
      el('div', { class: 'row-label' }, 'Read that score with care'),
      el('div', { class: 'row-value' },
        el('span', { class: 'unavailable' }, 'Caveat'),
        el('div', { class: 'reason' }, r.stages.proteinPredictorCaveat))));
  }

  const scan = r.stages.alphaMissenseScan;
  if (Array.isArray(scan) && scan.length) {
    p5a.push(el('div', { class: 'row' },
      el('div', { class: 'row-label' }, 'All substitutions here'),
      el('div', { class: 'row-value' },
        el('div', { class: 'method' },
          'Every substitution AlphaMissense scores at this residue, worst first. ' +
          'A position where most changes score high is intolerant; one where ' +
          'only this change does is more specific.'),
        el('table', { class: 'data' },
          el('thead', {}, el('tr', {}, ['Substitution', 'Score', 'Class'].map((h) => el('th', {}, h)))),
          el('tbody', {}, scan.slice(0, 8).map((x) => el('tr', {},
            el('td', {}, x.to), el('td', {}, round(x.score, 3)), el('td', {}, x.cls))))))));
  }

  p5a.push(evidenceRow('Predicted mutant structure', r.stages.predictedMutantStructure));

  p5a.push(evidenceRow('Recurrence in sequenced tumours', r.stages.recurrence, (v, e) =>
    el('div', {},
      el('span', { class: `val ${v.residueSamples > 0 ? 'neg' : ''}` },
        v.cohortSize
          ? `${v.residueSamples} of ${v.cohortSize.toLocaleString()} samples ` +
            `(${v.percentOfCohort.toFixed(2)}%) mutated at residue ` +
            `${v.exactChange.replace(/^[A-Z]|[A-Z]$/g, '')}`
          : `${v.residueSamples} sample(s) at this residue`),
      el('div', { class: 'method' }, e.detail.interpretation),
      el('div', { class: 'reason' }, e.detail.warning),
      el('div', { class: 'method' }, `Cohort: ${e.detail.cohortCaveat}`),
      v.otherChangesHere.length
        ? el('div', { class: 'method' },
            'Other changes at this residue in the cohort: ' +
            v.otherChangesHere.map((c) => `${c.change} (${c.samples})`).join(', '))
        : null)));

  const hs = r.stages.hotspots;
  if (hs && !isUnavailable(hs) && Array.isArray(hs.value) && hs.value.length) {
    p5a.push(el('div', { class: 'row' },
      el('div', { class: 'row-label' }, 'Most mutated residues'),
      el('div', { class: 'row-value' },
        el('div', { class: 'method' }, hs.method),
        el('table', { class: 'data' },
          el('thead', {}, el('tr', {}, ['Residue', 'Samples'].map((h) => el('th', {}, h)))),
          el('tbody', {}, hs.value.map((x) => el('tr',
            { class: x.position === r.stages.consequence?.proteinChange?.detail?.position ? null : 'muted' },
            el('td', {}, x.position), el('td', {}, x.samples))))),
        provenanceChip(hs))));
  }

  p5a.push(evidenceRow('Population frequency (gnomAD)', r.stages.population, (v, e) =>
    el('div', {},
      el('span', { class: `val ${v.band === 'common' ? 'pos' : ''}` },
        v.observed
          ? `${v.af.toExponential(2)} — ${v.band} (${v.ac} of ${v.an.toLocaleString()} alleles)`
          : 'not observed in gnomAD'),
      v.rsids?.length ? el('div', { class: 'method' }, `dbSNP: ${v.rsids.join(', ')}`) : null,
      el('div', { class: 'method' }, e.detail.interpretation),
      el('div', { class: 'reason' }, e.detail.asymmetry))));

  p5a.push(evidenceRow('Gene-level constraint', r.stages.constraint, (v, e) =>
    el('div', {},
      el('span', { class: 'val' }, e.detail.interpretation),
      el('div', { class: 'method' }, e.detail.scope))));

  if (r.stages.searchLinks) {
    p5a.push(evidenceRow('Look it up yourself', r.stages.searchLinks, (v, e) =>
      el('div', {},
        el('div', { class: 'method' }, e.method),
        el('div', { class: 'examples' }, v.map((l) =>
          el('a', { href: l.url, target: '_blank', rel: 'noopener', class: 'val' }, l.name + '  '))))));
  }

  out.append(section('Pathogenicity and published evidence',
    'Curated evidence comes first: UniProt\u2019s own annotations with the papers its curators cited, not a keyword search. AlphaMissense is a benchmarked model and is reported as such.',
    p5a));

  // ---------- mutation landscape (third-party embed) ----------
  const geneSym = r.gene?.symbol || r.transcriptMeta?.displayName || null;
  const aaChange = aaChangeOf(r.stages.consequence?.proteinChange?.detail);
  if (geneSym) {
    const ppBody = [];
    ppBody.push(el('div', { class: 'row' },
      el('div', { class: 'row-label' }, 'What this shows'),
      el('div', { class: 'row-value' },
        el('span', { class: 'val' },
          'Every mutation in the chosen cohort, laid out along the protein'),
        el('div', { class: 'method' },
          'Drawn by ProteinPaint at St. Jude from their copy of the data. ' +
          'Nothing here is fetched or computed by this application, so it is ' +
          'not tagged with a provenance class of its own \u2014 treat it as an ' +
          'external viewer.'),
        el('div', { class: 'reason' },
          'Loading it sends the gene symbol to ' + PP_HOST + '. Nothing else ' +
          'about this session is sent, but the request does happen, so it ' +
          'only loads when you ask. Counts here come from a different cohort ' +
          'than the recurrence figures above and will not match them.'))));

    const sel = el('select', { class: 'esm-select' },
      ...Object.entries(DATASETS).map(([k, v]) => el('option', { value: k }, v.label)));
    const holder = el('div', {
      id: 'pp-holder',
      style: 'min-height:0;background:#fff;border-radius:6px;overflow:auto',
    });
    const status = el('div', { class: 'method' });

    const load = async (btn) => {
      btn.disabled = true;
      const ds = sel.value;
      status.textContent = `loading ${DATASETS[ds].label} \u2026 (a few MB from ${PP_HOST})`;
      holder.style.minHeight = '420px';
      try {
        const res = await renderLollipop(holder, { gene: geneSym, aaChange, dataset: ds });
        status.textContent =
          `${DATASETS[ds].label} \u2014 ${DATASETS[ds].note}.` +
          (res.highlighted ? ` Highlight requested for ${res.highlighted}.` : '');
        btn.textContent = 'Reload';
        btn.disabled = false;
      } catch (e) {
        status.textContent = `ProteinPaint failed to load: ${e.message}`;
        holder.style.minHeight = '0';
        btn.disabled = false;
      }
    };

    ppBody.push(el('div', { class: 'opts' },
      sel,
      el('button', { onclick: (ev) => load(ev.target) },
        aaChange ? `Show ${geneSym} mutations and mark ${aaChange}` : `Show ${geneSym} mutations`),
      el('a', { href: PP_HOST, target: '_blank', rel: 'noopener', class: 'muted' }, 'about ProteinPaint')));
    ppBody.push(status);
    ppBody.push(holder);

    out.append(section('Mutation landscape across the gene',
      'An external view from ProteinPaint (St. Jude), showing where this residue sits among every mutation reported in the cohort.',
      ppBody));
  }

  // ---------- language model ----------
  const lm = r.stages.languageModel;
  const p5 = [evidenceRow('ESM-2 masked-marginal score', lm, (v, e) =>
    el('div', {},
      el('span', { class: `val ${v < 0 ? 'neg' : 'pos'}` }, `${v > 0 ? '+' : ''}${round(v, 3)}`),
      el('div', { class: 'method' }, e.detail.interpretation),
      el('div', { class: 'method' }, e.detail.caveat),
      el('table', { class: 'data' },
        el('thead', {}, el('tr', {}, ['Residue', 'Model probability'].map((h) => el('th', {}, h)))),
        el('tbody', {}, e.detail.topPredictions.map((t) => el('tr', {},
          el('td', {}, t.residue), el('td', {}, `${(t.prob * 100).toFixed(1)}%`)))))))];
  out.append(section('Protein language model (optional)',
    'ESM-2 run entirely in this browser through Transformers.js. Uncalibrated and thresholdless — a weak prior, not a pathogenicity call.',
    p5));

  // ---------- sources ----------
  if (r.sources?.length) {
    out.append(section('Sources', 'Every external record this report drew on.',
      el('ul', { class: 'sources' }, r.sources.map((s) =>
        el('li', {}, el('span', { class: `chip chip-${s.provenance}` },
          PROVENANCE_META[s.provenance].label), ' ', s.source)))));
  }

  out.append(section('Raw report', 'The complete evidence tree, for inspection or export.',
    el('details', { class: 'raw' },
      el('summary', {}, 'Show JSON'),
      el('pre', {}, JSON.stringify(r, (k, v) =>
        (k === 'structureText' || k === 'genomicSeq' || k === 'mutantTranscript' || k === 'allFeatures' || k === 'raw')
          ? '[omitted for brevity]' : v, 2))),
    el('div', { class: 'examples' },
      el('button', {
        onclick: () => {
          const blob = new Blob([JSON.stringify(r, (k, v) =>
            (k === 'structureText' || k === 'genomicSeq' || k === 'mutantTranscript' || k === 'raw') ? undefined : v, 2)],
            { type: 'application/json' });
          const a = document.createElement('a');
          a.href = URL.createObjectURL(blob);
          a.download = `variantimpact_${(r.input || 'report').replace(/[^\w.-]+/g, '_')}.json`;
          a.click();
        },
      }, 'Download report as JSON'))));
}

const v2 = (e) => (e && Array.isArray(e.value) ? e.value : []);

export function init() {
  $('run').addEventListener('click', run);
  $('variant').addEventListener('keydown', (e) => { if (e.key === 'Enter') run(); });
  $('clearCache').addEventListener('click', async () => {
    await clearCache();
    $('clearCache').textContent = 'cache cleared';
    setTimeout(() => { $('clearCache').textContent = 'Clear cached reference data'; }, 1600);
  });

  const useLM = $('useLM');
  const sel = $('esmSize');
  sel.disabled = !useLM.checked;
  useLM.addEventListener('change', () => { sel.disabled = !useLM.checked; });
  for (const [k, m] of Object.entries(ESM_MODELS)) {
    sel.append(el('option', { value: k }, `ESM-2 ${m.params} (~${m.approxDownloadMB} MB) — ${m.note}`));
  }

  const ex = $('examples');
  for (const e of EXAMPLES) {
    ex.append(el('button', {
      onclick: () => { $('variant').value = e.variant; $('gene').value = e.gene; $('transcript').innerHTML = ''; run(); },
    }, e.label));
  }
}
