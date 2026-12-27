/**
 * demo.js — renders a complete report from the synthetic minigene, so the
 * interface can be inspected (and screenshotted in CI) with no network.
 */
import { Transcript } from '../core/transcript.js';
import { reverseComplement } from '../core/seq.js';
import { analyseConsequence } from '../modules/consequence.js';
import { loadMotifRules, analysePTM } from '../modules/ptm.js';
import {
  buildSpliceModels, extractSpliceSites, fitPWM, compareAuthenticSites, WINDOWS,
} from '../modules/splice.js';
import { analyseStructure } from '../modules/structure.js';
import { applyGenomicVariant } from '../core/transcript.js';
import { computed, unavailable, PROVENANCE_META, Provenance, isUnavailable, round } from '../core/evidence.js';
import {
  el, section, evidenceRow, provenanceChip, exonTrack, domainTrack, sequenceLogo, seqCompare,
} from './render.js';

/* ---- the fixture, duplicated here so the demo needs no test imports ---- */
const ORF = 'ATG' + 'AAACCCGGGTTTGATCATAGTTCAGCACTA' + 'AAGCCGGGTTTCGACCACAGCTCGGCGCTG' +
            'ATCGTCACCAGGGAA' + 'TAA';
const INTRON = 'GT' + 'AAGTACTGACTGACTGACTGACTGAC' + 'TTTTCTTTTCTTTTCTTTTC' + 'AG';
const cdna = 'CAGTCAGTCA' + ORF + 'GCTAGCTAG';
const LOCUS = cdna.slice(0, 30) + INTRON + cdna.slice(30, 60) + INTRON + cdna.slice(60, 100);

const tx = new Transcript({
  id: 'MINI_PLUS', gene: 'MINI', chrom: 'chrTest', strand: 1,
  exons: [{ start: 1001, end: 1030 }, { start: 1081, end: 1110 }, { start: 1161, end: 1200 }],
  cdsStart: 1011, cdsEnd: 1191,
  genomicSeq: LOCUS, genomicSeqStart: 1001,
  source: 'synthetic minigene fixture',
});

/* A synthetic structure, three residues on the x axis at 0, 4 and 12 A. */
const pdbLine = (serial, name, resName, resSeq, x, b) =>
  'ATOM  ' + String(serial).padStart(5) + ' ' + name.padEnd(4) + ' ' + resName.padEnd(3) +
  ' A' + String(resSeq).padStart(4) + '    ' + x.toFixed(3).padStart(8) +
  (0).toFixed(3).padStart(8) + (0).toFixed(3).padStart(8) + '  1.00' + b.toFixed(2).padStart(6);
const SYNTH_PDB = [
  pdbLine(1, ' CA ', 'MET', 1, 0, 95.5),
  pdbLine(2, ' CA ', 'LYS', 2, 4, 82.0),
  pdbLine(3, ' CA ', 'PRO', 3, 12, 41.2),
].join('\n');

async function main() {
  const out = document.getElementById('results');

  // Missense at CDS position 5: AAA (Lys2) -> ACA (Thr2)
  const gPos = tx.cdsToGenomic(5);
  const variant = { pos: gPos, ref: tx.baseAt(gPos), alt: 'C' };
  const c = analyseConsequence(tx, variant);
  const mutTx = c.mutantTranscript;

  out.append(section('How to read this report',
    'Every value carries a provenance tag, and a quantity with no trustworthy source is shown as Unavailable with its reason.',
    el('div', { class: 'legend' }, Object.values(Provenance).map((p) =>
      el('div', {},
        el('span', { class: `chip chip-${p}`, title: PROVENANCE_META[p].caveat }, PROVENANCE_META[p].label),
        el('span', { class: 'muted' }, ` ${PROVENANCE_META[p].caveat}`))))));

  out.append(section('Phase 1 — Transcript mapping and protein consequence',
    'Deterministic arithmetic on the reference sequence. No prediction is involved.',
    evidenceRow('Transcript', c.transcript.id),
    evidenceRow('Exons', c.transcript.exonCount),
    evidenceRow('Spliced length', c.transcript.cdnaLength),
    evidenceRow('Consequence', c.consequence, (v) => v.join(', ')),
    evidenceRow('Protein change', c.proteinChange),
    evidenceRow('Location', c.location, (v) =>
      `exon ${v.exonNumber}, CDS position ${v.cdsPos}, residue ${v.protein.proteinPos}`),
    evidenceRow('Wild-type length', c.protein.wildLength),
    exonTrack(tx, variant.pos),
    seqCompare(c.protein.wild.value, c.protein.mutant.value, { highlight: 2 })));

  // Phase 2
  const features = [
    { type: 'DOMAIN', group: 'domain', start: 2, end: 14, description: 'Synthetic test domain', hasExperimentalEvidence: true },
    { type: 'MOD_RES', group: 'modification', start: 5, end: 5, position: 5, description: 'Phosphoserine (synthetic)', evidence: 'ECO:0000269' },
    { type: 'TRANSMEM', group: 'topology', start: 16, end: 24, description: 'Helical (synthetic)' },
    { type: 'ACT_SITE', group: 'site', start: 9, end: 9, position: 9, description: 'Proton acceptor (synthetic)' },
  ];
  const st = analyseStructure(SYNTH_PDB, { position: 2, from: 'K', to: 'T' },
    { source: 'synthetic test structure', isPredicted: true });
  out.append(section('Phase 2 — Protein domains and 3D structure',
    'Annotations are copied from the source record; geometry is measured on the loaded coordinates. Folding stability and surface expression are refused.',
    evidenceRow('Features at this residue', computed(
      features.filter((f) => 2 >= f.start && 2 <= f.end),
      { source: 'synthetic annotation set', method: 'features whose range contains residue 2' }),
      (v) => v.map((f) => `${f.type} ${f.start}\u2013${f.end}: ${f.description}`).join(' \u00b7 ') || 'none'),
    domainTrack(features, 26, 2),
    evidenceRow('Residue in structure', st.residue),
    evidenceRow('Model confidence', st.confidence, (v) => `pLDDT ${round(v.plddt, 1)} — ${v.band}`),
    evidenceRow('Contacts within 5 \u00c5', st.contacts, (v) => `${v.length} residue(s)`),
    el('table', { class: 'data' },
      el('thead', {}, el('tr', {}, ['Residue', 'Distance (\u00c5)', 'Atom pair'].map((h) => el('th', {}, h)))),
      el('tbody', {}, (st.contacts.value || []).map((ct) => el('tr', {},
        el('td', {}, `${ct.resName}${ct.resSeq}`),
        el('td', {}, round(ct.distance, 2)),
        el('td', {}, ct.atomPair.join(' \u2013 ')))))),
    evidenceRow('Neighbour count (10 \u00c5)', st.neighbourCount),
    evidenceRow('Folding stability \u0394\u0394G', st.ddG),
    evidenceRow('Surface expression', st.surfaceExpression)));

  // Phase 3
  let rules = [];
  try {
    const json = await (await fetch(new URL('../../data/motifs.json', import.meta.url))).json();
    rules = loadMotifRules(json).accepted;
  } catch { /* demo still renders without the rule file */ }
  const ptm = analysePTM({
    wtPeptide: 'AANASAAST', mutPeptide: 'AAQASAAST',
    change: { position: 3 }, features, accession: 'SYNTHETIC', rules,
  });
  out.append(section('Phase 3 — Post-translational modification',
    'Annotated sites need no model. Motif matches are sequence patterns only, each carrying its citation; a probability is refused outright.',
    evidenceRow('Annotated modification sites', ptm.annotatedSites, (v, e) =>
      el('div', {}, el('span', { class: 'val' },
        v.direct.length ? `${v.direct.length} at this residue` : `none at this residue; ${v.nearby.length} within 5 residues`),
        el('div', { class: 'method' }, e.detail.interpretation))),
    evidenceRow('Motif rules applied', ptm.motifSummary, (v) =>
      `${v.rulesApplied} cited rule(s); ${v.lost} lost, ${v.gained} gained`),
    ...ptm.motifsLost.map((m) => evidenceRow('Motif lost', m)),
    ...ptm.motifsGained.map((m) => evidenceRow('Motif gained', m)),
    evidenceRow('PTM probability', ptm.probability)));

  // Phase 4 — under-powered on purpose, plus a usable model for display
  const refused = buildSpliceModels([tx]);
  const sites = extractSpliceSites(tx);
  const many = [];
  for (let i = 0; i < 8; i++) many.push(...sites.donors.map((d) => d.seq));
  const donorPwm = fitPWM(many);
  const models = {
    donor: computed(donorPwm, { source: 'demo: fixture donor sites replicated to 16', method: 'illustrative only' }),
    acceptor: refused.acceptor,
  };
  const brokenPos = 1031;
  const mutBroken = applyGenomicVariant(tx, { pos: brokenPos, ref: tx.baseAt(brokenPos), alt: 'A' });
  const cmp = compareAuthenticSites(tx, mutBroken, { pos: brokenPos }, models);
  const donorCmp = cmp.find((x) => x.kind === 'donor');

  out.append(section('Phase 4 — Splicing',
    'A position weight matrix fitted from real annotated splice sites, shown with its training set size. This is a consensus model, not SpliceAI.',
    evidenceRow('Acceptor model (under-powered, refused)', refused.acceptor),
    evidenceRow('Donor model', models.donor, (v) =>
      el('div', {},
        el('span', { class: 'val' }, `PWM over ${v.length} nt, consensus ${v.consensus}`),
        sequenceLogo(v, { boundaryAt: WINDOWS.donor.consensusOffset }))),
    donorCmp ? el('div', { class: 'row' },
      el('div', { class: 'row-label' }, `Authentic donor, exon ${donorCmp.exonNumber}`),
      el('div', { class: 'row-value' },
        el('div', { class: 'seqcmp' },
          el('div', { class: 'seqrow' }, el('span', { class: 'seqlab' }, 'WT'), el('code', {}, donorCmp.wtSeq.value)),
          el('div', { class: 'seqrow' }, el('span', { class: 'seqlab' }, 'Mut'), el('code', {}, donorCmp.mutSeq.value))),
        el('span', { class: `val ${donorCmp.delta.value < 0 ? 'neg' : 'pos'}` },
          `${round(donorCmp.wtScore.value, 2)} \u2192 ${round(donorCmp.mutScore.value, 2)} bits ` +
          `(\u0394 ${round(donorCmp.delta.value, 2)})`),
        provenanceChip(donorCmp.delta),
        el('div', { class: 'srcline' }, el('span', { class: 'srckey' }, 'Source: '), donorCmp.delta.source),
        el('div', { class: 'method' }, donorCmp.canonicalDinucleotide.value))) : null,
    evidenceRow('Calibrated splice model', unavailable(
      'no ONNX splice model configured. The PWM above is a consensus model only. ' +
      'Illumina\u2019s SpliceAI2 terms restrict use in public prediction tools.'))));

  out.append(section('Protein language model (optional)',
    'ESM-2 runs in the browser through Transformers.js when enabled in the real application.',
    evidenceRow('ESM-2 masked-marginal score', unavailable(
      'not requested; enable the language-model option in the real application to run ESM-2 in this browser'))));
}

main().catch((e) => {
  document.getElementById('results').append(
    el('div', { class: 'err' }, `Demo failed to render: ${e.message}`));
});
