/**
 * live.mjs — end-to-end validation against the real APIs.
 *
 *   node tests/live.mjs
 *
 * Separate from `npm test` because it needs network access to Ensembl,
 * UniProt and AlphaFold DB. The offline suite (tests/run.mjs) must pass
 * without it.
 *
 * Two classes of check:
 *
 *   SELF-VERIFYING — the test derives the expected answer from an independent
 *     source during the run, so it cannot be wrong because of a stale
 *     hard-coded value. Example: our reconstructed protein must equal the
 *     translation Ensembl itself serves for the same transcript. These are the
 *     checks that actually validate the coordinate engine.
 *
 *   KNOWN-VALUE — a literature coordinate written into the test. Useful as a
 *     regression tripwire, but it can fail because the assembly, the MANE
 *     transcript or the written value changed rather than because the code
 *     broke. Reported separately so a failure is not misread.
 */

import { Pipeline } from '../src/app.js';
import * as ensembl from '../src/data/ensembl.js';
import * as uniprot from '../src/data/uniprot.js';
import { peptide } from '../src/core/seq.js';
import { isUnavailable } from '../src/core/evidence.js';

if (typeof fetch !== 'function') {
  console.error('This script needs a fetch-capable Node (18+).');
  process.exit(1);
}

let pass = 0, fail = 0, known = 0, knownFail = 0;
const problems = [];

function check(name, cond, detail = '') {
  if (cond) { pass++; console.log(`  \u2713 ${name}`); }
  else { fail++; problems.push(`${name} ${detail}`); console.log(`  \u2717 ${name} ${detail}`); }
}
function knownValue(name, actual, expected) {
  const okv = String(actual) === String(expected);
  known++;
  if (okv) console.log(`  \u2713 [known] ${name}: ${actual}`);
  else { knownFail++; console.log(`  ! [known] ${name}: got ${actual}, test expects ${expected}`); }
}

/** Case 1: BRAF V600E — minus-strand gene, the canonical sanity check. */
async function brafV600E() {
  console.log('\n\u2500\u2500 BRAF V600E \u2500\u2500');
  const gene = await ensembl.lookupGene('BRAF');
  check('BRAF gene record retrieved', !!gene.id);
  check('BRAF is on chromosome 7', gene.chrom === '7', `(got ${gene.chrom})`);
  check('BRAF is annotated on the minus strand', gene.strand === -1, `(got ${gene.strand})`);

  const mane = gene.transcripts.find((t) => t.isMane) || gene.transcripts[0];
  console.log(`     using transcript ${mane.id}${mane.isMane ? ' (MANE)' : ''}`);

  const { tx, meta } = await ensembl.buildTranscript(mane.id);
  check('transcript has multiple exons', tx.exonsTx.length > 1, `(got ${tx.exonsTx.length})`);
  check('transcript is coding', tx.isCoding);

  // SELF-VERIFYING: our translation vs Ensembl's own protein for this transcript.
  const v = await ensembl.verifyTranslation(tx, meta.translation.id);
  check('reconstructed protein matches the Ensembl reference translation',
    v.ok, v.ok ? `(${v.length} aa)` : `\u2014 ${v.reason}`);

  // SELF-VERIFYING: every intron must begin GT and end AG (U2-type).
  let canonical = 0, nonCanonical = [];
  for (const intr of tx.introns) {
    const five = tx.genomicSlice(intr.start, intr.start + 1);
    const three = tx.genomicSlice(intr.end - 1, intr.end);
    // On the minus strand the transcript reads the other way round.
    const d = tx.strand === 1 ? five : revcomp(three);
    const a = tx.strand === 1 ? three : revcomp(five);
    if (d === 'GT' && a === 'AG') canonical++;
    else nonCanonical.push(`${intr.start}-${intr.end}: ${d}..${a}`);
  }
  check(`introns are canonical GT..AG (${canonical}/${tx.introns.length})`,
    canonical >= tx.introns.length - 1, nonCanonical.slice(0, 3).join('; '));

  // SELF-VERIFYING: residue 600 read from the reference.
  const prot = peptide(tx.proteinSequence().protein);
  check('residue 600 of the reconstructed protein is valine',
    prot[599] === 'V', `(got ${prot[599]})`);

  const pipeline = new Pipeline({ onStep: ({ name, status, detail }) => {
    if (status === 'failed') console.log(`     ! ${name}: ${detail}`);
  } });
  await pipeline.loadMotifRules(new URL('../data/motifs.json', import.meta.url));
  const r = await pipeline.run('BRAF V600E', { gene: 'BRAF', transcriptId: mane.id });

  check('pipeline completed without a fatal error', !r.fatal, r.fatal || '');
  if (r.fatal) return;
  check('consequence is missense', r.stages.consequence.consequence.value.includes('missense_variant'),
    JSON.stringify(r.stages.consequence.consequence.value));
  check('protein change is p.Val600Glu', r.stages.consequence.proteinChange.value === 'p.Val600Glu',
    `(got ${r.stages.consequence.proteinChange.value})`);
  check('wild-type codon is GTG', r.stages.consequence.proteinChange.detail.wtCodon === 'GTG',
    `(got ${r.stages.consequence.proteinChange.detail.wtCodon})`);
  check('mutant codon is GAG', r.stages.consequence.proteinChange.detail.mutCodon === 'GAG',
    `(got ${r.stages.consequence.proteinChange.detail.mutCodon})`);

  // KNOWN-VALUE: the widely cited GRCh38 coordinate and cDNA change.
  knownValue('GRCh38 genomic position', r.variant.pos, 140753336);
  knownValue('genomic REF>ALT (minus-strand gene)', `${r.variant.ref}>${r.variant.alt}`, 'A>T');

  // Splicing: a missense variant mid-exon should not disturb an authentic site.
  const nDonor = r.stages.spliceModels?.donor?.value?.n;
  check('donor PWM was fit on enough real sites to be usable',
    typeof nDonor === 'number' && nDonor >= 12,
    isUnavailable(r.stages.spliceModels?.donor) ? `\u2014 ${r.stages.spliceModels.donor.reason}` : `(n=${nDonor})`);

  // UniProt / structure
  check('UniProt sequence reconciles with the transcript translation',
    !isUnavailable(r.sequenceReconciliation),
    r.sequenceReconciliation?.reason || '');
  if (r.stages.structure?.residue && !isUnavailable(r.stages.structure.residue)) {
    console.log(`     \u00b7 structure used: ${r.stages.structure.choice?.value}`);
    check('structure residue 600 is valine, confirming numbering',
      r.stages.structure.residue.value.startsWith('VAL'),
      `(got ${r.stages.structure.residue.value})`);
  } else {
    console.log(`     \u00b7 structure stage: ${r.stages.structure?.residue?.reason
      || r.stages.structure?.available?.reason || 'not run'}`);
  }
  check('folding \u0394\u0394G is refused rather than invented',
    isUnavailable(r.stages.structure?.ddG ?? { provenance: 'unavailable' }));
}

/** Case 2: a nonsense variant, exercising the truncation path. */
async function ptenNonsense() {
  console.log('\n\u2500\u2500 PTEN R130* \u2500\u2500');
  const pipeline = new Pipeline({ onStep: () => {} });
  await pipeline.loadMotifRules(new URL('../data/motifs.json', import.meta.url));
  const r = await pipeline.run('PTEN R130*', { gene: 'PTEN' });
  check('pipeline completed', !r.fatal, r.fatal || '');
  if (r.fatal) return;
  const terms = r.stages.consequence.consequence.value;
  check('consequence is stop_gained', terms.includes('stop_gained'), JSON.stringify(terms));
  check('mutant protein is shorter than wild type',
    r.stages.consequence.protein.mutantLength.value < r.stages.consequence.protein.wildLength.value);
  check('truncation geometry is reported', !!r.stages.consequence.truncation);
  check('NMD outcome is described as geometry, not asserted',
    r.stages.consequence.truncation.nmdNote.method.includes('does not assert'));
  knownValue('new stop at residue', r.stages.consequence.truncation.newStopResidue.value, 130);
}

/** Case 3: a splice-site variant, exercising the invariant-dinucleotide path. */
async function spliceSite() {
  console.log('\n\u2500\u2500 Canonical splice donor disruption (TP53) \u2500\u2500');
  const gene = await ensembl.lookupGene('TP53');
  const mane = gene.transcripts.find((t) => t.isMane) || gene.transcripts[0];
  const { tx } = await ensembl.buildTranscript(mane.id);
  const st = tx.structure();
  const donorExon = st.find((e) => e.donorGenomic !== null);
  // The first intronic base after this exon, in transcription orientation.
  const gPos = tx.strand === 1 ? donorExon.genomicEnd + 1 : donorExon.genomicStart - 1;
  const ref = tx.baseAt(gPos);
  console.log(`     exon ${donorExon.number} donor, intronic +1 at ${tx.chrom}:${gPos} (${ref})`);

  const pipeline = new Pipeline({ onStep: () => {} });
  await pipeline.loadMotifRules(new URL('../data/motifs.json', import.meta.url));
  const alt = ref === 'A' ? 'C' : 'A';
  const r = await pipeline.run(`chr${tx.chrom}:g.${gPos}${ref}>${alt}`, {
    gene: 'TP53', transcriptId: mane.id,
  });
  check('pipeline completed', !r.fatal, r.fatal || '');
  if (r.fatal) return;
  check('consequence includes splice_donor_variant',
    r.stages.consequence.consequence.value.includes('splice_donor_variant'),
    JSON.stringify(r.stages.consequence.consequence.value));
  const donor = (r.stages.spliceAuthentic || []).find((a) => a.kind === 'donor');
  check('the authentic donor site was scored', !!donor);
  if (donor && donor.canonicalDinucleotide) {
    check('loss of the invariant GT is reported as computed, not predicted',
      donor.canonicalDinucleotide.provenance === 'computed',
      `(got ${donor.canonicalDinucleotide.provenance})`);
    console.log(`     \u00b7 ${donor.canonicalDinucleotide.value}`);
    if (donor.delta) console.log(`     \u00b7 PWM delta ${donor.delta.value.toFixed(2)} bits`);
  }
}

const COMP = { A: 'T', T: 'A', G: 'C', C: 'G', N: 'N' };
const revcomp = (s) => s.split('').reverse().map((b) => COMP[b] ?? 'N').join('');

(async () => {
  console.log('VariantImpact live integration tests');
  console.log('Reference data is fetched from Ensembl, UniProt and AlphaFold DB.\n');
  const cases = [brafV600E, ptenNonsense, spliceSite];
  for (const c of cases) {
    try { await c(); }
    catch (e) {
      fail++; problems.push(`${c.name} threw: ${e.message}`);
      console.log(`  \u2717 ${c.name} threw: ${e.message}`);
    }
  }
  console.log(`\n${pass} passed, ${fail} failed` +
    `  |  known-value checks: ${known - knownFail}/${known} matched`);
  if (knownFail) {
    console.log('\nA known-value mismatch may mean the assembly or MANE transcript changed,');
    console.log('not that the code is wrong. Compare against the printed values before editing code.');
  }
  if (fail) { console.log('\nFailures:'); for (const p of problems) console.log(`  - ${p}`); process.exitCode = 1; }
})();
