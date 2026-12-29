/**
 * app.js — orchestration. Runs the four phases in order, reporting each step.
 *
 * Every stage is allowed to fail independently: a missing structure must not
 * prevent the splicing analysis, and no stage may substitute data for another.
 */

import { parseVariant, VariantKind, formatProteinChange } from './core/hgvs.js';
import { peptide } from './core/seq.js';
import { computed, annotated, unavailable, collectSources } from './core/evidence.js';
import * as ensembl from './data/ensembl.js';
import * as genecache from './data/genecache.js';
import * as uniprot from './data/uniprot.js';
import * as structureData from './data/structure.js';
import { analyseConsequence, resolveProteinInput } from './modules/consequence.js';
import {
  buildSpliceModels, compareAuthenticSites, scanCrypticSites, scoreWithOnnxModel,
  extractSpliceSites, MIN_TRAINING_SITES,
} from './modules/splice.js';
import { loadMotifRules, analysePTM } from './modules/ptm.js';
import * as rcsb from './data/rcsb.js';
import { analyseStructure, structureChoice, variantStructures } from './modules/structure.js';
import { scoreSubstitution } from './modules/esm.js';
import * as alphamissense from './data/alphamissense.js';
import { curatedVariants, searchLinks } from './modules/literature.js';
import * as cbio from './data/cbioportal.js';
import * as gnomad from './data/gnomad.js';
import { spliceProximity, proteinPredictorCaveat } from './modules/spliceproximity.js';
import * as splicetable from './data/splicetable.js';
import * as rnafold from './data/rnafold.js';

export class Pipeline {
  constructor({ onStep = () => {} } = {}) {
    this.onStep = onStep;
    this.motifRules = [];
  }

  step(name, status, detail) { this.onStep({ name, status, detail }); }

  async loadMotifRules(url = './data/motifs.json') {
    try {
      const res = await fetch(url);
      if (!res.ok) throw new Error(`${res.status} ${res.statusText}`);
      const json = await res.json();
      const { accepted, rejected } = loadMotifRules(json);
      this.motifRules = accepted;
      this.step('motif rules', 'ok',
        `${accepted.length} cited rule(s) loaded, ${rejected.length} refused or disabled`);
      return { accepted, rejected };
    } catch (e) {
      this.motifRules = [];
      this.step('motif rules', 'failed', e.message);
      return { accepted: [], rejected: [] };
    }
  }

  /**
   * @param {string} input   variant as typed
   * @param {Object} opts    { gene, transcriptId, runLanguageModel, esmSize, onProgress }
   */
  async run(input, opts = {}) {
    const report = { input, startedAt: new Date().toISOString(), stages: {} };

    // ---------- parse ----------
    let parsed;
    try {
      parsed = parseVariant(input);
      this.step('parse', 'ok', `${parsed.kind} variant`);
    } catch (e) {
      this.step('parse', 'failed', e.message);
      report.fatal = e.message;
      return report;
    }
    report.parsed = parsed;

    // ---------- resolve gene & transcript ----------
    const geneSymbol = opts.gene || parsed.gene;
    if (!geneSymbol && parsed.kind !== VariantKind.GENOMIC) {
      report.fatal = 'a gene symbol is required for coding or protein input';
      this.step('gene', 'failed', report.fatal);
      return report;
    }

    // ---- repository cache first ----
    // The live service is slow and intermittently 5xx, so the committed copy
    // is the normal path and a live lookup is the fallback, not the reverse.
    let gene = null, txBundle = null, cacheRecord = null, usedCache = false;
    if (geneSymbol && !opts.forceLive) {
      try {
        cacheRecord = await genecache.loadGeneRecord(geneSymbol);
        if (cacheRecord) {
          const wanted = opts.transcriptId || parsed.transcript || null;
          const built = genecache.transcriptFromRecord(cacheRecord, { transcriptId: wanted });
          if (built) {
            gene = genecache.geneFromRecord(cacheRecord);
            txBundle = built;
            usedCache = true;
            report.gene = gene;
            report.dataSource = built.provenance;
            const age = built.provenance.value.ageDays;
            this.step('reference data', 'ok',
              `repository cache — ${cacheRecord.symbol} ${built.meta.id}, ` +
              `snapshot ${cacheRecord.provenance.retrievedAt.slice(0, 10)}` +
              (age !== null ? ` (${age} day${age === 1 ? '' : 's'} old)` : '') +
              `; no live request needed`);
          } else if (wanted && wanted !== cacheRecord.model.id) {
            this.step('reference data', 'warning',
              `${wanted} is not the cached transcript for ${geneSymbol} ` +
              `(${cacheRecord.model.id}); falling back to a live lookup`);
          } else {
            this.step('reference data', 'warning',
              cacheRecord.model.locusOmittedBecause || 'cached record unusable; using a live lookup');
          }
        }
      } catch (e) {
        this.step('reference data', 'warning', `cache unavailable: ${e.message}`);
      }
    }

    if (!txBundle) {
      report.dataSource = genecache.notCached(geneSymbol || 'this gene');
      try {
        if (geneSymbol) {
          this.step('gene lookup', 'running', `${geneSymbol} (live Ensembl)`);
          gene = await ensembl.lookupGene(geneSymbol);
          report.gene = gene;
          this.step('gene lookup', 'ok',
            `${gene.symbol} ${gene.chrom}:${gene.start}-${gene.end} (${gene.transcripts.length} transcripts)`);
        }
        const txId = opts.transcriptId || parsed.transcript ||
          gene?.transcripts.find((t) => t.hasTranslation)?.id;
        if (!txId) throw new Error('no protein-coding transcript available for this gene');
        this.step('transcript', 'running', txId);
        txBundle = await ensembl.buildTranscript(txId);
        this.step('transcript', 'ok',
          `${txBundle.meta.id}: ${txBundle.tx.exonsTx.length} exons, ` +
          `${txBundle.tx.cdnaLength} nt spliced, strand ${txBundle.tx.strand}`);
      } catch (e) {
        report.fatal = e.message;
        this.step('transcript', 'failed', e.message);
        return report;
      }
    }
    report.transcriptMeta = txBundle.meta;
    report.usedCache = usedCache;
    const tx = txBundle.tx;

    // ---------- independent verification of our own translation ----------
    if (txBundle.meta.translation?.id) {
      try {
        // Against the cache this check is offline, and still meaningful: the
        // stored reference translation was fetched independently of the exon
        // model and sequence, so a coordinate error still shows up.
        const v = usedCache
          ? genecache.verifyAgainstRecord(cacheRecord, tx)
          : await ensembl.verifyTranslation(tx, txBundle.meta.translation.id);
        report.translationCheck = v.ok
          ? computed(`matches Ensembl ${v.reference} (${v.length} aa)`, {
              source: `Ensembl translation ${v.reference}`,
              method: 'residue-by-residue comparison of our reconstruction with the reference translation',
            })
          : unavailable(v.reason);
        this.step('translation check', v.ok ? 'ok' : 'warning', v.ok
          ? `reconstruction matches the reference protein (${v.length} aa)` : v.reason);
      } catch (e) {
        report.translationCheck = unavailable(`could not verify translation: ${e.message}`);
        this.step('translation check', 'warning', e.message);
      }
    }

    // ---------- turn the input into a concrete genomic variant ----------
    let variant = null;
    if (parsed.kind === VariantKind.GENOMIC) {
      variant = { pos: parsed.pos, ref: parsed.ref, alt: parsed.alt };
    } else if (parsed.kind === VariantKind.CODING) {
      if (parsed.intronOffset) {
        const exonG = tx.cdsToGenomic(parsed.cdsPos);
        variant = exonG === null ? null : {
          pos: exonG + (tx.strand === 1 ? parsed.intronOffset : -parsed.intronOffset),
          ref: parsed.ref, alt: parsed.alt,
        };
      } else {
        const g = tx.cdsToGenomic(parsed.cdsPos);
        variant = g === null ? null : {
          pos: g,
          ref: tx.strand === 1 ? parsed.ref : complement(parsed.ref),
          alt: tx.strand === 1 ? parsed.alt : complement(parsed.alt),
        };
      }
      if (!variant) {
        report.fatal = `c.${parsed.cdsPos} lies outside the CDS of ${tx.id}`;
        this.step('resolve', 'failed', report.fatal);
        return report;
      }
    } else if (parsed.kind === VariantKind.PROTEIN) {
      const res = resolveProteinInput(tx, parsed);
      report.proteinResolution = res;
      if (!res.ok) {
        report.fatal = res.reason;
        this.step('resolve', 'failed', res.reason);
        return report;
      }
      if (res.candidates.length > 1) {
        this.step('resolve', 'warning',
          `${res.candidates.length} single-nucleotide routes give this substitution; ` +
          `analysing the first. Supply genomic coordinates to disambiguate.`);
      }
      const c = res.candidates[0];
      variant = { pos: c.genomicPos, ref: c.genomicRef, alt: c.genomicAlt };
      // A protein-level input names a residue, not a base. Even where exactly
      // one codon change gives that residue, the base was inferred from the
      // chosen transcript rather than stated, so anything whose answer turns
      // on the identity of one nucleotide must not be computed from it.
      report.nucleotideFromProtein = {
        routes: res.candidates.length,
        chosen: `${tx.chrom}:g.${variant.pos}${variant.ref}>${variant.alt}`,
        alternatives: res.candidates.slice(1).map(
          (x) => `${tx.chrom}:g.${x.genomicPos}${x.genomicRef}>${x.genomicAlt}`),
      };
      this.step('resolve', 'ok',
        `${formatProteinChange(parsed.from, parsed.pos, parsed.to)} \u2192 ` +
        `${tx.chrom}:g.${variant.pos}${variant.ref}>${variant.alt} (codon ${res.wtCodon}\u2192${c.mutCodon})`);
    }
    report.variant = variant;

    // ---------- Phase 1 ----------
    this.step('phase 1: consequence', 'running');
    const phase1 = analyseConsequence(tx, variant);
    report.stages.consequence = phase1;

    // When the input named the protein change as well as the nucleotide, the
    // two must agree. A wrong pairing -- a protein name carried over beside
    // someone else's coordinate -- otherwise yields a confident analysis of
    // a variant nobody asked about, and the protein name in the input is the
    // only thing that would have revealed it.
    if (parsed.assertedProtein && phase1.proteinChange?.value) {
      const a = parsed.assertedProtein;
      const want = formatProteinChange(a.from, a.pos, a.to);
      const got = phase1.proteinChange.value;
      if (want !== got) {
        report.fatal =
          `the input states ${a.gene ? a.gene + ' ' : ''}${want}, but ` +
          `${tx.chrom}:g.${variant.pos}${variant.ref}>${variant.alt} on ${tx.id} ` +
          `gives ${got}. One of the two is for a different variant; nothing is ` +
          `reported until they agree.`;
        this.step('resolve', 'failed', report.fatal);
        return report;
      }
      this.step('resolve', 'ok',
        `${want} agrees with ${tx.chrom}:g.${variant.pos}${variant.ref}>${variant.alt}`);
    }
    if (phase1.error) {
      this.step('phase 1: consequence', 'failed', phase1.error.reason);
      report.fatal = phase1.error.reason;
      return report;
    }
    this.step('phase 1: consequence', 'ok', phase1.consequence.value.join(', '));
    const mutTx = phase1.mutantTranscript;
    const change = phase1.proteinChange?.detail || null;
    const wtPep = phase1.protein?.wild?.value || null;
    const mutPep = phase1.protein?.mutant?.value || null;

    // ---------- Phase 4: splicing ----------
    this.step('phase 4: splicing', 'running');
    try {
      // Always state where the variant sits relative to a junction, even when
      // no model can score it. Silence here reads as "no effect" otherwise.
      report.stages.spliceProximity = spliceProximity(tx, variant.pos);
      const prox = report.stages.spliceProximity;
      if (prox.value?.assessable === false) {
        this.step('phase 4: splicing', 'warning',
          `variant is ${prox.value.distance} nt from the ${prox.value.nearestJunction.type} ` +
          `site of exon ${prox.value.nearestJunction.exonNumber}, outside the consensus window ` +
          `— this zone cannot be assessed without a deep-learning splice model`);
      }

      const trainers = [tx];
      // Most multi-exon genes supply enough sites from the primary transcript
      // alone. Each extra isoform costs a cold Ensembl lookup of 10-20 s, so
      // fetch them only when the primary transcript is genuinely short.
      const own = extractSpliceSites(tx);
      const needMore =
        own.donors.length < MIN_TRAINING_SITES || own.acceptors.length < MIN_TRAINING_SITES;
      // Pooling across the cached genes costs no network and turns an
      // unusable per-gene matrix into one fitted on hundreds of real sites.
      if (needMore) {
        try {
          const idx = await genecache.loadIndex();
          for (const sym of Object.keys(idx.genes || {})) {
            if (trainers.length >= 12) break;
            if (sym === (geneSymbol || '').toUpperCase()) continue;
            const rec = await genecache.loadGeneRecord(sym);
            const built = rec && genecache.transcriptFromRecord(rec);
            if (built) trainers.push(built.tx);
          }
          if (trainers.length > 1) {
            this.step('phase 4: splicing', 'running',
              `primary transcript yields ${own.donors.length} donor / ${own.acceptors.length} ` +
              `acceptor sites; pooling annotated sites from ${trainers.length - 1} cached gene(s)`);
          }
        } catch { /* pooling is an optimisation, never fatal */ }
      }
      if (needMore && trainers.length === 1 && gene) {
        const extra = gene.transcripts
          .filter((t) => t.id !== tx.id && t.hasTranslation).slice(0, 4);
        this.step('phase 4: splicing', 'running',
          `primary transcript yields ${own.donors.length} donor / ` +
          `${own.acceptors.length} acceptor sites; loading up to ` +
          `${extra.length} further isoform(s)`);
        for (const t of extra) {
          try { trainers.push((await ensembl.buildTranscript(t.id, { flank: 50 })).tx); }
          catch { /* a missing isoform must not break the phase */ }
        }
      }
      const models = buildSpliceModels(trainers);
      report.stages.spliceModels = models;
      report.stages.spliceAuthentic = compareAuthenticSites(tx, mutTx, variant, models);
      report.stages.spliceCryptic = scanCrypticSites(tx, mutTx, variant, models, { flank: 150 });
      // Precomputed deep-learning scores, where the cluster job has produced
      // them. This is the only part of the splicing section that can return a
      // real negative rather than an absence.
      try {
        const st = await splicetable.loadTable(geneSymbol || tx.gene);
        report.stages.spliceDeepModel = splicetable.lookup(st, variant);
        const sd = report.stages.spliceDeepModel;
        this.step('splice model', sd.reason ? 'warning' : 'ok',
          sd.reason ? sd.reason.slice(0, 110)
            : (sd.detail.belowThreshold
                ? 'scored; all delta scores below threshold'
                : `delta ${sd.value.toFixed(2)} (${sd.detail.top.kind}) — ${sd.detail.band}`));
      } catch (e) {
        report.stages.spliceDeepModel = unavailable(`splice table lookup failed: ${e.message}`);
      }
      // Pre-mRNA folding. Only near a junction: a free energy difference
      // computed in the middle of an exon answers no question anybody asked,
      // and running it everywhere would spend a 764 kB download on noise.
      // The engine is therefore fetched on demand, not at page load.
      try {
        const px = report.stages.spliceProximity?.value;
        const fromProtein = report.nucleotideFromProtein;
        if (fromProtein) {
          // Refused rather than computed. A folding diagram marks one base and
          // a ddG is the difference one base makes, so both would assert a
          // nucleotide the input never gave. Where several routes exist the
          // picture would be of an arbitrary one; where only one exists it
          // still depends on the transcript chosen here. A warning under a
          // drawn structure does not undo the structure.
          const alt = fromProtein.routes > 1
            ? ` ${fromProtein.routes} single-nucleotide routes give this ` +
              `substitution (${[fromProtein.chosen, ...fromProtein.alternatives].join(', ')}).`
            : '';
          report.stages.rnaFolding = unavailable(
            'folding needs the exact nucleotide change, and a protein-level ' +
            `input does not give one.${alt} Enter genomic or cDNA coordinates ` +
            '(for example chr7:g.140753336A>T or c.1799T>A) to fold this site.',
            { detail: { notAttempted: true, reasonCode: 'nucleotide-not-specified',
                        routes: fromProtein.routes } });
          this.step('rna folding', 'warning',
            'not folded: the nucleotide change was inferred from a protein-level input');
        } else if (px && px.distance <= rnafold.NEAR_JUNCTION_NT) {
          const ctx = tx.genomicSlice(variant.pos - rnafold.CONTEXT_NT,
                                      variant.pos + rnafold.CONTEXT_NT);
          if (ctx) {
            // The slice is plus-strand genomic. RNA folds as transcribed, so
            // a minus-strand gene must be flipped first -- folding the wrong
            // strand reverses the sign of the change about a quarter of the
            // time, which is a wrong answer rather than a noisy one.
            const o = rnafold.toTranscriptOrientation(
              ctx, Math.min(rnafold.CONTEXT_NT, variant.pos - 1),
              variant.alt, tx.strand);

            // Splice sites inside the slice, so the diagram can show the
            // thing the hairpin acts on. Without them the picture shows a
            // structure changing and leaves the reader to guess whether the
            // donor is sequestered, which is the entire question.
            const sliceStart = variant.pos - rnafold.CONTEXT_NT;
            const junctions = [];
            for (const ex of tx.structure()) {
              for (const [g, type] of [[ex.donorGenomic, 'donor'],
                                       [ex.acceptorGenomic, 'acceptor']]) {
                if (g === null || g === undefined) continue;
                const i = g - sliceStart;
                if (i < 0 || i >= ctx.length) continue;
                // Mirror into transcript orientation exactly as the sequence was.
                junctions.push({
                  index: tx.strand === -1 ? ctx.length - 1 - i : i,
                  type, exonNumber: ex.number, genomic: g,
                });
              }
            }
            // Exon extents in the slice, so the picture shows which part of
            // the structure is exon: the junction is then visible as the
            // colour changing, not only as a mark on one base.
            const exonic = [];
            for (const ex of tx.structure()) {
              const lo = Math.max(ex.genomicStart, sliceStart) - sliceStart;
              const hi = Math.min(ex.genomicEnd, sliceStart + ctx.length - 1) - sliceStart;
              if (lo > hi) continue;
              exonic.push(tx.strand === -1
                ? { start: ctx.length - 1 - hi, end: ctx.length - 1 - lo }
                : { start: lo, end: hi });
            }
            report.stages.rnaFolding =
              await rnafold.foldingChange(o.seq, o.index, o.alt, { junctions, exonic });
            const f = report.stages.rnaFolding;
            this.step('rna folding', f.reason ? 'warning' : 'ok',
              f.reason ? f.reason.slice(0, 110)
                : `${f.value >= 0 ? '+' : ''}${f.value} kcal/mol over \u00b1${f.detail.quotedWindow} nt` +
                  `${f.detail.consistent ? '' : ' (sign varies by window)'}`);
          } else {
            report.stages.rnaFolding = unavailable(
              'the reference cache does not hold enough sequence around this ' +
              'position to fold it');
          }
        } else if (px) {
          report.stages.rnaFolding = unavailable(
            `this variant is ${px.distance} nt from the nearest junction. Folding ` +
            `is computed only within ${rnafold.NEAR_JUNCTION_NT} nt of one, where a ` +
            `structural change bears on splice-site recognition.`,
            { detail: { notAttempted: true, distance: px.distance } });
        }
      } catch (e) {
        report.stages.rnaFolding = unavailable(`the folding engine could not be run: ${e.message}`);
      }

      report.stages.spliceOnnx = await scoreWithOnnxModel(null);
      const n = models.donor.value?.n ?? 0;
      this.step('phase 4: splicing', n ? 'ok' : 'warning',
        n ? `PWM fit on ${n} unique donor and ${models.acceptor.value?.n ?? 0} acceptor sites ` +
            `from ${trainers.length} transcript(s)`
          : models.donor.reason);
    } catch (e) {
      report.stages.spliceModels = { donor: unavailable(e.message), acceptor: unavailable(e.message) };
      this.step('phase 4: splicing', 'failed', e.message);
    }

    // ---------- UniProt: Phase 2 features + Phase 3 annotated sites ----------
    let entry = null;
    try {
      this.step('protein annotation', 'running', geneSymbol || tx.gene);
      const hits = await uniprot.findAccession(geneSymbol || tx.gene);
      entry = await uniprot.fetchEntry(hits[0].accession);
      report.uniprot = entry;
      const rec = uniprot.reconcileSequence(wtPep, entry.sequence);
      report.sequenceReconciliation = rec.ok
        ? computed(`transcript translation matches UniProt ${entry.accession} (${rec.length} aa)`, {
            source: `UniProt ${entry.accession}`,
            method: 'residue-by-residue comparison with the canonical sequence',
          })
        : unavailable(rec.reason);
      this.step('protein annotation', rec.ok ? 'ok' : 'warning',
        rec.ok ? `${entry.accession}: ${entry.features.length} features, ${entry.pdb.length} PDB entries`
               : rec.reason);
    } catch (e) {
      report.sequenceReconciliation = unavailable(`UniProt lookup failed: ${e.message}`);
      this.step('protein annotation', 'failed', e.message);
    }

    // ---------- Phase 3: PTM ----------
    this.step('phase 3: PTM', 'running');
    report.stages.ptm = analysePTM({
      wtPeptide: wtPep, mutPeptide: mutPep, change,
      features: entry?.features || null, accession: entry?.accession,
      rules: this.motifRules,
    });
    this.step('phase 3: PTM', 'ok',
      `${report.stages.ptm.motifsLost.length} motif(s) lost, ` +
      `${report.stages.ptm.motifsGained.length} gained`);

    // ---------- Phase 2: domains and structure ----------
    if (entry && change) {
      report.stages.domains = annotated(
        uniprot.featuresAt(entry.features, change.position, { window: 0 }),
        {
          source: `UniProt ${entry.accession} sequence annotation`,
          method: `features whose annotated range contains residue ${change.position}`,
        }
      );
      report.stages.allFeatures = entry.features;
      // Where the protein is annotated to be. Not a property of the variant:
      // a residue change does not relocate a protein unless something says
      // so, and the figure's caption carries that.
      const locs = uniprot.subcellularLocations(entry);
      report.stages.localization = locs.length
        ? annotated(locs, {
            source: `UniProt ${entry.accession} subcellular location`,
            method: 'SUBCELLULAR LOCATION comments of the entry, de-duplicated',
          })
        : unavailable('the UniProt entry annotates no subcellular location');
    } else {
      report.stages.domains = unavailable('no protein annotation or no protein-level change');
    }

    if (entry && change && report.sequenceReconciliation?.provenance !== 'unavailable') {
      try {
        this.step('structure', 'running', entry.accession);
        // A measured structure first; the predicted model is the fallback.
        let exp = null, expError = null;
        try {
          exp = await rcsb.chooseExperimental({
            pdbRefs: entry.pdb, accession: entry.accession, sequence: entry.sequence, change,
          });
        } catch (e) { expError = e.message.replace(/(:| from)?\s*https?:\S+/g, ''); }

        if (exp?.chosen) {
          const c = exp.chosen;
          report.structureMeta = { entryId: `${c.id} chain ${c.chain}`, source: c.source };
          report.structureText = c.pdbText;
          report.stages.structure = analyseStructure(c.pdbText, change, {
            source: c.source, isPredicted: false,
            experiment: { id: c.id, method: c.method, resolution: c.resolution, chain: c.chain },
          });
          report.stages.structure.choice = structureChoice(exp, null);
        } else {
          const af = await structureData.fetchAlphaFoldMeta(entry.accession);
          const pdbText = await structureData.fetchStructureText(af.pdbUrl);
          report.structureMeta = af;
          report.structureText = pdbText;
          report.stages.structure = analyseStructure(pdbText, change,
            { source: af.source, isPredicted: true });
          report.stages.structure.choice = structureChoice(exp, af, expError);
        }
        const r = report.stages.structure;
        if (exp && change.to && change.to !== '*') r.variantStructures = variantStructures(exp, change);
        this.step('structure', r.residue && !r.residue.reason ? 'ok' : 'warning',
          r.residue?.reason || `${report.structureMeta.entryId}: ` + (r.contacts?.reason
            ? 'contacts withheld, very low model confidence'
            : `${r.contacts?.value?.length ?? 0} contacts within 5 \u00c5`));
      } catch (e) {
        report.stages.structure = { available: unavailable(`structure unavailable: ${e.message}`) };
        this.step('structure', 'failed', e.message);
      }
    } else {
      report.stages.structure = {
        available: unavailable(
          report.sequenceReconciliation?.provenance === 'unavailable'
            ? 'structure withheld: the transcript translation does not match the ' +
              'UniProt canonical sequence, so residue numbering would not correspond'
            : 'no protein-level change to inspect'
        ),
      };
    }

    // ---- Pathogenicity: AlphaMissense ----
    if (entry && change && change.from && change.to && change.to !== '*') {
      try {
        this.step('AlphaMissense', 'running', entry.accession);
        const table = await alphamissense.loadTable(entry.accession);
        report.stages.alphaMissense = alphamissense.lookup(table, change);
        // Kept as its own field: an Evidence envelope is frozen, and a
        // caveat about a different mechanism does not belong inside the
        // score's own provenance anyway.
        report.stages.proteinPredictorCaveat =
          proteinPredictorCaveat(report.stages.spliceProximity);
        report.stages.alphaMissenseScan = alphamissense.scanPosition(
          table, change.position, change.from);
        const am = report.stages.alphaMissense;
        this.step('AlphaMissense', am.reason ? 'warning' : 'ok',
          am.reason || `${am.value.toFixed(4)} (${am.detail.classLabel})`);
      } catch (e) {
        report.stages.alphaMissense = unavailable(`AlphaMissense lookup failed: ${e.message}`);
        this.step('AlphaMissense', 'failed', e.message);
      }
    } else {
      report.stages.alphaMissense = unavailable(
        'AlphaMissense covers single amino-acid substitutions only');
    }
    report.stages.predictedMutantStructure = alphamissense.predictedMutantStructure();

    // ---- Curated variant knowledge and its citations ----
    if (entry?.raw && change) {
      report.stages.curatedVariants = curatedVariants(entry.raw, change);
      report.stages.searchLinks = searchLinks(geneSymbol || tx.gene, change);
      const cv = report.stages.curatedVariants;
      this.step('curated variants', cv.reason ? 'warning' : 'ok',
        cv.reason || `${cv.value.length} record(s), ${cv.detail.totalCitations} citation(s)`);
    } else {
      report.stages.curatedVariants = unavailable('no UniProt entry loaded');
    }

    // ---------- How often is this site actually mutated? ----------
    if (change?.position) {
      try {
        this.step('somatic recurrence', 'running', geneSymbol || tx.gene);
        const { mutations, cohort } = await cbio.geneMutations(geneSymbol || tx.gene);
        const n = await cbio.cohortSize(cohort);
        const t = cbio.tally(mutations);
        report.stages.recurrence = cbio.recurrence(t, change, cohort, n);
        report.stages.hotspots = cbio.hotspots(t);
        const rec = report.stages.recurrence;
        this.step('somatic recurrence', rec.reason ? 'warning' : 'ok',
          rec.reason || `${rec.value.residueSamples} sample(s) at residue ${change.position}` +
          (rec.value.residueRank ? `, rank ${rec.value.residueRank} in this gene` : ''));
      } catch (e) {
        report.stages.recurrence = unavailable(`cBioPortal lookup failed: ${e.message}`);
        this.step('somatic recurrence', 'failed', e.message);
      }
    } else {
      report.stages.recurrence = unavailable('no protein position to count');
    }

    // ---------- Population frequency and gene constraint ----------
    if (variant && report.transcriptMeta?.chrom) {
      try {
        this.step('population frequency', 'running', 'gnomAD');
        const v = await gnomad.fetchVariant(
          report.transcriptMeta.chrom, variant.pos, variant.ref, variant.alt);
        report.stages.population = gnomad.variantEvidence(v);
        const pop = report.stages.population;
        this.step('population frequency', 'ok',
          pop.value.observed
            ? `AF ${pop.value.af.toExponential(2)} (${pop.value.ac}/${pop.value.an}) — ${pop.value.band}`
            : 'not observed in gnomAD');
      } catch (e) {
        report.stages.population = unavailable(`gnomAD lookup failed: ${e.message}`);
        this.step('population frequency', 'warning', e.message);
      }
      try {
        const con = await gnomad.fetchConstraint(geneSymbol || tx.gene);
        report.stages.constraint = gnomad.constraintEvidence(con, geneSymbol || tx.gene);
      } catch (e) {
        report.stages.constraint = unavailable(`gnomAD constraint lookup failed: ${e.message}`);
      }
    }

    // ---------- Optional: protein language model ----------
    if (opts.runLanguageModel && change && change.from && change.to && wtPep) {
      this.step('language model', 'running', `ESM-2 ${opts.esmSize || '8M'}`);
      report.stages.languageModel = await scoreSubstitution({
        peptide: wtPep, position: change.position,
        wtResidue: change.from, mutResidue: change.to,
        sizeKey: opts.esmSize || '8M', onProgress: opts.onProgress,
      });
      const lm = report.stages.languageModel;
      this.step('language model', lm.reason ? 'failed' : 'ok',
        lm.reason || `score ${lm.value.toFixed(3)} (log-likelihood ratio)`);
    } else {
      report.stages.languageModel = unavailable(
        opts.runLanguageModel
          ? 'no single-residue substitution to score'
          : 'not requested; enable the language-model option to run ESM-2 in this browser'
      );
    }

    report.sources = [...collectSources(report.stages).values()];
    report.finishedAt = new Date().toISOString();
    return report;
  }
}

const COMP = { A: 'T', T: 'A', G: 'C', C: 'G', N: 'N' };
function complement(s) {
  return String(s).split('').map((b) => COMP[b] ?? 'N').join('');
}
