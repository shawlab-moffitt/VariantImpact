/**
 * esm.js — Hugging Face integration: ESM-2 masked-marginal variant scoring.
 *
 * Model:   Xenova/esm2_t6_8M_UR50D  (ONNX export of facebook/esm2_t6_8M_UR50D)
 * Licence: MIT (Meta AI). Safe to use in a public static site.
 * Runtime: Transformers.js, via ONNX Runtime Web (WASM, optionally WebGPU).
 *
 * Method (Meier et al. 2021, "Language models enable zero-shot prediction of
 * the effects of mutations on protein function"): mask the variant position,
 * read the model's distribution over amino acids at that position, and report
 *
 *     score = log p(mutant residue) - log p(wild-type residue)
 *
 * A negative score means the model finds the mutant residue less expected than
 * the wild type in this sequence context.
 *
 * WHAT THIS IS NOT
 * ----------------
 * This is not a pathogenicity classifier, not calibrated, and carries no
 * threshold. The 8M-parameter model is the smallest of the ESM-2 family and
 * is substantially weaker than the 650M model used in the published
 * benchmarks. It is offered because it is the largest protein language model
 * that loads quickly in a browser, and is reported as MODEL_INFERENCE with
 * the model identity attached. Treat it as a weak prior, nothing more.
 */

import { modelInference, computed, unavailable } from '../core/evidence.js';

export const ESM_MODELS = Object.freeze({
  '8M': {
    id: 'Xenova/esm2_t6_8M_UR50D',
    params: '8M', layers: 6, approxDownloadMB: 30,
    licence: 'MIT (Meta AI)',
    note: 'smallest ESM-2; fastest to load, weakest signal',
  },
  '35M': {
    id: 'Xenova/esm2_t12_35M_UR50D',
    params: '35M', layers: 12, approxDownloadMB: 130,
    licence: 'MIT (Meta AI)',
    note: 'stronger than 8M; noticeably slower first load',
  },
  '150M': {
    id: 'Xenova/esm2_t30_150M_UR50D',
    params: '150M', layers: 30, approxDownloadMB: 600,
    licence: 'MIT (Meta AI)',
    note: 'strongest browser-feasible option; large download, WebGPU recommended',
  },
});

export const MAX_CONTEXT = 1022;     // ESM-2 positional limit minus BOS/EOS

let _tf = null;          // cached Transformers.js namespace
const _cache = new Map();  // modelId -> { tokenizer, model }

async function loadTransformers(cdnUrl) {
  if (_tf) return _tf;
  const url = cdnUrl || 'https://cdn.jsdelivr.net/npm/@huggingface/transformers@3.8.1';
  _tf = await import(/* webpackIgnore: true */ url);
  // Models are fetched from the Hugging Face CDN at runtime; nothing is bundled.
  _tf.env.allowLocalModels = false;
  return _tf;
}

export async function loadESM(sizeKey = '8M', { cdnUrl, device, onProgress } = {}) {
  const spec = ESM_MODELS[sizeKey];
  if (!spec) throw new Error(`unknown ESM-2 size "${sizeKey}"`);
  if (_cache.has(spec.id)) return { ..._cache.get(spec.id), spec };

  const tf = await loadTransformers(cdnUrl);
  const opts = { progress_callback: onProgress };
  if (device) opts.device = device;             // 'webgpu' when available
  const tokenizer = await tf.AutoTokenizer.from_pretrained(spec.id, opts);
  const model = await tf.AutoModelForMaskedLM.from_pretrained(spec.id, opts);
  const entry = { tokenizer, model };
  _cache.set(spec.id, entry);
  return { ...entry, spec };
}

/**
 * Window a long protein around the variant so it fits the context limit.
 * Returns the window and the position of the variant within it (1-based).
 */
export function windowSequence(peptide, position1, maxLen = MAX_CONTEXT) {
  if (peptide.length <= maxLen) return { seq: peptide, localPos: position1, windowed: false, start: 1 };
  const half = Math.floor(maxLen / 2);
  let start = Math.max(1, position1 - half);
  let end = Math.min(peptide.length, start + maxLen - 1);
  start = Math.max(1, end - maxLen + 1);
  return {
    seq: peptide.slice(start - 1, end),
    localPos: position1 - start + 1,
    windowed: true,
    start, end,
  };
}

/**
 * Resolve a single-residue token to its vocabulary id. Transformers.js has
 * exposed this through several different shapes across versions, so each is
 * tried in turn rather than assuming one.
 */
export function makeVocabLookup(tokenizer) {
  const cache = new Map();
  return (aa) => {
    if (cache.has(aa)) return cache.get(aa);
    let id = -1;
    try {
      if (typeof tokenizer.convert_tokens_to_ids === 'function') {
        const r = tokenizer.convert_tokens_to_ids([aa]);
        if (Array.isArray(r) && Number.isInteger(r[0])) id = r[0];
      }
      if (id < 0 && tokenizer.model?.tokens_to_ids?.get) {
        const r = tokenizer.model.tokens_to_ids.get(aa);
        if (Number.isInteger(r)) id = r;
      }
      if (id < 0 && tokenizer.model?.vocab && Number.isInteger(tokenizer.model.vocab[aa])) {
        id = tokenizer.model.vocab[aa];
      }
      if (id < 0 && typeof tokenizer.encode === 'function') {
        // Last resort: encode the bare residue and take the non-special token.
        const ids = tokenizer.encode(aa);
        const specials = new Set([
          tokenizer.cls_token_id, tokenizer.sep_token_id, tokenizer.eos_token_id,
          tokenizer.bos_token_id, tokenizer.pad_token_id,
        ].filter((x) => Number.isInteger(x)));
        const plain = (Array.isArray(ids) ? ids : Array.from(ids)).filter((x) => !specials.has(x));
        if (plain.length === 1) id = plain[0];
      }
    } catch { /* fall through to -1 */ }
    cache.set(aa, id);
    return id;
  };
}

function softmaxLogProbs(logits) {
  let max = -Infinity;
  for (const v of logits) if (v > max) max = v;
  let sum = 0;
  const exps = new Float64Array(logits.length);
  for (let i = 0; i < logits.length; i++) { exps[i] = Math.exp(logits[i] - max); sum += exps[i]; }
  const logSum = Math.log(sum) + max;
  return (i) => logits[i] - logSum;
}

/**
 * Masked-marginal score for one substitution.
 * @returns {Evidence} MODEL_INFERENCE, or UNAVAILABLE on any failure.
 */
export async function scoreSubstitution({
  peptide, position, wtResidue, mutResidue, sizeKey = '8M', cdnUrl, device, onProgress,
}) {
  if (!peptide || !position || !wtResidue || !mutResidue) {
    return unavailable('incomplete input for language-model scoring');
  }
  if (peptide[position - 1] !== wtResidue) {
    return unavailable(
      `sequence mismatch: residue ${position} of the supplied peptide is ` +
      `"${peptide[position - 1]}", not the stated wild-type "${wtResidue}"`
    );
  }

  let loaded;
  try {
    loaded = await loadESM(sizeKey, { cdnUrl, device, onProgress });
  } catch (e) {
    return unavailable(
      `could not load the ESM-2 model (${ESM_MODELS[sizeKey]?.id}): ${e.message}. ` +
      `This requires network access to the Hugging Face CDN.`,
      { detail: { stage: 'model-load' } }
    );
  }
  const { tokenizer, model, spec } = loaded;

  const win = windowSequence(peptide, position, MAX_CONTEXT);
  const maskToken = tokenizer.mask_token ?? '<mask>';
  const chars = win.seq.split('');
  chars[win.localPos - 1] = maskToken;
  // ESM tokenisers treat each residue as a token; spaces keep the mask intact.
  const text = chars.join(' ');

  let logitsRow, vocabIdx;
  try {
    const inputs = await tokenizer(text);
    const output = await model(inputs);
    const ids = Array.from(inputs.input_ids.data ?? inputs.input_ids);
    const maskId = tokenizer.mask_token_id;
    const maskPos = ids.indexOf(maskId);
    if (maskPos < 0) {
      return unavailable('the mask token was not found in the tokenised input');
    }
    const logits = output.logits;
    const [, seqLen, vocabSize] = logits.dims;
    const flat = logits.data;
    logitsRow = new Float64Array(vocabSize);
    for (let v = 0; v < vocabSize; v++) {
      logitsRow[v] = Number(flat[maskPos * vocabSize + v]);
    }
    vocabIdx = makeVocabLookup(tokenizer);
    void seqLen;
  } catch (e) {
    return unavailable(`ESM-2 inference failed: ${e.message}`, { detail: { stage: 'inference' } });
  }

  const wtIdx = vocabIdx(wtResidue), mutIdx = vocabIdx(mutResidue);
  if (wtIdx < 0 || mutIdx < 0) {
    return unavailable(
      `residue "${wtIdx < 0 ? wtResidue : mutResidue}" is not in the model vocabulary`
    );
  }
  const lp = softmaxLogProbs(logitsRow);
  const logPwt = lp(wtIdx), logPmut = lp(mutIdx);
  const score = logPmut - logPwt;

  // Full distribution, so the user can see what the model actually expects.
  const AA = 'ACDEFGHIKLMNPQRSTVWY'.split('');
  const dist = AA.map((aa) => {
    const i = vocabIdx(aa);
    return i < 0 ? null : { residue: aa, logProb: lp(i), prob: Math.exp(lp(i)) };
  }).filter(Boolean).sort((a, b) => b.prob - a.prob);

  return modelInference(score, {
    units: 'log-likelihood ratio',
    source: `${spec.id} (ESM-2 ${spec.params}, ${spec.licence})`,
    method:
      `masked-marginal scoring: log p(${mutResidue}) \u2212 log p(${wtResidue}) at ` +
      `masked position ${position}` +
      (win.windowed ? `, computed on residues ${win.start}\u2013${win.end} ` +
        `because the protein exceeds the ${MAX_CONTEXT}-residue context limit` : ''),
    detail: {
      model: spec, logPwt, logPmut,
      windowed: win.windowed, windowStart: win.start, windowEnd: win.end,
      topPredictions: dist.slice(0, 8),
      wildTypeRank: dist.findIndex((d) => d.residue === wtResidue) + 1,
      mutantRank: dist.findIndex((d) => d.residue === mutResidue) + 1,
      interpretation:
        score < 0
          ? 'the model finds the mutant residue less expected than the wild type here'
          : 'the model finds the mutant residue at least as expected as the wild type here',
      caveat:
        'Uncalibrated and thresholdless. The 8M model is far weaker than the ' +
        '650M model used in published zero-shot benchmarks. Not a pathogenicity call.',
    },
  });
}

/** Deep mutational scan of one position: all 19 substitutions. */
export async function scanPosition({ peptide, position, sizeKey = '8M', ...rest }) {
  const wt = peptide?.[position - 1];
  if (!wt) return unavailable('position outside the supplied peptide');
  const AA = 'ACDEFGHIKLMNPQRSTVWY'.split('').filter((a) => a !== wt);
  const results = [];
  for (const mut of AA) {
    const r = await scoreSubstitution({ peptide, position, wtResidue: wt, mutResidue: mut, sizeKey, ...rest });
    results.push({ mutResidue: mut, evidence: r });
  }
  return computed(results, {
    source: `${ESM_MODELS[sizeKey].id} masked-marginal scan`,
    method: `all 19 substitutions at position ${position}, each scored independently`,
  });
}
