# Notes for the next developer

## The one rule

`src/core/evidence.js` is load-bearing. Every value shown to a user passes
through it, and `evidenceRow()` in `src/ui/render.js` is the only renderer.
If you add an analysis, return `Evidence`, not a number.

```js
import { computed, unavailable } from '../core/evidence.js';

// Good: the source travels with the value.
return computed(score, {
  source: 'PWM fit on 34 annotated donor sites of ENST00000646891',
  method: 'sum of per-position log-odds',
});

// Also good, and often the correct answer.
return unavailable('no benchmarked predictor of this quantity is bundled');

// Throws, by design.
return computed(score);
```

Adding a field that reports a model output as though it were measured is the
one change that would defeat the purpose of this application.

## Adding a motif rule

Append to `data/motifs.json` with a real citation in `source` and an honest
`caveat`. `loadMotifRules()` refuses an enabled rule missing either. Keep
`specificity` truthful: `low` for anything that matches by chance every few
hundred residues.

## Plugging in a real splice model

`scoreWithOnnxModel()` in `src/modules/splice.js` is the slot. Implement it so
its output is tagged `MODEL_INFERENCE` with the model's identity and licence,
and leave the PWM reporting intact alongside rather than replacing it — the
whole point is that the reader can see which is which. Check the licence first:
SpliceAI2's terms classify public tools built on its outputs as commercial use.

## Why there is no build step

GitHub Pages serves these files verbatim, and the artifact a scientist is most
likely to want to modify is the analysis code itself. A bundler would mean the
deployed code no longer matches the readable code. If you add dependencies,
prefer a CDN import in the one module that needs it, as `esm.js` does.

## Coordinate conventions

Stated at the top of `src/core/transcript.js` and worth re-reading before
touching it:

- genomic positions 1-based inclusive, exons always `start <= end` in **genomic**
  order regardless of strand;
- `exonsTx` is exon order in **transcription** direction;
- `cdsStart`/`cdsEnd` are genomic, so on the minus strand the initiator ATG is
  at `cdsEnd`.

The minus-strand twin in `tests/fixtures.mjs` exists to catch the errors this
invites: it mirrors a synthetic minigene about its own midpoint and asserts the
identical protein comes back out.
