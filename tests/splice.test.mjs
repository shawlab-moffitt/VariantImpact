import { describe, it, eq, ok, close } from './harness.mjs';
import { plusTranscript, minusTranscript } from './fixtures.mjs';
import {
  extractSpliceSites, fitPWM, scoreWindow, buildSpliceModels, compareAuthenticSites,
  scanCrypticSites, scoreWithOnnxModel, WINDOWS, MIN_TRAINING_SITES, baseComposition,
} from '../src/modules/splice.js';
import { applyGenomicVariant } from '../src/core/transcript.js';
import { isUnavailable } from '../src/core/evidence.js';

describe('Splice site window extraction', () => {
  const tx = plusTranscript();
  const sites = extractSpliceSites(tx);

  it('finds one donor per internal exon boundary', () => eq(sites.donors.length, 2));
  it('finds one acceptor per internal exon boundary', () => eq(sites.acceptors.length, 2));

  it('places GT at the donor consensus offset', () => {
    for (const d of sites.donors) {
      eq(d.seq.slice(WINDOWS.donor.consensusOffset, WINDOWS.donor.consensusOffset + 2), 'GT',
        `donor window ${d.seq}`);
    }
  });

  it('places AG immediately before the acceptor consensus offset', () => {
    for (const a of sites.acceptors) {
      eq(a.seq.slice(WINDOWS.acceptor.consensusOffset - 2, WINDOWS.acceptor.consensusOffset), 'AG',
        `acceptor window ${a.seq}`);
    }
  });

  it('extracts windows of the declared length', () => {
    for (const d of sites.donors) eq(d.seq.length, 9);
    for (const a of sites.acceptors) eq(a.seq.length, 23);
  });

  it('extracts identical windows from the minus-strand twin', () => {
    const m = extractSpliceSites(minusTranscript());
    eq(m.donors.map((d) => d.seq), sites.donors.map((d) => d.seq));
    eq(m.acceptors.map((a) => a.seq), sites.acceptors.map((a) => a.seq));
  });
});

describe('PWM fitting', () => {
  it('computes frequencies with a Laplace pseudocount, verifiable by hand', () => {
    // 4 single-base sequences: A,A,A,C -> counts A=3 C=1 G=0 T=0
    // total = (3+1)+(1+1)+(0+1)+(0+1) = 8 ; f[A]=4/8, f[C]=2/8, f[G]=f[T]=1/8
    const pwm = fitPWM(['A', 'A', 'A', 'C']);
    close(pwm.freq[0].A, 0.5, 1e-12);
    close(pwm.freq[0].C, 0.25, 1e-12);
    close(pwm.freq[0].G, 0.125, 1e-12);
    eq(pwm.n, 4);
  });

  it('derives background from the training composition', () => {
    const pwm = fitPWM(['A', 'A', 'A', 'C']);
    close(pwm.background.A, 0.75, 1e-12);
    close(pwm.background.C, 0.25, 1e-12);
  });

  it('computes log-odds against that background', () => {
    const pwm = fitPWM(['A', 'A', 'A', 'C']);
    close(pwm.logOdds[0].A, Math.log2(0.5 / 0.75), 1e-12);
    close(pwm.logOdds[0].C, Math.log2(0.25 / 0.25), 1e-12);
  });

  it('reports the consensus string', () => {
    const pwm = fitPWM(['AC', 'AC', 'AG']);
    eq(pwm.consensus, 'AC');
  });

  it('gives an invariant column far more information than a uniform one', () => {
    const uni = { A: .25, C: .25, G: .25, T: .25 };
    const invariant = fitPWM(Array(50).fill('A'), { background: uni });
    const uniform = fitPWM(['A', 'C', 'G', 'T'], { background: uni });
    // A Laplace pseudocount deliberately caps IC below the 2-bit maximum,
    // so the meaningful assertion is the contrast, not an absolute value.
    ok(invariant.informationContent[0] > 1.5,
      `invariant IC was ${invariant.informationContent[0]}`);
    ok(uniform.informationContent[0] < 0.01,
      `uniform IC was ${uniform.informationContent[0]}`);
    ok(invariant.informationContent[0] > uniform.informationContent[0] * 10);
  });

  it('approaches the 2-bit ceiling as the pseudocount is diluted', () => {
    const uni = { A: .25, C: .25, G: .25, T: .25 };
    const small = fitPWM(Array(20).fill('A'), { background: uni });
    const large = fitPWM(Array(2000).fill('A'), { background: uni });
    ok(large.informationContent[0] > small.informationContent[0]);
    ok(large.informationContent[0] < 2.0000001, 'IC cannot exceed 2 bits');
  });

  it('rejects ragged input', () => {
    let threw = false;
    try { fitPWM(['AC', 'A']); } catch { threw = true; }
    ok(threw, 'expected a throw on unequal lengths');
  });

  it('scores a window as the sum of per-position log-odds', () => {
    const pwm = fitPWM(['AA', 'AA', 'AC']);
    const expected = pwm.logOdds[0].A + pwm.logOdds[1].A;
    close(scoreWindow('AA', pwm), expected, 1e-12);
  });

  it('refuses to score a window of the wrong length', () => {
    const pwm = fitPWM(['AA', 'AC']);
    eq(scoreWindow('AAA', pwm), null);
  });

  it('refuses to score a window containing N', () => {
    const pwm = fitPWM(['AA', 'AC']);
    eq(scoreWindow('AN', pwm), null);
  });

  it('computes base composition', () => {
    const c = baseComposition('AACG');
    close(c.A, 0.5, 1e-12); close(c.C, 0.25, 1e-12);
  });
});

describe('Under-powered training set is refused, not fudged', () => {
  const tx = plusTranscript();
  const models = buildSpliceModels([tx]);

  it('refuses a donor PWM fit on only 2 sites', () => {
    ok(isUnavailable(models.donor));
    ok(models.donor.reason.includes(String(MIN_TRAINING_SITES)));
  });

  it('states how many sites were available and how many are needed', () => {
    eq(models.donor.detail.available, 2);
    eq(models.donor.detail.required, MIN_TRAINING_SITES);
  });

  it('propagates the refusal instead of emitting a score', () => {
    const pos = 1033;
    const mut = applyGenomicVariant(tx, { pos, ref: tx.baseAt(pos), alt: 'C' });
    const cmp = compareAuthenticSites(tx, mut, { pos }, models);
    ok(cmp.length > 0, 'variant should fall inside a donor window');
    ok(isUnavailable(cmp[0].score));
  });

  it('refuses a cryptic scan with no usable model', () => {
    const pos = 1033;
    const mut = applyGenomicVariant(tx, { pos, ref: tx.baseAt(pos), alt: 'C' });
    const scan = scanCrypticSites(tx, mut, { pos }, models);
    ok(isUnavailable(scan.donor));
  });
});

describe('Scoring with an adequately powered model', () => {
  // Build a training set from many copies of the fixture's real sites, so the
  // mechanics can be exercised. The N is reported honestly by the model.
  const tx = plusTranscript();
  const sites = extractSpliceSites(tx);
  const donorSeqs = [];
  for (let i = 0; i < 8; i++) donorSeqs.push(...sites.donors.map((d) => d.seq));
  const pwm = fitPWM(donorSeqs);

  it('scores the authentic donor above a GT-disrupted variant of it', () => {
    const authentic = sites.donors[0].seq;
    const broken = authentic.slice(0, 3) + 'AT' + authentic.slice(5);
    ok(scoreWindow(authentic, pwm) > scoreWindow(broken, pwm),
      'disrupting the invariant G must lower the score');
  });

  it('reports n and consensus on the fitted model', () => {
    eq(pwm.n, 16);
    eq(pwm.consensus.slice(3, 5), 'GT');
  });
});

describe('Invariant dinucleotide reporting', () => {
  const tx = plusTranscript();
  // Fit a usable donor model by replicating real sites.
  const sites = extractSpliceSites(tx);
  const many = [];
  for (let i = 0; i < 8; i++) many.push(...sites.donors.map((d) => d.seq), ...[]);
  const models = {
    donor: { provenance: 'derived-model', value: fitPWM(many), source: 'test', method: 'test' },
    acceptor: { provenance: 'unavailable', value: null, reason: 'not fitted for this test' },
  };

  it('flags loss of the canonical GT as a structural fact, not a prediction', () => {
    const pos = 1031;                       // intron 1 position +1 (the G of GT)
    const mut = applyGenomicVariant(tx, { pos, ref: tx.baseAt(pos), alt: 'A' });
    const cmp = compareAuthenticSites(tx, mut, { pos }, models);
    const donor = cmp.find((c) => c.kind === 'donor');
    ok(donor, 'donor window should contain the variant');
    ok(donor.canonicalDinucleotide.value.includes('lost'), donor.canonicalDinucleotide.value);
    eq(donor.canonicalDinucleotide.provenance, 'computed');
    ok(donor.canonicalDinucleotide.detail.invariant);
  });

  it('reports the canonical GT as retained for a neutral intronic change', () => {
    const pos = 1035;                       // within the donor window, not GT
    const mut = applyGenomicVariant(tx, { pos, ref: tx.baseAt(pos), alt: 'C' });
    const cmp = compareAuthenticSites(tx, mut, { pos }, models);
    const donor = cmp.find((c) => c.kind === 'donor');
    ok(donor.canonicalDinucleotide.value.includes('retained'));
  });

  it('lowers the donor score when the invariant G is lost', () => {
    const pos = 1031;
    const mut = applyGenomicVariant(tx, { pos, ref: tx.baseAt(pos), alt: 'A' });
    const donor = compareAuthenticSites(tx, mut, { pos }, models).find((c) => c.kind === 'donor');
    ok(donor.delta.value < 0, `delta was ${donor.delta.value}`);
    eq(donor.delta.units, 'bits');
  });

  it('does not report sites whose window excludes the variant', () => {
    const pos = 1055;                       // deep intronic, outside both windows
    const mut = applyGenomicVariant(tx, { pos, ref: tx.baseAt(pos), alt: 'C' });
    eq(compareAuthenticSites(tx, mut, { pos }, models).length, 0);
  });
});

describe('ONNX model slot', () => {
  it('reports unavailable rather than substituting the PWM', async () => {
    const r = await scoreWithOnnxModel(null);
    ok(isUnavailable(r));
    ok(r.reason.includes('SpliceAI2'), 'should warn about the licence restriction');
  });

  it('stays unavailable even when a model is declared', async () => {
    const r = await scoreWithOnnxModel({ modelUrl: 'x', name: 'OpenSpliceAI' });
    ok(isUnavailable(r));
    ok(r.reason.includes('never silently substituted'));
  });
});

describe('Training-site de-duplication', () => {
  const tx = plusTranscript();
  it('does not inflate n when the same transcript is supplied repeatedly', () => {
    const one = buildSpliceModels([tx]);
    const five = buildSpliceModels([tx, tx, tx, tx, tx]);
    // Both are refused, and for the same honest reason: still only 2 sites.
    eq(one.donor.detail.available, 2);
    eq(five.donor.detail.available, 2);
  });
});
