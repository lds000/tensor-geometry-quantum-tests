# What can a closed comparison reveal?

**Absolute shtukas and a test of gauge spectra**

[Read the seven-page companion](main.pdf) · [Download the PDF](https://github.com/lds000/tensor-geometry-quantum-tests/releases/download/v3.1.0/absolute-shtukas-and-gauge-loops.pdf) · [Main paper](../interaction/main.pdf) · [Six reading levels](../reading-levels/)

AI-assisted research note · 16 December 2026 · Version 3.1 · Not peer reviewed

## What we could review

Levent Alpöge's [announcement, item 6](https://x.com/__alpoge__/status/2130080183470411888) describes a candidate notion of absolute shtuki. In a [14 December update](https://mathoverflow.net/a/519575), Peter Scholze says Alpöge told him that the released Lean proofs omit the definition. We did not locate a public technical account of that candidate. [Independent checks of 41 statements](https://math.mit.edu/~drew/alpoge-anon-claude/) concern the specified theorems. They do not establish the missing definition.

[Héctor Pasten's shadow analogy](https://www.scientificamerican.com/article/anthropic-employee-claims-to-have-toppled-several-of-maths-most-famous-problems/) was explicitly a guess. The technical discussion in this note uses [established shtukas over function fields](https://arxiv.org/abs/2411.10248) and [Scholze's proposed global geometry, pages 85–86](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=85). A comparison can go around a cycle, return to its original starting point and retain information that survives a change of local coordinates.

## What the idea changes in our model

Imagine three laboratories that compare a signal with each neighbor. Where you start and how you label the signal can vary. Whether a complete circuit alters the signal is something the laboratories can check together.

We took that question to a [known class of gauge models](https://arxiv.org/abs/hep-ph/0105239). Two backgrounds have identical local energy and different numbers of massless modes. The spectrum tells us the probability that an entangled reference fails to return to its starting state. A separate path reference can detect an overall phase lost by both of these measurements.

![Left, a twist splits the mass spectrum. Right, an entangled reference and a calculation from all twelve masses give identical failure probabilities.](spectrum.png)

| Page | What to look for |
| --- | --- |
| 1–2 | What the sources say, an example with a zero and a pole, and the distinction between local and global shtukas |
| 3–4 | Extra assumptions for gauge fields, the first spectral moment that detects a complete circuit and an unequal-weight extension |
| 5 | An entangled-pair test and two spectra with the same local energy |
| 6 | Why three exact prime readings fix a rate while noisy readings can fit almost anything, plus a prediction under an independent rate bound |
| 7 | How to reject a shared generator using four measurements, with a finite-sample threshold |

The additional hypothesis that each prime samples the same generator at the logarithm of that prime is speculative. No physical assignment of prime labels to elementary particles is established. The examples are numerical calculations under ordinary quantum mechanics. The proposal does not derive a new force or a new particle.

## Reproduce the calculations

From the repository root with Python 3.11, run

```sh
python -m pip install -r requirements.txt
python src/transport_cycle.py --save data/transport_cycle.json --figure shtukas/spectrum.png
python -m unittest discover -s tests -p test_transport_cycle.py -v
```

The [code](../src/transport_cycle.py) constructs the quadratic form directly in a Hermitian basis. The [tests](../tests/test_transport_cycle.py) compare it with the separate phase formula, check changes of frame and unequal weights, and exercise the four-measurement test. The [saved results](../data/transport_cycle.json) include the two rates that agree on labels 2 and 3. To build the [manuscript](main.tex) from this directory, run `tectonic -X compile main.tex`.

For citation use lds000 research repository, *What can a closed comparison reveal? Absolute shtukas and a test of gauge spectra*, v3.1.0, 16 December 2026. [Versioned release](https://github.com/lds000/tensor-geometry-quantum-tests/releases/tag/v3.1.0).
