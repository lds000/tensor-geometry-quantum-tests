# From shared information to a causal cone and Weyl dynamics

**A conditional reconstruction and a sharp six-direction speed test**

Research preprint · Version 2.0 · 16 December 2026 · AI-assisted · Not peer reviewed

[Read the 26-page paper](reconstruction/main.pdf) · [Download the PDF](https://github.com/lds000/tensor-geometry-quantum-tests/releases/download/v2.0.0/from-shared-information-to-weyl-dynamics-v2.0.pdf) · [Release notes](https://github.com/lds000/tensor-geometry-quantum-tests/releases/tag/v2.0.0) · [First study on Bell correlations](https://github.com/lds000/tensor-geometry-quantum-tests/releases/tag/v1.0.0)

## Can the way information travels determine a wave equation?

Imagine launching six wave packets with exactly the same shape. Give their internal two-level states six opposite orientations along three axes. Measure the displacement of each packet’s center along its initial direction, with the sign kept. How much of the initial velocity survives over a long exposure?

**In the ideal free Weyl model, the mean of the six signed projections reaches exactly one third of the limiting speed.** For a packet initially confined to a ball of radius R, this holds from time R/v onward. Here v is the signal speed. No spherical symmetry is needed. Individual axes can give very different answers.

![The three axis averages settle at different levels while their mean is one third. A second graph compares the massless and massive response of a Gaussian packet.](reconstruction/exposure.png)

In the asymmetric simulation the three opposite-input pair means were 0.291500, 0.221859 and 0.486641. The mean agreed with 1/3 to within 10⁻¹³ on a 96³ grid. An independent four-component calculation shows how a mass gap changes the long-time response. These numbers are simulations. A positive-energy electron beam does not realize the specified two-branch preparation.

## What follows from which assumptions?

| Question | What the calculation uses | Where to look |
| --- | --- | --- |
| Why complex amplitudes? | A limit on simultaneous encoding, reversible interactions, symmetry and local tomography select a complex qubit representation using published reconstruction theorems. | [Section 2](reconstruction/bits.tex) |
| Why a spacetime cone? | Calibrated, additive qubit records must exhaust possible relay displacements and respect rotations. The determinant gives the interval in 3+1 dimensions. | [Sections 3–4](reconstruction/events.tex) |
| What fixes motion? | A coherent spatial register, homogeneous unitary dynamics, exact finite propagation and access to the fastest signals by the same modes give a Weyl equation. A parity-related second copy permits a free mass parameter. | [Sections 5–6](reconstruction/dynamics.tex) and [Appendix A](reconstruction/propagation.tex) |
| How can energy be positive? | Adding a canonical particle and antiparticle construction gives a stable free field. With this particular mode assignment the fermionic choice preserves locality. | [Section 7](reconstruction/fields.tex) |
| What could a laboratory test? | Calibrate the initial velocity matrix, measure six endpoint displacements, vary the exposure time and compare with independent internal-state measurements. | [Exposure theorem](reconstruction/exposure.tex), [mass dependence](reconstruction/gap.tex) and [protocol](reconstruction/tests.tex) |
| What stays undetermined? | Local clocks can define curved cones. Current conservation still allows inequivalent phase connections and leaves gravitational dynamics open. | [Clocks](reconstruction/clocks.tex) and [local dynamics](reconstruction/local.tex) |

### Two different uses of six measurements

The **speed test** asks whether any preparations can approach the limiting speed along six signed laboratory axes. If each projection reaches at least 99% of that speed, every pure internal state must reach at least about 96.97% under the stated assumptions. A worked example attains the bound.

The **exposure test** keeps the input envelope fixed and uses prescribed spin preparations. Its one-third result follows from an autocorrelation that vanishes when the packet’s translated copies no longer overlap. Gaussian tails give a smooth approach instead. The full matrix calculation also predicts that the symmetric part stops changing and the antisymmetric part decays inversely with exposure time.

### Where arithmetic tensor geometry enters

Place each pure state at half its Bloch vector. The geometric price of a binary wire between two sites then equals their optimal discrimination bias for equal priors. A weighted sum of squared pair prices gives the normalized squared interval. The full shared-label price fails this test because it can vary with the ensemble representing a single state. A second identity uses the curvature of the two-site capacity function. The placement and the physical interpretation are additional choices. The original tensor results are cited in the [bibliography](reconstruction/references.tex).

**Scope.** This is a conditional mathematical model with falsifiable internal consistency tests. It does not establish a unified theory, a novel particle, a violation of quantum mechanics or a new experimental discovery.

## Reproduce the second study

Use Python 3.11 in an isolated environment. From the repository root run

```sh
python -m pip install -r requirements.txt
python src/reconstruction.py
python src/packet_check.py
python src/exposure.py
python src/gap_check.py
python -m unittest discover -s tests -v
```

The programs run offline after installation. The tests include the first study. To refresh the [analytic examples](data/reconstruction.json), both figures and the paper, use [Tectonic](https://tectonic-typesetting.github.io/) and run

```sh
python src/reconstruction.py --save data/reconstruction.json --figure reconstruction/speeds.png
python src/transport_figure.py
cd reconstruction
tectonic -X compile main.tex
```

Tectonic 0.17.0 was used. The first compilation can download dependencies. Periodic Fourier grids test example solutions. They cannot prove strict support in the continuum. The proofs have not been checked by a proof assistant. No raw experimental data are claimed for the second study.

---

## First study · Binary agreement and the price of stronger Bell correlations

**A test of a measurement rule inspired by arithmetic tensor geometry**

Research preprint · Version 1.0 · 16 December 2026 · AI-assisted · Not peer-reviewed

[Read the 12-page paper](paper/main.pdf) · [Derivation](paper/derivation.tex) · [Photon counts and provenance](data/README.md) · [Numerical results](data/results.json) · [Release](https://github.com/lds000/tensor-geometry-quantum-tests/releases/tag/v1.0.0)

### Can one geometric rule predict which detector clicks?

A polarizing beam splitter has two outputs. A pair of such devices has four joint outcomes. We found that a geometric rule that gets every isolated two-outcome probability right can give dramatically different answers when it chooses among the four outcomes at once.

**The proposed universal rule fails.** In one example, changing Bob’s measurement basis shifts Alice’s probability from 75% to 79.16%, even though their particles were prepared independently. Repeating the experiment would let Alice read Bob’s choice without a message. This violates no-signaling.

![Left, the tetrahedral rule raises positive Bell correlations above the Born line. Right, the corresponding change in one observer’s local probability peaks near 4.33 percentage points.](paper/response.png)

### What the first paper establishes

1. **An exact correlation curve.** We start from the common random vector in [Theorem B.1 of Arithmetic tensor geometry](https://github.com/openai/math/blob/2c4c41bc28c6b9ea621a8ca587988cfff55c269c/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L7462-L7480). We add a physical hypothesis. Four detector labels occupy a regular tetrahedron of unit edge length, and the outcome with the greatest randomly shifted log weight wins. Appendix A derives a one-dimensional integral. Appendix B checks it by integrating over directions in space.
2. **A quantitative obstacle.** For a class of rules that act on the list of weights alone, the signed Bell excess at the usual settings equals eight times a remote probability change in a specific product-state experiment. This identity ties both effects to the same four weights.
3. **A conditional recovery of the Born rule.** Given Hilbert-space amplitudes, ordinary remote basis rotations and the same permutation-equivariant probability rule across contexts, with zero weights ignored, no-signaling forces squared-amplitude probabilities. Proposition 3 does not require prior calibration of the binary rule. If the remote changes are uniformly bounded by ε, each probability is within 4ε of its squared amplitude.
4. **Two proposed measurements.** Alternating sums of polarization correlations at six and ten equally spaced angles vanish in the ideal linear quantum experiment. The candidate has a specific nonzero pair of values. The second scan rejects a simple cubic distortion that could mimic a signal in the first.

These are deductions about a proposed detector rule. The tensor theorem itself describes an optimization. The article explains why one common procedure for grouping probabilities works for thermal occupations, interference and entangled measurements once the physical inputs are supplied. It leaves the origin of those inputs, quantum dynamics and particle interactions open.

### First study results at a glance

| Quantity | Standard quantum prediction | Geometric hypothesis | Published data reanalyzed |
| --- | ---: | ---: | ---: |
| CHSH magnitude at nominal angles | 2.828427 | 3.156852 | 2.822780 ± 0.000571 |
| Alice’s probability shift at the matched product setting | 0 | +0.041053 | Unmeasured here |
| Six-angle alternating mean | 0 | −0.055488 | Unmeasured here |
| Ten-angle alternating mean | 0 | −0.002804 | Unmeasured here |

The 24,602,439 coincidences come from [Meraner et al., SciPost Physics 10, 017 (2021)](https://doi.org/10.21468/SciPostPhys.10.1.017), Appendix C, Table A2. We recomputed the correlations from their projection totals. The quoted uncertainty covers counting statistics. The experiment used sequential projections. It provides a useful benchmark, with important limitations for a rule that depends on how outcomes are grouped. No new laboratory measurements were made.

### Reproduce the first study

Use Python 3.11 in an isolated environment. From the repository root, run

```sh
python -m pip install -r requirements.txt
python src/analysis.py
python src/crosscheck.py
python -m unittest discover -s tests -v
```

The calculations run offline after installation. To refresh the tracked report, add `--save data/results.json` to the analysis command. The tests check agreement of both integrals, endpoints, the slope, the Bell and remote-shift identity, the angular predictions, the published aggregate and the stored numerical report. They do not constitute formal verification of the proofs.

To rebuild the figure and manuscript, install [Tectonic](https://tectonic-typesetting.github.io/) and run

```sh
python src/figures.py
cd paper
tectonic -X compile main.tex
```

The first typesetting run may download LaTeX dependencies. The PDF was built with Tectonic 0.17.0. The numerical values are reproducible to the precision reported. Font and timestamp metadata can vary between builds.

## Status and citation

This repository presents two exploratory mathematical studies. OpenAI Codex generated the manuscripts and calculations at the repository owner’s request, with multiple AI agents contributing to the second paper. The work has no journal acceptance, institutional endorsement or claim of research priority. The cited OpenAI manuscripts are separate works. The public mathematical inputs are used as stated. Their Lean proofs were not rebuilt here.

Use [CITATION.cff](CITATION.cff) for the second study or the [archived citation](https://github.com/lds000/tensor-geometry-quantum-tests/blob/v1.0.0/CITATION.cff) for the first study. Each paper includes primary references. The data directory documents the source of every experimental count in the first paper.
