# Binary agreement and the price of stronger Bell correlations

**A test of a measurement rule inspired by arithmetic tensor geometry**

Research preprint · Version 1.0 · 16 December 2026 · AI-assisted · Not peer-reviewed

[Read the 12-page paper](paper/main.pdf) · [Derivation](paper/derivation.tex) · [Photon counts and provenance](data/README.md) · [Numerical results](data/results.json) · [Release](https://github.com/lds000/tensor-geometry-quantum-tests/releases/tag/v1.0.0)

## Can one geometric rule predict which detector clicks?

A polarizing beam splitter has two outputs. A pair of such devices has four joint outcomes. We found that a geometric rule that gets every isolated two-outcome probability right can give dramatically different answers when it chooses among the four outcomes at once.

**The proposed universal rule fails.** In one example, changing Bob’s measurement basis shifts Alice’s probability from 75% to 79.16%, even though their particles were prepared independently. Repeating the experiment would let Alice read Bob’s choice without a message. This violates no-signaling.

![Left, the tetrahedral rule raises positive Bell correlations above the Born line. Right, the corresponding change in one observer’s local probability peaks near 4.33 percentage points.](paper/response.png)

## What the paper establishes

1. **An exact correlation curve.** We start from the common random vector in [Theorem B.1 of Arithmetic tensor geometry](https://github.com/openai/math/blob/2c4c41bc28c6b9ea621a8ca587988cfff55c269c/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L7462-L7480). We add a physical hypothesis. Four detector labels occupy a regular tetrahedron of unit edge length, and the outcome with the greatest randomly shifted log weight wins. Appendix A derives a one-dimensional integral. Appendix B checks it by integrating over directions in space.
2. **A quantitative obstacle.** For a class of rules that act on the list of weights alone, the signed Bell excess at the usual settings equals eight times a remote probability change in a specific product-state experiment. This identity ties both effects to the same four weights.
3. **A conditional recovery of the Born rule.** Given Hilbert-space amplitudes, ordinary remote basis rotations and the same permutation-equivariant probability rule across contexts, with zero weights ignored, no-signaling forces squared-amplitude probabilities. Proposition 3 does not require prior calibration of the binary rule. If the remote changes are uniformly bounded by ε, each probability is within 4ε of its squared amplitude.
4. **Two proposed measurements.** Alternating sums of polarization correlations at six and ten equally spaced angles vanish in the ideal linear quantum experiment. The candidate has a specific nonzero pair of values. The second scan rejects a simple cubic distortion that could mimic a signal in the first.

These are deductions about a proposed detector rule. The tensor theorem itself describes an optimization. The article explains why one common procedure for grouping probabilities works for thermal occupations, interference and entangled measurements once the physical inputs are supplied. It leaves the origin of those inputs, quantum dynamics and particle interactions open.

## Results at a glance

| Quantity | Standard quantum prediction | Geometric hypothesis | Published data reanalyzed |
| --- | ---: | ---: | ---: |
| CHSH magnitude at nominal angles | 2.828427 | 3.156852 | 2.822780 ± 0.000571 |
| Alice’s probability shift at the matched product setting | 0 | +0.041053 | Unmeasured here |
| Six-angle alternating mean | 0 | −0.055488 | Unmeasured here |
| Ten-angle alternating mean | 0 | −0.002804 | Unmeasured here |

The 24,602,439 coincidences come from [Meraner et al., SciPost Physics 10, 017 (2021)](https://doi.org/10.21468/SciPostPhys.10.1.017), Appendix C, Table A2. We recomputed the correlations from their projection totals. The quoted uncertainty covers counting statistics. The experiment used sequential projections. It provides a useful benchmark, with important limitations for a rule that depends on how outcomes are grouped. No new laboratory measurements were made.

## Reproduce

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

This repository presents an exploratory mathematical study, including a negative result. OpenAI Codex generated the manuscript and calculations at the repository owner’s request. The work has no journal acceptance, institutional endorsement or claim of research priority. The cited OpenAI manuscripts are separate works. The public mathematical inputs are used as stated. Their Lean proofs were not rebuilt here.

Use [CITATION.cff](CITATION.cff) for the versioned repository citation. The paper includes primary references and the data directory documents the source of every count.
