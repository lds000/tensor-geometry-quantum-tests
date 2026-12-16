# Can a shared information rule select the forces and their strengths?

**A conditional gauge group and a sharp obstruction to one common scale**

Study 5 · Version 5.0 · 16 December 2026 · AI-assisted preprint · Not peer reviewed

[Download every Study 5 edition and the collection](https://github.com/lds000/tensor-geometry-quantum-tests/releases/download/v5.0.0/study-5-all-editions.zip) · [Open all 93 research pages](collected-papers.pdf) · [Earlier reading editions](../whole-story/)

## Six ways to read Study 5

| Level | Title | Pages |
| --- | --- | ---: |
| Grade school | [The one-letter challenge](grade-school.pdf) | 2 |
| Middle school | [A code for a family of particles](middle-school.pdf) | 2 |
| High school | [How many ways can two lights be on?](high-school.pdf) | 4 |
| College | [Five slots, three forces and a gravity test](college.pdf) | 4 |
| Graduate | [A gauge group from a memory constraint](graduate.pdf) | 4 |
| Research | [Can a shared information rule select the forces and their strengths?](main.pdf) | 12 |

## What the calculation establishes

1. **A memory puzzle selects the block sizes, conditionally.** Two occupied slots among three can be identified by sending the missing label. With four slots, six pairs cannot fit into four perfectly distinguishable messages. Start with at least two labeled blocks, each with at least two slots. Require recall for every nonempty combination of blocks that leaves at least one block out. This forces two blocks, each of size two or three. The model assumes a left-handed family on the even exterior states. Requiring one gauge-invariant state makes the total odd, selecting 3 + 2.
2. **Consistency restricts the allowed transformations.** The largest connected block group free of the stated anomalies is the unit-determinant subgroup. Its action is the Standard Model product modulo a six-element kernel. This gives the known charge table of one family with a sterile singlet. Evidence that elementary particles obey our communication rule is missing.
3. **The gauge group leaves the force strengths free.** With a single uniform trace the three inverse couplings fail to meet in the one-loop Standard Model. Allowing two different positive slot weights permits an exact family of gauge fits. These fits use the measured couplings as inputs.
4. **The gravity prediction fails.** The same weighted Fermi entropy action with one common resolution predicts a reduced Planck mass below 4.005 × 10¹⁴ GeV, compared with 2.435 × 10¹⁸ GeV inferred from measured gravity. Its Newton constant would be over 36 million times too large. The paper derives the sharp limit analytically and gives a stress test. The result assumes negligible gravitational running, a fixed volume and no independent kinetic terms. It does not exclude other unification proposals.

![Left, the three running inverse couplings cross at different energies. Right, two upper bounds on the model's reduced Planck mass lie far below the value inferred from gravity.](comparison.png)

## Evidence and assumptions

The input couplings come from the 2026 Particle Data Group [Grand Unified Theories review](https://pdg.lbl.gov/2026/reviews/rpp2026-rev-guts.pdf#page=9) and [electroweak review](https://pdg.lbl.gov/2026/reviews/rpp2026-rev-standard-model.pdf#page=19). The [CODATA constants](https://physics.nist.gov/cuu/Constants/Table/allascii.txt) give the low-energy benchmark for Newton's constant. The [fermionic entropy formula](https://arxiv.org/abs/1809.02944), [spectral action](https://arxiv.org/abs/hep-th/0610241) and [exterior-algebra matter representation](https://arxiv.org/abs/0904.1556) have established precedents. Our paper explains the additional hypotheses and the specific inverse calculation. We report no new laboratory measurements.

- **Pages 2–4** cover the information task, anomalies, quotient group and charges.
- **Pages 5–6** derive the gauge and gravitational coefficients, and explain why unconstrained stationarity fails.
- **Pages 7–10** compare measured couplings, solve for every positive weight pair at each admissible scale and derive the gravitational bound.
- **Pages 11–12** discuss remaining freedom, limitations and references.

## Reproduce the study

Run at the repository root with Python 3.11.

```sh
python -m pip install -r requirements.txt
python src/unification.py --save data/unification.json --figure unification/comparison.png
python -m unittest discover -s tests -p test_unification.py -v
python -m unittest discover -s tests
```

[Computation](../src/unification.py) · [Saved inputs and results](../data/unification.json) · [Tests](../tests/test_unification.py) · [Manuscript](main.tex)

The independent checks use occupation-state enumeration, a symbolic polynomial calculation, numerical quadrature, linear programming and a separate numerical fit. The sensitivity box is a deliberate test using bounded input ranges and inverse-coupling shifts. It is not a probability estimate or a substitute for higher-order physics.

The diagrams are included. To build a paper from this directory with Tectonic, run `tectonic -X compile main.tex` or substitute the desired educational filename. To regenerate the memory-game figure run `python draw_pools.py` with ReportLab 5.1.3. To assemble the six research manuscripts and verify their text and rendered pages, run `python whole-story/collect.py --study-five` from the repository root with ReportLab and PyMuPDF 1.28.0.

Cite the lds000 research repository, *Can a shared information rule select the forces and their strengths?*, [version 5.0.0](https://github.com/lds000/tensor-geometry-quantum-tests/releases/tag/v5.0.0), 16 December 2026.
