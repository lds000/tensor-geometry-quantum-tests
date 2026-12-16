# Can particle masses reveal the symmetry of a quantum network?

**Four measurements, two closed paths and an ambiguity in the spectrum**

[Read the research paper](main.pdf) · [Download the PDF](https://github.com/lds000/tensor-geometry-quantum-tests/releases/download/v4.0.0/two-loops-and-quantum-symmetry.pdf) · [Six reading levels](../whole-story/) · [All research papers](../whole-story/collected-papers.pdf)

## What changes when a second path is added?

Each station can compare a two-level signal with its neighbors. The three links on each side make a closed circuit. A single circuit always leaves an axis of the internal arrow fixed. A second circuit can eliminate every shared fixed direction, leaving the uniform scalar mode.

The model assumes five sites with equal gauge kinetic terms, six links of equal stiffness, no other mass mixing and coherent unitary transport. The squared masses are eigenvalues of a quadratic form. A *return loss* is the probability that an entangled pair fails a test for its initial state after one member travels around a circuit. Products act rightmost first.

| Model | A | B | BA | BA² | Number of possible internal rotations |
| --- | ---: | ---: | ---: | ---: | --- |
| Finite | 75% | 75% | 75% | 100% | 12 |
| Dense | 60% | 90% | 100% | 90% | Can approximate every rotation |

![The calculated squared mass spectra coincide while four return probabilities differ.](comparison.png)

Both models have exactly the same twenty masses with the same multiplicities. The four loss probabilities recover the ordered rotations up to a shared frame choice and predict the spectrum up to a common scale. A single measurement on A tells these two particular examples apart. Changing only the left loop's stiffness gives a second test.

The generated rotations, local gauge freedom and unbroken background symmetries are different mathematical objects. The two-level model cannot tell us that the weak interaction in nature was selected by these rules. This AI-assisted preprint is exploratory and has not been peer reviewed.

## Reproduce

Use Python 3.11 at the repository root.

```sh
python -m pip install -r requirements.txt
python src/two_loops.py --save data/two_loops.json --figure two-loops/comparison.png
python -m unittest discover -s tests -p test_two_loops.py -v
python -m unittest discover -s tests
cd two-loops
tectonic -X compile main.tex
```

[Direct calculation](../src/two_loops.py) · [Saved results](../data/two_loops.json) · [Tests](../tests/test_two_loops.py) · [TeX source](main.tex)

The code constructs a 24 by 20 matrix of transported differences. A second calculation uses the four return probabilities and a cubic. The comparison of the two is a numerical cross-check. The paper proves the determinant identity and explains the assumptions needed for a laboratory comparison.

The inverse moment formulas use complete, exact spectra. With finite precision the paper gives a conservative test of density using probability intervals. The code's exact-input spectral routine is for compatible synthetic data.

## Cite

lds000 research repository. *Can particle masses reveal the symmetry of a quantum network?* Research preprint, 16 December 2026. [Version 4.0.0](https://github.com/lds000/tensor-geometry-quantum-tests/releases/tag/v4.0.0).
