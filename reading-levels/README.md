# Gravity and particles at six reading levels

Pick the question you’d like to start with. Each PDF stands on its own. The school editions use diagrams and worked puzzles. The graduate notes give a shorter route through the proof.

**[Download all six PDFs in one ZIP](https://github.com/lds000/tensor-geometry-quantum-tests/releases/download/v3.0.0/gravity-reading-editions.zip)**

| Reader | Start here | Download |
| --- | --- | --- |
| Grade school, roughly 8–11 | [Could the dark detector click?](grade-school.pdf) · 2 pages · Bring two pencils. | [PDF](https://github.com/lds000/tensor-geometry-quantum-tests/releases/download/v3.0.0/grade-school.pdf) |
| Middle school | [The case of the missing current](middle-school.pdf) · 3 pages · Try a counting experiment and a four-clue puzzle. | [PDF](https://github.com/lds000/tensor-geometry-quantum-tests/releases/download/v3.0.0/middle-school.pdf) |
| High school | [What can a dark detector tell us?](high-school.pdf) · 3 pages · Can gravity miss a mistake in the electric current? | [PDF](https://github.com/lds000/tensor-geometry-quantum-tests/releases/download/v3.0.0/high-school.pdf) |
| College | [Can interference reveal a missing force law?](college.pdf) · 4 pages · Work through the equations with calculus and linear algebra. | [PDF](https://github.com/lds000/tensor-geometry-quantum-tests/releases/download/v3.0.0/college.pdf) |
| Graduate | [Gauge dynamics as a compatibility condition](graduate.pdf) · 4 pages · Study how the local metric can respond to a field change. | [PDF](https://github.com/lds000/tensor-geometry-quantum-tests/releases/download/v3.0.0/graduate.pdf) |
| Research | [When does information balance imply gravity and gauge interactions?](../interaction/main.pdf) · 23 pages · Full derivations and references. | [PDF](https://github.com/lds000/tensor-geometry-quantum-tests/releases/download/v3.0.0/information-gravity-and-gauge-interactions-v3.0.pdf) |

## What the editions share

All six versions cover the third study. We test what can be inferred from comparing information along two routes and how the energy of a field affects spacetime. The connection to gravity requires extra assumptions. A simple hidden-circle model predicts the wrong mass for the electron. The work is an AI-assisted exploratory preprint, with no claim of experimental discovery or peer review.

The [research paper](../interaction/main.pdf) gives the qualifications and sources for all the shorter versions. [Study 1](../paper/main.pdf) and [Study 2](../reconstruction/main.pdf) remain separate publications.

## Rebuild the educational PDFs

The matching TeX files use [common.tex](common.tex). The diagrams are included as vector PDFs. With [Tectonic](https://tectonic-typesetting.github.io/) installed, run the following from this folder.

```sh
tectonic -X compile grade-school.tex
tectonic -X compile middle-school.tex
tectonic -X compile high-school.tex
tectonic -X compile college.tex
tectonic -X compile graduate.tex
```

To regenerate the two diagrams, first install ReportLab 5.1.3 and run `python draw.py`. Only the diagrams need ReportLab.
