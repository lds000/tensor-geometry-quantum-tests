# What can shared information explain?

**Six ways to read the complete project** · Version 4.0 · 16 December 2026 · AI-assisted research · Not peer reviewed

[Download every edition and the collected papers in one ZIP](https://github.com/lds000/tensor-geometry-quantum-tests/releases/download/v4.0.0/quantum-story-all-editions.zip) · [Open the 81-page collected volume](collected-papers.pdf)

A photon reaches a detector. A wave travels across space. A field bends the paths light can follow. What can we learn in each case by keeping track of which information survives the trip?

Each paper starts from the history of light and quantum physics. It covers the detector rule we ruled out, our conditional derivations of waves and gravity, arithmetic comparisons, and the puzzle of two networks with matching masses. The five shorter papers use different examples and levels of math. You can start anywhere.

| Level | Paper | Pages | Try this |
| --- | --- | ---: | --- |
| Grade school | [Can an arrow make it home?](grade-school.pdf) | 5 | Use pencils to compare waves and your arms to follow a half turn. |
| Middle school | [The mystery of the matching masses](middle-school.pdf) | 5 | Count photon pairs and solve a puzzle about a missing current. |
| High school | [What changes on the way back?](high-school.pdf) | 6 | Read experimental and simulated graphs, then predict which turns preserve an arrow. |
| College | [How much can a spectrum tell us?](college.pdf) | 6 | Reconstruct a current and calculate a network spectrum. |
| Graduate | [What survives a change of description?](graduate.pdf) | 6 | Derive the one-third wave result and reduce a twenty-dimensional eigenvalue problem. |
| Research | [Can particle masses reveal the symmetry of a quantum network?](../two-loops/main.pdf) | 12 | Follow the proofs, counterexamples and statistical test in Study 4 after a review of the series. |

## Read the original studies together

The [bookmarked volume](collected-papers.pdf) adds a contents page to the five research manuscripts. The printed numbers restart with each original paper. The PDF page numbers below count from the cover.

| PDF pages | Original paper | Central result |
| --- | --- | --- |
| 2–13 | [1 · Bell correlations](../paper/main.pdf) | A proposed four-outcome detector rule allows signaling. |
| 14–39 | [2 · Causal cones and waves](../reconstruction/main.pdf) | Six launches give an exact signed mean under free Weyl dynamics. |
| 40–62 | [3 · Gravity and gauge interactions](../interaction/main.pdf) | Extra response conditions can expose a current that gravity alone misses. |
| 63–69 | [3.1 · Absolute shtukas and gauge spectra](../shtukas/main.pdf) | A closed comparison reveals a twist. The prime-clock hypothesis needs extra physical input. |
| 70–81 | [4 · Two loops](../two-loops/main.pdf) | Two different rotation groups can give the same mass spectrum. |

The earlier [gravity-only reading editions](../reading-levels/) remain available. The published photon counts in Study 1 come from [Meraner and colleagues](https://doi.org/10.21468/SciPostPhys.10.1.017). We report no new laboratory observations. Our calculations leave the origin of the known particles and a quantum theory of gravity open.

## Rebuild the set

The named TeX files share [common.tex](common.tex). The figures are included. From this directory with Tectonic installed, run

```sh
tectonic -X compile grade-school.tex
tectonic -X compile middle-school.tex
tectonic -X compile high-school.tex
tectonic -X compile college.tex
tectonic -X compile graduate.tex
```

The fifth research manuscript is built from [two-loops/main.tex](../two-loops/main.tex). The optional [drawing script](draw_loops.py) and [volume builder](collect.py) use ReportLab 5.1.3 and PyMuPDF 1.28.0. From this directory run `python draw_loops.py` before compiling the papers to refresh the route diagram. Run `python collect.py` after the research PDFs are built. It reassigns internal links, adds bookmarks, and checks the extracted text and rendered pages against the source PDFs.
