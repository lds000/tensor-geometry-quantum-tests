# Photon coincidence counts for the CHSH comparison

[Meraner et al., *Approaching the Tsirelson bound with a Sagnac source of polarization-entangled photons*, SciPost Physics **10**, 017 (2021)](https://doi.org/10.21468/SciPostPhys.10.1.017) report a polarization singlet experiment. The transcription source is [arXiv:2008.01575v2, Appendix C, Table A2, p. 9](https://arxiv.org/pdf/2008.01575v2#page=9). Pages 3–4 give the nominal analyzer angles. Appendix B describes the wave plate calibration.

## Transcription and setting convention

`meraner_counts.csv` contains the 16 published coincidence totals. Each projection was measured for 60 seconds per repetition, with 25 repetitions. We removed spaces separating groups of digits and regrouped the totals by analyzer setting. No counts were subtracted or rescaled.

Read `setting` as a two-character string. Its first digit selects Alice's analyzer (0° or 45°) and its second selects Bob's (22.5° or 67.5°). These are optical polarization angles. The corresponding Bloch sphere angles are twice as large. The plate motor angles in Table A2 include calibration adjustments.

In the column names, `p` denotes the nominal projection and `m` the orthogonal projection, with Alice first. To reproduce the grouping, number the 16 data rows of Table A2 from 1, ignoring headers and the final total. The entries below are source row numbers.

| Setting | Alice | Bob | pp | pm | mp | mm |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 00 | 0° | 22.5° | 1 | 2 | 5 | 6 |
| 01 | 0° | 67.5° | 3 | 4 | 7 | 8 |
| 10 | 45° | 22.5° | 9 | 10 | 13 | 14 |
| 11 | 45° | 67.5° | 11 | 12 | 15 | 16 |

## Reproducing the reported result

For each row, compute `N = pp + pm + mp + mm` and `E = (pp - pm - mp + mm) / N`. The CSV orders the settings as 00, 01, 10, 11. The paper orders the four terms as 00, 10, 01, 11. The absolute value removes the overall sign convention for the singlet.

| Setting | N | E |
| --- | ---: | ---: |
| 00 | 6,145,454 | −0.70979166 |
| 01 | 6,128,730 | +0.71440772 |
| 10 | 6,175,964 | −0.69513132 |
| 11 | 6,152,291 | −0.70344933 |

The total is 24,602,439 coincidences. Using unrounded correlations gives `S = abs(E00 - E01 + E10 + E11) = 2.8227800281`. The independent Poisson counting model in Appendix C, Eqs. (A3)–(A8), gives `sigma_S = sqrt(sum((1 - E**2) / N)) = 0.0005713306`, summed over the four settings.

## Scope

The data are aggregate counts from sequential projections. They support a comparison under fair sampling and stable calibration. The quoted uncertainty covers counting statistics. It does not cover all source, alignment, drift or detection effects. The totals contain no time tags or per-trial records and cannot support a loophole-free Bell analysis.
