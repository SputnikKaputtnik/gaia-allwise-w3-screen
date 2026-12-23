# Gaia DR3 × AllWISE | 318,425 W3 non-selections

[Version 3 supplement](v3/README.md) · Gaia motion and SPHEREx check of two infrared-excess stars, 23 December 2026.

[Zenodo DOI 10.5281/zenodo.25377662](https://doi.org/10.5281/zenodo.25377662) · [Version 2 supplement](v2/README.md) · [Download v2.0.0](https://github.com/SputnikKaputtnik/gaia-allwise-w3-screen/releases/tag/v2.0.0) · Follow-up of 558 separate stars, independent W4 image tests and 18 NEOWISE light curves. The original ledger below is unchanged.

**17 December 2026 · v1 · SputnikKaputtnik · exploratory, AI-assisted archival analysis**

This ledger answers a limited question. Did a particular Gaia DR3 and AllWISE match fall below the joint selection criteria in two related 12 μm colour screens? For every listed pair, yes. It records work already done so that other observers can identify exact repeats and decide which objects merit a different test.

**Do not use this as a veto list.** A row does not rule out dust, excess emission, variability or artificial heat. Absence from the ledger conveys no result. There are no object-level W4 exclusions or limits on reprocessed luminosity here. Follow-up candidates, ambiguous cases and the identities of flagged sources are omitted.

## Find a source

Keep identifiers as strings. Spreadsheet software can silently change Gaia IDs. For a Gaia DR3 source, take the first two digits after left-padding to 19 digits and open the corresponding CSV under [data](data/). For example, 9281425163264 is in [00.csv](data/00.csv). The [index](index.csv) lists ranges, counts and SHA-256 digests.

After downloading this repository, run `python audit.py 9281425163264` or `python audit.py J030039.59+001200.4` using Python 3.9+. With no arguments the same script checks every digest, unique identifier, count and decision. The data are sorted by numeric Gaia ID.

## Accounting

| Distance proxy | Screened | Red flags | Blue controls | Reference matches withheld after cuts | Listed |
|---|---:|---:|---:|---:|---:|
| Near, parallax >5 mas | 142,296 | 398 | 11 | 61 | 141,826 |
| Outer, 10/3 < parallax ≤5 mas | 177,464 | 833 | 13 | 19 | 176,599 |
| Total | 319,760 | 1,231 | 24 | 80 | 318,425 |

The primary rule flagged 965 red and 12 blue. The exploratory, more sensitive rule added 266 red and 12 blue. We then withheld **all 80** otherwise eligible matches in [Mizuki et al. 2024, AJ 167, 275](https://doi.org/10.3847/1538-3881/ad3df8), including 4 with the W3 flag and 26 with only the W4 flag. We used exact numeric ID matching against GaiaEDR3 in [VizieR J/AJ/167/275](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/AJ/167/275). This is one reference catalogue, not a comprehensive literature review. [Counts by stage](counts.csv).

## Measurement and replay

Input catalogues in the [ESA Gaia Archive](https://gea.esac.esa.int/archive/) are gaiadr3.gaia_source, gaiadr3.allwise_best_neighbour and gaiadr1.allwise_original_valid. Join the first two by source_id, then the third by allwise_oid. For a listed pair, confirm the designation before evaluating the photometry. [score.py](score.py) uses the frozen [models](models.json) and NumPy. Its arguments in order are the Gaia DR3 ID, parallax (mas), G, BP−RP, AllWISE W1, W2, W3 profile magnitudes and their three magnitude errors. It returns two triples in the same order as the six numerical columns in each data file. This reproduces the scores for published objects without requiring the omitted rows. The release does not provide the full training sample.

For both primary and local columns, all three quantities are in magnitudes.

* **delta** is the observed (W1+W2)/2 − W3 colour minus its fitted expectation.
* **scale** is the square root of (σ1²+σ2²)/4 + σ3² + intrinsic scatter².
* **half_color** is half the absolute residual in W1−W2. Subtracting it from the absolute delta enforces consistency between the two short-wave colours.

A red or reflected blue flag occurs if |delta| reaches the largest of the floor, the multiple of scale and 0.04 + half_color. Primary settings are 0.09 mag and 4 times scale. The local rule uses 0.08 mag and 3.5 times scale. The sign gives the direction. Each row failed to reach this joint boundary in both tests. Values are rounded to nine decimal places for the audit. Neither the scaled residual nor the sample fraction is a probability.

The primary model used two folds of the near sample. Fold assignment is the last byte of SHA-256 of the decimal Gaia ID modulo 2. A near star used the opposite fold. Outer stars used the mean prediction and mean intrinsic variance from both near fits. The local model uses opposite-fold fits in each distance shell. Thus the near predictions coincide. The two screens share observations and cannot establish independent confirmation.

Each fit used seven iteratively reweighted ridge regressions of both colours on linear splines in BP−RP and terms in apparent G and absolute G. The ridge term is 0.05 on the diagonal. After each fit, weights fall inversely beyond a maximum absolute centred residual of 1.5 robust scales across the two colours. Scales use 1.4826 times median absolute deviation with a 0.015 mag floor. Intrinsic variance is estimated in 0.2 mag BP−RP bins by subtracting median measurement variance from robust variance, with the same floor and 0.04 mag fallback scatter for fewer than 40 stars.

## Selection and limitations

The parent sample required G from 9 to 14, |Galactic latitude| >20°, BP−RP from 0.6 to 3.2, RUWE <1.4, parallax signal-to-noise ≥10 and nominal distance below 300 pc. Absolute G lay between 1+2.5(BP−RP) and 5.5+3.5(BP−RP). An earlier pilot was excluded from the near sample, including the Gaia ID interval [1.2×10¹⁸,1.8×10¹⁸) for parallax >10 mas where it overlapped. This selection is incomplete.

We required a single best-neighbour match, no mates, separation and proper-motion-adjusted positional residual each ≤1 arcsecond, unique AllWISE IDs, ext_flag 0, W1–W3 contamination flags 0, photometric grades A/B, positive errors ≤0.15 mag and magnitudes W1 ≥8, W2 ≥7, W3 ≥4. Most listed stars received catalogue screening only. No blanket image vetting is implied.

As a sensitivity check, a synthetic 300 K component at 0.1% of the luminosity of an assumed 4,000 K star was added to 318,517 initially non-red control cases using monochromatic blackbody ratios and fixed errors. The primary rule recovered 121,070 (38.0%) and the union 150,971 (47.4%). The control set precedes the final blue and reference exclusions. These illustrative recoveries emphasize that many weak signals can escape both cuts. They cannot establish completeness for real stars.

## Credits and reuse

Analysis and audit by [@SputnikKaputtnik](https://github.com/SputnikKaputtnik) with OpenAI Codex assistance. Numerical selection was performed in Python. Please cite this repository with its commit identifier, the survey teams and the comparison catalogue. Original text and derived tabulations are shared under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The original scripts are provided under the [MIT license](LICENSE-CODE). The underlying surveys retain their own attribution terms.

This analysis uses ESA Gaia mission data processed by the Gaia Data Processing and Analysis Consortium (DPAC), funded by national institutions participating in the Gaia Multilateral Agreement. See [Gaia DR3](https://doi.org/10.1051/0004-6361/202243940) and the [mission credits](https://www.cosmos.esa.int/web/gaia/credits).

AllWISE combines WISE and NEOWISE products. Credit goes to UCLA and NASA's Jet Propulsion Laboratory at Caltech for WISE and JPL/Caltech for NEOWISE. NASA funded both projects. See the [AllWISE acknowledgments](https://irsa.ipac.caltech.edu/data/WISE/docs/release/AllWISE/expsup/sec1_6b.html). We also used the VizieR catalogue service at CDS, Strasbourg, France.
