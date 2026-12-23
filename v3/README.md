# Gaia DR3 × AllWISE | Reassessment of the infrared-excess star J032557.49+273436.3 with Gaia and SPHEREx | v3.0.0

Exploratory community data note, 23 December 2026. Prepared by SputnikKaputtnik with assistance from OpenAI Codex and Anthropic Claude. Not peer reviewed. The excess of J032557 was already known. No discovery, no confirmed debris disk and no artificial origin is claimed.

## Result

**J032557.49+273436.3** (Gaia DR3 118054327252408192) is a known excess source. [Azimlu et al. 2015](https://doi.org/10.1088/0004-6256/150/3/95) listed it as young stellar object candidate 17 in the Perseus OB2 field, with a model age near 6–9 Myr, and noted that they had no spectral or dynamical data to confirm membership. Our search recovered it independently. Its large 12 and 22 μm excess is one that public SPHEREx DR1 images independently support at 3–5 μm. Warm circumstellar dust is our preferred reading. A dusty galaxy almost exactly behind the star is unlikely but not excluded.

**J022422.24+163315.1** (Gaia DR3 79526061129736576) shows a 12 μm excess in AllWISE but none in SPHEREx up to 5 μm. Its origin stays open. Chance alignment with a background galaxy is a realistic explanation.

**Update, later on 23 December 2026:** a background galaxy is now very likely for J022422. The LOFAR Two-metre Sky Survey DR3 (Shimwell et al. 2026, [VizieR J/A+A/707/A198](https://doi.org/10.26093/cds/vizier/bc-p3/lbji)) lists a 144 MHz source, ILTJ022422.21+163315.2, with 1.37 ± 0.24 mJy, 0.7″ from the star. The position error is about 0.6″. From the local source density, an unrelated match within 1″ has a probability of about 0.02 %. A quiet Sun-like star at 384 pc is not expected to be detectable at this level, and the flux is typical of galaxies with similar 22 μm brightness. No image resolves a galaxy directly, so this is strong evidence and not proof. We no longer treat J022422 as a dust candidate. The v3.0.0 archive predates this update, and the measurements are unchanged.

| | J032557 | J022422 |
|---|---|---|
| Distance, G | 362 pc, 13.14 | 384 pc, 13.04 |
| LAMOST Teff, [Fe/H] | 5760 ± 28 K, −0.40 | 5782 ± 28 K, −0.33 |
| W3 excess | 3.19 mag | 1.16 ± 0.10 mag |
| W4 excess (photosphere assumed) | 4.42 mag | 3.4 ± 0.2 mag |
| SPHEREx excess at 4.6 μm | 0.90 ± 0.21 mJy | 0.13 ± 0.28 mJy |
| Mean excess 3–5 μm, rank among 15 stars | +10.9 %, 1st | +2.5 %, 3rd |
| Test of zero excess, 7 bands from 2.4 μm | χ² = 19.5 | χ² = 1.5 |
| Chance background matches expected in the whole search | about 0.0001–0.0005 | about 0.2–4, model dependent |

The last row is an expected count of unrelated sources over 345,929 searched stars. It is not the probability that a given star is affected.

## Interpretation of J032557

Model-dependent values: L_IR/L* ≈ 0.035 (0.027–0.045), dust near 260–350 K at roughly 0.6 au. A steady collisional cascade cannot sustain this at ages of 10 Myr or more in practice (10 of 200,000 model draws at 10 Myr, none at 1 Gyr or more). The dust would therefore be short-lived.

**Association membership is unlikely.** We matched the published candidate list to Gaia DR3. The 134 matches between 250 and 450 pc have median proper motion (5.0, −7.1) mas/yr, and 40 of them have a median radial velocity of 15.9 km/s. J032557 has (20.3, −8.1) mas/yr and 43.4 ± 2.8 km/s. It differs by 26 km/s tangentially and 28 km/s radially, about 38 km/s in total. Only 1.5 % of the candidates deviate as much tangentially, against a 90 % limit of 6.8 km/s. Youth inferred from membership therefore loses its support. A runaway or an unrelated young star is not excluded.

Points against a simple picture:
- The star looks mature. It is metal-poor, moves unlike the association, has normal Hα and Ca II H and K, and no secure TESS rotation period. This is circumstantial and not an age.
- W2 is nearly constant, while 14 of 17 comparison extreme debris disks vary.
- The WISE proper motion is 2.2–2.4σ smaller than Gaia's, which could hint at a static background source.
- The W3 position places the excess within 0.83″ of the star (95 %).

SPHEREx colours prefer hotter emission (680 K, 95 % range 450–950 K) than W3/W4 (about 316 K). A single 316 K component still fits acceptably once correlated errors are included (χ² = 11.4 for 7 bands). Hotter dust is a hint only. SPHEREx pixels are about 6″ and cannot separate star and galaxy.

## SPHEREx measurement

We cut small stamps from public DR1 level 2 images on the AWS mirror and measured each star in a 2.5 pixel aperture with a local background. J032557 has 173 usable measurements and J022422 has 180, from August 2025 and early 2026. For each target, 14 ordinary stars on largely the same exposures define the stellar spectrum. A constant and one slope term are fitted below 3 μm. Each control is processed against the remaining controls, and their covariance enters the χ² values.

Limits:
- Image quality flags were **not** applied. Outliers were removed statistically.
- Four model variants were tried. We adopted the one with the smallest control scatter. The J032557 excess beyond 3.8 μm is 12.0–13.0 % in all four. An earlier version with six controls and a more flexible model gave three to five times larger control scatter and was discarded.
- The aperture correction is fixed and not calibrated against SPHEREx catalogues.
- No independent team has repeated this reduction.

## Files

- `review_cases.csv`: the 116 cases left for review from 1,907 checked sources. Class A clean with low chance expectation (1), B clean but foreign source plausible or estimate unsafe (8), C image test inconclusive (1), D neighbour or offset warning (106). Expected counts are good to about a factor of 3. **Not a list of discoveries.**
- `J*/SPHEREx/phot.json`, `phot2.json`: single measurements. n source ("Ziel" is the target), lam and bw wavelength and bandwidth in μm, mjd (0 where the header value was missing), D detector, f and e flux and error in mJy, c centroid offset in pixels.
- `J*/excess_bands.csv`: binned excess for targets and controls.
- `code/`: scripts with German comments. Replay offline with NumPy and Matplotlib from this directory: `python code/spherex_auswertung.py`, with `SPX_ZIEL=J022422` for the second star.

## What would settle it

1. Adaptive optics imaging at 3.8 and 4.7 μm. A galaxy carrying the full excess would be only 2–3 mag fainter than the star. If present, it would lie within 0.1″ in about 4 % of cases.
2. An optical spectrum with R ≥ 25,000 for lithium.
3. A 5–28 μm spectrum with JWST/MIRI for silicates at rest or redshifted features.

## Prior work check, 23 December 2026

J032557 is listed in [Azimlu et al. 2015](https://doi.org/10.1088/0004-6256/150/3/95) (VizieR J/AJ/150/95, row 17).

**Correction, later on 23 December 2026:** J032557 is also a Class I/II young stellar object candidate in [Marton et al. 2016](https://doi.org/10.1093/mnras/stw398) (VizieR J/MNRAS/458/3479) and appears as AWI0005ykn in a [Disk Detective source list](https://github.com/nasa/PointCloudsVR/blob/master/data/particles/KnownGaiaStars/DR2/Disk_Detective.csv) in a NASA repository, public since 2019. How Disk Detective rated it is not known to us. Our first check had queried only the later Marton et al. 2019 catalogue and had not searched GitHub. The v3.0.0 archive predates this correction. Measurements and conclusions are unchanged.

Neither star was found in Contardo & Hogg ([arXiv:2403.18941](https://arxiv.org/abs/2403.18941)), Moór et al. ([arXiv:2103.00568](https://arxiv.org/abs/2103.00568)), [arXiv:2602.23004](https://arxiv.org/abs/2602.23004), [arXiv:2505.07602](https://arxiv.org/abs/2505.07602) or [arXiv:2405.02927](https://arxiv.org/abs/2405.02927). J032557 was also absent from VizieR J/ApJS/225/15, J/ApJS/212/10, J/AJ/153/165, J/ApJ/868/43 and J/AJ/167/275. OpenAlex full-text and Zenodo searches gave no further match for either star. SIMBAD was unavailable and ADS was not searched, so other mentions may exist.

## Credits

Text and derived tables CC BY 4.0, code MIT, subject to upstream rights. Uses ESA Gaia (DPAC), WISE and NEOWISE (UCLA, JPL/Caltech, NASA), SPHEREx (NASA, Caltech/JPL) via NASA/IPAC IRSA, LAMOST, TESS, 2MASS, LOFAR (LoTSS DR3) and VizieR (CDS). Versions 1 and 2 are unchanged.
