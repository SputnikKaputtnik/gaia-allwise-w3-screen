# Gaia DR3 × AllWISE | W3 follow-up and W4 sensitivity | v2.0.0

Exploratory community data note, 18 December 2026. Prepared by SputnikKaputtnik with OpenAI Codex assistance. No discovery claim. [The v1 ledger](https://github.com/SputnikKaputtnik/gaia-allwise-w3-screen/tree/85e100cd3de6a1d01b9a62e2e7aaa2e88cd42731) covers 318,425 non-selections from 319,760 matches. This supplement follows 558 different targets. Controls can occur in v1. Neither table excludes weak emission. Treat IDs as strings.

## Independent W4 check

The combined screen flagged 25.5% of the 3″ trials versus 16.4% for the original rule, and 56.8% versus 42.3% at 5″. The standalone core rule underperformed the original at both separations. Retain the original and use the core test only as a supplement. The development sample overstated standalone performance. Different field populations and the recalculated background also limit direct comparison. The increase from 13 to 19 alerts among 160 unchanged fields implies extra review work. See extra_alerts.csv for the six additional flags. Control status means eligibility for evaluation, not ground truth or absence of emission. No automatic rejection is justified.

Read [VALIDATION.md](VALIDATION.md) for counts, paired uncertainty and limits, and [PLAN.md](PLAN.md) for the frozen selection. Independent refers to previously unused image fields from the same catalogue. The validation has no external labels for real blends. Do not equate all alerts with contaminants. Calibration and validation use different stars.

- selection.csv freezes identifiers, J2000 sky coordinates in degrees at the AllWISE position, W4 magnitude and catalogue error. sample.csv adds absolute ecliptic and Galactic latitudes in degrees and W1/W4 SHA256 hashes. reference.csv contains the 140 calibration stars and angular metrics in arcseconds. The selection excludes pre-existing local image IDs. It is reproducible from the manifest, not from a fresh catalogue query alone.
- validation.csv gives one original per source and paired simulations where both rules were clear. Orientation is the seeded trial index. The legacy rule compares offset, width and centroid displacement to the 95th percentiles of 40 nearest reference stars. The core rule uses a gradient-corrected W4 dipole at W1, normalized using 16 background locations and a 0.35 arcsec floor. Its score is dimensionless. Threshold 2.541440495142383 was fixed using development data. Code −1 means insufficient quality. Simulations hold W1 fixed and move half the fitted W4 Gaussian flux. The sky estimator is recalculated. The combined rule retains any alert.
- development.csv separately aggregates 186,575 earlier image simulations on the 20 originally clear targets. Band 3 or 4, offset in arcseconds, displaced fraction, trial counts and original outcomes. These were used in development and must not be pooled with validation.

## Review of the six additional alerts

The original counts remain frozen. Five cases were clear under the legacy rule and one was inconclusive. The following sensitivity check uses the same images and cannot establish the presence or absence of real companions.

| AllWISE | Alerts out of 9 | Aligned fits / usable | Interpretation |
|---|---:|---:|---|
| J022222.86-661231.8 | 9 | 4/4 | Persistent directional asymmetry. Offset size varies from 2.76 to 6.74 arcsec. Prioritize independent imaging. |
| J063128.08-785014.1 | 7 | 0/0 | No usable W4 Gaussian fit. Position unresolved. |
| J150804.74+694357.4 | 4 | 4/4 | Direction consistent, threshold sensitive to sky sampling. |
| J020333.30+123504.4 | 3 | 4/4 | Direction consistent, threshold sensitive to sky sampling. |
| J155806.58+742212.5 | 2 | 3/4 | Strong aperture dependence. |
| J144300.47-163919.6 | 1 | 4/4 | Only the original sky setting flags this source. |

After retrieving the images, run python review.py in the scratch copy to reproduce review.csv. The nine settings combine background radii 24, 28 and 32 arcsec with three starting angles spaced 7.5 degrees apart. They include the original setting and are correlated. The W4 fit uses radii 14, 18, 22 and 26 arcsec. Alignment means a fitted displacement within 30 degrees of the core dipole direction. All six remain review cases. Blank offsets mean no usable fit.

## Follow-up and light curves

followup.csv starts at the frozen 2,500-round W3 rerun. red_rounds counts red selections under spatial resampling and measurement perturbations. At least 2,375 were required. These are repeated analyses of the same photometry. Two earlier W4 blends were demoted separately. For the other 556, previous includes W3/W4 morphology and Gaia neighbor checks. A likely blend is a review flag supported by a directional two-source fit, not a confirmed identification. neighbors17 counts other Gaia sources within 17 arcsec. Only 133 usable W4 measurements permit a new W4 judgement. Weak values and limits retain their prior status. Blank cells are unavailable or inapplicable. New core alerts prompt review and never by themselves establish a blend. A clear image does not establish a single emitter.

visits.csv contains derived NEOWISE W1 and W2 visit medians in Vega magnitudes, modified Julian day, number of exposures, uncertainty proxies in magnitudes and median positional residual in arcseconds. The two filters overlap. Select one. Both use a 1.5 arcsec Gaia match propagated by proper motion, AA photometry, clean W1/W2 flags, positive frame quality and SAA separation. Strict also requires frame quality 10, clean lunar masks and reduced profile chi-square ≤3. Visits split at gaps above 30 days and require five exposures. Error proxies combine 0.02 mag with 1.253 times scaled median absolute deviation divided by square root of exposure count, in quadrature.

variability.csv summarizes 379 standard visits from 7,347 exposures. Within each band subtract a weighted mean per half-year orientation group. Percentages give 100 × (10^(0.4 × interdecile magnitude range) − 1). Require ≥8 visits, range ≥0.05 mag and nominal chi-square p < 0.05/36 in both filters for a band flag. Correlated errors, selection and unresolved sources limit interpretation. These bands do not measure changes at 12 or 22 microns directly. The plot uses individual scales, blue W1 and orange W2, crosses for strict visits.

- J025411.56+055258.2 varies in both bands. The optical relation weakens after trend removal. A dust interpretation remains unconfirmed.
- J215013.66+140653.3 varies in both bands. An exploratory infrared peak falls near the five-year search boundary with only about two cycles. A fixed 4.985-year fit in ZTF shows no convincing counterpart. ztf_months.csv contains relative magnitudes in 30-day bins for field 545, based on nightly medians corrected with neighboring comparison stars. The optical baseline is short.
- J150254.71-141250.4 passes in W2 alone. This is a follow-up priority, not an attribution to the star or to dust.

## Reproduction and credits

Use Python 3.11 with NumPy and SciPy. Run python audit.py and python variability.py offline. To repeat the independent image experiment, copy this directory to a scratch location and run python validate.py --fetch there. It retrieves 320 [CDS AllWISE HiPS](https://alasky.cds.unistra.fr/hips-image-services/hips2fits/) FITS cutouts and replaces validation.csv in the scratch copy. Alternatively set FITS_CACHE to the directory of verified cutouts and omit --fetch. A changed image hash stops the run. Compare decisions, as floating point scores can differ. The supplied starting points for the earlier selection, development and time series are derived tables. These scripts do not recreate every upstream catalogue match or the raw exposure reduction.

Use the survey teams' attribution terms. This work uses ESA [Gaia](https://www.cosmos.esa.int/web/gaia/credits) data processed by DPAC with funding from national institutions participating in the Gaia Multilateral Agreement. WISE is a joint project of UCLA and JPL/Caltech, funded by NASA. NEOWISE is a JPL/Caltech project funded by NASA. Acknowledge [AllWISE](https://irsa.ipac.caltech.edu/data/WISE/docs/release/AllWISE/expsup/sec1_6b.html), [NEOWISE](https://irsa.ipac.caltech.edu/Missions/wise.html), NASA/IPAC IRSA, CDS Strasbourg and [Zwicky Transient Facility](https://www.ztf.caltech.edu/) public photometry. Original code follows the v1 MIT license. Original prose and derived tables follow v1 CC BY 4.0, subject to upstream rights.

ZTF photometry is based on observations at Palomar Observatory with the Samuel Oschin Telescope. We acknowledge the ZTF collaboration, NSF support, Caltech and IPAC. See [ZTF public releases](https://www.ztf.caltech.edu/ztf-public-releases.html) and [IRSA](https://irsa.ipac.caltech.edu/Missions/ztf.html). Cite the original surveys and this repository at tag v2.0.0. The v1 ledger is unchanged.
