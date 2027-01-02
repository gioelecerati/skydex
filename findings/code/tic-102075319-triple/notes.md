# TIC 102075319 • 3-body follow-up • technical notes

Saurabh Prakash, Independent Researcher • GitHub @lightninGod100 • 2027-01-02 • v1.0

## Read this first

- **Provisional hierarchical triple candidate — 3-body follow-up (`converged: false`).**
- **Prior work.** **That this is a triple was already public.** Gaia DR4 publishes the 45.63-day orbit and lists the 1.079-day eclipses, and the Skydex entry `weighing-85-dark-companions` by SputnikKaputtnik (2026-12-28) concluded that the companion is the eclipsing pair and that three stars share the system. We add a joint three-body fit of the eclipse times and the Gaia positions, and found no earlier one.
- **Why `converged` is false.** The run reports `converged: false` for one reason. Split-walker R-hat of `sector_min` (the timing shift shared by all eclipses of a sector) is 1.079 in ensemble 1, above the limit of 1.05. Every other convergence test passed.
- **Convergence numbers.** Cross-ensemble R-hat exceeds 1.05 for 0 of 38 parameters (worst 1.0495, `sector_min`, just under the limit). Split-walker R-hat exceeds 1.05 for 0 of 38 in ensemble 0 (worst 1.035, `node`) and for 1 of 38 in ensemble 1 (1.079, `sector_min`). The longest autocorrelation time is 86 steps, so the 6,670 retained steps span at least 77 of them, against a target of 50. Both are classic Gelman-Rubin R-hat values without rank normalization, after dropping the first third of each run. Cross-ensemble: average the 48 walkers at each saved step, cut each of the two series in half and compare the 4 pieces. Split-walker: cut each of the 48 walkers of one ensemble in half and compare the 96 pieces. The 38 parameters are 20 sampled and 18 derived ones. These are `cross_ensemble_rhat` and `split_walker_rhat` in diagnostics.json.
- **Mass prior.** The masses of the inner pair, 0.58 and 0.47 solar masses (posterior medians), depend on a prior: the absolute G magnitude of the pair must follow an approximate dwarf sequence within 0.4 mag. Without it, test runs drifted to about 1 solar mass each, far too bright for this star.
- **Velocities.** 39 valid Gaia DR4 velocities were kept out of the fit and agree with the orbit in shape and size, but this was **not a blind test**: we had looked at them while vetting the star. The scatter is also too large: χ² = 180 for 38 degrees of freedom (4.7 each). Blending with the lines of the pair is a plausible cause, but it is not demonstrated.
- **Dynamics.** The pull of the third star on the pair is only modestly preferred over pure light travel time (Δ ln P = 11 after refitting both), and a prograde orbit only modestly over a retrograde one (Δ ln P = 13). The Gaia velocities cannot tell prograde from retrograde.
- **Outages.** SIMBAD and VizieR were down at CDS. The Harvard CfA mirror of SIMBAD answered only a lookup by name, and VizieR answered only from its IDIA mirror, where we searched selected tables. The Gaia archive did not answer for five tables (DR3 `nss_two_body_orbit`; DR4 `gaia_source`, `nss_resolved_pair`, `nss_vim_fl` and `vari_summary`), and part of the GitHub code search failed. NASA ADS was not searched.
- **Zenodo-only files.** Optional MCMC resampling with `fit_triple.py` requires `starts.npy` and `proposal.npz`, and the saved full chain is `chain.npz`. All three are only in the Zenodo archive (excluded from Skydex).
- **Versions.** Use `rebound==4.4.10` and `emcee==3.1.6`. REBOUND 5 removed the integrator interface used here.

## Observations

**TESS.** 300 mid-eclipse times, 151 primary and 149 secondary, from sectors 10, 37, 64, 90, 100, 101 and 111 (BTJD 1571–4390). Sector 10 is TESS-SPOC 1800 s photometry, sector 37 is SPOC 120 s photometry, and the other five are our own photometry of TESSCut images with a 1.5-pixel aperture. Typical depths are 11% and 9.5%. Formal timing errors run from 16 to 40 s, with a median of 23 s. BTJD is BJD (TDB) minus 2457000.

**Gaia astrometry.** 79 of 89 DR4 transits of source 6148808535395675648, those with at least three CCDs accepted by AGIS. Each position is the median along-scan value, with the median formal error divided by sqrt(number of CCDs) and a fitted extra noise term. Times have the barycentric correction and the TCB to TDB conversion.

**The QLP clock error.** The time stamps of the QLP light curves of this star in sectors 100 and 101 are wrong. Eclipses timed with them come out early, by about 32 s at the start of sector 100, 154 s at its end, and 179 to 241 s through sector 101. The medians are 78 s and 213 s, and the largest single value is 258 s. We rebuilt every time from the spacecraft time in the TESSCut images plus the barycentric correction for this star, which agrees with SPOC to 0.7 s in sectors 10 and 37. We do not know the cause and did not test other stars. The error matters here: with the QLP clocks, a search of the eclipse times alone prefers a false period of 81.4 d. With the rebuilt times it gives 45.66 d. qlp_clock.csv lists all 67 eclipses.

## Model

Three point masses in REBOUND WHFast at 12 steps per inner orbit with a 7th-order corrector. IAS15 agrees with it to 0.14 s on all 300 eclipses for the best draw. Mid-eclipse is the minimum projected separation plus the light delay of the pair. Light travel time, dynamical perturbation, apsidal motion and orbital precession all come out of the same integration.

Position, proper motion, parallax, the eclipse epoch, the mean period and the mean secondary offset are integrated out. Each sector may shift its eclipses together (`sector_min`) or in opposite directions (`split_min`), with half-normal priors of 0.3 min. Eclipse depths follow the covered area of uniform discs with radius equal to mass in solar units and share a 3% error per sector. This limits precession and so the tilt between the orbits.

Not modeled: tides, relativity, starspots and the full light curve. No stellar radius was measured.

**Mass priors.** Normal priors: `M_A` 0.60 ± 0.25, `M_B`/`M_A` 0.93 ± 0.10 and `M_C` 0.80 ± 0.25. The third star's light share must follow a mass-to-the-fourth rule within 0.16. In addition, the absolute G magnitude of the pair follows an approximate dwarf sequence within 0.4 mag. The data do not overrule that prior: the pair sits −0.20 [−0.52, 0.17] mag from the assumed sequence. **Quote the inner masses only together with this prior.**

## Solution

Two ensembles of 48 walkers ran 10,000 steps each, started on opposite sky nodes. Intervals are the 16th to 84th percentiles of 128,064 pooled, correlated rows. MAP is the best single draw of each ensemble. **MAP and median are different things,** most visibly for the masses and the mutual inclination.

|Quantity|MAP 0|MAP 1|Median 0|Median 1|Pooled median [16%, 84%]|Cross R-hat|Split R-hat (0, 1)|
|---|---:|---:|---:|---:|---:|---:|---:|
|P_out, osculating (d)|45.7238|45.7341|45.7254|45.7254|45.7254 [45.7180, 45.7328]|1.002|1.009, 1.010|
|e_out|0.0505|0.0574|0.0561|0.0565|0.0563 [0.0432, 0.0709]|1.003|1.008, 1.010|
|i_out (deg)|88.76|88.42|89.55|89.56|89.55 [88.50, 90.62]|1.011|1.011, 1.010|
|M_A (solar)|0.551|0.591|0.580|0.579|0.580 [0.526, 0.635]|1.009|1.017, 1.015|
|M_B (solar)|0.457|0.493|0.471|0.470|0.471 [0.422, 0.530]|1.019|1.017, 1.013|
|M_C (solar)|0.803|0.743|0.777|0.775|0.776 [0.687, 0.884]|1.015|1.008, 1.011|
|Mutual inclination (deg)|0.79|0.58|1.18|1.18|1.18 [0.50, 2.01]|1.002|1.010, 1.009|
|a_out (AU)|0.3050|0.3060|0.3064|0.3064|0.3064 [0.2979, 0.3153]|1.024|1.013, 1.012|
|Third star share of G light|0.805|0.768|0.781|0.781|0.781 [0.745, 0.815]|1.019|1.034, 1.034|
|Parallax (mas)|4.169|4.178|4.175|4.175|4.175 [4.164, 4.187]|1.000|1.001, 1.001|
|sector_min (min)|0.009|0.044|0.059|0.058|0.058 [0.019, 0.117]|1.049|1.013, 1.079|

**Two periods, one orbit.** 45.725 d is the osculating period at BTJD 2980.26, the value that belongs to the instantaneous three-body orbit. The pair makes the outer orbit deviate from a fixed ellipse, so the orbit repeats every 45.645 d [45.638, 45.654] on average. That mean value is the one to compare with the 45.634 ± 0.013 d in Gaia DR4. Gaia also gives e = 0.055 ± 0.030 and i = 87.4 ± 1.3 deg. The agreement is a consistency check and not a confirmation, because both fits use the same Gaia data. The ratio of the two periods is 42.

**Tilt.** The mutual inclination is 1.2 deg, with 95% of the draws below 2.6 deg. No draw is retrograde, but the sampler started prograde, so the refit below is the real test. The small tilt rests mostly on the eclipses keeping their depth for 7.7 years.

**Mirror orbit.** Turning the outer orbit by 180 deg on the sky and making the third star dark gives the same timing and almost the same astrometry. It holds 4.0% of the draws (4.3% and 3.7% in the two ensembles), a share set by the light prior. The withheld velocities reject it, see below.

## What the eclipse times need

`ln L` is the likelihood of times, sky and depths after integrating the nuisance terms. `ln P` adds the log priors and is what the sampler used. Constants are omitted in the same way throughout. Timing RMS and χ² use formal errors only, after a weighted fit of epoch, period and secondary offset to 300 times, with no sector shifts. Differences are not Bayes factors.

|Model|ln L timing|ln L sky|ln L depth|ln L total|ln prior|ln P|Timing RMS (s)|Timing χ²|
|---|---:|---:|---:|---:|---:|---:|---:|---:|
|**Triple, MAP of ensemble 0**|132.76|181.26|1,767.44|2,081.46|0.40|**2,081.85**|22.7|276.7|
|**Triple, MAP of ensemble 1**|132.34|180.85|1,768.18|2,081.37|−0.08|**2,081.29**|22.7|277.2|
|Triple, refitted|133.70|181.40|1,768.09|2,083.19|0.48|2,083.67|22.7|276.1|
|Triple, best draw on the mirror node|132.94|180.80|1,767.34|2,081.08|−3.75|2,077.33|22.6|277.1|
|Light travel time only, refitted|127.77|177.46|1,766.96|2,072.18|0.45|2,072.63|23.2|289.5|
|Retrograde triple, refitted|121.74|180.51|1,768.70|2,070.95|0.22|2,071.17|23.4|300.0|
|Linear clock, same sky orbit|−143.51|181.26|1,766.78|1,804.53|−3.72|1,800.81|57.2|1,928.8|
|Light travel time only, same orbit as MAP 0|58.96|181.26|1,767.44|2,007.66|0.40|2,008.06|27.9|426.1|
|Pull of the third star only, same orbit as MAP 0|−465.58|181.26|1,767.44|1,483.12|0.40|1,483.52|49.8|1,478.0|

- **Linear clock: excluded.** It leaves 57 s RMS and χ² = 1,929. Δ ln P = 283, even though the linear model may raise its noise term to 0.82 min.
- **Light travel time only: disfavored, not excluded.** Here both orbits stay fixed. Refitted with the same data and priors it reaches 23.2 s RMS and Δ ln P = 11.0. To get there it needs a third star of 0.99 solar masses and a shifted orbit, and it predicts the withheld velocities worse (χ² = 230 against 180). The outer orbit is only 42 times longer than the inner one, so physics requires a dynamical term of this size, but these times alone show it only modestly.
- **Retrograde: disfavored, not excluded.** Δ ln P = 12.5 at a mutual inclination of 178 deg.
- The two "same orbit" rows switch one effect off without refitting. They show the size of each effect and are not fair model comparisons.
- The refits are the best of a local search from one to six starts, not sampled posteriors. MAP rows are single draws, so the refitted triple is the fair partner of the refitted controls.

**Size of each effect** in the best draw, at the 300 eclipses, after removing its own best linear clock:

|Effect|Peak to peak (s)|RMS (s)|
|---|---:|---:|
|Light travel time|156|44|
|Pull of the third star on the pair|63|16|
|Together|180|52|

**Each data set alone** gives the same outer period when a free circular orbit is fitted from 10 to 200 d: 45.66 d from the eclipse times, 45.64 d from the Gaia positions and 45.64 d from the withheld velocities.

## The withheld velocities

Gaia lists 40 RVS epochs, 39 of them valid. The fit never read them. We had seen them while vetting the star, and Gaia's catalogue orbit used them too, so the test is not blind. Each model below is a fixed prediction with one free constant velocity (the free-size row also fits an amplitude). `Extra noise` is a Gaussian scatter fitted on top of the formal errors.

|Prediction|χ²|dof|χ² / dof|ln L|Extra noise (km/s)|ln L with extra noise|
|---|---:|---:|---:|---:|---:|---:|
|**Third star, MAP 0 (prograde, coplanar)**|180.1|38|4.7|−191.1|11.0|−155.5|
|Third star, MAP 1|168.9|38|4.4|−185.5|10.5|−154.2|
|Third star, MAP 0, free size|158.3|37|4.3|−180.2|9.8|−152.1|
|Dark third star (mirror orbit)|4,953.3|38|130.4|−2,577.7|55.1|−211.8|
|Retrograde triple, refitted|177.1|38|4.7|−189.6|10.9|−155.3|
|Light travel time only, refitted|229.8|38|6.0|−216.0|12.8|−159.7|
|Constant velocity|1,975.3|38|52.0|−1,088.7|35.6|−195.0|

- **The bright star is the third star.** A dark third star predicts the opposite swing and fails badly, and so does a constant velocity. Across 128 draws χ² is 177 [163, 196]. The measured swing is 1.08 [1.03, 1.15] times the predicted one.
- **Prograde or retrograde cannot be told apart** this way: 180 against 177.
- **The fit is poor in absolute terms.** χ² / dof is 4.7 for MAP 0, 4.4 for MAP 1 and 4.6 for the median draw. One visit (BTJD 1711.61, +90 km/s) supplies 86 of the 180. Without it χ² / dof is 2.5, still too high.
- **Blending is plausible, not demonstrated.** The pair gives about 22% of the G light, and its stars swing by more than 100 km/s, so its lines can pull the measured velocities. Adding a share of star A's 1.08-day motion to the model lowers χ² only from 180.1 to 178.2. Spectra that separate the three stars are needed.

**A velocity from 2015.** GALAH DR3 measured 33.70 ± 0.13 km/s on 2015-02-09, more than four years before our first eclipse. We know the date but not the hour. Over that UT day the best draw predicts 31.2 to 33.7 km/s, and 68% of the draws fall between 31.5 and 36.0. A dark third star predicts about −33 and a constant velocity −6. The zero point comes from the Gaia velocities, and a possible offset between the two surveys was not corrected.

## Forecasts for 2027–2029

forecast.csv lists all 1,016 primary eclipses and compares only the triple with the linear clock. `map_btjd` is one draw, the MAP of ensemble 0. `draws16` to `draws84` is the 68% spread of 128 draws, 64 per ensemble. The spread leaves out measurement noise, sampling error and model error.

The offset from the linear clock swings between −1.8 and +1.2 min (MAP) every 45.6 days. The 68% spread is at most 0.5 min wide and grows with time. In the MAP draw the projected separation shrinks from 0.15 to 0.08 solar radii, so the eclipses stay deep.

## Prior work, checked 2027-01-02

- **The eclipsing binary** is in Gaia DR3 and DR4 `vari_eclipsing_binary` (1.0786 d) and in AAVSO VSX (type E, 1.07855 d). SIMBAD lists an eclipsing binary with 3 references.
- **The outer orbit** is in Gaia DR4 `nss_two_body_orbit`: AstroSpectroSB1, P = 45.634 ± 0.013 d, e = 0.055 ± 0.030, i = 87.4 ± 1.3 deg and a velocity semi-amplitude of 43.4 ± 1.2 km/s. The same table has a 1.07856 d eclipsing-binary solution. The DR4 multiple-orbit, acceleration, spectroscopic-trend and multiplicity tables have no row.
- **The companion, 2026-12-19.** Wilson Fung's Skydex entry `gaia-dr4-tess-four-ellipsoidal-compact-binaries` ([Zenodo 25423941](https://doi.org/10.5281/zenodo.25423941)) lists the star among 85 companions described as dark.
- **The timing signal, 2026-12-20.** Early commits of Antoine Boubée's repository Ekeichi/gaia-companion-hunt listed the star as an eclipse-timing detection and removed it the same day. The [final release](https://doi.org/10.5281/zenodo.25597508) keeps it only in the table of all fits, not among the detections.
- **The triple, 2026-12-28.** SputnikKaputtnik's [weighing-85-dark-companions](https://skydex.org/weighing-85-dark-companions) shows that the companion shines (30 ± 3% of the star's light) and is the 1.079-day eclipsing pair, so three stars share the system. Avi Agola reproduced the light and the mass on 2026-12-30.
- **What we add.** One three-body fit of eclipse times and Gaia positions, the tilt between the orbits, the test against withheld velocities, corrected TESS clocks and a forecast. We found no earlier joint fit and claim no priority for the triple itself.
- **Other lists.** derek/transit-trials on GitHub has the star in a sample searched for flashes, with no result. The Planet Hunters TESS eclipsing-binary list gives it a low score. The TESS EB catalog has it staged for a later release. ASAS-SN has no variable within 0.5′ and VarAstro has no entry. Selected VizieR tables (IDIA mirror), including TESS binary catalogs and the Washington Double Star catalog within 60″, have no match beyond the Gaia DR3 binary table.
- **ExoFOP.** No TOI, no CTOI, no files, and none of the 33,579 observing notes.
- **Skydex** revision 65a3128e, 4,780 finding pages: besides the entries above, the star appears only in a control table of one other entry. **Zenodo**, **DataCite**, **arXiv** and **Europe PMC** return nothing for the star's names. **OpenAlex** returns only the Zenodo record of Wilson Fung. We also scanned the small data files of many Gaia DR4 triple-star records on Zenodo for the star's IDs without a match, but did not read their PDFs or very large archives.
- **Outages.** SIMBAD and VizieR were down at CDS. The Harvard CfA mirror of SIMBAD answered only a lookup by name, and VizieR answered only from its IDIA mirror, where we searched selected tables. The Gaia archive did not answer for five tables (DR3 `nss_two_body_orbit`; DR4 `gaia_source`, `nss_resolved_pair`, `nss_vim_fl` and `vari_summary`), and part of the GitHub code search failed. NASA ADS was not searched.

## Credit

NASA TESS, MAST and the QLP and SPOC teams, and ESA Gaia and DPAC, whose DR4 tables contain both the 45.63-day astrometric and spectroscopic orbit and the 1.079-day eclipsing binary solution. Gaia DR3 and AAVSO VSX list the eclipsing binary. Wilson Fung (@wilsoncwfung) listed the 45.6-day companion on Skydex on 2026-12-19. Antoine Boubée (Ekeichi/gaia-companion-hunt on GitHub) briefly listed an eclipse timing signal on 2026-12-20, and the final release keeps the star only in its table of all fits. SputnikKaputtnik (@SputnikKaputtnik) identified the companion as the eclipsing pair on 2026-12-28, and Avi Agola (@Phytonking) reproduced its light and mass on 2026-12-30. GALAH DR3 (Buder et al. 2021) supplied the 2015 velocity.

## Files and figures

clock.webp uses events.csv, curve.csv and forecast.csv. velocities.webp uses velocities.csv, velocity_curve.csv, literature_rv.csv and results.json. periods.webp uses period_scan.csv and qlp_clock.csv. The interactive chart uses chart.csv.

## Reproduction

Python 3.12 with `rebound==4.4.10`, `emcee==3.1.6`, numpy==2.0.2, scipy, pandas, astropy==6.1.7, Pillow, matplotlib and PyYAML. Run `python verify_102075319.py`. It works offline and takes about a minute. fit_triple.py is the code that ran, except that two environment-variable names and the spacing around one operator were changed.
