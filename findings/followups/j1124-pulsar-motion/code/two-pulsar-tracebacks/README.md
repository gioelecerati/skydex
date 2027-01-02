# Two pulsar trajectories in Gaia DR4

Research note, 2 January 2027. The proposed J1809−2332 update and the 10.14 pc calculation came from the incoming research tip. We reconstructed the preselection, tested all ten published J1809−2332 stars and evaluated the sensitivity of the two searches. No companion identification, priority claim, correction to the authors’ reported probabilities or change to population inference follows.

## Interpretation

At 68 kyr and 1.70 kpc, changing the two components of J1809−2332 from (+12.10, −24.10) to (+12, −6) mas/yr shifts the back-projected point south by 20.51 arcmin, with an eastward component of 6.8 arcsec. The length is 10.144 pc. Multiplying the angular rate difference in radians per year by age and distance gives this small-angle displacement. At the nominal age, it exceeds 10 pc only above 1.676 kpc. The small excess over 10 pc is sensitive to the assumed distance and age. At the approximate gamma-ray pseudoluminosity distance of 0.6 kpc in Dinsmore & Romani, it is 3.58 pc.

The key empirical check uses Gaia DR4 4066590282746401152, the highest-ranked filtered crossing Bravo et al. describe in that field. Its parallax is 0.61543 ± 0.11952 mas. It has no Gaia radial velocity. At 67.9 kyr the old and revised mean tracks pass 1.94 and 11.91 pc from this star in projection, converting angular separation at 1.70 kpc. At the respective central distances and zero radial velocities the full 3D separations are about 75 and 76 pc. Both exceed 10 pc. A projected separation below the radius is insufficient evidence for a physical encounter.

At that fixed epoch the 3D fractions within 10 pc in our model are 1.368% and 0.162%. Averaging over explosion ages gives 1.355% and 0.165% (an 8.2-fold decrease). Updating only the central motion, keeping the earlier error bars, yields 0.230%. A pulsar parallax Gaussian gives 1.444% and 0.195%. A 600 ± 180 pc sensitivity model gives 0.0030% and 0.0018%. These geometric probabilities do not measure the probability that the star was a companion. The paper already classified its 0.90% peak as consistent with chance. Their baseline is not reproduced here.

For J1124−5916 the sign test changes the east component from −16.8 to +16.8 mas/yr with the other values kept fixed, including the paper’s 6.25 kpc distance. The displacement is 67.2 arcsec or 2.036 pc. This isolates the sign convention. The independent Chandra estimate in the parent is +8.0 ± 3.1 mas/yr. Using its precise pulsar position recovers 2.43 versus 69.55 arcsec for the parent's illustrative Gaia DR4 5339170881903707136. That star has a nominal inverse-parallax distance of 11.61 kpc, which makes the sky alignment misleading.

## Recovering the preselection

We found an earlier public [Gaia DR3 pipeline by Jorge Bravo Mateos](https://github.com/jbrma/Gaia-Kinematic-Tracker/tree/e66b4b6da796cfd86634c864531266633ad58e3a) dated July 2026. Its README, scripts and target list identify the release as DR3. The December [preprint source](https://arxiv.org/src/2612.39520v1) includes figures and LaTeX. We found no final DR4 query, row list or simulator in that bundle. The reconstruction below is an inference based on independent checks. Identical totals cannot uniquely identify the original rows or code.

We propagated the coordinates in pulsar_targets.csv to the nominal explosion epoch using the earlier download_gaia.py routine. We used the 0.5° lower end of the typical cone sizes in Table 2 note b, centered on that past position. We explicitly substituted this radius for the generator's returned radius and used gaiadr4.gaia_source. We used its parallax bounds (the target's central parallax ± one error converted to distances, expanded by 500 times age in Myr in pc and converted back to mas with a further ±1 mas margin). We kept parallax_over_error > 5 with both proper motions present. All exact ADQL and receipts are in birth-queries.jsonl. Extra source-ID bounds on two fields serve only to accelerate the cone query.

For each sightline we linearly interpolated the legacy A_V profile at stellar distance in kpc. As in main_oop.py we used Fitzpatrick (1999), R_V = 3.1, at 5822.39, 5035.75 and 7619.96 Å and retained M_G < 5 and intrinsic BP−RP < 1. A separate check on J1809−1943 used the same radius and procedure after the two target counts were recovered.

| Field | Earlier center in degrees | Initial | Color and magnitude cut | Table 2 |
|---|---|---:|---:|---|
| J1809−2332 | 272.210935, −23.084226 | 24,131 | 18,810 | 24,131 / 18,810 |
| J1124−5916 | 171.180763, −59.265272 | 30,529 | 19,163 | 30,529 / 19,163 |
| J1809−1943 | 272.497504, −19.591589 | 19,940 | 14,788 | 19,940 / 14,788 |

The initial 1° extract around J1809−2332 missed 50 stars at the far rim of the earlier 0.5° selection, including 38 that passed the photometric criteria. A fresh query covering the entire earlier circle recovered them. We transcribed the ten source identifiers from the original Figure 4 right panel. All ten survive, including the featured star with M_G = 1.787 and intrinsic color −0.166, consistent with the published 1.79 and −0.17. The star is 0.618° from the rounded present position and 0.134° from the reconstructed origin.

## Two effects of changing the motion

**Different stars enter the search.** Holding the parallax bounds and original dust profile fixed, we moved each cone to the revised projected origin using the same target coordinates. J1809−2332 moves to (272.212348°, −23.426106°). The 16,383 passing stars share 10,788 IDs with the earlier 18,810. Thus 8,022 leave and 5,595 enter. All ten displayed stars remain within the updated query, which is a different criterion from the 10 pc encounter test. J1124−5916 moves to (171.144237°, −59.265272°), retaining 18,697 of 19,163 with 464 new IDs. These counts describe the effect of centering alone. Recomputing the dust profile at the new sightline might also change the results.

**The same ten tracks become less consistent with a close encounter.** At the rounded Table 1 coordinates and 68 kyr, our mean projected separations change from 0.23–2.91 to 9.60–13.04 pc. Seven exceed 10 pc in the updated nominal projection. Several are close to the boundary. The age-marginalized 3D fraction falls for all ten in our independent calculation. The paper chose these stars using the earlier track, so these are paired sensitivity checks on a selected sample. They cannot by themselves show a population deficit. The chart holds the explosion age fixed at each plotted time for the first star.

## What remains uncertain about the Monte Carlo stage

The earlier simulator uses the product of two fractions inside each other's 3-sigma ellipsoids. It assigns random seeds from row positions in the global pass, then from dataframe indices in the time scan. We used its published targets and defaults including 1,000 samples, 17.32 km/s for an unknown stellar velocity, and a 1 kyr age width for J1124. These differ from the 30 km/s and 0.5 kyr specified in the preprint. It also uses the original parallaxes for converting propagated directions to positions, with a 0.1 mas floor. It does not enforce a paired 10 pc threshold in its ellipsoid function.

We re-ran those functions with the DR4 inputs. The earlier J1809−2332 motion gave 624 positive initial scores among 18,810 filtered stars in our archive order and 644 when sorted by source ID. The same two lists with updated proper motion and errors gave 261 and 279, holding the original cone fixed. The preprint reports 663 filtered overlaps. At J1124 the earlier code gives one positive filtered score below 0.1%, compared with no filtered intersections reported in Table 2. The code's positive initial score and the preprint's final peak counts can differ. For the featured star, replaying the earlier code on the archive-order example gave a 0.40% peak at 68.9 kyr. The paper quotes 0.90% at 67.9 kyr. Row order demonstrably affects this earlier implementation, but the reason for the discrepancy with the preprint remains unresolved. A definitive comparison requires the final DR4 implementation, input ordering, random seeds and scoring rule.


## Independent wide-field sensitivity test

We used Gaia DR4 at J2017.5 in one-degree circles centered on Table 1, with parallax_over_error > 5. Both published example IDs were retrieved separately as a positive control and were present in the cones. We sampled 101,366 sources for J1809 and 135,007 for J1124. For J1809 there are 34,795 sources through the radius of the featured star (0.6177°) with these cuts. Table 2 lists 24,131 initial sources. A circular cut on this sample reaching 24,131 rows would end at 0.5270°. That observation does not establish which centers or filters the authors used. For J1124 Table 2 lists 30,529 initial sources. Exact cone bounds, the original Gaia source lists, extinction implementation and the code that scores overlap would allow a closer replication.

For a transparent sensitivity test, we used Wang et al. v3 at inverse parallax capped by the map's local reach and 4 kpc. We assumed fixed illustrative extinction coefficients A_G/E(B−V) = 2.74 and E(BP−RP)/E(B−V) = 1.34. We used M_G < 5 and intrinsic BP−RP < 1 and excluded missing colors for this cut only. For the named J1809 star we get M_G = 3.27 and color 0.85, differing from 1.79 and −0.17 reported in the paper. Both pass the broad selection. Bravo et al. also use Bayestar. Our results for 0.8 and 1.2 times the reddening, zero reddening, all sources and a brighter, bluer subset are in summary.csv. Brightness and color cuts alone cannot establish a stellar spectral type.

We counted stars whose age-averaged chance of coming within 10 pc reached 0.1%. In 1° at J1809, 5,484 became 3,427 with 1,975 shared. At 0.5° the same comparison went from 1,835 to 2,298. For J1124 the 1° count changed from 106 to 98 with 86 shared. Rotating the updated motion and its uncertainty by 90°, 180° and 270° gave counts of 2,308, 3,220 and 3,793 for J1809 and 98, 107 and 103 for J1124. These are background comparisons in nonuniform fields. Three rotations do not define a precise false-alarm rate. No population inference or count of actual companions is justified.

## Model

We applied linear Cartesian propagation in ICRS, ignoring Galactic acceleration over the short lookback times. We sampled Gaia's full five-dimensional Gaussian astrometric covariance, treating sky position offsets to first order, with distances from positive inverse parallax. For stability, effectively zero or negative stellar parallax draws are sent far outside the search volume. Gaia radial velocities use their catalog errors, with a zero-centered 30 km/s Gaussian when missing. Pulsar radial velocities use a zero-centered 100 km/s Gaussian. Table 1 ages, distances and motion errors enter as independent Gaussians, with ages floored at zero and distance conditioned to be positive. We omitted Gaia zero-point and systematic frame corrections. Alternative coordinates for the central examples use Dinsmore & Romani at J2016 propagated 1.5 years, and the J1124 position in the parent. The secondary J1809 model uses an illustrative 30% width on 600 pc. The two Chandra proper-motion analyses need not have independent errors.

At each sampled age the unknown pulsar distance multiplies a known 3-vector. We solve the quadratic intersection of this line and a 10 pc sphere centered on the star and integrate the Gaussian over that interval. This reduces Monte Carlo noise. We used six scrambled Sobol sets of 65,536 samples per named star, and two sets of 1,024 per field source. The same draws are used across the two motions and rotations. SEM refers to numerical variation between scrambles only. A separate direct calculation with four million ordinary random draws tested the named J1809 change. See direct.log. Field counts near threshold vary slightly with integration resolution. No correction for selection of the published star has been made.

This evaluates the paired-distance criterion in section 3.1. Sections 2.3 and 3.1 also describe mutual inclusion in 3-sigma ellipsoids, which generally gives a different statistic. The 0.1% cutoff is applied to the continuous estimated geometric fraction at a sampled age. In this separate test we do not emulate the authors’ finite 1,000-clone hit count, all-star peak maximization, dust-map combination or post-selection rejection algorithm. The fixed-age scan for the named star runs from 63 to 73 kyr in 100-year increments. This separate wide-field sensitivity screen does not attempt to match Table 2. See the birth-centered field reconstruction above.

## Sources and replay

- [Bravo et al., arXiv 2612.39520v1](https://arxiv.org/html/2612.39520v1), Tables 1–2, sections 2–3 and Figure 4. [PDF](https://arxiv.org/pdf/2612.39520).
- [Dinsmore & Romani 2026](https://doi.org/10.3847/1538-4357/ae48eb), Table 1, pp. 7 and 9. They discuss the earlier Van Etten measurement and report a 2.7-sigma tension for the declination component. The estimate includes an additional Chandra epoch. The small roll uncertainty is discussed separately in the paper.
- [ATNF package](https://www.atnf.csiro.au/research/pulsar/psrcat/downloads/psrcat_pkg.tar.gz), Manchester et al., v2.9.0 on the retrieval date, [Long et al. 2022](https://doi.org/10.3847/1538-4357/ac704b) and [Skydex parent](https://skydex.org/j1124-pulsar-motion).
- [ESA Gaia Archive](https://gea.esac.esa.int/archive/), gaiadr4.gaia_source. This work uses ESA Gaia mission data processed by the Gaia Data Processing and Analysis Consortium (DPAC), funded by national institutions participating in the Gaia Multilateral Agreement. The included rows are public Gaia measurements. The hashes and queries are in receipts.jsonl.
- [Wang et al. 2025](https://doi.org/10.3847/1538-4365/adea39) and [map v3](https://github.com/Grapeknight/dustmaps3d/releases/download/v3/data_v3.fits.gz). The dustmaps3d package can download this on first use.

From this folder, Python 3.12 with NumPy 2.3.5, pandas 2.2.3, SciPy 1.17.0 and Astropy 7.2.4 suffices for the offline paired test. Use plain Python and run the scripts in this order.

    python check.py
    python focus.py
    python validate.py
    python figure.py

The figure step uses matplotlib 3.10.8. For the full field rerun add requests, astropy-healpix, dustmaps3d 2.2.13 and its dependencies. Use a writable working copy with several GB free. Gaia TAP availability and row order can vary. The package includes the named rows, compact summaries and row permutations.

    python cones.py
    python phot.py
    python screen.py 1809 10 354
    python screen.py 1124 10 354
    python screen.py 1809 10 19271
    python screen.py 1124 10 19271
    python aggregate.py

For the optional ATNF check download the linked file as atnf.tar.gz, then run python provenance.py. The official link can change with future releases. For standalone Gaia rows, the query is in pair.adql. The source tables contain no model-derived quantities. The probabilities in focus.csv, scan.csv and summary.csv are fractions. The chart in age-profile.csv uses percent. In turnover.csv, both, lose and gain concern the 3D threshold. Columns starting with proj use only the sky-plane 10 pc radius at the central age. For the field table new and old designate a change in pulsar motion, and rotation 0 is the unrotated vector.

## Replaying the preselection and the earlier simulator

The offline check recomputes the paired calculation from figure4.csv. It checks the reported sample accounting against selection.csv. The field downloads are needed to rebuild individual source membership. The SHA-256 columns use ascending decimal Gaia IDs, one per line with a final newline. The three IDs in the pulsar column refer to three distinct objects. The J1809−1943 check concerns only source selection.

For this section install extinction 0.4.10 and pygaia 3.2.2 in addition to the scientific libraries above. From the code folder, run the following commands. The first downloads the three public visual-extinction profiles and target list from the linked commit, runs the three ADQL queries and checks the source fingerprints. The second downloads the two broader 1° fields if needed. The third recomputes the change in selection with center and reconstructs the Figure 4 sample. The final command calculates 3D fractions with 32,768 samples per displayed star.

    python match.py
    python cones.py
    python prepare.py
    python ten.py

For an optional run of the author's earlier simulator, review [main_oop.py](https://github.com/jbrma/Gaia-Kinematic-Tracker/blob/e66b4b6da796cfd86634c864531266633ad58e3a/main_oop.py) and place it in this working directory. This is an external dependency. It also imports Plotly, Matplotlib and Pillow. The tests used Plotly 7.3.0. The two order CSVs reconstruct our archive order from the sorted source IDs. This is our input order, which is unknown for the original publication. Floating-point and numerical library differences can affect random draws near a threshold. Set OPENBLAS_NUM_THREADS=1 for this part.

    python model.py 1809 0 0
    python model.py 1124 0 0
    python model.py 1124 1 0
    python model.py 1124 1 1
    for mode in 0 1 3 4
    do
        python model.py 1809 1 "$mode"
        python peaks.py "$mode"
    done
    python summarize.py

The second model argument toggles the photometric cuts. Modes 0 and 1 use the archive sequence and modes 3 and 4 use source ID order. Modes 1 and 4 use the new motion. These simulations hold the stellar list fixed to isolate the motion change. In legacy.csv, nonzero is the initial positive-score count. The next column imposes 0.1%. In legacy-ten.csv, peak is the maximum mutual ellipsoid score from 63.0 through 72.9 kyr in 100-year steps. Time series were calculated for the ten published stars even if they missed the initial cut. A zero peak time denotes an all-zero sequence. A score of zero in a finite simulation does not exclude an encounter.

See the earlier code's [search limits](https://github.com/jbrma/Gaia-Kinematic-Tracker/blob/e66b4b6da796cfd86634c864531266633ad58e3a/download_gaia.py), [target values](https://github.com/jbrma/Gaia-Kinematic-Tracker/blob/e66b4b6da796cfd86634c864531266633ad58e3a/pulsar_targets.csv) and [global and time-series loops](https://github.com/jbrma/Gaia-Kinematic-Tracker/blob/e66b4b6da796cfd86634c864531266633ad58e3a/main_oop.py#L294-L441). All source code and data from the predecessor are credited to Jorge Bravo Mateos. The wrapper scripts and independent calculations here are separate work.
