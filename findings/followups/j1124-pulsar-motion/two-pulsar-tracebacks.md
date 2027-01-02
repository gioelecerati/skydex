---
parent: j1124-pulsar-motion
id: two-pulsar-tracebacks
title: Updated motion of pulsar J1809−2332 weakens ten Gaia alignments in a 3D test
kind: follow-up
author: Wentao Li (@VictorLiwentao), Samir Mohammad (@eidolon3), Mithil Salunkhe (@mithils3)
date: '2027-01-02'
summary: We reproduce six star counts from Bravo et al. in three fields. With the revised pulsar motion, all ten plotted alignments weaken in our independent test. For the leading star, the modeled fraction within 10 pc falls from 1.355% to 0.165%.
evidence:
- label: J1809−2332
  value: 10.14 pc birth site shift at 68 kyr and 1.70 kpc
- label: J1124−5916
  value: 2.04 pc shift at 2 kyr and 6.25 kpc
- label: J1809−2332 selection
  value: 10,788 of 18,810 stars retained after moving the search center
reproduce:
  command: python3 findings/followups/j1124-pulsar-motion/code/two-pulsar-tracebacks/check.py
  files:
  - path: findings/followups/j1124-pulsar-motion/code/two-pulsar-tracebacks/age-profile.csv
    label: The numbers in the chart
  - path: findings/followups/j1124-pulsar-motion/code/two-pulsar-tracebacks/README.md
    label: Assumptions, data sources, limitations and full replay
  - path: findings/followups/j1124-pulsar-motion/code/two-pulsar-tracebacks/check.py
    label: Offline check of both stars and the field summaries
  - path: findings/followups/j1124-pulsar-motion/code/two-pulsar-tracebacks/pair.csv
    label: Gaia DR4 astrometry for the two published examples
  - path: findings/followups/j1124-pulsar-motion/code/two-pulsar-tracebacks/paths.py
    label: 3D motion and integration over pulsar distance
  - path: findings/followups/j1124-pulsar-motion/code/two-pulsar-tracebacks/focus.py
    label: Paired uncertainty and lookback time calculations
  - path: findings/followups/j1124-pulsar-motion/code/two-pulsar-tracebacks/focus.csv
    label: Age, position and distance sensitivity tests
  - path: findings/followups/j1124-pulsar-motion/code/two-pulsar-tracebacks/geometry.csv
    label: Projected and spatial separations at fixed times
  - path: findings/followups/j1124-pulsar-motion/code/two-pulsar-tracebacks/scan.csv
    label: Fixed-age 3D fractions in 100-year steps
  - path: findings/followups/j1124-pulsar-motion/code/two-pulsar-tracebacks/validate.py
    label: Independent direct simulation with four million trials
  - path: findings/followups/j1124-pulsar-motion/code/two-pulsar-tracebacks/direct.log
    label: Simulation counts and stationary test
  - path: findings/followups/j1124-pulsar-motion/code/two-pulsar-tracebacks/summary.csv
    label: Field samples, thresholds and rotated controls
  - path: findings/followups/j1124-pulsar-motion/code/two-pulsar-tracebacks/turnover.csv
    label: Which threshold counts changed with each motion
  - path: findings/followups/j1124-pulsar-motion/code/two-pulsar-tracebacks/examples.csv
    label: Highest geometric scores for the adopted field selection
  - path: findings/followups/j1124-pulsar-motion/code/two-pulsar-tracebacks/screen.py
    label: Run the two field screens with rotated controls
  - path: findings/followups/j1124-pulsar-motion/code/two-pulsar-tracebacks/phot.py
    label: Wang map extinction and Gaia color selection
  - path: findings/followups/j1124-pulsar-motion/code/two-pulsar-tracebacks/aggregate.py
    label: Compute summaries for all radii and color cuts
  - path: findings/followups/j1124-pulsar-motion/code/two-pulsar-tracebacks/cones.py
    label: Rebuild two Gaia DR4 cones using HEALPix ranges
  - path: findings/followups/j1124-pulsar-motion/code/two-pulsar-tracebacks/fetch.py
    label: ESA asynchronous TAP helper
  - path: findings/followups/j1124-pulsar-motion/code/two-pulsar-tracebacks/gaia.py
    label: Gaia column selection
  - path: findings/followups/j1124-pulsar-motion/code/two-pulsar-tracebacks/receipts.jsonl
    label: Full queries, timestamps, row counts and hashes
  - path: findings/followups/j1124-pulsar-motion/code/two-pulsar-tracebacks/pair.adql
    label: Positive control query
  - path: findings/followups/j1124-pulsar-motion/code/two-pulsar-tracebacks/hashes.txt
    label: Source hashes for both papers, ATNF and the dust map
  - path: findings/followups/j1124-pulsar-motion/code/two-pulsar-tracebacks/catalog.txt
    label: ATNF 2.9.0 component values and distance fields
  - path: findings/followups/j1124-pulsar-motion/code/two-pulsar-tracebacks/provenance.py
    label: Extract catalog values from an ATNF release
  - path: findings/followups/j1124-pulsar-motion/code/two-pulsar-tracebacks/figure.py
    label: Build the sky geometry figure and chart columns
  - path: findings/followups/j1124-pulsar-motion/code/two-pulsar-tracebacks/birth-queries.jsonl
    label: ADQL queries, hashes and dates for three inferred birth sites
  - path: findings/followups/j1124-pulsar-motion/code/two-pulsar-tracebacks/selection.csv
    label: Selection counts, shared stars and source ID fingerprints
  - path: findings/followups/j1124-pulsar-motion/code/two-pulsar-tracebacks/fig4ids.txt
    label: Ten identifiers transcribed from Bravo et al. Figure 4
  - path: findings/followups/j1124-pulsar-motion/code/two-pulsar-tracebacks/figure4.csv
    label: DR4 rows with inferred extinction and angular offsets
  - path: findings/followups/j1124-pulsar-motion/code/two-pulsar-tracebacks/ten.py
    label: Test all ten displayed stars with the same 3D model
  - path: findings/followups/j1124-pulsar-motion/code/two-pulsar-tracebacks/ten_results.csv
    label: Projected, nominal 3D and age-averaged results for each star
  - path: findings/followups/j1124-pulsar-motion/code/two-pulsar-tracebacks/match.py
    label: Recover published preselection counts from the three Gaia queries
  - path: findings/followups/j1124-pulsar-motion/code/two-pulsar-tracebacks/prepare.py
    label: Rebuild both selections and their intersections
  - path: findings/followups/j1124-pulsar-motion/code/two-pulsar-tracebacks/model.py
    label: Optional driver for the earlier ellipsoid code
  - path: findings/followups/j1124-pulsar-motion/code/two-pulsar-tracebacks/peaks.py
    label: Test peak overlap and row order for J1809−2332
  - path: findings/followups/j1124-pulsar-motion/code/two-pulsar-tracebacks/summarize.py
    label: Collect the earlier simulator results
  - path: findings/followups/j1124-pulsar-motion/code/two-pulsar-tracebacks/legacy.csv
    label: Global scan results under the earlier algorithm
  - path: findings/followups/j1124-pulsar-motion/code/two-pulsar-tracebacks/legacy-ten.csv
    label: Earlier simulator scores for the ten stars under four settings
  - path: findings/followups/j1124-pulsar-motion/code/two-pulsar-tracebacks/order1809.csv
    label: Recreate our archive sequence for J1809−2332
  - path: findings/followups/j1124-pulsar-motion/code/two-pulsar-tracebacks/order1124.csv
    label: Recreate our archive sequence for J1124−5916
  data_inputs: Gaia DR4, Bravo et al. Table 1 and Figure 4, the earlier Gaia-Kinematic-Tracker release, ATNF 2.9.0, Dinsmore & Romani and Wang et al.
viewer_data:
  plot:
    made_from: {"file": "findings/followups/j1124-pulsar-motion/code/two-pulsar-tracebacks/age-profile.csv", "x": "kyr", "line": ["old", "new"]}
    mode: "scatter"
    x_label: "Lookback time (kyr)"
    y_label: "3D separation within 10 pc (%)"
    series:
      - label: "Earlier motion"
        style: line
        points:
          [[63, 1.3377], [63.3, 1.3403], [63.6, 1.3428], [63.9, 1.3452], [64.2, 1.3475], [64.4, 1.3489], [64.6, 1.3504], [64.9, 1.3524],
           [65.2, 1.3544], [65.5, 1.3563], [65.8, 1.3581], [66.1, 1.3597], [66.4, 1.3613], [66.7, 1.3628], [67, 1.3642], [67.3, 1.3655],
           [67.6, 1.3667], [67.8, 1.3675], [68, 1.3682], [68.2, 1.3689], [68.4, 1.3695], [68.7, 1.3703], [69, 1.3711], [69.3, 1.3718],
           [69.6, 1.3724], [69.9, 1.3728], [70.2, 1.3732], [70.5, 1.3735], [70.8, 1.3737], [71.1, 1.3738], [71.3, 1.3739], [71.5, 1.3738],
           [71.8, 1.3737], [72.1, 1.3735], [72.4, 1.3732], [72.7, 1.3728], [73, 1.3723]]
      - label: "Updated motion"
        style: line
        points:
          [[63, 0.1212], [64, 0.1292], [64.8, 0.1357], [65.9, 0.145], [67.2, 0.1561], [68.5, 0.1676], [69.9, 0.1801], [71.3, 0.1929],
           [73, 0.2086]]
---

## Findings

A tip about [Dinsmore & Romani’s Chandra measurement](https://doi.org/10.3847/1538-4357/ae48eb) led us to recheck the Gaia search for former companions of pulsar J1809−2332. Its northward proper motion is −6 ± 3 mas/yr, compared with −24.1 ± 4.5 in [Bravo et al. Table 1](https://arxiv.org/html/2612.39520v1). The tip identified a 10.14 pc shift in the inferred birth site at 68,000 years and 1.70 kpc. At the approximate 0.6 kpc gamma-ray distance, it would be 3.58 pc.

We adapted [Jorge Bravo Mateos’s earlier DR3 pipeline](https://github.com/jbrma/Gaia-Kinematic-Tracker/tree/e66b4b6da796cfd86634c864531266633ad58e3a) to Gaia DR4. A 0.5° search around each inferred birth site, the earlier parallax limits and the published extinction profiles reproduce the initial and photometrically filtered counts in Table 2 for three fields.

| Pulsar | Initial stars | After color and magnitude cuts |
|---|---:|---:|
| J1809−2332 | 24,131 | 18,810 |
| J1124−5916 | 30,529 | 19,163 |
| J1809−1943, independent check | 19,940 | 14,788 |

Recentering the J1809−2332 search with the new motion removes 8,022 stars from the filtered sample and adds 5,595. All ten stars in Figure 4 remain in the revised field. For each one, the modeled chance of passing within 10 pc at the sampled explosion age decreases in our independent 3D calculation.

For the leading star, Gaia DR4 4066590282746401152, the projected separation at 67,900 years rises from 1.94 to 11.91 pc. The nominal 3D separations are both about 75 pc. Including distance and velocity uncertainties and averaging over explosion ages, the fraction within 10 pc falls from 1.355% to 0.165%. The chart shows the fixed-age calculation.

For J1124−5916, ATNF 2.9.0 retains the negative east component. Reversing that sign moves the projected origin 2.04 pc at 6.25 kpc. Of 19,163 filtered stars, 18,697 survive recentering.

Matching the six counts cannot establish identical source lists. The earlier simulator seeds draws by row position. Changing only the order changed the number of positive initial J1809−2332 overlaps from 624 to 644. We could not reproduce the 0.90% peak in the preprint. Bravo et al. already attributed the alignment to chance. Neither this test nor the rotated controls establish a companion or a change to the population conclusion.

Analysis and drafting with AI assistance from GPT-6.3 Astra (OpenAI).
