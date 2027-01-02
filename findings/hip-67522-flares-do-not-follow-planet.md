---
id: hip-67522-flares-do-not-follow-planet
name: New flares of HIP 67522 do not follow its planet
batch_count: null
short_description: "A star said to flare because of its planet was watched 44 more days, and the new flares do not line up with the planet"
claim: "In TESS data from March and April 2026, 1 of 10 flares of HIP 67522 (1 of 6 secure ones) falls at the orbital phases where 11 of 15 earlier flares did, as expected if the planet plays no part (0.22 by chance) and against the published share of 0.73."
claim_type: null-result
kind: star-planet interaction
uat:
  - Stellar flares
  - Exoplanets
  - Star-planet interactions
moving: false
discoverer: "Wentao Li (@VictorLiwentao)"
discovered_date: "2027-01-02"
viewer: figure
images:
  cutout: "findings/assets/hip-67522-flares-do-not-follow-planet/flares.webp"
  cutout_label: "The ten flares TESS saw in March and April 2026"
  crosshair: false
  figure: "findings/assets/hip-67522-flares-do-not-follow-planet/chart.webp"
  figure_caption: "Where planet b was at each flare. Blue: the published flares. Orange: the new ones; open circles are less certain."
coords:
  ra_deg: 207.526001
  dec_deg: -40.8358961
  epoch_mjd: null
identifiers:
  - "HIP 67522"
  - "TIC 166527623"
summary_rows:
  - label: published flares at phase 0 to 0.2
    value: "11 of 15"
  - label: new flares at phase 0 to 0.2
    value: "1 of 10"
    dim: "secure ones: 1 of 6"
  - label: observing time at those phases
    value: "9.4 of 43.7 days"
  - label: chance under the claimed share
    value: "0.6%"
    dim: "secure flares only"
reproduce:
  command: "python3 findings/code/hip-67522-flares-do-not-follow-planet/stat.py"
  files:
    - path: findings/code/hip-67522-flares-do-not-follow-planet/README.md
      label: Order of the scripts
    - path: findings/code/hip-67522-flares-do-not-follow-planet/PLAN.md
      label: Plan written before the 2026 data were opened
    - path: findings/code/hip-67522-flares-do-not-follow-planet/flares.csv
      label: All 31 candidate events with judgement
  repo: null
  data_inputs: "TESS 120 s light curves, sectors 11, 38, 64, 101, 102 (MAST); flare table of arXiv:2507.00791"
credit:
  observed_by: "NASA TESS"
  measured_by: "Wentao Li, with Claude Opus 5.6 (Anthropic)"
  found_by: "Wentao Li, with Claude Opus 5.6 (Anthropic)"
data:
  survey: "TESS"
  release: "Sectors 11, 38, 64, 101 and 102, SPOC 120 s light curves"
  usage_rules: "Public"
known_check:
  date: "2027-01-02"
  sources: ["arXiv", "OpenAlex", "Skydex llms.txt"]
  result: "No published flare test with the 2026 data found. James et al. (arXiv:2609.35979) use the same sectors for transit times."
reported_to: "not yet"
---

## Plain-language summary
HIP 67522 is a young Sun-like star. A 2025 paper in Nature reported that its closest planet sets off flares on it, because most flares came just after the planet passed in front. TESS has since watched the star for 44 more days. The new flares do not favour that part of the orbit.

## Introduction
Ilin et al. (2025) found 15 flares between 2019 and 2024, 11 of them in the fifth of the orbit that follows the transit of planet b. They described the effect as persistent. Sectors 101 and 102 of TESS came after that work and allow a clean test, because the phases to look at were fixed in advance.

## Methods
We wrote down the test before opening the new data. Our flare finder uses the published rule (three points in a row above 3 sigma, transits removed) and finds all 12 published TESS flares. It also finds seven weaker events in the same old data that the paper does not list. We judged pictures of all 31 events, old and new mixed, without seeing times or phases. Of the 12 new ones, six were secure flares, four likely, one weak and one not a flare. Planted flares of 0.6% or more are found in the new data at least 96% of the time, and those of 0.4% about 80% of the time, equally inside and outside the phases tested.

## Results
| Flares | At phase 0 to 0.2 | Chance if the claimed share (0.73) holds |
|---|---|---|
| Published | 11 of 15 | |
| New, secure | 1 of 6 | 0.006 |
| New, secure and likely | 1 of 10 | 0.00005 |
| New, flares within 0.3 days counted once | 1 of 8 | 0.0006 |

Allowing for the uncertainty of the published share raises these to 0.02, 0.002 and 0.006. With no link to the planet, 22% of flares should fall there, and 1 of 10 is ordinary. The star did not go quiet: it flared about as often as before.

## Discussion
Three of the published flares came within seven hours of each other. Counted as one event, the published grouping has a chance of about 1% of arising somewhere along the orbit (under 0.1% if counted as three). Adding the new flares raises that to 28% (1.7% if every flare is counted separately). So either the grouping was chance, or the planet's influence switches on and off or moves. The new flares gather loosely near phase 0.85, which has a chance of 9% once neighbours are merged. The flare rate at the claimed phases fell from 8 in 13.1 days to 1 in 9.4 days, which alone has a chance of 6%. TESS cannot say which explanation is right, but a steady effect of the published strength is not seen. We did not re-analyse the CHEOPS data.
