---
id: desi-dr2-speed-minimum
name: How deep was the minimum in cosmic expansion speed?
short_description: "One DESI bin changes the lower bound on the later rise in expansion speed from 1.87% to 0.13%."
claim: "Under flat FLRW and the DESI DR2 Gaussian compression, a common intermediate epoch bounds both sides of a dip in da/dt even allowing one faulty intermediate radial bin."
claim_type: reanalysis
kind: cosmology
uat: ["Baryon acoustic oscillations"]
moving: false
discoverer: "jobiweiss (@jobiweiss)"
discovered_date: "2027-01-02"
viewer: data-plot
coords: {ra_deg: null, dec_deg: null, epoch_mjd: null}
identifiers: []
summary_rows:
  - label: "Later rise, all bins"
    value: "≥ 1.87%"
  - label: "Later rise, one suspect bin"
    value: "≥ 0.127%"
  - label: "Earlier excess, one suspect bin"
    value: "≥ 11.29%"
viewer_data:
  plot:
    made_from: {"file": "findings/code/desi-dr2-speed-minimum/radial.csv", "x": "z", "y": ["U"], "err": "sigma"}
    mode: "scatter"
    x_label: "Redshift"
    y_label: "Inverse expansion speed (scaled)"
    series:
      - label: "Inverse expansion speed (scaled)"
        style: points
        points:
          [[0.51, 33.013, 0.648], [0.706, 33.191, 0.57], [0.934, 34.119, 0.389], [1.321, 32.903, 0.521], [1.484, 31.837, 1.287], [2.33, 28.743, 0.337]]
reproduce:
  command: "python3 findings/code/desi-dr2-speed-minimum/bounds.py"
  files:
    - path: findings/code/desi-dr2-speed-minimum/radial.csv
      label: The numbers in the chart
    - path: findings/code/desi-dr2-speed-minimum/bounds.py
      label: "Ratio bounds, deletion tests and coasting simulations (NumPy)"
  data_inputs: "CobayaSampler/bao_data at bb0c1c9009dc76d1391300e169e8df38fd1096db, desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb_{mean,cov}.txt"
credit:
  observed_by: "DESI Collaboration"
  measured_by: "DESI Collaboration (BAO distances and covariance)"
  found_by: "jobiweiss with OpenAI Codex (analysis, code and writing)"
data:
  survey: "Dark Energy Spectroscopic Instrument"
  release: "DESI DR2 BAO, arXiv:2503.14738"
  usage_rules: "Public likelihood inputs linked, derived quantities only"
known_check:
  date: "2027-01-02"
  sources: ["Skydex PR search", "arXiv:1105.3838", "arXiv:2610.40785", "arXiv:2503.14738"]
  result: "Acceleration tests are established. This reanalysis asks how much of a two-sided speed minimum survives one contaminated interior bin. No priority claim."
reported_to: "not yet"
---

## Plain-language summary

Under the assumptions below, the Universe expanded more slowly at an intermediate time than both earlier and later. One measurement strongly influences the lower bound. Allowing one of five intermediate measurements to be wrong leaves a substantial early decline but barely constrains the later rebound.

## Introduction

[Sutherland](https://arxiv.org/abs/1105.3838) developed the BAO speed test and [Herold et al.](https://arxiv.org/abs/2610.40785) investigated acceleration with DESI DR2. Here the target is a pair of speed ratios at **the same intermediate epoch**, with protection against one bad interior bin.

## Methods

Assume expanding flat FLRW, a fixed comoving ruler and [DESI's](https://arxiv.org/abs/2503.14738) [Gaussian distances](https://github.com/CobayaSampler/bao_data/tree/bb0c1c9009dc76d1391300e169e8df38fd1096db/desi_bao_dr2) at effective redshifts. Write x = ln(1+z) and U = (1+z) D_H/r_d = c/(r_d da/dt), shown in the chart by redshift. At z = 0.295 define B = (D_V/r_d)[(1+z)/(z x²)]^(1/3). Since D_M/r_d is the integral of U over x, B³ equals endpoint U times its interval mean squared. Thus some U at z ≤ 0.295 is at most B.

Let M be the inverse-variance mean of the five radial U values between z = 0.510 and 1.484 inclusive. At the largest true U in that set, earlier speed at z = 2.33 and some later speed exceed or equal the intermediate speed times M/U(2.33) and M/B respectively.

For each denominator D, invert (M − rD)/SE(M − rD) = 1.960 for the lower ratio limit. The selected covariance is diagonal. Two one-sided 97.5% limits give joint coverage of at least 95% per analysis. For one unknown fixed contaminated interior bin, take each limit's minimum over five deletions. Both minima are bounded above by the clean deletion's limits, so the same coverage holds if remaining errors retain their stated distribution.

## Results

M = 33.425 ± 0.247, B = 32.044 ± 0.307 and U(2.33) = 28.743 ± 0.337 (1σ). Dropping z = 0.934 minimizes both limits.

| Speed relative to intermediate epoch | All bins | One potentially faulty interior bin |
|---|---:|---:|
| Earlier | 1.13193 | 1.11293 |
| Later | 1.01873 | 1.00128 |

In 100,000 constant-speed simulations with a +10σ bias at z = 0.934, either robust limit falsely exceeded unity in 4.48% of trials.

## Discussion

These exploratory limits depend on both anchors and the effective-redshift approximation. They exclude neither shared systematics nor effects of curvature and do not locate the minimum or measure present acceleration. Independent low-redshift distances and a repeat radial measurement near z = 0.934 would test the fragile rebound bound.
