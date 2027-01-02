---
id: webb-galaxies-no-preferred-spin-direction
name: Webb's galaxies have no preferred spin direction
batch_count: null
short_description: "6,218 likely spirals in ten Webb images turn both ways equally often, against a 2025 claim of 60 to 40"
claim: "In ten public Webb images, 3,129 likely spiral galaxies turn clockwise and 3,089 counterclockwise (50.3 +- 0.6%), which rules out the published 60:40 excess as a property of the sky."
claim_type: null-result
kind: spiral galaxies
uat:
  - Spiral galaxies
  - Observational cosmology
  - James Webb Space Telescope
moving: false
discoverer: "Wentao Li (@VictorLiwentao)"
discovered_date: "2027-01-02"
viewer: figure
images:
  cutout: "findings/assets/webb-galaxies-no-preferred-spin-direction/gallery.webp"
  cutout_label: "Webb F150W + F200W, GOODS-South, examples. Top two rows turn clockwise, bottom two counterclockwise"
  crosshair: false
  figure: "findings/assets/webb-galaxies-no-preferred-spin-direction/chart.webp"
  figure_caption: "Share of spirals turning clockwise in each Webb image. Red: the published list. Blue: this work."
coords:
  ra_deg: null
  dec_deg: null
  epoch_mjd: null
identifiers: []
summary_rows:
  - label: clockwise to counterclockwise
    value: "3,129 to 3,089"
  - label: share clockwise
    value: "50.3%"
    dim: "+-0.6%"
  - label: published claim
    value: "158 to 105 (60%)"
  - label: looser cut
    value: "16,618 to 16,561"
reproduce:
  command: "python3 findings/code/webb-galaxies-no-preferred-spin-direction/final.py"
  files:
    - path: findings/code/webb-galaxies-no-preferred-spin-direction/README.md
      label: Order of the scripts
    - path: findings/code/webb-galaxies-no-preferred-spin-direction/spirals.csv
      label: All 6,218 spirals with direction
    - path: findings/code/webb-galaxies-no-preferred-spin-direction/counts.json
      label: Counts per field and cut
  repo: null
  data_inputs: "DAWN JWST Archive v7 mosaics; COSMOS-Web DR1 mosaics; table in arXiv:2502.18781"
credit:
  observed_by: "NASA/ESA/CSA James Webb Space Telescope (JADES, PRIMER, CEERS, NEP TDF, COSMOS-Web and other public programmes)"
  measured_by: "Wentao Li, with Claude Opus 5.6 (Anthropic)"
  found_by: "Wentao Li, with Claude Opus 5.6 (Anthropic)"
data:
  survey: "JWST NIRCam"
  release: "DAWN JWST Archive v7.2 to v7.5; COSMOS-Web DR1 v1.0"
  usage_rules: "Public"
known_check:
  date: "2027-01-02"
  sources: ["arXiv", "OpenAlex", "Skydex llms.txt", "web search"]
  result: "No published re-test with Webb images found. Ground-based surveys were already found balanced by Iye et al. (2021) and Patel & Desmond (2024)."
reported_to: "not yet"
---

## Plain-language summary
A 2025 paper reported that 60% of the spiral galaxies in one deep Webb image turn clockwise, and headlines asked whether the Universe was born spinning inside a black hole. We counted 6,218 likely spirals in ten Webb images, and they turn both ways equally often.

## Introduction
Shamir (2025, MNRAS 538, 76) listed 158 clockwise and 105 counterclockwise galaxies in the JADES GOODS-South field (chance about 1 in 1,500). If that reflects the Universe, other Webb fields must show it too. The author also describes an axis near the poles of our galaxy, so that the excess should reverse in the northern half of the sky.

## Methods
We measured the winding of the arms in F150W and F200W images (F150W and F277W in COSMOS-Web) with a program whose answer flips exactly when the image is mirrored. Its cuts were set on agreement with the directions in the published list and on a blind look at the images, never on the counts; the stricter spiral cut was added after that look showed many non-spirals in the first sample. On clear cases it agrees with the published directions for 70 of 71 galaxies, and a blind look at randomly mirrored images agreed on 32 of the 33 galaxies whose direction could be read by eye.

## Results
| Sample | Clockwise | Counterclockwise | Share clockwise |
|---|---|---|---|
| Published list, GOODS-South | 158 | 105 | 60 +- 3% |
| This work, GOODS-South | 113 | 103 | 52.3 +- 3.4% |
| This work, nine other images | 3,016 | 2,986 | 50.2 +- 0.6% |
| This work, looser cut, all ten | 16,618 | 16,561 | 50.1 +- 0.3% |

If only 60% of our picks are real spirals, a true 60:40 split would show up as about 55:45, which the data exclude by about 8 standard deviations. The version that reverses between the two halves of the sky is excluded by about 7. A second method on nine of the images gives 4,414 to 4,565, and photometric distances for seven fields show no trend.

## Discussion
In GOODS-South alone our clean sample is too small to exclude the claim; the verdict comes from the other fields. We did not find why the published list is uneven. Chance or the choice of galaxies are both possible, and it contains at least two galaxies twice (numbers 131 and 132, 176 and 177). A caution from our own work: the first version of our second method gave 65% clockwise, and gave the same on mirrored images, because of the order in which it joined points along the arms. The author's own program is no longer offered on their website, so we rebuilt it from the two papers that describe it, with the same published peak finder. Some steps are not described, and there we had to choose. The rebuild agrees with 85% of the published directions it can read (104 galaxies) and is also even: 394 to 414 in GOODS-South and 13,771 to 13,765 in all ten images. On mirrored images it gives 13,890 to 13,475, a lean of 0.8% that is its own. Running the original program remains the decisive check.
