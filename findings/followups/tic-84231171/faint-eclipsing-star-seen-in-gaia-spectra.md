---
parent: tic-84231171
id: faint-eclipsing-star-seen-in-gaia-spectra
title: "The faint eclipsing star of TIC 84231171 shows up in Gaia spectra, and an own three-body fit confirms the triple"
kind: follow-up
author: Avi Agola (@Phytonking), with Claude (Anthropic)
date: 2027-01-02
summary: "Gaia raw spectra show the faint eclipsing star of TIC 84231171, moving at 148 (+14/-25) km/s as the finding predicts (152). An own three-body fit confirms the triple, but the motions alone give masses only to 15-20%."
reproduce:
  command: cd findings/followups/tic-84231171/code/faint-eclipsing-star-seen-in-gaia-spectra && bash fetch.sh && bash run.sh
  files:
    - path: findings/followups/tic-84231171/code/faint-eclipsing-star-seen-in-gaia-spectra/chart.csv
      label: The numbers in the chart
    - path: findings/followups/tic-84231171/code/faint-eclipsing-star-seen-in-gaia-spectra/fetch.sh
      label: "Fetches the data"
    - path: findings/followups/tic-84231171/code/faint-eclipsing-star-seen-in-gaia-spectra/run.sh
      label: "Runs every test"
    - path: findings/followups/tic-84231171/code/faint-eclipsing-star-seen-in-gaia-spectra/sp.py
      label: "Loads the raw spectra"
    - path: findings/followups/tic-84231171/code/faint-eclipsing-star-seen-in-gaia-spectra/spec.py
      label: "Two stars with unknown spectra"
    - path: findings/followups/tic-84231171/code/faint-eclipsing-star-seen-in-gaia-spectra/spec.txt
      label: "Output"
    - path: findings/followups/tic-84231171/code/faint-eclipsing-star-seen-in-gaia-spectra/tmpl.py
      label: "Template stars"
    - path: findings/followups/tic-84231171/code/faint-eclipsing-star-seen-in-gaia-spectra/faint.py
      label: "Search with templates"
    - path: findings/followups/tic-84231171/code/faint-eclipsing-star-seen-in-gaia-spectra/faint.txt
      label: "Output"
    - path: findings/followups/tic-84231171/code/faint-eclipsing-star-seen-in-gaia-spectra/weigh.py
      label: "Swing of the faint star, with controls"
    - path: findings/followups/tic-84231171/code/faint-eclipsing-star-seen-in-gaia-spectra/weigh.txt
      label: "Output"
    - path: findings/followups/tic-84231171/code/faint-eclipsing-star-seen-in-gaia-spectra/strength.py
      label: "Expected light share"
    - path: findings/followups/tic-84231171/code/faint-eclipsing-star-seen-in-gaia-spectra/strength.txt
      label: "Output"
    - path: findings/followups/tic-84231171/code/faint-eclipsing-star-seen-in-gaia-spectra/three.c
      label: "Three-body motion"
    - path: findings/followups/tic-84231171/code/faint-eclipsing-star-seen-in-gaia-spectra/nb.py
      label: "Model set-up"
    - path: findings/followups/tic-84231171/code/faint-eclipsing-star-seen-in-gaia-spectra/ap.py
      label: "Loads the Gaia positions"
    - path: findings/followups/tic-84231171/code/faint-eclipsing-star-seen-in-gaia-spectra/joint.py
      label: "Three-body fit, grid of starts"
    - path: findings/followups/tic-84231171/code/faint-eclipsing-star-seen-in-gaia-spectra/joint.txt
      label: "Output"
    - path: findings/followups/tic-84231171/code/faint-eclipsing-star-seen-in-gaia-spectra/polish.py
      label: "Longer fits, opposite direction"
    - path: findings/followups/tic-84231171/code/faint-eclipsing-star-seen-in-gaia-spectra/polish.txt
      label: "Output"
    - path: findings/followups/tic-84231171/code/faint-eclipsing-star-seen-in-gaia-spectra/mass.py
      label: "Misfit at fixed masses"
    - path: findings/followups/tic-84231171/code/faint-eclipsing-star-seen-in-gaia-spectra/mass.txt
      label: "Output"
    - path: findings/followups/tic-84231171/code/faint-eclipsing-star-seen-in-gaia-spectra/combine.py
      label: "Mass ranges"
    - path: findings/followups/tic-84231171/code/faint-eclipsing-star-seen-in-gaia-spectra/combine.txt
      label: "Output"
  data_inputs: "Gaia DR4 raw RVS spectra, epoch speeds and epoch positions (ESA); eclipse times attached to the finding (TESS-SPOC)"
evidence:
  - label: "Swing of the faint star Ab"
    value: "148 (+14/-25) km/s; the finding implies 152"
  - label: "Same speeds dealt to wrong visits"
    value: "0 of 400 do as well"
  - label: "Strength of its lines"
    value: "2.8 +- 0.5%, about half of what was expected"
  - label: "No third star, own fit"
    value: "misfit 9,184 against 184"
  - label: "Third star orbiting the opposite way"
    value: "misfit 794 against 184"
  - label: "Mass of the bright star, motions and spectra"
    value: "1.32 (1.18 to 1.59) Suns; the finding adopted 1.72"
  - label: "Mass of the third star"
    value: "0.44 (0.41 to 0.50) Suns; the finding has 0.50"
viewer_data:
  plot:
    made_from: {"file": "findings/followups/tic-84231171/code/faint-eclipsing-star-seen-in-gaia-spectra/chart.csv", "x": "x", "line": ["s1", "s2"]}
    mode: "scatter"
    x_label: "Assumed swing of the faint star (km/s)"
    y_label: "Gain in fit"
    series:
      - label: "Best of 95% of scrambled trials"
        style: line
        points:
          [[-250, 8.7], [250, 8.7]]
      - label: "Gaia spectra"
        style: line
        points:
          [[-250, -2.77], [-245, -2.94], [-240, -3.08], [-235, -3.17], [-220, -3.31], [-205, -3.52], [-200, -3.57], [-195, -3.58],
           [-190, -3.52], [-185, -3.42], [-180, -3.27], [-170, -2.94], [-165, -2.74], [-160, -2.51], [-155, -2.23], [-150, -1.91],
           [-140, -1.23], [-135, -0.94], [-130, -0.71], [-125, -0.56], [-120, -0.48], [-115, -0.45], [-110, -0.46], [-95, -0.6],
           [-90, -0.62], [-85, -0.63], [-80, -0.61], [-75, 0.73], [-70, 0.66], [-60, 0.64], [-55, 0.62], [-50, 0.56],
           [-45, 0.48], [-35, 0.26], [-30, 0.16], [-25, 0.1], [-20, 0.07], [-15, 0.06], [-10, 0.09], [-5, 0.15],
           [0, 0.27], [5, 0.47], [10, 0.75], [15, 1.14], [20, 1.65], [25, 2.29], [30, 3.09], [35, 4.02],
           [40, 5.07], [50, 7.27], [55, 8.28], [60, 9.16], [65, 9.86], [70, 10.37], [75, 10.69], [80, 10.85],
           [85, 10.9], [90, 10.92], [95, 10.98], [100, 11.15], [105, 11.49], [110, 12.02], [115, 12.71], [120, 13.52],
           [125, 14.36], [130, 15.16], [135, 15.83], [140, 16.33], [145, 16.6], [150, 16.63], [155, 16.41], [160, 15.92],
           [165, 15.19], [170, 14.24], [175, 13.14], [180, 11.93], [185, 10.69], [190, 9.48], [195, 8.34], [200, 7.3],
           [205, 6.36], [210, 5.54], [215, 4.82], [220, 4.18], [225, 3.62], [230, 3.12], [235, 2.66], [240, 2.23],
           [250, 1.42]]
---

## Findings

**The finding asks for one missing measurement: the speed of the faint eclipsing star. We found that star in Gaia's raw spectra. It swings by 148 (+14/−25) km/s, and the finding's masses imply 152. Our own three-body fit also confirms the third star and its direction. But without an assumed mass, the three stars can be weighed only to about 15 to 20%, and the best values are lower than the adopted ones.**

**1. The faint star is in the spectra**

Gaia lists speeds only for the bright star (Aa). The faint star (Ab) gives about 6% of the light, so its lines hide in those of Aa. Gaia DR4 also has the raw spectra of 34 visits. We used the 25 that are outside the eclipses. Aa got its own free spectrum. For Ab we used the real Gaia spectrum of a quiet star of 4,800 K, smeared for a rotation in step with the orbit. Then we tried every swing from −250 to +250 km/s.

| | Value |
|---|---|
| Best swing of Ab | 148 km/s |
| Range from drawing the visits again | 123 to 162 km/s |
| Swing of Aa | 76.0 ± 1.1 km/s |
| Mass ratio Ab / Aa | 0.51 (0.47 to 0.62); the finding has 0.496 |

With these two swings alone, Aa has 1.7 Suns, but anything from 1.1 to 2.1 is possible. The finding's 1.72 lies in the middle.

**2. Its lines are weaker than expected**

They have 2.8 ± 0.5% of the full strength. From the finding's sizes and temperatures we expect 6 to 7% of the light. None of the eight template stars, from 4,500 to 5,800 K, changes this. Strong magnetic activity can fill up the calcium lines that dominate this part of the spectrum, and a star that turns once in 2.1 days should be active. We did not test that idea.

**3. An own three-body fit**

We fitted the finding's 105 eclipse times, Gaia's 33 speeds and 117 single Gaia position measurements with our own code. The finding used Gaia's published orbit, and we used the single positions.

| Model | Misfit |
|---|---|
| **Third star, same direction as the pair** | **184** |
| Third star, opposite direction | 794 |
| No third star | 9,184 |

The deep eclipses scatter by 3.7 seconds around the fit, as in the finding (3.6). The outer eccentricity is 0.065 (finding: 0.067).

**4. The masses are less certain than they look**

The finding adopts 1.727 ± 0.050 Suns for Aa from a Gaia catalogue, and says so. Its small mass errors come from there. We held the mass of Aa at a row of values and fitted all the rest:

| Mass of Aa held at | 0.9 | 1.1 | 1.3 | 1.5 | 1.7 | 1.9 | 2.2 |
|---|---|---|---|---|---|---|---|
| Misfit | 190.2 | 184.7 | 183.6 | 184.5 | 186.5 | 188.9 | 192.7 |

| Star | Finding, adopted | Finding, no assumed mass | Ours, motions and spectra |
|---|---|---|---|
| Aa | 1.72 ± 0.05 | 1.52 ± 0.28 | 1.32 (1.18 to 1.59) |
| Ab | 0.852 ± 0.017 | not given | 0.74 (0.69 to 0.82) |
| Third star | 0.501 ± 0.019 | 0.46 ± 0.06 | 0.44 (0.41 to 0.50) |

Masses are in Suns. The adopted 1.72 is not ruled out: its misfit is 2.8 above the best, or about 1.7 times the error. The high temperature of Aa (7,800 K) also speaks for a mass near 1.7. So the finding's values may well be right, but its small errors rest on the catalogue mass and not on the motions.

## Controls

- **Scrambled visits.** We dealt the faint star's speeds to the wrong visits 400 times and took the best swing each time. The gain in fit was 3.9 in the middle, 8.7 at the 95% mark and 15.8 at most. The real gain is 16.7.
- **Planted star.** A star planted at 150 km/s came back at 149 ± 10. Without a planted star, the gain was at most 4.7 in 60 tries.
- **Other choices.** Eight templates give 144 to 153 km/s. Rotations from 5 to 50 km/s give 144 to 150, and six other filters give 147 to 151.
- **Starts.** Both directions of the outer orbit began from the same kind of grid, 432 starts each. The best five for the opposite direction got a shorter final fit, but a gap of 610 is far more than that could close.

## Tests that did not settle anything

- With a fully free spectrum for the faint star, 145 km/s also stands out, but so do false values between −60 and +100. This version proves nothing alone.
- Our first fits stopped in wrong minima with a scatter of 15 seconds. Only the grid of starts and a longer fit reached the solution above.
- Our fit prefers a tilt of about 5 degrees between the two orbits. We left out the eclipse depths, which the finding used for its limit of 1.8 degrees. So we do not question that limit.

## Limits

- The zero point of the template matters. We set it to the speed of the whole system, −4.6 km/s. If it is left free, the best swing falls to 130 to 145 km/s, and the fit is hardly better.
- The range of scales used from the spectra was chosen after the first look. All the settings we tried are in the attached output.
- We used the finding's eclipse times and did not measure them again. We added 2 seconds to their errors.
- Tides between the two eclipsing stars are not in our model. The finding gives them 8% of the turning of the inner orbit.

## Next steps

- One or two good spectra when Ab moves fastest (a quarter of an orbit before or after the deep eclipse) would measure its swing to 1 km/s. That would fix all three masses without the catalogue.
- The calcium lines in such spectra would show if Ab is active.
