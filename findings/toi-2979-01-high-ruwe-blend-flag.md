---
id: toi-2979-01-high-ruwe-blend-flag
name: TOI-2979.01 (TIC 311252710)
batch_count: null
short_description: "Active TESS PC showing extreme Gaia DR3 RUWE=23.51, 3.41% depth, and 9.75\" neighbor"
claim: "Active TESS Planet Candidate TOI-2979.01 (TIC 311252710) exhibits extreme Gaia DR3 astrometric excess (RUWE = 23.51, AEN = 3.11 mas), elevated RV error (4.48 km/s), a 3.41% transit depth (Rp/Rs = 0.185), and a companion at 9.75\" (delta-G = 4.66), strongly indicating an unresolved stellar multiple or eclipsing-binary false positive requiring radial-velocity and speckle follow-up before planetary confirmation."
claim_type: confirmation
kind: exoplanet-vetting-flag
uat:
  - Exoplanet astronomy
  - Eclipsing binary stars
  - Astrometry
moving: false
discoverer: "Chris Korhonen (@ckorhonen)"
discovered_date: "2027-01-02"
viewer: sky-cutout
images:
  cutout: null
  fov_arcsec: 60
  survey: dss2
  blink_surveys: ["dss2"]
coords:
  ra_deg: 151.885667
  dec_deg: -43.629408
  epoch_mjd: null
identifiers:
  - "TOI-2979.01"
  - "TIC 311252710"
summary_rows:
  - label: period
    value: "5.49133 d"
  - label: depth
    value: "34,135 ppm"
    dim: "±654 ppm (3.41%)"
  - label: Gaia RUWE
    value: "23.51"
    dim: "AEN 3.11 mas"
  - label: RV error
    value: "4.48 km/s"
    dim: "Gaia DR3"
  - label: neighbor
    value: "9.75\""
    dim: "ΔG = 4.66 mag"
reproduce:
  command: "python3 findings/code/toi-2979-01-high-ruwe-blend-flag/reproduce.py"
  files:
    - path: findings/code/toi-2979-01-high-ruwe-blend-flag/reproduce.py
      label: Deterministic ExoFOP & Gaia DR3 vetting audit
    - path: findings/code/toi-2979-01-high-ruwe-blend-flag/results.json
      label: Derived observables and risk flags
  data_inputs: "Public ExoFOP-TESS TOI table (TOI 2979.01 / TIC 311252710) and GAVO Gaia DR3 gaia.dr3lite"
credit:
  observed_by: "TESS (NASA/MIT) & ESA Gaia DR3"
  measured_by: "Project Tyche Discovery Queue Pilot (tyche-1-0102r1 + deterministic Python)"
  found_by: "Chris Korhonen"
data:
  survey: "TESS / Gaia DR3"
  release: "ExoFOP-TESS live table (2027-01-02) & Gaia DR3 (ESA/Gaia/DPAC)"
  usage_rules: "Public archival data; Gaia DR3 CC BY 3.0 IGO (credit ESA/Gaia/DPAC)."
known_check:
  date: "2027-01-02"
  sources: ["ExoFOP-TESS", "Gaia DR3 (GAVO)", "SIMBAD (CfA)", "Skydex"]
  result: "Listed as active PC on ExoFOP-TESS and Pl? in SIMBAD (0.11\"); no prior Skydex entries within 30\"."
reported_to: "not yet"
---

## Plain-language summary
TESS candidate planet TOI-2979.01 (currently listed as an active Planet Candidate) orbits a star whose Gaia DR3 astrometric wobble is more than 16 times worse than a normal single star, alongside a 3.41% dip depth and a nearby star 9.75 arcseconds away. These combined public archive signals strongly point toward an unresolved binary or eclipsing-binary system rather than a clean single-star planet.

## Introduction
High-signal-to-noise TESS Planet Candidates (`SNR = 53.89`, Sectors 9, 62, 63) are prioritized for ground-based follow-up. Automated screening with Project Tyche's real-sky discovery queue flagged TOI-2979.01 for severe astrometric and photometric binary risk factors using existing public catalogs.

## Methods
Public ExoFOP-TESS pre-followup observables were joined to ESA Gaia DR3 (`gaia.dr3lite` via GAVO VOTable 15" cone upload) and checked against SIMBAD (Harvard CfA TAP) and the Skydex catalog mirror. Deterministic threshold gates computed the implied radius ratio (`sqrt(depth_ppm / 1e6)`), astrometric excess flags (`RUWE > 1.4`), and TESS-pixel neighbor crowding (`<= 15"`).

## Results
| Quantity | Value | Notes |
|---|---|---|
| Period / Duration | `5.49133 d` / `5.371 hr` | TESS Sectors `9, 62, 63`, `SNR = 53.89` |
| Transit Depth | `34,135.1 ± 654.4 ppm` | `3.41%`, implied `Rp/Rs = 0.1848` |
| Gaia DR3 `RUWE` | `23.51` | Single-star limit `<= 1.4` (`16.8×` elevated) |
| Gaia DR3 `AEN` | `3.11 mas` | Strong non-single-star astrometric residual |
| Gaia DR3 `RV err` | `4.48 km/s` | Consistent with binary orbital velocity scatter |
| Nearest Neighbor | `9.75"` (`ΔG = 4.66 mag`) | Within one 21" TESS pixel |

## Discussion
Extreme `RUWE` can reflect an unresolved binary host whose light dilutes or mimics a planetary transit, or a triple system containing a background or bound eclipsing binary; it does not strictly rule out a planet orbiting one component. Missing stellar radius on ExoFOP likely stems from this non-single-star fit failure. High-resolution speckle imaging, TESS multi-sector odd-even/secondary eclipse analysis, and multi-epoch radial velocities would decisively classify the system.
