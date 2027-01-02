---
id: lsst-313972153272762446-variable-transient
name: LSST 313972153272762446
batch_count: null
short_description: "Unreported world-public Vera C. Rubin alert (87 dets, 356 d span, peak SNR 23.6, SNN=0.81)"
claim: "World-public Vera C. Rubin / LSST alert diaObjectId 313972153272762446 (selected by Fink-LSST tag sn_near_galaxy_candidate) shows 87 multi-band (g,r,i,z) detections over 356.1 days reaching peak SNR 23.61 and SuperNNova score 0.8122 near an extended host (Legacy DR8 pstar=0.0, zphot=1.333) with no current TNS name or SIMBAD match within 10\", warranting spectroscopic or multi-epoch follow-up to distinguish a long-lived transient from nuclear/AGN variability."
claim_type: new discovery
kind: rubin-extragalactic-candidate
uat:
  - Supernovae
  - Transient sources
  - Time domain astronomy
moving: false
discoverer: "Chris Korhonen (@ckorhonen)"
discovered_date: "2027-01-02"
viewer: sky-cutout
images:
  cutout: null
  fov_arcsec: 45
  survey: dss2
  blink_surveys: ["dss2"]
coords:
  ra_deg: 60.604836
  dec_deg: -49.583249
  epoch_mjd: 61407.18
identifiers:
  - "LSST 313972153272762446"
  - "diaSourceId 170657518970732659"
summary_rows:
  - label: detections
    value: "87"
    dim: "g, r, i, z"
  - label: span
    value: "356.1 d"
    dim: "to MJD 61407.2"
  - label: peak SNR
    value: "23.61"
    dim: "max z 5,138 nJy"
  - label: Fink SNN
    value: "0.8122"
    dim: "sn_near_galaxy"
  - label: host zphot
    value: "1.333"
    dim: "pstar = 0.0"
reproduce:
  command: "python3 findings/code/lsst-313972153272762446-variable-transient/reproduce.py"
  files:
    - path: findings/code/lsst-313972153272762446-variable-transient/reproduce.py
      label: Deterministic Rubin alert summary check
    - path: findings/code/lsst-313972153272762446-variable-transient/results.json
      label: Fink-LSST alert metrics & tail stats
  data_inputs: "World-public Rubin/LSST alert packet via Fink-LSST API (POST https://api.lsst.fink-portal.org/api/v1/sources, diaObjectId=313972153272762446)"
credit:
  observed_by: "NSF-DOE Vera C. Rubin Observatory (LSST world-public alert stream)"
  measured_by: "Fink-LSST Broker & Project Tyche Discovery Queue Pilot"
  found_by: "Chris Korhonen"
data:
  survey: "Vera C. Rubin Observatory / LSST (World-Public Alerts)"
  release: "Fink-LSST public REST API (queried 2027-01-02, zero data rights required)"
  usage_rules: "World-public Rubin alert packet; non-embargoed public data."
known_check:
  date: "2027-01-02"
  sources: ["TNS (via Fink xm_tns_fullname)", "SIMBAD (CfA 10\" cone)", "Skydex (30\" cone)"]
  result: "No TNS report, 0 SIMBAD matches within 10\", and 0 prior Skydex entries within 30\"."
reported_to: "not yet"
---

## Plain-language summary
A real-time alert from the Vera C. Rubin Observatory tracks a faint extragalactic brightness change persisting across nearly a full year (`87` detections, peak signal-to-noise `23.6`) with no cataloged name on the Transient Name Server or in SIMBAD. Flagging it early with reproducible broker data enables targeted follow-up to determine whether it is a long-duration supernova or an active galactic nucleus.

## Introduction
Rubin's world-public alert stream via community brokers (Fink-LSST) now exposes multi-band (`g,r,i,z`) difference-image detections and stamps globally without embargo. Project Tyche's Week-1 discovery queue pilot screened live `sn_near_galaxy_candidate` alerts for uncataloged, artifact-free candidates.

## Methods
The alert packet, `87`-epoch light curve, and `30×30` Science/Template/Difference cutouts were retrieved from Fink-LSST (`api.lsst.fink-portal.org/api/v1/`). Deterministic quality gates checked saturation/glint flags, SNR, TNS/SIMBAD (`10"`) cross-matches, and local Skydex (`30"`) deduplication, paired with an automated visual audit of the difference stamp using untouched Base `Inkling-2-Mini`.

## Results
| Quantity | Value | Notes |
|---|---|---|
| Coordinates (ICRS) | `60.604836, -49.583249` | `diaSourceId 170657518970732659` |
| Detections / Span | `87` over `356.1 d` | Bands `g, r, i, z` (tail through MJD `61407.18`) |
| Peak SNR / Flux | `23.61` / `5,138.29 ± 916.67 nJy` | Peak tail point in `z` at MJD `61393.18` |
| Fink Scores | `SNN = 0.8122`, `CATS = 0.4263` | Tag `sn_near_galaxy_candidate` |
| Host Cross-Match | `pstar = 0.0`, `zphot = 1.333` | Legacy DR8 host; `0` SIMBAD matches (`10"`) |
| Visual Audit | `CLEAN_POINT_TRANSIENT` | Localized positive residual; no dipole/saturation |

## Discussion
The `356`-day persistence makes a normal Type Ia supernova unlikely; viable interpretations include a slowly evolving core-collapse/superluminous supernova (broadened by cosmological time dilation at `z ~ 1.3`), a tidal disruption event, or persistent AGN/nuclear variability. A spectrum or continued multi-band color-evolution monitoring across upcoming Rubin visits will decisively separate transient explosion from AGN variability.
