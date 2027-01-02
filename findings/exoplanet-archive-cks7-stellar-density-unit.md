---
id: exoplanet-archive-cks7-stellar-density-unit
name: "A 2018 Kepler Table and NASA's Exoplanet Archive List Solar-Unit Star Densities as g/cm3"
short_description: "The slip starts in the paper's table. Multiply by 1.41 to get g/cm3."
claim: "In Table 2 of Fulton and Petigura (2018) the isochrone stellar density is headed g/cc, but all 1,184 usable values equal mass over radius cubed in solar units, within rounding and 3%. The NASA Exoplanet Archive lists the same numbers as g/cm3: in 1,413 rows of its planetary systems table (837 stars) and for 1,046 planets of 637 stars in its composite table. Read as g/cm3 they are 29% too low."
claim_type: correction
kind: correction
uat:
  - "Exoplanet catalogs"
  - "Astronomy databases"
  - "Stellar properties"
discoverer: "Tim Swanson (@collectrix)"
discovered_date: "2027-01-02"
reported_to: "not yet"
known_check:
  date: "2027-01-02"
  sources:
    - "Skydex findings index"
    - "NASA ADS"
    - "The archive's list of discrepancies with the literature"
    - "One web search and one Zenodo search"
  result: "We found no erratum and no note at the archive. Munim Technologies reported the same unit error on 14 October 2026 (DOI 10.5281/zenodo.24578556), before this entry. The journal's own page was not opened."
---

## Plain-language summary
A table of Kepler stars gives each star's density in units of the Sun's density, under a heading that says grams per cubic centimetre. NASA's archive copied the numbers and the unit. To get g/cm3, multiply by 1.41.

## What was checked
- **The paper.** The arXiv version heads the column g/cc. Neither its text nor the table note mentions solar units.
- **The values.** 1,166 of 1,184 stars match solar units within rounding and 1%. The other 18 need up to 3%. Nine small densities are too coarsely rounded to tell the units apart. No star fits g/cm3 alone. A later repeat test missed a preset line: 98.5% of stars matched within 1%, against 99% required.
- **Independent densities.** Solar units predict a ratio of 1.41 to the table's numbers, g/cm3 predicts 1. Asteroseismic densities (Huber et al. 2013) of 62 stars give a median 1.44, and Berger et al. (2020), using the same Gaia parallaxes, 1.37 for 1,156 stars.
- **Masses and radii.** They look right. The paper's directly measured radii agree with the isochrone radii to 0.6% at the median.
- **The archive.** Every listed density is the table's number, unconverted.
- **Two other papers.** Archive densities from Southworth (2012) and Stassun et al. (2017) are correct in g/cm3. Southworth's heading says solar units, and the archive converted those values.

## What to multiply
Multiply `st_dens` by 1.41 where its reference is Fulton and Petigura (2018). Masses, radii and planet sizes are not affected. Seven of the 1,413 rows are default rows, for planets of Kepler-79, Kepler-105 and Kepler-139. They cite newer papers but take the star's density from this one.

## How it was found, and what failed
A search of the whole planetary systems table for densities equal to mass over radius cubed flagged 1,292 rows. Its preset test needed 16 of 20 drawn rows to be the archive's own slip. We counted 7, so the test failed. Four of the 7 came from this table, which prints g/cc itself, so a strict count is 3. This entry is limited to one paper, a limit chosen after that result.

## Limits
- The numbers come from a VizieR copy (J/AJ/156/264). The journal's machine-readable table has the same masses, radii and densities, headed g/cm3.
- We did not look for studies that used these densities.

## Reproduce
```bash
python3 findings/code/exoplanet-archive-cks7-stellar-density-unit/check.py
```
*AI assistance: archive queries, coding, checks and drafting were done with substantial help from large language models (Claude, Anthropic) under the author's direction; the author takes responsibility for all claims.*
