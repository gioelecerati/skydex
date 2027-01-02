# HIP 67522: does the planet set off flares? Plan, written 2027-01-02 before opening the 2026 data
Claim: Ilin et al. 2025 (Nature 643, 645; arXiv:2507.00791): 15 flares 2019-2024, 11 of them in orbital phase 0-0.2 after transit of planet b.
New data: TESS sectors 101 and 102 (March-April 2026), never used for this in anything found on OpenAlex/arXiv.
Ephemeris: P 6.9594731 d, T0 BJD 2458604.02376 (as in the archive; reproduces the paper's phases).
Detection as in the paper: PDCSAP 120 s, quality 0, detrended, 3 consecutive points above 3 sigma. My code must first find the 12 published TESS flares in sectors 11, 38, 64; any setting is fixed there.
Candidates judged by eye without seeing time or phase; rejected if background or position jumps.
Primary test: number k of new flares n at phase 0-0.2, weighted by observing time there.
 Uniform: p about 0.2. Claim: p about 0.73 (11 of 15), corrected for coverage.
 Likelihood ratio between the two, plus one-sided binomial chance for uniform. Confirmed: uniform p<0.01 and ratio >10. Fails: ratio <1/10 and claim p<0.05. Else undecided.
Secondary: phase range fitted to TESS-only old flares; 20 s data; flares with small separations (<0.3 d) counted once; planet c; stellar rotation.
## Blind judgement, written before looking at times or phases (31 pictures, old and new mixed)
sure: 2 3 5 6 7 8 9 10 16 17 18 19 20 26 28 29 30; likely: 0 13 14 21 23 27; weak: 1 11 15 22 24; not flares: 4 12 25
