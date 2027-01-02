Download the 120 s light curves of TIC 166527623 (TESS sectors 11, 38, 64, 101, 102) from MAST as s0011.fits ... s0102.fits.
Run det.py (flare finder), blind.py (transits removed, unlabelled pictures), un.py (phases and observing time), stat.py (odds), inj.py (planted flares), low.py (other thresholds), fig.py (figures).
low.py also reads the 20 s files as fs0101.fits and fs0102.fits; its finder misbehaves around the largest flare there, so its 20 s counts are not used.
PLAN.md was written before the 2026 data were opened; the blind judgement was added before phases were looked at.
