Written before any count. Rebuild of Ganalyzer from arXiv:1105.3214 and 2502.18781 (original source not obtainable).
Same: Otsu foreground, 8-connected objects, 1000 px minimum, pixel-median centre then best 5x5 median, radius = farthest foreground pixel,
360x35 plot of 5x5 medians, median filter along angle (51), TSpectrum peaks (sigma 10, threshold 5%, 1 iteration), straight-line fit, >=30 peaks, |slope|>=0.35.
My choices (not in papers): 2x enlargement, asinh stretch to 8 bit, radial range 0.1-0.45/0.2-0.55/0.3-0.65/0.4-0.75 r (longest group wins), linking peaks within 15 deg of the previous row.
Each galaxy also run mirrored. Direction rule checked only on agreement with the published list.
Reported: raw counts on originals, raw on mirrors, and galaxies where the two answers are opposite (consistent). Claim 60:40; rejected if consistent share <55% at >4 sigma.
