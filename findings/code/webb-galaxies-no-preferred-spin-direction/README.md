Order: published_list.py (reads the arXiv source of 2502.18781), spin.py and cw.py (download images, cut out galaxies), feat.py (direction), score.py (spiral score), final.py (counts).
Second method: gan.py, ganall.py. By distance: zsplit.py. Counts: counts.json. All 6,218 spirals: spirals.csv. Negative strength sign in the code means clockwise.

Rebuild of the published method: compile ganalyzer_rebuild.cpp against ROOT (libSpectrum), then rebuild_run.py (set ROOT_LIB) and rebuild_totals.py. Choices not given in the papers are listed in REBUILD_PLAN.md.
