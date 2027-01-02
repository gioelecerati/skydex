#!/bin/bash
# after fetch.sh; needs gcc, numpy, scipy, pandas, astropy; about 8 minutes with 8 processes
export OPENBLAS_NUM_THREADS=1;PY=${PY:-python3}
gcc -O3 -march=native -ffast-math -fno-finite-math-only -shared -fPIC three.c -o libthree.so -lm
for x in strength spec faint weigh joint polish mass combine;do $PY $x.py > $x.txt;done
