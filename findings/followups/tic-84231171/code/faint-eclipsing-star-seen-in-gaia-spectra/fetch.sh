#!/bin/bash
# Gaia DR4 speeds, raw spectra and positions of TIC 84231171, raw spectra of eight quiet template stars, eclipse times of the finding
mkdir -p d entry
g(){ curl -s -G https://gea.esac.esa.int/data-server/data --data-urlencode "ID=Gaia DR4 $1" --data-urlencode "RELEASE=Gaia DR4" -d RETRIEVAL_TYPE=$2 -d FORMAT=csv -d DATA_STRUCTURE=DATAMODEL_STANDARD -o d/$3;}
g 1960260770828422272 EPOCH_PARAMETERS_RVS_SINGLE a.EPOCH_PARAMETERS_RVS_SINGLE;g 1960260770828422272 EPOCH_SPECTRUM_RVS a.sp.zip;g 1960260770828422272 EPOCH_ASTROMETRY EPOCH_ASTROMETRY_a.csv
for s in 1603267143629157120 1859954627138933888 1927832221552344576 231618931920424704 2005238836596868224 1807953155988203264 2928593411513650944 3210312170555686272;do g $s EPOCH_SPECTRUM_RVS $s.sp.zip;g $s EPOCH_PARAMETERS_RVS_SINGLE $s.EPOCH_PARAMETERS_RVS_SINGLE;done
curl -s https://raw.githubusercontent.com/dexes-org/skydex/main/findings/code/tic-84231171/etv_times.csv -o entry/etv_times.csv
