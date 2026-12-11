#!/bin/bash

#'
#' Script to build the container on the cluster.
#'


#'
#' Copy the files from the repo clone on the cluster (see
#' `_apptainer/README.md`):
#'
#' cd /home/lnell/tany_time && git pull
#' mkdir -p /staging/l/lnell/_apptainer/
#' cp -r _bash/_apptainer/{*.yml,*.def,_build.sh} /staging/l/lnell/_apptainer/
#'



export IN_DEF=tany_time.def
#' v2.7.0 was built under its own name while the ABC jobs still use the
#' v2.6.0 image (`tany_time.sif`), so they don't switch images mid-run
#' (owner, 2026-12-02). v2.8.0 (adds `stan-env`) follows the same
#' pattern. Once the ABC jobs finish, rename the newest to
#' `tany_time.sif` and set this back (`TODO.md`).
export OUT_SIF=tany_time_v2.8.0.sif

mkdir working

mv *.sh *.yml *.def ./working/

cd working

apptainer build ${OUT_SIF} ${IN_DEF}

## If you want to test it:
# apptainer shell -e ${OUT_SIF}

mv ${OUT_SIF} /staging/l/lnell/

cd ..
rm -r working
