#!/bin/bash

#'
#' Script to use baypass to look for evidence of selection in relation
#' to abundance.
#' Must be run after an initial run of baypass that generates the omega file.
#'


. /app/.bashrc
. bin/helpers.sh || exit 1
conda activate baypass-env

export THREADS=$(count_threads)

# Edit these for your system:
export INPUTS_PARENT_DIR="/staging/l/lnell/dna/baypass"
export PARENT_DIR_OUT="/staging/l/lnell/dna/baypass/beta"

#' Number of retained MCMC samples. Set explicitly because BayPass 3.1
#' lowered the default from 1,000 to 250. More samples raise the ceiling on
#' Bayes factors (reached when a SNP's PIP is 1 in every sample) and reduce
#' run-to-run Monte Carlo noise.
#' Run time scales roughly linearly with this.
#' Expected run time: 2.31 runs with 1,000 samples (thin 20, burn-in 5,000,
#' up to 20 pilot runs of 500; <= 35,000 iterations) took 9–12 h with 8
#' CPUs. With 3.1 defaults otherwise (thin 20, burn-in 1,000, 10 pilot runs
#' of 100), 5,000 samples is ~102,000 iterations, i.e., ~3–4x longer:
#' roughly 25–50 h per job if speed per iteration is unchanged. Measured
#' 2026-11-04 for the core model: ~2.5 s per iteration on 1.02 million SNPs
#' (~71 h), so jobs run on thinned subsamples (~176k-341k SNPs; core model
#' measured 2026-11-05: mp050 19-32 h, mp075 18-20 h, mp100 10 h per job,
#' longer than the 13-24 h scaled from SNP counts). The covariate model's speed isn't measured yet, so
#' check the first job's progress before submitting the rest.
export NVAL=5000

#'
#' Each job runs on one thinned subsample (1-3) with that subsample's own
#' Omega from `01-baypass-init` (owner, 2026-11-04); results are combined
#' across subsamples locally. (The 2025 runs used Omega from all SNPs
#' because subsample Omegas disagreed; see `02-check-omegas`.)
#'


#' ========================================================================
#' Arguments
#' ========================================================================

export ISING_BETA=$1
export RUN_NUM=$2
export SEED=$3
#' Missing-data setting tag (e.g., `mp075`; see `00-baypass-inputs.sh`).
export MP_TAG=$4
#' Thinned subsample (1-3); inputs and Ω are those of this setting and
#' subsample.
export SUBSAMPLE=$5
#' Covariate: name of a file in `covariates/` (transferred with the job;
#' written by `_R/baypass-covariates.R`): `hm_logN_6`, `logN`, `logN_lag1`
#' (2026-11 rerun), or `logN_adult6`, `logN_larval6`, `wtemp_1`, `wtemp_6`,
#' `d13C_1`, `d13C_6`, `cohort` (timing by mechanism, `_R/env-design.md`,
#' 2026-12), or `logN_snks`, `logN_lag1_snks` (SN + KS abundance, for the
#' 21-pool tag `mp075n21`; `_R/baypass-covariates-n21.R`, 2026-12-16). One covariate per job: the AUX model with several covariates
#' in one file fits a multiple regression (manual v3.1, 6.2).
#' `covariates/<covariate>.pools` marks the pools the covariate uses
#' (`d13C_1` drops SN-1-02_S55); the others are removed from the inputs
#' and Ω by `bin/baypass-drop-pools.sh`.
export COV=$6
export E_FILE=$(pwd)/${COV}.txt
export P_FILE=$(pwd)/${COV}.pools
#' Data (optional 7th argument; default `snp`): `snp` (the SNP subsamples
#' above), or the indel sets of `_R/indel-combine.R`: `indel-nonhp`
#' (non-homopolymer) and `indel-hp` (homopolymer), each one set, not
#' subsampled, run with the Ω of SNP subsample `SUBSAMPLE` (1; Ω fixed
#' from SNPs, `_R/indel-design.md`, decision 3). Indel inputs:
#' `indel-inputs_<tag>.tar.gz` (folder `indel-inputs_<tag>/` with
#' `indels-<tag>-{nonhp,hp}.{genobaypass,details}` and
#' `indels-<tag>.poolsize`). Indel jobs are queued by
#' `03-baypass-beta-indel.sub`.
export DATA=${7:-snp}
if [[ "${DATA}" == "snp" ]]; then
    export INPUTS_TAR_FULL_PATH="${INPUTS_PARENT_DIR}/baypass-inputs_${MP_TAG}_3.tar.gz"
    export RUN_NAME="${MP_TAG}-sub${SUBSAMPLE}-${COV}-beta${ISING_BETA}-run${RUN_NUM}"
else
    export INPUTS_TAR_FULL_PATH="${INPUTS_PARENT_DIR}/indel-inputs_${MP_TAG}.tar.gz"
    export RUN_NAME="${MP_TAG}-${DATA}-${COV}-beta${ISING_BETA}-run${RUN_NUM}"
fi
export BP_INIT_TAR_FULL_PATH="${INPUTS_PARENT_DIR}/init/baypass-init-${MP_TAG}-sub${SUBSAMPLE}.tar.gz"
export OMEGA_FILE="tany-init-${MP_TAG}-sub${SUBSAMPLE}_mat_omega.out"


if ! awk -v b="${ISING_BETA}" 'BEGIN { exit !(b ~ /^[0-9.]+$/ && b >= 0 && b <= 1) }'; then
    echo "ISING_BETA outside allowable range: [0,1]" 1>&2
    safe_exit 1
fi
if (( RUN_NUM < 1 )) || (( RUN_NUM > 100 )); then
    echo "RUN_NUM must be >= 1 and <= 100." 1>&2
    safe_exit 2
fi
if (( SEED < 1 )) || (( SEED > 2147483647 )); then
    echo "SEED must be >= 1 and <= 2147483647" 1>&2
    safe_exit 3
fi
if [[ ! "${SUBSAMPLE}" =~ ^[1-3]$ ]]; then
    echo "SUBSAMPLE must be 1, 2, or 3." 1>&2
    safe_exit 4
fi
if [[ ! "${COV}" =~ ^(hm_logN_6|logN|logN_lag1|logN_adult6|logN_larval6|wtemp_1|wtemp_6|d13C_1|d13C_6|cohort|logN_snks|logN_lag1_snks)$ ]]; then
    echo "Unknown covariate: ${COV}" 1>&2
    safe_exit 5
fi
if [[ ! "${DATA}" =~ ^(snp|indel-nonhp|indel-hp)$ ]]; then
    echo "Unknown data: ${DATA}" 1>&2
    safe_exit 7
fi





#' ========================================================================
#' Inputs and output name
#' ========================================================================


require_files ${INPUTS_TAR_FULL_PATH} ${BP_INIT_TAR_FULL_PATH} ${E_FILE} ${P_FILE}


# The SNP `_3` tar holds a folder named without `_3`:
if [[ "${DATA}" == "snp" ]]; then
    export INPUTS_DIR=$(basename ${INPUTS_TAR_FULL_PATH%_3.tar.gz})
else
    export INPUTS_DIR=$(basename ${INPUTS_TAR_FULL_PATH%.tar.gz})
fi

export OUT_DIR="baypass-${RUN_NAME}"
export OUT_FILE_PREFIX="tany-${RUN_NAME}"


mkdir ${OUT_DIR}
cd ${OUT_DIR}


# All input files:
tar -xzf ${INPUTS_TAR_FULL_PATH} -C ./
check_exit_status "cp, extract inputs" $?

tar -xzf ${BP_INIT_TAR_FULL_PATH} -C ./ \
    && mv ./$(basename ${BP_INIT_TAR_FULL_PATH%.tar.gz})/${OMEGA_FILE} ./ \
    && rm -r $(basename ${BP_INIT_TAR_FULL_PATH%.tar.gz})
check_exit_status "cp, extract omega" $?




#' ========================================================================
#' Run baypass
#' ========================================================================


if [[ "${DATA}" == "snp" ]]; then
    export G_FILE=$(find ${INPUTS_DIR} -type f -name '*.genobaypass.sub'${SUBSAMPLE} ! -name '._*')
    export DET_FILE=$(find ${INPUTS_DIR} -type f -name '*.snpdet.sub'${SUBSAMPLE} ! -name '._*')
else
    export G_FILE=${INPUTS_DIR}/indels-${MP_TAG}-${DATA#indel-}.genobaypass
    export DET_FILE=${INPUTS_DIR}/indels-${MP_TAG}-${DATA#indel-}.details
fi
# `! -name '._*'`: skip macOS metadata files, which the first indel
# archive held (all 100 jobs failed on two pool-size files, 2026-12-10).
export S_FILE=$(find ${INPUTS_DIR} -type f -name '*.poolsize' ! -name '._*')
if [ "$(echo ${S_FILE} | wc -w)" -ne 1 ]; then
    echo "Expected one pool-size file, found: ${S_FILE}" 1>&2
    safe_exit 8
fi
require_files ${G_FILE} ${DET_FILE} ${S_FILE}
# (The inputs' own `tany-log_n.txt` is the same as `covariates/logN.txt`.)
cp ${E_FILE} ./

# Keep only the pools this covariate uses (no change if all are used):
baypass-drop-pools.sh ${P_FILE} ${G_FILE} ${S_FILE} ${OMEGA_FILE}
check_exit_status "drop pools" $?
N_POOLS=$(awk '{ print NF }' ${S_FILE})
if [ "$(awk '{ print NF }' ${COV}.txt)" -ne "${N_POOLS}" ]; then
    echo "Covariate has $(awk '{ print NF }' ${COV}.txt) values for ${N_POOLS} pools" 1>&2
    safe_exit 6
fi
echo "Pools used: ${N_POOLS}"


# Covariates are scaled (mean 0, SD 1) by default since BayPass 2.4
# (`-nocovscaling` turns this off), as the manual recommends (§2.3.3).
g_baypass -gfile ${G_FILE} \
    -poolsizefile ${S_FILE} \
    -efile ${COV}.txt \
    -omegafile ${OMEGA_FILE} \
    -auxmodel \
    -isingbeta ${ISING_BETA} \
    -nval ${NVAL} \
    -outprefix ${OUT_FILE_PREFIX} \
    -nthreads ${THREADS} \
    -seed ${SEED}
check_exit_status "baypass" $?






#' ========================================================================
#' Deal with outputs
#' ========================================================================


# Keep the SNP details (positions) of this subsample, or the indel
# details, for combining results:
mv ${DET_FILE} ./
check_exit_status "keep SNP or indel details" $?
# These aren't necessary to keep for downstream:
rm -r ${INPUTS_DIR} ${OMEGA_FILE}

# These are the largest output files by far (BayPass >= 3.0 splits the
# former `summary_yij_pij.out` into `summary_pij.out` and `summary_yij.out`):
gzip ${OUT_FILE_PREFIX}_summary_pij.out \
    && gzip ${OUT_FILE_PREFIX}_summary_yij.out \
    && gzip ${OUT_FILE_PREFIX}_summary_pi_xtx.out \
    && gzip ${OUT_FILE_PREFIX}_summary_betai.out
check_exit_status "baypass" $?

cd ..
tar -cf ${OUT_DIR}.tar ${OUT_DIR}

mv ${OUT_DIR}.tar ${PARENT_DIR_OUT}/
check_exit_status "move output to staging" $?

rm -r ${OUT_DIR}


safe_exit 0

