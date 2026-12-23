#!/bin/bash

#' Check a pipeline step after (or while) it runs, on the submit server.
#'
#' Usage (from anywhere): `_bash/check-step.sh <folder>/<step>`, e.g.,
#'   _bash/check-step.sh 01-variant-calling/02-bwa
#'
#' Reports:
#' 1. Jobs: finished with exit code 0, failed, still running or held, and
#'    expected jobs with no HTCondor log (not submitted).
#' 2. Run time: min, median, and max of finished jobs (by setting and
#'    covariate for `03-baypass-beta`), and the longest job (or longest so
#'    far), with a warning above WARN_H hours (CHTC's default limit is
#'    72 h).
#' 3. Expected outputs missing from staging.
#' 4. A step-specific summary (e.g., COI check, reads per species, SNPs
#'    kept by BayPass input filters, Ω consistency).
#'
#' For `03-select-time/03-baypass-beta`, set BETA_INFO to check another job
#' list, e.g. `BETA_INFO=baypass_beta_env_info.txt _bash/check-step.sh ...`;
#' likewise INPUTS_INFO for `00-baypass-inputs` and INIT_INFO for
#' `01-baypass-init` (21-pool set: `baypass_inputs_n21_info.txt`,
#' `baypass_init_n21_info.txt`). For `02-allele-freqs/06-snp-maxcov`, set
#' MAXCOV_POOLS to the pool list in `samples/` (default `time-pools.txt`;
#' the 21-pool extras: `n21-extra-pools.txt`). For
#' `02-allele-freqs/05-freebayes`, FB_TAG=n21 checks the 21-pool calls
#' (`dna/freebayes-n21/`, logs `n21-<chunk>.*`). For
#' `01-variant-calling/06-bam-index`, BAM_INDEX_POOLS sets the pool list
#' (default `indel-pools.txt`). For `03-select-time/03-baypass-beta-indel`,
#' INDEL_INFO sets the job list (21-pool set:
#' `baypass_beta_indel_n21_info.txt`).
#'
#' Ends with `RESULT: PASS` (exit 0) or `RESULT: <n> problem(s)` (exit 1).
#' Warnings don't count as problems. Uses GNU `date` (or python3) to read
#' HTCondor log timestamps.
#'

STEP_PATH=${1%/}
if [ -z "${STEP_PATH}" ]; then
    echo "Usage: $0 <folder>/<step>, e.g., $0 01-variant-calling/02-bwa" 1>&2
    exit 2
fi

# Staging folder (override with the STAGING environment variable):
S=${STAGING:-/staging/l/lnell}
WARN_H=54

BASH_DIR=$(cd "$(dirname "$0")" && pwd)
FOLDER=${STEP_PATH%%/*}
STEP=${STEP_PATH##*/}
LOG_DIR=${BASH_DIR}/${FOLDER}/logs/${STEP}
SAMPLES=${BASH_DIR}/samples
ST=${BASH_DIR}/03-select-time

PROBLEMS=0
problem () { echo "PROBLEM: $*"; PROBLEMS=$((PROBLEMS + 1)); }
warn () { echo "WARN: $*"; }

if [ ! -d "${LOG_DIR}" ]; then
    echo "No log folder ${LOG_DIR} (submit from inside ${FOLDER}/)" 1>&2
    exit 2
fi

pools () { cat ${SAMPLES}/all-pools.txt; }

# Seconds since epoch for an HTCondor log event line
# ("NNN (cluster.proc.sub) YYYY-MM-DD HH:MM:SS ...").
event_secs () {
    local ts=$(echo "$1" | awk '{print $3, $4}')
    date -d "${ts}" +%s 2> /dev/null \
        || python3 -c "import sys, datetime; print(int(datetime.datetime.strptime(sys.argv[1], '%Y-%m-%d %H:%M:%S').timestamp()))" "${ts}" 2> /dev/null
}



# =============================================================================
# Step definitions: job IDs (HTCondor log names), expected outputs, extras
# =============================================================================

JOB_IDS=()
FILES=()
extra () { :; }
# Group label for the run-time table (section 1-2); steps may redefine it.
rt_group () { echo "all"; }

case "${STEP_PATH}" in

    00-basecall/01-split-fast5)
        JOB_IDS=(split-fast5)
        FILES=(${S}/dna/ont/fast5_chunks/manifest.tsv)
        extra () {
            grep -h "fast5 files:\|archive MD5:" ${LOG_DIR}/split-fast5.out 2> /dev/null
            local m=$(grep -h "archive MD5:" ${LOG_DIR}/split-fast5.out 2> /dev/null)
            [ -n "${m}" ] && echo "${m}" | awk '{exit !($3 == $5)}' \
                || problem "archive MD5 missing or not as expected"
            local mf=${S}/dna/ont/fast5_chunks/manifest.tsv
            if [ -f ${mf} ]; then
                local n_chunk=$(cut -f 1 ${mf} | sort -u | wc -l | tr -d " ")
                local n_tar=$(ls ${S}/dna/ont/fast5_chunks/chunk_*.tar 2> /dev/null | wc -l | tr -d " ")
                echo "chunks in manifest: ${n_chunk}; chunk tars on staging: ${n_tar}"
                (( n_chunk == n_tar )) || problem "manifest and chunk tars disagree"
            fi
        } ;;

    00-basecall/02-dorado)
        for f in ${S}/dna/ont/fast5_chunks/chunk_*.tar; do
            [ -f "${f}" ] || continue
            c=$(basename ${f} .tar)
            JOB_IDS+=(${c})
            FILES+=(${S}/dna/ont/dorado/${c}.bam ${S}/dna/ont/dorado/${c}_summary.tsv)
        done
        extra () {
            local n=0 r
            for id in "${JOB_IDS[@]}"; do
                r=$(grep -h "Simplex reads basecalled" ${LOG_DIR}/${id}.out 2> /dev/null \
                    | grep -oE "[0-9]+$" | tail -n 1)
                n=$((n + ${r:-0}))
            done
            echo "reads basecalled (all chunks with logs): ${n}"
            grep -h "Samples/s" ${LOG_DIR}/*.out 2> /dev/null \
                | grep -oE "[0-9.]+e\+[0-9]+" \
                | awk '{s += $1; k++} END {if (k) printf "mean speed: %.3g samples/s over %d jobs\n", s / k, k}'
        } ;;

    00-basecall/03-combine)
        JOB_IDS=(combine)
        FILES=(${S}/dna/ont/basecalls_dorado-0.9.6_sup.fastq.gz
               ${S}/dna/ont/basecalls_dorado-0.9.6_sup--summary.tsv.gz)
        extra () {
            grep -h "chunks:\|all reads:\|FASTQ reads:" ${LOG_DIR}/combine.out 2> /dev/null \
                || problem "no totals in combine.out"
        } ;;

    00-references/01-mitogenome)
        JOB_IDS=(mitogenome)
        FILES=(${S}/Tgraci_mitogenome.tar)
        extra () {
            echo "collapsed layout (piece, contig start/end, output start/end, length, truncated):"
            awk '/^Collapsed layout/ {p = 1; next} p && /^(piece|genes|unique|unit)/ {print} p && !/^(piece|genes|unique|unit)/ {p = 0}' \
                ${LOG_DIR}/mitogenome.out 2> /dev/null
            grep -q "^unit" ${LOG_DIR}/mitogenome.out 2> /dev/null \
                && grep -qE "^unique_(left|right).*yes$" ${LOG_DIR}/mitogenome.out 2> /dev/null \
                && warn "a unique control-region side reached the contig's end (truncated)"
            echo "COI check (barcode, length, aligned bp, identity, mitogenome length):"
            grep -hE "^(barcode|M[NZ][0-9]+)" ${LOG_DIR}/mitogenome.out 2> /dev/null
            grep -h "COI CHECK" ${LOG_DIR}/mitogenome.{out,err} 2> /dev/null
            grep -q "COI CHECK PASSED" ${LOG_DIR}/mitogenome.out 2> /dev/null \
                || problem "COI check did not pass"
        } ;;

    00-references/02-hologenome)
        JOB_IDS=(hologenome)
        FILES=(${S}/hologenome.tar)
        extra () {
            grep -h "^Dropp" ${LOG_DIR}/hologenome.out 2> /dev/null
            echo "Groups (group, sequences, bp):"
            awk -F'\t' 'NF == 3 && $1 ~ /^(target|nt_|mt_|bc_)/' \
                ${LOG_DIR}/hologenome.out 2> /dev/null
            grep -h "HOLOGENOME CHECK\|MISSING" ${LOG_DIR}/hologenome.{out,err} 2> /dev/null
            grep -q "HOLOGENOME CHECK PASSED" ${LOG_DIR}/hologenome.out 2> /dev/null \
                || problem "combined-reference check did not pass"
        } ;;

    00-references/03-silva-db)
        JOB_IDS=(silva-db)
        FILES=(${S}/kraken2-db/silva-138.2.tar.gz) ;;

    00-references/04-ont-pi)
        JOB_IDS=(ont-pi)
        BC=$(grep "^export BASECALLS=" ${BASH_DIR}/00-references/04-ont-pi.sh | cut -d= -f2)
        FILES=(${S}/dna/ont/ont_variants_${BC}.windowed.pi.gz ${S}/dna/ont/ont_variants_${BC}.vcf.gz)
        extra () {
            local theta=$(grep -E "^[0-9.]+(e-?[0-9]+)?$" ${LOG_DIR}/ont-pi.out 2> /dev/null | tail -n 1)
            local prior=$(grep "^export THETA=" ${BASH_DIR}/02-allele-freqs/01-snape.sh | cut -d= -f2)
            if [ -z "${theta}" ]; then
                problem "no θ estimate found in ont-pi.out"
            else
                local rel=$(awk -v t=${theta} -v p=${prior} 'BEGIN {printf "%.1f", 100 * (t - p) / p}')
                echo "θ from nanopore reads: ${theta}; SNAPE prior in 01-snape.sh: ${prior} (${rel}% difference)"
                awk -v r=${rel} 'BEGIN {exit !(r > 10 || r < -10)}' \
                    && warn "θ differs from the SNAPE prior by more than 10%; consider updating THETA in 02-allele-freqs/01-snape.sh"
            fi
        } ;;

    01-variant-calling/01-fastp)
        JOB_IDS=($(pools))
        for p in ${JOB_IDS[@]}; do
            FILES+=(${S}/dna/trimmed/trimmed_${p}.tar ${S}/dna/trimmed/trimmed_${p}.tar.gz)
        done ;;

    01-variant-calling/02-bwa)
        JOB_IDS=($(pools))
        for p in ${JOB_IDS[@]}; do
            FILES+=(${S}/dna/bwa/${p}_bwa.bam ${S}/dna/bwa/${p}_bwa.tar.gz)
        done
        extra () {
            echo "Reads per group (MAPQ >= 20, primary), as shares of mapped reads:"
            printf "%-16s %12s %8s %8s %8s %8s %8s\n" pool mapped target nt_other \
                mt_Tgraci mt_other barcode
            for p in ${JOB_IDS[@]}; do
                [ -f ${LOG_DIR}/${p}.out ] || continue
                awk -v p=${p} '
                    /^group\tlength\tn_reads/ {on = 1; next}
                    on && /^(target|nt_|mt_|bc_)[^\t]*\t[0-9.e+]+\t[0-9]+$/ {
                        g = ($1 ~ /^nt_/) ? "nt" : ($1 == "mt_Tgraci") ? "mt" : ($1 ~ /^mt_/) ? "mto" : ($1 ~ /^bc_/) ? "bc" : "target"
                        n[g] += $3
                        tot += $3; next }
                    on {on = 0}
                    END { if (tot > 0) printf "%-16s %12d %8.4f %8.4f %8.4f %8.5f %8.5f\n", p, tot,
                          n["target"] / tot, n["nt"] / tot, n["mt"] / tot, n["mto"] / tot, n["bc"] / tot }
                ' ${LOG_DIR}/${p}.out
            done | sort -k3,3n
            echo "(target includes mitochondrial reads on CONTIG37 in" \
                "references/mito-like-nuclear.bed; 03-pool-qc removes them)"
        } ;;

    01-variant-calling/03-mpileup)
        JOB_IDS=($(pools))
        for p in ${JOB_IDS[@]}; do
            FILES+=(${S}/dna/mpileup/${p}_mpileup.txt.gz ${S}/dna/mpileup/${p}_mpileup.tar.gz)
        done
        extra () {
            # bamtools stats prints "Total reads:" after duplicate removal,
            # then after indel realignment, which shouldn't change it.
            echo "Reads after duplicate removal and after realignment; pileup size:"
            printf "%-16s %12s %12s %10s\n" pool nodups realigned pileup_MB
            local p n1 n2 mb rows="" small="" msgs=()
            for p in ${JOB_IDS[@]}; do
                [ -f ${LOG_DIR}/${p}.out ] || continue
                read n1 n2 <<< $(awk '/^Total reads:/ {printf "%s ", $3}' ${LOG_DIR}/${p}.out)
                mb=NA
                [ -f ${S}/dna/mpileup/${p}_mpileup.txt.gz ] \
                    && mb=$(( $(stat -c %s ${S}/dna/mpileup/${p}_mpileup.txt.gz 2> /dev/null || stat -f %z ${S}/dna/mpileup/${p}_mpileup.txt.gz) / 1000000 ))
                rows+=$(printf "%-16s %12s %12s %10s" ${p} ${n1:-NA} ${n2:-NA} ${mb})$'\n'
                if [ -z "${n2}" ]; then
                    msgs+=("${p}: read counts missing from ${p}.out")
                elif [ "${n1}" != "${n2}" ] || [ "${n2}" = 0 ]; then
                    msgs+=("${p}: reads changed in realignment or are zero")
                fi
                [ "${mb}" = 0 ] && small+=" ${p}"
            done
            printf "%s" "${rows}" | sort -k3,3n
            for m in "${msgs[@]}"; do problem "${m}"; done
            # Near-empty pools (e.g., KS-2-83) are expected; pool QC drops them.
            [ -n "${small}" ] && warn "pileups under 1 MB:${small}"
        } ;;

    01-variant-calling/04-bam-cov)
        JOB_IDS=($(pools))
        for p in ${JOB_IDS[@]}; do FILES+=(${S}/dna/bwa/${p}_bwa_cov.bed.gz); done ;;

    01-variant-calling/06-bam-index)
        JOB_IDS=($(cat ${SAMPLES}/${BAM_INDEX_POOLS:-indel-pools.txt}))
        for p in ${JOB_IDS[@]}; do FILES+=(${S}/dna/bwa/${p}_bwa.bam.bai); done
        extra () {
            # Each job checks its index by counting reads on CONTIG1:
            local p n
            for p in ${JOB_IDS[@]}; do
                n=$(grep -h "Reads on CONTIG1:" ${LOG_DIR}/${p}.out 2> /dev/null | grep -oE "[0-9]+$")
                [ -z "${n}" ] && problem "${p}: no read count in log"
                [ "${n}" == "0" ] && problem "${p}: no reads on CONTIG1 via the index"
            done
            echo "Index checks read for ${#JOB_IDS[@]} pools"
        } ;;

    01-variant-calling/05-kraken)
        JOB_IDS=(kraken)
        FILES=(${S}/dna/kraken/kraken.tar)
        extra () {
            local n_pools=$(pools | wc -l)
            local n_silva=$(grep -c "Checked step kraken2 SILVA" ${LOG_DIR}/kraken.out 2> /dev/null)
            local n_plus=$(grep -c "Checked step kraken2 (" ${LOG_DIR}/kraken.out 2> /dev/null)
            echo "Pools classified: SILVA ${n_silva:-0}, PlusPF ${n_plus:-0} (of ${n_pools})"
            grep -h "WARNING" ${LOG_DIR}/kraken.err 2> /dev/null
        } ;;

    02-allele-freqs/01-snape)
        JOB_IDS=($(pools))
        for p in ${JOB_IDS[@]}; do FILES+=(${S}/dna/snape/${p}_snape.tar); done
        extra () {
            local f=$(grep -l "Command failed for" ${LOG_DIR}/*.err 2> /dev/null)
            [ -n "${f}" ] && warn "contigs where SNAPE reported errors (see each pool's <contig>-*.err in its output tar):" \
                && grep -h "Command failed for" ${LOG_DIR}/*.err | sort | uniq -c
        } ;;

    02-allele-freqs/02-npstat)
        LOG_SUFFIX="_10kb"
        JOB_IDS=($(pools))
        for p in ${JOB_IDS[@]}; do FILES+=(${S}/dna/npstat/${p}_npstat_10kb.stat.gz); done
        extra () {
            # Return codes from `one_npstat.sh`: 1 = no covered sites (always
            # CONTIG34, not in the combined reference), 2 = npstat error
            # (a problem).
            local p f hdr n2 rows="" bad="" nohdr=""
            hdr=$(printf "sequence\twindow\tlength\tread_depth\tS\tWatterson\tPi\tTajima_D\tvar_S\tvar_Watterson")
            echo "Contigs with windows; contigs skipped (no covered sites, npstat error); windows with S > 0:"
            printf "%-16s %8s %6s %6s %8s %8s\n" pool contigs no_cov error windows S_gt_0
            for p in ${JOB_IDS[@]}; do
                f=${LOG_DIR}/${p}${LOG_SUFFIX}.err
                [ -f ${f} ] || continue
                n2=$(grep -c "Command failed for .* (return code 2)" ${f})
                (( n2 > 0 )) && bad+=" ${p}"
                local out=${S}/dna/npstat/${p}_npstat_10kb.stat.gz
                if [ -f ${out} ]; then
                    [ "$(gzip -dc ${out} | head -n 1)" = "${hdr}" ] || nohdr+=" ${p}"
                    rows+=$(printf "%-16s %8s %6s %6s %8s %8s" ${p} \
                        $(gzip -dc ${out} | awk 'NR > 1 {c[$1]} END {print length(c)}') \
                        $(grep -c "(return code 1)" ${f}) ${n2} \
                        $(gzip -dc ${out} | awk 'NR > 1 {n++; if ($5 > 0) s++}
                            END {print n + 0, s + 0}'))$'\n'
                fi
            done
            printf "%s" "${rows}" | sort -k2,2n
            [ -n "${bad}" ] && problem "npstat errors (see <contig>_npstat.out):${bad}"
            [ -n "${nohdr}" ] && problem "outputs without the expected header:${nohdr}"
            echo "(S = 0 in low-coverage pools reflects SNAPE's power, not diversity; pool QC drops them)"
        } ;;

    02-allele-freqs/03-pool-qc)
        JOB_IDS=(pool-qc)
        FILES=(${S}/dna/pool-qc/pool-qc.tar)
        extra () {
            grep -h "WARNING" ${LOG_DIR}/pool-qc.err 2> /dev/null
            echo "Read shares (target_rate excludes mitolike_rate), lowest target first:"
            tar -xOf ${S}/dna/pool-qc/pool-qc.tar pool-qc/pool-qc-files.tsv 2> /dev/null \
                | awk -F'\t' 'NR == 1 {for (i = 1; i <= NF; i++) c[$i] = i
                       printf "%-16s %9s %9s %9s\n", "pool", "map_rate", "target", "mitolike"; next}
                     {printf "%-16s %9.4f %9.4f %9.5f\n", $c["pool"], $c["map_rate"],
                         $c["target_rate"], $c["mitolike_rate"]}' \
                | { read -r h; echo "$h"; sort -k3,3g; }
        } ;;

    02-allele-freqs/03-pool-qc-extra)
        JOB_IDS=(pool-qc-extra)
        FILES=(${S}/dna/pool-qc/pool-qc-extra.tar)
        extra () {
            grep -h "WARNING" ${LOG_DIR}/pool-qc-extra.err 2> /dev/null
            local f=${S}/dna/pool-qc/pool-qc-extra.tar
            [ -f ${f} ] || return
            # One row per extra pool in each table:
            local n_list n_sync n_files
            n_list=$(wc -l < ${BASH_DIR}/samples/time-pools-extra.txt)
            n_sync=$(tar -xOf ${f} pool-qc-extra/pool-qc-sync_time.tsv | tail -n +2 | wc -l)
            n_files=$(tar -xOf ${f} pool-qc-extra/pool-qc-files.tsv | tail -n +2 | wc -l)
            echo "Extra pools: ${n_list}; rows in pool-qc-sync_time.tsv: ${n_sync}; in pool-qc-files.tsv: ${n_files}"
            (( n_sync != n_list || n_files != n_list )) && problem "rows don't match the extra-pool list"
            tar -xOf ${f} pool-qc-extra/pool-qc-sync_time.tsv | column -t
        } ;;

    02-allele-freqs/04-combine-syncs)
        JOB_IDS=(combine-syncs)
        for k in snape count; do
            for t in time space all; do FILES+=(${S}/dna/snape/${k}_masked_${t}.tar); done
        done
        extra () {
            echo "Sites written (in order: snape time, space, all; count time, space, all):"
            grep -h "^wrote" ${LOG_DIR}/combine-syncs.out 2> /dev/null
        } ;;

    02-allele-freqs/04-combine-syncs-time21)
        JOB_IDS=(combine-syncs)
        for k in snape count; do FILES+=(${S}/dna/snape/${k}_masked_time21.tar); done
        extra () {
            echo "Sites written (snape, count):"
            grep -h "^wrote" ${LOG_DIR}/combine-syncs.out 2> /dev/null
            local n=$(tar -xOf ${S}/dna/snape/count_masked_time21.tar count_masked_time21/count_masked_time21.names.gz 2> /dev/null | gunzip -c | wc -l)
            echo "Pools in count_masked_time21: ${n}"
            (( n != 21 )) && problem "count_masked_time21 has ${n} pools, not 21"
        } ;;

    03-select-time/00-baypass-inputs)
        TAGS=($(cut -d, -f1 ${ST}/${INPUTS_INFO:-baypass_inputs_info.txt}))
        for t in ${TAGS[@]}; do
            JOB_IDS+=(baypass-inputs_${t})
            FILES+=(${S}/dna/baypass/baypass-inputs_${t}.tar.gz ${S}/dna/baypass/baypass-inputs_${t}_3.tar.gz)
        done
        extra () {
            local prev=""
            for t in ${TAGS[@]}; do
                local f=${LOG_DIR}/baypass-inputs_${t}.out
                local kept=$(grep -h "^SNPs kept:" ${f} 2> /dev/null | head -n 1 | awk '{print $3}')
                echo "${t}: $(grep -h "^SNPs read:" ${f} 2> /dev/null | head -n 1); SNPs kept: ${kept:-NA}"
                if [ -z "${kept}" ] || (( kept == 0 )); then
                    problem "${t}: no SNPs kept"
                elif [ -n "${prev}" ] && (( kept > prev )); then
                    warn "${t} keeps more SNPs than the looser setting before it"
                fi
                prev=${kept}
            done
        } ;;

    03-select-time/01-baypass-init)
        while IFS=, read -r t k; do
            JOB_IDS+=(${t}-sub${k})
            FILES+=(${S}/dna/baypass/init/baypass-init-${t}-sub${k}.tar.gz)
        done < ${ST}/${INIT_INFO:-baypass_init_info.txt} ;;

    03-select-time/02-check-omegas)
        # OMEGA_TAGS: one tag checked on its own (e.g. mp075n21), as
        # submitted with `Tags=`:
        JOB_IDS=(check-omegas${OMEGA_TAGS})
        if [ -n "${OMEGA_TAGS}" ]; then
            FILES=(${S}/dna/baypass/init/omega-check-${OMEGA_TAGS}.tsv)
        else
            FILES=(${S}/dna/baypass/init/omega-check.tsv)
        fi
        extra () {
            grep -hE "^ *mp[0-9a-z]+ +sub[0-9]|OMEGA CHECK" ${LOG_DIR}/check-omegas${OMEGA_TAGS}.out 2> /dev/null
        } ;;

    03-select-time/03-baypass-beta)
        while IFS=, read -r b r seed t k cv; do
            JOB_IDS+=(${t}-sub${k}-${cv}-beta${b}-run${r})
            FILES+=(${S}/dna/baypass/beta/baypass-${t}-sub${k}-${cv}-beta${b}-run${r}.tar)
        done < ${ST}/${BETA_INFO:-baypass_beta_info.txt}
        # Run times by setting and covariate (job IDs <tag>-sub<k>-<cov>-...):
        rt_group () { echo "$1" | awk -F- '{print $1 "-" $3}'; } ;;

    03-select-time/03-baypass-beta-indel)
        while IFS=, read -r b r seed t k cv d; do
            JOB_IDS+=(${t}-${d}-${cv}-beta${b}-run${r})
            FILES+=(${S}/dna/baypass/beta/baypass-${t}-${d}-${cv}-beta${b}-run${r}.tar)
        done < ${ST}/${INDEL_INFO:-baypass_beta_indel_info.txt}
        rt_group () { echo "$1" | awk -F- '{print $2 "-" $3 "-" $4}'; } ;;

    03-select-time/04-baypass-pod)
        while IFS=, read -r r seed t cv cf; do
            JOB_IDS+=(${t}-${cv}-run${r})
            FILES+=(${S}/dna/baypass/pod/baypass-pod-${t}-${cv}-run${r}.tar)
        done < ${ST}/baypass_pod_info.txt ;;

    03-select-time/05-baypass-pod-test)
        while IFS=, read -r t v seed; do
            JOB_IDS+=(${t}-${v})
            FILES+=(${S}/dna/baypass/pod/baypass-podtest-${t}-${v}.tar)
        done < ${ST}/baypass_pod_test_info.txt ;;

    03-select-time/06-baypass-pod-spike)
        while IFS=, read -r r seed; do
            JOB_IDS+=(run${r})
            FILES+=(${S}/dna/baypass/pod/baypass-podspike-run${r}.tar)
        done < ${ST}/baypass_pod_spike_info.txt ;;

    05-trajectory/01-stage1)
        T5=${BASH_DIR}/05-trajectory
        while IFS=, read -r t f x r p; do
            JOB_IDS+=(${t}${f}-x${x}-r${r}-p${p})
            FILES+=(${S}/dna/tsim/stage1/tsim-s1-${t}${f}-x${x}-r${r}-p${p}.rds)
        done < ${T5}/tsim_stage1_info.txt
        rt_group () { echo "$1" | awk -F- '{print $1 "-" $2}'; }
        extra () {
            # Each job prints minutes, divergences, and the largest R-hat
            # (over all parameters) of its stage-1 fit:
            echo "Stage-1 fits: divergences and max R-hat (problems: any divergence or R-hat > 1.05):"
            local id line n_bad=0
            for id in ${JOB_IDS[@]}; do
                line=$(grep -h "^stage 1 done" ${LOG_DIR}/${id}.out 2> /dev/null)
                [ -z "${line}" ] && continue
                echo "  ${id}: ${line#stage 1 done: }"
                echo "${line}" | awk '{for (i = 1; i <= NF; i++) {
                        if ($i == "divergences,") d = $(i - 1);
                        if ($i == "R-hat") r = $(i + 1)}}
                     END {exit !(d > 0 || r > 1.05)}' && n_bad=$((n_bad + 1))
            done
            (( n_bad > 0 )) && problem "${n_bad} stage-1 fits with divergences or R-hat > 1.05"
        } ;;

    05-trajectory/02-stage2)
        T5=${BASH_DIR}/05-trajectory
        while IFS=, read -r t f x r p set st n c; do
            JOB_IDS+=(${t}${f}-x${x}-r${r}-p${p}-${set}-c${c})
            FILES+=(${S}/dna/tsim/stage2/tsim-s2-${t}${f}-x${x}-r${r}-p${p}-${set}-c${c}.rds)
        done < ${T5}/tsim_stage2_info.txt
        rt_group () { echo "$1" | awk -F- '{print $5}'; }
        extra () {
            # Seconds per fit, from each job's last line:
            grep -h "^stage 2 done" ${LOG_DIR}/*.out 2> /dev/null \
                | awk '{gsub(/\(/, "", $0); for (i = 1; i <= NF; i++) if ($i == "per") {s += $(i - 2); n++}}
                       END {if (n) printf "Seconds per stage-2 fit: mean %.2f over %d jobs\n", s / n, n}'
            # Divergences and R-hat per SNP are in the outputs; summarized
            # locally by `_R/timeseries-sim-summary.R`.
        } ;;

    02-allele-freqs/05-freebayes)
        while IFS=, read -r ch ctg st en; do
            JOB_IDS+=(${FB_TAG:+${FB_TAG}-}${ch})
            FILES+=(${S}/dna/freebayes${FB_TAG:+-${FB_TAG}}/indels_${ch}.vcf.gz ${S}/dna/freebayes${FB_TAG:+-${FB_TAG}}/indels_${ch}.vcf.gz.csi)
        done < ${BASH_DIR}/02-allele-freqs/freebayes_regions.txt
        extra () {
            # Indel records per chunk (from each job's log), total:
            local n tot=0 none=""
            for ch in ${JOB_IDS[@]}; do
                n=$(grep -h "Indel records after splitting:" ${LOG_DIR}/${ch}.out 2> /dev/null | grep -oE "[0-9]+$")
                [ -z "${n}" ] && continue
                tot=$((tot + n))
                (( n == 0 )) && none+=" ${ch}"
            done
            echo "Indel records over all chunks with logs: ${tot}"
            [ -n "${none}" ] && warn "chunks with no indels:${none}"
        } ;;

    02-allele-freqs/06-snp-maxcov)
        while read -r p; do
            JOB_IDS+=(${p})
            FILES+=(${S}/dna/snape/maxcov/${p}_maxcov.tsv ${S}/dna/snape/maxcov/${p}_covhist.tsv)
        done < ${SAMPLES}/${MAXCOV_POOLS:-time-pools.txt}
        extra () {
            # Contigs with unmasked sites per pool (from each job's log):
            grep -h "Contigs with unmasked sites" ${LOG_DIR}/*.out 2> /dev/null \
                | sort | uniq -c
        } ;;

    04-diversity/01-abc-sims)
        # Batches rerun in parts (`abc_split.txt`; joined by
        # `04-diversity/abc-combine-split.sh`): the parts' jobs replace the
        # batch's held one; the expected output is still the batch's.
        SPLIT=${BASH_DIR}/04-diversity/abc_split.txt
        while IFS=, read -r v m b s0 n; do
            parts=()
            [ -f ${SPLIT} ] && [ "${m}" != "observed" ] \
                && parts=($(grep "^${v},${m},${b}s[0-9]*," ${SPLIT} | cut -d, -f3))
            if (( ${#parts[@]} > 0 )); then
                for p in "${parts[@]}"; do JOB_IDS+=(${v}-${m}-b${p}); done
            else
                JOB_IDS+=(${v}-${m}-b${b})
            fi
            if [ "${m}" == "observed" ]; then
                FILES+=(${S}/dna/abc/abc-observed-stats.tsv)
            else
                FILES+=(${S}/dna/abc/sims/abc-${v}-${m}-b${b}.tsv.gz)
            fi
        done < ${BASH_DIR}/04-diversity/abc_info.txt
        extra () {
            # Rows per output (header + one per simulation) and time per
            # simulation (column t_all), by model:
            local n_bad=0
            while IFS=, read -r v m b s0 n; do
                f=${S}/dna/abc/sims/abc-${v}-${m}-b${b}.tsv.gz
                [ "${m}" == "observed" ] || [ ! -f "${f}" ] && continue
                rows=$(gzip -dc "${f}" | wc -l)
                if (( rows != n + 1 )); then
                    n_bad=$((n_bad + 1))
                    (( n_bad <= 10 )) && echo "  ${f}: ${rows} rows (expected $((n + 1)))"
                fi
            done < ${BASH_DIR}/04-diversity/abc_info.txt
            (( n_bad > 0 )) && problem "${n_bad} outputs with the wrong number of rows"
            for m in M1 M2 M3 M4 M5; do
                ls ${S}/dna/abc/sims/abc-*-${m}-b*.tsv.gz > /dev/null 2>&1 || continue
                gzip -dc ${S}/dna/abc/sims/abc-*-${m}-b*.tsv.gz | awk -F'\t' -v m=${m} '
                    $1 == "model" { for (i = 1; i <= NF; i++) if ($i == "t_all") c = i; next }
                    { n++; s += $c; if ($c > mx) mx = $c }
                    END { if (n) printf "%s: %d simulations, mean %.0f s, max %.0f s each\n", m, n, s / n, mx }'
            done
            # Batches in progress or stopped partway (rows kept on
            # staging until the batch finishes; `01-abc-sims.sh`):
            local pd=${S}/dna/abc/sims/partial
            if ls ${pd}/*.tsv > /dev/null 2>&1; then
                echo "Partial batches on staging: $(ls ${pd}/*.tsv | wc -l)" \
                    "($(cat ${pd}/*.tsv | grep -vc '^model') finished simulations)"
            fi
            local obs=${S}/dna/abc/abc-observed-stats.tsv
            [ -f "${obs}" ] && echo "Observed statistics: $(($(wc -l < ${obs}) - 1)) (expected 258)"
        } ;;

    *)
        echo "Unknown step ${STEP_PATH}" 1>&2
        exit 2 ;;
esac



# =============================================================================
# 1-2. Job status and run time
# =============================================================================

echo "== ${STEP_PATH}: ${#JOB_IDS[@]} expected jobs"

n_ok=0; n_fail=0; n_run=0; n_missing=0
RT_LIST=""
max_h=0; max_id=""
now=$(date +%s)
for id in "${JOB_IDS[@]}"; do
    f=${LOG_DIR}/${id}${LOG_SUFFIX}.log
    if [ ! -f "${f}" ]; then
        n_missing=$((n_missing + 1)); missing_ids+=" ${id}"; continue
    fi
    start=$(grep -E "^001 " "${f}" | tail -n 1)
    end=$(grep -E "^005 " "${f}" | tail -n 1)
    rv=$(grep -oE "return value [0-9]+" "${f}" | tail -n 1 | awk '{print $3}')
    if [ -n "${end}" ] && [ "${rv}" == "0" ]; then
        n_ok=$((n_ok + 1))
    elif [ -n "${end}" ]; then
        n_fail=$((n_fail + 1)); fail_ids+=" ${id}(${rv:-abnormal})"
    else
        n_run=$((n_run + 1)); run_ids+=" ${id}"
    fi
    if [ -n "${start}" ]; then
        t0=$(event_secs "${start}")
        t1=${now}; [ -n "${end}" ] && t1=$(event_secs "${end}")
        if [ -n "${t0}" ] && [ -n "${t1}" ]; then
            h=$(awk -v a=${t0} -v b=${t1} 'BEGIN {printf "%.1f", (b - a) / 3600}')
            [ -n "${end}" ] && RT_LIST+="$(rt_group ${id}) ${h}"$'\n'
            if awk -v h=${h} -v m=${max_h} 'BEGIN {exit !(h > m)}'; then
                max_h=${h}; max_id=${id}
            fi
        fi
    fi
done

echo "Finished OK: ${n_ok}; failed: ${n_fail}; running or held: ${n_run}; no log: ${n_missing}"
(( n_fail > 0 )) && problem "failed jobs:${fail_ids}"
(( n_missing > 0 )) && problem "jobs with no log (not submitted?):${missing_ids}"
(( n_run > 0 )) && echo "Running or held:${run_ids}"
if [ -n "${RT_LIST}" ]; then
    # Finished jobs only, from the last execute (001) to terminate (005)
    # event, so time in the queue isn't counted.
    echo "Run time of finished jobs (h):"
    printf '%s' "${RT_LIST}" | sort -k1,1 -k2,2n | awk '
        $1 != g { if (g != "") out(); g = $1; n = 0 }
        { x[++n] = $2 }
        END { out() }
        function out() {
            med = (n % 2) ? x[(n + 1) / 2] : (x[n / 2] + x[n / 2 + 1]) / 2
            printf "  %-24s n %3d  min %5.1f  median %5.1f  max %5.1f\n", g, n, x[1], med, x[n]
        }'
fi
if [ -n "${max_id}" ]; then
    echo "Longest run time: ${max_h} h (${max_id})"
    awk -v h=${max_h} -v w=${WARN_H} 'BEGIN {exit !(h > w)}' \
        && warn "a job has run > ${WARN_H} h (CHTC's default limit is 72 h)"
fi



# =============================================================================
# 3. Expected outputs on staging
# =============================================================================

n_files_missing=0
for f in "${FILES[@]}"; do
    if [ ! -f "${f}" ]; then
        n_files_missing=$((n_files_missing + 1))
        (( n_files_missing <= 10 )) && echo "  missing: ${f}"
    fi
done
echo "Outputs on staging: $(( ${#FILES[@]} - n_files_missing )) of ${#FILES[@]}"
if (( n_files_missing > 0 )); then
    if (( n_run > 0 )); then
        warn "${n_files_missing} outputs missing (jobs still running)"
    else
        problem "${n_files_missing} outputs missing"
    fi
fi



# =============================================================================
# 4. Step-specific summary
# =============================================================================

extra

if (( PROBLEMS == 0 )); then
    echo "RESULT: PASS"
    exit 0
else
    echo "RESULT: ${PROBLEMS} problem(s)"
    exit 1
fi
