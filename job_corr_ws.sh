#!/bin/bash

set -euo pipefail
export LC_ALL=C

usage() {
    echo "Usage: $0 <asymmetric|symmetric> <pc|workstation>"
    echo "Optional environment overrides: L RHO ENS TS TF SKIP NCORES BASE_SEED ABSORB_CHECK"
}

if (( $# != 2 )); then
    usage >&2
    exit 2
fi

DYNAMICS=$1
PROFILE=$2

case "$DYNAMICS" in
    asymmetric|symmetric) ;;
    *)
        echo "Invalid dynamics '$DYNAMICS'; use asymmetric or symmetric." >&2
        exit 2
        ;;
esac

case "$PROFILE" in
    pc) DEFAULT_WORKERS=4 ;;
    workstation) DEFAULT_WORKERS=32 ;;
    *)
        echo "Invalid profile '$PROFILE'; use pc or workstation." >&2
        exit 2
        ;;
esac

L=${L:-10000}
RHO=${RHO:-0.533}
ENS=${ENS:-20000}
TS=${TS:-100000000}
TF=${TF:-150000000}
SKIP=${SKIP:-10}
NCORES=${NCORES:-$DEFAULT_WORKERS}
BASE_SEED=${BASE_SEED:-1234667875}
ABSORB_CHECK=${ABSORB_CHECK:-1000}
SRC="pfss_asym_corr_univ.c"

for cmd in gcc awk xargs seq find date hostname mkdir; do
    command -v "$cmd" >/dev/null 2>&1 || {
        echo "Missing required command: $cmd" >&2
        exit 1
    }
done

if (( ENS < 1 || L < 2 || TS < 0 || TF <= TS || SKIP < 1 ||
      NCORES < 1 || ABSORB_CHECK < 1 )); then
    echo "Invalid numeric parameters." >&2
    exit 2
fi

if ! awk -v rho="$RHO" 'BEGIN { exit !(rho > 0 && rho <= 1) }'; then
    echo "RHO must be greater than 0 and no greater than 1." >&2
    exit 2
fi

if [[ ! -f "$SRC" || ! -f "mt19937ar.c" ]]; then
    echo "Run this script from the directory containing $SRC and mt19937ar.c." >&2
    exit 1
fi

WORKERS=$NCORES
if (( WORKERS > ENS )); then
    WORKERS=$ENS
fi

START_EPOCH=$(date +%s)
START_TEXT=$(date '+%Y-%m-%dT%H:%M:%S%z')
HOST=$(hostname)
RHO_TAG=$(printf "%.6f" "$RHO")
RUN_ID=$(date +%Y%m%d_%H%M%S)
TAG="L${L}_rho${RHO_TAG}_ens${ENS}_${RUN_ID}"
RUN_DIR="$PWD/run_corr_${DYNAMICS}_${TAG}"
CHUNK_DIR="$RUN_DIR/chunks"
LOG_DIR="$RUN_DIR/logs"
EXE="$RUN_DIR/pfss_corr_univ"
FINAL_FILE="$PWD/FINAL_pfss_${DYNAMICS}_corr_${TAG}.dat"
BODY="$RUN_DIR/merged_body.tmp"
STATS="$RUN_DIR/merged_stats.tmp"
FILE_LIST="$RUN_DIR/chunk_files.list"

if [[ -e "$RUN_DIR" || -e "$FINAL_FILE" ]]; then
    echo "Run output already exists; refusing to reuse it: $RUN_DIR" >&2
    exit 1
fi

mkdir "$RUN_DIR"
mkdir "$CHUNK_DIR" "$LOG_DIR"

echo "============================================================"
echo "PFSS $DYNAMICS correlation run"
echo "Profile               : $PROFILE"
echo "Started               : $START_TEXT"
echo "Host                  : $HOST"
echo "Working directory     : $PWD"
echo "L                     : $L"
echo "rho                   : $RHO"
echo "ensembles attempted   : $ENS"
echo "parallel workers      : $WORKERS"
echo "ts / tf               : $TS / $TF"
echo "measurement sweeps    : $((TF - TS))"
echo "measurement skip      : $SKIP"
echo "absorption check      : every $ABSORB_CHECK sweeps"
echo "base seed             : $BASE_SEED"
echo "source                : $SRC"
echo "run directory         : $RUN_DIR"
echo "final file            : $FINAL_FILE"
echo "============================================================"

echo "Compiling..."
gcc -O3 -std=c99 -Wall -Wextra "$SRC" -lm -o "$EXE"
echo "Compilation successful."

export DYNAMICS L RHO TS TF SKIP ABSORB_CHECK BASE_SEED EXE CHUNK_DIR LOG_DIR

echo "Launching $ENS independent realizations with at most $WORKERS running..."

if ! seq 0 $((ENS - 1)) | \
    xargs -n1 -P "$WORKERS" bash -c '
        set -euo pipefail

        e="$1"
        seed=$((BASE_SEED + 100000 * e))
        printf -v chunk "%s/chunk_%06d.dat" "$CHUNK_DIR" "$e"
        printf -v log "%s/ensemble_%06d.log" "$LOG_DIR" "$e"

        {
            echo "Starting ensemble=$e seed=$seed host=$(hostname) time=$(date +%Y-%m-%dT%H:%M:%S%z)"
            "$EXE" "$DYNAMICS" "$RHO" "$L" "$TS" "$TF" "$SKIP" \
                "$ABSORB_CHECK" "$seed" "$e" "$chunk"
            echo "Finished ensemble=$e time=$(date +%Y-%m-%dT%H:%M:%S%z)"
        } > "$log" 2>&1
    ' _; then
    echo "ERROR: at least one ensemble process failed. Check $LOG_DIR." >&2
    exit 1
fi

find "$CHUNK_DIR" -type f -name 'chunk_*.dat' -print > "$FILE_LIST"

if ! awk \
    -v L="$L" \
    -v requested_ens="$ENS" \
    -v expected_dynamics="$DYNAMICS" \
    -v expected_rho="$RHO" \
    -v expected_ts="$TS" \
    -v expected_tf="$TF" \
    -v expected_skip="$SKIP" \
    -v expected_absorb_check="$ABSORB_CHECK" \
    -v list_file="$FILE_LIST" \
    -v stats="$STATS" '
function abs(x) { return x < 0 ? -x : x }

function consume(line,    fields, n, kv, i, k) {
    if (line ~ /^# META /) {
        delete meta
        n = split(line, fields, " ")
        for (i = 3; i <= n; i++) {
            split(fields[i], kv, "=")
            meta[kv[1]] = substr(fields[i], index(fields[i], "=") + 1)
        }

        current_meta++
        current_accepted = meta["accepted"] + 0
        current_rows = 0

        if (meta["dynamics"] != expected_dynamics ||
            (meta["L"] + 0) != L ||
            (meta["ts"] + 0) != expected_ts ||
            (meta["tf"] + 0) != expected_tf ||
            (meta["skip"] + 0) != expected_skip ||
            (meta["absorb_check"] + 0) != expected_absorb_check ||
            abs((meta["rho_input"] + 0) - expected_rho) > 1e-12) {
            bad = 1
        }

        if (file_number == 0) {
            rho_actual = meta["rho_actual"] + 0
        } else if (abs((meta["rho_actual"] + 0) - rho_actual) > 1e-12) {
            bad = 1
        }

        if (current_accepted) {
            accepted_ens++
            total_meas += meta["meas_count"] + 0
            total_active += meta["active_sum"] + 0
            total_u += meta["u_sum"] + 0
        }
        return
    }

    if (line ~ /^#/ || line == "")
        return

    if (!current_accepted)
        return

    n = split(line, fields, " ")
    if (n != 7) {
        bad = 1
        return
    }

    k = fields[1] + 0
    if (k < 0 || k >= L) {
        bad = 1
        return
    }

    current_rows++
    s0[k] += fields[2]
    s1[k] += fields[3]
    s2[k] += fields[4]
    s3[k] += fields[5]
    s4[k] += fields[6]
    s5[k] += fields[7]
}

BEGIN {
    while ((getline path < list_file) > 0) {
        current_meta = 0
        current_accepted = 0
        current_rows = 0

        while ((getline line < path) > 0)
            consume(line)

        close(path)

        if (current_meta != 1)
            bad = 1
        if (current_accepted && current_rows != L)
            bad = 1
        if (!current_accepted && current_rows != 0)
            bad = 1

        file_number++
    }
    close(list_file)

    if (bad) {
        print "Merge error: invalid, inconsistent, or incomplete chunk data." > "/dev/stderr"
        exit 1
    }
    if (file_number != requested_ens) {
        print "Merge error: expected " requested_ens \
              " chunk files but found " file_number "." > "/dev/stderr"
        exit 1
    }
    if (accepted_ens == 0 || total_meas == 0) {
        print "Merge error: no surviving ensembles with measurements." > "/dev/stderr"
        exit 1
    }

    aden = total_active / (L * total_meas)
    uden = total_u / (L * total_meas)

    print "# attempted_ensembles=" requested_ens > stats
    print "# surviving_ensembles=" accepted_ens >> stats
    print "# rejected_ensembles=" requested_ens - accepted_ens >> stats
    print "# total_measurement_samples=" total_meas >> stats
    printf "# rho_actual=%.10f\n", rho_actual >> stats
    printf "# activity_density=%.17e\n", aden >> stats
    printf "# mean_hopping_rate=%.17e\n", uden >> stats

    for (k = 0; k < L; k++) {
        prod0 = s0[k] / total_meas
        prod1 = s1[k] / total_meas
        prod2 = s2[k] / total_meas
        prod3 = s3[k] / total_meas
        prod4 = s4[k] / total_meas
        prod5 = s5[k] / total_meas

        printf "%d %.12e %.12e %.12e %.12e %.12e %.12e\n",
               k, prod0 - rho_actual * rho_actual,
               prod1 - rho_actual * aden,
               prod2 - rho_actual * uden,
               prod3 - aden * aden,
               prod4 - uden * uden,
               prod5 - aden * uden
    }
}
' > "$BODY"; then
    echo "ERROR: merge failed. Chunks retained in $CHUNK_DIR." >&2
    exit 1
fi

END_EPOCH=$(date +%s)
END_TEXT=$(date '+%Y-%m-%dT%H:%M:%S%z')
ELAPSED=$((END_EPOCH - START_EPOCH))
printf -v ELAPSED_HMS '%02d:%02d:%02d' \
    $((ELAPSED / 3600)) \
    $(((ELAPSED % 3600) / 60)) \
    $((ELAPSED % 60))

{
    echo "# PFSS $DYNAMICS correlation functions"
    echo "# Parallel ensemble average"
    echo "# Averaging: final-time survival conditioning"
    echo "# columns: k ddcorr dacorr ducorr aacorr uucorr aucorr"
    echo "#"
    echo "# dynamics=$DYNAMICS"
    echo "# profile=$PROFILE"
    echo "# L=$L"
    echo "# rho_input=$RHO"
    echo "# ensembles_requested=$ENS"
    echo "# parallel_workers=$WORKERS"
    echo "# ts=$TS"
    echo "# tf=$TF"
    echo "# measurement_sweeps=$((TF - TS))"
    echo "# skip=$SKIP"
    echo "# absorption_check_sweeps=$ABSORB_CHECK"
    echo "# base_seed=$BASE_SEED"
    echo "# source=$SRC"
    echo "# host=$HOST"
    echo "# started=$START_TEXT"
    echo "# finished=$END_TEXT"
    echo "# total_execution_time=$ELAPSED_HMS"
    echo "# total_execution_time_seconds=$ELAPSED"
    echo "#"
    cat "$STATS"
    echo "#"
    echo "# NOTE: an ensemble contributes only if it remains active at tf."
    echo "#       Its complete measurement history is included."
    echo "#       Permanently absorbed ensembles stop early and are discarded."
    echo "#"
    cat "$BODY"
} > "$FINAL_FILE"

echo "============================================================"
echo "Finished."
grep '^# attempted_ensembles=\|^# surviving_ensembles=\|^# rejected_ensembles=' "$FINAL_FILE"
echo "Total execution time: $ELAPSED_HMS"
echo "Final merged file: $FINAL_FILE"
echo "Per-ensemble logs: $LOG_DIR"
echo "============================================================"
