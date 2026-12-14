#!/bin/bash

#SBATCH --job-name=pfss_singleL
#SBATCH --partition=mediumq
#SBATCH --nodes=3
#SBATCH --ntasks=120
#SBATCH --time=2-23:00:00
#SBATCH --output=pfss_singleL_%j.out
#SBATCH --error=pfss_singleL_%j.err

if [ -z "$SLURM_JOB_ID" ]; then
    echo "Error: submit using sbatch, not directly."
    echo "Use: sbatch $0"
    exit 1
fi

echo "===================================================="
echo "PFSS single-L fixed ensemble run"
echo "Started at: $(date)"
echo "Job ID: $SLURM_JOB_ID"
echo "Allocated tasks: $SLURM_NTASKS"
echo "Working directory: $(pwd)"
echo "===================================================="

# ============================================================
# USER SETTINGS
# Change these for each run
# ============================================================

SRC="pfss_asym_auf.c"
EXE="pfss_asym_auf"

L=5000
TOTAL_ENS_PER_RHO=1000

RHO_LIST="0.510 0.512 0.514 0.516 0.518 0.520 0.522 0.524 0.526 0.528"

TS=10000000
MEAS=5000000
BASE_SEED=1234667875

FINAL_FILE="activity_u_asym_L${L}_ens${TOTAL_ENS_PER_RHO}.dat"

# ============================================================
# COMPILE
# ============================================================

if [ ! -f "$SRC" ]; then
    echo "Error: $SRC not found."
    exit 1
fi

if [ ! -f "mt19937ar.c" ]; then
    echo "Error: mt19937ar.c not found."
    exit 1
fi

echo "Compiling $SRC ..."
gcc -O3 -march=native "$SRC" -lm -o "$EXE"

if [ $? -ne 0 ]; then
    echo "Compilation failed."
    exit 1
fi

echo "Compilation successful."

# ============================================================
# AUTOMATIC SPLITTING
# ============================================================

NRHO=$(echo "$RHO_LIST" | wc -w)

if [ "$NRHO" -lt 1 ]; then
    echo "Error: RHO_LIST is empty."
    exit 1
fi

if [ "$NRHO" -gt 10 ]; then
    echo "Error: Please keep number of rho values <= 10."
    exit 1
fi

RUNS_PER_RHO=$((SLURM_NTASKS / NRHO))

if [ "$RUNS_PER_RHO" -lt 1 ]; then
    echo "Error: Not enough SLURM tasks for number of rho values."
    exit 1
fi

if [ "$RUNS_PER_RHO" -gt "$TOTAL_ENS_PER_RHO" ]; then
    RUNS_PER_RHO=$TOTAL_ENS_PER_RHO
fi

NRUNS=$((NRHO * RUNS_PER_RHO))

echo "Number of rho values       = $NRHO"
echo "Runs per rho               = $RUNS_PER_RHO"
echo "Total simulations launched = $NRUNS"
echo "Total ensemble per rho     = $TOTAL_ENS_PER_RHO"
echo "Final merged file          = $FINAL_FILE"

# ============================================================
# FILE SETUP
# ============================================================

CONFIG_FILE="config_L${L}_ens${TOTAL_ENS_PER_RHO}_${SLURM_JOB_ID}.dat"
SUMMARY_FILE="summary_L${L}_ens${TOTAL_ENS_PER_RHO}_${SLURM_JOB_ID}.dat"
MERGE_LIST="merge_list_L${L}_ens${TOTAL_ENS_PER_RHO}_${SLURM_JOB_ID}.txt"

rm -f "$CONFIG_FILE" "$SUMMARY_FILE" "$FINAL_FILE" "$MERGE_LIST"
rm -f raw_activity_u_L${L}_rho*_ens*_batch*_seed*.dat
rm -f pfss_sym_auf_rho*_L${L}_ens*_seed*.dat
rm -f log_L${L}_ens${TOTAL_ENS_PER_RHO}_*.log
rm -f tmp_activity_u_L${L}_ens${TOTAL_ENS_PER_RHO}_*.dat

echo "# index L rho batch ens ts meas seed" > "$CONFIG_FILE"
echo "# index L rho batch ens seed status logfile" > "$SUMMARY_FILE"

INDEX=0

for RHO in $RHO_LIST
do
    BASE_ENS_PER_RUN=$((TOTAL_ENS_PER_RHO / RUNS_PER_RHO))
    REMAINDER=$((TOTAL_ENS_PER_RHO % RUNS_PER_RHO))

    for BATCH in $(seq 1 "$RUNS_PER_RHO")
    do
        ENS_THIS_RUN=$BASE_ENS_PER_RUN

        if [ "$BATCH" -le "$REMAINDER" ]; then
            ENS_THIS_RUN=$((ENS_THIS_RUN + 1))
        fi

        SEED=$((BASE_SEED + 10000 * INDEX))

        echo "$INDEX $L $RHO $BATCH $ENS_THIS_RUN $TS $MEAS $SEED" >> "$CONFIG_FILE"

        INDEX=$((INDEX + 1))
    done
done

echo "Configuration file created: $CONFIG_FILE"

# ============================================================
# RUN ALL SIMULATIONS USING ONE SRUN
# This is the main fix.
# srun will return only after all tasks are complete.
# ============================================================

START_ALL=$(date +%s)
START_HUMAN=$(date)

export CONFIG_FILE
export SUMMARY_FILE
export TOTAL_ENS_PER_RHO
export EXE

echo "Launching all simulations with one srun command..."
echo "This prevents the merge step from starting too early."

srun -n "$NRUNS" -c1 bash -c '
    LINE_NO=$((SLURM_PROCID + 2))
    LINE=$(sed -n "${LINE_NO}p" "$CONFIG_FILE")

    if [ -z "$LINE" ]; then
        echo "No config line found for SLURM_PROCID=$SLURM_PROCID"
        exit 1
    fi

    read INDEX L RHO BATCH ENS TS MEAS SEED <<< "$LINE"

    LOGFILE="log_L${L}_ens${TOTAL_ENS_PER_RHO}_idx${INDEX}_rho${RHO}_batch${BATCH}.log"

    exec > "$LOGFILE" 2>&1

    echo "----------------------------------------------------"
    echo "Started at: $(date)"
    echo "SLURM_PROCID=$SLURM_PROCID"
    echo "index=$INDEX"
    echo "L=$L"
    echo "rho=$RHO"
    echo "batch=$BATCH"
    echo "ENS=$ENS"
    echo "TS=$TS"
    echo "MEAS=$MEAS"
    echo "SEED=$SEED"
    echo "----------------------------------------------------"

    /usr/bin/time -v ./"$EXE" "$RHO" "$L" "$ENS" "$TS" "$MEAS" "$SEED"

    EXIT_CODE=$?

    if [ "$EXIT_CODE" -eq 0 ]; then
        N=$(awk -v rho="$RHO" -v L="$L" "BEGIN {printf \"%d\", int(rho*L + 0.5)}")
        RHO_ACT=$(awk -v N="$N" -v L="$L" "BEGIN {printf \"%.6f\", N/L}")
        ACTUAL_SEED=$((SEED + 1000003 * N))

        OLD_FILE="pfss_sym_auf_rho${RHO_ACT}_L${L}_ens${ENS}_seed${ACTUAL_SEED}.dat"
        NEW_FILE="raw_activity_u_L${L}_rho${RHO_ACT}_ens${ENS}_batch${BATCH}_seed${ACTUAL_SEED}.dat"

        if [ -f "$OLD_FILE" ]; then
            mv "$OLD_FILE" "$NEW_FILE"
            echo "Renamed output file to: $NEW_FILE"
        else
            echo "Warning: expected output file not found: $OLD_FILE"
        fi

        echo "$INDEX $L $RHO $BATCH $ENS $SEED OK $LOGFILE" >> "$SUMMARY_FILE"
    else
        echo "$INDEX $L $RHO $BATCH $ENS $SEED FAILED $LOGFILE" >> "$SUMMARY_FILE"
    fi

    echo "----------------------------------------------------"
    echo "Finished at: $(date)"
    echo "Exit code: $EXIT_CODE"

    exit "$EXIT_CODE"
'

SRUN_STATUS=$?

END_ALL=$(date +%s)
END_HUMAN=$(date)
TOTAL_SECONDS=$((END_ALL - START_ALL))
TOTAL_HMS=$(printf '%02d:%02d:%02d' $((TOTAL_SECONDS/3600)) $(((TOTAL_SECONDS%3600)/60)) $((TOTAL_SECONDS%60)))

echo "===================================================="
echo "All srun tasks finished."
echo "srun exit status: $SRUN_STATUS"
echo "Total simulation wall time: $TOTAL_HMS"
echo "===================================================="

# ============================================================
# CHECK OUTPUT FILES BEFORE MERGING
# ============================================================

RAW_COUNT=$(find . -maxdepth 1 -name "raw_activity_u_L${L}_rho*_ens*_batch*_seed*.dat" | wc -l)

echo "Raw files found after srun: $RAW_COUNT / $NRUNS"

if [ "$RAW_COUNT" -eq 0 ]; then
    echo "No raw files found. Checking original C output files..."

    ORIG_COUNT=$(find . -maxdepth 1 -name "pfss_sym_auf_rho*_L${L}_ens*_seed*.dat" | wc -l)
    echo "Original C output files found: $ORIG_COUNT"

    if [ "$ORIG_COUNT" -eq 0 ]; then
        echo "Error: no files available for merging."
        echo "Check logs using:"
        echo "tail -80 log_L${L}_ens${TOTAL_ENS_PER_RHO}_idx0_*.log"
        exit 1
    fi

    find . -maxdepth 1 -name "pfss_sym_auf_rho*_L${L}_ens*_seed*.dat" | sort > "$MERGE_LIST"
else
    find . -maxdepth 1 -name "raw_activity_u_L${L}_rho*_ens*_batch*_seed*.dat" | sort > "$MERGE_LIST"
fi

FILES_TO_MERGE=$(cat "$MERGE_LIST" | wc -l)

echo "Files selected for merging: $FILES_TO_MERGE"

if [ "$FILES_TO_MERGE" -eq 0 ]; then
    echo "Error: merge list is empty."
    exit 1
fi

# ============================================================
# MERGE
# ============================================================

echo "===================================================="
echo "Merging files..."
echo "===================================================="

TMP_FILE="tmp_activity_u_L${L}_ens${TOTAL_ENS_PER_RHO}_${SLURM_JOB_ID}.dat"

rm -f "$TMP_FILE"

awk '
$0 ~ /^# [0-9]/ {
    meta = substr($0, 3)
}
$0 !~ /^#/ && NF >= 14 {
    rho = $1
    activity = $2
    u = $3
    survived = $10
    samples = $14

    split(meta, m, " ")
    ens = m[5]

    key = sprintf("%.10f", rho)

    survived_sum[key] += survived
    ens_sum[key] += ens
    sample_sum[key] += samples

    if (samples > 0) {
        activity_weighted[key] += activity * samples
        u_weighted[key] += u * samples
    }
}
END {
    for (key in ens_sum) {
        if (sample_sum[key] > 0) {
            activity_avg = activity_weighted[key] / sample_sum[key]
            u_avg = u_weighted[key] / sample_sum[key]
        } else {
            activity_avg = 0.0
            u_avg = 0.0
        }

        printf "%.10f %.12e %.12e %d %d\n", key, activity_avg, u_avg, survived_sum[key], ens_sum[key]
    }
}
' $(cat "$MERGE_LIST") | sort -n -k1,1 > "$TMP_FILE"

if [ $? -ne 0 ]; then
    echo "AWK merging failed."
    exit 1
fi

{
    echo "# PFSS single-L merged data"
    echo "# columns: rho activity u ensembles_survived total_ensemble"
    echo "# note: L = $L"
    echo "# note: total_ensemble_per_rho = $TOTAL_ENS_PER_RHO"
    echo "# note: number_of_rho_values = $NRHO"
    echo "# note: runs_per_rho = $RUNS_PER_RHO"
    echo "# note: total_simulations = $NRUNS"
    echo "# note: files_merged = $FILES_TO_MERGE"
    echo "# note: raw_files_found = $RAW_COUNT"
    echo "# note: srun_exit_status = $SRUN_STATUS"
    echo "# note: ts = $TS"
    echo "# note: meas_time = $MEAS"
    echo "# note: job_started = $START_HUMAN"
    echo "# note: job_finished = $END_HUMAN"
    echo "# note: total_execution_time = $TOTAL_HMS"
    echo "# note: total_execution_time_seconds = $TOTAL_SECONDS"
    cat "$TMP_FILE"
} > "$FINAL_FILE"

rm -f "$TMP_FILE"

echo "===================================================="
echo "All done."
echo "Final merged file: $FINAL_FILE"
echo "Total wall time: $TOTAL_HMS"
echo "Files merged: $FILES_TO_MERGE"
echo "===================================================="

echo "Preview of final file:"
cat "$FINAL_FILE"
