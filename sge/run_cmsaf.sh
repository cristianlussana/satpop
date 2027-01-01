#!/bin/bash
# SARAH-3 / CLARA-A3 download for the bigeu box, as user senorge2. One task = one year,
# all variables. Task 1 = 2020, 2 = 2021, ... 8 = 2027, 9 = 2019 back to the first year
# (SARAH-3: 45 = 1983; CLARA-A3: 49 = 1979), then 2028, ...: see --print-task.
# Finished files are skipped, so resubmitting is always safe.
#
#   qsub -t 1    -v DATASET=sarah3 sge/run_cmsaf.sh                          # one year first
#   qsub -t 2-45 -v DATASET=sarah3 sge/run_cmsaf.sh                          # 1983-2027
#   qsub -t 1-49 -v DATASET=clara3 sge/run_cmsaf.sh                          # 1979-2027
#   qsub -t 1-45 -v DATASET=sarah3,FREQ=30min sge/run_cmsaf.sh               # stage 2
#   python3 -m satpop.cmsaf.check --dataset sarah3                           # status
#
# Default FREQ: daily and monthly. FREQ=30min takes SIS, SID and CAL only.
# Log (written by the script; SGE did not write any with -o <folder> in the first run):
#   <archive>/log/<YYYY>/run_<dataset>_<YYYY>_<freq>_<job>.<task>.log, ends "exit code N"
#$ -N satpop_dl
#$ -P Datakvalitet_og_romlig_analyse
#$ -q research-r8.q
#$ -pe shmem-1 1
#$ -S /bin/bash
#$ -l h_rss=3G,mem_free=3G,h_data=10G,h_rt=48:00:00
#$ -t 1
#$ -tc 3
#$ -o /dev/null
#$ -e /dev/null

source "$HOME/etc/profile_rhel8_python.sh" era5 > /dev/null 2>&1
export MALLOC_ARENA_MAX=2 OMP_NUM_THREADS=1
cd "$HOME/projects/satpop" || exit 1

DATASET=${DATASET:?give -v DATASET=sarah3 or clara3}
FREQ=${FREQ:-daily monthly}
ARGS=(--dataset "$DATASET" --task "${SGE_TASK_ID:?run with qsub}" --freq $FREQ)

WHAT=$(python3 -m satpop.cmsaf.download "${ARGS[@]}" --print-task) || exit 1     # "sarah3 2020 daily monthly: 91 files"
YEAR=$(echo "$WHAT" | cut -d" " -f2)
LOGDIR=/lustre/storeB/project/metkl/senorge2/archive/$DATASET/original_bigeu/log/$YEAR
mkdir -p "$LOGDIR" || exit 1
LOG=$LOGDIR/run_${DATASET}_${YEAR}_${FREQ// /-}_${JOB_ID:-0}.${SGE_TASK_ID}.log

echo "job ${JOB_ID:-0}.$SGE_TASK_ID on $(hostname) at $(date): $WHAT" > "$LOG"
python3 -m satpop.cmsaf.download "${ARGS[@]}" >> "$LOG" 2>&1
rc=$?
echo "ended at $(date)" >> "$LOG"
echo "exit code $rc" >> "$LOG"
exit $rc
