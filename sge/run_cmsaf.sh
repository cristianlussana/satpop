#!/bin/bash
# SARAH-3 / CLARA-A3 download for the bigeu box, as user senorge2. One task = one year,
# all variables. Task 1 = 2020, then 2021, 2022, ..., then 2019 back to the first year.
# Finished files are skipped, so resubmitting is always safe.
#
#   mkdir -p /lustre/storeB/project/metkl/senorge2/log/satpop                # once
#   qsub -t 1    -v DATASET=sarah3 sge/run_cmsaf.sh                          # one year first
#   qsub -t 2-44 -v DATASET=sarah3 sge/run_cmsaf.sh                          # 1983-2026
#   qsub -t 1-48 -v DATASET=clara3 sge/run_cmsaf.sh                          # 1979-2026
#   qsub -t 1-44 -v DATASET=sarah3,FREQ=30min sge/run_cmsaf.sh               # stage 2
#   python3 -m satpop.cmsaf.check --dataset sarah3                           # status
#
# Default FREQ: daily and monthly. FREQ=30min takes SIS, SID and CAL only.
# Logs: /lustre/storeB/project/metkl/senorge2/log/satpop/satpop_dl.o<job>.<task>
#$ -N satpop_dl
#$ -P Datakvalitet_og_romlig_analyse
#$ -q research-r8.q
#$ -pe shmem-1 1
#$ -S /bin/bash
#$ -l h_rss=3G,mem_free=3G,h_data=10G,h_rt=48:00:00
#$ -t 1
#$ -tc 3
#$ -o /lustre/storeB/project/metkl/senorge2/log/satpop/
#$ -j y

source "$HOME/etc/profile_rhel8_python.sh" era5 > /dev/null 2>&1
export MALLOC_ARENA_MAX=2 OMP_NUM_THREADS=1
cd "$HOME/projects/satpop" || exit 1

DATASET=${DATASET:?give -v DATASET=sarah3 or clara3}
FREQ=${FREQ:-daily monthly}
ARGS=(--dataset "$DATASET" --task "${SGE_TASK_ID:?run with qsub}" --freq $FREQ)

echo "job ${JOB_ID:-0}.$SGE_TASK_ID on $(hostname) at $(date): $(python3 -m satpop.cmsaf.download "${ARGS[@]}" --print-task)"
python3 -m satpop.cmsaf.download "${ARGS[@]}"
rc=$?
echo "ended at $(date) with exit code $rc"
exit $rc
