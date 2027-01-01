#!/bin/bash
# Daily (0000) and monthly files of SARAH-3 / CLARA-A3 from the downloaded files, as senorge2.
# One task = one year, numbered as in run_cmsaf.sh (1 = 2020 ... 8 = 2027, 9 = 2019 backwards).
# Makes the daily files, then the monthly file, then checks both. Existing files are skipped.
# No downloads. Run only for years whose download is finished.
#
#   qsub -t 1    -v DATASET=sarah3 sge/run_cmsaf_products.sh       # one year first
#   qsub -t 2-45 -v DATASET=sarah3 sge/run_cmsaf_products.sh
#   qsub -t 1-49 -v DATASET=clara3 sge/run_cmsaf_products.sh
#   add OVERWRITE=1 to -v to make existing files again
#
# Log: <archive>/log/products/products_<dataset>_<YYYY>.log, ends "exit code N"
#$ -N satpop_prod
#$ -P Datakvalitet_og_romlig_analyse
#$ -q research-r8.q
#$ -pe shmem-1 1
#$ -S /bin/bash
#$ -l h_rss=3G,mem_free=3G,h_data=10G,h_rt=12:00:00
#$ -t 1
#$ -tc 10
#$ -o /dev/null
#$ -e /dev/null

source "$HOME/etc/profile_anemoi.sh" > /dev/null 2>&1
export MALLOC_ARENA_MAX=2 OMP_NUM_THREADS=1
cd "$HOME/projects/satpop" || exit 1

DATASET=${DATASET:?give -v DATASET=sarah3 or clara3}
TASK=${SGE_TASK_ID:?run with qsub}
YEAR=$(python3 -m satpop.cmsaf.download --dataset "$DATASET" --task "$TASK" --print-task | cut -d" " -f2)
LOGDIR=/lustre/storeB/project/metkl/senorge2/archive/$DATASET/original_bigeu/log/products
mkdir -p "$LOGDIR" || exit 1
exec > "$LOGDIR/products_${DATASET}_${YEAR:-task$TASK}.log" 2>&1
echo "job ${JOB_ID:-0}.$TASK on $(hostname) at $(date): $DATASET $YEAR"
OPT=(); [ "${OVERWRITE:-0}" = 1 ] && OPT=(--overwrite)
rc=0
python3 -m satpop.cmsaf.daily --dataset "$DATASET" --task "$TASK" "${OPT[@]}" || rc=1
python3 -m satpop.cmsaf.monthly --dataset "$DATASET" --task "$TASK" "${OPT[@]}" || rc=1
python3 -m satpop.cmsaf.daily --dataset "$DATASET" --task "$TASK" --check || rc=1
python3 -m satpop.cmsaf.monthly --dataset "$DATASET" --task "$TASK" --check || rc=1
echo "ended at $(date)"
echo "exit code $rc"
exit $rc
