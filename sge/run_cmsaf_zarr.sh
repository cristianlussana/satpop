#!/bin/bash
#$ -P Datakvalitet_og_romlig_analyse
#$ -q research-r8.q
#$ -pe shmem-1 1
#$ -S /bin/bash
#$ -l h_rss=4G,mem_free=4G,h_data=6G,h_rt=24:00:00
#$ -o /dev/null
#$ -e /dev/null
# One step of building a SARAH-3 / CLARA-A3 Zarr store (submitted by sge/submit_cmsaf_zarr.sh):
#   run_cmsaf_zarr.sh init|load|final <dataset> <0000|monthly> <period> <nparts>
# init: recipe + build store; load: part SGE_TASK_ID of nparts; final: statistics, for daily
# stores copy to Zarr v3 with shards, check against the NetCDF files, count the values (reads
# the whole store), move into place, remove the build store.
# Log: <archive>/zarr/logs/<name>_<step>[_<part>].log, ends "exit code N". A failed step exits
# with 100: SGE shows Eqw and the following steps wait.
STEP=$1; DS=$2; KIND=$3; PERIOD=$4; NPARTS=${5:-1}
source "${SATPOP_ANEMOI_PROFILE:-$HOME/etc/profile_anemoi.sh}" > /dev/null 2>&1 || exit 100
cd "${SATPOP_REPO:-$HOME/projects/satpop}" || exit 100
export MALLOC_ARENA_MAX=2 ZARR_THREADING__MAX_WORKERS=2 ZARR_ASYNC__CONCURRENCY=4
export ANEMOI_CONFIG_DATASETS_STATISTICS_THREADS=1 BLOSC_NTHREADS=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
MZ="python3 -m satpop.cmsaf.zarr $DS ${SATPOP_ZARR_ARGS:-}"
AD="python3 -m satpop.anemoi_cli"
NAME=""; eval "$($MZ paths "$KIND" $PERIOD)"
[ -n "$NAME" ] && [ -n "$BUILD" ] && [ -n "$FINAL" ] && [ -n "$TMPFINAL" ] && [ -n "$ROOT" ] || exit 100
LOG=$ROOT/logs/${NAME}_${STEP}.log
[ "$STEP" = load ] && LOG=$ROOT/logs/${NAME}_load_${SGE_TASK_ID}.log
mkdir -p "$ROOT/logs" && exec > "$LOG" 2>&1 || exit 100
echo "job ${JOB_ID:-0}.${SGE_TASK_ID:-0} on $(hostname) at $(date): $STEP $NAME"
fail() { echo "ended at $(date)"; echo "exit code 100"; exit 100; }

case $STEP in
init)
    $MZ recipe "$KIND" $PERIOD || fail
    mkdir -p "$(dirname "$BUILD")"
    $AD init "$RECIPE" "$BUILD" --overwrite || fail
    ;;
load)
    $AD load "$BUILD" --parts "$SGE_TASK_ID/$NPARTS" || fail
    ;;
final)
    if ! $MZ loaded "$KIND" $PERIOD; then
        echo "repair: load what is missing"
        $AD load "$BUILD" --parts 1/1 || fail
        $MZ loaded "$KIND" $PERIOD || fail
    fi
    $AD finalise "$BUILD" || fail
    if [ "$KIND" = monthly ]; then                 # anemoi copy fails on stores with missing dates
        $MZ check "$KIND" $PERIOD --path "$BUILD" || fail
        READY=$BUILD
    else
        rm -rf "${TMPFINAL:?}"; mkdir -p "$(dirname "$TMPFINAL")"
        $AD copy "$BUILD" "$TMPFINAL" --format zarr3 --reshard "$SHARD" --block-size "$SHARD" --transfers 1 || fail
        $MZ check "$KIND" $PERIOD --path "$TMPFINAL" || fail
        $MZ count "$KIND" $PERIOD --path "$TMPFINAL" || fail
        READY=$TMPFINAL
    fi
    mkdir -p "$(dirname "$FINAL")"
    if [ -e "$FINAL" ]; then mv "$FINAL" "$FINAL.old" && rm -rf "${FINAL:?}.old"; fi
    mv "$READY" "$FINAL" || fail
    rm -rf "${BUILD:?}" "${BUILD:?}.work_dir"
    echo "files: $(find "$FINAL" | wc -l)   size: $(du -sh "$FINAL" | cut -f1)"
    ;;
*) echo "unknown step $STEP"; fail ;;
esac
echo "ended at $(date)"
echo "exit code 0"
