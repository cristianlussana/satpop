#!/bin/bash
# Build one SARAH-3 / CLARA-A3 Zarr store with three chained jobs: init -> load (array) -> final.
# Run on the login node as senorge2, from ~/projects/satpop:
#
#   sge/submit_cmsaf_zarr.sh sarah3 0000 2021        # store 2021-2030 (to 2026-11)
#   sge/submit_cmsaf_zarr.sh sarah3 0000 1983        # first store 1983-1990 (CLARA-A3: 1979)
#   sge/submit_cmsaf_zarr.sh sarah3 monthly
#   sge/submit_cmsaf_zarr.sh sarah3 0000 2021 final  # only the last step (FROM: init, load, final)
#
# HOLD=<job> lets the first step wait for another job. 10 load tasks: at most two stores at a time.
# When all daily stores are done: python3 -m satpop.cmsaf.zarr sarah3 stats
set -euo pipefail
DS=$1; KIND=$2
if [ "$KIND" = monthly ]; then PERIOD=""; FROM=${3:-init}; else PERIOD=$3; FROM=${4:-init}; fi
NPARTS=${NPARTS:-10}
JOB=$HOME/projects/satpop/sge/run_cmsaf_zarr.sh
N="z${DS}_${PERIOD:-mon}"
case $FROM in init|load|final) ;; *) echo "FROM must be init, load or final"; exit 2 ;; esac
hold=(); [ -n "${HOLD:-}" ] && hold=(-hold_jid "$HOLD")
if [ "$FROM" = init ]; then
    j=$(qsub -terse -N "${N}_init" "${hold[@]}" "$JOB" init "$DS" "$KIND" "$PERIOD")
    hold=(-hold_jid "$j"); echo "init  $j"
fi
if [ "$FROM" != final ]; then
    j=$(qsub -terse -N "${N}_load" "${hold[@]}" -t "1-$NPARTS" -tc "$NPARTS" "$JOB" load "$DS" "$KIND" "$PERIOD" "$NPARTS")
    j=${j%%.*}; hold=(-hold_jid "$j"); echo "load  $j"
fi
j=$(qsub -terse -N "${N}_final" "${hold[@]}" -l h_rss=8G,mem_free=8G,h_data=10G "$JOB" final "$DS" "$KIND" "$PERIOD")
echo "final $j   ($DS $KIND $PERIOD)"
