#!/bin/bash
# SARAH-3 / CLARA-A3 access test on a compute node, as user senorge2 (about 1 GB).
# The production downloads will run on compute nodes, so test the network there too.
#
#   mkdir -p /lustre/storeB/project/metkl/senorge2/log/satpop     # once, before qsub
#   qsub sge/run_test_access.sh
#
# Report: /lustre/storeB/project/metkl/senorge2/tmp/cmsaf_test_node/report.txt
# Log:    /lustre/storeB/project/metkl/senorge2/log/satpop/satpop_test.o<job>
#$ -N satpop_test
#$ -P Datakvalitet_og_romlig_analyse
#$ -q research-r8.q
#$ -pe shmem-1 1
#$ -S /bin/bash
#$ -l h_rss=3G,mem_free=3G,h_data=10G,h_rt=03:00:00
#$ -o /lustre/storeB/project/metkl/senorge2/log/satpop/
#$ -j y

source "$HOME/etc/profile_rhel8_python.sh" era5 > /dev/null 2>&1
export MALLOC_ARENA_MAX=2 OMP_NUM_THREADS=1
cd "$HOME/projects/satpop" || exit 1

echo "job ${JOB_ID:-0} on $(hostname) at $(date)"
python3 -m satpop.cmsaf.test_access --out /lustre/storeB/project/metkl/senorge2/tmp/cmsaf_test_node
rc=$?
echo "ended at $(date) with exit code $rc"
exit $rc
