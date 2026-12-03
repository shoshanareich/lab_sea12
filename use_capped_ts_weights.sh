#!/bin/bash
# Make the capped T/S initial-condition priors the default in the committed
# namelists (input_adhi/data.ctrl and input_adlo/data.ctrl):
#
#   HR  T_wt_fromASTE_HR_removeboundary_v2.bin -> T_wt_fromASTE_HR_removeboundary_v2_p99cap.bin
#       S_wt_fromASTE_HR_removeboundary_v2.bin -> S_wt_fromASTE_HR_removeboundary_v2_p99cap.bin
#   LR  T_wt_fromASTE_restrictHR_v1.bin        -> T_wt_fromASTE_restrictHR_v1_p99cap.bin
#       S_wt_fromASTE_restrictHR_v1.bin        -> S_wt_fromASTE_restrictHR_v1_p99cap.bin
#
# The capped files come from mappings/make_capped_ts_weights.py (per-level
# p99 cap on sigma) and mappings/make_lr_weights_from_hr.py --suffix _p99cap.
#
# link_hires.sh / link_lores.sh copy input_ad*/ into the run directory at
# EVERY outer iteration, so flipping these namelists switches any driver that
# is still running.  The script therefore refuses while any job listed in
# PROTECT_JOBS is queued or running (override with FORCE=1).
#
# Usage:  ./use_capped_ts_weights.sh            # flip to capped
#         REVERT=1 ./use_capped_ts_weights.sh   # flip back to uncapped

PROTECT_JOBS="25444680"     # swot10d_HRsp1: HR 1-yr run, must stay uncapped

rootdir=/nobackup/sreich/MITgcm_c69j/lab_sea12
hr=${rootdir}/input_adhi/data.ctrl
lr=${rootdir}/input_adlo/data.ctrl

if [ -z "${FORCE}" ]; then
  for j in ${PROTECT_JOBS}; do
    st=$(qstat -f ${j} 2>/dev/null | awk '/job_state/ {print $3}')
    if [ -n "${st}" ] && [ "${st}" != "F" ]; then
      echo "REFUSING: job ${j} is still in state ${st}; it re-reads input_adhi/ every iteration." >&2
      exit 1
    fi
  done
fi

if [ -n "${REVERT}" ]; then
  sed -i -e "s/\(T_wt_fromASTE_HR_removeboundary_v2\)_p99cap\.bin/\1.bin/" \
         -e "s/\(S_wt_fromASTE_HR_removeboundary_v2\)_p99cap\.bin/\1.bin/" ${hr}
  sed -i -e "s/\(T_wt_fromASTE_restrictHR_v1\)_p99cap\.bin/\1.bin/" \
         -e "s/\(S_wt_fromASTE_restrictHR_v1\)_p99cap\.bin/\1.bin/" ${lr}
else
  for f in ${rootdir}/input_weights_hires/T_wt_fromASTE_HR_removeboundary_v2_p99cap.bin \
           ${rootdir}/input_weights_hires/S_wt_fromASTE_HR_removeboundary_v2_p99cap.bin \
           ${rootdir}/input_weights_lores/T_wt_fromASTE_restrictHR_v1_p99cap.bin \
           ${rootdir}/input_weights_lores/S_wt_fromASTE_restrictHR_v1_p99cap.bin; do
    [ -f ${f} ] || { echo "FATAL: missing ${f}" >&2; exit 1; }
  done
  sed -i -e "s/'T_wt_fromASTE_HR_removeboundary_v2\.bin'/'T_wt_fromASTE_HR_removeboundary_v2_p99cap.bin'/" \
         -e "s/'S_wt_fromASTE_HR_removeboundary_v2\.bin'/'S_wt_fromASTE_HR_removeboundary_v2_p99cap.bin'/" ${hr}
  sed -i -e "s/'T_wt_fromASTE_restrictHR_v1\.bin'/'T_wt_fromASTE_restrictHR_v1_p99cap.bin'/" \
         -e "s/'S_wt_fromASTE_restrictHR_v1\.bin'/'S_wt_fromASTE_restrictHR_v1_p99cap.bin'/" ${lr}
fi

echo "$(date)  now in effect:"
grep -n "xx_genarr3d_weight([12])" ${hr} ${lr}
