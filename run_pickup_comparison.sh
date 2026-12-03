#!/bin/bash -x
# ---------------------------------------------------------------------------
# run_pickup_comparison.sh
#
# Iteration-0 HR forward (no control adjustments) over the 63-day SWOT window,
# once per candidate initial pickup, to compare the starting cost and the
# in-window drift. Same staging as run_optimization.sh stage 1: link_hires.sh
# with iter=0, then the pickup it copied is replaced with the case's pickup.
#
# Submit with:
#     ./submit.sh run_pickup_comparison.sh
# The cases run one after another, ~3.6 h each on 3 sky_ele nodes, so all six
# take ~22 h of the wrapper's 48 h walltime. To run a subset, edit CASES below
# (or set CASES when calling the driver directly inside an allocation).
# A case whose costfunction0000 already exists is skipped, so resubmitting
# resumes where a job stopped.
# Summarize with ./summarize_pickup_comparison.sh
# ---------------------------------------------------------------------------

source "$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")/machine_config.sh"
labsea_load_modules

#---- set variables ------
iter=0
ext2=$(printf "%04d" $iter)

# delete the DivA tapes (~11 GB per case) once the cost is written; the
# comparison only needs costfunction0000, the misfit files and STDOUT.0000
KEEP_TAPES=${KEEP_TAPES:-false}

#--- set dir ------------
scratchdir=${runsroot}/pickup_comparison
builddir_hi=${rootdir}/build_adhi_2lev_seaice_update_mpi
spinupdir=${runsroot}/run_hi_spinup_20yrs

# case name -> source pickup (without the .data/.meta suffix).
# old_1yr is the pickup the SWOT assimilation uses now (link_hires.sh);
# spin_yNN are the yearly pickups of run_hi_spinup_20yrs (105192 steps/yr).
declare -A pickup_src=(
  [old_1yr]=${rootdir}/input_binaries_hires/%s.0000103680
  [spin_y01]=${spinupdir}/%s.0000105192
  [spin_y04]=${spinupdir}/%s.0000420768
  [spin_y06]=${spinupdir}/%s.0000631152
  [spin_y08]=${spinupdir}/%s.0000841536
  [spin_y10]=${spinupdir}/%s.0001051920
)
CASES=${CASES:-"old_1yr spin_y01 spin_y04 spin_y06 spin_y08 spin_y10"}

#--- check inputs before spending any compute ------
for c in ${CASES}; do
  [ -n "${pickup_src[$c]}" ] || { echo "unknown case '${c}'" >&2; exit 1; }
  for p in pickup pickup_seaice; do
    for s in data meta; do
      f=$(printf "${pickup_src[$c]}" ${p}).${s}
      [ -e "${f}" ] || { echo "${c}: missing ${f}" >&2; exit 1; }
    done
  done
done
# every weight file the active data.ctrl names must exist where link_hires.sh
# stages it from -- a missing one aborts the model in MDS_READ_FIELD
missing=0
for w in $(grep -v '^ *#' ${rootdir}/input_adhi/data.ctrl | grep -i '_weight' | cut -d"'" -f2); do
  [ -e ${rootdir}/input_weights_hires/${w} ] || [ -e ${rootdir}/input_binaries_hires/${w} ] ||
    { echo "missing weight file ${w} (not in input_weights_hires/ or input_binaries_hires/)" >&2; missing=1; }
done
# same for the obsfit/profiles input files (link_hires.sh links them from
# input_binaries_hires/); every listed file is opened, whatever its mult_*
for nl in data.obsfit data.profiles; do
  for o in $(grep -v '^ *#' ${rootdir}/input_adhi/${nl} | grep -i -E 'obsfitFiles|profilesfiles' | cut -d"'" -f2); do
    [ -e ${rootdir}/input_binaries_hires/${o}.nc ] ||
      { echo "missing ${nl} file ${o}.nc (not in input_binaries_hires/)" >&2; missing=1; }
  done
done
[ ${missing} -eq 0 ] || exit 1

for c in ${CASES}; do

  workdir_hi=${scratchdir}/${c}
  if [ -e ${workdir_hi}/costfunction${ext2} ]; then
    echo "${c}: costfunction${ext2} exists, skipping"
    continue
  fi

  rm -rf ${workdir_hi}
  mkdir -p ${workdir_hi}
  cd ${workdir_hi}

  ${rootdir}/link_hires.sh $iter $ext2 $scratchdir $builddir_hi

  # replace the pickup link_hires.sh staged with this case's
  for p in pickup pickup_seaice; do
    for s in data meta; do
      cp -f $(printf "${pickup_src[$c]}" ${p}).${s} ${p}.0000000001.${s}
    done
  done
  echo "${c}: $(printf "${pickup_src[$c]}" pickup)" > pickup_source.txt

  #---  run  --------
  \rm -f mitgcmuv*
  cp -f ${builddir_hi}/mitgcmuv_ad ./
  cp -f ${builddir_hi}/Makefile ./

  date > run.MITGCM.timing
  labsea_run ${nprocs_hr} ./mitgcmuv_ad > stdout
  date >> run.MITGCM.timing

  if [ ! -e costfunction${ext2} ]; then
    echo "${c}: no costfunction${ext2} -- run failed, see ${workdir_hi}/STDOUT.0000" >&2
  elif [ "${KEEP_TAPES}" != "true" ]; then
    \rm -rf tapes
  fi
  cd ${scratchdir}
done
