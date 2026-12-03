#!/bin/bash -x
#PBS -q long
#PBS -l select=4:ncpus=40:mpiprocs=26:model=sky_ele
#PBS -l walltime=36:00:00
#PBS -N swot10d_HRsp1
#PBS -o /nobackup/sreich/MITgcm_c69j/lab_sea12/swot10d_HR_sL_pfe.out
#PBS -e /nobackup/sreich/MITgcm_c69j/lab_sea12/swot10d_HR_sL_pfe.err
#PBS -W umask=33
#PBS -m bea

# ============================================================================
# Single-resolution 1/12 deg (HR) counterpart of
# submit_MG_10days_sigmaL_pfe.sh (the 1-yr spin-up MG run,
# assim_swot_MG_10days_sigmaL): forward AND adjoint at HR, OPTIM on the HR
# control vector.  No LR leg, no mappings, no pack/unpack.
#
# Copied from submit_HR_10days_sigmaL_spinup6yrs_pfe.sh; the ONLY science
# change is the initial state, which is the same 1-yr HR pickup the MG run's
# HR forward used (md5-checked below against submit_MG_10days_sigmaL_pfe.sh):
#   HR pickup     input_binaries_hires  0000103680  (1-yr spin-up)
# Expected it0000 costfinal = MG it0000 = 1.28156604448581e6 (HR forward is
# identical); a mismatch means the inputs are not the same.
#   obsfit        swot_obsfit_cycles_9thru11_labsea_L3v3_sigmaL, SWOT-only
#   window        2880 steps (10 days at deltaT=300)
#   OPTIM         m1qn3, nupdate=4, cold start at it0000, warm afterwards
#   iterations    11 (it0000-it0010)
# Differences forced by single resolution:
#   MSfacX = MSfacY = 1  (full-size tapes, ~56 GB per iteration)
#   optim.x from optim_m1qn3/src, built with MAX_INDEPEND >= the HR control
#     length (~9.87e6); checked against the Makefile before each OPTIM
#
# Restartable: on (re)submission the loop starts at the first iteration
# whose OPTIM output ecco_ctrl_MIT_CE_000.opt<iter+1> does not exist yet.
# Override with  qsub -v START_ITER=<n> ...
#
# T/S priors are PINNED to the uncapped *_v2.bin files in set_namelists, so a
# restart of this run stays consistent after the default moved to *_capped.
# Walltime 36 h: the 6/8-yr HR runs took ~23 h.
#
# Sizing: 103 HR ranks spread over 4 sky_ele nodes (26/node) rather than the
# MG run's 3, for memory headroom in the HR adjoint sweep.
# ============================================================================

# PBS runs this from a spool copy, so locate the checkout by absolute path.
export LABSEA_MACHINE=pfe
rootdir=/nobackup/sreich/MITgcm_c69j/lab_sea12
source ${rootdir}/machine_config.sh || exit 1
labsea_load_modules

itermax=10
nprocs_hr=103

nts_hr=2880          # 10 days at deltaT=300
msfac=1              # single resolution: full-size tapes
obsfit_name=swot_obsfit_cycles_9thru11_labsea_L3v3_sigmaL
keep_tapes=false     # true: keep each iteration's tapes/ (~56 GB each)

scratchdir=${runsroot}/assim_swot_HR_10days_sigmaL/
optimdir=${scratchdir}/OPTIM
builddir_hi=${rootdir}/build_adhi_2lev_seaice_update_mpi
optim_src=${rootdir}/../optim_m1qn3/src

spinup_hi=${rootdir}/input_binaries_hires
pickup_hi=0000103680      # old 1-yr HR pickup, as staged by link_hires.sh

mkdir -p ${optimdir}
[ -f ${optimdir}/optim.x ] || cp -p ${optim_src}/optim.x ${optimdir}/

for d in ${rootdir} ${scratchdir} ${optimdir} ${builddir_hi} ${spinup_hi}; do
  if [ ! -d ${d} ]; then echo "FATAL: missing directory ${d}" >&2; exit 1; fi
done
for f in ${rootdir}/input_binaries_hires/${obsfit_name}.nc \
         ${spinup_hi}/pickup.${pickup_hi}.data ${spinup_hi}/pickup_seaice.${pickup_hi}.data \
         ${spinup_hi}/pickup.${pickup_hi}.meta ${spinup_hi}/pickup_seaice.${pickup_hi}.meta \
         ${optimdir}/optim.x ${builddir_hi}/mitgcmuv_ad; do
  if [ ! -f ${f} ]; then echo "FATAL: missing ${f}" >&2; exit 1; fi
done
max_independ=$(grep -o -- "-DMAX_INDEPEND=[0-9]*" ${optim_src}/Makefile | cut -d= -f2)
if ! cmp -s ${optimdir}/optim.x ${optim_src}/optim.x; then
  echo "FATAL: ${optimdir}/optim.x is not the current build in ${optim_src}" >&2; exit 1
fi

# same obsfit file as the MG reference run
md5_ok=true
while read sum f; do
  got=$(md5sum ${f} | cut -d' ' -f1)
  if [ "${got}" != "${sum}" ]; then
    echo "FATAL: ${f} differs from sverdrup (md5 ${got}, want ${sum})" >&2
    md5_ok=false
  fi
done <<EOF
78f36b92868bcb739e180e7788d7bf1b ${rootdir}/input_binaries_hires/${obsfit_name}.nc
c30a857aa0d69ad106ff18af4ef4abdb ${spinup_hi}/pickup.${pickup_hi}.data
8da99d9c47fa13d60efe93e5356de545 ${spinup_hi}/pickup_seaice.${pickup_hi}.data
EOF
${md5_ok} || exit 1

# resume point: first iteration OPTIM has not finished
if [ -z "${START_ITER}" ]; then
  iter=0
  while [ ${iter} -le ${itermax} ] && \
        [ -f ${optimdir}/ecco_ctrl_MIT_CE_000.opt$(printf "%04d" $((iter+1))) ]; do
    let iter=iter+1
  done
else
  iter=${START_ITER}
fi
echo "starting at iteration ${iter}"

if [ ${iter} -eq 0 ]; then
  md5sum ${spinup_hi}/pickup.${pickup_hi}.data ${spinup_hi}/pickup_seaice.${pickup_hi}.data \
         > ${scratchdir}/pickup_md5.txt

  # every weight file the HR data.ctrl names must exist where link_hires.sh
  # stages it from -- a missing one aborts the model in MDS_READ_FIELD.
  : > ${scratchdir}/weights_md5.txt
  missing=0
  nl=${rootdir}/input_adhi/data.ctrl
  for w in $(grep -v '^ *#' ${nl} | grep -i '_weight' | cut -d"'" -f2 | sort -u); do
    f=""
    for d in input_weights_hires input_binaries_hires; do
      [ -e ${rootdir}/${d}/${w} ] && { f=${rootdir}/${d}/${w}; break; }
    done
    if [ -z "${f}" ]; then
      echo "FATAL: hires weight ${w} (named in ${nl}) not in input_weights_hires/" >&2; missing=1
    else
      echo "hires $(md5sum ${f} | cut -d' ' -f1) ${w}" >> ${scratchdir}/weights_md5.txt
    fi
  done
  [ ${missing} -eq 0 ] || exit 1

  git -C ${rootdir} log -1 --format='%H %ci' > ${scratchdir}/git_version.txt
  git -C ${rootdir} status --short >> ${scratchdir}/git_version.txt
fi

# SWOT-only cost + 10-day window + full-size tapes, applied in $PWD.
# Same seds as the MG driver.
set_namelists() {
  sed -i -e "s/^ *obsfitFiles(1) *=.*/ obsfitFiles(1) = '${obsfit_name}',/g" data.obsfit
  sed -i -e 's/^ *mult_obsfit(1) *=.*/ mult_obsfit(1) = 1.0,/g' data.obsfit
  sed -i -e 's/^ *mult_obsfit(2) *=.*/ mult_obsfit(2) = 0.0,/g' data.obsfit
  sed -i -e 's/^ *mult_profiles(1,1) *=.*/ mult_profiles(1,1)   = 0.,/g' data.profiles
  sed -i -e 's/^ *mult_profiles(1,2) *=.*/ mult_profiles(1,2)   = 0.,/g' data.profiles
  sed -i -e 's/^ *mult_profiles_mean(1) *=.*/ mult_profiles_mean(1)  = 0.,/g' data.profiles
  sed -i -e "s/^ *nTimeSteps *=.*/ nTimeSteps=${nts_hr},/g" data
  sed -i -e "s/^ *nIter0 *=.*/ nIter0=1,/g" data   # pickup*.0000000001
  sed -i -e "s/^ *MSfacX *=.*/ MSfacX = ${msfac},/g" data.autodiff
  sed -i -e "s/^ *MSfacY *=.*/ MSfacY = ${msfac},/g" data.autodiff
  if ! grep -q "^ *obsfitFiles(1) *= *'${obsfit_name}'" data.obsfit; then
    echo "FATAL: data.obsfit in $PWD does not point at ${obsfit_name}" >&2; exit 1
  fi
  if ! grep -q "^ *MSfacX *= *${msfac}," data.autodiff; then
    echo "FATAL: MSfacX not set to ${msfac} in $PWD/data.autodiff" >&2; exit 1
  fi
  # Pin the ORIGINAL (uncapped) T/S priors, matching the 1-yr MG run and the
  # 6/8-yr HR runs, even after use_capped_ts_weights.sh flips the default.
  sed -i -e "s/^ *xx_genarr3d_weight(1) *=.*/ xx_genarr3d_weight(1)     = 'T_wt_fromASTE_HR_removeboundary_v2.bin',/" \
         -e "s/^ *xx_genarr3d_weight(2) *=.*/ xx_genarr3d_weight(2)     = 'S_wt_fromASTE_HR_removeboundary_v2.bin',/" data.ctrl
  if ! grep -q "^ *xx_genarr3d_weight(1) *= *'T_wt_fromASTE_HR_removeboundary_v2.bin'" data.ctrl; then
    echo "FATAL: could not pin uncapped T weight in $PWD/data.ctrl" >&2; exit 1
  fi
}

while [ ! ${iter} -gt $itermax ]; do

  ext2=$(printf "%04d" $iter)
  workdir_hi=${scratchdir}/run_adhi_it${ext2}

# --- 1. stage the HR run ----------------------------------------------------
  mkdir -p $workdir_hi
  cd $workdir_hi || exit 1

  # iter=0 on purpose: link_hires.sh's iter>0 branch is the multi-grid path
  # (xx_hires/ out of run_adlo_packunpack), which does not exist here.  The
  # data.ctrl flags it sets are overridden below.
  ${rootdir}/link_hires.sh 0 $ext2 $scratchdir $builddir_hi
  set_namelists
  # link_hires.sh already stages this 1-yr pickup; copied again explicitly so
  # pickup_source.txt is guaranteed to describe what was actually used
  for p in pickup pickup_seaice; do
    for s in meta data; do
      cp -f ${spinup_hi}/${p}.${pickup_hi}.${s} ./${p}.0000000001.${s}
    done
  done
  echo "HR: ${spinup_hi}/pickup.${pickup_hi}" > pickup_source.txt

  # iteration 0 initializes xx from zero; later ones unpack the control
  # vector OPTIM wrote at the end of the previous iteration.
  if [ ${iter} -eq 0 ]; then
    sed -i -e 's/^ *doInitXX *=.*/ doInitXX = .TRUE.,/g' data.ctrl
    sed -i -e 's/^ *doMainUnpack *=.*/ doMainUnpack = .FALSE.,/g' data.ctrl
  else
    sed -i -e 's/^ *doInitXX *=.*/ doInitXX = .FALSE.,/g' data.ctrl
    sed -i -e 's/^ *doMainUnpack *=.*/ doMainUnpack = .TRUE.,/g' data.ctrl
    cp -f ${optimdir}/ecco_ctrl_MIT_CE_000.opt${ext2} . || exit 1
  fi
  sed -i -e 's/^ *doMainPack *=.*/ doMainPack = .TRUE.,/g' data.ctrl

  \rm -f data.optim
  cat > data.optim <<EOF
 &OPTIM
 optimcycle=${iter},
 /
EOF

  # Clear leftover DivA state from a previous attempt at this iteration: a
  # stale costfinal suppresses CTRL_UNPACK, a stale divided.ctrl makes the
  # sequence below run the wrong levels, a stale gradient file would pass
  # the check at the end.
  \rm -f costfinal divided.ctrl ecco_cost_MIT_CE_000.opt${ext2}
  \rm -rf tapes
  \rm -f mitgcmuv*
  cp -f ${builddir_hi}/mitgcmuv_ad ./

# --- 2. HR forward + HR adjoint (DivA) --------------------------------------
  date > run.MITGCM.timing
  labsea_run ${nprocs_hr} ./mitgcmuv_ad > stdout_fwd    # forward: cost + tapes
  date >> run.MITGCM.timing
  if [ ! -f costfinal ]; then
    echo "FATAL: iter ${iter} HR forward produced no costfinal" >&2; exit 1
  fi

  labsea_run ${nprocs_hr} ./mitgcmuv_ad > stdout_adj1   # first level, creates divided.ctrl
  date >> run.MITGCM.timing
  if [ ! -f divided.ctrl ]; then
    echo "FATAL: iter ${iter} first adjoint call wrote no divided.ctrl" >&2; exit 1
  fi
  cp divided.ctrl divided.ctrl_after_adj1
  # set the end level to 0 so the next call does all remaining levels
  # (equivalent to the MG drivers' sed 's/376/0/', without the literal)
  awk '{printf "%12d%12d\n", $1, 0}' divided.ctrl_after_adj1 > divided.ctrl

  labsea_run ${nprocs_hr} ./mitgcmuv_ad > stdout_adj2   # remaining levels
  date >> run.MITGCM.timing

  if [ ! -f ${workdir_hi}/ecco_cost_MIT_CE_000.opt${ext2} ]; then
    echo "FATAL: iter ${iter} produced no gradient file; stopping" >&2; exit 1
  fi
  if [ "$(awk '{print $1}' divided.ctrl)" != "0" ]; then
    echo "FATAL: iter ${iter} adjoint sweep incomplete: divided.ctrl = $(cat divided.ctrl)" >&2
    exit 1
  fi

  # the control vector must fit optim.x's static arrays
  nvarlength=$(od -An -t d4 --endian=big -j16 -N4 ecco_ctrl_MIT_CE_000.opt${ext2} | tr -d ' ')
  echo "nvarlength = ${nvarlength}, MAX_INDEPEND = ${max_independ}"
  if [ -z "${nvarlength}" ] || [ ${nvarlength} -gt ${max_independ} ]; then
    echo "FATAL: nvarlength ${nvarlength} exceeds optim.x MAX_INDEPEND ${max_independ}" >&2
    exit 1
  fi

  ${keep_tapes} || \rm -rf ${workdir_hi}/tapes

# --- 3. OPTIM (at HR) -------------------------------------------------------
  cd ${optimdir} || exit 1
  cp ${workdir_hi}/ecco_cost_MIT_CE_000.opt${ext2} ${optimdir}
  cp ${workdir_hi}/ecco_ctrl_MIT_CE_000.opt${ext2} ${optimdir}
  cp ${workdir_hi}/data.ctrl ${optimdir}
  cp -f ${workdir_hi}/costfinal ${optimdir}
  echo "iter = $iter"

  if [ -f ${optimdir}/OPWARM.opt${ext2} ]; then
    coldstart=".FALSE."
  else
    coldstart=".TRUE."
  fi

  mv -f data.optim data.optim_bk 2>/dev/null
  cat > data.optim <<EOF
    &OPTIM
    optimcycle=${iter},
    numiter=100,
    nfunc=9,
    dfminFrac=0.05,
    iprint=10,
    nupdate=4,
    /
    &M1QN3
    coldstart = ${coldstart},
    /
EOF
  ./optim.x > opt_it${ext2}.txt
  cp data.optim data.optim_${ext2}

  if [ ! -f ${optimdir}/ecco_ctrl_MIT_CE_000.opt$(printf "%04d" $((iter+1))) ]; then
    echo "FATAL: iter ${iter} optim.x wrote no new control vector; see opt_it${ext2}.txt" >&2
    exit 1
  fi

  let iter=iter+1
done

echo "DONE"
