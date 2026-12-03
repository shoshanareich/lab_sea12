#!/bin/bash -x
##SBATCH -J swot10d_HR_sL
#SBATCH -J swot10d_HR_sL_bnd3
##SBATCH -o swot10d_HR_sL.%j.out
#SBATCH -o swot10d_HR_sL_bnd3.%j.out
##SBATCH -e swot10d_HR_sL.%j.err
#SBATCH -e swot10d_HR_sL_bnd3.%j.err
#SBATCH -t 24:00:00
#SBATCH -N 6
#SBATCH -n 103
#SBATCH --mail-user=sreich@utexas.edu
#SBATCH --mail-type=begin
#SBATCH --mail-type=end

# ============================================================================
# Dec 2026 (_capped_bnd3): as _capped, plus every observation dataset masked
#   where the controls are frozen -- south 12 HR rows + east 12 HR columns
#   (3 LR) -- and SWOT/RADS/SST also where HR Depth < 200 m
#   (mappings/mask_obs_frozen_band.py; files *_bnd3[_d200]*, named in
#   input_ad*/data.{obsfit,profiles,ecco}).  New scratchdir *_capped_bnd3/.
#   T/S prior band widened 4 -> 12 HR (1 -> 3 LR) to match the atmospheric
#   weights: *_capped_bnd12.bin (widen_ts_band_hr.py) / *_restrictHR_v2_bnd3.bin
#   (make_lr_weights_from_hr.py), named in input_ad*/data.ctrl.  New weights
#   reinterpret v, so this is a fresh optimization: iter 0, coldstart (no OPWARM).
#   Dataset names are read from the namelists, never set here.
#
# Dec 2026 (_capped): same configuration, run with
#   - capped T/S prior: input_adhi/data.ctrl -> *_HR_removeboundary_v2_capped.bin,
#     input_adlo/data.ctrl -> *_restrictHR_v2.bin (mappings/cap_ts_weights_hr.py)
#   - passive cost terms (mult = 0, set in the namelists, not here): REMSS SST
#     (sstv4), RADS j3/3a/6a total SSH in obsfit(2) and sshv4-tp/ers/gfo, Argo
#   - new scratchdir assim_swot_*_10days_sigmaL_capped/ (old one kept intact)
#
# 10-day SWOT-only optimization.  HR forward (1/12) + HR adjoint (1/12).
# Single resolution, so MSfacX=MSfacY=1 and no interpolation is needed.
#
# Observations: swot_obsfit_cycles_9thru11_labsea_L3v3_sigmaL -- SWOT with the
# representation error of length scale L = dy ~ 37 km folded into the
# uncertainty.
#
# Pickup: run_hi_1yr_jra3q_B/pickup.0000103680 (360 days at deltaT=300), the
# one link_hires.sh stages from input_binaries_hires/ (verified identical).
#
# ~1h50 per iteration (newCtrlW_v2) -> 11 iterations ~20h.  If the job hits
# the wall clock, restart by setting iter= to the first unfinished iteration;
# OPWARM in OPTIM keeps the m1qn3 warm start.
# ============================================================================

module load intel impi netcdf netcdf-fortran phdf5
ulimit -s unlimited

iter=0
itermax=10
nprocs_hr=103

nts_hr=2880          # 10 days at deltaT=300

rootdir=/home/shoshi/MITgcm_c69j/lab_sea12/

# Observation datasets are defined ONLY in input_ad{hi,lo}/data.{obsfit,profiles,ecco}.
# This script reads the active (uncommented) names and never rewrites them; it
# stops if HR and LR disagree or a file is missing.
nml_str() { grep -E "^ *$2 *=" $1 | head -1 | sed -E "s/^[^=]*= *'([^']*)'.*/\1/"; }
obs_swot=$(nml_str ${rootdir}/input_adhi/data.obsfit   'obsfitFiles\(1\)')
obs_rads=$(nml_str ${rootdir}/input_adhi/data.obsfit   'obsfitFiles\(2\)')
obs_argo=$(nml_str ${rootdir}/input_adhi/data.profiles 'profilesfiles\(1\)')
sst_err_hr=$(nml_str ${rootdir}/input_adhi/data.ecco   'gencost_errfile\(4\)')
obsfit_name=${obs_swot}   # SWOT: checked against each staged data.obsfit below

#scratchdir=/scratch/shoshi/labsea_MG_12/assim_swot_HR_10days_sigmaL/
#scratchdir=/scratch/shoshi/labsea_MG_12/assim_swot_HR_10days_sigmaL_capped/
scratchdir=/scratch/shoshi/labsea_MG_12/assim_swot_HR_10days_sigmaL_capped_bnd3/
optimdir=${scratchdir}/OPTIM
builddir=${rootdir}/build_adhi_2lev_seaice_update_mpi

for d in ${rootdir} ${scratchdir} ${optimdir} ${builddir}; do
  if [ ! -d ${d} ]; then echo "FATAL: missing directory ${d}" >&2; exit 1; fi
done
if [ ! -x ${builddir}/mitgcmuv_ad ]; then
  echo "FATAL: no mitgcmuv_ad in ${builddir}" >&2; exit 1
fi
for f in ${rootdir}/input_binaries_hires/${obs_swot}.nc ${rootdir}/input_binaries_hires/${obs_rads}.nc \
         ${rootdir}/input_binaries_hires/${obs_argo}.nc ${rootdir}/input_binaries_hires/${sst_err_hr}; do
  if [ ! -f ${f} ]; then echo "FATAL: missing ${f}" >&2; exit 1; fi
done

while [ ! ${iter} -gt $itermax ]; do

  ext2=$(printf "%04d" $iter)
  workdir_hi=${scratchdir}/run_adhi_it${ext2}
  mkdir -p $workdir_hi
  cd $workdir_hi || exit 1

  # iter=0 on purpose: link_hires.sh's iter>0 branch is the multi-grid path.
  # The new control comes from OPTIM and is unpacked by the model.
  ${rootdir}/link_hires.sh 0 $ext2 $scratchdir $builddir

  #--- namelist overrides ---------------------------------------------------
  if [ ${iter} -eq 0 ]; then
    sed -i -e 's/^ *doInitXX *=.*/ doInitXX = .TRUE.,/g' data.ctrl
  else
    sed -i -e 's/^ *doInitXX *=.*/ doInitXX = .FALSE.,/g' data.ctrl
  fi
  sed -i -e 's/^ *doMainPack *=.*/ doMainPack = .TRUE.,/g' data.ctrl
  sed -i -e 's/^ *doMainUnpack *=.*/ doMainUnpack = .TRUE.,/g' data.ctrl

  # SWOT (sigmaL) is the only nonzero multiplier anywhere
  sed -i -e 's/^ *mult_obsfit(1) *=.*/ mult_obsfit(1) = 1.0,/g' data.obsfit
  sed -i -e 's/^ *mult_obsfit(2) *=.*/ mult_obsfit(2) = 0.0,/g' data.obsfit
  sed -i -e 's/^ *mult_profiles(1,1) *=.*/ mult_profiles(1,1)   = 0.,/g' data.profiles
  sed -i -e 's/^ *mult_profiles(1,2) *=.*/ mult_profiles(1,2)   = 0.,/g' data.profiles
  sed -i -e 's/^ *mult_profiles_mean(1) *=.*/ mult_profiles_mean(1)  = 0.,/g' data.profiles
  if ! grep -q "^ *obsfitFiles(1) *= *'${obsfit_name}'" data.obsfit; then
    echo "FATAL: data.obsfit does not point at ${obsfit_name}" >&2; exit 1
  fi

  # 10-day window
  sed -i -e "s/^ *nTimeSteps *=.*/ nTimeSteps=${nts_hr},/g" data
  sed -i -e "s/^ *nIter0 *=.*/ nIter0=1,/g" data   # pickup*.0000000001

  # single resolution -> no tape coarsening
  sed -i -e 's/^ *MSfacX *=.*/ MSfacX = 1,/g' data.autodiff
  sed -i -e 's/^ *MSfacY *=.*/ MSfacY = 1,/g' data.autodiff

  \rm -f data.optim
  cat > data.optim <<EOF
 &OPTIM
 optimcycle=${iter},
 /
EOF

  if [ ${iter} -gt 0 ]; then
    cp ${optimdir}/ecco_ctrl_MIT_CE_000.opt${ext2} .
  fi

  \rm -f costfinal divided.ctrl
  \rm -f mitgcmuv*
  cp -f ${builddir}/mitgcmuv_ad ./
  cp -f ${builddir}/Makefile ./

  #--- forward + divided adjoint -------------------------------------------
  date > run.MITGCM.timing
  mpiexec -np ${nprocs_hr} ./mitgcmuv_ad > stdout_fwd    # cost + tapes
  date >> run.MITGCM.timing
  mpiexec -np ${nprocs_hr} ./mitgcmuv_ad > stdout_adj1   # creates "377  376"
  sed -i 's/376/0/g' divided.ctrl                        # -> "377  0"
  mpiexec -np ${nprocs_hr} ./mitgcmuv_ad > stdout_adj2   # remaining levels
  date >> run.MITGCM.timing

  if [ ! -f ${workdir_hi}/ecco_cost_MIT_CE_000.opt${ext2} ]; then
    echo "FATAL: iter ${iter} produced no gradient file; stopping" >&2; exit 1
  fi

  #--- OPTIM ---------------------------------------------------------------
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

  mv -f data.optim data.optim_bk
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

  let iter=iter+1
done

echo "DONE"
