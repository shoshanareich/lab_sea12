#!/bin/bash
#PBS -q long
#PBS -l select=3:ncpus=40:model=sky_ele
#PBS -l walltime=120:00:00
#PBS -N HRspinup
#PBS -j oe
#PBS -W umask=33
#PBS -m bea
# ---------------------------------------------------------------------------
# submit_HR_spinup.sh -- 20-year high-res forward spinup on pfe
#
#   * cold start from LevCli T/S, ocean at rest, no sea ice
#   * forcing: JRA3Q 2024 repeated (repeatPeriod = 366 d, leap year)
#   * permanent pickups every 365.25 d; rolling ckptA/B every model month
#   * monthly-mean diagnostics for EKE, SSH variance and T/S drift
#
# Submit from the repo root (PBS spools the script, so it locates the repo
# through LABSEA_ROOT or PBS_O_WORKDIR):
#     cd /nobackup/sreich/MITgcm_c69j/lab_sea12 && qsub submit_HR_spinup.sh
#
# Each job runs up to ${years_per_job} model years in one mitgcmuv call,
# then resubmits itself from the newest yearly pickup until ${nyears} are
# done. Rerunning after a crash also resumes from the newest yearly pickup.
# Turn off chaining with:  qsub -v RESUBMIT=false submit_HR_spinup.sh
# ---------------------------------------------------------------------------

repo="${LABSEA_ROOT:-${PBS_O_WORKDIR:-$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")}}"
if [ ! -f "${repo}/machine_config.sh" ]; then
  echo "submit_HR_spinup.sh: cannot find machine_config.sh in ${repo}" >&2
  echo "  qsub from the repo root, or pass -v LABSEA_ROOT=<checkout>." >&2
  exit 1
fi
source "${repo}/machine_config.sh"
labsea_load_modules

#---- set variables ------
# nprocs_hr defaults to 103 in machine_config.sh (32x32 tiles - blankList)

nyears=20
years_per_job=5               # ~0.7 s/step with the _ad build -> ~20 h/yr;
                              # 5 yr must fit in the 120 h walltime
deltaT=300
secs_per_year=31557600        # 365.25 d
secs_per_month=2629800        # 365.25 d / 12, so 12 averages tile each year
steps_per_year=$(( secs_per_year / deltaT ))    # 105192
total_steps=$(( nyears * steps_per_year ))      # 2103840

RESUBMIT=${RESUBMIT:-true}

jobfile=submit_HR_spinup.sh

#--- set dir ------------
builddir=${rootdir}/build_hi_fwd_32x32_mpi
workdir_hi=${runsroot}/run_hi_spinup_20yrs

mkdir -p ${workdir_hi}
cd ${workdir_hi}

#--- find restart point ------
# Only permanent (yearly) pickups count; ckptA/B are for manual recovery.
niter0=0
for f in pickup.[0-9]*.data; do
  [ -e "$f" ] || continue
  it=$(echo $f | sed 's/pickup\.0*\([0-9][0-9]*\)\.data/\1/')
  if [ $(( it % steps_per_year )) -eq 0 ] && [ ${it} -gt ${niter0} ] \
     && [ -e pickup_seaice.$(printf "%010d" ${it}).data ]; then
    niter0=${it}
  fi
done

if [ ${niter0} -ge ${total_steps} ]; then
  echo "spinup already complete: niter0=${niter0} >= ${total_steps}"
  exit 0
fi

#--- 1. stage inputs (first job only) ---------
if [ ${niter0} -eq 0 ]; then
  # link_hires.sh keeps the input file list current with the optimization
  # runs. Called with iter=0; it also tries to copy mitgcmuv_ad, which the
  # forward build does not have -- that cp error is harmless.
  ${rootdir}/link_hires.sh 0 0000 ${workdir_hi} ${builddir}

  # cold start: drop the assimilation pickups link_hires.sh copied in
  \rm -f pickup.0000000001.* pickup_seaice.0000000001.*

  # forward-only packages (no ecco/profiles/obsfit/smooth/ctrl)
  cp -f data.pkg_spinup data.pkg

  # repeat the 2024 forcing year instead of looking for jra3q_*_2025
  sed -i -e 's/useExfYearlyFields= .TRUE.,/useExfYearlyFields= .FALSE.,\n repeatPeriod      = 31622400.0,/' data.exf
  sed -i -e "s|'jra3q/\(jra3q_[A-Za-z0-9_]*\)'|'jra3q/\1_2024'|" data.exf

  # monthly means: EKE = 0.5*(<u^2>-<u>^2 + <v^2>-<v>^2), SSH variance, T/S
  cat > data.diagnostics <<EOF
 &diagnostics_list
   dumpAtLast = .FALSE.,
#--- velocity and its square, for EKE
  frequency(1) = ${secs_per_month}.,
   fields(1:4,1) = 'UVEL    ','VVEL    ','UVELSQ  ','VVELSQ  ',
   filename(1) = 'diags/vel_3d_mon',
#--- temperature and salinity drift
  frequency(2) = ${secs_per_month}.,
   fields(1:2,2) = 'THETA   ','SALT    ',
   filename(2) = 'diags/state_3d_mon',
#--- SSH mean and variance
  frequency(3) = ${secs_per_month}.,
   fields(1:2,3) = 'ETAN    ','ETANSQ  ',
   filename(3) = 'diags/state_2d_mon',
 /
 &DIAG_STATIS_PARMS
 /
EOF
fi

#--- 2. per-job time stepping ---------
nsteps=$(( years_per_job * steps_per_year ))
if [ $(( niter0 + nsteps )) -gt ${total_steps} ]; then
  nsteps=$(( total_steps - niter0 ))
fi
niter_end=$(( niter0 + nsteps ))

sed -i -e "s/^ nIter0=.*/ nIter0=${niter0},/" \
       -e "s/^ nTimeSteps=.*/ nTimeSteps=${nsteps},/" \
       -e "s/^ pChkptFreq=.*/ pChkptFreq=${secs_per_year}.,/" \
       -e "s/^ chkptFreq=.*/ chkptFreq=${secs_per_month}.,/" data

# fail loudly rather than run 100 h with the wrong settings
for check in "^ nIter0=${niter0}," "^ nTimeSteps=${nsteps}," \
             "^ pChkptFreq=${secs_per_year}\.," "^ chkptFreq=${secs_per_month}\.," \
             "^ deltaT=${deltaT}\.0,"; do
  grep -q "${check}" data || { echo "data: missing '${check}'" >&2; exit 1; }
done
for check in "useExfYearlyFields= .FALSE.," "repeatPeriod      = 31622400.0," \
             "'jra3q/jra3q_u10m_2024'"; do
  grep -qF "${check}" data.exf || { echo "data.exf: missing '${check}'" >&2; exit 1; }
done

echo "spinup: years $(( niter0 / steps_per_year )) -> $(( niter_end / steps_per_year )) of ${nyears}"
echo "        nIter0=${niter0} nTimeSteps=${nsteps}"

#--- 3. executable --------
\rm -f mitgcmuv*
cp -p ${builddir}/mitgcmuv .

#--- 4. run --------
set -x
date > run.MITGCM.timing
labsea_run ${nprocs_hr} ./mitgcmuv > stdout
date >> run.MITGCM.timing
set +x

# keep each job's logs; MITgcm overwrites STDOUT.* on every run
mkdir -p logs
ext=$(printf "%010d" ${niter0})
cp -p STDOUT.0000 logs/STDOUT.0000.it${ext}
cp -p stdout logs/stdout.it${ext}
cp -p run.MITGCM.timing logs/run.MITGCM.timing.it${ext}

#--- 5. chain the next job ---------
end_ext=$(printf "%010d" ${niter_end})
if [ ! -e pickup.${end_ext}.data ] || [ ! -e pickup_seaice.${end_ext}.data ]; then
  echo "no pickup at ${niter_end}: run did not finish, not resubmitting" >&2
  exit 1
fi
if [ ${niter_end} -lt ${total_steps} ] && [ "${RESUBMIT}" = "true" ]; then
  cd ${rootdir}
  qsub -v LABSEA_ROOT=${rootdir},RESUBMIT=${RESUBMIT} ${rootdir}/${jobfile}
fi
