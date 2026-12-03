#!/bin/bash
#PBS -q long
#PBS -l select=1:ncpus=40:mpiprocs=40:model=sky_ele
#PBS -l walltime=24:00:00
#PBS -N LRspinup8y
#PBS -j oe
#PBS -W umask=33
#PBS -m bea
# ---------------------------------------------------------------------------
# submit_LR_spinup_8yrs_pfe.sh -- extend the low-res (1/3 deg, x1 visc) spinup
# from 1 to 8 years on pfe, for the year-6 and year-8 MG runs
# (submit_MG_10days_sigmaL_spinup{6,8}yrs_pfe.sh).
#
#   * continues run_lo_spinup_viscx1_bottomtopo_fromrest (sverdrup, Oct 8 v2)
#     from its 1-yr pickup 0000026298, so year 1 is the same state the
#     reference MG run (assim_swot_MG_10days_sigmaL) starts its LR adjoint from
#   * same namelists as that spinup: input_adlo/data_spinup with the x1 visc
#     files, data.pkg_spinup, data.cal_spinup (2024-01-01), and JRA3Q 2024
#     forcing re-linked under every later year name (useExfYearlyFields), as
#     submit_LR_spinup.sh did on sverdrup
#   * permanent pickups every 365.25 d = 26298 steps:
#       year 6 = 0000157788   year 8 = 0000210384
#   * monthly-mean diagnostics, same fields as the HR spinup
#
# Submit from the repo root:
#     cd /nobackup/sreich/MITgcm_c69j/lab_sea12 && qsub submit_LR_spinup_8yrs_pfe.sh
# Rerunning resumes from the newest yearly pickup.
# ---------------------------------------------------------------------------

repo="${LABSEA_ROOT:-${PBS_O_WORKDIR:-$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")}}"
if [ ! -f "${repo}/machine_config.sh" ]; then
  echo "submit_LR_spinup_8yrs_pfe.sh: cannot find machine_config.sh in ${repo}" >&2
  exit 1
fi
source "${repo}/machine_config.sh" || exit 1
labsea_load_modules

#---- set variables ------
visc=x1
nyears=8
deltaT=1200
secs_per_year=31557600        # 365.25 d
secs_per_month=2629800
steps_per_year=$(( secs_per_year / deltaT ))    # 26298
total_steps=$(( nyears * steps_per_year ))      # 210384

builddir=${rootdir}/build_lo_fwd_mpi            # forward build of code_adlo_2lev_seaice_update
spinup_1yr=${runsroot}/run_lo_spinup_visc${visc}_bottomtopo_fromrest
workdir_lo=${runsroot}/run_lo_spinup_visc${visc}_bottomtopo_${nyears}yrs

for f in ${builddir}/mitgcmuv ${spinup_1yr}/data \
         ${spinup_1yr}/pickup.0000026298.data ${spinup_1yr}/pickup_seaice.0000026298.data \
         ${rootdir}/input_binaries_lores/viscd_${visc}_bottom_topo.bin \
         ${rootdir}/input_binaries_lores/viscz_${visc}_bottom_topo.bin; do
  [ -f ${f} ] || { echo "FATAL: missing ${f}" >&2; exit 1; }
done

mkdir -p ${workdir_lo}
cd ${workdir_lo} || exit 1

#--- find restart point (yearly pickups only) ------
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
  echo "LR spinup already complete: niter0=${niter0} >= ${total_steps}"
  exit 0
fi

#--- 1. stage inputs (first job only) ---------
if [ ${niter0} -eq 0 ]; then
  mkdir -p diags
  cp ${rootdir}/input_adlo/* .
  ln -sf ${rootdir}/input_binaries_lores/bathy_cleaned_96x120.bin .
  ln -sf ${rootdir}/input_binaries_lores/LevCli_temp_120x96_linearv3_smooth.labsea1979 .
  ln -sf ${rootdir}/input_binaries_lores/LevCli_salt_120x96_linearv3_smooth.labsea1979 .
  ln -sf ${rootdir}/input_binaries_lores/viscd_${visc}_bottom_topo.bin .
  ln -sf ${rootdir}/input_binaries_lores/viscz_${visc}_bottom_topo.bin .
  ln -sf ${rootdir}/input_binaries_lores/diffkr_r4.bin .
  ln -sf ${rootdir}/input_binaries_exf/* .
  ln -sf ${rootdir}/input_binaries_hires/ones_64b.bin .
  # ctrl stays compiled in; stage every LR weight data.ctrl might name
  ln -sf ${rootdir}/input_weights_lores/*.bin .

  # JRA3Q 2024 under every year name the run will ask for
  labsea_link_jra3q ./jra3q_src
  mkdir -p jra3q
  for year in $(seq 2024 $(( 2024 + nyears + 1 ))); do
    for file in ./jra3q_src/jra3q_*_2024; do
      ln -sf "$(readlink -f ${file})" "./jra3q/$(basename "${file%_2024}_${year}")"
    done
  done

  sed -i -e 's/doinitxx = .FALSE./doinitxx = .TRUE./g' \
         -e 's/doInitXX = .FALSE./doInitXX = .TRUE./g' \
         -e 's/doMainPack = .FALSE./doMainPack = .TRUE./g' \
         -e 's/doMainUnpack = .TRUE./doMainUnpack = .FALSE./g' data.ctrl

  mv -f data_spinup data
  mv -f data.pkg_spinup data.pkg
  mv -f data.cal_spinup data.cal
  sed -i -e "s/^ *viscAHDfile *=.*/ viscAHDfile    ='viscd_${visc}_bottom_topo.bin',/" \
         -e "s/^ *viscAHZfile *=.*/ viscAHZfile    ='viscz_${visc}_bottom_topo.bin',/" data

  cat > data.optim <<EOF
 &OPTIM
 optimcycle=0,
 /
EOF

  cat > data.diagnostics <<EOF
 &diagnostics_list
   dumpAtLast = .FALSE.,
  frequency(1) = ${secs_per_month}.,
   fields(1:4,1) = 'UVEL    ','VVEL    ','UVELSQ  ','VVELSQ  ',
   filename(1) = 'diags/vel_3d_mon',
  frequency(2) = ${secs_per_month}.,
   fields(1:2,2) = 'THETA   ','SALT    ',
   filename(2) = 'diags/state_3d_mon',
  frequency(3) = ${secs_per_month}.,
   fields(1:2,3) = 'ETAN    ','ETANSQ  ',
   filename(3) = 'diags/state_2d_mon',
 /
 &DIAG_STATIS_PARMS
 /
EOF

  # continue from the 1-yr sverdrup pickup
  for p in pickup pickup_seaice; do
    for s in data meta; do
      cp -f ${spinup_1yr}/${p}.0000026298.${s} .
    done
  done
  niter0=26298
fi

# physics must be the 1-yr spinup's, or the MG phys_lines check will refuse it
phys_lines() { grep -vE '^ *#|^ *$' $1 | grep -vE '^ *(nIter0|nTimeSteps|pChkptFreq|chkptFreq|monitorFreq|adjMonitorFreq|adjDumpFreq|dumpFreq) *='; }
if ! diff <(phys_lines data) <(phys_lines ${spinup_1yr}/data) >&2; then
  echo "FATAL: data in ${workdir_lo} differs from ${spinup_1yr}/data" >&2; exit 1
fi

#--- 2. time stepping ---------
nsteps=$(( total_steps - niter0 ))
sed -i -e "s/^ *nIter0 *=.*/ nIter0=${niter0},/" \
       -e "s/^ *nTimeSteps *=.*/ nTimeSteps=${nsteps},/" \
       -e "s/^ *pChkptFreq *=.*/ pChkptFreq=${secs_per_year}.,/" \
       -e "s/^ *chkptFreq *=.*/ chkptFreq=${secs_per_month}.,/" data
for check in "^ nIter0=${niter0}," "^ nTimeSteps=${nsteps}," \
             "^ pChkptFreq=${secs_per_year}\.," "^ deltaT=${deltaT}\.0,"; do
  grep -q "${check}" data || { echo "data: missing '${check}'" >&2; exit 1; }
done
grep -q "useExfYearlyFields= .TRUE.," data.exf || { echo "data.exf: expected useExfYearlyFields=.TRUE." >&2; exit 1; }
[ -e jra3q/jra3q_u10m_$(( 2024 + nyears )) ] || { echo "jra3q links missing" >&2; exit 1; }

echo "LR spinup: years $(( niter0 / steps_per_year )) -> ${nyears}   nIter0=${niter0} nTimeSteps=${nsteps}"

#--- 3. run --------
\rm -f mitgcmuv*
cp -p ${builddir}/mitgcmuv .
date > run.MITGCM.timing
labsea_run ${nprocs_lr} ./mitgcmuv > stdout
date >> run.MITGCM.timing

mkdir -p logs
ext=$(printf "%010d" ${niter0})
cp -p STDOUT.0000 logs/STDOUT.0000.it${ext}
cp -p stdout logs/stdout.it${ext}

for y in 6 8; do
  it=$(printf "%010d" $(( y * steps_per_year )))
  [ -e pickup.${it}.data ] && [ -e pickup_seaice.${it}.data ] \
    && echo "year ${y} pickup: ${workdir_lo}/pickup.${it}" \
    || echo "WARNING: no year-${y} pickup ${it}" >&2
done
