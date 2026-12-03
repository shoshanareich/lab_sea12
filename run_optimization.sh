#!/bin/bash -x
# ---------------------------------------------------------------------------
# run_optimization.sh
#
# Portable across sverdrup / stampede3 / pfe: every machine-specific path,
# module load, MPI launcher and conda activation comes from machine_config.sh.
# Override the detected machine with:
#     export LABSEA_MACHINE=sverdrup|stampede3|pfe
#
# Submit with the wrapper for your machine:
#     ./submit.sh run_optimization.sh          # detects machine, picks sbatch or qsub
# or run directly inside an existing allocation:
#     ./run_optimization.sh
# ---------------------------------------------------------------------------

source "$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")/machine_config.sh"
labsea_load_modules

#---- set variables ------
# nprocs_hr / nprocs_lr default to 103 / 16 in machine_config.sh.
# They follow SIZE.h + data.exch2 of the build, not the machine:
#   nprocs = (number of tiles) - (length of blankList)
# Override below only if you point builddir_* at a different tiling.

iter=2
itermax=10
costfactor=0.95

jobfile=run_optimization.bash

#--- set dir ------------
scratchdir=${runsroot}/assim_swot_MG

builddir_hi=${rootdir}/build_adhi_2lev_seaice_update_mpi
builddir_lo=${rootdir}/build_adlo_2lev_seaice_update_mpi
optimdir=${scratchdir}/OPTIM

# --- optim ---

while [ ! ${iter} -gt $itermax ]; do

  ext2=$(printf "%04d" $iter)

# --- 1.high-res forward run ---  
  
  workdir_hi=${scratchdir}/run_adhi_it${ext2}

  if [ ! -d $workdir_hi ]; then
    mkdir -p $workdir_hi;
  fi
  
  cd $workdir_hi
  
  # cp binaries into workdir_hi
  # change data.ctrl
  # cp xx_[ctrl] adjustments if iter > 0
  ${rootdir}/link_hires.sh $iter $ext2 $scratchdir $builddir_hi 

  #---  run  --------
  \rm -f mitgcmuv*
  cp -f ${builddir_hi}/mitgcmuv_ad ./
  cp -f ${builddir_hi}/Makefile ./
  
  set -x
  date > run.MITGCM.timing
  labsea_run ${nprocs_hr} ./mitgcmuv_ad > stdout
  date >> run.MITGCM.timing
  cd ..

# --- 2.low-res adjoint run ---
  
  workdir_lo=${scratchdir}/run_adlo_it${ext2}

  if [ ! -d $workdir_lo ]; then
    mkdir -p $workdir_lo;
  fi

  labsea_conda_activate
  # create low-res xx_[ctrl]
  python3 ${rootdir}/mappings/make_cost_cp_v2.py "$ext2" "" "$scratchdir" "False"
  ## profiles retiling 
  python3 ${rootdir}/mappings/make_obsfit_lr_tiles.py "$ext2" "" "$scratchdir" "swot_obsfit_cycles_9thru11_labsea_L3v3" 
  python3 ${rootdir}/mappings/make_obsfit_lr_tiles.py "$ext2" "" "$scratchdir" "rads_20240101_20240308" 
#  python3 ${rootdir}/mappings/make_prof_lr_tiles.py "$ext2" "" "$scratchdir" "swot_obsfit_cycles_9thru11_labsea_L3v3_PROFILES"
  python3 ${rootdir}/mappings/make_prof_lr_tiles.py "$ext2" "" "$scratchdir" "ARGO_WO_2024_PFL_D_labsea_splitcost"
  labsea_conda_deactivate

  cd $workdir_lo

  # cp binaries into workdir_lo
  # cp ONLINE low-res cost, misfit, barfiles, and xx_[ctrl]
  # create data.optim
  ${rootdir}/link_lores.sh $iter $workdir_hi $scratchdir $builddir_lo
  
  #---  run  --------
  \rm -f mitgcmuv*
  cp -f ${builddir_lo}/mitgcmuv_ad ./
  cp -f ${builddir_lo}/Makefile ./
  
  set -x
  date > run.MITGCM.timing
  labsea_run ${nprocs_lr} ./mitgcmuv_ad > stdout
  date >> run.MITGCM.timing

#  sed -i 's/61/0/g' divided.ctrl
  sed -i 's/376/0/g' divided.ctrl
  date > run.MITGCM.timing
  labsea_run ${nprocs_lr} ./mitgcmuv_ad > stdout
  date >> run.MITGCM.timing
  cd ..


# --- 3. OPTIM ----------------
  cd ${optimdir}
  #bash reset.bash
  cp ${workdir_lo}/ecco_cost_MIT_CE_000.opt${ext2} ${optimdir} 
  cp ${workdir_lo}/ecco_ctrl_MIT_CE_000.opt${ext2} ${optimdir} 
  cp ${workdir_lo}/data.ctrl ${optimdir} 
  cp -f ${workdir_lo}/costfinal ${optimdir}
#  cost=$(grep fc costfunction${ext2}  | sed 's/D/E/g' | awk '{printf "%14.12e", $3}')
#  costf=$(grep fc costfunction${ext2} | sed 's/D/E/g' | awk '{printf "%0.14f", $3}')
  echo "iter = $iter"
#  echo "cost = $cost"
  
#  costupdate=$(echo $costf*$costfactor | bc)
#  costnew=`echo $costupdate|awk '{printf "%14.12e\n", $costupdate}'`
#  echo "costnew = $costnew"

  # Warm-start m1qn3 whenever the previous iteration left an OPWARM file, so
  # the quasi-Newton memory carries across outer iterations.  OPWARM.opt<iter>
  # is NOT deleted here for the same reason.
  if [ -f ${optimdir}/OPWARM.opt${ext2} ]; then
    coldstart=".FALSE."
  else
    coldstart=".TRUE."
  fi

  mv data.optim data.optim_bk
  cat > data.optim <<EOF
    &OPTIM
    optimcycle=${iter},
    numiter=100,
    nfunc=9,
    dfminFrac=0.05,
#    fmin=${costnew},
    iprint=10,
    nupdate=4,
    /
    &M1QN3
    coldstart = ${coldstart},
    /
EOF

#  \rm OP*
  ./optim.x > opt_it${ext2}.txt

  dir_iter=${workdir_lo}/optim/+it${ext2}
  mkdir -p $dir_iter
  cp data.optim $dir_iter
  cp data.optim data.optim_${ext2}
  cp ecco_ctrl_MIT_CE_000.opt${ext2} $dir_iter
  cd ..

# --- 4. pack unpack -----------

  workdir_pup=${scratchdir}/run_adlo_packunpack

  if [ ! -d $workdir_pup ]; then
    mkdir -p $workdir_pup;
  fi

  cd $workdir_pup

  # cp ecco*ctrl*iter from optim 
  # change data.ctrl to unpack=TRUE
  # change data to run for 1 timestep
  # use lo build until figure out why we're not getting xx_[].effective
  # but it's only running the first chunk of the divided adjoint before automatically stopping 
  ${rootdir}/link_packunpack.sh $ext2 $workdir_pup $optimdir $builddir_lo $workdir_hi 

  #---  run  --------
  \rm -f mitgcmuv*
  cp -f ${builddir_lo}/mitgcmuv_ad ./
  cp -f ${builddir_lo}/Makefile ./
  
  set -x
  date > run.MITGCM.timing
  labsea_run ${nprocs_lr} ./mitgcmuv_ad > stdout #2>&1 &

#  # Get the PID of the executable
#  EXEC_PID=$!
#  
#  # Monitor the log file in a loop using grep
#  while true; do
#      if grep -q "time_tsnumber" STDOUT.0000; then
#          echo "Pattern found, killing executable."
#          kill $EXEC_PID
#          break
#      fi
#      sleep 1  # Wait for 1 second before checking again
#  done
#  
#  # Optionally, wait for the executable to finish if not killed
#  wait $EXEC_PID

  date >> run.MITGCM.timing
  
  cd ..

# --- 5. interpolate adjustments to high-res -----------
echo $(printf "%04d" $((iter+1)))  # "000$((iter+1))"
labsea_conda_activate
python3 ${rootdir}/mappings/interp_xx_lores_to_hires_itX_v2.py $(printf "%04d" $((iter+1))) $workdir_pup  #"000$((iter+1))" $interp_type
labsea_conda_deactivate

#  let iter=6
  let iter=iter+1
done

echo "DONE"
