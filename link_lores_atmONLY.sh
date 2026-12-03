#!/bin/bash
# rootdir / runsroot come from the shared per-machine config.
# Override the machine with: export LABSEA_MACHINE=sverdrup|stampede3|pfe
source "$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")/machine_config.sh"

iter=$1
dirhires=$2
scratchdir=$3
builddir=$4

mkdir -p ./diags/

#--- 6. NAMELISTS ---------
#ln -s ${rootdir}/input_cal/* .
cp ${rootdir}/input_adlo/* .
ln -s ${rootdir}/input_binaries_lores/bathy_cleaned_96x120.bin .
ln -s ${rootdir}/input_binaries_lores/LevCli_temp_120x96_linearv3_smooth.labsea1979 .
ln -s ${rootdir}/input_binaries_lores/LevCli_salt_120x96_linearv3_smooth.labsea1979 .
ln -s ${rootdir}/input_binaries_lores/viscd_*bottom_topo*.bin .
ln -s ${rootdir}/input_binaries_lores/viscz_*bottom_topo*.bin .
ln -s ${rootdir}/input_binaries_lores/xx_diffkr_effective_it4_r4.bin .
ln -s ${rootdir}/input_binaries_exf/* .
ln -s ${rootdir}/input_binaries_hires/ones_64b.bin .
ln -s ${rootdir}/input_binaries_hires/ARGO_WO_2024_PFL_D_labsea_splitcost.nc .
ln -s ${rootdir}/input_binaries_hires/swot*.nc .
ln -s ${rootdir}/input_binaries_hires/rads_20240101_20240308.nc .
ln -s ${rootdir}/input_binaries_hires/rads*.nc .
ln -s ${rootdir}/input_binaries_lores/rads_*_v2_2024* .
ln -s ${rootdir}/input_binaries_lores/rads_j3_ssh_labsea_96x120_2024 .
ln -s ${rootdir}/input_binaries_lores/rads_6a_ssh_labsea_96x120_2024 .
ln -s ${rootdir}/input_binaries_lores/rads_3a_ssh_labsea_96x120_2024 .
ln -s ${rootdir}/input_binaries_lores/rads_j3_err_20240104_63d_96x120.bin .
ln -s ${rootdir}/input_binaries_lores/rads_6a_err_20240104_63d_96x120.bin .
ln -s ${rootdir}/input_binaries_lores/rads_3a_err_20240104_63d_96x120.bin .
ln -s ${rootdir}/input_weights_lores/*_jra3q_weights_Jan2024_64b_SMOOTHED_removeboundary.bin .
ln -s ${rootdir}/input_binaries_lores/rads_j3_labsea_96x120_v2_2024 .
ln -s ${rootdir}/input_binaries_lores/slaerr_03m.bin .
ln -s ${rootdir}/input_binaries_lores/REMSS_MWIROI_v5p1_daily_lr_2024 .
ln -s ${rootdir}/input_binaries_lores/REMSS_MWIROI_err_v5p1_mean_20240104_63d_lr .
ln -s ${rootdir}/input_weights_lores/*fromASTE_*.bin .
#cp ${runsroot}/run_lo_1yr_jra3q_B/pickup_seaice.0000025920.meta pickup_seaice.0000000001.meta
#cp ${runsroot}/run_lo_1yr_jra3q_B/pickup_seaice.0000025920.data pickup_seaice.0000000001.data
#cp ${runsroot}/run_lo_1yr_jra3q_B/pickup.0000025920.meta pickup.0000000001.meta
#cp ${runsroot}/run_lo_1yr_jra3q_B/pickup.0000025920.data pickup.0000000001.data
#cp ${rootdir}/input_binaries_lores/pickup_seaice.0000025920.meta pickup_seaice.0000000001.meta
#cp ${rootdir}/input_binaries_lores/pickup_seaice.0000025920.data pickup_seaice.0000000001.data
#cp ${rootdir}/input_binaries_lores/pickup.0000025920.meta pickup.0000000001.meta
#cp ${rootdir}/input_binaries_lores/pickup.0000025920.data pickup.0000000001.data

cp ${runsroot}/assim_swot_MG/run_adlo_it0004_1ts_FWD/pickup_seaice.0000000002.meta pickup_seaice.0000000001.meta
cp ${runsroot}/assim_swot_MG/run_adlo_it0004_1ts_FWD/pickup_seaice.0000000002.data pickup_seaice.0000000001.data
cp ${runsroot}/assim_swot_MG/run_adlo_it0004_1ts_FWD/pickup.0000000002.meta pickup.0000000001.meta
cp ${runsroot}/assim_swot_MG/run_adlo_it0004_1ts_FWD/pickup.0000000002.data pickup.0000000001.data
labsea_link_jra3q ./jra3q
rm data.diagnostics
cp ${rootdir}/input_adhi/data.diagnostics .

## for atm only
rm data
rm data.ctrl

mv data_atmONLY data
mv data.ctrl_atmONLY data.ctrl

if [ -f "$dirhires/costfinal_lo" ]; then
    cp "$dirhires/costfinal_lo" ./costfinal
else
    cp "$dirhires/costfinal" ./costfinal
fi
mkdir profiles/
cp -r $dirhires/obs_LR_equi/* ./
cp -r $dirhires/prof_LR_equi/* ./profiles/


#tapes:
rm -rf ./tapes
cp -r $dirhires/tapes ./

##--- 5. linking xx_ fields ------
if [ ${iter} -lt 1 ]; then
  sed -i -e 's/'"doinitxx = .TRUE."'/'"doinitxx = .FALSE."'/g' data.ctrl
  sed -i -e 's/'"doInitXX = .TRUE."'/'"doInitXX = .FALSE."'/g' data.ctrl
  sed -i -e 's/'"doMainPack = .FALSE."'/'"doMainPack = .TRUE."'/g' data.ctrl
  sed -i -e 's/'"doMainUnpack = .TRUE."'/'"doMainUnpack = .FALSE."'/g' data.ctrl
else
  sed -i -e 's/'"doinitxx = .TRUE."'/'"doinitxx = .FALSE."'/g' data.ctrl
  sed -i -e 's/'"doInitXX = .TRUE."'/'"doInitXX = .FALSE."'/g' data.ctrl
  sed -i -e 's/'"doMainPack = .FALSE."'/'"doMainPack = .TRUE."'/g' data.ctrl
  sed -i -e 's/'"doMainUnpack = .FALSE."'/'"doMainUnpack = .FALSE."'/g' data.ctrl
fi
#--- 10. (re)set optimcycle --------------------

\rm data.optim
cat > data.optim <<EOF
 &OPTIM
 optimcycle=${iter},
 /
EOF

#--- 7. executable --------
cp -p ${builddir}/mitgcmuv_ad .


