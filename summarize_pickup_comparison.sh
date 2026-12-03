#!/bin/bash
# ---------------------------------------------------------------------------
# summarize_pickup_comparison.sh -- tabulate run_pickup_comparison.sh results
#
#     ./summarize_pickup_comparison.sh [scratchdir]
#
# Cost per observation (cost / number of obs) from costfunction0000, for each
# term whether or not its mult_* puts it in fc, and the in-window change of
# domain-mean theta, salt and KE from the STDOUT.0000 monitor (first -> last).
# ---------------------------------------------------------------------------

LABSEA_QUIET=1 source "$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")/machine_config.sh"
scratchdir=${1:-${runsroot}/pickup_comparison}

# cost/nobs for the costfunction line matching $2; "-" if absent or no obs
per_obs() {
  grep -F "$2" "$1" 2>/dev/null | head -1 | sed 's/D/E/g' |
    awk '{n=$NF; c=$(NF-1); if (n > 0) printf "%.3f", c/n; else printf "-"}'
}
# last-minus-first of a %MON field, printed with format $3
mon_change() {
  grep "%MON $2 " "$1" 2>/dev/null | awk -v fmt="${3:-%+.4f}" '{v[NR]=$NF} END {if (NR > 1) printf fmt, v[NR]-v[1]; else printf "-"}'
}

printf "%-10s %10s %10s %10s %10s %12s %10s %10s %10s\n" \
  case fc SWOT/obs RADS/obs ArgoT/obs ArgoS/obs dTheta dSalt dKE
for d in ${scratchdir}/*/; do
  c=$(basename ${d})
  cf=${d}/costfunction0000
  so=${d}/STDOUT.0000
  if [ ! -e ${cf} ]; then
    printf "%-10s %s\n" ${c} "(no costfunction0000 yet)"
    continue
  fi
  fc=$(grep '^ *fc' ${cf} | sed 's/D/E/g' | awk '{printf "%.4e", $3}')
  printf "%-10s %10s %10s %10s %10s %12s %10s %10s %10s\n" ${c} ${fc} \
    $(per_obs ${cf} 'swot_obsfit') $(per_obs ${cf} 'rads_') \
    $(per_obs ${cf} 'prof_T') $(per_obs ${cf} 'prof_S') \
    $(mon_change ${so} dynstat_theta_mean) $(mon_change ${so} dynstat_salt_mean) \
    $(mon_change ${so} ke_mean %+.2e)
done
