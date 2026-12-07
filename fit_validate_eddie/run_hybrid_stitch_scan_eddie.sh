#!/bin/bash
#$ -N rd25_scan
#$ -cwd
#$ -l h_rt=04:00:00
#$ -l h_vmem=16G

set -euo pipefail

if [[ $# -ne 3 ]]; then
  echo "Usage: qsub $0 <parameters.txt> <source-population.csv> <output-directory>" >&2
  exit 2
fi

user_home="/home/${USER}"
repository="${user_home}/DUNE-light-sim-stand-geo"
fit_dir="${repository}/fit_validate_eddie"
parameters="$1"
source_csv="$2"
output_dir="$3"
setup_script="${user_home}/setup/dune_light_sim_v10_16_00d00_setup.sh"
apptainer="/cvmfs/oasis.opensciencegrid.org/mis/apptainer/current/bin/apptainer"
container_image="/cvmfs/singularity.opensciencegrid.org/fermilab/fnal-dev-sl7:latest"

for input_file in "$parameters" "$source_csv"; do
  if [[ ! -s "$input_file" ]]; then
    echo "Missing or empty input file: ${input_file}" >&2
    exit 2
  fi
done

success_marker="${output_dir}/SCAN_SUCCESS"
scan_log="${output_dir}/hybrid_stitch_scan.log"

if [[ -e "$success_marker" ]]; then
  echo "Refusing to overwrite completed scan: ${success_marker}" >&2
  exit 2
fi

rm -rf "$output_dir"
mkdir -p "$output_dir"

echo "Hybrid parameters: ${parameters}"
echo "Source grid: ${source_csv}"
echo "Scan output: ${output_dir}"
echo "Detailed log: ${scan_log}"

"$apptainer" exec --cleanenv \
  -B "/cvmfs,${user_home},/opt,/run/user,/etc/hostname,/etc/hosts,/etc/krb5.conf" \
  "$container_image" /bin/bash -lc '
    set -euo pipefail
    source "$1"
    cd "$2"
    python3 scripts/hybrid_stitch_scan.py \
      --parameters "$3" \
      --window-cm 600 \
      --step-cm 2 \
      --full-source-grid \
      --source-grid-csv "$4" \
      --xy-region-plots \
      --output-dir "$5"
    python3 scripts/xy_stitch_mismatch_table.py \
      "$5/xy_regions/xy_region_stitch_scans.csv"
  ' bash "$setup_script" "$fit_dir" "$parameters" "$source_csv" "$output_dir" \
  > "$scan_log" 2>&1

touch "$success_marker"
echo "Hybrid stitch scan complete: ${output_dir}"
