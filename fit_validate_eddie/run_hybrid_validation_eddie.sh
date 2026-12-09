#!/bin/bash
#$ -N rd25_valid
#$ -cwd
#$ -l h_rt=04:00:00
#$ -l h_vmem=32G

set -euo pipefail

if [[ $# -ne 4 ]]; then
  echo "Usage: qsub $0 <input.root> <parameters.txt> <source-population.csv> <output-directory>" >&2
  exit 2
fi

user_home="/home/${USER}"
repository="${user_home}/DUNE-light-sim-stand-geo"
fit_dir="${repository}/fit_validate_eddie"
input_file="$1"
parameters="$2"
source_csv="$3"
output_dir="$4"
setup_script="${user_home}/setup/dune_light_sim_v10_16_00d00_setup.sh"
apptainer="/cvmfs/oasis.opensciencegrid.org/mis/apptainer/current/bin/apptainer"
container_image="/cvmfs/singularity.opensciencegrid.org/fermilab/fnal-dev-sl7:latest"

for required_file in "$input_file" "$parameters" "$source_csv"; do
  if [[ ! -s "$required_file" ]]; then
    echo "Missing or empty input file: ${required_file}" >&2
    exit 2
  fi
done

success_marker="${output_dir}/VALIDATION_SUCCESS"
validation_log="${output_dir}/hybrid_validation.log"

if [[ -e "$success_marker" ]]; then
  echo "Refusing to overwrite completed validation: ${success_marker}" >&2
  exit 2
fi

rm -rf "$output_dir"
mkdir -p "$output_dir"

echo "Validation input: ${input_file}"
echo "Hybrid parameters: ${parameters}"
echo "Source-level CSV: ${source_csv}"
echo "Validation output: ${output_dir}"
echo "Detailed log: ${validation_log}"

"$apptainer" exec --cleanenv \
  -B "/cvmfs,${user_home},/opt,/run/user,/etc/hostname,/etc/hosts,/etc/krb5.conf" \
  "$container_image" /bin/bash -lc '
    source "$1"
    set -euo pipefail
    cd "$2"
    python3 scripts/hybrid_validation_bias_vs_z.py \
      --input-csv "$5" \
      --output-dir "$6/source_bias_vs_z"
    make clean
    make
    bin/FastOpticalFitValidate --detector-z-validation \
      "$3" "$4" "$6/detector_bias_vs_z"
  ' bash "$setup_script" "$fit_dir" "$input_file" "$parameters" "$source_csv" "$output_dir" \
  > "$validation_log" 2>&1

touch "$success_marker"
echo "Hybrid validation complete: ${output_dir}"
