#!/bin/bash
#$ -N rd25_fit
#$ -cwd
#$ -l h_rt=12:00:00
#$ -l h_vmem=32G

set -euo pipefail

if [[ $# -ne 2 ]]; then
  echo "Usage: qsub $0 <combined-input.root> <result-directory>" >&2
  exit 2
fi

input_file=$(readlink -f "$1")
result_dir=$(readlink -m "$2")
user_home="/home/${USER}"
repository="${user_home}/DUNE-light-sim-stand-geo"
fit_dir="${repository}/fit_validate_eddie"
plots_dir="${result_dir}/plots_hybrid_dense_radial"
fit_log="${result_dir}/fit_validate_dense_radial.log"
success_marker="${result_dir}/FIT_SUCCESS"
setup_script="${user_home}/setup/dune_light_sim_v10_16_00d00_setup.sh"
apptainer="/cvmfs/oasis.opensciencegrid.org/mis/apptainer/current/bin/apptainer"
container_image="/cvmfs/singularity.opensciencegrid.org/fermilab/fnal-dev-sl7:latest"

if [[ ! -s "$input_file" ]]; then
  echo "Missing or empty input ROOT file: ${input_file}" >&2
  exit 2
fi

if [[ -e "$success_marker" ]]; then
  echo "Refusing to overwrite completed fit: ${success_marker}" >&2
  exit 2
fi

mkdir -p "$result_dir"
rm -rf "$plots_dir"
rm -f "$fit_log"

echo "Dense radial fit input: ${input_file}"
echo "Fit results: ${result_dir}"
echo "Plots: ${plots_dir}"
echo "Detailed log: ${fit_log}"

"$apptainer" exec --cleanenv \
  -B "/cvmfs,${user_home},/opt,/run/user,/etc/hostname,/etc/hosts,/etc/krb5.conf" \
  "$container_image" /bin/bash -lc \
  "source '${setup_script}'; \
   set -e; \
   cd '${fit_dir}'; \
   make clean; \
   make; \
   bin/FastOpticalFitValidate '${input_file}' '${plots_dir}' \
     > '${fit_log}' 2>&1"

touch "$success_marker"
echo "Dense radial fit complete: ${result_dir}"
