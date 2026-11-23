#!/bin/bash
#$ -N rd25_merge
#$ -cwd
#$ -l h_rt=12:00:00
#$ -l h_vmem=16G

set -euo pipefail

if [[ $# -ne 1 ]]; then
  echo "Usage: qsub $0 <campaign-directory>" >&2
  exit 2
fi

campaign=$(readlink -f "$1")
user_home="/home/${USER}"
repository="${user_home}/DUNE-light-sim-stand-geo"
merge_dir="${campaign}/merge"
file_list="${campaign}/completed_root_files.txt"
partial_output="${merge_dir}/radial_supplement.partial.root"
final_output="${merge_dir}/radial_supplement.root"
setup_script="${user_home}/setup/dune_light_sim_v10_16_00d00_setup.sh"
apptainer="/cvmfs/oasis.opensciencegrid.org/mis/apptainer/current/bin/apptainer"
container_image="/cvmfs/singularity.opensciencegrid.org/fermilab/fnal-dev-sl7:latest"

if [[ ! -s "$file_list" ]]; then
  echo "Missing or empty input list: ${file_list}" >&2
  exit 2
fi

if [[ -e "$final_output" ]]; then
  echo "Refusing to overwrite completed supplement: ${final_output}" >&2
  exit 2
fi

mkdir -p "$merge_dir"
file_count=$(wc -l < "$file_list")
echo "Merging ${file_count} raw ROOT files"
echo "Campaign: ${campaign}"
echo "Temporary output: ${partial_output}"

"$apptainer" exec --cleanenv \
  -B "/cvmfs,${user_home},${campaign},/opt,/run/user,/etc/hostname,/etc/hosts,/etc/krb5.conf" \
  "$container_image" /bin/bash -lc \
  "source '${setup_script}'; \
   set -e; \
   cd '${repository}/merge_eddie'; \
   make clean; \
   CHANNEL_NUMBER=6000 make; \
   bin/FastOpticalMerge '${file_list}' '${partial_output}'"

mv "$partial_output" "$final_output"
touch "${merge_dir}/MERGE_SUCCESS"
echo "Merge complete: ${final_output}"
