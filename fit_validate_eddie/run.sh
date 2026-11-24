#!/bin/bash

set -euo pipefail

input_file=${1:-../merge_eddie/output.root}
output_dir=${2:-./plots_hybrid}

make
bin/FastOpticalFitValidate "$input_file" "$output_dir"
