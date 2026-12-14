#!/usr/bin/env bash
set -euo pipefail

# Create the isolated Deblur environment.
conda env create -f part_3/environment/deblur-environment.yml

echo "Deblur environment created successfully."
echo "Activate it with: conda activate deblurenv"
