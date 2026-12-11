#!/usr/bin/env bash
# PrimerForge setup. Run once:  bash setup.sh
set -euo pipefail

echo "PrimerForge setup"
echo

if ! command -v conda >/dev/null 2>&1; then
  echo "conda not found. Install Miniforge first:"
  echo "  https://github.com/conda-forge/miniforge"
  exit 1
fi

ENV_NAME="${1:-primerforge}"

if conda env list | grep -qE "^${ENV_NAME}\s"; then
  echo "environment '${ENV_NAME}' already exists, updating it"
else
  echo "creating environment '${ENV_NAME}'"
  conda create -y -n "${ENV_NAME}" python=3.11
fi

echo "installing blast and mafft from bioconda"
conda install -y -n "${ENV_NAME}" -c conda-forge -c bioconda blast mafft

echo "installing python packages"
conda run -n "${ENV_NAME}" pip install -r requirements.txt

echo
echo "Done."
echo
echo "Web app:"
echo "  conda activate ${ENV_NAME}"
echo "  streamlit run app.py"
echo
echo "Command line:"
echo "  python run.py --target \"Campylobacter jejuni\" --gene hipO --mode qpcr"
