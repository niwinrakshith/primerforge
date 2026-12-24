#!/usr/bin/env bash
# PrimerForge one-click launcher. Double-click this file (Mac), or run it.
# First run sets everything up; after that it just starts the app.
cd "$(dirname "$0")" || exit 1
ENV_NAME="${PRIMERFORGE_ENV:-primerforge}"
PORT="${PRIMERFORGE_PORT:-8501}"

echo "PrimerForge"
echo

# find conda in the usual places
if ! command -v conda >/dev/null 2>&1; then
  for c in "$HOME/miniforge3" "$HOME/mambaforge" "$HOME/miniconda3" \
           "$HOME/anaconda3" "/opt/homebrew/Caskroom/miniforge/base" \
           "/opt/miniconda3"; do
    if [ -f "$c/etc/profile.d/conda.sh" ]; then . "$c/etc/profile.d/conda.sh"; break; fi
  done
fi
if ! command -v conda >/dev/null 2>&1; then
  echo "conda was not found. Install Miniforge first:"
  echo "  https://github.com/conda-forge/miniforge"
  read -r -p "Press Enter to close." _; exit 1
fi
eval "$(conda shell.bash hook)"

# first run: build the environment
if ! conda env list | grep -qE "^${ENV_NAME}[[:space:]]"; then
  echo "First run: setting up (a few minutes, once)."
  bash setup.sh "$ENV_NAME" || { read -r -p "Setup failed. Press Enter." _; exit 1; }
fi
conda activate "$ENV_NAME" || exit 1

# pick up the latest code if this is a git copy and the network is there
if [ -d .git ]; then
  git pull --ff-only >/dev/null 2>&1 && echo "Code is up to date." || echo "(could not update, using what is here)"
fi

# keep the Python packages in step with requirements.txt
pip install -q -r requirements.txt >/dev/null 2>&1

# already running? just open it
if curl -s -o /dev/null "http://localhost:${PORT}"; then
  echo "PrimerForge is already running."
else
  echo "Starting on http://localhost:${PORT}  (close this window to stop it)"
  ( sleep 3; (open "http://localhost:${PORT}" 2>/dev/null || xdg-open "http://localhost:${PORT}" 2>/dev/null) ) &
  streamlit run app.py --server.port "${PORT}" --server.headless true
fi
