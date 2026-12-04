#!/bin/bash
set -o errexit

if [[ -z "${PYTHON:-}" ]]; then
  if command -v python >/dev/null 2>&1; then
    PYTHON="python"
  else
    PYTHON="python3"
  fi
fi

PYTHON_EXE="$("${PYTHON}" -c 'import sys; print(sys.executable)')"

"${PYTHON_EXE}" -m ruff check oncoref tests scripts/*cta*.py scripts/audit_other_*.py scripts/build_other_literature_report.py scripts/build_tissue_tier_report.py
"${PYTHON_EXE}" -m ruff format --check oncoref tests scripts/*cta*.py scripts/audit_other_*.py scripts/build_other_literature_report.py scripts/build_tissue_tier_report.py
"${PYTHON_EXE}" -m ty check --python "${PYTHON_EXE}" --error-on-warning
echo "All checks passed!"
