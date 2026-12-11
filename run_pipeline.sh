#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
[[ ! -f .rc5_reuse ]] || { echo "This directory reuses previous results; run Upgrade.sh, not the full workflow." >&2; exit 1; }
# ZIP timestamps are local-time fields; normalize only bundled inputs if
# an extraction/copy placed them ahead of the current system clock.
python - <<'PY_TIME'
import os, time
from pathlib import Path
now = time.time()
files = [Path("config.yaml"), Path("Run.sh"), Path("run_pipeline.sh")]
for folder in ("workflow", "references"):
    files.extend(p for p in Path(folder).rglob("*") if p.is_file() and "__pycache__" not in p.parts)
for path in files:
    if path.is_file() and not path.is_symlink():
        st = path.stat()
        if st.st_mtime > now:
            os.utime(path, (st.st_atime, now - 2))
            print(f"Normalized future package timestamp: {path}")
PY_TIME
exec snakemake --snakefile workflow/Snakefile --cores "${CORES:-4}" --rerun-incomplete "$@"
