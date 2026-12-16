#!/usr/bin/env bash
# FIG. S4: the four command-line panels, run with the sources of this checkout.
# Raw stdout+stderr of each command, its exit code and the TOML files it wrote go to raw/ next to this script.
# Usage: PYTHON=/path/to/python bash paper/jcp/figS4/make_figS4.sh
set -euo pipefail
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)
repo=$(cd "$here/../../.." && pwd -P)
python_bin=$(command -v "${PYTHON:-python3}")
python_bin="$(cd "$(dirname "$python_bin")" && pwd -P)/$(basename "$python_bin")"
work=$(mktemp -d "${TMPDIR:-/tmp}/kinstep-cli.XXXXXX")
trap 'rm -rf "$work"' EXIT
cd "$work"
mkdir raw
export PYTHONPATH="$repo" PYTHONDONTWRITEBYTECODE=1 PYTHONIOENCODING=utf-8
export KINSTEP_LANG=en LC_ALL=C.UTF-8 MPLCONFIGDIR="$work/.mpl" MPLBACKEND=Agg
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
kinstep() { "$python_bin" -m kinstep.cli "$@"; }

# Same populated ammonia example as 'kinstep new' without --template.
# Prepare it separately; the intentionally incomplete HER input stays untouched.
"$python_bin" - <<'PY'
from pathlib import Path
from kinstep.inputs import template
Path("ammonia.kinstep.toml").write_text(template("single"), encoding="utf-8")
PY
capture() {
    local panel=$1 expected=$2 status=0
    shift 2
    kinstep "$@" >"raw/$panel.txt" 2>&1 || status=$?
    printf '%s\t%s\n' "$panel" "$status" >>raw/exit-codes.tsv
    if [[ $status != "$expected" ]]; then
        printf 'Panel %s: exit code %s, expected %s\n' "$panel" "$status" "$expected" >&2
        cat "raw/$panel.txt" >&2
        return 1
    fi
}

capture a 0 new --template her
capture b 3 check her.kinstep.toml
capture c 0 ask "hydrogen evolution at pH 0, -0.1 V vs SHE, 25 C" --write request.kinstep.toml
capture d 0 run ammonia.kinstep.toml --drc --no-plot
cp her.kinstep.toml request.kinstep.toml ammonia.kinstep.toml raw/
rm -rf "$here/raw"
cp -r raw "$here/raw"
