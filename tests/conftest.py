"""Shared fixtures: a fake `ssh`/`scp`/`sbatch`/`sacct` toolchain on PATH.

The shims turn the whole remote-submission flow into a local one — `ssh host
-- cmd` executes `cmd` in a local shell (where `sbatch` resolves to the shim
again), `scp` becomes `cp` — so the executor's real code paths run end-to-end
against a tmp-path "cluster" with no scheduler or network anywhere.
"""

from __future__ import annotations

import os

import pytest

_SSH = """#!/usr/bin/env bash
# fake ssh: drop options and the host, run the command string locally
while [[ $# -gt 0 ]]; do
  case "$1" in
    -o) shift 2 ;;
    --) shift; break ;;
    -*) shift ;;
    *) shift ;;   # the host alias
  esac
done
exec bash -c "$*"
"""

_SCP = """#!/usr/bin/env bash
# fake scp: strip options and `host:` prefixes, then plain cp
args=()
while [[ $# -gt 0 ]]; do
  case "$1" in
    -o) shift 2 ;;
    -*) shift ;;
    *) args+=("$1"); shift ;;
  esac
done
exec cp "${args[0]#*:}" "${args[1]#*:}"
"""

_SBATCH = """#!/usr/bin/env bash
# fake sbatch: log argv, hand out sequential job ids
dir="$(cd "$(dirname "$0")" && pwd)"
printf '%s\\n' "$*" >> "$dir/sbatch.log"
n=$(( $(cat "$dir/sbatch.count" 2>/dev/null || echo 0) + 1 ))
echo "$n" > "$dir/sbatch.count"
echo "Submitted batch job $((1000 + n))"
"""

_SACCT = """#!/usr/bin/env bash
# fake sacct: log argv, replay whatever the test staged in sacct.out
dir="$(cd "$(dirname "$0")" && pwd)"
printf '%s\\n' "$*" >> "$dir/sacct.log"
cat "$dir/sacct.out" 2>/dev/null
exit 0
"""


@pytest.fixture
def fake_bin(tmp_path_factory, monkeypatch):
    """A dir of ssh/scp/sbatch/sacct shims, prepended to PATH.

    Returns the dir; tests read `sbatch.log`/`sacct.log` for the recorded
    argv and write `sacct.out` to stage poll responses.
    """
    bin_dir = tmp_path_factory.mktemp("fake_bin")
    for name, body in [("ssh", _SSH), ("scp", _SCP), ("sbatch", _SBATCH), ("sacct", _SACCT)]:
        shim = bin_dir / name
        shim.write_text(body)
        shim.chmod(0o755)
    monkeypatch.setenv("PATH", f"{bin_dir}{os.pathsep}{os.environ['PATH']}")
    return bin_dir
