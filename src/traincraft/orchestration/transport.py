"""Local-or-SSH command transport for the Slurm executor.

One tiny seam decides *where* scheduler commands and file copies run: on this
machine (login-node deployment, ``host=None``) or on a cluster's login node
reached through an SSH alias from ``~/.ssh/config``. Everything above it —
rendering, submission, polling — is transport-agnostic, which is also the
seam a future multi-cluster router will use (one Transport per cluster).

SSH calls are strictly non-interactive (``BatchMode=yes``): a missing key or
expired credential fails fast instead of hanging on a prompt. Connection
multiplexing (ControlMaster/ControlPersist) is the alias's business in
``~/.ssh/config``, not ours.
"""

from __future__ import annotations

import shlex
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path

_SSH_OPTS = ["-o", "BatchMode=yes", "-o", "ConnectTimeout=10"]


@dataclass(frozen=True)
class Transport:
    """Run commands and copy files either locally or on ``host`` over SSH."""

    host: str | None = None  # SSH alias; None = run everything locally

    def run(self, args: list[str], *, check: bool = True) -> subprocess.CompletedProcess:
        """Run an argv (no shell). Remote: ``ssh <host> -- <quoted argv>``."""
        if self.host is None:
            cmd = args
        else:
            cmd = ["ssh", *_SSH_OPTS, self.host, "--", shlex.join(args)]
        return subprocess.run(cmd, capture_output=True, text=True, check=check)

    def shell(self, script: str, *, check: bool = True) -> subprocess.CompletedProcess:
        """Run a shell snippet through a login shell ($VAR expansion, globs)."""
        if self.host is None:
            cmd = ["bash", "-lc", script]
        else:
            cmd = ["ssh", *_SSH_OPTS, self.host, "--", f"bash -lc {shlex.quote(script)}"]
        return subprocess.run(cmd, capture_output=True, text=True, check=check)

    def push(self, local: Path | str, remote: str) -> None:
        """Copy a local file to ``remote`` (a path on the transport's side)."""
        if self.host is None:
            if str(local) != remote:
                shutil.copyfile(local, remote)
            return
        subprocess.run(
            ["scp", "-q", *_SSH_OPTS, str(local), f"{self.host}:{remote}"],
            capture_output=True, text=True, check=True,
        )

    def pull(self, remote: str, local: Path | str) -> bool:
        """Copy ``remote`` back to a local path; False if the file is missing."""
        if self.host is None:
            if not Path(remote).is_file():
                return False
            if str(local) != remote:
                shutil.copyfile(remote, local)
            return True
        res = subprocess.run(
            ["scp", "-q", *_SSH_OPTS, f"{self.host}:{remote}", str(local)],
            capture_output=True, text=True, check=False,
        )
        return res.returncode == 0


def transport_for(slurm_cfg) -> Transport:
    """The transport a ``[orchestration.slurm]`` config asks for."""
    return Transport(host=getattr(slurm_cfg, "host", None))
