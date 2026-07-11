"""Transport: the local-or-SSH seam under the Slurm executor."""

from __future__ import annotations

import subprocess

import pytest

from traincraft.orchestration.transport import Transport, transport_for


def test_local_run_is_plain_subprocess():
    res = Transport().run(["echo", "hello world"])
    assert res.stdout.strip() == "hello world"


def test_local_shell_expands():
    res = Transport().shell("echo $((2 + 2))")
    assert res.stdout.strip() == "4"


def test_local_push_pull_roundtrip(tmp_path):
    src = tmp_path / "a.txt"
    src.write_text("payload")
    dst = tmp_path / "b.txt"
    Transport().push(src, str(dst))
    assert dst.read_text() == "payload"
    back = tmp_path / "c.txt"
    assert Transport().pull(str(dst), back) is True
    assert back.read_text() == "payload"
    assert Transport().pull(str(tmp_path / "missing"), back) is False


def test_remote_run_quotes_argv(fake_bin):
    t = Transport(host="cluster")
    res = t.run(["echo", "two words", "$HOME"])
    # shlex.join must keep "two words" one arg and $HOME literal remotely
    assert res.stdout.strip() == "two words $HOME"


def test_remote_shell_expands_on_the_remote_side(fake_bin, tmp_path):
    t = Transport(host="cluster")
    res = t.shell(f"V={tmp_path}; echo $V/run")
    assert res.stdout.strip() == f"{tmp_path}/run"


def test_remote_run_check_raises(fake_bin):
    t = Transport(host="cluster")
    with pytest.raises(subprocess.CalledProcessError):
        t.run(["false"])
    assert t.run(["false"], check=False).returncode != 0


def test_remote_push_pull(fake_bin, tmp_path):
    t = Transport(host="cluster")
    src = tmp_path / "in.txt"
    src.write_text("data")
    remote = tmp_path / "remote" / "in.txt"
    remote.parent.mkdir()
    t.push(src, str(remote))
    assert remote.read_text() == "data"
    back = tmp_path / "back.txt"
    assert t.pull(str(remote), back) is True
    assert back.read_text() == "data"
    assert t.pull(str(tmp_path / "remote" / "nope"), back) is False


def test_transport_for_reads_host():
    class Cfg:
        host = "leo"

    assert transport_for(Cfg()).host == "leo"
    assert transport_for(object()).host is None
