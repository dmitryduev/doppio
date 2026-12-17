"""Exercise the FX entry point without a telescope data store."""

import importlib.metadata
import subprocess
from types import SimpleNamespace

import pytest

import doppio


@pytest.fixture
def cli(tmp_path):
    path = tmp_path / "fake doppio"
    path.write_text(
        "#!/usr/bin/env python3\n"
        "import json, sys\n"
        "print('progress', file=sys.stderr)\n"
        "if '--scan=fail' in sys.argv: sys.exit(17)\n"
        "print(json.dumps({'argv': sys.argv[1:]}))\n"
    )
    path.chmod(0o755)
    return path


def test_fx_wheel(cli, monkeypatch, capfd):
    def files(package):
        assert package == "vlbi"
        return [SimpleNamespace(name="doppio", locate=lambda: cli)]

    monkeypatch.setattr(importlib.metadata, "files", files)
    inputs = {"Sh:CH02": cli.parent / "a = b.vdif", "Dw": "$(ignored).vdif"}
    args = doppio.fx("--live", inputs, scan="--live", start="2018-06-10T04:49:56")["argv"]
    assert args[:2] == ["correlate", "fx"]
    assert args[2].endswith("/--live")
    assert "--scan=--live" in args and "--live" not in args
    assert [s for s in args if s.startswith("--input=")] == [
        f"--input=Sh:CH02={inputs['Sh:CH02']}",
        "--input=Dw=$(ignored).vdif",
    ]
    assert capfd.readouterr() == ("", "progress\n")


def test_fx_options_and_failure(cli):
    inputs = {"Cm": "cm.vdif", "De": "de.vdif"}
    args = doppio.fx(
        "n24l2.vix", inputs, scan="No0004", start="2024-05-23T12:41:47",
        del_dir=cli.parent, band="outer", cuda=0, zero_clock=True,
        live=True, events=cli.parent / "events.jsonl", binary=cli,
    )["argv"]
    assert {"--live", "--cuda=0", "--zero-clock", "--band=outer", f"--del-dir={cli.parent}",
            f"--events={cli.parent / 'events.jsonl'}"} <= set(args)
    with pytest.raises(subprocess.CalledProcessError) as exc:
        doppio.fx("n24l2.vix", inputs, scan="fail", start="2024-05-23T12:41:47", binary=cli)
    assert exc.value.returncode == 17
