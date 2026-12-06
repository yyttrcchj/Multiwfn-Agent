"""Tests for prompt-driven execution, timeout handling and provenance."""

from __future__ import annotations

import os
import sys
import time
from pathlib import Path

import pytest

from multiwfn_agent import runner


FAKE_DRIVER = r'''#!/usr/bin/env python3
import os, sys, time
print("Version 2026.12.3")
print("ENV", os.environ.get("OMP_NUM_THREADS"), os.environ.get("OMP_STACKSIZE"))
print("Main function menu")
answer = input()
if answer != "7":
    sys.exit(2)
print("Population analysis and atomic charges")
if input() != "11":
    sys.exit(3)
print("This task requests atomic densities")
if input() != "1":
    sys.exit(4)
print("Atomic dipole moment corrected (ADC) charges")
print("Atom:    1C   Corrected charge:   -0.023672  Before:    0.083965")
print("Atom:    2O   Corrected charge:    0.023671  Before:   -0.083967")
print("Summing up all corrected charges: 0.0")
print("Final atomic charges:")
print("Atom 1(C): -0.02367132")
print("Atom 2(O): 0.02367132")
print("Calculation took up 0 seconds wall clock time")
print("If outputting atom coordinates with charges")
if input() != "y":
    sys.exit(5)
open("fake.chg", "w").write("fake charges\n")
print("Population analysis and atomic charges")
if input() != "0":
    sys.exit(6)
print("Main function menu")
if input() != "q":
    sys.exit(7)
print("stderr evidence", file=sys.stderr)
'''


@pytest.fixture
def fake_multiwfn(tmp_path):
    binary = tmp_path / "Multiwfn_fake"
    binary.write_text(FAKE_DRIVER)
    binary.chmod(0o755)
    source = tmp_path / "input.fch"
    source.write_text("wavefunction fixture\n")
    return binary, source


def test_success_is_prompt_gated_and_has_evidence(fake_multiwfn, tmp_path):
    binary, source = fake_multiwfn
    result = runner.execute(str(source), "adch", {}, binary=str(binary), output_dir=str(tmp_path / "runs"))
    assert result["status"] == "success"
    assert result["exit_code"] == 0
    assert result["version"] == "2026.12.3"
    assert result["input_sha256"] == runner.sha256_file(source)
    assert result["settings_sha256"] == runner.sha256_file(Path(result["workdir"]) / "settings.ini")
    assert result["transcript"]["responses_sent"] == len(result["transcript"]["responses"])
    settings = (Path(result["workdir"]) / "settings.ini").read_text()
    assert "nthreads= 1" in settings and "isilent= 1" in settings
    assert (Path(result["workdir"]) / "fake.chg").is_file()
    assert any(item["kind"] == "charges" for item in result["artifacts"])
    assert all(Path(item["path"]).is_file() for item in result["artifacts"])
    assert result["elapsed_seconds"] >= 0
    assert result["command"][0] == str(binary)
    assert "ENV 1 256M" in Path(result["stdout_path"]).read_text()


def test_timeout_kills_process_group(tmp_path):
    # A child that would outlive its parent tests group cleanup, not just kill().
    driver = tmp_path / "stuck"
    driver.write_text(
        "#!/usr/bin/env python3\n"
        "import subprocess,time\n"
        "child = subprocess.Popen(['sleep','60'])\n"
        "open('child.pid', 'w').write(str(child.pid))\n"
        "print('Main function menu', flush=True)\n"
        "time.sleep(60)\n"
    )
    driver.chmod(0o755)
    source = tmp_path / "input.fch"
    source.write_text("fixture")
    started = time.monotonic()
    result = runner.execute(str(source), "adch", {}, binary=str(driver), timeout=0.4, output_dir=str(tmp_path / "runs"))
    assert result["status"] == "timeout"
    assert result["transcript"]["responses_sent"] == 1  # Main menu arrived; next prompt never did.
    assert time.monotonic() - started < 5
    assert Path(result["stdout_path"]).is_file()
    assert Path(result["stderr_path"]).is_file()
    child_pid = int((Path(result["workdir"]) / "child.pid").read_text())
    with pytest.raises(ProcessLookupError):
        os.kill(child_pid, 0)


def test_zero_exit_without_marker_is_error(fake_multiwfn, tmp_path):
    binary, source = fake_multiwfn
    binary.write_text("#!/usr/bin/env python3\nprint('Version 2026.12.3')\n")
    binary.chmod(0o755)
    result = runner.execute(str(source), "adch", {}, binary=str(binary), timeout=3, output_dir=str(tmp_path / "runs"))
    assert result["status"] == "error"
    assert result["exit_code"] == 0
    assert result["transcript"]["success_markers_verified"] is False


def test_invalid_arguments_and_isolated_runs(fake_multiwfn, tmp_path):
    binary, source = fake_multiwfn
    with pytest.raises(ValueError):
        runner.execute(str(source), "unknown", {}, binary=str(binary))
    with pytest.raises(ValueError):
        runner.execute(str(source), "esp", {"grid_spacing_bohr": float("nan")}, binary=str(binary))
    with pytest.raises(ValueError):
        runner.execute(str(source), "adch", {}, threads=0, binary=str(binary))
    with pytest.raises(ValueError):
        runner.execute(str(source), "esp", {"grid_spacng": 0.2}, binary=str(binary))
    allowed = runner.execute(str(source), "adch", {"reporting": "summary"}, binary=str(binary), output_dir=str(tmp_path / "runs"))
    assert allowed["status"] == "success"
    first = runner.execute(str(source), "adch", {}, binary=str(binary), output_dir=str(tmp_path / "runs"))
    second = runner.execute(str(source), "adch", {}, binary=str(binary), output_dir=str(tmp_path / "runs"))
    assert first["workdir"] != second["workdir"]
    assert first["input_sha256"] == second["input_sha256"]
    assert first["settings_sha256"] == second["settings_sha256"]


def test_plans_match_known_analysis_flows():
    aim = [response for _, response in runner._plan("aim", {})]
    assert aim[:5] == ["2", "-11", "1", "3", "2"]
    assert "8" in aim and "-1" in aim and "-4" in aim and "4" in aim
    esp = [response for _, response in runner._plan("esp", {})]
    assert esp == ["12", "0", "1", "2", "8", "-1", "-1", "q"]
