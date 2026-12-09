"""Unit tests for the compact CLI contract (real calculations are separate)."""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from multiwfn_agent import cli


def invoke(capsys, *args):
    code = cli.main(list(args))
    output = capsys.readouterr().out
    return code, json.loads(output)


def test_help_has_semantic_commands(capsys):
    with pytest.raises(SystemExit) as exc:
        cli.main(["--help"])
    assert exc.value.code == 0
    text = capsys.readouterr().out
    for command in ("inspect", "run", "replay", "verify", "cite", "doctor"):
        assert command in text


def test_parameter_parsing_is_typed_and_json_safe():
    assert cli._params(['{"grid_spacing_bohr":0.2}', "target=O1", "flag=true"]) == {
        "grid_spacing_bohr": 0.2, "target": "O1", "flag": True,
    }
    with pytest.raises(ValueError):
        cli._params(["not-a-pair"])
    with pytest.raises(ValueError):
        cli._params(["[1,2]"])
    for token in ("NaN", "Infinity", "-Infinity"):
        with pytest.raises(ValueError):
            cli._params([token])
        with pytest.raises(ValueError):
            cli._params(['{"grid_spacing_bohr":' + token + '}'])


def test_inspect_returns_metadata(capsys, monkeypatch):
    monkeypatch.setattr(cli.guardrails, "inspect_wavefunction", lambda path: {"path": path, "atoms": 1})
    code, payload = invoke(capsys, "inspect", "CO.fch")
    assert code == 0 and payload["atoms"] == 1


def test_inspect_forwards_sidecar_and_upstream_log(capsys, monkeypatch):
    captured = {}
    def fake_inspect(path, **kwargs):
        captured.update(kwargs)
        return {"path": path, "ok": True}
    monkeypatch.setattr(cli.guardrails, "inspect_wavefunction", fake_inspect)
    code, payload = invoke(capsys, "inspect", "mol.molden", "--upstream-log", "mol.out")
    assert code == 0
    assert captured == {"upstream_log": "mol.out"}


def test_run_forwards_upstream_log_into_task(capsys, monkeypatch, tmp_path):
    captured = {}
    def fake_validate(path, analysis, params, **kwargs):
        captured["validate"] = kwargs
        return {"ok": True}
    monkeypatch.setattr(cli.guardrails, "validate_input", fake_validate)
    monkeypatch.setattr(cli.executor, "execute", lambda *a, **k: {"status": "success", "workdir": str(tmp_path), "summary": {}})
    manifests = []
    monkeypatch.setattr(cli.provenance, "make_manifest", lambda result, task=None: manifests.append(task) or {})
    code, payload = invoke(capsys, "run", "mol.molden", "--analysis", "adch",
                           "--output-dir", str(tmp_path), "--upstream-log", "mol.out")
    assert code == 0
    assert captured["validate"]["upstream_log"] == "mol.out"
    assert manifests[0]["upstream_log"] == "mol.out"


def test_run_forwards_conversion_record(capsys, monkeypatch, tmp_path):
    captured = {}
    def fake_validate(path, analysis, params, **kwargs):
        captured.update(kwargs)
        return {"ok": True}
    monkeypatch.setattr(cli.guardrails, "validate_input", fake_validate)
    monkeypatch.setattr(cli.executor, "execute", lambda *a, **k: {"status": "success", "workdir": str(tmp_path), "summary": {}})
    manifests = []
    monkeypatch.setattr(cli.provenance, "make_manifest", lambda result, task=None: manifests.append(task) or {})
    code, payload = invoke(capsys, "run", "mol.molden", "--analysis", "adch", "--output-dir", str(tmp_path),
                           "--upstream-log", "mol.out", "--conversion", "conversion.sha256")
    assert code == 0
    assert captured["conversion"] == "conversion.sha256"
    assert manifests[0]["conversion"] == "conversion.sha256"


def test_run_reports_unsupported_provenance_flag(capsys, monkeypatch, tmp_path):
    def no_kwargs(path, analysis, params):
        return {"ok": True}
    monkeypatch.setattr(cli.guardrails, "validate_input", no_kwargs)
    monkeypatch.setattr(cli.executor, "execute", lambda *a, **k: pytest.fail("must not execute"))
    code, payload = invoke(capsys, "run", "mol.molden", "--analysis", "adch", "--upstream-log", "mol.out")
    assert code == 2 and "do not support" in payload["error"]


def test_geometry_only_is_rejected_without_execution(capsys, monkeypatch, tmp_path):
    def reject(path, analysis, parameters, **kwargs):
        assert not kwargs["allow_unverified"]
        return {"ok": False, "errors": [{"code": "WAVEFUNCTION_REQUIRED", "message": "need wavefunction"}],
                "suggestions": ["export .fchk from the quantum chemistry job"]}
    monkeypatch.setattr(cli.guardrails, "validate_input", reject)
    monkeypatch.setattr(cli.executor, "execute", lambda *a, **k: pytest.fail("must not execute"))
    code, payload = invoke(capsys, "run", "mol.xyz", "--analysis", "adch")
    assert code != 0
    assert payload["validation"]["errors"][0]["code"] == "WAVEFUNCTION_REQUIRED"


def test_run_writes_manifest_and_compact_result(capsys, monkeypatch, tmp_path):
    workdir = tmp_path / "run"
    workdir.mkdir()
    raw_text = "line\n" * 5000
    monkeypatch.setattr(cli.guardrails, "validate_input", lambda *a, **k: {"ok": True, "warnings": []})
    monkeypatch.setattr(cli.executor, "execute", lambda *a, **k: {
        "status": "success", "workdir": str(workdir), "summary": {"charges": [0.1, -0.1]},
        "artifacts": [{"path": "CO.chg", "sha256": "abc", "bytes": 12, "kind": "charges"}],
        "stdout": raw_text, "stderr": "", "transcript": raw_text,
    })
    manifests = []
    monkeypatch.setattr(cli.provenance, "make_manifest", lambda result, task=None: manifests.append(task) or {"schema_version": "1.0"})
    code, payload = invoke(capsys, "run", "CO.fch", "--analysis", "adch", "--params", "atom_density_mode=1",
                           "--output-dir", str(workdir), "--allow-unverified", "--threads", "2")
    assert code == 0
    assert raw_text not in json.dumps(payload)
    assert "stdout" not in payload and "transcript" not in payload
    assert payload["manifest_path"] == str(workdir / "manifest.json")
    assert (workdir / "result.json").is_file() and (workdir / "manifest.json").is_file()
    stored = json.loads((workdir / "result.json").read_text())
    assert stored["stdout"] == raw_text  # raw output is archived, not printed
    assert manifests[0]["policy"]["allow_unverified"] is True


def test_partial_summary_downgrades_success(capsys, monkeypatch, tmp_path):
    monkeypatch.setattr(cli.guardrails, "validate_input", lambda *a, **k: {"ok": True})
    monkeypatch.setattr(cli.executor, "execute", lambda *a, **k: {
        "status": "success", "workdir": str(tmp_path), "summary": {"complete": False, "status": "partial"},
    })
    monkeypatch.setattr(cli.provenance, "make_manifest", lambda *a, **k: {})
    code, payload = invoke(capsys, "run", "CO.fch", "--analysis", "adch", "--output-dir", str(tmp_path))
    assert code == 1 and payload["status"] == "error"


@pytest.mark.parametrize("status,expected", [("error", 1), ("timeout", 3)])
def test_run_failure_exit_codes(capsys, monkeypatch, tmp_path, status, expected):
    monkeypatch.setattr(cli.guardrails, "validate_input", lambda *a, **k: {"ok": True})
    monkeypatch.setattr(cli.executor, "execute", lambda *a, **k: {"status": status, "workdir": str(tmp_path)})
    monkeypatch.setattr(cli.provenance, "make_manifest", lambda *a, **k: {})
    code, payload = invoke(capsys, "run", "CO.fch", "--analysis", "aim", "--output-dir", str(tmp_path))
    assert code == expected and payload["status"] == status


def test_replay_reexecutes_recorded_task(capsys, monkeypatch, tmp_path):
    manifest = tmp_path / "old.json"
    manifest.write_text(json.dumps({"task": {
        "analysis": "esp", "input_path": "old.fch", "parameters": {"grid_spacing_bohr": 0.2},
        "timeout": 42, "threads": 3, "binary_path": "/opt/Multiwfn", "policy": {"allow_unverified": True},
    }}))
    calls = []
    monkeypatch.setattr(cli.guardrails, "validate_input", lambda *a, **k: calls.append((a, k)) or {"ok": True})
    monkeypatch.setattr(cli.executor, "execute", lambda *a, **k: {"status": "success", "workdir": str(tmp_path)})
    monkeypatch.setattr(cli.provenance, "make_manifest", lambda *a, **k: {})
    code, payload = invoke(capsys, "replay", str(manifest), "--output-dir", str(tmp_path))
    assert code == 0 and payload["replayed_from"] == str(manifest.resolve())
    assert calls[0][0][1:] == ("esp", {"grid_spacing_bohr": 0.2})
    assert calls[0][1]["allow_unverified"] is True


@pytest.mark.parametrize("parameters", [[], 0, "bad", {"grid_spacing_bohr": float("nan")}])
def test_replay_rejects_malformed_parameters(capsys, monkeypatch, tmp_path, parameters):
    manifest = tmp_path / "bad.json"
    manifest.write_text(json.dumps({"task": {
        "analysis": "esp", "input_path": "water.wfn", "parameters": parameters,
    }}))
    monkeypatch.setattr(cli.executor, "execute", lambda *a, **k: pytest.fail("must not execute"))
    code, payload = invoke(capsys, "replay", str(manifest), "--output-dir", str(tmp_path))
    assert code == 2 and payload["status"] == "error"


def test_verify_exit_code(capsys, monkeypatch):
    monkeypatch.setattr(cli.provenance, "verify_manifest", lambda path: {"ok": False, "errors": ["hash mismatch"]})
    code, payload = invoke(capsys, "verify", "manifest.json")
    assert code == 1 and payload["errors"] == ["hash mismatch"]


def test_console_entrypoint_matches_module_help():
    import shutil
    import subprocess
    import sys
    root = Path(__file__).resolve().parents[1]
    console_path = shutil.which("waveledger")
    if console_path is None:
        pytest.skip("the waveledger console script is not installed")
    console = subprocess.run([console_path, "--help"], cwd=root,
                             capture_output=True, text=True)
    module = subprocess.run([sys.executable, "-m", "multiwfn_agent", "--help"], cwd=root,
                            capture_output=True, text=True)
    assert console.returncode == module.returncode == 0
    commands = ("inspect", "run", "replay", "verify", "cite", "doctor")
    assert all(command in console.stdout for command in commands)
    assert all(command in module.stdout for command in commands)


def test_deprecated_alias_entrypoint_matches_module_help():
    """Deprecated ``multiwfn-agent`` and ``waveldger`` scripts must keep working until v0.2.0."""
    import shutil
    import subprocess
    root = Path(__file__).resolve().parents[1]
    alias_path = shutil.which("multiwfn-agent")
    if alias_path is None:
        pytest.skip("the deprecated multiwfn-agent console script is not installed")
    alias = subprocess.run([alias_path, "--help"], cwd=root,
                           capture_output=True, text=True)
    assert alias.returncode == 0
    commands = ("inspect", "run", "replay", "verify", "cite", "doctor")
    assert all(command in alias.stdout for command in commands)
    typo_alias_path = shutil.which("waveldger")
    if typo_alias_path is not None:
        typo_alias = subprocess.run([typo_alias_path, "--help"], cwd=root,
                                    capture_output=True, text=True)
        assert typo_alias.returncode == 0
        assert all(command in typo_alias.stdout for command in commands)


def test_program_name_is_waveledger():
    """Help output advertises the renamed command, not the deprecated alias."""
    assert cli._parser().prog == "waveledger"
    if cli._app is not None:
        assert cli._app.info.name == "waveledger"


def test_console_entrypoint_falls_back_without_typer(monkeypatch, capsys):
    monkeypatch.setattr(cli, "_app", None)
    monkeypatch.setattr("sys.argv", ["waveledger", "--help"])
    with pytest.raises(SystemExit) as exc:
        cli.app_main()
    assert exc.value.code == 0
    assert "inspect" in capsys.readouterr().out


def test_console_entrypoint_propagates_fallback_exit_code(monkeypatch, capsys):
    monkeypatch.setattr(cli, "_app", None)
    monkeypatch.setattr(cli, "main", lambda: 2)
    with pytest.raises(SystemExit) as exc:
        cli.app_main()
    assert exc.value.code == 2


def test_cite_and_doctor(capsys, monkeypatch, tmp_path):
    monkeypatch.setattr(cli.provenance, "citations", lambda analysis=None: [{"doi": "10.1002/jcc.22885"}])
    code, payload = invoke(capsys, "cite")
    assert code == 0 and payload["citations"][0]["doi"].endswith("22885")
    binary = tmp_path / "Multiwfn"
    binary.write_text("#!/bin/sh\necho 3.8.0\n")
    binary.chmod(0o755)
    monkeypatch.setattr(cli.executor, "build_version", lambda path: "3.8.0")
    code, payload = invoke(capsys, "doctor", "--binary", str(binary))
    assert code == 0 and payload["ok"] is True and payload["version"] == "3.8.0"
    assert payload["discovery_only"] is True
    assert payload["verified_runnable"] is False
    assert payload["jobs_submitted"] == 0
    assert "backends" in payload


def test_doctor_backend_discovery_failure_is_nonfatal(capsys, monkeypatch, tmp_path):
    import sys
    import types
    binary = tmp_path / "Multiwfn"
    binary.write_text("#!/bin/sh\n")
    binary.chmod(0o755)
    monkeypatch.setattr(cli.executor, "build_version", lambda path: {"version": "test"})
    backend = types.ModuleType("multiwfn_agent.backends")
    def fail():
        raise RuntimeError("discovery failed")
    backend.discover_backends = fail
    monkeypatch.setitem(sys.modules, "multiwfn_agent.backends", backend)
    code, payload = invoke(capsys, "doctor", "--binary", str(binary))
    assert code == 0
    assert payload["backends"]["error"] == "RuntimeError: discovery failed"
    assert payload["jobs_submitted"] == 0



def test_dedicated_analysis_dispatches_compact_json(capsys, monkeypatch, tmp_path):
    calls = []
    def fake(**kwargs):
        calls.append(kwargs)
        return {"status": "success", "workdir": str(tmp_path), "manifest_path": str(tmp_path / "manifest.json"),
                "summary": {"value": 1.0}, "artifacts": [{"path": "a.txt", "sha256": "abc"}],
                "stdout": "bulk\n" * 4000, "transcript": "bulk\n" * 4000}
    monkeypatch.setattr(cli, "_load_analysis", lambda module, func: fake)
    code, payload = invoke(capsys, "alie", "x.molden", "--upstream-log", "x.out", "--threads", "4",
                           "--output-dir", str(tmp_path))
    assert code == 0 and payload["status"] == "success"
    assert "stdout" not in payload and "transcript" not in payload
    assert calls[0]["upstream_log"] == "x.out" and calls[0]["threads"] == 4
    assert calls[0]["input_path"] == "x.molden"
    assert (tmp_path / "result.json").is_file()


def test_dedicated_analysis_parses_bonds_and_fragments(capsys, monkeypatch, tmp_path):
    seen = {}
    def fake(**kwargs):
        seen.update(kwargs)
        return {"status": "success", "workdir": str(tmp_path), "summary": {}}
    monkeypatch.setattr(cli, "_load_analysis", lambda module, func: fake)
    code, _ = invoke(capsys, "bond-metrics", "x.molden", "--bonds", "[[1,2],[3,4]]", "--output-dir", str(tmp_path))
    assert code == 0 and seen["bonds"] == [[1, 2], [3, 4]]
    code, _ = invoke(capsys, "igmh", "x.molden", "--fragments", "[[1,13],[14,26]]", "--output-dir", str(tmp_path))
    assert code == 0 and seen["fragments"] == [[1, 13], [14, 26]]


def test_dedicated_analysis_incomplete_is_nonzero(capsys, monkeypatch, tmp_path):
    monkeypatch.setattr(cli, "_load_analysis", lambda module, func: (
        lambda **k: {"status": "success", "workdir": str(tmp_path), "summary": {"complete": False}}))
    code, payload = invoke(capsys, "alie", "x.molden", "--output-dir", str(tmp_path))
    assert code == 1 and payload["status"] == "error"


@pytest.mark.parametrize("bad_value", [float("nan"), float("inf"), float("-inf")])
def test_dedicated_analysis_nonfinite_is_nonzero(capsys, monkeypatch, tmp_path, bad_value):
    monkeypatch.setattr(cli, "_load_analysis", lambda module, func: (
        lambda **k: {"status": "success", "workdir": str(tmp_path),
                     "summary": {"value": bad_value}}))
    code, payload = invoke(capsys, "alie", "x.molden", "--output-dir", str(tmp_path))
    assert code == 1 and payload["status"] == "error"
    assert "non-finite" in payload["warnings"][0]


def test_dedicated_analysis_persistence_failure_is_nonzero(capsys, monkeypatch, tmp_path):
    monkeypatch.setattr(cli, "_load_analysis", lambda module, func: (
        lambda **k: {"status": "success", "workdir": str(tmp_path), "summary": {}}))
    def fail_write(*args, **kwargs):
        raise OSError("read-only evidence directory")
    monkeypatch.setattr(cli, "_write_json", fail_write)
    code, payload = invoke(capsys, "alie", "x.molden", "--output-dir", str(tmp_path))
    assert code == 1 and payload["status"] == "error"
    assert "could not persist result.json" in payload["error"]
    monkeypatch.setattr(cli, "_load_analysis", lambda module, func: (
        lambda **k: {"status": "success", "workdir": str(tmp_path), "summary": {"complete": False}}))
    code, payload = invoke(capsys, "alie", "x.molden", "--output-dir", str(tmp_path))
    assert code == 1 and payload["status"] == "error"


def test_dedicated_analysis_bad_json_and_missing_module(capsys, monkeypatch, tmp_path):
    code, payload = invoke(capsys, "bond-metrics", "x.molden", "--bonds", "not-json")
    assert code == 2 and "invalid --bonds JSON" in payload["error"]
    def missing(module, func):
        raise ImportError("no module")
    monkeypatch.setattr(cli, "_load_analysis", missing)
    code, payload = invoke(capsys, "alie", "x.molden")
    assert code == 1 and "analysis module unavailable" in payload["error"]


def test_invalid_params_and_analysis_exit_nonzero(capsys, monkeypatch):
    monkeypatch.setattr(cli.guardrails, "validate_input", lambda *a, **k: pytest.fail("invalid params must stop first"))
    code, payload = invoke(capsys, "run", "CO.fch", "--analysis", "adch", "--params", "broken")
    assert code == 2 and payload["status"] == "error"
    code, payload = invoke(capsys, "run", "CO.fch", "--analysis", "adch", "--params", "grid_spacing_bohr=0.2")
    assert code == 2 and "unknown adch parameter" in payload["error"]
    with pytest.raises(SystemExit) as exc:
        cli.main(["run", "CO.fch", "--analysis", "unknown"])
    assert exc.value.code != 0
