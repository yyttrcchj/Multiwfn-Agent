import json
import os
from pathlib import Path

import pytest

from multiwfn_agent import backends


def make_script(tmp_path, name="site.pbs", marker=b"#!/bin/bash\n#PBS -N test\n"):
    path = tmp_path / name
    path.write_bytes(marker)
    path.chmod(0o755)
    return path


def make_workdir(tmp_path, name="input.xyz"):
    work = tmp_path / "work"
    work.mkdir()
    source = tmp_path / name
    source.write_text("1\nwater\nO 0 0 0\nH 0 1 0\n")
    return source, work


@pytest.fixture
def sandbox(monkeypatch, tmp_path):
    monkeypatch.setattr(backends, "SCRATCH_HELPER", tmp_path / "scratch.sh")
    backends.SCRATCH_HELPER.write_text("#!/bin/bash\n")
    monkeypatch.setattr(backends, "XTB_PARAMETER_DIR", tmp_path / "xtb-params")
    backends.XTB_PARAMETER_DIR.mkdir()
    for backend, path in backends.DEFAULT_SCRIPTS.items():
        monkeypatch.setitem(backends.DEFAULT_SCRIPTS, backend, make_script(tmp_path, backend + ".pbs"))
    for backend in backends.DEFAULT_BINARIES:
        binary = tmp_path / ("orca" if backend == "orca" else "g16" if backend == "gaussian" else "xtb")
        binary.write_bytes(b"\x7fELF fake executable")
        binary.chmod(0o755)
        monkeypatch.setitem(backends.DEFAULT_BINARIES, backend, str(binary))
    monkeypatch.setattr(backends.shutil, "which", lambda name: "/usr/bin/qsub" if name == "qsub" else None)
    original_path_info = backends._path_info
    def fake_path_info(path):
        result = original_path_info(path)
        if result.get("path") == "/usr/bin/qsub":
            result["found"] = result["executable"] = True
        return result
    monkeypatch.setattr(backends, "_path_info", fake_path_info)
    monkeypatch.setattr(backends, "_static_binary_metadata", lambda path: {
        "product": None, "version": None, "commit": None,
        "version_source": None, "version_error": "fake binary: unknown version",
    })
    return tmp_path


def test_discovery_separates_found_and_verified(sandbox, monkeypatch):
    monkeypatch.setattr(backends.shutil, "which", lambda name: "/usr/bin/qsub" if name == "qsub" else None)
    result = backends.discover_backends()
    assert result["jobs_submitted"] == 0
    assert result["verified_runnable"] is False
    assert set(result["backends"]) == {"orca", "gaussian", "xtb"}
    for info in result["backends"].values():
        assert info["software"]["found"] is True
        assert info["software"]["executable"] is True
        assert info["software"]["version"] is None
        assert info["software"]["verified_runnable"] is False
        assert info["readiness"]["state"] == "ready_to_plan"
        assert info["readiness"]["verified_runnable"] is False
        assert info["script"]["interpreter"] == "#!/bin/bash"
        assert info["script"]["sha256"]
        assert info["semantics"]["module_loads"] == []
        if info["backend"] == "xtb":
            assert info["semantics"]["scratch"] is None
            assert all(item["name"] != "scratch_helper" for item in info["requirements"])
        else:
            assert info["semantics"]["scratch"]["helper"].endswith("scratch.sh")
        assert info["output_conventions"]["scheduler_log"]["value"] is None
    assert result["backends"]["orca"]["semantics"]["resources"]["ppn"] == 64
    assert result["backends"]["gaussian"]["semantics"]["resources"]["walltime"] == "2400:00:00"
    assert result["backends"]["xtb"]["semantics"]["environment"]["XTBPATH"].endswith("xtb-params")


def test_script_overrides_are_honored(sandbox, monkeypatch):
    monkeypatch.setattr(backends.shutil, "which", lambda name: "/usr/bin/qsub" if name == "qsub" else None)
    override = make_script(sandbox, "override.sh")
    monkeypatch.setenv("ORCA_SCRIPT", str(override))
    result = backends.discover_backends()
    script = result["backends"]["orca"]["script"]
    assert script["path"] == str(override.resolve())
    assert script["override"] is True
    assert script["override_env"] == "ORCA_SCRIPT"
    assert any("script override" in warning for warning in result["backends"]["orca"]["warnings"])


def test_missing_requirements_block_plan(sandbox, monkeypatch):
    Path(backends.DEFAULT_BINARIES["xtb"]).unlink()
    result = backends.discover_backends()["backends"]["xtb"]
    assert result["software"]["found"] is False
    assert result["readiness"]["state"] == "missing"
    assert "engine binary not found" in result["readiness"]["reasons"]
    source, work = make_workdir(sandbox)
    plan = backends.plan_backend_job("xtb", str(source), str(work))
    assert plan["readiness"]["state"] == "blocked"
    assert "engine binary not found" in plan["validation_errors"]


def test_xtb_plan_uses_existing_script_and_basename(sandbox, monkeypatch):
    monkeypatch.setattr(backends.shutil, "which", lambda name: "/usr/bin/qsub" if name == "qsub" else None)
    source, work = make_workdir(sandbox, "water.xyz")
    plan = backends.plan_backend_job("xtb", str(source), str(work), {"ppn": 1, "job_name": "tiny-xtb"})
    assert plan["validation_errors"] == []
    assert plan["readiness"] == {"state": "planned_not_submitted", "verified_runnable": False,
                                 "submitted": False, "reasons": []}
    assert plan["submission"]["argv"] == [
        "qsub", "-V", "-N", "tiny-xtb", "-l", "nodes=1:ppn=1", "-l", "walltime=2400:00:00",
        "-v", "XTB_INPUT=water.xyz", str(backends.DEFAULT_SCRIPTS["xtb"].resolve()),
    ]
    assert plan["submission"]["env"] == {"XTB_INPUT": "water.xyz"}
    assert plan["submission"]["cwd"] == str(work.resolve())
    assert plan["submission"]["uses_existing_script"] is True
    assert plan["expected_outputs"]["engine_stdout"] == str(work / "water.xtb.out")
    assert any("Copy, do not move" in step for step in plan["preparation"])
    assert not (work / "water.xyz").exists()  # planning never stages files


def test_orca_plan_requires_renaming_to_orca_inp(sandbox, monkeypatch):
    monkeypatch.setattr(backends.shutil, "which", lambda name: "/usr/bin/qsub" if name == "qsub" else None)
    source, work = make_workdir(sandbox, "water.inp")
    plan = backends.plan_backend_job("orca", str(source), str(work), {"ppn": 2})
    assert plan["validation_errors"] == []
    assert plan["submission"]["env"] == {}
    assert plan["expected_outputs"]["engine_stdout"] == str(work / "orca.out")
    assert any("orca.inp" in step for step in plan["preparation"])
    assert any("serial" in warning for warning in plan["warnings"])


def test_gaussian_plan_rejects_multiple_inputs(sandbox, monkeypatch):
    monkeypatch.setattr(backends.shutil, "which", lambda name: "/usr/bin/qsub" if name == "qsub" else None)
    source, work = make_workdir(sandbox, "water.gjf")
    (work / "other.gjf").write_text("%mem=1GB\n#p hf/sto-3g\n")
    plan = backends.plan_backend_job("gaussian", str(source), str(work))
    assert plan["readiness"]["state"] == "blocked"
    assert any("multiple .gjf/.com" in error for error in plan["validation_errors"])


def test_gaussian_plan_uses_script_input_discovery(sandbox, monkeypatch):
    monkeypatch.setattr(backends.shutil, "which", lambda name: "/usr/bin/qsub" if name == "qsub" else None)
    source, work = make_workdir(sandbox, "water.gjf")
    import shutil
    shutil.copy2(source, work / source.name)
    plan = backends.plan_backend_job("gaussian", str(work / source.name), str(work))
    assert plan["validation_errors"] == []
    assert plan["submission"]["env"] == {}
    assert plan["expected_outputs"]["engine_stdout"] == str(work / "water.out")
    assert any("exactly one" in step for step in plan["preparation"])


@pytest.mark.parametrize("params,needle", [
    ({"nodes": 2}, "nodes must be"),
    ({"ppn": 0}, "ppn must be"),
    ({"ppn": 193}, "ppn must be"),
    ({"ppn": True}, "ppn must be"),
    ({"walltime": "bad"}, "HH:MM:SS"),
    ({"walltime": "00:99:00"}, "HH:MM:SS"),
    ({"job_name": "bad;name"}, "job_name"),
    ({"scheduler": "sbatch"}, "qsub/PBS"),
    ({"unexpected": 1}, "unsupported planning parameters"),
    ({"dry_run": "yes"}, "dry_run must be boolean"),
])
def test_planner_rejects_invalid_parameters(sandbox, params, needle, monkeypatch):
    monkeypatch.setattr(backends.shutil, "which", lambda name: "/usr/bin/qsub" if name == "qsub" else None)
    source, work = make_workdir(sandbox)
    plan = backends.plan_backend_job("xtb", str(source), str(work), params)
    assert plan["readiness"]["state"] == "blocked"
    assert any(needle in error for error in plan["validation_errors"])


def test_planner_rejects_missing_inputs_and_unknown_backend(sandbox):
    source, work = make_workdir(sandbox)
    assert backends.plan_backend_job("bad", str(source), str(work))["validation_errors"]
    assert backends.plan_backend_job("xtb", str(source.parent / "absent.xyz"), str(work))["validation_errors"]
    assert backends.plan_backend_job("xtb", str(source), str(source.parent / "absent"))["validation_errors"]


def test_version_discovery_is_static_and_honest(tmp_path, monkeypatch):
    binary = tmp_path / "xtb"
    binary.write_bytes(b"padding" + b"xtb version 6.7.1 (edcfbbe)" + b"padding")
    binary.chmod(0o755)
    info = backends._static_binary_metadata(binary)
    assert info["version"] == "6.7.1"
    assert info["commit"] == "edcfbbe"
    assert info["version_source"] == "embedded_binary_strings"
    binary.write_bytes(b'{"xtb version": "6.7.1 (edcfbbe)"}')
    assert backends._static_binary_metadata(binary)["version"] == "6.7.1"
    assert backends._static_binary_metadata(tmp_path / "missing")["version"] is None
    gaussian = tmp_path / "g16"
    gaussian.write_bytes(b"Gaussian 16")
    info = backends._static_binary_metadata(gaussian)
    assert info["version"] is None
    assert info["product"] == "Gaussian 16"
    assert "not determined" in info["version_error"]


def test_json_serializable(sandbox, monkeypatch):
    monkeypatch.setattr(backends.shutil, "which", lambda name: "/usr/bin/qsub" if name == "qsub" else None)
    source, work = make_workdir(sandbox)
    json.dumps(backends.discover_backends())
    json.dumps(backends.plan_backend_job("xtb", str(source), str(work)))


def test_env_script_override_blocks_planning_but_remains_discoverable(sandbox, monkeypatch):
    override = make_script(sandbox, "override.sh")
    monkeypatch.setenv("ORCA_SCRIPT", str(override))
    info = backends.discover_backends()["backends"]["orca"]
    assert info["script"]["path"] == str(override.resolve())
    assert info["semantics"]["status"] == "unknown"
    assert info["readiness"]["state"] == "missing"
    source, work = make_workdir(sandbox, "water.inp")
    plan = backends.plan_backend_job("orca", str(source), str(work))
    assert plan["readiness"]["state"] == "blocked"
    assert any("override" in error for error in plan["validation_errors"])


def test_params_script_override_blocks_planning(sandbox, monkeypatch):
    monkeypatch.setattr(backends.shutil, "which", lambda name: "/usr/bin/qsub" if name == "qsub" else None)
    override = make_script(sandbox, "override.sh")
    source, work = make_workdir(sandbox)
    plan = backends.plan_backend_job("xtb", str(source), str(work), {"script": str(override)})
    assert plan["readiness"]["state"] == "blocked"
    assert any("override" in error for error in plan["validation_errors"])


# --- one live job per workdir (site incident: 5964-5969 collided) -----------------


def test_fresh_workdir_is_reported_safe(sandbox, monkeypatch):
    monkeypatch.setattr(backends.shutil, "which", lambda name: "/usr/bin/qsub" if name == "qsub" else None)
    source, work = make_workdir(sandbox, "water.inp")
    plan = backends.plan_backend_job("orca", str(source), str(work), {"ppn": 16})
    assert plan["validation_errors"] == []
    state = plan["workdir_state"]
    assert state["safe_to_plan"] is True
    assert state["lock"] is None
    assert state["run_products"] == []
    assert plan["submission"]["requires_workdir_lock"] is True
    assert plan["submission"]["workdir_lock_path"].endswith(backends.WORKDIR_LOCK_NAME)
    assert any(backends.WORKDIR_LOCK_NAME in step for step in plan["preparation"])


def test_orca_input_name_is_not_a_run_product(sandbox):
    work = sandbox / "work"
    work.mkdir()
    (work / "orca.inp").write_text("! r2SCAN-3c Opt\n")
    (work / "geom.xyz").write_text("1\nwater\nO 0 0 0\n")
    assert backends.run_products("orca", work) == []
    assert backends.inspect_workdir_state("orca", work)["safe_to_plan"] is True


@pytest.mark.parametrize("backend,input_name,products", [
    ("orca", "water.inp", ["orca.gbw", "orca.out"]),
    ("orca", "water.inp", ["orca.gpot0.tmp"]),
    ("gaussian", "water.gjf", ["water.chk"]),
    ("xtb", "water.xyz", ["xtb.out", "xtbopt.xyz"]),
    ("xtb", "water.xyz", ["xtbrestart"]),
])
def test_existing_engine_products_block_planning(sandbox, monkeypatch, backend, input_name, products):
    monkeypatch.setattr(backends.shutil, "which", lambda name: "/usr/bin/qsub" if name == "qsub" else None)
    source, work = make_workdir(sandbox, input_name)
    for name in products:
        (work / name).write_bytes(b"stale engine state")
    plan = backends.plan_backend_job(backend, str(source), str(work))
    assert plan["readiness"]["state"] == "blocked"
    assert any("engine run products" in error for error in plan["validation_errors"])
    assert any("one live job" not in error and "fresh workdir" in error for error in plan["validation_errors"])
    assert set(products) <= set(plan["workdir_state"]["run_products"])
    for name in products:  # detection is read-only
        assert (work / name).read_bytes() == b"stale engine state"


def test_lock_acquire_is_exclusive_and_blocks_planning(sandbox, monkeypatch):
    monkeypatch.setattr(backends.shutil, "which", lambda name: "/usr/bin/qsub" if name == "qsub" else None)
    source, work = make_workdir(sandbox, "water.inp")
    first = backends.acquire_workdir_lock(work, "orca", owner="alice", input_sha256="abc")
    assert first["acquired"] is True
    assert first["lock"]["owner"] == "alice"
    assert first["lock"]["backend"] == "orca"
    second = backends.acquire_workdir_lock(work, "orca", owner="bob")
    assert second["acquired"] is False
    assert "already claimed" in second["reason"]
    plan = backends.plan_backend_job("orca", str(source), str(work))
    assert plan["readiness"]["state"] == "blocked"
    assert any("claimed by one live job" in error for error in plan["validation_errors"])
    assert plan["workdir_state"]["lock"]["owner"] == "alice"
    assert plan["workdir_state"]["safe_to_plan"] is False


def test_release_requires_the_owner_then_planning_succeeds(sandbox, monkeypatch):
    monkeypatch.setattr(backends.shutil, "which", lambda name: "/usr/bin/qsub" if name == "qsub" else None)
    source, work = make_workdir(sandbox, "water.inp")
    backends.acquire_workdir_lock(work, "orca", owner="alice")
    refused = backends.release_workdir_lock(work, owner="bob")
    assert refused["released"] is False
    assert "another owner" in refused["reason"]
    assert backends.plan_backend_job("orca", str(source), str(work))["validation_errors"]
    released = backends.release_workdir_lock(work, owner="alice")
    assert released["released"] is True
    assert backends.release_workdir_lock(work, owner="alice")["released"] is False
    plan = backends.plan_backend_job("orca", str(source), str(work))
    assert plan["validation_errors"] == []
    assert plan["readiness"]["state"] == "planned_not_submitted"


def test_unreadable_lock_still_blocks_planning(sandbox):
    work = sandbox / "work"
    work.mkdir()
    (work / backends.WORKDIR_LOCK_NAME).write_text("not json")
    state = backends.inspect_workdir_state("orca", work)
    assert state["lock"]["unreadable"] is True
    assert state["safe_to_plan"] is False
    assert backends.plan_backend_job("orca", str(work / "absent.inp"), str(work))["validation_errors"]


def test_quarantine_moves_products_and_never_deletes(sandbox, monkeypatch):
    monkeypatch.setattr(backends.shutil, "which", lambda name: "/usr/bin/qsub" if name == "qsub" else None)
    source, work = make_workdir(sandbox, "water.inp")
    for name in ("orca.gbw", "orca.out", "orca.gpot0.tmp"):
        (work / name).write_bytes(b"crashed attempt")
    dest = sandbox / "archive"
    result = backends.quarantine_run_products("orca", work, dest)
    assert sorted(result["moved"]) == ["orca.gbw", "orca.gpot0.tmp", "orca.out"]
    assert result["errors"] == []
    assert not backends.run_products("orca", work)
    for name in result["moved"]:
        assert (dest / name).read_bytes() == b"crashed attempt"  # preserved, not deleted
    plan = backends.plan_backend_job("orca", str(source), str(work))
    assert plan["validation_errors"] == []
    assert plan["workdir_state"]["run_products"] == []


def test_quarantine_on_clean_workdir_is_a_noop(sandbox):
    work = sandbox / "work"
    work.mkdir()
    result = backends.quarantine_run_products("orca", work, sandbox / "archive")
    assert result["moved"] == [] and result["errors"] == []
    assert not (sandbox / "archive").exists()


def test_workdir_state_is_json_serializable(sandbox, monkeypatch):
    monkeypatch.setattr(backends.shutil, "which", lambda name: "/usr/bin/qsub" if name == "qsub" else None)
    source, work = make_workdir(sandbox, "water.inp")
    backends.acquire_workdir_lock(work, "orca", owner="alice")
    json.dumps(backends.plan_backend_job("orca", str(source), str(work)))
    json.dumps(backends.inspect_workdir_state("orca", work))
