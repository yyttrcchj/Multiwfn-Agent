"""Optional FastMCP adapter tests.

The stdlib fallback remains usable when the optional extra is absent; MCP
integration tests skip cleanly in that case.
"""
from __future__ import annotations

import asyncio

import pytest

pytest.importorskip("fastmcp")

from multiwfn_agent import mcp_server


def test_exact_tool_names():
    assert mcp_server.mcp.name == "waveledger"
    # Use the public async registry API, not version-specific internals.
    tools = asyncio.run(mcp_server.mcp.list_tools())
    assert {tool.name for tool in tools} == {
        "inspect_wavefunction", "analyze_wavefunction", "replay_analysis",
        "verify_manifest", "citations",
        "analyze_alie", "analyze_bond_metrics", "analyze_igmh", "analyze_iri",
    }


def test_inspect_uses_guardrails(monkeypatch):
    monkeypatch.setattr(mcp_server.guardrails, "inspect_wavefunction", lambda path: {"path": path, "atoms": 2})
    assert mcp_server._inspect("water.wfn")["atoms"] == 2


def test_analyze_uses_core_and_never_returns_bulk(monkeypatch, tmp_path):
    calls = []
    def validate(path, analysis, parameters, **kwargs):
        calls.append((path, analysis, parameters, kwargs))
        return {"ok": True, "warnings": []}
    monkeypatch.setattr(mcp_server.guardrails, "validate_input", validate)
    def execute(path, analysis, parameters, **kwargs):
        calls.append((path, analysis, parameters, kwargs))
        return {"status": "success", "workdir": str(tmp_path), "summary": {"atoms": 2},
                "artifacts": [{"path": "CPs.txt", "sha256": "abc", "bytes": 12}],
                "stdout": "bulk\n" * 5000, "transcript": "bulk\n" * 5000}
    monkeypatch.setattr(mcp_server.executor, "execute", execute)
    monkeypatch.setattr(mcp_server.provenance, "make_manifest", lambda result, task=None: {"schema_version": "1.0"})
    result = mcp_server._analyze("water.wfn", "aim", {"target": "O1"}, binary="/opt/Multiwfn", allow_unverified=True)
    assert result["summary"] == {"atoms": 2}
    assert result["exit_code"] == 0
    assert "bulk" not in str(result)
    assert calls[0][3]["allow_unverified"] is True
    assert calls[1][3]["allow_unverified"] is True


def test_replay_and_verify_core(monkeypatch, tmp_path):
    manifest = tmp_path / "m.json"
    manifest.write_text('{"task":{"analysis":"esp","input_path":"water.wfn","parameters":{},"timeout":5,"threads":1}}')
    monkeypatch.setattr(mcp_server.guardrails, "validate_input", lambda *a, **k: {"ok": True})
    monkeypatch.setattr(mcp_server.executor, "execute", lambda *a, **k: {"status": "success", "workdir": str(tmp_path)})
    monkeypatch.setattr(mcp_server.provenance, "make_manifest", lambda *a, **k: {})
    assert mcp_server._replay(str(manifest), str(tmp_path))["status"] == "success"
    monkeypatch.setattr(mcp_server.provenance, "verify_manifest", lambda path: {"ok": False, "errors": ["hash mismatch"]})
    assert mcp_server._verify(str(manifest))["exit_code"] == 1


def test_citations():
    result = mcp_server._citations()
    assert result["citations"] and all("doi" in item for item in result["citations"])


def test_module_analysis_dispatch(monkeypatch, tmp_path):
    import types
    import sys
    mod = types.ModuleType("multiwfn_agent.alie")
    calls = {}
    def analyze_alie(**kwargs):
        calls.update(kwargs)
        return {"status": "success", "summary": {"value": 1}, "stdout": "bulk" * 1000}
    mod.analyze_alie = analyze_alie
    monkeypatch.setitem(sys.modules, "multiwfn_agent.alie", mod)
    result = mcp_server._module_analysis("alie", "analyze_alie", input_path="x.molden", threads=4)
    assert result["exit_code"] == 0 and "stdout" not in result
    assert calls["input_path"] == "x.molden" and calls["threads"] == 4


def test_module_analysis_missing_module():
    result = mcp_server._module_analysis("does_not_exist", "nope")
    assert result["exit_code"] == 1 and "analysis module unavailable" in result["error"]


@pytest.mark.parametrize("bad_value", [float("nan"), float("inf")])
def test_module_analysis_nonfinite_is_nonzero(monkeypatch, tmp_path, bad_value):
    import types
    import sys
    mod = types.ModuleType("multiwfn_agent.igmh")
    mod.analyze_igmh = lambda **kwargs: {
        "status": "success", "workdir": str(tmp_path), "summary": {"value": bad_value}
    }
    monkeypatch.setitem(sys.modules, "multiwfn_agent.igmh", mod)
    result = mcp_server._module_analysis("igmh", "analyze_igmh", input_path="x.molden")
    assert result["exit_code"] == 1 and result["status"] == "error"
    assert "non-finite" in result["warnings"][0]

    result = mcp_server._module_analysis("does_not_exist", "nope")
    assert result["exit_code"] == 1 and "analysis module unavailable" in result["error"]
