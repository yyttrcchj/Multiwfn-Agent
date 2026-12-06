"""Optional FastMCP adapter over the same validated execution core.

No Multiwfn process starts at import time.  Tool results contain compact
summaries and artifact handles only, never cube grids or raw text.
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from .cli import ANALYSES, _compact, _finalise_analysis, _run
from . import guardrails
from . import runner as executor

try:
    from . import provenance
except ImportError:
    provenance = None

try:
    from fastmcp import FastMCP
except ImportError:  # pragma: no cover - exercised when the optional extra is absent
    FastMCP = None


def _inspect(file: str, sidecar: str | None = None, upstream_log: str | None = None, conversion: str | None = None) -> dict[str, Any]:
    from .cli import _provenance_kwargs
    prov_kwargs, unsupported = _provenance_kwargs(
        guardrails.inspect_wavefunction, {"sidecar": sidecar, "upstream_log": upstream_log, "conversion": conversion})
    if unsupported:
        return {"status": "error",
                "error": f"guardrails do not support requested provenance input(s): {', '.join(unsupported)}"}
    return _compact(guardrails.inspect_wavefunction(file, **prov_kwargs))


def _analyze(
    file: str,
    analysis: str,
    params: dict[str, Any] | None = None,
    timeout: int = 300,
    threads: int = 1,
    binary: str | None = None,
    output_dir: str | None = None,
    allow_unverified: bool = False,
    sidecar: str | None = None,
    upstream_log: str | None = None,
    conversion: str | None = None,
) -> dict[str, Any]:
    import argparse
    response, code = _run(argparse.Namespace(
        file=file, analysis=analysis, params=[json.dumps(params)] if params is not None else None,
        timeout=timeout, threads=threads, binary=binary, output_dir=output_dir,
        allow_unverified=allow_unverified, sidecar=sidecar, upstream_log=upstream_log,
        conversion=conversion, json=True,
    ))
    response["exit_code"] = code
    return response


def _replay(manifest: str, output_dir: str) -> dict[str, Any]:
    import argparse
    from .cli import _replay as replay_impl
    response, code = replay_impl(argparse.Namespace(manifest=manifest, output_dir=output_dir))
    response["exit_code"] = code
    return response


def _verify(manifest: str) -> dict[str, Any]:
    result = _compact(provenance.verify_manifest(manifest))
    result["exit_code"] = 0 if result.get("ok") else 1
    return result


def _citations() -> dict[str, Any]:
    return {"citations": provenance.citations("adch")}


def _module_analysis(module: str, func: str, **kwargs: Any) -> dict[str, Any]:
    """Dispatch to a dedicated analysis module, returning compact JSON + handles."""
    import importlib
    try:
        handler = getattr(importlib.import_module(f".{module}", package=__package__), func)
    except (ImportError, AttributeError) as exc:
        return {"status": "error", "error": f"analysis module unavailable: {exc}", "exit_code": 1}
    try:
        result = handler(**kwargs)
    except Exception as exc:  # stable machine-readable boundary
        return {"status": "error", "error": f"{type(exc).__name__}: {exc}", "exit_code": 1}
    if not isinstance(result, dict):
        return {"status": "error", "error": "analysis returned a non-object result", "exit_code": 1}
    response = _finalise_analysis(result, kwargs.get("output_dir"))[0]
    response["exit_code"] = (0 if response.get("status") == "success"
                             else (3 if response.get("status") == "timeout" else 1))
    return response


if FastMCP is not None:
    mcp = FastMCP(
        "multiwfn-agent",
        instructions=(
            "Validated Multiwfn ADCH/AIM/ESP analyses. Use inspect_wavefunction first; "
            "geometry-only files cannot be used for wavefunction analyses. Results are "
            "screening unless the caller explicitly validates quantitative provenance."
        ),
    )

    @mcp.tool
    def inspect_wavefunction(file: str, sidecar: str | None = None, upstream_log: str | None = None, conversion: str | None = None) -> dict[str, Any]:
        """Inspect a wavefunction's metadata and provenance without running Multiwfn."""
        return _inspect(file, sidecar, upstream_log, conversion)

    @mcp.tool
    def analyze_wavefunction(
        file: str,
        analysis: str,
        params: dict[str, Any] | None = None,
        timeout: int = 300,
        threads: int = 1,
        binary: str | None = None,
        output_dir: str | None = None,
        allow_unverified: bool = False,
        sidecar: str | None = None,
        upstream_log: str | None = None,
        conversion: str | None = None,
    ) -> dict[str, Any]:
        """Run ADCH, AIM, or ESP after guardrail validation; return a compact summary."""
        return _analyze(file, analysis, params, timeout, threads, binary, output_dir, allow_unverified, sidecar, upstream_log, conversion)

    @mcp.tool
    def replay_analysis(manifest: str, output_dir: str) -> dict[str, Any]:
        """Re-execute a manifest's recorded task in a new output directory."""
        return _replay(manifest, output_dir)

    @mcp.tool
    def verify_manifest(manifest: str) -> dict[str, Any]:
        """Verify a manifest's input, binary, settings and artifact hashes."""
        return _verify(manifest)

    @mcp.tool
    def citations() -> dict[str, Any]:
        """Return mandatory Multiwfn and analysis-method citations."""
        return _citations()

    @mcp.tool
    def analyze_alie(file: str, upstream_log: str | None = None, params: dict[str, Any] | None = None,
                     threads: int = 8, output_dir: str | None = None) -> dict[str, Any]:
        """Average local ionization energy surface extrema (compact summary + handles)."""
        return _module_analysis("alie", "analyze_alie", input_path=file, upstream_log=upstream_log,
                                params=params, threads=threads, output_dir=output_dir)

    @mcp.tool
    def analyze_bond_metrics(file: str, upstream_log: str | None = None, bonds: list[list[int]] | None = None,
                             threads: int = 8, output_dir: str | None = None) -> dict[str, Any]:
        """Mayer/Wiberg/Laplacian bond orders (compact summary + handles)."""
        return _module_analysis("bond_metrics", "analyze_bond_metrics", input_path=file,
                                upstream_log=upstream_log, bonds=bonds, threads=threads, output_dir=output_dir)

    @mcp.tool
    def analyze_igmh(file: str, fragments: list[list[int]] | None = None, upstream_log: str | None = None,
                     params: dict[str, Any] | None = None, threads: int = 8,
                     output_dir: str | None = None) -> dict[str, Any]:
        """IGMH weak-interaction analysis (compact summary + cube handles, no bulk)."""
        return _module_analysis("igmh", "analyze_igmh", input_path=file, fragments=fragments,
                                upstream_log=upstream_log, params=params, threads=threads, output_dir=output_dir)

    @mcp.tool
    def analyze_iri(file: str, upstream_log: str | None = None, params: dict[str, Any] | None = None,
                    threads: int = 8, output_dir: str | None = None) -> dict[str, Any]:
        """IRI weak-interaction analysis (compact summary + cube handles, no bulk)."""
        return _module_analysis("igmh", "analyze_iri", input_path=file, upstream_log=upstream_log,
                                params=params, threads=threads, output_dir=output_dir)
else:  # pragma: no cover - depends on environment
    mcp = None


def main() -> None:
    if mcp is None:
        raise SystemExit("FastMCP is not installed; install multiwfn-agent[mcp]")
    mcp.run()


if __name__ == "__main__":  # pragma: no cover
    main()
