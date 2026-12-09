#!/usr/bin/env python3
"""Stage a software-only GitHub release from the complete evidence workspace.

The source tree is never modified. Manuscripts, SI, raw calculation evidence,
large wavefunctions, internal verification logs and failed-run payloads are not
copied. The public manifest records only copied payload files and hashes; local
absolute paths and omitted internal filenames are never published.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import shutil
from pathlib import Path

ROOT_FILES = {
    ".gitignore", "README.md", "LICENSE", "CITATION.cff", "pyproject.toml", "uv.lock",
}
CODE_FILES = {
    "multiwfn_agent/__init__.py", "multiwfn_agent/__main__.py",
    "multiwfn_agent/runner.py", "multiwfn_agent/parsers.py",
    "multiwfn_agent/guardrails.py", "multiwfn_agent/provenance.py",
    "multiwfn_agent/backends.py", "multiwfn_agent/cli.py",
    "multiwfn_agent/mcp_server.py", "multiwfn_agent/alie.py",
    "multiwfn_agent/bond_metrics.py", "multiwfn_agent/igmh.py",
    "multiwfn_agent/reactivity.py",
}
SCRIPT_FILES = {
    "scripts/build_multiwfn.sh", "scripts/run_demo.py",
    "scripts/make_release_inventory.py", "scripts/stage_public_release.py",
}
DOC_FILES = {
    "docs/design.md", "docs/benchmark-protocol.md", "docs/build.md",
    "docs/validation.md", "docs/release-notes-v0.1.0.md", "docs/release-notes-v0.1.1.md",
    "docs/release-notes-v0.1.4.md", "docs/release-notes-v0.1.5.md", "docs/release-scope.md",
}
EXAMPLE_FILES = {
    "examples/README.md", "examples/Multiwfn_LICENSE.txt",
    "examples/CO.fch", "examples/PhenolDimer.wfn",
}
BUILD_FILES = {
    "build/Multiwfn-gfortran.patch", "build/RELEASE_ENVIRONMENT.txt",
    "build/numerical_smoke.py", "build/pty_drive.py",
    "build/pristine/Makefile.orig", "build/pristine/Makefile.ifort",
    "build/dist/multiwfn_agent-0.1.1-py3-none-any.whl",
    "build/dist/multiwfn_agent-0.1.1.tar.gz",
    "build/dist/waveldger-0.1.4-py3-none-any.whl",
    "build/dist/waveldger-0.1.4.tar.gz",
    "build/dist/waveledger-0.1.5-py3-none-any.whl",
    "build/dist/waveledger-0.1.5.tar.gz",
}
VENDOR_FILES = {
    "CO.fch", "PhenolDimer.wfn", "Pt_lanl2.wfx", "CDA/COBH3_ORCA/CO.molden",
}
BENCHMARK_V2_FILES = {
    "README.md", "generate_tasks.py", "run_benchmark_v2.py", "tasks.json",
}
CURRENT_RESULT_FILES = {"manifest.json", "results.md", "raw-results.json"}


def public_path(rel: Path) -> Path | None:
    name = rel.as_posix()
    parts = rel.parts
    if name in ROOT_FILES or name in CODE_FILES or name in SCRIPT_FILES:
        return rel
    if name in DOC_FILES or name in EXAMPLE_FILES or name in BUILD_FILES:
        return rel
    if parts[0] == "tests" and rel.suffix == ".py" and rel.name != "test_conformer.py":
        return rel
    if parts[0] == "docs" and len(parts) == 1:
        return rel
    if parts[:2] == ("verification", "fixtures"):
        return rel
    prefix = "Multiwfn_2026.12.3_bin_Linux_noGUI/examples/"
    if name.startswith(prefix):
        sub = name[len(prefix):]
        return Path("examples/vendor") / sub if sub in VENDOR_FILES else None
    if parts[0] == "benchmark":
        if len(parts) == 2 and parts[1] in {"README.md", "make_fixtures.py", "run_benchmark.py", "tasks.json"}:
            return rel
        if parts[:2] == ("benchmark", "fixtures"):
            return rel
        if len(parts) >= 3 and parts[1] == "v2":
            tail = parts[2:]
            if tail and tail[0] == "fixtures":
                return rel
            if tail and tail[0] == "results" and len(tail) == 3:
                return rel if tail[1:] == ("release-20261206T1030Z", tail[2]) and tail[2] in CURRENT_RESULT_FILES else None
            if len(tail) == 1 and tail[0] in BENCHMARK_V2_FILES:
                return rel
    return None


def sha(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("root", type=Path, nargs="?", default=Path(__file__).resolve().parents[1])
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()
    root, out = args.root.resolve(), args.output.resolve()
    if out == root or out.name == root.name:
        raise SystemExit("Refusing to stage inside the source tree")
    if out.exists():
        shutil.rmtree(out)
    out.mkdir(parents=True)
    copied = []
    for source in sorted(root.rglob("*")):
        if not source.is_file():
            continue
        rel = source.relative_to(root)
        if rel.parts[0] in {".git", ".venv", "scratch", "方案"} or "venv" in rel.parts:
            continue
        target_rel = public_path(rel)
        if target_rel is None:
            continue
        target = out / target_rel
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source, target)
        if rel.parts[0] == "tests" and rel.suffix == ".py":
            text = target.read_text()
            text = text.replace(
                'ROOT / "Multiwfn_2026.12.3_bin_Linux_noGUI" / "examples"',
                'ROOT / "examples" / "vendor"',
            )
            target.write_text(text)
        copied.append({
            "path": target_rel.as_posix(), "bytes": target.stat().st_size,
            "sha256": sha(target),
        })
    manifest = {
        "schema_version": "2.0",
        "status": "SOFTWARE-ONLY RELEASE — PRIVATE DEVELOPMENT REPOSITORY",
        "scope": "Code, tests, small licensed examples, benchmark definitions/summary and build/install metadata only.",
        "file_count": len(copied),
        "total_bytes": sum(int(r["bytes"]) for r in copied),
        "files": copied,
    }
    (out / "PUBLIC_STAGING_MANIFEST.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n")
    (out / "SHA256SUMS").write_text("".join(f"{r['sha256']}  {r['path']}\n" for r in copied))
    print(json.dumps({k: manifest[k] for k in ("status", "file_count", "total_bytes")}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
