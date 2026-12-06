#!/usr/bin/env python3
"""Create a deterministic SHA256 inventory for an explicit release root."""
from __future__ import annotations
import argparse, hashlib, json
from pathlib import Path

SKIP_DIRS = {'.git','.venv','__pycache__','.pytest_cache','scratch','venv'}
SKIP_SUFFIXES = {'.pyc','.tmp'}

def sha(path: Path) -> str:
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
    return h.hexdigest()

def main() -> int:
    ap=argparse.ArgumentParser()
    ap.add_argument('root',type=Path)
    ap.add_argument('--output',type=Path,default=Path('RELEASE_INVENTORY.json'))
    args=ap.parse_args()
    root=args.root.resolve()
    rows=[]
    for p in sorted(root.rglob('*')):
        if not p.is_file(): continue
        rel=p.relative_to(root)
        if any(x in SKIP_DIRS for x in rel.parts): continue
        if p.suffix in SKIP_SUFFIXES: continue
        # Exclude only generated inventories; include the human-readable release
        # inventory so every staged payload file is covered by SHA256SUMS.
        if rel.as_posix() in {'SHA256SUMS','RELEASE_INVENTORY.json'}: continue
        rows.append({'path':rel.as_posix(),'bytes':p.stat().st_size,'sha256':sha(p)})
    out=args.output if args.output.is_absolute() else root/args.output
    out.write_text(json.dumps({'schema_version':'1.0','file_count':len(rows),'total_bytes':sum(r['bytes'] for r in rows),'files':rows},indent=2,ensure_ascii=False)+'\n')
    sums=root/'SHA256SUMS'
    sums.write_text(''.join(f"{r['sha256']}  {r['path']}\n" for r in rows))
    print(json.dumps({'files':len(rows),'bytes':sum(r['bytes'] for r in rows),'inventory':str(out),'sums':str(sums)}))
    return 0
if __name__=='__main__': raise SystemExit(main())
