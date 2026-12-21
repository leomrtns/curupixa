#!/usr/bin/env python3
# Copyright (C) 2026 Leonardo de Oliveira Martins; SPDX-License-Identifier: MIT
"""Optional full C/H include graph. Writes only to build/ by default; never edits source or documentation."""
import argparse
from pathlib import Path
import re
import subprocess
import json
import os

ROOT = Path(__file__).resolve().parents[1]

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=ROOT/'build/dependencies.svg')
    args = parser.parse_args()
    names = subprocess.check_output(['git','ls-files','--cached','--others','--exclude-standard'],cwd=ROOT,text=True)
    files = sorted({name for name in names.splitlines() if name.endswith(('.c','.h')) and (ROOT/name).is_file()})
    known = {(ROOT/name).resolve(): name for name in files}
    edges=set()
    for name in files:
        path=ROOT/name
        for inc in re.findall(r'^\s*#\s*include\s*[<"]([^">]+)[">]',path.read_text(),re.M):
            for candidate in [path.parent/inc, ROOT/'include'/inc, ROOT/'include/curupixa'/inc,
                              ROOT/'include/curupixa/global'/inc, ROOT/'src'/inc, ROOT/'src/global'/inc]:
                target=known.get(candidate.resolve())
                if target:
                    edges.add((name,target));break
    lines=['digraph includes {','  rankdir=LR;','  node [shape=box, fontsize=9];']
    for name in files: lines.append('  '+json.dumps(name)+';')
    for source,target in sorted(edges): lines.append('  '+json.dumps(source)+' -> '+json.dumps(target)+';')
    lines.append('}')
    output=args.output.resolve(); output.parent.mkdir(parents=True,exist_ok=True)
    dot=output.with_suffix('.dot');dot.write_text('\n'.join(lines)+'\n')
    cache=ROOT/'build/graph-cache';cache.mkdir(parents=True,exist_ok=True)
    subprocess.run(['dot','-Tsvg',str(dot),'-o',str(output)],check=True,env={**os.environ,'XDG_CACHE_HOME':str(cache)})
    print(output)

if __name__=='__main__':main()
