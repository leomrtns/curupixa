#!/usr/bin/env python3
# Copyright (C) 2026 Leonardo de Oliveira Martins; SPDX-License-Identifier: MIT
"""Apply the shared wide C style: clang-format plus small, token-preserving compaction.

Usage: python3 tools/format_c.py [--check] [--clang-format /path/to/clang-format] [files...]
clang-format 19 is the tested version. Code targets 120 columns; prose comments
target 140. Structured examples, tables, licence text and long URLs are preserved.
The post-pass joins short control blocks and for/if pairs that clang-format
otherwise expands. No braces, statements or declarations are inserted/deleted.
"""
import argparse
from pathlib import Path
import re
import shutil
import subprocess
import textwrap

ROOT = Path(__file__).resolve().parents[1]
LEX = re.compile(r'"(?:\\.|[^"\\])*"|\'(?:\\.|[^\'\\])*\'|/\*.*?\*/|//[^\n]*', re.S)


def comments(text):
    """Reflow ordinary block prose, preserving structured comments and inline text."""
    def replace(match):
        block = match[0]
        if not block.startswith('/*') or '\n' not in block: return block
        offset = text.rfind('\n', 0, match.start())+1
        prefix = text[offset:match.start()]
        # Joining only a standalone closing delimiter is safe even for a
        # structured block; its text and diagrams retain their existing layout.
        closed = re.sub(r'(?:\n[ \t]*)+\*/$', ' */', block)
        if prefix.strip() or 'Copyright' in block or 'SPDX-' in block or 'Module map (generated' in block: return closed
        if any(marker in block for marker in ('\\code', '\\verbatim', '```', '====', '----', '|')): return closed
        opener = '/*!' if block.startswith('/*!') else '/**' if block.startswith('/**') else '/*'
        body = block[len(opener):-2]
        lines = [re.sub(r'^\s*\* ?', '', line).strip() for line in body.splitlines()]
        if any(re.match(r'(?:#|[{}]|for\s*\(|if\s*\(|return\b)', line) for line in lines): return closed
        paragraphs, current = [], []
        for line in lines:
            if line.startswith(('\\file ', '\\brief ')):
                if current: paragraphs.append(' '.join(current)); current=[]
                paragraphs.append(line)
                continue
            special = bool(re.match(r'(?:\\\w+|[-*+] |\d+[.)] )', line))
            if not line or special:
                if current: paragraphs.append(' '.join(current)); current=[]
                if not line:
                    if paragraphs and paragraphs[-1] != '': paragraphs.append('')
                    continue
            current.append(line)
        if current: paragraphs.append(' '.join(current))
        while paragraphs and not paragraphs[-1]: paragraphs.pop()
        if not paragraphs: return closed
        width = max(40, 140-len(prefix)-3)
        rendered = []
        for paragraph in paragraphs:
            rendered.extend(textwrap.wrap(paragraph, width=width, break_long_words=False, break_on_hyphens=False) if paragraph else [''])
        return opener+' '+rendered[0]+''.join('\n'+prefix+'   '+line for line in rendered[1:])+' */'
    return LEX.sub(replace, text)


def compact(text):
    """Join only short simple bodies and adjacent for/if lines; preserve all C tokens."""
    lines = text.splitlines()
    output, i = [], 0
    while i < len(lines):
        line = lines[i]
        if re.match(r'^\s*(?:if\b|else\b|for\b|while\b).*\{\s*$', line) and not ('//' in line or '/*' in line):
            end=i+1
            while end < min(i+5,len(lines)) and lines[end].strip() != '}': end+=1
            if end < len(lines) and lines[end].strip() == '}':
                body=lines[i+1:end]
                simple = body and all(s.strip().endswith(';') and s.count(';')==1 and not
                    any(part in s for part in ('{','}','//','/*','#')) and not
                    re.match(r'\s*(?:if|else|for|while|switch)\b',s) for s in body)
                joined=line.rstrip()+' '+' '.join(s.strip() for s in body)+' }'
                if simple and len(joined)<=120:
                    output.append(joined); i=end+1; continue
        output.append(line); i+=1
    lines=output; output=[]; i=0
    while i<len(lines):
        line=lines[i]
        if i+1<len(lines) and re.match(r'^\s*for\s*\(.*\)\s*$',line) and re.match(r'^\s*if\s*\(',lines[i+1]):
            joined=line.rstrip()+' '+lines[i+1].lstrip()
            if len(joined)<=120 and ('{' in lines[i+1] or lines[i+1].rstrip().endswith(';')):
                output.append(joined)
                # The joined if now opens at the for's indentation. Adjust its
                # multiline body by one level, stopping at its matching brace.
                balance=LEX.sub('',lines[i+1]).count('{')-LEX.sub('',lines[i+1]).count('}')
                i+=2
                while balance>0 and i<len(lines):
                    clean=LEX.sub('',lines[i])
                    balance+=clean.count('{')-clean.count('}')
                    output.append(lines[i][2:] if lines[i].startswith('  ') else lines[i]); i+=1
                continue
        output.append(line); i+=1
    return '\n'.join(line.rstrip() for line in output)+'\n'


def main():
    """Format maintained C/header files, or report differences without changing them."""
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check',action='store_true')
    parser.add_argument('--clang-format',default=shutil.which('clang-format') or shutil.which('clang-format-19'))
    parser.add_argument('files',nargs='*')
    args=parser.parse_args()
    if not args.clang_format: parser.error('clang-format 19 is required for this developer command')
    if args.files: paths=[(ROOT/p).resolve() for p in args.files]
    else:
        if (ROOT/'.git').exists():
            names=subprocess.check_output(['git','ls-files','--cached','--others','--exclude-standard'],cwd=ROOT,text=True).splitlines()
        else:
            # Source distributions have no Git metadata. Restrict traversal to
            # maintained roots so build trees and generated config stay out.
            names=[str(p.relative_to(ROOT)) for folder in ('src','include','tests','examples','python')
                   for p in (ROOT/folder).rglob('*') if p.is_file() and p.name!='config.h']
        paths=sorted({ROOT/p for p in names if p.endswith(('.c','.h')) and p.split('/')[0] in
                      ('src','include','tests','examples','python') and (ROOT/p).is_file()})
    changed=[]
    for path in paths:
        original=path.read_text()
        result=subprocess.check_output([args.clang_format,'--assume-filename='+str(path)],input=comments(original),text=True)
        result=compact(comments(result))
        if original!=result:
            changed.append(str(path.relative_to(ROOT)))
            if not args.check: path.write_text(result)
    if args.check and changed: raise SystemExit('Formatting differs:\n'+'\n'.join(changed))
    print(f'{len(paths)} C/header files checked; {len(changed)} '+('need formatting' if args.check else 'updated'))


if __name__=='__main__':
    main()
