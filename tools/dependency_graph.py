#!/usr/bin/env python3
# Copyright (C) 2026 Leonardo de Oliveira Martins; SPDX-License-Identifier: MIT
"""Generate header reference pages and complete repository C/H inclusion graphs.

Run after tools/module_map.py --write and after adding public umbrella includes.
--check compares text outputs and diagram input hashes without requiring Graphviz.
Graphviz is a developer dependency for regeneration, not a library dependency.
"""
from pathlib import Path
import argparse
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
PUBLIC = ROOT / 'include/curupixa'
DOCS = ROOT / 'docs'
GENERATED = DOCS / 'dependencies'
REPO = 'https://github.com/leomrtns/curupixa/blob/main/'
INCLUDE = re.compile(r'^\s*#\s*include\s*[<"]([^">]+)[">]', re.M)
COMMENTS = re.compile(r'/\*.*?\*/|//[^\n]*', re.S)
FUNCTION = re.compile(r'\b(crpx_\w+)\s*\([^;{}]*\)\s*;', re.S)
COMPONENTS = ('core', 'runtime', 'phylogenetics', 'gene_species', 'inference')
LABELS = {'core': 'Numerical foundation', 'runtime': 'Logging and context support',
          'phylogenetics': 'General phylogenetics', 'gene_species': 'Gene/species interfaces',
          'inference': 'Inference and tree distributions', 'all': 'All components'}
UMBRELLAS = {'core.h': 'core', 'phylogenetics.h': 'phylogenetics',
             'gene_species.h': 'gene_species', 'inference.h': 'inference', 'curupixa.h': 'all'}
GUIDES = {
 'core': ['foundation.md', 'probability-numerics.md'],
 'runtime': ['runtime-and-hashing.md', 'random-hashing.md'],
 'phylogenetics': ['ROOTEDNESS.md', 'tree-design.md', 'comparison-and-inference.md'],
 'gene_species': ['comparison-and-inference.md', 'cladistic-distances.md'],
 'inference': ['tree-sampling.md', 'comparison-and-inference.md', 'molecular-clocks.md'],
 'all': ['library-architecture.md', 'header-reference.md']}
INTRO = {
 'core.h': 'The numerical foundation is independently buildable. It provides array-based least squares and SVD, owned matrix and covariance storage, probability kernels, explicit random streams and empirical numerical estimates. It needs no tree, logging context or operating-system random source.',
 'phylogenetics.h': 'The general phylogenetics umbrella includes the numerical foundation and the tree, sequence, comparison, character-analysis and tree-collection interfaces below. Gene copies and species tips are both ordinary labelled leaves at this level. The tree storage root is a traversal device; use the explicit logical-rootedness flag to give it biological meaning.',
 'gene_species.h': 'The gene/species umbrella includes general phylogenetics. Its additional interfaces use explicit gene-copy-to-species correspondence for reconciliation and paralogy-aware comparisons. A species assignment is supplied by the application; it is not inferred from a tree label.',
 'inference.h': 'The inference umbrella includes the gene/species and general phylogenetics umbrellas. It adds tree-distribution sampling and evaluation, biological tree priors, clock models and caller-directed tree optimisation. These interfaces expose their conditioning and probability conventions in the declarations below.',
 'curupixa.h': 'The all-components umbrella includes the downstream inference umbrella, which includes the public components beneath it. Use this single header for all enabled public components. CMake and Autotools generate the installed umbrella to match the selected components, including numerical-only installations. The repository header shown here describes the full build.'}


def markdown_parts(parts):
    """Preserve paragraph breaks while keeping the author's compact heading layout."""
    return re.sub(r'\n*^(#{1,6} [^\n]+)\n*', r'\n\1\n', '\n\n'.join(parts), flags=re.M).lstrip('\n')+'\n'


def path_name(path):
    return path.relative_to(ROOT).as_posix()


def maintained_files():
    """Include every maintained C/H file, including tests, examples and isolated files."""
    names = subprocess.check_output(['git', 'ls-files', '--cached', '--others', '--exclude-standard'], cwd=ROOT, text=True)
    return sorted({ROOT/name for name in names.splitlines() if name.endswith(('.c', '.h')) and (ROOT/name).is_file()})


def source_components():
    """Read source memberships without executing CMake or guessing from directory names."""
    text = re.sub(r'#[^\n]*', '', (ROOT/'CMakeLists.txt').read_text())
    members = {component: set() for component in COMPONENTS}
    for match in re.finditer(r'(?:set\(|list\(APPEND\s+)curupixa_(\w+)_sources\s+([^)]*)\)', text, re.S):
        if match[1] in members:
            members[match[1]].update(re.findall(r'src/[\w/.-]+\.c', match[2]))
    members['phylogenetics'] -= members['core'] | members['runtime']
    return {name: component for component in COMPONENTS for name in sorted(members[component])}


def include_graph(files, texts):
    available = {path.resolve(): path_name(path) for path in files}
    edges = set()
    for path in files:
        for name in INCLUDE.findall(texts[path_name(path)]):
            for candidate in (path.parent/name, ROOT/'include'/name, PUBLIC/name, PUBLIC/'global'/name,
                              ROOT/'src'/name, ROOT/'src/global'/name):
                destination = available.get(candidate.resolve())
                if destination:
                    edges.add((path_name(path), destination))
                    break
    return sorted(edges)


def brief(text):
    match = re.search(r'\\brief\s+(.+?)(?:\*/|\n\s*\n)', text, re.S)
    if not match:
        match = re.search(r'/\*!\s*\\file[^\n]*\n(.+?)\*/', text, re.S)
    if not match:
        return 'Public declarations and contracts are listed below.'
    value = re.sub(r'\n\s*\*?\s*', ' ', match[1]).strip()
    value = re.split(r'\\(?:file|param|return)\b', value)[0].strip()
    return value.split('. ')[0].rstrip('.')+'.'


def header_components(files, texts, sources):
    definitions = {}
    for path in files:
        if path.suffix != '.c': continue
        definitions[path_name(path)] = set(re.findall(r'(?m)^\s*(crpx_\w+)\s*\([^;{}]*\)\s*\{', COMMENTS.sub('', texts[path_name(path)])))
    result = {}
    for path in sorted(PUBLIC.rglob('*.h')):
        name = path.relative_to(PUBLIC).as_posix()
        if name in UMBRELLAS:
            result[path_name(path)] = UMBRELLAS[name]
            continue
        if name.startswith('global/'):
            result[path_name(path)] = 'runtime'
            continue
        declarations = set(FUNCTION.findall(COMMENTS.sub('', texts[path_name(path)])))
        owners = {sources[src] for src, functions in definitions.items() if src in sources and functions & declarations}
        same_name = sources.get('src/'+path.stem+'.c')
        result[path_name(path)] = same_name or next((c for c in reversed(COMPONENTS) if c in owners), 'phylogenetics')
    return result


def header_page(name):
    return Path(name).relative_to('include/curupixa').as_posix().removesuffix('.h').replace('/', '_')+'.md'


def public_declarations(text):
    """Preserve the public body and conditional declarations exactly, without navigation comments."""
    text = re.sub(r'/\* Module map.*?End\s+module\s+map\.\s*\*/', '', text, flags=re.S)
    lines = text.splitlines()
    start = next((i for i, line in enumerate(lines) if re.match(r'^#ifndef\s+', line)), 0)
    return '\n'.join(lines[start:]).strip()


def document_header(name, component, text, edges):
    relative = Path(name).relative_to('include/curupixa').as_posix()
    title = '<curupixa/'+relative+'>'
    target = 'curupixa::curupixa' if component == 'all' else 'curupixa::'+component
    description = INTRO.get(relative, brief(text))
    result = [f'# `{title}`', description, f'Include `{title}` and link `{target}`. [Public header]({REPO+name}) · [Header index](../header-reference.md) · [File dependency graphs](../dependencies.md).']
    guide_names = list(GUIDES[component])
    if relative in {'tree_summary.h', 'tree_representatives.h', 'treespace_rooting.h', 'treespace_sampling.h', 'amalgamation.h'}:
        guide_names.insert(0, 'tree-summary-methods.md')
    if relative == 'tree_representatives.h':
        guide_names.insert(0, 'tree-representatives.md')
    guides = [guide for guide in guide_names if (DOCS/guide).is_file()]
    if guides: result.append('Scientific and implementation guides: '+', '.join(f'[{Path(g).stem.replace("-", " ")}](../{g})' for g in guides)+'.')
    outgoing = [b for a,b in edges if a == name]
    result.append('## Included public interfaces')
    public = [p for p in outgoing if p.startswith('include/curupixa/')]
    if public:
        result.append('| Header | Declaration coverage |\n| --- | --- |\n'+\
                      '\n'.join(f'| [`{Path(p).relative_to("include/curupixa").as_posix()}`]({header_page(p)}) | Included automatically. |' for p in public))
    else: result.append('This header uses standard C types or declares its own public types. System-library includes are omitted from the repository graph.')
    functions = sorted(set(FUNCTION.findall(COMMENTS.sub('', text))))
    result.append('## Public functions')
    if functions: result.append(', '.join(f'[`{function}()`](#{function})' for function in functions)+'.')
    else: result.append('This header collects other interfaces or declares public types, constants and macros. Follow the included interfaces above for their functions.')
    body = public_declarations(text)
    # Keep comments in their maintained context, but provide an accessible anchor for each callable function.
    clean_body = COMMENTS.sub(lambda match: ' ' * len(match[0]), body)
    for function in functions:
        match = next(match for match in FUNCTION.finditer(clean_body) if match[1] == function)
        start = body.rfind('\n', 0, match.start()) + 1
        declaration = body[start:match.end()].strip()
        if declaration.startswith('*'): declaration = declaration.lstrip('*').strip()
        previous_comments = list(re.finditer(r'/\*.*?\*/', body[:start], re.S))
        contract = None
        if previous_comments:
            previous = previous_comments[-1]
            if not body[previous.end():start].strip():
                contract = re.sub(r'\s+', ' ', re.sub(r'^\s*\* ?', '', previous[0][2:-2].lstrip('!*'), flags=re.M)).strip()
        result.append('### '+function)
        if contract: result.append(contract)
        result.append('```c\n'+declaration+'\n```')
    result.append('## Declarations and contracts')
    result.append('The following declarations and comments are generated from the public header. They retain ownership, failure, conditioning and complexity contracts beside the functions to which they apply. Supporting references appear in these comments and in the linked guides.')
    if body and (functions or relative not in UMBRELLAS): result.append('```c\n'+body+'\n```')
    else: result.append('This umbrella declares its public interface through the included headers above.')
    result.append('This page is generated by `python3 tools/dependency_graph.py`. Edit the public header or its associated scientific guide, then regenerate; do not edit this generated declaration copy.')
    return markdown_parts(result)


def graph_dot(nodes, edges, title):
    """Keep repository-relative names readable and make source/header kinds visually distinct."""
    lines = ['digraph dependencies {', '  graph [rankdir=LR, bgcolor="white", label='+json.dumps(title)+', labelloc=t, fontsize=20];',
             '  node [shape=box, style="rounded,filled", fontname="sans-serif", fontsize=10];',
             '  edge [color="#637283", arrowsize=0.6];']
    for name in sorted(nodes):
        colour = '#dceeff' if name.startswith('include/') else '#fff0d4' if name.endswith('.h') else '#e8f3e6'
        lines.append('  '+json.dumps(name)+' [label='+json.dumps(name)+', fillcolor='+json.dumps(colour)+', URL='+json.dumps(REPO+name)+'];')
    lines.extend('  '+json.dumps(a)+' -> '+json.dumps(b)+';' for a,b in edges if a in nodes and b in nodes)
    return '\n'.join(lines+['}'])+'\n'


def graph_groups(files, sources, edges):
    names = [path_name(path) for path in files]
    groups = {'umbrella-headers': {'include/curupixa/'+name for name in UMBRELLAS},
              'all-files': set(names), 'public-headers': {n for n in names if n.startswith('include/')}}
    source_groups = {'foundation-support': {'core','runtime'}, 'phylogenetics': {'phylogenetics'}, 'gene-species-inference': {'gene_species','inference'}}
    for group, components in source_groups.items():
        nodes = {n for n in names if sources.get(n) in components}
        # Follow implementation-only includes transitively, including shared private kernels in each actual consumer group.
        while True:
            expanded = nodes | {b for a,b in edges if a in nodes and b.startswith('src/')}
            if expanded == nodes: break
            nodes = expanded
        groups[group] = nodes | {b for a,b in edges if a in nodes}
    # Split dense tests/examples by name while ensuring every isolated file is retained.
    for name in ('tests-a-l', 'tests-m-z', 'examples-other'):
        nodes = {n for n in names if n not in groups['public-headers'] and not n.startswith('src/') and
                 (n.startswith('tests/') and (Path(n).name.replace('test_', '')[0].lower() <= 'l') == (name=='tests-a-l') if name.startswith('tests-') else not n.startswith('tests/'))}
        groups[name] = nodes | {b for a,b in edges if a in nodes}
    return groups


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true')
    args = parser.parse_args()
    files = maintained_files()
    texts = {path_name(path): path.read_text() for path in files}
    sources = source_components()
    edges = include_graph(files, texts)
    components = header_components(files, texts, sources)
    outputs = {}
    for name, component in components.items(): outputs[DOCS/'headers'/header_page(name)] = document_header(name, component, texts[name], edges)
    index = ['# Public headers by component', 'Choose an umbrella header for a complete component or follow an individual header below. Higher-level umbrellas include their public prerequisites. Linking the corresponding CMake target supplies implementation dependencies; including a header supplies declarations.', '[All components](headers/curupixa.md) · [Numerical foundation](headers/core.md) · [General phylogenetics](headers/phylogenetics.md) · [Gene/species](headers/gene_species.md) · [Inference](headers/inference.md)', 'Logging and context support remains available under `global/`. Ordinary tree objects need no separately initialised logging context. Its functions are also included by the general phylogenetics umbrella.']
    for component in (*COMPONENTS, 'all'):
        index.append('## '+LABELS[component])
        rows = ['| Public header | Interface |', '| --- | --- |']
        for name in sorted(n for n in components if components[n] == component):
            label = Path(name).relative_to('include/curupixa').as_posix()
            description = brief(texts[name]).split('\n')[0].replace('|','\\|')
            rows.append(f'| [`{label}`](headers/{header_page(name)}) | {description} |')
        index.append('\n'.join(rows))
    index.append('This inventory is generated by `python3 tools/dependency_graph.py` and includes every maintained public header. The [source map](source-map.md) identifies implementing files; the [complete inclusion graphs](dependencies.md) include public and private files, tests and examples.')
    outputs[DOCS/'header-reference.md'] = markdown_parts(index)
    catalogue = ['# Scientific and implementation guides', 'This catalogue includes every maintained narrative Markdown guide at the top level of docs/. Public declarations are indexed separately in the [header reference](header-reference.md); generated header pages are reached from their component umbrellas.']
    guide_names = sorted(p for p in DOCS.glob('*.md') if p.name not in {'_sidebar.md', 'README.md', 'header-reference.md', 'dependencies.md', 'guide-catalogue.md'})
    for label, selected in [('Library interfaces and scientific methods', [p for p in guide_names if not any(word in p.stem for word in ('licence', 'mit-', 'migration', 'source-map', 'validation', 'build-systems', 'c-style', 'ROOTEDNESS', 'rootedness-', 'TODO'))]),
                            ('Contracts, contributor work and validation', [p for p in guide_names if any(word in p.stem for word in ('migration', 'source-map', 'validation', 'build-systems', 'c-style', 'ROOTEDNESS', 'rootedness-', 'TODO'))]),
                            ('Licensing and historical records', [p for p in guide_names if any(word in p.stem for word in ('licence', 'mit-'))])]:
        catalogue.append('## '+label)
        for path in selected:
            title = next((line.lstrip('# ').strip() for line in path.read_text().splitlines() if line.startswith('#')), path.stem)
            catalogue.append('- ['+title+']('+path.name+')')
    outputs[DOCS/'guide-catalogue.md'] = markdown_parts(catalogue)
    groups = graph_groups(files, sources, edges)
    graph_index = ['# File dependency graphs', 'An arrow `A → B` means that file A directly includes repository file B. Blue nodes are public headers, amber nodes are private headers and green nodes are C sources. Each node links to its source. Conditional includes appear regardless of build flags; system headers and generated configuration headers are omitted. These diagrams describe maintained source files; an installed curupixa.h is generated to include exactly the enabled public components.', 'These are inclusion graphs, not function-call graphs or promises that a root-dependent calculation accepts an unrooted tree. Every maintained C/H file is present in the complete graph, including isolated files. The split diagrams repeat public dependencies so that each group remains navigable.']
    for name, nodes in groups.items():
        if not nodes: continue
        dot = graph_dot(nodes, edges, name.replace('-', ' ').title())
        outputs[GENERATED/(name+'.dot')] = dot
        graph_index.extend(['## '+name.replace('-', ' ').title(), f'[Open SVG](dependencies/{name}.svg) · [Graphviz source](dependencies/{name}.dot)', f'![{name.replace("-", " ")} include graph](dependencies/{name}.svg)'])
    graph_index.extend(['## Regeneration', 'After changing maintained C/H files or their includes, run:', '```sh\npython3 tools/module_map.py --write\npython3 tools/dependency_graph.py\npython3 tools/dependency_graph.py --check\n```', 'Each diagram has an SVG rendering and a Graphviz DOT source-form file. DOT sources retain every node and include edge and can be rendered independently with `dot -Tsvg graph.dot -o graph.svg`. Regeneration requires Graphviz `dot`. Checking requires Python only. The checker verifies generated text, diagram input hashes and full-umbrella coverage. `dependencies/inventory.json` records every file and resolved repository include for machine inspection.'])
    outputs[DOCS/'dependencies.md'] = markdown_parts(graph_index)
    outputs[GENERATED/'inventory.json'] = json.dumps({'files': sorted(texts), 'includes': edges, 'source_components': sources}, indent=2)+'\n'
    reachable = {'include/curupixa/curupixa.h'}
    while True:
        expanded = reachable | {b for a,b in edges if a in reachable}
        if expanded == reachable: break
        reachable = expanded
    missing = sorted(set(components)-reachable)
    if missing: raise SystemExit('Public headers missing from curupixa.h umbrella: '+', '.join(missing))
    stale = []
    for path, expected in outputs.items():
        if args.check:
            if not path.is_file() or path.read_text() != expected: stale.append(path_name(path))
        else:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(expected)
    for path, content in outputs.items():
        if path.suffix != '.dot': continue
        digest = hashlib.sha256(content.encode()).hexdigest()
        svg = path.with_suffix('.svg')
        marker = '<!-- dependency_graph.py input-sha256: '+digest+' -->'
        if args.check:
            if not svg.is_file() or marker not in svg.read_text(): stale.append(path_name(svg))
        else:
            if not shutil.which('dot'): raise SystemExit('Graphviz dot is required to render dependency diagrams')
            cache = ROOT/'build/graph-cache'
            cache.mkdir(parents=True, exist_ok=True)
            result = subprocess.check_output(['dot', '-Tsvg'], input=content, text=True,
                                             env={**os.environ, 'XDG_CACHE_HOME': str(cache)})
            svg.write_text(result.replace('<svg ', marker+'\n<svg ', 1))
    if stale: raise SystemExit('Generated documentation is stale:\n'+'\n'.join(stale))
    print(f'{len(files)} C/H files, {len(components)} public headers and {len(edges)} repository includes '+('checked' if args.check else 'documented'))


if __name__ == '__main__':
    main()
