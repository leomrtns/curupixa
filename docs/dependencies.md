# File dependency graphs
An arrow `A → B` means that file A directly includes repository file B. Blue nodes are public headers, amber nodes are private headers and green nodes are C sources. Each node links to its source. Conditional includes appear regardless of build flags; system headers and generated configuration headers are omitted. These diagrams describe maintained source files; an installed curupixa.h is generated to include exactly the enabled public components.

These are inclusion graphs, not function-call graphs or promises that a root-dependent calculation accepts an unrooted tree. Every maintained C/H file is present in the complete graph, including isolated files. The split diagrams repeat public dependencies so that each group remains navigable.
## Umbrella Headers
[Open SVG](dependencies/umbrella-headers.svg) · [Graphviz source](dependencies/umbrella-headers.dot)

![umbrella headers include graph](dependencies/umbrella-headers.svg)
## All Files
[Open SVG](dependencies/all-files.svg) · [Graphviz source](dependencies/all-files.dot)

![all files include graph](dependencies/all-files.svg)
## Public Headers
[Open SVG](dependencies/public-headers.svg) · [Graphviz source](dependencies/public-headers.dot)

![public headers include graph](dependencies/public-headers.svg)
## Foundation Support
[Open SVG](dependencies/foundation-support.svg) · [Graphviz source](dependencies/foundation-support.dot)

![foundation support include graph](dependencies/foundation-support.svg)
## Phylogenetics
[Open SVG](dependencies/phylogenetics.svg) · [Graphviz source](dependencies/phylogenetics.dot)

![phylogenetics include graph](dependencies/phylogenetics.svg)
## Gene Species Inference
[Open SVG](dependencies/gene-species-inference.svg) · [Graphviz source](dependencies/gene-species-inference.dot)

![gene species inference include graph](dependencies/gene-species-inference.svg)
## Tests A L
[Open SVG](dependencies/tests-a-l.svg) · [Graphviz source](dependencies/tests-a-l.dot)

![tests a l include graph](dependencies/tests-a-l.svg)
## Tests M Z
[Open SVG](dependencies/tests-m-z.svg) · [Graphviz source](dependencies/tests-m-z.dot)

![tests m z include graph](dependencies/tests-m-z.svg)
## Examples Other
[Open SVG](dependencies/examples-other.svg) · [Graphviz source](dependencies/examples-other.dot)

![examples other include graph](dependencies/examples-other.svg)
## Regeneration
After changing maintained C/H files or their includes, run:

```sh
python3 tools/module_map.py --write
python3 tools/dependency_graph.py
python3 tools/dependency_graph.py --check
```

Each diagram has an SVG rendering and a Graphviz DOT source-form file. DOT sources retain every node and include edge and can be rendered independently with `dot -Tsvg graph.dot -o graph.svg`. Regeneration requires Graphviz `dot`. Checking requires Python only. The checker verifies generated text, diagram input hashes and full-umbrella coverage. `dependencies/inventory.json` records every file and resolved repository include for machine inspection.
