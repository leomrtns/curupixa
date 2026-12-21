# Working on Curupixa
Keep this as the only agent-instruction file. Be concise and improve existing files before adding guides, audits or checklists. The user has repeatedly requested fewer files, simple paths and documentation organised by public headers and build targets. Do not copy personal instructions into the repository.

Read relevant headers and code before editing. Headers are the API reference: explain assumptions, ownership, errors, complexity and scientific references there; comment non-obvious implementation choices locally. Keep scientific explanations in the four component guides, and future ideas in `docs/developer.md`; read its roadmap when resuming work. Use UK English, plain prose, real headings and the surrounding style. Keep Markdown paragraphs on one source line. C uses two-space indentation and roughly 120 columns.

Do not add generated header copies, mandatory navigation annotations, freshness gates or regeneration duties. Entry READMEs must link actual headers and component guides and visibly show the small dependency hierarchy. Detailed include graphs are optional output in `build/`.

## Scientific and API invariants
Every tree/treespace carries logical rootedness. Default to rooted unless explicitly declared unrooted, including `(A,B,C)` as a rooted trifurcation. Storage orientation is not biological evidence. Honour declarations, preserve flags, reject contradictions and guard root-dependent operations. NJ/BioNJ produce unrooted trees; hierarchy/history generators produce rooted trees. Explicit rerooting marks rooted and warns when replacing a root. Preserve two-pass unrooted reconciliation. Recheck root guards and root invariance after changes.

Keep compact connectivity, shared uint64_t split operations and optional workspaces. Each worker owns mutable scratch and its random stream; share immutable preparations only as documented. Public scientific capabilities need public APIs; scratch/layouts stay private. Report errors/warnings through statuses and diagnostics/logger; never exit or abort inside the library. Validate binary-only assumptions without silently resolving polytomies.

Distinguish heuristics, bounds and exact results. Document unsupported cases and downstream compatibility changes in the component guide. Keep uploaded papers outside the repo, with paper-specific figure prefixes for reading copies.

## Verification
Measure against saved inputs and baseline outputs. Retain significant gains with readable code and acceptable memory; save timings, allocations, correctness checks and limitations beside the experiment. Preserve baselines and keep benchmark dependencies optional.

Run appropriate functional tests and installed-consumer checks when needed. CI handles portability; formatting/include-graph tools are optional. Preserve licence notices and provenance. Ask before system-wide changes, showing the command. Summarise outcomes without creating another report unless requested.
