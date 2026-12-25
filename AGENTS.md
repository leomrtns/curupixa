Keep this as the only agent-instruction file. 
Be concise and improve existing files before adding guides, audits or checklists. 
We must strive to have fewer files, simple paths and documentation organised by public headers and build targets. 
Do not copy personal information or copyrighted material into the repository.

Read relevant headers and code before editing. Keep unfinished ideas in `docs/developer.md` and read its roadmap when resuming work. Preserve surrounding conventions; C uses two-space indentation and roughly 120 columns.
## Documentation and comments
Document the public API both in headers and in `docs`. Headers must support correct calls; component guides must explain API use, prerequisites, ownership, errors and examples, alongside the scientific methods. Keep documentation organised by public headers and build targets, with clear links between these complementary explanations.

All implemented methods require technical and academic documentation: purpose, assumptions, mathematical definitions, algorithm, complexity, exactness and limitations, with appropriate references and figures where necessary. Comment code to explain its operation and reasoning, especially non-obvious implementation choices and departures from published algorithms. Keep implementation-specific contracts beside the code and in its API documentation; keep this file focused on durable principles. Lead with the recommended current API and give alternatives prominence according to their real use cases. Itemise references with a short account of what each supports.

Maintain the manual’s component → chapter structure when moving or adding APIs. Give each target a short guide, describe it on the capability map and mirror the same parents and order in the sidebar, linking each page exactly once and leaving internal headings on their page.

Cover every public capability in the manual. Let readers use one section independently, with a tested example from setup to interpreting the output. Keep local contents links on the page. Label departures to other chapters and list related entry points where readers will look for them, including specialised adapters.
Some concepts that may require more technical detail can go into a lower-level in the documentation hierarchy, separate
from the main documentation (like an appendix in a book, there should be only a few such documents, even if large). This technical requirement may be due to novelty, extensive benchmarking, or complexity of the concept. 

Keep each capability within a few links of its component on the documentation map, with tested examples and references nearby, future plans in the roadmap and a blank line after every Markdown table.

Simplifying documentation means consolidating information while preserving scientific substance. Before deleting or merging documentation, compare it with the replacement and verify that important API contracts, algorithm descriptions, references and figures survive in clearly identified locations. Do not claim complete coverage without checking implemented methods against their documentation.

Write the main documentation primarily for downstream developers, enabling them to find and use individual capabilities
with minimal reading. Preserve deeper technical and scientific knowledge for Curupixá maintainers (as an appendix in a
book), including insights from development discussions, design rationale, mathematical derivations, alternative algorithms, references and
benchmark findings. 

Where novelty, complexity or extensive analysis warrants further detail,
consolidate this material into a few substantial appendices, linked from the
relevant sections and optional for ordinary API use.
Preserve the reasons behind implementation decisions, including why promising alternatives were adopted, rejected or deferred.
### Technical and academic writing
Use UK English and natural, plain, precise academic prose in documentation and comments. Explain mechanisms and relationships with concrete verbs and consistent technical terms. Prefer readability to compressed information density. Define the units, denominator and scope of every reported score or threshold, distinguishing counts, weights, relative frequencies and cumulative coverage. Develop one main idea per paragraph; retain explanatory connections and examples that help readers understand. Preserve the author's terminology, structure and voice unless a change is necessary.

Avoid formulaic prose, promotional claims, unnecessary contrasts, noun stacking, repetitive sentence templates and lists used only for rhythm. Use active voice when a genuine actor matters; use passive voice when the actor is irrelevant or obvious. Do not personify analyses, evidence or methods merely to force active voice. When shortening text, remove redundancy before compressing syntax or discarding substantive explanation.

Keep Markdown paragraphs on one source line and use real, compact headings rather than bold section labels. Use `$...$` for inline maths and `$$` on separate lines for display equations; prefer inline maths for short expressions and avoid unnecessary boxed equations. Preserve paragraph breaks and the surrounding layout conventions.

Do not add generated header copies, mandatory navigation annotations, freshness gates or regeneration duties. Entry READMEs must link actual headers and component guides and visibly show the small dependency hierarchy. Detailed include graphs are optional output in `build/`.
## API naming
Use consistent, interpretable names across the whole library: the same operation gets the same verb and matching
constructor, workspace, result and mapping names. Distinguish scoring fixed inputs from searching alternatives; name
what varies and explain any dispatch from input metadata. Use `*_new()` / `*_free()` for owned object lifetimes and
`*_init()` for in-place initialisation. Avoid inconsistent model prefixes and new/old or fast/slow names. 
When renaming/removing an API, update callers, examples, tests and guides together and document downstream migration;
preserve frozen experiment records.
## Scientific and API invariants
For every tree operation, explicitly consider logical rootedness, branch-length meaning and availability, and multifurcations. Never infer biological rootedness from storage orientation. Honour declarations, document and validate each method's requirements, preserve relevant properties in derived outputs, and report contradictions or unsupported cases through recoverable errors and logging. Do not silently invent roots or lengths or resolve polytomies. Recheck these concerns and applicable root invariance when adding or changing algorithms; record method-specific conventions in the relevant headers and component guide.

Prefer compact phylogenetic tree data structures, reusable bitset operations and separate, reusable workspaces; let benchmarks guide implementation choices.
Keep execution portable and serial by default. Prefer compiler-friendly loops, reusable workspaces and batch APIs. Make parallelism explicit and caller-controlled, respect downstream thread budgets and reproducibility, and leave MPI and process-wide settings to the application. Retain hardware-specific code only for measured gains that justify its complexity and memory cost.
Each worker owns mutable scratch and its random stream; share immutable preparations only as documented.
Compose algorithms freely across Curupixa targets in dependency order. Expose reusable operations individually and leave application-specific workflow choices to client programs.
Expose scientific capabilities through public APIs; keep implementation details private. Report errors and warnings through statuses and diagnostics/logger; never exit or abort inside the library. Validate binary-tree requirements without silently resolving polytomies.

Distinguish heuristics, bounds and exact results. Document unsupported cases and downstream compatibility changes in the component guide. Keep uploaded papers outside the repo, with paper-specific figure prefixes for reading copies.

Treat scoring/optimisation and statistical significance as separate capabilities, even when a paper combines them.
Expose the calculation independently; do not assume its implementation requires the paper’s randomisation or testing
procedure. Keep statistical tests optional and composable with different scores. Expect scoring/optimisation to run
repeatedly: prioritise efficient evaluation, reusable preparation and workspaces, independently of any statistical
testing.

## Verification
Measure against saved inputs and baseline outputs. Retain significant gains with readable code and acceptable memory; save timings, allocations, correctness checks and limitations beside the experiment. Preserve baselines and keep benchmark dependencies optional.

Run appropriate functional tests and installed-consumer checks when needed. CI handles portability; formatting/include-graph tools are optional. Preserve licence notices and provenance. Ask before system-wide changes, showing the command. Summarise outcomes without creating another report unless requested.
## Coding structure: compact, shallow hierarchies
Organise code, dependencies, documentation and comments around a clear shallow tree hierarchy.
1. Give each concept one primary home. Avoid cycles, duplication and unnecessary cross-links. Allow shared dependencies and direct references to related concepts.
2. Aim for at most four children per node. When adding more, reconsider the grouping. Avoid artificial subdivisions created solely to meet this target.
3. Keep documentation within four levels where practical. Increase technical detail with depth. Make every level independently informative and its children easy to discover.
