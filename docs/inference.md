# Inference

[Capability map](README.md) · Include [`<curupixa/inference.h>`](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/inference.h) and link `curupixa::inference`.

To simulate a tree, choose a prior on the branching process or fit a distribution to sampled trees. To improve an existing tree, supply a scoring function for topology search. For a single representative tree see [consensus and representative trees](summaries.md).

| Topic | Methods |
| --- | --- |
| [Tree distributions and sampling](tree-distributions.md) | Draw an observed tree, combine observed subtree divisions or select compatible splits. Score topologies and find the most probable tree under a conditional clade distribution. |
| [Tree search and proposal acceptance](tree-search.md) | Improve a tree by swapping neighbouring subtrees, decide whether to accept a proposed change in a Markov chain or calculate the conditional probability of a reconciliation history. |
| [Tree priors, dates and molecular clocks](priors.md) | Sample branching times and rates, condition on a root split or coalescence deadline, calculate finite-branch lineage probabilities, convert times to substitution lengths and resample weighted candidate states. |
