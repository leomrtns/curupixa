# Inference

[Capability map](README.md) · Include [`<curupixa/inference.h>`](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/inference.h) and link `curupixa::inference`.

Use a tree prior to generate trees from model parameters or fit a distribution to a tree sample. For a point estimate see [consensus and representative trees](summaries.md).

| Topic | Methods |
| --- | --- |
| [Tree distributions and search](tree-search.md) | Sample observed or new topologies, optimise by NNI, calculate Metropolis acceptance and score DTL histories |
| [Tree priors, dates and molecular clocks](priors.md) | Sample branching times and rates, condition on a root split, convert times to substitution lengths and resample particles |
