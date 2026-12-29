# Site mixtures and ascertainment

[Discrete character models](characters.md) · Include [`<curupixa/site_models.h>`](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/site_models.h) or `<curupixa/phylogenetics.h>` and link `curupixa::phylogenetics`.

A categorical feature may evolve slowly or rapidly, or follow one of several transition models. A site is one such feature observed across taxa. Use `crpx_site_likelihood_evaluate()` to average its likelihood across categories. Use `crpx_site_likelihood_reconstruct_marginals()` for the same score and conditional node probabilities. If certain constant columns were systematically discarded during data collection, condition on the rule used to retain the remaining columns. This adjustment is called ascertainment correction.

## Example with two binary traits

Suppose a dataset contains only traits present in at least one taxon. Each trait follows the same two-state process at one of two rates. Which trait is more likely to evolve rapidly?

```c
#include <curupixa/phylogenetics.h>
#include <stdio.h>

int main (void)
{
  const char *names[] = {"A", "B", "C"};
  /* Rows are traits, columns are taxa. Exclude traits absent from all three taxa. */
  const size_t values[] = {1, 0, 0,  1, 1, 1};
  const unsigned char exclude[] = {1, 0};
  crpx_tree *tree = NULL;
  crpx_character_data *data = NULL;
  crpx_substitution_model *model = NULL;
  crpx_site_likelihood_workspace *work = NULL;
  crpx_status status = crpx_tree_new_from_newick ("[&R] (A:0.1,B:0.2,C:0.3);", &tree, NULL);
  if (!status) status = crpx_character_data_new_from_states (names, 3, 2, 2, values, NULL, true, &data);
  if (!status) status = crpx_substitution_model_new_poisson (2, &model);
  if (!status) status = crpx_site_likelihood_workspace_new (&work);

  /* Before selection the slow and rapid classes have equal weight and mean rate one. */
  const crpx_site_category classes[] = {{model, 0.25, 1}, {model, 1.75, 1}};
  double log_likelihood;
  if (!status) status = crpx_site_likelihood_reconstruct_marginals (tree, data, classes, 2, exclude, NULL, work, &log_likelihood);
  if (!status) {
    printf ("Conditional log likelihood %.6f\n", log_likelihood);
    const size_t *pattern_index = crpx_character_data_site_patterns (data);
    for (size_t i = 0; i < 2; ++i) {
      const double *category_posterior = crpx_site_likelihood_category_probabilities (work, pattern_index[i]);
      const double *root_posterior = crpx_site_likelihood_node_probabilities (work, crpx_tree_root (tree), pattern_index[i]);
      printf ("Trait %zu  P(rapid) %.6f  P(root present) %.6f\n", i, category_posterior[1], root_posterior[1]);
    }
    /* If the survey also recorded four omitted traits, include that count. */
    status = crpx_site_likelihood_evaluate_with_omitted_count (work, 4, &log_likelihood);
    if (!status) printf ("Log likelihood with four omissions %.6f\n", log_likelihood);
  }
  if (status) fprintf (stderr, "%s\n", crpx_status_string (status));
  crpx_site_likelihood_workspace_free (work);
  crpx_substitution_model_free (model);
  crpx_character_data_free (data);
  crpx_tree_free (tree);
  return status != CRPX_OK;
}
```

The first trait requires a change somewhere on the tree. Its posterior probability of the rapid class is 0.853, compared with 0.339 for the constant trait. Averaging over both classes gives root presence probabilities of 0.431 and 0.991 respectively. The conditional log likelihood of both traits is $-3.490338$. Including four omitted all-absent traits gives a joint log likelihood of $-8.755537$.

## Specifying the model

Each `crpx_site_category` contains a borrowed substitution model, a positive rate multiplier and a positive weight. Use the same ordered alphabet for all categories. For free rates, supply the desired multipliers and weights directly. Their weighted mean rate determines the branch-length scale, so fix that mean to one when comparing models on a common scale. For different transition processes, supply a different model pointer per class. Weights are normalised internally. Pattern weights in [character data](characters.md#constructing-data) count replicate features.

For a mean-one gamma distribution use `crpx_site_categories_init_gamma(model, shape, count, categories)`. Supply space for `count` values of type `crpx_site_category`. Each rate is the conditional mean in an equal-probability interval, calculated by `crpx_discrete_gamma()` with shape and rate parameters both equal to `shape`. A bin rounded to zero gives `CRPX_ERROR_OUT_OF_RANGE`. The finite mixture approximates the continuous distribution.

Each site belongs to one category across the entire tree. Multiply the fixed lengths or exponential mean lengths by that category’s rate, including the combined edge at a collapsed root. Curupixá performs this scaling during evaluation. Pass `NULL` options for fixed lengths from the tree. Every component follows the [likelihood conventions](characters.md#one-analysis-workspace-per-worker) for polytomies, missing lengths and root interpretation. Logically unrooted trees require all components to satisfy detailed balance with their own root frequencies. For an unrooted tree with a binary storage root, use `collapse_binary_root=true` when integrating exponential lengths or using transition tables.

[Independent gamma lengths](characters.md#branch-length-grids-and-independent-gamma-lengths) allow a character's effective rate to vary from edge to edge. Combine them with a site category by supplying a gamma table of edge means. Each category scales the means before lookup, so the grid must cover the scaled range. The calculation replaces a biological zero by the chosen positive value before scaling. For a common gamma law or a common discrete length mixture, set the category rate to one and specify the desired mean or distribution in the model itself.

## Conditioning on selection

Filter entries describe the true tip states at collection. Set `exclude_constant[x] = 1` when a feature that has state $x$ at every tip was always omitted. Other entries must be zero.

| Collection rule | Filter |
| --- | --- |
| Retain every feature | `NULL` |
| Retain only variable characters (Lewis Mkv) | One byte set to 1 per state |
| Retain binary traits present at least once | `{1, 0}` |
| Retain copy counts above zero in at least one taxon | A 1 for state zero and zeros elsewhere |

For a single model use one category `{model, 1, 1}`. The filters assume independent collection decisions across characters and the same sampling frame across all tips. Use the conditional likelihood when the number of omissions is unknown. Screening just a subset of taxa, filtering by minor allele frequency or selecting on observed calls after measurement error requires a different selection model.

For a character with hidden states, constancy means that both the visible state and the hidden class agree at all tips. Use it only when the collection rule is defined on that full alphabet.

Let $E$ be the set of excluded constants, $\pi_c$ the normalised category weight before selection, $L_c(D)$ the ordinary likelihood of a pattern and $C_{cx}$ the probability that all true tip states equal $x$ in category $c$. Let $a_x(D)$ be the product of the tip likelihoods for $x$. The contribution $B_c(D)$ to the numerator for category $c$ and the retention probability $Z$ for the whole mixture are

$$
B_c(D)=L_c(D)-\sum_{x\in E} C_{cx}a_x(D),
\qquad
Z=\sum_c \pi_c\left(1-\sum_{x\in E}C_{cx}\right).
$$

The conditional log likelihood per pattern is $\log\sum_c\pi_c B_c(D)-\log Z$. Category posteriors are proportional to $\pi_c B_c(D)$. Applying a separate denominator to each category before mixing would distort these weights. An unambiguous variable pattern has $a_x(D)=0$ for every excluded state. With missing or uncertain observations, a compatible excluded assignment contributes to the raw likelihood, so it must also be removed from the numerator. Node reconstruction applies the same subtraction to each joint probability of the observations and node state before normalising.

### Known number of omitted characters

Use `crpx_site_likelihood_evaluate_with_omitted_count()` after evaluation or reconstruction when the survey recorded the total number $m$ of omitted characters. Each omitted character could have any excluded constant state. For an all-ones filter this is the Felsenstein ascertainment correction. A known count of zero is informative. For example, observing all ten characters and retaining all ten contributes a factor $Z^{10}$ relative to the likelihood conditional on retention. If the count is unknown, use the conditional score above.

Let $n$ be the sum of retained pattern weights. The log likelihood including the count is

$$
\ell_{\mathrm{count}} = \ell_{\mathrm{conditional}} + n \log Z + m \log(1-Z).
$$

The formula describes labelled characters. Integrating over unknown positions of the omitted characters adds $\log\binom{n+m}{m}$, constant across models on the same data. The API omits this term. Missing and ambiguous observations still contribute only through retained assignments. The count leaves each retained character's posterior unchanged for fixed parameters.

The workspace saves the joint log likelihood of retained observations before dividing by $Z$. It accumulates the probability of omitted constants directly across categories and computes the larger of $Z$ and $1-Z$ from the smaller. This preserves rare exclusions even when $Z$ rounds to one. Rescoring takes constant time and preserves all result vectors. A positive count requires an active filter. If its excluded constants have zero probability, a positive count gives $-\infty$.

## Results and cost

Create one `crpx_site_likelihood_workspace_new()` per worker. Reuse it for successive models or trees and release it with `crpx_site_likelihood_workspace_free()`. Inputs are borrowed during the call. The next evaluation or reconstruction invalidates borrowed result vectors, even on error. Copy any values you need to retain.

- `crpx_site_likelihood_log_retention()` gives $\log Z$.
- `crpx_site_likelihood_get_pattern_log_likelihoods()` gives unweighted conditional log likelihoods in compact pattern order. The scalar score sums them with pattern weights.
- `crpx_site_likelihood_category_probabilities()` gives a vector in category order. For an impossible pattern there is no posterior and the function returns `NULL`. Its log likelihood is $-\infty$. A zero-weight pattern contributes zero to the total.
- `crpx_site_likelihood_node_probabilities()` gives one marginal state vector after reconstruction. Reconstruction requires a possible outcome for every pattern, even at zero weight. A filter with zero probability of retaining any character also gives `CRPX_ERROR_INVALID_ARGUMENT`.

With $P$ patterns, $C$ categories, $K$ states, $N$ nodes and $F$ excluded constants, ordinary scoring prunes $C(P+F)$ columns. The workspace holds $O(PC+N+K)$ doubles in addition to the scalar pruning workspace and temporary columns. Marginal reconstruction adds $O(PNK)$ storage. Categories are accumulated one at a time. Constant columns are processed in blocks of at most $\max(1,\lfloor 2^{20}/(NK)\rfloor)$ columns. For each block the implementation prepares branch transitions afresh. Checking evidence against excluded states costs at most $O(CPFN)$ work. The extra node correction costs $O(CNK)$ per compatible pattern and excluded state pair.

If almost all characters are excluded, subtracting nearly equal probabilities can lose precision. Let $\epsilon$ denote the gap between 1 and the next larger `double` (`DBL_EPSILON`). When the difference of the two log probabilities is smaller than $64\sqrt{\epsilon}$ in magnitude, or rounding reverses their order, the evaluator instead sums disjoint retained events. Either the first tip has a state outside $E$, or it has some $x\in E$ and we identify the first later tip whose state differs from $x$. With $T$ tips this can cost up to $1+F(T-1)$ additional single-column evaluations per affected subtraction. It preserves small probabilities without changing the sampling rule. The [tests](https://github.com/leomrtns/curupixa/blob/main/tests/test_site_models.c) compare scores and every node marginal against direct enumeration and exercise this fallback on a branch of length $10^{-16}$.

## References

- [Yang (1994), *Maximum likelihood phylogenetic estimation from DNA sequences with variable rates over sites*](https://doi.org/10.1007/BF00160154) describes discrete gamma approximation.
- [Lewis (2001), *A likelihood approach to estimating phylogeny from discrete morphological character data*](https://doi.org/10.1080/106351501753462876) introduces the Mk model and conditioning on variable characters.
- [RAxML manual, `--asc-corr=felsenstein`](https://github.com/stamatak/standard-RAxML/blob/master/manual/NewManual.pdf) describes the correction with a known total number of omitted constant sites.
