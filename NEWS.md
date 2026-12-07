# ssdiff 0.2.0

* Ports the Python package ssdiff 4.1.1, tested to give its numbers on the same input.
* `fit_pls(ssd_gradients = N)` and `fit_regression(ssd_gradients = N)` return units that sum to `beta`. Both build them with `plskit::profiles()`.
* New `gradients = "profiles" | "factors"` on `fit_pls()` and `fit_regression()`. `"profiles"`, the default, rotates the parts by varimax on the document scores, recorded as `"docs"` in `fit_info$rotate` and `pls_info$rotate`. `"factors"` keeps the unrotated blocks, with `rotate` `NA`.
* New `gradients = "components" | "components_raw"` on `fit_pls()` only. Both split `beta` along the fit's `k` PLS weights, so `ssd_gradients` must equal `k`: part i is `beta` projected on weight i, and the parts sum to `beta`. `"components"` rotates the weights by varimax against the vocabulary, recorded as `"words"`, and orders the parts by size. `"components_raw"` keeps the unrotated weights in PLS order, with `rotate` `NA`.
* `fit_regression()`'s block cuts change: blocks now hold about equal shares of the squared coefficients, not equal counts of components.
* Rotated units (`"profiles"`, `"components"`) are ordered by size in standardized space. All units keep the model's sign, so `score_corr` can be negative. The norm of a unit's `beta` is now its real raw norm, not that of a unit vector.
* A block of components with no weight now raises a plskit error. On `fit_regression()`, so can a K above the rank of the document vectors, or a component whose singular value is close to zero.
* `fit_pls()` loses `rotate`.
* `pls_info$order` and `pls_info$signs` hold `NULL` for `fit_pls()` and `fit_regression()`. `fit_multipls()` keeps both.
* `fit_pls()` with a formula passes the covariates to plskit (`covariates`) instead of regressing them out of `y` and the document vectors first. Its tests permute under the covariates (Freedman-Lane) and hold their size with many covariates, where the earlier residualize-first test (Kennedy) ran liberal. `beta` of a formula fit is now in SD units of `y` itself, not of `y`'s residual, and the `k` diagnostic chain runs `split_exact`.
* `n_splits` of `fit_pls()` and `fit_multipls()` defaults to `NULL`, which uses plskit's default (32 in plskit 0.11). `fit_info$n_splits` and `test$n_splits` hold the count the test used; a fit without a test holds `NA`.
* p-values of `fit_pls()` and `fit_multipls()`, and the `k` that `k = "auto"` picks, change at the same seed: plskit 0.11 draws its random numbers with a new generator. Fits at a fixed `k` without a formula do not change.
* The tags `"default"`, `"en"` and `"en-dolma"` load `en-glove2024-dolma-2` (1,108,341 words), and `"en-wiki"` loads `en-glove2024-wikigiga-2` (1,154,380 words). Their neighbour lists drop punctuation, digits and markup tokens. The `-1` packs stay loadable by full name.
* Between n = 250 and 1000 the `k = 1` test of `fit_pls()` runs `split_exact` instead of `split_nb`.
* `verbose = TRUE` in `fit_pls()` and `fit_multipls()` shows ssdiff's own progress lines only; plskit 0.11 has no progress output.
* The sweep of `fit_regression()` skips a K above the rank of the document vectors (its last variance at or below 1e-10 of the largest): its row in the sweep table is `NA`, and it is never chosen as the best K. Before, such a K got a huge `beta` of arbitrary sign and could win.
* The aliased-coefficient error of `fit_regression()` names the first component with no estimate.
* `gradients = "components"` or `"components_raw"` with `ssd_gradients = 1` no longer raises.
* Needs plskit 0.11.0 or later and fastglmm 0.9.4 or later.

# ssdiff 0.1.0

* First release: an R port of the Python package ssdiff 4.0.1, tested
  against reference results written by Python.
* Wordpack embeddings by tag, name or file, with a shared download cache
  (`load_wordpack()`, `wordpack_cache()`, `set_abtt()`).
* Texts from strings or token lists (`ssd()`, `with_lexicon()`) and lexicon
  tools (`suggest_lexicon()`, `evaluate_lexicon()`).
* Four fits: `fit_regression()` (PCA regression with covariates, `ssd()`
  terms, several texts and, through fastglmm, random effects), `fit_pls()`
  and `fit_multipls()` (through plskit), and `fit_groups()`; `contrast()` of
  two gradients.
* Accessors for words, clusters, snippets and documents, `print()`,
  `summary()`, `predict()`, R's model generics, and the offline results page
  (`save_page()`).
