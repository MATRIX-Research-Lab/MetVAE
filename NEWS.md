# MetVAE 0.99.1

* `metvae()` keeps a `SummarizedExperiment` assay in its original class
  (for example a `DelayedArray` or a sparse matrix) during the zero filters
  and realizes only the retained features and samples.
* The vignette discusses the choice of `feature_zero_threshold`.

# MetVAE 0.99.0

* First version, submitted to Bioconductor.
