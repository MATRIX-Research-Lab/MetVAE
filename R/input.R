# Input handling: abundance table and sample metadata, zero filters, cleaning,
# and the covariate design matrix. Pure R; no torch.

# Abundance table and metadata data.frame (or NULL) from a
# SummarizedExperiment, a matrix, or a data.frame. The table keeps its class
# (an assay may be a DelayedArray or a sparse matrix) and is not realized
# here; 'sample_dim' is the dimension that indexes the samples.
.as_abundance <- function(x, meta, assay_name, features_as_rows) {
    if (methods::is(x, "SummarizedExperiment")) {
        if (!is.null(meta)) {
            stop("'meta' must be NULL when 'x' is a SummarizedExperiment; ",
                 "covariates are read from colData(x).", call. = FALSE)
        }
        assay_name <- .select_assay(x, assay_name)
        data <- SummarizedExperiment::assay(x, assay_name,
                                            withDimnames = TRUE)
        meta <- as.data.frame(SummarizedExperiment::colData(x),
                              optional = TRUE)
        rownames(meta) <- colnames(x)
        sample_dim <- 2L
    } else if (is.matrix(x) || is.data.frame(x)) {
        if (is.data.frame(x) &&
            !all(vapply(x, is.numeric, logical(1L)))) {
            stop("All columns of the data.frame 'x' must be numeric.",
                 call. = FALSE)
        }
        data <- as.matrix(x)
        sample_dim <- if (features_as_rows) 2L else 1L
    } else {
        stop("'x' must be a SummarizedExperiment, a matrix, or a ",
             "data.frame.", call. = FALSE)
    }
    if (!is.numeric(as.matrix(data[0L, 0L, drop = FALSE]))) {
        stop("The abundance values must be numeric.", call. = FALSE)
    }
    list(data = .name_abundance(data, sample_dim), sample_dim = sample_dim,
         meta = meta)
}

# Dense samples x features double matrix from the abundance table. This is
# the only step that holds the table in memory.
.realize_abundance <- function(data, sample_dim) {
    if (sample_dim == 2L) {
        data <- BiocGenerics::t(data)
    }
    data <- as.matrix(data)
    storage.mode(data) <- "double"
    data
}

# Name of the assay to use; the first assay when 'assay_name' is NULL.
.select_assay <- function(x, assay_name) {
    available <- SummarizedExperiment::assayNames(x)
    if (length(SummarizedExperiment::assays(x)) == 0L) {
        stop("The SummarizedExperiment 'x' has no assay.", call. = FALSE)
    }
    if (is.null(assay_name)) {
        return(1L)
    }
    if (!is.character(assay_name) || length(assay_name) != 1L ||
        !assay_name %in% available) {
        stop("'assay_name' must be one of: ",
             paste(available, collapse = ", "), ".", call. = FALSE)
    }
    assay_name
}

# Assigns default names to an unnamed abundance table and rejects
# duplicated names. Samples are indexed by 'sample_dim'.
.name_abundance <- function(data, sample_dim) {
    feature_dim <- 3L - sample_dim
    dn <- dimnames(data)
    if (is.null(dn)) {
        dn <- list(NULL, NULL)
    }
    if (is.null(dn[[sample_dim]])) {
        dn[[sample_dim]] <- paste0("sample", seq_len(dim(data)[sample_dim]))
    }
    if (is.null(dn[[feature_dim]])) {
        dn[[feature_dim]] <- paste0("feature",
                                    seq_len(dim(data)[feature_dim]))
    }
    if (anyDuplicated(dn[[sample_dim]])) {
        stop("Sample names must be unique.", call. = FALSE)
    }
    if (anyDuplicated(dn[[feature_dim]])) {
        stop("Feature names must be unique.", call. = FALSE)
    }
    dimnames(data) <- dn
    data
}

# Checks that the covariate keys are columns of 'meta' with valid values.
.check_meta <- function(meta, cont_keys, cat_keys) {
    keys <- c(cont_keys, cat_keys)
    if (is.null(meta)) {
        if (length(keys) > 0L) {
            stop("Covariate keys were given but 'meta' is NULL.",
                 call. = FALSE)
        }
        return(invisible(NULL))
    }
    if (!is.data.frame(meta)) {
        stop("'meta' must be a data.frame with sample names as row names.",
             call. = FALSE)
    }
    if (anyDuplicated(c(cont_keys, cat_keys))) {
        stop("A covariate cannot be both continuous and categorical.",
             call. = FALSE)
    }
    absent <- setdiff(keys, colnames(meta))
    if (length(absent) > 0L) {
        stop("Covariate keys not found in the metadata: ",
             .head_list(absent), ".", call. = FALSE)
    }
    not_numeric <- !vapply(meta[cont_keys], is.numeric, logical(1L))
    if (any(not_numeric)) {
        stop("The continuous covariate '", cont_keys[not_numeric][1L],
             "' must be numeric.", call. = FALSE)
    }
    invisible(NULL)
}

# Centers and scales the continuous covariates over all rows of 'meta',
# using the population standard deviation; constant columns keep scale 1.
.scale_continuous <- function(meta, cont_keys) {
    if (is.null(meta) || is.null(cont_keys)) {
        return(meta)
    }
    meta[cont_keys] <- lapply(meta[cont_keys], function(v) {
        centered <- as.numeric(v) - mean(as.numeric(v), na.rm = TRUE)
        s <- sqrt(mean(centered^2, na.rm = TRUE))
        if (!is.finite(s) || s == 0) {
            s <- 1
        }
        centered / s
    })
    meta
}

# Reorders 'meta' to the sample names 'samples'; every sample must be
# present.
.align_meta <- function(samples, meta) {
    if (is.null(meta)) {
        return(NULL)
    }
    missing <- setdiff(samples, rownames(meta))
    if (length(missing) > 0L) {
        stop("The following sample names are missing in the sample ",
             "metadata: ", .head_list(missing), ".", call. = FALSE)
    }
    meta[samples, , drop = FALSE]
}
