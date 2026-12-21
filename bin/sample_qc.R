#!/usr/bin/env Rscript

#==============================================================================
# sample_qc.R
#
# Quality check of the samples before any differential expression, without
# using the experimental design. Per-sample metrics, a PCA, the association
# of each principal component with the metadata, sample-to-sample
# correlations and confounded metadata columns are saved in one Rds for the
# Quarto report (sample_qc.qmd). A summary is printed to the log and samples
# that deviate from the rest are flagged.
#
# Input:
#   - metadata csv/tsv with one row per sample; --sample_col holds the id
#   - tx2gene tsv from salmon (transcript id and gene id in the first two
#     columns, no header; a third column is used as the gene name)
#   - quant.sf files under --quant_dir, one folder per sample (the folder
#     name is the sample id). The mapping rate is read from
#     aux_info/meta_info.json in the same folder, when it is there.
#
# Method:
#   Gene counts are imported with tximport. PCA as in DESeq2::plotPCA():
#   vst(blind = TRUE), then prcomp() on the --ntop most variable genes.
#   Each of the first PCs is regressed on every metadata column and
#   technical metric (R2 and F-test p-value of lm(PC ~ variable)).
#   Correlations are Spearman, on the vst values of the genes with at least
#   --min_count reads in half of the samples; samples are clustered on
#   1 - correlation with average linkage. Pairs of categorical columns are
#   compared with Cramer's V. A sample is flagged when a metric is more than
#   --mad median absolute deviations, and at least a minimum difference
#   (min_diff in Settings), from the median, on the bad side only (low
#   library size, mapping rate, detected genes or correlation; high share
#   of reads in the 10 most abundant genes).
#
# Tissue check (with --markers, skipped without):
#   A marker file lists gene sets that should be expressed in the tissue
#   (identity, e.g. spermatid genes for sperm) and sets from cells that
#   should not be there (contaminant, e.g. blood or epididymal epithelium).
#   Each set gets a score per sample, the mean log2(CPM + 1) of its genes,
#   and each role the mean of its set scores. Samples with a low identity
#   or a high contaminant score are flagged as above. The scores are also
#   tested against the PCs, and the genes driving PC1 and PC2 are tested
#   for marker genes (Fisher's test against all expressed genes), as in the
#   EM-seq sample QC.
#
# Usage:
# > Rscript sample_qc.R --metadata metadata.csv --tx2gene tx2gene.tsv \
#     --quant_dir star_salmon
# > Rscript sample_qc.R --columns id,season,year
# > Rscript sample_qc.R --tissue sperm --markers sperm_mouse.tsv
#
# Container:
# > docker://ghcr.io/andreyhgl/deseq2-env:f070b01
#==============================================================================


#---- Parse arguments ---------------------------------------------------------

parse_args <- function(defaults, args = commandArgs(trailingOnly = TRUE)) {
  if (length(args) %% 2 != 0) stop("Arguments must be --key value pairs")

  is_key <- seq_along(args) %% 2 == 1
  keys <- sub("^--", "", args[is_key])
  vals <- args[!is_key]

  unknown <- setdiff(keys, names(defaults))
  if (length(unknown) > 0) {
    stop("Unknown argument(s): --", paste(unknown, collapse = ", --"))
  }

  for (i in seq_along(keys)) {
    # methods::as() preserves the class based on the default value
    defaults[[keys[i]]] <- methods::as(vals[i], class(defaults[[keys[i]]]))
  }

  defaults
}

# Default
defaults <- list(
  prefix = "sample_qc",
  metadata = "metadata/metadata.csv",
  tx2gene = "results/star_salmon/salmon.merged.tx2gene.tsv",
  quant_dir = "results/star_salmon/",
  sample_col = "sample",
  columns = "",
  ntop = 500L,
  min_count = 10L,
  mad = 3,
  tissue = "",
  markers = ""
)

opt <- parse_args(defaults)

cat("\n > Arguments:\n---------------------------------\n")
cat(sprintf(" > %-14s : %s\n", names(opt), unlist(opt)), sep = "")
cat(strrep("-", 33), "\n")


#---- Environment -------------------------------------------------------------

suppressPackageStartupMessages({
  library(DESeq2)
  library(tximport)
  library(gtools)
  library(jsonlite)
})


#---- Settings ----------------------------------------------------------------

# Principal components kept per sample, and tested against the metadata
n_pcs <- 5

# A numeric column with more unique values than this is continuous; with
# fewer it is treated as groups (e.g. year or dose)
max_numeric_levels <- 8

# Top genes reported: per PC by loading, and by share of all reads
n_top_genes <- 10

# Points of each sample's count density curve
density_n <- 256

# Smallest distance from the median that is flagged, whatever the MAD.
# Keeps tight metrics (e.g. a mapping rate of 99.1 vs 99.5 %) from giving
# trivial outliers. Units are those of the tested values.
min_diff <- c(
  library_size = log10(2), # half the median (tested on log10)
  pct_mapped = 5,          # percentage points
  detected_genes = 2000,
  top10_pct = 5,           # percentage points
  median_cor = 0.02,
  identity_score = 1,      # log2(CPM + 1), i.e. two-fold
  contaminant_score = 1
)

# Genes with the largest loadings on each PC that are tested for marker
# genes (per PC, both signs together)
n_marker_loadings <- 100

# Output files
out_rds <- paste0(opt$prefix, ".Rds")
out_table <- paste0(opt$prefix, "_samples.tsv")


#---- Functions ---------------------------------------------------------------

print_section <- function(title) {
  cat("\n > ", title, "\n", strrep("-", 33), "\n", sep = "")
}

# Find all quant.sf files; the parent folder name is used as sample id
find_quant_files <- function(path) {
  files <- list.files(
    path = path,
    pattern = "^quant\\.sf$",
    recursive = TRUE,
    full.names = TRUE
  ) |>
    normalizePath()

  if (length(files) == 0) stop("No quant.sf files found in: ", path)

  names(files) <- basename(dirname(files))
  files[mixedorder(names(files))]
}

read_table <- function(path, ...) {
  sep <- if (grepl("\\.csv(\\.gz)?$", path)) "," else "\t"
  read.delim(path, sep = sep, ...)
}

# Transcript to gene table, with a gene name when there is a third column
read_tx2gene <- function(path) {
  tx2gene <- read_table(path, header = FALSE)
  if (ncol(tx2gene) < 2) stop("tx2gene needs at least 2 columns: ", path)

  # Drop a header row, e.g. "transcript_id  gene_id  gene_name"
  if (grepl("^(tx|transcript)", tx2gene[1, 1], ignore.case = TRUE)) {
    tx2gene <- tx2gene[-1, ]
  }

  if (ncol(tx2gene) < 3) tx2gene[[3]] <- tx2gene[[2]]
  tx2gene <- tx2gene[, 1:3]
  colnames(tx2gene) <- c("tx_id", "gene_id", "gene_name")
  tx2gene
}

# Metadata with a `sample` column that matches the quant folder names
read_metadata <- function(path, sample_col) {
  meta <- read_table(path)

  if (!sample_col %in% colnames(meta)) {
    stop("Column '", sample_col, "' is missing from the metadata: ", path)
  }

  meta$sample <- as.character(meta[[sample_col]])
  dup <- unique(meta$sample[duplicated(meta$sample)])
  if (length(dup) > 0) stop("Duplicated samples in metadata: ", toString(dup))

  meta
}

# Metadata columns to check: --columns, or every column that can separate
# samples (not constant, and not unique per sample unless it is numeric)
choose_columns <- function(meta, columns, sample_col) {
  if (columns != "") {
    cols <- strsplit(columns, "[,[:space:]]+")[[1]]
    cols <- cols[cols != ""]

    missing <- setdiff(cols, colnames(meta))
    if (length(missing) > 0) {
      stop("Column(s) missing from metadata: ", toString(missing))
    }
    return(cols)
  }

  cols <- setdiff(colnames(meta), c("sample", sample_col))
  keep <- vapply(cols, function(col) {
    x <- meta[[col]]
    n_unique <- length(unique(x[!is.na(x)]))
    n_unique >= 2 && (is.numeric(x) || n_unique < sum(!is.na(x)))
  }, logical(1))

  cols[keep]
}

# "continuous" for numeric columns with many values, else "categorical"
column_type <- function(x) {
  n_unique <- length(unique(x[!is.na(x)]))
  if (is.numeric(x) && n_unique > max_numeric_levels) {
    "continuous"
  } else {
    "categorical"
  }
}

# Factor with "0" / "control" first (the reference level), then the remaining
# levels in natural order (a2 before a10). NA stays NA.
as_ordered_factor <- function(x) {
  lvls <- unique(as.character(x[!is.na(x)]))
  lvls <- lvls[mixedorder(lvls)]
  ref <- lvls[tolower(lvls) %in% c("0", "control")]
  factor(as.character(x), levels = c(ref, setdiff(lvls, ref)))
}

# Reads processed and mapped by salmon, from aux_info/meta_info.json
salmon_stats <- function(files) {
  stats <- lapply(names(files), function(sample) {
    json <- file.path(dirname(files[[sample]]), "aux_info", "meta_info.json")
    info <- if (file.exists(json)) fromJSON(json) else list()

    num <- function(field) {
      if (is.null(info[[field]])) NA_real_ else as.numeric(info[[field]])
    }

    data.frame(
      sample = sample,
      n_processed = num("num_processed"),
      pct_mapped = num("percent_mapped")
    )
  })

  do.call(rbind, stats)
}

# Import quant files into a DESeq2 dataset. The design is ~ 1: QC must not
# depend on the experimental design.
build_dds <- function(meta, tx2gene, files) {
  cat(sprintf(" > Importing %d quant files...\n", length(files)))
  t0 <- Sys.time()

  txi <- suppressMessages(
    tximport(files, type = "salmon", tx2gene = tx2gene[, 1:2])
  )

  cat(sprintf(
    " > %d genes x %d samples (%.0f s)\n",
    nrow(txi$counts),
    ncol(txi$counts),
    as.numeric(difftime(Sys.time(), t0, units = "secs"))
  ))

  # Levels of samples without a quant file are dropped
  meta <- meta[match(colnames(txi$counts), meta$sample), , drop = FALSE] |>
    droplevels()
  rownames(meta) <- meta$sample

  cat(" > Building DESeq2 dataset: (design ~ 1)...\n")
  suppressMessages(
    DESeqDataSetFromTximport(txi, colData = meta, design = ~ 1)
  )
}

# Variance-stabilised values, blind to the design
run_vst <- function(dds) {
  # vst() estimates the dispersion trend on a 1000-gene subset
  vsd <- if (nrow(dds) < 1000) {
    varianceStabilizingTransformation(dds, blind = TRUE)
  } else {
    vst(dds, blind = TRUE)
  }
  assay(vsd)
}

# PCA of the ntop most variable genes (as plotPCA)
run_pca <- function(mat, ntop) {
  top <- order(MatrixGenerics::rowVars(mat), decreasing = TRUE)
  top <- head(top, min(ntop, nrow(mat)))
  pca <- prcomp(t(mat[top, , drop = FALSE]))

  list(
    x = pca$x,
    rotation = pca$rotation,
    var_pct = 100 * pca$sdev^2 / sum(pca$sdev^2),
    n_genes = length(top)
  )
}

# Share of a sample's reads in its n most abundant genes (%)
top_share <- function(cnt, n) {
  apply(cnt, 2, function(x) {
    100 * sum(head(sort(x, decreasing = TRUE), n)) / sum(x)
  })
}

# The genes with the largest mean share of the reads over the samples
top_genes_table <- function(cnt, gene_names, n) {
  share <- 100 * t(t(cnt) / colSums(cnt))
  top <- head(order(rowMeans(share), decreasing = TRUE), n)

  data.frame(
    gene_id = rownames(cnt)[top],
    gene_name = unname(gene_names[rownames(cnt)[top]]),
    mean_pct = round(rowMeans(share)[top], 2),
    max_pct = round(apply(share[top, , drop = FALSE], 1, max), 2),
    row.names = NULL
  )
}

# The genes with the largest absolute loading on each of the first PCs
loadings_table <- function(pca, gene_names, n_pcs, n) {
  tables <- lapply(seq_len(n_pcs), function(i) {
    load <- pca$rotation[, i]
    top <- head(order(abs(load), decreasing = TRUE), n)

    data.frame(
      pc = paste0("PC", i),
      gene_id = names(load)[top],
      gene_name = unname(gene_names[names(load)[top]]),
      loading = round(unname(load[top]), 3),
      row.names = NULL
    )
  })

  do.call(rbind, tables)
}

# Density curve of log2(CPM + 1) per sample, on a shared grid
density_table <- function(cnt) {
  lcpm <- log2(1e6 * t(t(cnt) / colSums(cnt)) + 1)
  upper <- max(lcpm)

  curves <- lapply(colnames(lcpm), function(sample) {
    d <- density(lcpm[, sample], from = 0, to = upper, n = density_n)
    data.frame(sample = sample, x = d$x, y = d$y)
  })

  do.call(rbind, curves)
}

# R2 and p-value of lm(pc ~ x); NA when x cannot be tested
pc_fit <- function(pc, x) {
  na <- c(r2 = NA_real_, p = NA_real_)

  ok <- !is.na(x) & !is.na(pc)
  pc <- pc[ok]
  x <- if (is.factor(x)) droplevels(x[ok]) else x[ok]

  n_unique <- length(unique(x))
  n_params <- if (is.factor(x)) n_unique else 2
  # Needs variation in x and residual degrees of freedom
  if (n_unique < 2 || length(pc) - n_params < 1) return(na)

  fit <- tryCatch(summary(lm(pc ~ x)), error = function(e) NULL)
  if (is.null(fit) || is.null(fit$fstatistic)) return(na)

  f <- fit$fstatistic
  c(
    r2 = fit$r.squared,
    p = unname(pf(f[1], f[2], f[3], lower.tail = FALSE))
  )
}

# One row per PC and variable; padj is BH over all tests
pc_association <- function(pcs, variables) {
  rows <- lapply(colnames(pcs), function(pc) {
    fits <- vapply(variables, function(x) pc_fit(pcs[, pc], x), numeric(2))

    data.frame(
      pc = pc,
      variable = names(variables),
      r2 = fits["r2", ],
      p = fits["p", ],
      row.names = NULL
    )
  })

  assoc <- do.call(rbind, rows)
  assoc$padj <- p.adjust(assoc$p, method = "BH")
  assoc
}

# Cramer's V of two categorical columns, and whether one is nested in the
# other (each level of one column occurs with a single level of the other)
compare_columns <- function(meta, a, b) {
  tab <- table(meta[[a]], meta[[b]], dnn = c(a, b))
  tab <- tab[rowSums(tab) > 0, colSums(tab) > 0, drop = FALSE]
  if (nrow(tab) < 2 || ncol(tab) < 2) return(NULL)

  chi2 <- suppressWarnings(chisq.test(tab, correct = FALSE)$statistic)
  v <- sqrt(unname(chi2) / (sum(tab) * (min(dim(tab)) - 1)))

  a_in_b <- all(rowSums(tab > 0) == 1)
  b_in_a <- all(colSums(tab > 0) == 1)
  nested <- if (a_in_b && b_in_a) {
    "identical grouping"
  } else if (a_in_b) {
    paste(a, "within", b)
  } else if (b_in_a) {
    paste(b, "within", a)
  } else {
    ""
  }

  list(
    pair = data.frame(
      column_1 = a,
      column_2 = b,
      n = sum(tab),
      cramers_v = round(v, 3),
      nested = nested
    ),
    table = tab
  )
}

# TRUE where x is more than k MADs, and at least min_diff, from the median,
# on one side only
is_outlier <- function(x, k, side = c("low", "high"), min_diff = 0) {
  side <- match.arg(side)
  centre <- median(x, na.rm = TRUE)
  limit <- max(k * mad(x, na.rm = TRUE), min_diff, na.rm = TRUE)
  if (limit == 0) return(rep(FALSE, length(x)))

  dev <- if (side == "low") centre - x else x - centre
  out <- dev > limit
  !is.na(out) & out
}

# "low library size, low correlation" per sample; "" when nothing is flagged.
# The marker checks are added when the samples have marker scores
flag_samples <- function(samples, k, min_diff, tissue = NULL) {
  test <- function(metric, side, x = samples[[metric]]) {
    is_outlier(x, k, side, min_diff[[metric]])
  }
  log_lib <- log10(samples$library_size)

  checks <- list(
    "low library size" = test("library_size", "low", log_lib),
    "low mapping rate" = test("pct_mapped", "low"),
    "few detected genes" = test("detected_genes", "low"),
    "high top-10 share" = test("top10_pct", "high"),
    "low correlation" = test("median_cor", "low")
  )

  if (!is.null(tissue)) {
    checks[[paste("low", tissue, "markers")]] <- test("identity_score", "low")
    checks[["high contaminant markers"]] <- test("contaminant_score", "high")
  }

  flagged <- do.call(cbind, checks)
  apply(flagged, 1, function(row) toString(colnames(flagged)[row]))
}

# Number of samples flagged for one reason
flag_count <- function(reason) sum(grepl(reason, samples$flags, fixed = TRUE))

# Min, median and max of a metric, as text
metric_range <- function(x, digits = 0) {
  if (all(is.na(x))) return(rep("NA", 3))
  formatC(
    c(min(x, na.rm = TRUE), median(x, na.rm = TRUE), max(x, na.rm = TRUE)),
    format = "f",
    digits = digits,
    big.mark = ","
  )
}

# "sperm" -> "Sperm"
capitalise <- function(x) paste0(toupper(substr(x, 1, 1)), substring(x, 2))

# Marker file: set, role (identity / contaminant), match (symbol / regex)
# and gene, tab separated; lines starting with # are comments
read_markers <- function(path) {
  m <- read.delim(path, comment.char = "#", strip.white = TRUE)

  missing <- setdiff(c("set", "role", "match", "gene"), colnames(m))
  if (length(missing) > 0) {
    stop("Marker file lacks column(s) ", toString(missing), ": ", path)
  }

  bad_role <- setdiff(m$role, c("identity", "contaminant"))
  if (length(bad_role) > 0) {
    stop("Marker role must be identity or contaminant: ", toString(bad_role))
  }

  bad_match <- setdiff(m$match, c("symbol", "regex"))
  if (length(bad_match) > 0) {
    stop("Marker match must be symbol or regex: ", toString(bad_match))
  }

  # A set name must belong to one role
  roles <- tapply(m$role, m$set, function(r) length(unique(r)))
  if (any(roles > 1)) {
    stop("Set(s) with both roles: ", toString(names(roles)[roles > 1]))
  }

  m
}

# One row per marker gene found in the annotation, matched on the gene name
# or the Ensembl id without version. A marker that matches no gene gets one
# row with gene_id NA, so it can be reported as not found
resolve_markers <- function(markers, gene_ids, gene_names) {
  names_here <- unname(gene_names[gene_ids])
  names_here[is.na(names_here)] <- gene_ids[is.na(names_here)]
  ids_plain <- sub("\\.[0-9]+$", "", gene_ids)

  rows <- lapply(seq_len(nrow(markers)), function(i) {
    g <- markers$gene[i]
    hit <- if (markers$match[i] == "regex") {
      grepl(g, names_here)
    } else {
      names_here == g | ids_plain == g
    }
    found <- any(hit)

    data.frame(
      set = markers$set[i],
      role = markers$role[i],
      marker = g,
      gene_id = if (found) gene_ids[hit] else NA_character_,
      gene_name = if (found) names_here[hit] else NA_character_
    )
  })

  genes <- do.call(rbind, rows)
  dup <- duplicated(genes[, c("set", "gene_id")]) & !is.na(genes$gene_id)
  genes[!dup, ]
}

# log2(CPM + 1) of the given genes. Genes without any reads were dropped
# from cnt and are 0
marker_lcpm <- function(cnt, ids) {
  out <- matrix(
    0,
    nrow = length(ids),
    ncol = ncol(cnt),
    dimnames = list(ids, colnames(cnt))
  )
  here <- ids %in% rownames(cnt)
  sub_cnt <- cnt[ids[here], , drop = FALSE]
  out[here, ] <- log2(1e6 * t(t(sub_cnt) / colSums(cnt)) + 1)
  out
}

# Score of each set per sample: the mean log2(CPM + 1) of its genes. The
# score of a role is the mean of its set scores, so every set counts the
# same whatever its size. The share of all reads in the role's genes is
# kept as a plain-number companion
marker_scores <- function(cnt, genes) {
  found <- genes[!is.na(genes$gene_id), ]
  lcpm <- marker_lcpm(cnt, unique(found$gene_id))

  sets <- unique(found[, c("set", "role")])
  set_scores <- vapply(sets$set, function(s) {
    g <- unique(found$gene_id[found$set == s])
    colMeans(lcpm[g, , drop = FALSE])
  }, numeric(ncol(cnt)))
  set_scores <- matrix(
    set_scores,
    nrow = ncol(cnt),
    dimnames = list(colnames(cnt), sets$set)
  )

  role_score <- function(role) {
    s <- sets$set[sets$role == role]
    if (length(s) == 0) return(rep(NA_real_, ncol(cnt)))
    rowMeans(set_scores[, s, drop = FALSE])
  }

  role_pct <- function(role) {
    g <- intersect(found$gene_id[found$role == role], rownames(cnt))
    100 * colSums(cnt[g, , drop = FALSE]) / colSums(cnt)
  }

  long <- data.frame(
    sample = rep(colnames(cnt), times = nrow(sets)),
    set = rep(sets$set, each = ncol(cnt)),
    role = rep(sets$role, each = ncol(cnt)),
    score = round(as.vector(set_scores), 3),
    row.names = NULL
  )

  list(
    long = long,
    identity_score = role_score("identity"),
    contaminant_score = role_score("contaminant"),
    identity_pct = role_pct("identity"),
    contaminant_pct = role_pct("contaminant"),
    mean_cpm = rowMeans(2^lcpm - 1)
  )
}

# Per set: the markers in the file, the genes found in the annotation, the
# genes with a mean CPM of at least 1, and the markers not found
marker_set_table <- function(genes, mean_cpm) {
  sets <- unique(genes[, c("set", "role")])

  rows <- lapply(seq_len(nrow(sets)), function(i) {
    g <- genes[genes$set == sets$set[i], ]
    ids <- unique(g$gene_id[!is.na(g$gene_id)])
    cpm <- mean_cpm[ids]

    data.frame(
      set = sets$set[i],
      role = sets$role[i],
      markers = length(unique(g$marker)),
      found = length(ids),
      detected = sum(cpm >= 1, na.rm = TRUE),
      not_found = toString(unique(g$marker[is.na(g$gene_id)]))
    )
  })

  do.call(rbind, rows)
}

# Marker genes among the genes driving each of the first PCs: the n genes
# with the largest absolute loadings, split by the sign of the loading.
# "with identity" is the side that is higher in the samples with the higher
# identity score. Each block is compared with all other expressed genes
# (Fisher's exact test), as the CpG blocks in the EM-seq sample QC
marker_enrichment <- function(pca, pcs, identity_score, genes, universe,
                              n, n_pcs) {
  found <- genes[!is.na(genes$gene_id), ]
  rows <- list()

  for (i in seq_len(n_pcs)) {
    load <- pca$rotation[, i]
    top <- head(order(abs(load), decreasing = TRUE), n)
    top_genes <- names(load)[top]
    top_sign <- sign(load[top])

    r <- suppressWarnings(cor(pcs[, i], identity_score))
    s <- if (is.na(r) || r >= 0) 1 else -1

    blocks <- list(
      "with identity" = top_genes[top_sign == s],
      "against identity" = top_genes[top_sign == -s]
    )

    for (b in names(blocks)) {
      in_block <- universe %in% blocks[[b]]

      for (role in c("identity", "contaminant")) {
        role_ids <- unique(found$gene_id[found$role == role])
        if (length(role_ids) == 0) next
        is_marker <- universe %in% role_ids

        tab <- table(
          factor(in_block, levels = c(TRUE, FALSE)),
          factor(is_marker, levels = c(TRUE, FALSE))
        )
        ft <- fisher.test(tab)
        hits <- universe[in_block & is_marker]

        rows[[length(rows) + 1]] <- data.frame(
          pc = paste0("PC", i),
          block = b,
          role = role,
          genes = sum(in_block),
          markers = length(hits),
          pct = round(100 * mean(is_marker[in_block]), 1),
          background_pct = round(100 * mean(is_marker[!in_block]), 1),
          odds_ratio = round(unname(ft$estimate), 2),
          p = ft$p.value,
          marker_genes = toString(
            found$gene_name[match(hits, found$gene_id)]
          )
        )
      }
    }
  }

  out <- do.call(rbind, rows)
  out$padj <- p.adjust(out$p, method = "BH")
  out
}

# Remove the prefix shared by all names, cut back to its last
# non-alphanumeric delimiter ("sperm_2", "sperm_10" -> "2", "10").
strip_common_prefix <- function(x) {
  if (length(x) == 0) {
    return(x)
  }

  chars <- strsplit(x, "")
  n <- min(lengths(chars))
  i <- 0
  while (i < n && all(vapply(chars, `[`, "", i + 1) == chars[[1]][i + 1])) {
    i <- i + 1
  }

  prefix <- sub("[[:alnum:]]*$", "", substr(x[1], 1, i))
  substring(x, nchar(prefix) + 1)
}


#---- Import datasets ---------------------------------------------------------

meta <- read_metadata(opt$metadata, opt$sample_col)
tx2gene <- read_tx2gene(opt$tx2gene)
files <- find_quant_files(opt$quant_dir)
if (!any(names(files) %in% meta$sample)) {
  names(files) <- strip_common_prefix(names(files))
}

#---- Code --------------------------------------------------------------------

# Samples: only those with both metadata and a quant file are checked
meta_only <- setdiff(meta$sample, names(files))
quant_only <- setdiff(names(files), meta$sample)
files <- files[names(files) %in% meta$sample]

if (length(files) < 3) {
  stop(
    "Sample QC needs at least 3 samples with metadata and a quant.sf, found ",
    length(files), ". Check --sample_col: metadata has ",
    toString(head(meta$sample, 3)), "; quant folders are ",
    toString(head(c(names(files), quant_only), 3))
  )
}

cols <- choose_columns(meta, opt$columns, opt$sample_col)
col_types <- vapply(cols, function(col) column_type(meta[[col]]), "")
cat_cols <- cols[col_types == "categorical"]
meta[cat_cols] <- lapply(meta[cat_cols], as_ordered_factor)

print_section("Samples")
cat(sprintf(" > %-22s : %d\n", "With metadata and quant", length(files)))
cat(sprintf(" > %-22s : %d\n", "Metadata, no quant", length(meta_only)))
cat(sprintf(" > %-22s : %d\n", "Quant, no metadata", length(quant_only)))
if (length(meta_only) > 0) cat("   -", toString(meta_only), "\n")
if (length(quant_only) > 0) cat("   -", toString(quant_only), "\n")

# Counts
dds <- build_dds(meta, tx2gene, files)
meta <- as.data.frame(colData(dds))
n_quantified <- nrow(dds)
# Every quantified gene, so markers without reads are reported as found
# but not detected, and not as missing from the annotation
all_genes <- rownames(dds)

dds <- dds[rowSums(counts(dds)) > 0, ]
cnt <- counts(dds)
n_samples <- ncol(cnt)

gene_names <- setNames(tx2gene$gene_name, tx2gene$gene_id)
gene_names <- gene_names[!duplicated(names(gene_names))]

size_factor <- tryCatch(
  estimateSizeFactorsForMatrix(cnt),
  error = function(e) rep(NA_real_, n_samples)
)

# PCA and correlations on the variance-stabilised values
cat(" > Variance-stabilising the counts (vst, blind)...\n")
mat <- run_vst(dds)
pca <- run_pca(mat, opt$ntop)
n_pcs <- min(n_pcs, ncol(pca$x))
pcs <- pca$x[colnames(cnt), seq_len(n_pcs), drop = FALSE]

expressed <- rowSums(cnt >= opt$min_count) >= ceiling(n_samples / 2)
if (sum(expressed) < 10) {
  stop(
    "Fewer than 10 genes have ", opt$min_count,
    " reads in half of the samples; lower --min_count"
  )
}

cor_mat <- cor(mat[expressed, , drop = FALSE], method = "spearman")
median_cor <- vapply(seq_len(n_samples), function(i) {
  median(cor_mat[i, -i])
}, numeric(1))
clustering <- hclust(as.dist(1 - cor_mat), method = "average")

# One row per sample
salmon <- salmon_stats(files)
salmon <- salmon[match(colnames(cnt), salmon$sample), ]

samples <- data.frame(
  sample = colnames(cnt),
  meta[colnames(cnt), cols, drop = FALSE],
  n_processed = salmon$n_processed,
  pct_mapped = round(salmon$pct_mapped, 2),
  library_size = round(colSums(cnt)),
  detected_genes = colSums(cnt > 0),
  top10_pct = round(top_share(cnt, 10), 2),
  size_factor = round(size_factor, 3),
  median_cor = round(median_cor, 4),
  round(pcs, 3),
  row.names = NULL,
  check.names = FALSE
)

# Tissue check, only with --markers. The label names the tissue in the
# flags and the report: --tissue, or else the marker file name
has_markers <- opt$markers != ""
tissue_label <- if (opt$tissue != "") {
  opt$tissue
} else {
  tools::file_path_sans_ext(basename(opt$markers))
}

if (has_markers) {
  markers <- read_markers(opt$markers)
  marker_genes <- resolve_markers(markers, all_genes, gene_names)

  if (all(is.na(marker_genes$gene_id))) {
    stop(
      "None of the marker genes is in the annotation. Check that the ",
      "tx2gene has gene names in its third column and that --markers ",
      "matches the species"
    )
  }

  scores <- marker_scores(cnt, marker_genes)
  samples$identity_score <- round(scores$identity_score, 3)
  samples$contaminant_score <- round(scores$contaminant_score, 3)
  samples$identity_pct <- round(scores$identity_pct, 3)
  samples$contaminant_pct <- round(scores$contaminant_pct, 3)

  marker_genes$mean_cpm <- round(
    unname(scores$mean_cpm[marker_genes$gene_id]),
    2
  )
  marker_sets <- marker_set_table(marker_genes, scores$mean_cpm)

  universe <- union(rownames(cnt)[expressed], rownames(pca$rotation))
  enrichment <- marker_enrichment(
    pca,
    pcs,
    samples$identity_score,
    marker_genes,
    universe,
    min(n_marker_loadings, nrow(pca$rotation)),
    min(2, n_pcs)
  )
}

samples$flags <- flag_samples(
  samples,
  opt$mad,
  min_diff,
  if (has_markers) tissue_label else NULL
)

# Association of the PCs with the metadata and the technical metrics
technical <- list(
  "Library size (log10)" = log10(samples$library_size),
  "Mapping rate" = samples$pct_mapped,
  "Detected genes" = samples$detected_genes,
  "Top-10 share" = samples$top10_pct
)
if (has_markers) {
  technical[[paste(capitalise(tissue_label), "markers")]] <-
    samples$identity_score
  technical[["Contaminant markers"]] <- samples$contaminant_score
}
variables <- c(as.list(samples[cols]), technical)
assoc <- pc_association(pcs, variables)
assoc$type <- ifelse(assoc$variable %in% cols, "metadata", "technical")

# Confounded metadata columns
pairs <- if (length(cat_cols) >= 2) {
  combn(cat_cols, 2, simplify = FALSE) |>
    lapply(function(p) compare_columns(samples, p[1], p[2]))
} else {
  list()
}
pairs <- pairs[!vapply(pairs, is.null, logical(1))]
names(pairs) <- vapply(pairs, function(p) {
  paste(p$pair$column_1, p$pair$column_2, sep = " x ")
}, character(1))

confounding <- do.call(rbind, lapply(pairs, `[[`, "pair"))
if (is.null(confounding)) {
  confounding <- data.frame(
    column_1 = character(0),
    column_2 = character(0),
    n = integer(0),
    cramers_v = numeric(0),
    nested = character(0)
  )
}
rownames(confounding) <- NULL

columns <- data.frame(
  column = cols,
  type = unname(col_types),
  levels = vapply(cols, function(col) {
    length(unique(samples[[col]][!is.na(samples[[col]])]))
  }, integer(1)),
  missing = vapply(cols, function(col) sum(is.na(samples[[col]])), integer(1)),
  row.names = NULL
)


#---- Summary -----------------------------------------------------------------

print_section("Metadata columns")
print(columns, row.names = FALSE)

print_section("Genes")
cat(sprintf(" > %-22s : %d\n", "Quantified", n_quantified))
cat(sprintf(" > %-22s : %d\n", "With reads", nrow(cnt)))
cat(sprintf(
  " > %-22s : %d (>= %d reads in half of the samples)\n",
  "Expressed",
  sum(expressed),
  opt$min_count
))

summary_tbl <- data.frame(
  metric = c(
    "Library size (reads)",
    "Mapping rate (%)",
    "Detected genes",
    "Top-10 share (%)",
    "Median correlation"
  ),
  rbind(
    metric_range(samples$library_size),
    metric_range(samples$pct_mapped, 1),
    metric_range(samples$detected_genes),
    metric_range(samples$top10_pct, 1),
    metric_range(samples$median_cor, 3)
  ),
  flagged = c(
    flag_count("low library size"),
    flag_count("low mapping rate"),
    flag_count("few detected genes"),
    flag_count("high top-10 share"),
    flag_count("low correlation")
  )
)
colnames(summary_tbl) <- c("metric", "min", "median", "max", "flagged")

if (has_markers) {
  marker_rows <- data.frame(
    metric = c(
      paste(capitalise(tissue_label), "markers, log2(CPM + 1)"),
      "Contaminant markers, log2(CPM + 1)"
    ),
    rbind(
      metric_range(samples$identity_score, 2),
      metric_range(samples$contaminant_score, 2)
    ),
    flagged = c(
      flag_count(paste("low", tissue_label, "markers")),
      flag_count("high contaminant markers")
    )
  )
  colnames(marker_rows) <- colnames(summary_tbl)
  summary_tbl <- rbind(summary_tbl, marker_rows)
}

print_section("Per-sample metrics")
print(summary_tbl, row.names = FALSE)

print_section(sprintf("PCA (%d most variable genes)", pca$n_genes))
cat(sprintf(
  " > %-5s : %5.1f %% of the variance\n",
  colnames(pcs),
  pca$var_pct[seq_len(n_pcs)]
), sep = "")

# The variable that explains most of each PC
print_section("Strongest association per PC (R2)")
for (pc in colnames(pcs)) {
  a <- assoc[assoc$pc == pc & !is.na(assoc$r2), ]
  if (nrow(a) == 0) next
  best <- a[which.max(a$r2), ]
  cat(sprintf(
    " > %-5s : %-22s R2 = %.2f, padj = %.2g (%s)\n",
    pc,
    best$variable,
    best$r2,
    best$padj,
    best$type
  ))
}

print_section("Metadata columns compared (Cramer's V)")
if (nrow(confounding) == 0) {
  cat(" > Fewer than two categorical columns\n")
} else {
  print(confounding, row.names = FALSE)
}

if (has_markers) {
  print_section(sprintf("Tissue check: %s", tissue_label))
  print(
    marker_sets[, c("set", "role", "markers", "found", "detected")],
    row.names = FALSE
  )

  # Marker sets among the genes driving PC1 and PC2
  enr <- enrichment[enrichment$padj < 0.05 & enrichment$odds_ratio > 1, ]
  cat("\n > Marker genes over-represented among the top PC loadings:\n")
  if (nrow(enr) == 0) {
    cat("   - none (BH-adjusted p < 0.05)\n")
  } else {
    cat(sprintf(
      "   - %s, %s block: %s genes, %.1f %% vs %.1f %% (padj = %.2g)\n",
      enr$pc,
      enr$block,
      enr$role,
      enr$pct,
      enr$background_pct,
      enr$padj
    ), sep = "")
  }
}

flagged <- samples[samples$flags != "", c("sample", "flags")]

print_section(sprintf(
  "Flagged samples (> %s MADs and min_diff from the median)",
  opt$mad
))
if (nrow(flagged) == 0) {
  cat(" > None\n")
} else {
  cat(sprintf(" > %-20s : %s\n", flagged$sample, flagged$flags), sep = "")
}


#---- Save files --------------------------------------------------------------

saveRDS(
  list(
    settings = list(
      columns = cols,
      sample_col = opt$sample_col,
      ntop = pca$n_genes,
      min_diff = min_diff,
      min_count = opt$min_count,
      mad = opt$mad,
      tissue = if (has_markers) tissue_label else NULL,
      markers = if (has_markers) basename(opt$markers) else NULL,
      n_marker_loadings = n_marker_loadings,
      versions = c(
        DESeq2 = as.character(packageVersion("DESeq2")),
        tximport = as.character(packageVersion("tximport"))
      )
    ),
    samples = samples,
    columns = columns,
    checks = list(meta_only = meta_only, quant_only = quant_only),
    genes = c(
      quantified = n_quantified,
      with_reads = nrow(cnt),
      expressed = sum(expressed)
    ),
    summary = summary_tbl,
    density = density_table(cnt),
    top_genes = top_genes_table(cnt, gene_names, n_top_genes),
    pca = list(
      var_pct = pca$var_pct,
      loadings = loadings_table(pca, gene_names, min(2, n_pcs), n_top_genes)
    ),
    pc_assoc = assoc,
    cor = cor_mat,
    clustering = clustering,
    confounding = confounding,
    crosstabs = lapply(pairs, `[[`, "table"),
    # NULL without --markers: the reports skip the tissue section
    tissue = if (has_markers) {
      list(
        name = tissue_label,
        genes = marker_genes,
        sets = marker_sets,
        scores = scores$long,
        enrichment = enrichment
      )
    }
  ),
  file = out_rds
)

write.table(
  samples,
  file = out_table,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)


#---- Done --------------------------------------------------------------------

cat(sprintf(
  "\n > Script complete!\n%s\n > Outputs:\n%s",
  strrep("-", 33),
  paste0("   - ", c(out_rds, out_table), "\n", collapse = "")
))