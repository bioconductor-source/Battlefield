# BiocParallel backend from a number of cores (forks, or sockets on Windows)
.make_bpparam <- function(n_cores) {
    if (n_cores == 1) {
        BiocParallel::SerialParam()
    } else if (.Platform$OS.type == "windows") {
        BiocParallel::SnowParam(as.integer(n_cores))
    } else {
        BiocParallel::MulticoreParam(as.integer(n_cores))
    }
}

# Gaussian (b + A exp(-(x - mu)^2 / (2 s^2))) against a straight line, on one
# line of one gene. The F test has 2 and n - 4 degrees of freedom; dAIC > 0
# means the Gaussian fits better.
.bump_fit_line <- function(x, y, L, inner, min_width) {
    na <- c(b = NA_real_, A = NA_real_, mu = NA_real_, s = NA_real_,
        p = NA_real_, dAIC = NA_real_)
    n <- length(y)
    lin <- stats::lm(y ~ x)
    rss_l <- sum(stats::resid(lin)^2)
    o <- order(x)
    ys <- y[o]
    sm <- stats::filter(ys, rep(1 / 3, 3))
    sm[is.na(sm)] <- ys[is.na(sm)]
    st <- list(b = min(y), A = max(sm) - min(y) + 1e-3,
        mu = x[o][which.max(sm)], s = L / 6)
    st$mu <- min(max(st$mu, inner[1]), inner[2])
    f <- tryCatch(suppressWarnings(stats::nls(
        y ~ b + A * exp(-(x - mu)^2 / (2 * s^2)), start = st,
        algorithm = "port", lower = c(-Inf, -Inf, 0, min_width),
        upper = c(Inf, Inf, L, L / 2),
        control = stats::nls.control(maxiter = 200, warnOnly = TRUE))),
        error = function(e) NULL)
    if (is.null(f)) return(na)
    cf <- stats::coef(f)
    rss_g <- sum(stats::resid(f)^2)
    Fs <- ((rss_l - rss_g) / 2) / (rss_g / (n - 4))
    c(cf[c("b", "A", "mu", "s")],
        p = stats::pf(max(Fs, 0), 2, n - 4, lower.tail = FALSE),
        dAIC = stats::AIC(lin) - stats::AIC(f))
}

# All lines of a block of genes: one array genes x statistics x lines
.bump_fit_block <- function(Y, x, line, L, inner, min_width) {
    lines <- levels(line)
    out <- array(NA_real_, c(nrow(Y), 6L, length(lines)),
        list(rownames(Y), c("b", "A", "mu", "s", "p", "dAIC"), lines))
    for (i in seq_len(nrow(Y))) {
        for (l in lines) {
            k <- line == l
            out[i, , l] <- .bump_fit_line(x[k], Y[i, k], L, inner, min_width)
        }
    }
    out
}

#' Find genes with a bump along a fixed trajectory
#'
#' Looks for genes whose expression rises then falls along trajectories
#' already stored by [add_trajectories_to_spe()], with the peak inside the
#' trajectory. Spots are fixed; only the genes change.
#'
#' @param spe A SpatialExperiment with `trajectory_id` and `pos_on_seg` in its
#'   colData.
#' @param genes Character vector of genes to test. All genes are screened if
#'   `NULL`, and only the tested ones are returned.
#' @param assay_name Assay holding normalized expression.
#' @param feature_names Optional rowData column with gene names. Row names are
#'   used if `NULL`. Names matching several rows are not tested.
#' @param trajectory_ids Trajectories (lines) to use. All are used if `NULL`.
#' @param position colData column giving the position of each spot along the
#'   trajectory, `pos_on_seg` by default. Another column (a distance in
#'   micrometres, for instance) only changes the unit of `mu_mean`, `mu_sd`
#'   and `min_width`.
#' @param min_detected Minimal fraction of trajectory spots expressing a gene.
#' @param inner Interval, as fractions of the trajectory length, where the
#'   peak must fall on every line.
#' @param min_width Smallest width (`s`, standard deviation of the Gaussian)
#'   allowed, in the unit of `position`. If `NULL`, the median gap between
#'   consecutive spots of a line.
#' @param fdr_cutoff FDR threshold used for `hit`.
#' @param n_cores Number of cores used to fit the models, on blocks of genes
#'   (forked processes, or sockets on Windows). `1` runs serially.
#' @param BPPARAM Optional [BiocParallel::BiocParallelParam] object. If given,
#'   it is used instead of `n_cores`.
#'
#' @details
#' On each line, expression is fitted by a Gaussian plus a constant,
#' \eqn{b + A \exp(-(x - \mu)^2 / (2 s^2))}, with nonlinear least squares,
#' and by a straight line. Let \eqn{L} be the largest position: \eqn{\mu} is
#' bounded by 0 and \eqn{L}, and \eqn{s} by `min_width` and \eqn{L / 2}. The Gaussian is
#' compared with the line by an F test (2 and \eqn{n - 4} degrees of freedom),
#' and by the difference of AIC (`dAIC`, positive when the Gaussian fits
#' better). The p-values of the lines are combined with Fisher's method, then
#' adjusted by Benjamini-Hochberg over the tested genes.
#' A gene is a `hit` if, on every line, the bump points up (\eqn{A > 0}), its
#' peak falls within `inner` and the Gaussian has the lower AIC, and if its
#' FDR is below `fdr_cutoff`.
#' Spots are treated as independent, and so are neighbouring lines: the FDR
#' are optimistic. Use them to rank genes within a sample, and replicate
#' across samples or trajectories to conclude.
#'
#' @return A data.frame with one row per gene, hits first, then by increasing
#'   p-value, with columns `gene`, `A_min` (smallest height over the lines),
#'   `mu_mean` and `mu_sd` (peak position), `dAIC_min` (smallest over the
#'   lines), `p`, `fdr`, `hit` and `status`. `status` is "tested", "not found",
#'   "duplicated", "missing values" or "too sparse or constant".
#'   The fit of each line (`b`, `A`, `mu`, `s`, `p`, `dAIC`), for plotting, is
#'   in `attr(result, "fits")`.
#'
#' @examples
#' data("visiumHD_16um_simulated_spe", package = "Battlefield")
#' spe <- visiumHD_16um_simulated_spe
#' df <- data.frame(
#'   spot_id = colnames(spe),
#'   x = SpatialExperiment::spatialCoords(spe)[, 1],
#'   y = SpatialExperiment::spatialCoords(spe)[, 2],
#'   cluster = SummarizedExperiment::colData(spe)$cluster
#' )
#' centroids <- compute_centroids(df)
#' A <- centroids[centroids$cluster == 3, c("x", "y")]
#' B <- centroids[centroids$cluster == 4, c("x", "y")]
#' set.seed(1)
#' trajs <- build_similar_trajectories(df, A, B, top_n = 12, n_extra = 1,
#'   side = "both")
#'
#' # The example data hold a single gene: simulate genes along the trajectory
#' pos <- rep(0.5, nrow(df))
#' pos[match(trajs$spot_id, df$spot_id)] <- trajs$pos_on_seg
#' noise <- function() stats::rnorm(length(pos), sd = 0.2)
#' logcounts <- rbind(
#'   BUMP = 3 + 2 * exp(-(pos - 0.5)^2 / (2 * 0.15^2)) + noise(),
#'   SLOPE = 3 + 2 * pos + noise(),
#'   FLAT = 3 + noise()
#' )
#' colnames(logcounts) <- df$spot_id
#' toy <- SpatialExperiment::SpatialExperiment(
#'   assays = list(logcounts = logcounts),
#'   spatialCoords = as.matrix(df[, c("x", "y")])
#' )
#' toy <- add_trajectories_to_spe(toy, trajectory = trajs)
#'
#' find_gene_bumps(toy, n_cores = 1)
#'
#' @importFrom SummarizedExperiment assay colData rowData
#' @export
find_gene_bumps <- function(spe, genes = NULL, assay_name = "logcounts",
    feature_names = NULL, trajectory_ids = NULL, position = "pos_on_seg",
    min_detected = 0.1, inner = c(0.15, 0.85), min_width = NULL,
    fdr_cutoff = 0.05, n_cores = 4, BPPARAM = NULL) {
    stopifnot(is(spe, "SpatialExperiment"),
        is.null(genes) || is.character(genes),
        length(inner) == 2L, inner[1] >= 0, inner[1] < inner[2], inner[2] <= 1,
        length(n_cores) == 1L, n_cores >= 1)
    if (is.null(BPPARAM)) BPPARAM <- .make_bpparam(n_cores)
    stopifnot(is(BPPARAM, "BiocParallelParam"))

    # Trajectory spots
    cd <- colData(spe)
    if (!"trajectory_id" %in% colnames(cd)) {
        stop("Run add_trajectories_to_spe() first.")
    }
    if (!position %in% colnames(cd)) stop("'position' is not a colData column.")
    x <- cd[[position]]
    keep <- !is.na(cd$trajectory_id) & is.finite(x)
    if (!is.null(trajectory_ids)) {
        keep <- keep & cd$trajectory_id %in% trajectory_ids
    }
    x <- x[keep]
    line <- factor(cd$trajectory_id[keep])
    if (min(table(line)) < 6L) stop("Every line needs at least 6 spots.")
    L <- max(x)
    if (L <= 0) stop("Positions must be positive.")
    if (is.null(min_width)) {
        min_width <- stats::median(unlist(lapply(split(x, line),
            function(v) diff(sort(v)))))
    }
    stopifnot(length(min_width) == 1L, min_width > 0)
    if (min_width >= L / 2) stop("'min_width' must be below half the length.")
    inner_pos <- inner * L

    # Genes matching exactly one row
    if (is.null(feature_names)) {
        row_genes <- rownames(spe)
    } else if (feature_names %in% colnames(rowData(spe))) {
        row_genes <- as.character(rowData(spe)[[feature_names]])
    } else {
        stop("'feature_names' is not a rowData column.")
    }
    if (is.null(row_genes)) stop("'spe' has no row names.")
    screen <- is.null(genes)
    if (screen) genes <- unique(row_genes[!is.na(row_genes)])
    genes <- unique(genes)
    n_hits <- as.vector(table(factor(row_genes, levels = genes)))
    status <- ifelse(n_hits == 0L, "not found", "duplicated")
    names(status) <- genes
    found <- genes[n_hits == 1L]

    # Filters, read by blocks of rows: sparse assays are not fully densified
    rows <- match(found, row_genes)
    ok <- logical(length(rows))
    for (b in split(seq_along(rows), ceiling(seq_along(rows) / 2000))) {
        Yb <- as.matrix(assay(spe, assay_name)[rows[b], keep, drop = FALSE])
        has_na <- rowSums(!is.finite(Yb)) > 0
        flat <- rowSums(Yb != Yb[, 1]) == 0
        sparse <- rowMeans(Yb > 0) < min_detected
        status[found[b]] <- ifelse(has_na, "missing values",
            ifelse(flat | sparse, "too sparse or constant", "tested"))
        ok[b] <- !has_na & !flat & !sparse
    }
    tested <- found[ok]
    if (length(tested) == 0L) stop("No testable gene.")
    Y <- as.matrix(assay(spe, assay_name)[rows[ok], keep, drop = FALSE])
    rownames(Y) <- tested

    # Fits, on blocks of genes
    n <- max(1L, min(BiocParallel::bpnworkers(BPPARAM), nrow(Y)))
    blocks <- split(seq_len(nrow(Y)), ceiling(seq_len(nrow(Y)) * n / nrow(Y)))
    fits <- BiocParallel::bplapply(blocks, function(i, Y, x, line, L, inner,
        min_width) {
        .bump_fit_block(Y[i, , drop = FALSE], x, line, L, inner, min_width)
    }, Y = Y, x = x, line = line, L = L, inner = inner_pos,
    min_width = min_width, BPPARAM = BPPARAM)
    fit <- array(NA_real_, c(nrow(Y), 6L, nlevels(line)),
        c(list(tested), dimnames(fits[[1]])[2:3]))
    for (k in seq_along(blocks)) fit[blocks[[k]], , ] <- fits[[k]]

    # Combine the lines
    stat <- function(k) matrix(fit[, k, ], nrow = nrow(Y))
    A <- stat("A")
    mu <- stat("mu")
    p <- stat("p")
    dAIC <- stat("dAIC")
    shape_ok <- rowSums(is.na(A)) == 0 &
        rowSums(A > 0, na.rm = TRUE) == ncol(A) &
        rowSums(mu > inner_pos[1] & mu < inner_pos[2], na.rm = TRUE) == ncol(mu)
    p_comb <- ifelse(rowSums(is.na(p)) > 0, NA_real_,
        stats::pchisq(-2 * rowSums(log(pmax(p, 1e-300))), 2 * ncol(p),
            lower.tail = FALSE))
    res_t <- data.frame(gene = tested,
        A_min = apply(A, 1, min),
        mu_mean = rowMeans(mu),
        mu_sd = apply(mu, 1, stats::sd),
        dAIC_min = apply(dAIC, 1, min),
        p = unname(p_comb),
        fdr = stats::p.adjust(p_comb, "BH"))
    res_t$hit <- shape_ok & !is.na(res_t$fdr) & res_t$fdr < fdr_cutoff &
        !is.na(res_t$dAIC_min) & res_t$dAIC_min > 0

    res <- if (screen) res_t else res_t[match(genes, tested), ]
    res$gene <- if (screen) tested else genes
    res$hit[is.na(res$hit)] <- FALSE
    res$status <- unname(status[res$gene])
    res <- res[order(!res$hit, res$status != "tested", res$p), ]
    rownames(res) <- NULL
    attr(res, "fits") <- data.frame(
        gene = rep(tested, times = nlevels(line)),
        trajectory_id = rep(levels(line), each = length(tested)),
        b = as.vector(stat("b")), A = as.vector(A), mu = as.vector(mu),
        s = as.vector(stat("s")), p = as.vector(p), dAIC = as.vector(dAIC))
    res
}
