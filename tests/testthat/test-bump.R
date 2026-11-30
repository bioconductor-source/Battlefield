bump_spe <- function(m, pos, line) {
    colnames(m) <- paste0("s", seq_along(pos))
    spe <- SpatialExperiment::SpatialExperiment(
        assays = list(logcounts = m),
        spatialCoords = cbind(x = pos * 39, y = as.numeric(factor(line))))
    spe$trajectory_id <- line
    spe$pos_on_seg <- pos
    spe
}
pos <- rep(seq(0, 1, length.out = 20), 3)
line <- rep(c("main", "left_1", "right_1"), each = 20)
noise <- function() rnorm(length(pos), sd = 0.2)
gauss <- function(mu, A = 2) 3 + A * exp(-(pos - mu)^2 / (2 * 0.12^2)) + noise()

test_that("find_gene_bumps keeps inner bumps only and reports bad genes", {
    set.seed(1)
    m <- rbind(BUMP = gauss(0.5), EDGE = gauss(1), DIP = gauss(0.5, A = -2),
        SLOPE = 3 + 2 * pos + noise(), FLAT = 3 + noise(),
        RARE = c(1, rep(0, 59)), GAP = c(NA, gauss(0.5)[-1]),
        DUP = gauss(0.5), DUP = gauss(0.5))
    genes <- c("BUMP", "EDGE", "DIP", "SLOPE", "FLAT", "RARE", "GAP", "DUP",
        "NOPE")
    res <- find_gene_bumps(bump_spe(m, pos, line), genes, n_cores = 1)

    expect_equal(colnames(res), c("gene", "A_min", "mu_mean", "mu_sd",
        "dAIC_min", "p", "fdr", "hit", "status"))
    expect_equal(res$gene[1], "BUMP")
    expect_equal(res$hit, c(TRUE, rep(FALSE, 8)))
    expect_equal(res$mu_mean[1], 0.5, tolerance = 0.05)
    expect_equal(res$status[match(c("RARE", "GAP", "DUP", "NOPE"), res$gene)],
        c("too sparse or constant", "missing values", "duplicated",
            "not found"))
    expect_true(all(is.na(res$p[res$status != "tested"])))

    fits <- attr(res, "fits")
    expect_equal(colnames(fits),
        c("gene", "trajectory_id", "b", "A", "mu", "s", "p", "dAIC"))
    expect_equal(nrow(fits), 5 * 3)
})

test_that("find_gene_bumps screens all genes and does not depend on units", {
    set.seed(2)
    m <- rbind(BUMP = gauss(0.4), FLAT = 3 + noise(), ZERO = rep(0, 60))
    spe <- bump_spe(m, pos, line)
    res <- find_gene_bumps(spe, n_cores = 1)
    expect_setequal(res$gene, c("BUMP", "FLAT"))
    expect_equal(res$gene[res$hit], "BUMP")

    spe$distance_um <- spe$pos_on_seg * 2000
    res_um <- find_gene_bumps(spe, position = "distance_um", n_cores = 1)
    expect_equal(res_um$p, res$p, tolerance = 1e-6)
    expect_equal(res_um$mu_mean, res$mu_mean * 2000, tolerance = 1e-6)
})

test_that("find_gene_bumps rejects invalid input", {
    set.seed(1)
    spe <- bump_spe(rbind(BUMP = gauss(0.5)), pos, line)
    expect_error(find_gene_bumps(spe, position = "nope"), "position")
    expect_error(find_gene_bumps(spe, feature_names = "nope"), "feature_names")
    expect_error(find_gene_bumps(spe, min_width = 0.6), "min_width")
    expect_error(find_gene_bumps(spe, "NOPE", n_cores = 1), "testable")
    expect_error(find_gene_bumps(spe, inner = c(0.8, 0.2)))
    spe$trajectory_id <- NULL
    expect_error(find_gene_bumps(spe), "add_trajectories_to_spe")
})
