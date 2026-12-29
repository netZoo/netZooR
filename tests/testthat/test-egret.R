# The toy data of the package: five eQTL variants, each on an edge whose motif weight is 1.
toy_egret <- function() {
  path <- function(name) system.file("extdata", name, package = "netZooR", mustWork = TRUE)
  list(
    qbic = read.table(file = path("toy_qbic.txt"), header = FALSE),
    vcf = read.table(path("toy_genotype.vcf"), header = FALSE, sep = "\t", stringsAsFactors = FALSE,
                     colClasses = c("character", "numeric", "character", "character", "character",
                                    "character", "character", "character", "character", "character")),
    motif = read.table(path("toy_motif_prior.txt"), sep = "\t", header = FALSE),
    expr = read.table(path("toy_expr.txt"), header = FALSE, sep = "\t", row.names = 1),
    ppi = read.table(path("toy_ppi_prior.txt"), header = FALSE, sep = "\t"),
    qtl = read.table(path("toy_eQTL.txt"), header = FALSE),
    nameGeneMap = read.table(path("toy_map.txt"), header = FALSE)
  )
}

# Runs EGRET in a temporary folder and returns the prior it wrote: one row per edge of the motif prior.
egret_prior <- function(d, tag) {
  old_wd <- setwd(tempdir())
  on.exit({
    unlink(paste0(c("", "", "priors_"), tag, c("_egret.RData", "_panda.RData", ".txt")))
    setwd(old_wd)
  })
  capture.output(runEgret(d$qtl, d$vcf, d$qbic, d$motif, d$expr, d$ppi, d$nameGeneMap, tag))
  prior <- read.table(paste0("priors_", tag, ".txt"), header = TRUE, sep = "\t")
  rownames(prior) <- paste(prior$tf, prior$gene)
  prior
}

# Worked out by hand: motif weight - |eQTL beta| x alternate allele count x QBiC effect (1).
toy_modified <- c("ALX3 ENSG00000131238"  = 1 - 0.645817 * 1,   # genotype 1|0
                  "GATA4 ENSG00000184939" = 1 - 0.51592 * 2,    # 1|1
                  "ETS2 ENSG00000225077"  = 1 - 0.736242 * 2,   # 1|1
                  "GATA2 ENSG00000225697" = 1 - 0.442918 * 2,   # 1|1
                  "HOXB8 ENSG00000254184" = 1 - 1.3658 * 1)     # 0|1

test_that("EGRET function works", {
  skip_if_offline()
  skip_on_cran()

  d <- toy_egret()
  tag <- "my_toy_egret_run"

  # Run in temp directory to avoid polluting working dir
  old_wd <- setwd(tempdir())
  on.exit(setwd(old_wd), add = TRUE)

  runEgret(d$qtl, d$vcf, d$qbic, d$motif, d$expr, d$ppi, d$nameGeneMap, tag)

  # Check output files were created
  expect_true(file.exists(paste0(tag, "_egret.RData")))
  expect_true(file.exists(paste0(tag, "_panda.RData")))

  # Load and verify output
  load(paste0(tag, "_egret.RData"))
  load(paste0(tag, "_panda.RData"))
  expect_true(is.matrix(regnetE))
  expect_true(is.matrix(regnetP))
  expect_equal(dim(regnetE), dim(regnetP))
  expect_true(all(is.finite(regnetE)))
  expect_true(all(is.finite(regnetP)))

  # Cleanup
  file.remove(paste0(tag, "_egret.RData"))
  file.remove(paste0(tag, "_panda.RData"))
  file.remove(paste0("priors_", tag, ".txt"))
})

test_that("the EGRET prior lowers the edges of disruptive variants by |beta| x allele count", {
  prior <- egret_prior(toy_egret(), "toy_four_columns")
  others <- setdiff(rownames(prior), names(toy_modified))

  expect_equal(prior[names(toy_modified), "egretPrior"], unname(toy_modified))
  expect_equal(nrow(prior), 36)
  expect_equal(prior[others, "egretPrior"], prior[others, "edgeP"])
})

test_that("the EGRET prior reads the QBiC effect (1 or 0) from the fifth column", {
  d <- toy_egret()
  d$qbic$V5 <- as.numeric(d$qbic$V2 != "GATA2")
  prior <- egret_prior(d, "toy_five_columns")

  # the variant of GATA2 has no effect on the binding: its edge keeps the motif weight
  expected <- toy_modified
  expected["GATA2 ENSG00000225697"] <- 1
  expect_equal(prior[names(expected), "egretPrior"], unname(expected))

  # the size of the effect plays no part
  d$qbic$V4 <- d$qbic$V4 * 10
  expect_equal(egret_prior(d, "toy_effect_size")$egretPrior, prior$egretPrior)
})

test_that("runEgret refuses a QBiC table with another number of columns", {
  d <- toy_egret()
  expect_error(runEgret(d$qtl, d$vcf, d$qbic[, 1:3], d$motif, d$expr, d$ppi, d$nameGeneMap, "toy_refused"),
               "four or five columns")
})
