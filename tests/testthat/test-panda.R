context("test PANDA result")

test_that("panda function works", {

  # Skip if Python or required modules are not available
  skip_if_not(reticulate::py_module_available("pandas"), "Python pandas module not available")
  skip_if_not(reticulate::py_module_available("numpy"), "Python numpy module not available")

  # test 1: check test error message when empty inputs
   expect_error(pandaPy())
   
   # input file path
   netzoo_download("unittest_datasets/panda/expr4_200_L.txt")
   netzoo_download("unittest_datasets/panda/ppi_medium.txt")
   T4_expression_file_path <- "./expr4_200_L.txt"
   motif_file_path <- system.file("extdata", "chip_medium.txt", package = "netZooR", mustWork = TRUE)
   ppi_file_path <- "./ppi_medium.txt"
  
  # test 2: check message when only expression data input
  # To do 1: error occurred when only expression as input dataset
  #expect_message(pandaPy(T4_expression_file_path))

  # test 3: check message when PPI is not provided, to do 2.
  #expect_message( pandaPy(T4_expression_file_path,motif_file_path))

  # test 4: when all arguments are default
  # computing="cpu", precision="double",save_memory=FALSE, save_tmp=TRUE, keep_expression_matrix=FALSE, modeProcess="union", remove_missing=FALSE
  #test1Panda<- pandaPy(T4_expression_file_path, motif_file_path, ppi_file_path)$panda
  #expect_equal(test1Panda[1,4],-0.08132568,tolerance=1e-7)
   
   # test 5: check if PANDA result is correct when arguments setting like below:
   # i.e computing = "cpu", save_memory =T , precision="single", save_memory = T, save_tmp=F, keep_expression_matrix = T, modeProcess = 'intersection'
   test2Panda <- pandaPy(T4_expression_file_path, motif_file_path,ppi_file_path,precision = "single", save_memory = T, save_tmp = F,keep_expression_matrix = TRUE, modeProcess = "intersection" )$WAMpanda
   test2Panda_mat <- as.matrix(test2Panda)
   expect_equal(test2Panda_mat[1,1],-0.3611984, tolerance=1e-5)
  
   # test 6: when processMode = legacy, remove_missing=FALSE
   test3Panda <- pandaPy(T4_expression_file_path, motif_file_path,ppi_file_path, modeProcess = "legacy", remove_missing = FALSE)$panda
   expect_equal(test3Panda[1,4],-0.5443702,tolerance=1e-7)
  
   # test 7: when processMode = legacy, remove_missing=TRUE
   test4List  <- pandaPy(T4_expression_file_path, motif_file_path,ppi_file_path, modeProcess = "legacy", remove_missing = TRUE)
   test4Panda <-  test4List$panda

   # test 8-11: check data type in PANDA network
   expect_equal(class(test4Panda$TF), "character")
   expect_equal(class(test4Panda$Gene), "character")
   expect_equal(class(test4Panda$Motif), "numeric")
   expect_equal(class(test4Panda$Score), "numeric")
   
   # test 12: check PANDA network result
   expect_equal(test4Panda[1,4],-0.4123061,tolerance=1e-7)
   
   
   # test 13-15: check if PANDA indegree network is correct
   test4Indegree <- test4List$indegree
   
   expect_equal(class(test4Indegree$`Target`), "character")
   expect_equal(class(test4Indegree$`Target_Score`), "numeric")
   expect_equal(test4Indegree[1,2], 0.1914127,tolerance=1e-7)
   
   # test 15-18: check if PANDA outdegree network is correct
   test4Outdegree <- test4List$outdegree
   
   expect_equal(class(test4Outdegree$`Regulator`), "character")
   expect_equal(class(test4Outdegree$`Regulator_Score`), "numeric")
   expect_equal(test4Outdegree[1,2], -12.23053,tolerance=1e-6)
  

})

test_that("pandaPy leaves out the genes and TFs that are not in all the inputs", {

  # Skip if Python or required modules are not available
  skip_if_not(reticulate::py_module_available("pandas"), "Python pandas module not available")
  skip_if_not(reticulate::py_module_available("numpy"), "Python numpy module not available")

  # g2 to g5 and tf2 to tf4 are in all the inputs. The others are in one only:
  # g0, g1 and g9 in the expression, g6 and g7 in the motif prior, tf0 in the motif prior, tf5 in the PPI.
  # g2 is the first gene of the network, tf2 the first TF.
  set.seed(1)
  expr  <- matrix(round(rnorm(7 * 10), 3), nrow = 7,
                  dimnames = list(c("g4", "g0", "g2", "g9", "g5", "g1", "g3"), NULL))
  motif <- data.frame(tf   = c("tf2", "tf2", "tf3", "tf3", "tf4", "tf4", "tf0", "tf3", "tf4", "tf2"),
                      gene = c("g2",  "g4",  "g3",  "g5",  "g2",  "g5",  "g3",  "g6",  "g7",  "g7"),
                      weight = 1)
  ppi   <- data.frame(tf1 = c("tf2", "tf3", "tf5", "tf5"), tf2 = c("tf3", "tf4", "tf4", "tf3"),
                      weight = c(0.5, 0.8, 0.9, 0.7))

  folder <- normalizePath(tempdir(), winslash = "/")
  runPanda <- function(expr, motif, ppi, ...) {
    files <- file.path(folder, c("left_out_expr.txt", "left_out_motif.txt", "left_out_ppi.txt"))
    on.exit(unlink(files))
    write.table(expr, files[1], sep = "\t", quote = FALSE, col.names = FALSE)
    write.table(motif, files[2], sep = "\t", quote = FALSE, col.names = FALSE, row.names = FALSE)
    write.table(ppi, files[3], sep = "\t", quote = FALSE, col.names = FALSE, row.names = FALSE)
    pandaPy(files[1], files[2], files[3], save_tmp = FALSE, ...)$panda
  }
  # the motif prior in the network is the one that was given
  expectPrior <- function(net) {
    expect_equal(net$Motif, as.numeric(paste(net$TF, net$Gene) %in% paste(motif$tf, motif$gene)))
  }
  sharedGenes <- c("g4", "g2", "g5", "g3")
  sharedTFs   <- c("tf2", "tf3", "tf4")

  # intersection: the same network as with inputs that have the shared genes and TFs only
  net <- runPanda(expr, motif, ppi, modeProcess = "intersection")
  expect_equal(unique(net$Gene), sort(sharedGenes))
  expect_equal(unique(net$TF), sharedTFs)
  expectPrior(net)
  expect_equal(net, runPanda(expr[sharedGenes, ], motif[motif$gene %in% sharedGenes & motif$tf %in% sharedTFs, ],
                             ppi[ppi$tf1 %in% sharedTFs, ], modeProcess = "intersection"))

  # legacy with all genes of the expression and all TFs of the motif prior: g6, g7 and tf5 are not in the network
  net <- runPanda(expr, motif, ppi, modeProcess = "legacy", remove_missing = FALSE)
  expect_equal(unique(net$Gene), rownames(expr))
  expectPrior(net)
  expect_equal(net, runPanda(expr, motif[motif$gene %in% rownames(expr), ], ppi[ppi$tf1 != "tf5", ],
                             modeProcess = "legacy", remove_missing = FALSE))

  # union: a row without a name (NA) is not written over the first gene
  withNA <- expr[c(sharedGenes, "g0"), ]
  rownames(withNA)[5] <- "NA"
  runPanda(withNA, motif, ppi, keep_expression_matrix = TRUE)
  expect_equal(reticulate::py$panda_obj$expression_matrix[1, ], unname(expr["g2", ]))

  # no gene in common
  expect_error(runPanda(expr[c("g0", "g1", "g9"), ], motif, ppi, modeProcess = "intersection"), "in common")
})
