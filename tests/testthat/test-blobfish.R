# unit-tests for BLOBFISH
context("test BLOBFISH functions")

test_that("[BLOBFISH] SignificantBreadthFirstSearch() function yields expected results", {
  skip_if_not_installed("matrixTests")
  set.seed(42)
  # Construct a starting network, which will be modified.
  # Here, we expect genes A and B to be connected after 1 hop via TF2, genes A and D
  # to be connected after 1 hop via TF3, and genes A and C to be connected after 2
  # hops via TF4.
  startingNetwork <- data.frame(tf = c(rep(c("tf1", "tf2", "tf3", "tf4"), 4)),
                           gene = c(rep("geneA", 4), rep("geneB", 4), rep("geneC", 4), rep("geneD", 4)),
                           score = c(-3, 3, 5, -5, 0, 4, 0.0005, -0.5, 0, 0.0005, -1, 4, 0.0005, -2, 5, 3))
  addedNoise1 <- data.frame(tf = rep(1:100, 4), gene = c(rep("geneA", 100), 
                                                        rep("geneB", 100),
                                                        rep("geneC", 100),
                                                        rep("geneD", 100)),
                            score = stats::rnorm(400) / 1000)
  addedNoise2 <- data.frame(tf = rep(1:100, 4), gene = c(rep("geneA", 100), 
                                                         rep("geneB", 100),
                                                         rep("geneC", 100),
                                                         rep("geneD", 100)),
                            score = stats::rnorm(400) / 10000)
  addedNoise3 <- data.frame(tf = rep(1:100, 4), gene = c(rep("geneA", 100), 
                                                         rep("geneB", 100),
                                                         rep("geneC", 100),
                                                         rep("geneD", 100)),
                            score = stats::rnorm(400) / 10000)
  fullNetwork1 <- rbind(startingNetwork, addedNoise1)
  rownames(fullNetwork1) <- paste(fullNetwork1$tf, fullNetwork1$gene, sep = "__")
  
  # Create a set of networks close to the original.
  fullNetworks <- fullNetwork1
  fullNetworks[,4] <- fullNetwork1$score - 0.00005
  fullNetworks[,5] <- fullNetwork1$score + 0.00005
  
  # Use all combined scores as the null distribution.
  null <- stats::rnorm(n = nrow(fullNetworks) * 3) / 100
  
  # Calculate the p-values.
  pvalues <- CalculatePValues(network = fullNetworks, pValueChunks = 2,
                              nullDistribution = null, verbose = TRUE)
  whichSig <- which(pvalues < 0.1)
  significantEdges <- rownames(fullNetworks)[whichSig]
  subnetwork <- fullNetworks[significantEdges, c(1:2)]
  pvalues = pvalues[significantEdges]
  
  # Test that errors are thrown when appropriate.
  expect_error(SignificantBreadthFirstSearch(networks = subnetwork, pValues = pvalues,
                                             startingNodes = c("blob", "fish"),
                                             nodesToExclude = c(), startFromTF = TRUE),
               "ERROR: Starting nodes do not overlap with network nodes")
  expect_error(SignificantBreadthFirstSearch(networks = subnetwork, pValues = pvalues,
                                             startingNodes = c("geneA", "geneB"),
                                             nodesToExclude = c(), startFromTF = TRUE),
               "ERROR: Starting nodes do not overlap with network nodes")
  expect_error(SignificantBreadthFirstSearch(networks = subnetwork, pValues = pvalues,
                                             startingNodes = c("tf1", "tf2"),
                                             nodesToExclude = c(), startFromTF = FALSE),
               "ERROR: Starting nodes do not overlap with network nodes")
  expect_error(SignificantBreadthFirstSearch(networks = subnetwork, pValues = pvalues,
                                             startingNodes = c("geneA", "geneB", "geneC"),
                                             nodesToExclude = c("blob", "fish"), startFromTF = FALSE),
               "ERROR: List of nodes to exclude does not overlap with network nodes")
  expect_warning(SignificantBreadthFirstSearch(networks = subnetwork, pValues = pvalues,
                                             startingNodes = c("geneA", "geneB", "geneC"),
                                             nodesToExclude = c("geneA", "geneB"), startFromTF = FALSE),
                 "Path exists from the following edges back to themselves \\(ignoring\\): geneA,geneB")
  
  # Ensure that, when starting from genes A, B, and C, we obtain the correct values.
  expect_true(length(setdiff(c("tf2__geneA", "tf2__geneB", "tf3__geneA", "tf4__geneC"),
                      rownames(SignificantBreadthFirstSearch(networks = subnetwork, pValues = pvalues,
                                                  startingNodes = c("geneA", "geneB", "geneC"),
                                                  nodesToExclude = c(), startFromTF = FALSE)))) == 0)
  
  # Ensure that, when starting from transcription factors TF2, TF3, and TF4 and removing genes A, B, and C, we obtain the correct values.
  expect_true(length(setdiff(c("tf3__geneD", "tf4__geneD"),
                             rownames(SignificantBreadthFirstSearch(networks = subnetwork, pValues = pvalues,
                                                                    startingNodes = c("tf2", "tf3", "tf4"),
                                                                    nodesToExclude = c("geneA", "geneB", "geneC"), 
                                                                    startFromTF = TRUE)))) == 0)
  
  # Ensure that we get the same results when we have only one network.
  # Calculate the p-values.
  rownames(startingNetwork) <- paste(startingNetwork$tf, startingNetwork$gene, sep = "__")
  pvalues <- CalculatePValues(network = startingNetwork, pValueChunks = 2,
                              nullDistribution = null, verbose = TRUE)
  whichSig <- which(pvalues < 0.1)
  significantEdges <- rownames(startingNetwork)[whichSig]
  subnetwork <- startingNetwork[significantEdges, c(1:2)]
  pvalues = pvalues[significantEdges]
  
  # Ensure that, when starting from genes A, B, and C, we obtain the correct values.
  expect_true(length(setdiff(c("tf2__geneA", "tf2__geneB", "tf3__geneA", "tf4__geneC"),
                             rownames(SignificantBreadthFirstSearch(networks = subnetwork, pValues = pvalues,
                                                                    startingNodes = c("geneA", "geneB", "geneC"),
                                                                    nodesToExclude = c(), startFromTF = FALSE)))) == 0)
  
  # Ensure that, when starting from transcription factors TF2, TF3, and TF4 and removing genes A, B, and C, we obtain the correct values.
  expect_true(length(setdiff(c("tf3__geneD", "tf4__geneD"),
                             rownames(SignificantBreadthFirstSearch(networks = subnetwork, pValues = pvalues,
                                                                    startingNodes = c("tf2", "tf3", "tf4"),
                                                                    nodesToExclude = c("geneA", "geneB", "geneC"), 
                                                                    startFromTF = TRUE)))) == 0)
  
  
})
test_that("[BLOBFISH] FindConnectionsForAllHopCounts() function yields expected results", {
  
  # Set up the subnetwork from the previous example.
  geneANetHop1 <- data.frame(tf = c("tf2", "tf3"), gene = c("geneA", "geneA"))
  geneBNetHop1 <- data.frame(tf = "tf2", gene = "geneB")
  geneCNetHop1 <- data.frame(tf = "tf4", gene = "geneC")
  geneDNetHop1 <- data.frame(tf = c("tf3", "tf4"), gene = c("geneD", "geneD"))
  geneANetHop2 <- rbind(geneBNetHop1, geneDNetHop1[1,])
  geneBNetHop2 <- geneANetHop1[1,]
  geneCNetHop2 <- geneDNetHop1[2,]
  geneDNetHop2 <- rbind(geneANetHop1[2,], geneCNetHop1)
  geneANetHop3 <- geneDNetHop1[2,]
  geneBNetHop3 <- geneANetHop1[2,]
  geneCNetHop3 <- geneDNetHop1[1,]
  geneDNetHop3 <- geneANetHop1[1,]
  subnetworks <- list(geneA = list(geneANetHop1, geneANetHop2, geneANetHop3),
                      geneB = list(geneBNetHop1, geneBNetHop2, geneBNetHop3),
                      geneC = list(geneCNetHop1, geneCNetHop2, geneCNetHop3),
                      geneD = list(geneDNetHop1, geneDNetHop2, geneDNetHop3))
  
  # Obtain the overlaps for 1, 2, and 3 hops.
  expect_equal(rownames(FindConnectionsForAllHopCounts(subnetworks)), 
              c("tf2__geneA", "tf2__geneB", "tf3__geneA", "tf3__geneD", "tf4__geneC", "tf4__geneD"))
  
  # Obtain the overlaps for only the first two hops, for only A and C.
  subnetworks <- list(geneA = list(geneANetHop1, geneANetHop2),
                      geneC = list(geneCNetHop1, geneCNetHop2))
  expect_equal(rownames(FindConnectionsForAllHopCounts(subnetworks)), 
               c("tf3__geneA", "tf3__geneD", "tf4__geneC", "tf4__geneD"))
})
test_that("[BLOBFISH] FindSignificantEdgesForHop() function yields expected results",{
  
  # Construct a starting network, which will be modified.
  # Here, we expect genes A and B to be connected after 1 hop via TF2, genes A and D
  # to be connected after 1 hop via TF3, and genes A and C to be connected after 2
  # hops via TF4.
  startingNetwork <- data.frame(tf = c(rep(c("tf1", "tf2", "tf3", "tf4"), 4)),
                                gene = c(rep("geneA", 4), rep("geneB", 4), rep("geneC", 4), rep("geneD", 4)),
                                score = c(-3, 3, 5, -5, 0, 4, 0.0005, -0.5, 0, 0.0005, -1, 4, 0.0005, -2, 5, 3))
  addedNoise1 <- data.frame(tf = rep(1:100, 4), gene = c(rep("geneA", 100), 
                                                         rep("geneB", 100),
                                                         rep("geneC", 100),
                                                         rep("geneD", 100)),
                            score = stats::rnorm(400) / 10000)
  addedNoise2 <- data.frame(tf = rep(1:100, 4), gene = c(rep("geneA", 100), 
                                                         rep("geneB", 100),
                                                         rep("geneC", 100),
                                                         rep("geneD", 100)),
                            score = stats::rnorm(400) / 10000)
  addedNoise3 <- data.frame(tf = rep(1:100, 4), gene = c(rep("geneA", 100), 
                                                         rep("geneB", 100),
                                                         rep("geneC", 100),
                                                         rep("geneD", 100)),
                            score = stats::rnorm(400) / 10000)
  fullNetwork1 <- rbind(startingNetwork, addedNoise1)
  rownames(fullNetwork1) <- paste(fullNetwork1$tf, fullNetwork1$gene, sep = "__")
  
  # Create a set of networks close to the original.
  fullNetworks <- fullNetwork1
  fullNetworks[,4] <- fullNetwork1$score - 0.00005
  fullNetworks[,5] <- fullNetwork1$score + 0.00005
  
  #  Null distribution is a narrower version of the normal distribution.
  null <- rnorm(n = nrow(fullNetworks) * 3) / 100
  
  # Calculate the p-values.
  pvalues <- CalculatePValues(network = fullNetworks, pValueChunks = 2,
                              nullDistribution = null, verbose = TRUE)
  whichSig <- which(pvalues < 0.1)
  significantEdges <- rownames(fullNetworks)[whichSig]
  subnetwork <- fullNetworks[significantEdges, c(1:2)]
  pvalues = pvalues[significantEdges]
  
  # Set up the subnetwork from the previous example.
  geneANetHop1 <- data.frame(tf = c("tf2", "tf3"), gene = c("geneA", "geneA"))
  rownames(geneANetHop1) <- paste(geneANetHop1$tf, geneANetHop1$gene, sep = "__")
  geneBNetHop1 <- data.frame(tf = "tf2", gene = "geneB")
  rownames(geneBNetHop1) <- paste(geneBNetHop1$tf, geneBNetHop1$gene, sep = "__")
  geneCNetHop1 <- data.frame(tf = "tf4", gene = "geneC")
  rownames(geneCNetHop1) <- paste(geneCNetHop1$tf, geneCNetHop1$gene, sep = "__")
  geneDNetHop1 <- data.frame(tf = c("tf3", "tf4"), gene = c("geneD", "geneD"))
  rownames(geneDNetHop1) <- paste(geneDNetHop1$tf, geneDNetHop1$gene, sep = "__")
  geneANetHop2 <- rbind(geneBNetHop1, geneDNetHop1[1,])
  rownames(geneANetHop2) <- paste(geneANetHop2$tf, geneANetHop2$gene, sep = "__")
  geneBNetHop2 <- geneANetHop1[1,]
  rownames(geneBNetHop2) <- paste(geneBNetHop2$tf, geneBNetHop2$gene, sep = "__")
  geneCNetHop2 <- geneDNetHop1[2,]
  rownames(geneCNetHop2) <- paste(geneCNetHop2$tf, geneCNetHop2$gene, sep = "__")
  geneDNetHop2 <- rbind(geneANetHop1[2,], geneCNetHop1)
  rownames(geneDNetHop2) <- paste(geneDNetHop2$tf, geneDNetHop2$gene, sep = "__")
  geneANetHop3 <- geneDNetHop1[2,]
  rownames(geneANetHop3) <- paste(geneANetHop3$tf, geneANetHop3$gene, sep = "__")
  geneBNetHop3 <- geneANetHop1[2,]
  rownames(geneBNetHop3) <- paste(geneBNetHop3$tf, geneBNetHop3$gene, sep = "__")
  geneCNetHop3 <- geneDNetHop1[1,]
  rownames(geneCNetHop3) <- paste(geneCNetHop3$tf, geneCNetHop3$gene, sep = "__")
  geneDNetHop3 <- geneANetHop1[1,]
  rownames(geneDNetHop3) <- paste(geneDNetHop3$tf, geneDNetHop3$gene, sep = "__")
  subnetworksFull <- list(geneA = list(geneANetHop1, geneANetHop2, geneANetHop3),
                      geneB = list(geneBNetHop1, geneBNetHop2, geneBNetHop3),
                      geneC = list(geneCNetHop1, geneCNetHop2, geneCNetHop3),
                      geneD = list(geneDNetHop1, geneDNetHop2, geneDNetHop3))
  
  # Test method with all genes as input.
  sigEdges <- FindSignificantEdgesForHop(geneSet = c("geneA", "geneB", "geneC", "geneD"),
                                         combinedNetwork = subnetwork, pValues = pvalues,
                                         hopConstraint = 3)
  expect_true(length(setdiff(rownames(subnetworksFull$geneA[[1]]), rownames(sigEdges$geneA[[1]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneA[[2]]), rownames(sigEdges$geneA[[2]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneA[[3]]), rownames(sigEdges$geneA[[3]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneB[[1]]), rownames(sigEdges$geneB[[1]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneB[[2]]), rownames(sigEdges$geneB[[2]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneB[[3]]), rownames(sigEdges$geneB[[3]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneC[[1]]), rownames(sigEdges$geneC[[1]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneC[[2]]), rownames(sigEdges$geneC[[2]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneC[[3]]), rownames(sigEdges$geneC[[3]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneD[[1]]), rownames(sigEdges$geneD[[1]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneD[[2]]), rownames(sigEdges$geneD[[2]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneD[[3]]), rownames(sigEdges$geneD[[3]]))) == 0)
  
  # Test method with only genes A, B, C.
  sigEdges <- FindSignificantEdgesForHop(geneSet = c("geneA", "geneB", "geneC"),
                                          combinedNetwork = subnetwork, hopConstraint = 3)
  expect_true(length(setdiff(rownames(subnetworksFull$geneA[[1]]), rownames(sigEdges$geneA[[1]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneA[[2]]), rownames(sigEdges$geneA[[2]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneA[[3]]), rownames(sigEdges$geneA[[3]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneB[[1]]), rownames(sigEdges$geneB[[1]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneB[[2]]), rownames(sigEdges$geneB[[2]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneB[[3]]), rownames(sigEdges$geneB[[3]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneC[[1]]), rownames(sigEdges$geneC[[1]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneC[[2]]), rownames(sigEdges$geneC[[2]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneC[[3]]), rownames(sigEdges$geneC[[3]]))) == 0)
  
  # Test method with only genes A and C.
  sigEdges <- FindSignificantEdgesForHop(geneSet = c("geneA", "geneC"),
                                          combinedNetwork = subnetwork,
                                          hopConstraint = 3)
  expect_true(length(setdiff(rownames(subnetworksFull$geneA[[1]]), rownames(sigEdges$geneA[[1]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneA[[2]]), rownames(sigEdges$geneA[[2]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneA[[3]]), rownames(sigEdges$geneA[[3]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneC[[1]]), rownames(sigEdges$geneC[[1]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneC[[2]]), rownames(sigEdges$geneC[[2]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneC[[3]]), rownames(sigEdges$geneC[[3]]))) == 0)
  
  # Calculate the p-values for a single network
  rownames(startingNetwork) <- paste(startingNetwork$tf, startingNetwork$gene, sep = "__")
  pvalues <- CalculatePValues(network = startingNetwork, pValueChunks = 2,
                              nullDistribution = null, verbose = TRUE)
  whichSig <- which(pvalues < 0.1)
  significantEdges <- rownames(startingNetwork)[whichSig]
  subnetwork <- startingNetwork[significantEdges, c(1:2)]
  pvalues = pvalues[significantEdges]
  
  # Test method with all genes as input.
  sigEdges <- FindSignificantEdgesForHop(geneSet = c("geneA", "geneB", "geneC", "geneD"),
                                         combinedNetwork = subnetwork, pValues = pvalues,
                                         hopConstraint = 3)
  expect_true(length(setdiff(rownames(subnetworksFull$geneA[[1]]), rownames(sigEdges$geneA[[1]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneA[[2]]), rownames(sigEdges$geneA[[2]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneA[[3]]), rownames(sigEdges$geneA[[3]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneB[[1]]), rownames(sigEdges$geneB[[1]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneB[[2]]), rownames(sigEdges$geneB[[2]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneB[[3]]), rownames(sigEdges$geneB[[3]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneC[[1]]), rownames(sigEdges$geneC[[1]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneC[[2]]), rownames(sigEdges$geneC[[2]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneC[[3]]), rownames(sigEdges$geneC[[3]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneD[[1]]), rownames(sigEdges$geneD[[1]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneD[[2]]), rownames(sigEdges$geneD[[2]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneD[[3]]), rownames(sigEdges$geneD[[3]]))) == 0)
  
  # Test method with only genes A, B, C.
  sigEdges <- FindSignificantEdgesForHop(geneSet = c("geneA", "geneB", "geneC"),
                                         combinedNetwork = subnetwork, hopConstraint = 3)
  expect_true(length(setdiff(rownames(subnetworksFull$geneA[[1]]), rownames(sigEdges$geneA[[1]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneA[[2]]), rownames(sigEdges$geneA[[2]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneA[[3]]), rownames(sigEdges$geneA[[3]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneB[[1]]), rownames(sigEdges$geneB[[1]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneB[[2]]), rownames(sigEdges$geneB[[2]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneB[[3]]), rownames(sigEdges$geneB[[3]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneC[[1]]), rownames(sigEdges$geneC[[1]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneC[[2]]), rownames(sigEdges$geneC[[2]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneC[[3]]), rownames(sigEdges$geneC[[3]]))) == 0)
  
  # Test method with only genes A and C.
  sigEdges <- FindSignificantEdgesForHop(geneSet = c("geneA", "geneC"),
                                         combinedNetwork = subnetwork,
                                         hopConstraint = 3)
  expect_true(length(setdiff(rownames(subnetworksFull$geneA[[1]]), rownames(sigEdges$geneA[[1]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneA[[2]]), rownames(sigEdges$geneA[[2]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneA[[3]]), rownames(sigEdges$geneA[[3]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneC[[1]]), rownames(sigEdges$geneC[[1]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneC[[2]]), rownames(sigEdges$geneC[[2]]))) == 0)
  expect_true(length(setdiff(rownames(subnetworksFull$geneC[[3]]), rownames(sigEdges$geneC[[3]]))) == 0)
})
test_that("[BLOBFISH] BuildSubnetwork() function yields expected results",{
  
  # Construct a starting network, which will be modified.
  # Here, we expect genes A and B to be connected after 1 hop via TF2, genes A and D
  # to be connected after 1 hop via TF3, and genes A and C to be connected after 2
  # hops via TF4.
  startingNetwork <- data.frame(tf = c(rep(c("tf1", "tf2", "tf3", "tf4"), 4)),
                                gene = c(rep("geneA", 4), rep("geneB", 4), rep("geneC", 4), rep("geneD", 4)),
                                score = c(-3, 3, 5, -5, 0, 4, 0.0005, -0.5, 0, 0.0005, -1, 4, 0.0005, -2, 5, 3))
  addedNoise1 <- data.frame(tf = rep(1:100, 4), gene = c(rep("geneA", 100), 
                                                         rep("geneB", 100),
                                                         rep("geneC", 100),
                                                         rep("geneD", 100)),
                            score = stats::rnorm(400) / 10000)
  addedNoise2 <- data.frame(tf = rep(1:100, 4), gene = c(rep("geneA", 100), 
                                                         rep("geneB", 100),
                                                         rep("geneC", 100),
                                                         rep("geneD", 100)),
                            score = stats::rnorm(400) / 10000)
  addedNoise3 <- data.frame(tf = rep(1:100, 4), gene = c(rep("geneA", 100), 
                                                         rep("geneB", 100),
                                                         rep("geneC", 100),
                                                         rep("geneD", 100)),
                            score = stats::rnorm(400) / 1000)
  fullNetwork1 <- rbind(startingNetwork, addedNoise1)
  rownames(fullNetwork1) <- paste(fullNetwork1$tf, fullNetwork1$gene, sep = "__")
  
  # Create a set of networks close to the original.
  fullNetwork2 <- fullNetwork1
  fullNetwork3 <- fullNetwork1
  fullNetwork2$score <- c(fullNetwork1$score - 0.00005)
  fullNetwork3$score <- c(fullNetwork1$score + 0.00005)
  
  # Paste together the networks.
  combinedNetwork <- fullNetwork1
  combinedNetwork[,4] <- fullNetwork2$score
  combinedNetwork[,5] <- fullNetwork3$score
  
  # Null distribution is a narrower version of the normal distribution.
  null <- rnorm(n = nrow(combinedNetwork) * 3) / 100
  
  # Verify that FindConnectionsForAllHopCounts() and FindSignificantEdgesForHop() are
  # working in tandem.
  # Obtain the overlaps for 1, 2, and 3 hops.
  expect_true(length(setdiff(c("tf2__geneA", "tf2__geneB", "tf3__geneA", "tf3__geneD", "tf4__geneC", "tf4__geneD"),
                             rownames(BuildSubnetwork(geneSet = c("geneA", "geneB", "geneC", "geneD"),
                                        networks = list(fullNetwork1, fullNetwork2, fullNetwork3), 
                                        alpha = 0.1, hopConstraint = 4, nullDistribution = null)))) == 0)
  
  # Obtain the overlaps for only the first two hops, for only A and C.
  expect_true(length(setdiff(c("tf3__geneA", "tf3__geneD", "tf4__geneC", "tf4__geneD"),
                             rownames(BuildSubnetwork(geneSet = c("geneA", "geneC"),
                                                      networks = list(fullNetwork1, fullNetwork2, fullNetwork3), 
                                                      alpha = 0.1, hopConstraint = 4, nullDistribution = null)))) == 0)
  
  # Verify that FindConnectionsForAllHopCounts() and FindSignificantEdgesForHop() are
  # working in tandem. for a single network.
  # Obtain the overlaps for 1, 2, and 3 hops.
  expect_true(length(setdiff(c("tf2__geneA", "tf2__geneB", "tf3__geneA", "tf3__geneD", "tf4__geneC", "tf4__geneD"),
                             rownames(BuildSubnetwork(geneSet = c("geneA", "geneB", "geneC", "geneD"),
                                                      networks = list(fullNetwork1), 
                                                      alpha = 0.1, hopConstraint = 4, nullDistribution = null)))) == 0)
  
  # Obtain the overlaps for only the first two hops, for only A and C.
  expect_true(length(setdiff(c("tf3__geneA", "tf3__geneD", "tf4__geneC", "tf4__geneD"),
                             rownames(BuildSubnetwork(geneSet = c("geneA", "geneC"),
                                                      networks = list(fullNetwork1), 
                                                      alpha = 0.1, hopConstraint = 4, nullDistribution = null)))) == 0)
})
test_that("[BLOBFISH] RunBLOBFISH() function yields expected results",{
  
  # Check errors.
  expect_error(RunBLOBFISH(geneSet = 4, networks = list(), alpha = 0.5, hopConstraint = 5, nullDistribution = c(0,0,0)),
               paste("Wrong input type! geneSet must be a character vector. networks must be a list.",
               "alpha and hopConstraint must be scalar numeric values."))
  expect_error(RunBLOBFISH(geneSet = "g1", networks = 67, alpha = 0.5, hopConstraint = 5, nullDistribution = c(0,0,0)),
               paste("Wrong input type! geneSet must be a character vector. networks must be a list.",
                     "alpha and hopConstraint must be scalar numeric values."))
  expect_error(RunBLOBFISH(geneSet = "g1", networks = list(), alpha = "hi", hopConstraint = 5, nullDistribution = c(0,0,0)),
               paste("Wrong input type! geneSet must be a character vector. networks must be a list.",
                     "alpha and hopConstraint must be scalar numeric values."))
  expect_error(RunBLOBFISH(geneSet = "g1", networks = list(), alpha = 0.5, hopConstraint = "hi", nullDistribution = c(0,0,0)),
               paste("Wrong input type! geneSet must be a character vector. networks must be a list.",
                     "alpha and hopConstraint must be scalar numeric values."))
  expect_error(RunBLOBFISH(geneSet = "g1", networks = list(1,2,3), alpha = 0.5, hopConstraint = 5, nullDistribution = c(0,0,0)),
               "Each network must be a data frame.")
  expect_error(RunBLOBFISH(geneSet = "g1", networks = list(data.frame(tf = NA, gene = NA, score = NA, blah = NA)), 
                           alpha = 0.5, hopConstraint = 5, nullDistribution = c(0,0,0)),
               paste("Each network must have transcription factors in the first column,",
               "target genes in the second column, and scores in the third column."))
  expect_error(RunBLOBFISH(geneSet = "g1", networks = list(data.frame(tf = NA, gene = NA, score = NA)), 
                           alpha = -1, hopConstraint = 5, nullDistribution = c(0,0,0)), "alpha must be between 0 and 1, not including 0.")
  expect_error(RunBLOBFISH(geneSet = "g1", networks = list(data.frame(tf = NA, gene = NA, score = NA)), 
                           alpha = 0, hopConstraint = 5, nullDistribution = c(0,0,0)), "alpha must be between 0 and 1, not including 0.")
  expect_error(RunBLOBFISH(geneSet = "g1", networks = list(data.frame(tf = NA, gene = NA, score = NA)), 
                           alpha = 1.2, hopConstraint = 5, nullDistribution = c(0,0,0)), "alpha must be between 0 and 1, not including 0.")
  expect_error(RunBLOBFISH(geneSet = "g1", networks = list(data.frame(tf = NA, gene = NA, score = NA)), 
                           alpha = 1, hopConstraint = -4, nullDistribution = c(0,0,0)), "hopConstraint must be an even number of at least 2.")
  expect_error(RunBLOBFISH(geneSet = "g1", networks = list(data.frame(tf = NA, gene = NA, score = NA)), 
                           alpha = 1, hopConstraint = 7, nullDistribution = c(0,0,0)), "hopConstraint must be an even number of at least 2.")
  expect_error(RunBLOBFISH(geneSet = "g1", networks = list(data.frame(tf = NA, gene = NA, score = NA)), 
                           alpha = 1, hopConstraint = 4, nullDistribution = "hi"), "nullDistribution must be numeric.")
})
test_that("[BLOBFISH] PlotNetwork() generates a plot without error", {
  network <- data.frame(
    tf = c("tf1", "tf2", "tf2", "tf3"),
    gene = c("geneA", "geneA", "geneB", "geneC")
  )

  expect_error(
    PlotNetwork(network, genesOfInterest = c("geneA", "geneB")),
    NA
  )
  graphics.off()
})
test_that("[BLOBFISH] PlotNetwork() with custom colors", {
  network <- data.frame(
    tf = c("tf1", "tf2", "tf2", "tf3"),
    gene = c("geneA", "geneA", "geneB", "geneC")
  )

  expect_error(
    PlotNetwork(network, genesOfInterest = c("geneA", "geneB"),
                tfColor = "purple", nodeSize = 2, edgeWidth = 1,
                layoutBipartite = FALSE),
    NA
  )
  graphics.off()
})
test_that("[BLOBFISH] CalculatePValues() with verbose=FALSE works", {
  skip_if_not_installed("matrixTests")
  set.seed(42)
  startingNetwork <- data.frame(
    tf = c("tf1", "tf2"),
    gene = c("geneA", "geneA"),
    score = c(3, -2)
  )
  rownames(startingNetwork) <- paste(startingNetwork$tf, startingNetwork$gene, sep = "__")

  null <- rnorm(100) / 10

  pvalues <- CalculatePValues(network = startingNetwork, pValueChunks = 1,
                              nullDistribution = null, verbose = FALSE)
  expect_true(is.numeric(pvalues))
  expect_equal(length(pvalues), nrow(startingNetwork))
})
test_that("[BLOBFISH] GenerateNullPANDADistribution() function yields expected results",{
  
  # Set toy PPI and prior data.
  toyPPIpath <- system.file("extdata", "toy_ppi_prior.txt", package = "netZooR", mustWork = TRUE)
  toyPriorPath <- system.file("extdata", "toy_motif_prior.txt", package = "netZooR", mustWork = TRUE)
  colChar <- c("a", "b", "c")
  colNum <- seq(1:3)
  inputWrong1 <- "wrong1.txt"
  write.table("b oyug yiufd itduryd utd", inputWrong1)
  inputWrong2 <- "wrong2.txt"
  write.table(data.frame(c1 = colNum, c2 = colChar, c3 = colNum), inputWrong2)
  inputWrong3 <- "wrong3.txt"
  write.table(data.frame(c1 = colChar, c2 = colNum, c3 = colNum), inputWrong3)
  inputWrong4 <- "wrong4.txt"
  write.table(data.frame(c1 = colChar, c2 = colChar, c3 = colChar), inputWrong4)
  
  # Check errors in input.
  expect_error(GenerateNullPANDADistribution(ppiFile = toyPPIpath, motifFile = toyPriorPath, 
                                             sampSize = -1, numberOfPandas = 10, outputType = "vector"),
               paste("Null PANDA generation error: You must enter a sample size of at least 3."))
  expect_error(GenerateNullPANDADistribution(ppiFile = toyPPIpath, motifFile = toyPriorPath, 
                                             sampSize = 10, numberOfPandas = 10, outputType = "vect hjobpbnpor"),
               paste("Null PANDA generation error: outputType must be 'vector' or 'network'."))
  expect_error(GenerateNullPANDADistribution(ppiFile = toyPPIpath, motifFile = toyPriorPath, 
                                             sampSize = 10, numberOfPandas = -1, outputType = "vector"),
               paste("Null PANDA generation error: You must generate at least 3 PANDA networks to compute the null."))
  expect_error(suppressWarnings(GenerateNullPANDADistribution(ppiFile = "null", motifFile = toyPriorPath, 
                                             sampSize = 10, numberOfPandas = 10, outputType = "vector")),
               paste("Null PANDA generation error: Could not open PPI file."))
  expect_error(suppressWarnings(GenerateNullPANDADistribution(ppiFile = toyPPIpath, motifFile = "null", 
                                             sampSize = 10, numberOfPandas = 10, outputType = "vector")),
               paste("Null PANDA generation error: Could not open motif file."))
  expect_error(GenerateNullPANDADistribution(ppiFile = toyPPIpath, motifFile = inputWrong1, 
                                             sampSize = 10, numberOfPandas = 10, outputType = "vector"),
               paste("Null PANDA generation error: Motif format is incorrect. Must include a column with TF labels,",
                      "a column with gene labels, and a numeric score column."))
  expect_error(GenerateNullPANDADistribution(ppiFile = toyPPIpath, motifFile = inputWrong2, 
                                             sampSize = 10, numberOfPandas = 10, outputType = "vector"),
               paste("Null PANDA generation error: Motif format is incorrect. Must include a column with TF labels,",
                     "a column with gene labels, and a numeric score column."))
  expect_error(GenerateNullPANDADistribution(ppiFile = toyPPIpath, motifFile = inputWrong3, 
                                             sampSize = 10, numberOfPandas = 10, outputType = "vector"),
               paste("Null PANDA generation error: Motif format is incorrect. Must include a column with TF labels,",
                     "a column with gene labels, and a numeric score column."))
  expect_error(GenerateNullPANDADistribution(ppiFile = toyPPIpath, motifFile = inputWrong4, 
                                             sampSize = 10, numberOfPandas = 10, outputType = "vector"),
               paste("Null PANDA generation error: Motif format is incorrect. Must include a column with TF labels,",
                     "a column with gene labels, and a numeric score column."))
  expect_error(GenerateNullPANDADistribution(ppiFile = inputWrong1, motifFile = toyPriorPath, 
                                             sampSize = 10, numberOfPandas = 10, outputType = "vector"),
               paste("Null PANDA generation error: PPI format is incorrect. Must include two columns with TF labels",
                     "and a numeric score column."))
  expect_error(GenerateNullPANDADistribution(ppiFile = inputWrong2, motifFile = toyPriorPath, 
                                             sampSize = 10, numberOfPandas = 10, outputType = "vector"),
               paste("Null PANDA generation error: PPI format is incorrect. Must include two columns with TF labels",
                     "and a numeric score column."))
  expect_error(GenerateNullPANDADistribution(ppiFile = inputWrong3, motifFile = toyPriorPath, 
                                             sampSize = 10, numberOfPandas = 10, outputType = "vector"),
               paste("Null PANDA generation error: PPI format is incorrect. Must include two columns with TF labels",
                     "and a numeric score column."))
  expect_error(GenerateNullPANDADistribution(ppiFile = inputWrong4, motifFile = toyPriorPath, 
                                             sampSize = 10, numberOfPandas = 10, outputType = "vector"),
               paste("Null PANDA generation error: PPI format is incorrect. Must include two columns with TF labels",
                     "and a numeric score column."))
  
  # Delete test files.
  unlink(inputWrong1)
  unlink(inputWrong2)
  unlink(inputWrong3)
  unlink(inputWrong4)
  
  # Check that format returned is correct for both vector and network format.
  numPandas <- 10
  vec <- GenerateNullPANDADistribution(ppiFile = toyPPIpath, motifFile = toyPriorPath, 
                                       sampSize = 10, numberOfPandas = numPandas, outputType = "vector")
  toyMotif <- read.table(toyPriorPath)
  # We expect the length of the vector to be equal to the length of all network edges not in the
  # motif multiplied by the number of simulations.
  expect_equal(length(vec), ((length(unique(toyMotif[,1])) * length(unique(toyMotif[,2]))) - nrow(toyMotif[which(toyMotif[,3] == 1),])) * numPandas)
  net <- GenerateNullPANDADistribution(ppiFile = toyPPIpath, motifFile = toyPriorPath, 
                                       sampSize = 10, numberOfPandas = numPandas, outputType = "network")
  expect_equal(rownames(net), paste(net[,1], net[,2], sep = "__"))
  expect_equal(colnames(net), c("tf", "gene", paste0("net", 1:numPandas)))
})
test_that("[BLOBFISH] evaluateSubnetworkAgainstNull() function yields expected results",{
  
  # Check installation.
  skip_if_not_installed("rhdf5")
  skip_if_not_installed("reshape2")
  
  # Save null PANDA distribution.
  toyPPIpath <- system.file("extdata", "toy_ppi_prior.txt", package = "netZooR", mustWork = TRUE)
  toyPriorPath <- system.file("extdata", "toy_motif_prior.txt", package = "netZooR", mustWork = TRUE)
  nullDistribPath <- paste0(system.file("extdata", package = "netZooR", mustWork = TRUE), "/toy_null.h5")
  nullDistribWrongPath1 <- paste0(system.file("extdata", package = "netZooR", mustWork = TRUE), "/toy_null_wrong1.h5")
  nullDistribWrongPath2 <- paste0(system.file("extdata", package = "netZooR", mustWork = TRUE), "/toy_null_wrong2.RDS")
  pval <- paste0(system.file("extdata", package = "netZooR", mustWork = TRUE), "/pval.RDS")
  
  colChar <- c("a", "b", "c")
  colNum <- seq(1:3)
  toyMotif <- read.table(toyPriorPath)
  net <- GenerateNullPANDADistribution(ppiFile = toyPPIpath, motifFile = toyPriorPath, 
                                       sampSize = 10, numberOfPandas = 10, outputType = "network")
  SaveNullPANDADistribution(net, nullDistribPath)
  
  # Save null PANDA distributions with incorrect formatting.
  rhdf5::h5createFile(nullDistribWrongPath1)
  rhdf5::h5createGroup(nullDistribWrongPath1, "matrices")
  for(i in seq(3, ncol(networks))){
    wide <- unclass(xtabs(score ~ tf + gene, data = data.frame(tf = networks[,1],
                                                               gene = networks[,2],
                                                               score = networks[,i])))
    rhdf5::h5write(wide, nullDistribWrongPath1, paste0("matrices/", as.character(i-2)))
  }
  saveRDS(net, nullDistribWrongPath2)
  
  # Create a toy network.
  startingNetwork <- toyMotif
  startingNetwork[,3] <- c(rep(c(-3, 3, 5, -5, 0, 4, 0.0005, -0.5, 0, 0.0005, -1, 4, 0.0005, -2, 5, 3), 2),
                            c(5, 5, 5, 5))
  toyNetwork <- unclass(xtabs(score ~ tf + gene, data = data.frame(tf = startingNetwork[,1],
                                                                   gene = startingNetwork[,2],
                                                                   score = startingNetwork[,3])))
  shortNetwork <- toyNetwork[1:4,]
  wrongNetwork1 <- toyNetwork
  rownames(wrongNetwork1) <- paste0("a", 1:nrow(wrongNetwork1))
  colnames(wrongNetwork1) <- paste0("a", 1:ncol(wrongNetwork1))
  
  # Check that the file exists and is correctly formatted.
  expect_error(evaluateSubnetworkAgainstNull(file = nullDistribWrongPath1, 
                                network = startingNetwork, 
                                logging = FALSE, 
                                n = 5, 
                                pvalFile = , alpha = 0.05,
                                adjustmentMethod = "none"),
               "H5 file must contain a matrices group with tfs and genes")
  expect_error(evaluateSubnetworkAgainstNull(file = nullDistribWrongPath2, 
                                             network = startingNetwork, 
                                             logging = FALSE, 
                                             n = 5, 
                                             pvalFile = , alpha = 0.05,
                                             adjustmentMethod = "none"),
               "H5 file must contain a matrices group with tfs and genes")
  
  # Check that the network exists and is correctly formatted.
  expect_error(evaluateSubnetworkAgainstNull(file = nullDistribPath, 
                                       network = wrongNetwork1, 
                                       logging = FALSE, 
                                       n = 5, 
                                       pvalFile = pval, 
                                       alpha = 0.05,
                                       adjustmentMethod = "none"),
               "No row or column names overlap between null networks and the input network")
  
  # Test invalid values of n.
  expect_error(evaluateSubnetworkAgainstNull(file = nullDistribPath, 
                                             network = toyNetwork, 
                                             logging = FALSE, 
                                             n = 11, 
                                             pvalFile = pval, 
                                             alpha = 0.05,
                                             adjustmentMethod = "none"),
               "n is greater than the number of null networks")
  expect_error(evaluateSubnetworkAgainstNull(file = nullDistribPath, 
                                             network = toyNetwork, 
                                             logging = FALSE, 
                                             n = 0, 
                                             pvalFile = pval, 
                                             alpha = 0.05,
                                             adjustmentMethod = "none"),
               "n is outside the range of acceptable values \\(integers of at least 3\\)")
  expect_error(evaluateSubnetworkAgainstNull(file = nullDistribPath, 
                                             network = toyNetwork, 
                                             logging = FALSE, 
                                             n = 0.5, 
                                             pvalFile = pval, 
                                             alpha = 0.05,
                                             adjustmentMethod = "none"),
               "n is outside the range of acceptable values \\(integers of at least 3\\)")
  expect_error(evaluateSubnetworkAgainstNull(file = nullDistribPath, 
                                             network = toyNetwork, 
                                             logging = FALSE, 
                                             n = 0.5, 
                                             pvalFile = pval, 
                                             alpha = 2,
                                             adjustmentMethod = "none"),
               "n is outside the range of acceptable values \\(integers of at least 3\\)")
  
  # Test invalid p-value file.
  expect_error(evaluateSubnetworkAgainstNull(file = nullDistribPath, 
                                       network = toyNetwork, 
                                       logging = FALSE, 
                                       n = 5, 
                                       pvalFile = "ai[fjoadpi/safpjdsiajfpidjsa.txt", 
                                       alpha = 0.05,
                                       adjustmentMethod = "none"),
               "p-value file invalid")
  
  # Test invalid p-value adjustment method.
  expect_error(evaluateSubnetworkAgainstNull(file = nullDistribPath, 
                                             network = toyNetwork, 
                                             logging = FALSE, 
                                             n = 5, 
                                             pvalFile = pval, 
                                             alpha = 0.05,
                                             adjustmentMethod = "Schmitzfield-Chan"),
               "'arg' should be one of “holm”, “hochberg”, “hommel”, “bonferroni”, “BH”, “BY”, “fdr”, “none”")
  
  # Test invalid alpha.
  expect_error(evaluateSubnetworkAgainstNull(file = nullDistribPath, 
                                             network = toyNetwork, 
                                             logging = FALSE, 
                                             n = 5, 
                                             pvalFile = pval, 
                                             alpha = -1,
                                             adjustmentMethod = "none"),
               "alpha must be between 0 and 1")
  # Test invalid alpha.
  expect_error(evaluateSubnetworkAgainstNull(file = nullDistribPath, 
                                             network = toyNetwork, 
                                             logging = FALSE, 
                                             n = 5, 
                                             pvalFile = pval, 
                                             alpha = 2,
                                             adjustmentMethod = "none"),
               "alpha must be between 0 and 1")
  
  # Evaluate the subnetwork with various input types, with and without adjustment, 
  # with and without logging, and with and without the pvalue file.
  res <- evaluateSubnetworkAgainstNull(file = nullDistribPath, 
                                             network = toyNetwork, 
                                             logging = FALSE, 
                                             n = 5, 
                                             pvalFile = pval, 
                                             alpha = 0.2,
                                             adjustmentMethod = "none")
  expect_identical(rownames(res), rownames(toyNetwork))
  expect_identical(colnames(res), colnames(toyNetwork))
  expect_all_equal(res[which(toyNetwork > 2)], 1)
  expect_all_equal(res[which(toyNetwork < -1)], 0)
  expect_true(file.exists(pval))
  unlink(pval)
  
  res <- evaluateSubnetworkAgainstNull(file = nullDistribPath, 
                                       network = toyNetwork, 
                                       logging = FALSE, 
                                       n = 10, 
                                       pvalFile = pval, 
                                       alpha = 0.1,
                                       adjustmentMethod = "none")
  expect_identical(rownames(res), rownames(toyNetwork))
  expect_identical(colnames(res), colnames(toyNetwork))
  expect_all_equal(res[which(toyNetwork > 2)], 1)
  expect_all_equal(res[which(toyNetwork < -1)], 0)
  expect_true(file.exists(pval))
  unlink(pval)
  
  res <- evaluateSubnetworkAgainstNull(file = nullDistribPath, 
                                       network = toyNetwork, 
                                       logging = FALSE, 
                                       n = 10, 
                                       pvalFile = pval, 
                                       alpha = 0.1,
                                       adjustmentMethod = "bonferroni")
  expect_identical(rownames(res), rownames(toyNetwork))
  expect_identical(colnames(res), colnames(toyNetwork))
  expect_all_equal(res[which(toyNetwork < 10)], 0)
  expect_true(file.exists(pval))
  unlink(pval)
  
  expect_output(evaluateSubnetworkAgainstNull(file = nullDistribPath, 
                                               network = toyNetwork, 
                                               logging = TRUE, 
                                               n = 10, 
                                               pvalFile = pval, 
                                               alpha = 0.1,
                                               adjustmentMethod = "none"),
                 "Calculating distribution of nulls - network 1")
  
  # Remove all files.
  unlink(pval)
  unlink(nullDistribPath)
  unlink(nullDistribWrongPath1)
  unlink(nullDistribWrongPath2)
})