context("test pandaDiffEdges() result")

test_that("pandaDiffEdges() works or not", {
  
  netzoo_download("unittest_datasets/pandadiffedges/pandadiffedges.RData")
  suppressWarnings(load("./pandadiffedges.RData"))
  
  diffPanda <- pandaDiffEdges(T4Panda_subset, T10Panda_subset)
  expect_equal(diffPanda,T4T10diffPanda)
  
})