context("test panda.to.alpaca function")

test_that(" panda.to.alpaca works or not", {
  netzoo_download("unittest_datasets/pandatoalpaca/pandatoalpaca.RData")
  suppressWarnings(load("./pandatoalpaca.RData"))
  alpaca <- pandaToAlpaca(T4Panda_subset,T10Panda_subset,NULL,verbose = F)
  expect_equal(alpaca, T4T10Alpaca)
}) 
