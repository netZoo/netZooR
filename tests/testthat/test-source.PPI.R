context("test source PPI")

test_that("sourcePPI works", {
  skip_if_offline()
  skip_if_not_installed("STRINGdb")
  tf <- data.frame(matrix(c("Rv0022c","Rv0023","Rv0042c","Rv0043c","Rv0047c","Rv0054"), 
                          nrow=6, byrow=T),stringsAsFactors=FALSE)
  # STRINGdb Version 10
  if(R.Version()$major=="3"){
    netzoo_download("unittest_datasets/source.PPI/source.PPI.RData")
    suppressWarnings(load("./source.PPI.RData"))
    actual_PPI_V10 <- sourcePPI(tf,"10",83332)
    ppiV10$from = as.factor(ppiV10$from)
    ppiV10$to = as.factor(ppiV10$to)
    expect_equal(actual_PPI_V10, ppiV10)
  }
  # STRINGdb Version 11
  else if(R.Version()$major=="4"){
    actual_PPI_V11 <- sourcePPI(tf,"11",83332)
    ppiV11 <- data.frame(from = c("Rv0022c","Rv0023","Rv0042c","Rv0023"),
                         to = c("Rv0023","Rv0042c","Rv0043c","Rv0047c"),
                         score = as.character(rep(1, 4)))
    if (getRversion() < "4.6.0") {
      # For R versions less than 4.6.0, compare to the old string.
      netzoo_download("unittest_datasets/source.PPI/source.PPI.RData")
      suppressWarnings(load("./source.PPI.RData"))
    }
    expect_equal(actual_PPI_V11, ppiV11)
  }
}) 
