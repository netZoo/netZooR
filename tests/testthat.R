library(testthat)
library(netZooR)

# Each test file downloads its own data with netzoo_download(), defined in
# testthat/helper-netzoo-data.R.
test_check("netZooR")
