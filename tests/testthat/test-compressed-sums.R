test_that("compressed means and totals agree with expanded replicate weights", {
  data(api)
  d <- svydesign(~dnum, weights=~pw, data=apiclus1)
  jk <- as.svrepdesign(d, type="JK1", compress=TRUE)
  jk <- update(jk, value=replace(api00, 2, NA))

  for (combined in c(FALSE, TRUE)) {
    small <- jk
    if (combined) {
      small$repweights <- compressWeights(weights(jk, type="analysis"))
      small$combined.weights <- TRUE
    } else {
      # Sampling weights can vary within a single replicate pattern.
      small$pweights <- seq_along(jk$pweights)
    }
    # Subset after compression to leave gaps and reorder the patterns.
    rows <- rev(which(small$repweights$index %% 3 != 0))
    small <- small[rows, ]
    full <- small
    full$repweights <- as.matrix(small$repweights)
    for (stat in list(svymean, svytotal)) {
      for (f in list(~api00, ~value+stype)) {
        ref <- stat(f, full, na.rm=TRUE, return.replicates=TRUE)
        got <- stat(f, small, na.rm=TRUE, return.replicates=TRUE)
        expect_equal(got, ref, tolerance=1e-10)
      }
    }
  }
})
