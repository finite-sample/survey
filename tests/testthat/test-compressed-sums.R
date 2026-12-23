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

test_that("grouping cannot cancel a replicate total or mean", {
  d <- data.frame(x=c(2^53, -2^54, 2^53, 1), pw=1)
  w <- rbind(c(2,0), c(1,1), c(0,2), c(2,0))
  full <- svrepdesign(data=d, weights=~pw, repweights=w, type="other",
                      scale=1, rscales=c(1,1), mse=FALSE, combined.weights=FALSE)
  for (negative.weights in c(FALSE, TRUE)) {
    if (negative.weights) {
      full$variables$x <- abs(d$x)
      full$repweights[2,] <- -1
    }
    small <- full
    small$repweights <- compressWeights(full$repweights)
    for (stat in list(svytotal, svymean)) {
      ref <- stat(~x, full, return.replicates=TRUE)
      got <- stat(~x, small, return.replicates=TRUE)
      expected <- if (identical(stat, svytotal)) 2 else 2/sum(full$repweights[,1])
      expect_equal(as.numeric(ref$replicates), c(expected, 0))
      expect_equal(as.numeric(got$replicates), c(expected, 0))
      expect_equal(vcov(got), vcov(ref))
    }
  }
})

test_that("integer bootstrap counts give the same estimates as expanded weights", {
  w <- rbind(c(2L,0L), c(0L,2L), c(2L,0L), c(0L,2L))
  d <- data.frame(x=1:4, pw=c(1,3,2,4))
  full <- svrepdesign(data=d, weights=~pw, repweights=w, type="other",
                      scale=1, rscales=c(1,1), combined.weights=FALSE)
  small <- compressWeights(full)
  expect_type(small$repweights$weights, "integer")
  for (stat in list(svytotal, svymean))
    expect_equal(stat(~x, small, return.replicates=TRUE),
                 stat(~x, full, return.replicates=TRUE))
})
