library(survey)
dat <- data.frame(id=1:12, take=rep(c(FALSE,TRUE),6))
for (method in c("full", "simple", "approx")) {
    d <- twophase(id=list(~id,~id), data=dat, subset=~take, method=method)
    stopifnot(identical(dimnames(d),dimnames(model.frame(d))),
              identical(rownames(d),rownames(dat)[dat$take]))
}
