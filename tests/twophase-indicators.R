library(survey)
dat <- data.frame(id=1:12, take=rep(0:1,6))
for (method in c("full","simple","approx")) {
    make <- function(s) twophase(id=list(~id,~id), data=dat, subset=s, method=method)
    stopifnot(identical(model.frame(make(~take)),model.frame(make(~I(take==1)))),
              identical(model.frame(make(dat$take))$id,seq(2L,12L,2L)))
    for (bad in list(c(TRUE,FALSE), dat$take+1, replace(dat$take, 2, NA)))
        stopifnot(inherits(try(make(bad),silent=TRUE),"try-error"))
}
