library(survey)
dat <- data.frame(id=1:12, take=rep(c(FALSE,TRUE),6), v=1:12)
dat$v[4] <- NA
for (method in c("full","simple","approx")) {
    d <- twophase(list(~id,~id),data=dat,subset=~take,method=method)
    stopifnot(inherits(try(na.fail(d),silent=TRUE), "try-error"))
    for (action in list(na.omit, na.exclude)) {
        clean <- action(d)
        stopifnot(length(weights(clean))==nrow(clean),
                  all.equal(vcov(svymean(~v,clean)),vcov(svymean(~v,d,na.rm=TRUE))),
                  all.equal(coef(svymean(~v,clean)),coef(svymean(~v,d,na.rm=TRUE))))
        stopifnot(identical(model.frame(clean)$id,c(2L,6L,8L,10L,12L)),
                  identical(na.fail(clean),clean),
                  identical(attr(clean,"na.action"),attr(action(model.frame(d)),"na.action")))
    }
}

## PPS subsetting retains all phase-two rows with zero weights for omissions.
dat$prob <- rep(c(.4,.5,.6),4)
pps <- twophase(list(~id,~id),subset=~take,data=dat,
                probs=list(NULL,~prob),pps=list(NULL,"brewer"))
stopifnot(grepl("PPS",tryCatch(na.omit(pps),error=conditionMessage)))
