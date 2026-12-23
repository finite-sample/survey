library(survey)
dat <- survival::lung[1:60,c("time","status","age","sex")]
dat$w <- rep(c(1,2),30)
d <- as.svrepdesign(svydesign(~1,weights=~w,data=dat),type="JK1")
f <- Surv(time,status)~age+sex
fit <- svycoxph(f, d, rescale=FALSE, multicore=FALSE)
ref <- coxph(f, data=dat, weights=w)
stopifnot(all.equal(coef(fit), coef(ref)),
          all.equal(coef(svycoxph(f,d,rescale=TRUE)), coef(ref),tolerance=1e-6))
if (.Platform$OS.type != "windows") {
    options(mc.cores=2)
    parallel.fit <- svycoxph(f, d, rescale=FALSE, multicore=TRUE)
    stopifnot(all.equal(vcov(fit),vcov(parallel.fit)))
}
