library(survey)
d <- svydesign(~1, weights=~1, data=survival::lung)
fit <- svycoxph(Surv(time,status)~age+sex, d)
ref <- coxph(Surv(time,status)~age+sex, data=survival::lung)
penalty <- sum(diag(solve(vcov(ref), vcov(fit))))
for (k in c(0, 2, 4)) {
    expected <- -2*as.numeric(logLik(ref)) + k*penalty
    stopifnot(all.equal(unname(AIC(fit, k=k)["AIC"]), expected),
              identical(extractAIC(fit, k=k), AIC(fit, k=k)))
}
null <- svycoxph(Surv(time,status)~1, d)
stopifnot(all.equal(unname(AIC(null)["AIC"]), -2*ref$loglik[1]),
          identical(AIC(null, fit), rbind(AIC(null), AIC(fit))))
