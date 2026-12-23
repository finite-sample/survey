library(survey)
df <- survival::lung[1:60,c("time","status","age","sex")]
df$w <- rep(c(1,2),30)
df$age[4] <- NA
d <- as.svrepdesign(svydesign(~1,weights=~w,data=df),type="JK1")
fit <- function(design) svycoxph(Surv(time,status)~age+sex,design,return.replicates=TRUE)
a <- fit(d)
b <- fit(d[!is.na(df$age),])
stopifnot(nrow(a$survey.design)==nrow(a$x),
          all.equal(a$replicates, b$replicates, tolerance=1e-7),
          all.equal(vcov(a), vcov(b), tolerance=1e-7))
