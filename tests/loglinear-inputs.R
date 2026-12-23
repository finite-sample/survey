library(survey)
data(api)
d <- svydesign(~dnum,weights=~pw,data=apiclus1)
one <- svyloglin(~stype,d)
stopifnot(all.equal(unname(fitted(one$model)/one$n),
                    as.numeric(coef(svymean(~stype,d)))))
a <- svyloglin(~stype+comp.imp,d)
other <- svyloglin(~stype*comp.imp,subset(d,api00>500))
msg <- function(x) tryCatch(x,error=conditionMessage)
stopifnot(grepl("same data",msg(anova(a,other))),
          grepl("nested",msg(anova(a,a))))
