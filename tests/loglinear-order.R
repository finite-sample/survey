library(survey)
data(api)
d <- svydesign(id=~dnum, weights=~pw, data=apiclus1, fpc=~fpc)
previous <- NULL
for (order in c("EHM","EMH","HEM","HME","MEH","MHE")) {
    lev <- strsplit(order, "")[[1]]
    dd <- update(d, stype=factor(stype, levels=lev))
    a <- svyloglin(~stype + comp.imp, dd)
    b <- update(a, ~.^2)
    result <- anova(a, b, integrate=requireNamespace("CompQuadForm", quietly=TRUE))
    ref <- svychisq(~stype + comp.imp, dd)
    stopifnot(all.equal(result$score$p[3], unname(ref$p.value)))
    values <- c(result$dev$p, result$score$p, sort(result$a))
    if (!is.null(previous)) stopifnot(all.equal(values, previous))
    previous <- values
}

## One cell is empty. The saturated fit cannot supply its inverse variance.
f <- ~comp.imp + sch.wide
a <- svyloglin(f,d)
ref <- svychisq(f,d)
result <- anova(a,update(a,~.^2))
stopifnot(all.equal(result$score$p[3],unname(ref$p.value),tolerance=1e-6))
