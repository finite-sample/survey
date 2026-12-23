library(survey)
dat <- data.frame(a=rep(1:3,each=4), b=rep(1:4,3), v=1:12)
d <- xdesign(id=list(~a,~b), data=dat, weights=~1)
changed <- transform(d, twice=2*v)
stopifnot(identical(changed$adjacency, d$adjacency),
          identical(changed$design$variables$twice, 2*dat$v),
          identical(svymean(~twice, changed), svymean(~twice, update(d, twice=2*v))))
