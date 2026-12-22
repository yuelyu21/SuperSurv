library(SuperSurv)
f <- getFromNamespace('.simplex_least_squares', 'SuperSurv')
mom <- getFromNamespace('.ssqp_moments', 'SuperSurv')
restart <- getFromNamespace('.ssqp_restarted', 'SuperSurv')
set.seed(638421)
X <- matrix(runif(240*6),240)
a <- X[,1]; b <- X[,2]
w <- rep(c(0,1,2,5),60)
check <- function(A,y,expected=NULL) {
 z <- f(A,y,w,1e-10,10000L)
 g <- 2*drop(crossprod(A,w*(drop(A%*%z$weights)-y)))/sum(w)
 stopifnot(z$converged, all(z$weights>=0), abs(sum(z$weights)-1)<1e-12,
           sum(z$weights*(g-min(g)))<=1e-10, z$objective.gap<=1e-10,
           abs(z$objective-mean(w*(drop(A%*%z$weights)-y)^2))<1e-12)
 if(!is.null(expected)) stopifnot(max(abs(z$weights-expected))<1e-8)
 z
}
z <- check(cbind(a,a,b),.7*a+.3*b,c(.35,.35,.3))
for (p in list(c(2,1,3),c(3,1,2),c(1,3,2))) {
 A <- cbind(a,a,b)[,p]
 stopifnot(max(abs(check(A,.7*a+.3*b)$weights[order(p)]-z$weights))<1e-8)
}
check(cbind(a,a,a),b,rep(1/3,3))
check(cbind(a,b),.8*a+.2*b,c(.8,.2))
check(cbind(a,b),2*a-b,c(1,0))
for(A in list(cbind(a,b,(a+b)/2),cbind(a,a,b,(a+b)/2),
              cbind(a,a+1e-9*(X[,3]-a),b))) {
 z <- check(A,.7*a+.3*b)
 stopifnot(max(abs(drop(A%*%z$weights)-(.7*a+.3*b)))<1e-7)
}
y <- drop(X%*%c(.3,.2,.4,.1,0,0))+rnorm(240,0,.02)
M <- mom(X,y,w)
z <- restart(M,budget=0L)
stopifnot(z$converged,z$method=='restart')
z <- restart(M,budget=0L,second=0L)
stopifnot(z$converged,z$method=='transfer')
stopifnot(inherits(try(restart(M,budget=0L,second=0L,rescue=0L),silent=TRUE),'try-error'))
for(bad in list(-w,w*0,replace(w,1,NA_real_)))
 stopifnot(inherits(try(f(X,y,bad,1e-10,10000L),silent=TRUE),'try-error'))
# New scalar solver tested against an independent weighted closed form.
d <- a-b; target <- y-b
u <- min(1,max(0,sum(w*d*target)/sum(w*d*d)))
check(cbind(a,b),y,c(u,1-u))
cat('PASS duplicate symmetry, permutations, collinearity, scalar solution, both fallbacks, failure and invalid inputs\n')
