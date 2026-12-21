# Research prototype: weighted least squares on the simplex, no dependencies.
# Center on one feasible prediction before forming crossproducts.
.ssqp_moments <- function(X,y,w=rep(1,nrow(X))){
  stopifnot(is.matrix(X),is.numeric(X),nrow(X)>0,ncol(X)>0,
            is.numeric(y),length(y)==nrow(X),is.null(dim(y)),
            is.numeric(w),length(w)==nrow(X),is.null(dim(w)),
            all(is.finite(X)),all(is.finite(y)),all(is.finite(w)),
            min(w)>=0,sum(w)>0,is.finite(sum(w)))
  k <- ncol(X)
  anchor <- X[,k]
  Z <- X-anchor
  p <- w/sum(w)
  H <- crossprod(Z,Z*p)
  b <- drop(crossprod(Z,(y-anchor)*p))
  stopifnot(all(is.finite(H)),all(is.finite(b)))
  list(H=H,b=b,k=k)
}
.ssqp_gradient <- function(M,u) 2*drop(M$H%*%u-M$b)
.ssqp_gap <- function(M,u) {
  if(!is.numeric(u)||length(u)!=M$k||any(!is.finite(u))||
     min(u)<0||abs(sum(u)-1)>1e-10) return(Inf)
  g <- .ssqp_gradient(M,u)
  max(0,sum(u*(g-min(g))))
}
# Solve on the current face. If the proposed solution has negative entries,
# move only to the first boundary and drop the zero-weight columns.
.ssqp_face_solve <- function(M,tol,budget,start=NULL){
  k <- M$k
  if(k==1L) return(list(u=1,n=0L))
  if(k==2L) {
    h <- M$H[1,1]
    a <- if(h==0) 0.5 else max(0,min(1,M$b[1]/h))
    return(list(u=c(a,1-a),n=1L))
  }
  u <- rep(1/k,k)
  ix <- seq_len(k)
  if(!is.null(start)){
    u <- as.numeric(ix==start)
    ix <- start
  }
  for(i in seq_len(budget)){
    v <- numeric(k)
    s <- length(ix)
    j <- ix[s]
    if(s>1){
      a <- ix[-s]
      D <- M$H[a,a,drop=FALSE]-M$H[a,j]-rep(M$H[j,a],each=s-1L)+M$H[j,j]
      rhs <- M$b[a]-M$b[j]-M$H[a,j]+M$H[j,j]
      if(!is.finite(rcond(D))||rcond(D)<1e-12)
        return(list(u=u,n=i,reason="singular_face"))
      v[a] <- solve(D,rhs)
    }
    v[j] <- 1-sum(v)
    neg <- which(v<0)
    if(length(neg)){
      frac <- u[neg]/(u[neg]-v[neg])
      u <- pmax(0,u+min(frac)*(v-u))
      u[neg[which.min(frac)]] <- 0
      u <- u/sum(u)
      ix <- which(u>0)
    } else {
      u <- v/sum(v)
      if(.ssqp_gap(M,u)<=tol) return(list(u=u,n=i))
      ix <- unique(c(which(u>0),which.min(.ssqp_gradient(M,u))))
    }
  }
  list(u=u,n=budget,reason="face_budget")
}
# Independent rescue: exact line search between an active donor and the
# best recipient. Works also when a Gram matrix is singular.
.ssqp_transfer_solve <- function(M,u,tol,budget){
  if(!is.finite(.ssqp_gap(M,u))) u <- rep(1/M$k,M$k)
  steps <- 0L
  for(i in seq_len(budget)){
    g <- .ssqp_gradient(M,u)
    if(sum(u*(g-min(g)))<=tol) break
    from <- which.max(ifelse(u>0,g,-Inf))
    to <- which.min(g)
    h <- M$H[from,from]+M$H[to,to]-2*M$H[from,to]
    amt <- if(h<=0) u[from] else min(u[from],(g[from]-g[to])/(2*h))
    u[from] <- u[from]-amt
    u[to] <- u[to]+amt
    steps <- i
  }
  list(u=u/sum(u),n=steps)
}
# Start at the best single learner if the original face is rank-deficient
# or the first pass fails. No arbitrary ridge or forced column removal.
.ssqp_restarted <- function(M,tol=1e-10,budget=10L*M$k+20L,second=10L*M$k+20L,rescue=20000L){
  attempt <- function(n,start=NULL){
    tryCatch(.ssqp_face_solve(M,tol,n,start=start),error=function(e)
      list(u=rep(1/M$k,M$k),n=0L,reason="linear_solve_error"))
  }
  z <- attempt(budget)
  via <- c("single","scalar","active")[min(M$k,3L)]
  why <- z$reason
  if(!is.null(why)||.ssqp_gap(M,z$u)>tol) {
    if(is.null(why)) why <- "certificate"
    alt <- attempt(second,which.min(diag(M$H)-2*M$b))
    via <- "restart"
    if(.ssqp_gap(M,alt$u)>tol){
      best <- if(.ssqp_gap(M,alt$u)<.ssqp_gap(M,z$u)) alt$u else z$u
      last <- .ssqp_transfer_solve(M,best,tol,rescue)
      alt <- list(u=last$u,n=alt$n+last$n)
      via <- "transfer"
    }
    z <- list(u=alt$u,n=z$n+alt$n)
  }
  cert <- .ssqp_gap(M,z$u)
  if(!is.finite(cert)||cert>tol) stop("Uncertified squared update after rescue; .ssqp_gap = ",cert)
  list(weights=z$u,certificate=cert,converged=TRUE,iterations=z$n,
       method=via,reason=if(is.null(why))"none" else why)
}

# Exact duplicate columns share their total weight equally. No tolerance-based
# merging: near duplicates remain distinct candidates. Internal helpers only.
.simplex_least_squares <- function(preds, outcome, weights, tol, maxit) {
  M <- .ssqp_moments(preds, outcome, weights)
  stopifnot(length(tol) == 1L, is.finite(tol), tol > 0,
            length(maxit) == 1L, is.finite(maxit), maxit >= 1)
  # Certify both normalized weighted loss and the reported mean weighted loss.
  target <- min(tol, 1e-10)
  internal_tol <- target / max(1, mean(weights))
  budget <- min(as.integer(maxit), 10L * M$k + 20L)
  fit <- .ssqp_restarted(M, tol = internal_tol, budget = budget,
                        second = budget, rescue = as.integer(maxit))
  u <- fit$weights
  remaining <- seq_len(ncol(preds))
  while (length(remaining)) {
    first <- remaining[1L]
    same <- remaining[vapply(remaining, function(j)
      all(preds[, j] == preds[, first]), logical(1))]
    u[same] <- sum(u[same]) / length(same)
    remaining <- setdiff(remaining, same)
  }
  residual <- drop(preds %*% u) - outcome
  g <- 2 * drop(crossprod(preds, weights * residual)) / sum(weights)
  certificate <- max(0, sum(u * (g - min(g))))
  if (!is.finite(certificate) || certificate > internal_tol ||
      !is.finite(.ssqp_gap(M, u)) || .ssqp_gap(M, u) > internal_tol)
    stop("Uncertified squared update after duplicate allocation")
  list(weights = u, converged = TRUE, iterations = fit$iterations,
       objective = mean(weights * residual^2), solver = fit$method,
       certificate = certificate, objective.gap = certificate * mean(weights),
       fallback.reason = fit$reason)
}
