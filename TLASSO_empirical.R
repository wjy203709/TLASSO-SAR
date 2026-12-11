# TLASSO empirical study. Run: Rscript TLASSO_empirical.R
# Dependencies: install.packages(c("spData", "Matrix"))
# Both training responses use the same geographic split and corrected test response.
solver <- list(max_outer=500L, max_beta=2000L, tol=1e-7, beta_tol=1e-9, rho_bound=0.9)

knn_spatial <- function(coords, ids, k=5L) {
  coords <- as.matrix(coords); n <- nrow(coords)
  stopifnot(n > k, k >= 1L, ncol(coords)==2L,
            length(ids)==n, !anyDuplicated(ids), all(is.finite(coords)))
  D <- as.matrix(dist(coords)); diag(D) <- Inf
  nn <- t(vapply(seq_len(n), function(i)
    order(D[i,], ids)[seq_len(k)], integer(k)))
  W <- matrix(0,n,n)
  W[cbind(rep(seq_len(n),each=k),as.vector(t(nn)))] <- 1/k
  dimnames(W) <- list(as.character(ids),as.character(ids))
  matrix_spatial(W)
}

matrix_spatial <- function(W) {
  W <- as.matrix(W); n <- nrow(W)
  stopifnot(ncol(W)==n, all(is.finite(W)))
  list(n=n, W=W, W_sparse=Matrix::Matrix(W,sparse=TRUE),
       eig=eigen(W,only.values=TRUE)$values)
}

w_times <- function(s,x) {
  ans <- s$W %*% x
  if(is.null(dim(x))) as.vector(ans) else as.matrix(ans)
}

logdet_sar <- function(s,rho) {
  q <- 1-rho*s$eig
  if(any(!is.finite(q)) || min(Mod(q))<1e-9) return(-Inf)
  # Complex eigenvalues occur in conjugate pairs for a real directed graph.
  sum(log(Mod(q)))
}

trace_sar <- function(s,rho) {
  q <- 1-rho*s$eig
  if(min(Mod(q))<1e-9) stop('Singular SAR trace')
  Re(sum(s$eig/q))
}

sar_solve <- function(s,rho,x) {
  stopifnot(length(rho)==1L, is.finite(rho))
  if(min(Mod(1-rho*s$eig))<1e-9) stop('Singular SAR system')
  A <- Matrix::Diagonal(s$n)-rho*s$W_sparse
  ans <- Matrix::solve(A,as.matrix(x))
  ans <- as.matrix(ans)
  if(any(!is.finite(ans))) stop('Nonfinite SAR solution')
  if(is.null(dim(x))) as.vector(ans) else ans
}

load_boston_real <- function() {
  if (!nzchar(system.file(package='spData')))
    stop('Install the data package first: install.packages("spData")')
  e <- new.env(); utils::data('boston',package='spData',envir=e)
  b <- e$boston.c; xy <- as.matrix(e$boston.utm)
  stopifnot(nrow(b)==506L,nrow(xy)==506L,ncol(xy)==2L)
  # boston.utm is shipped in the same row order as boston.c (UTM zone 19).
  num <- function(x) as.numeric(as.character(x))
  X <- cbind(CRIM=num(b$CRIM),ZN=num(b$ZN),INDUS=num(b$INDUS),
    CHAS=num(b$CHAS),NOX_squared=num(b$NOX)^2,RM_squared=num(b$RM)^2,
    AGE=num(b$AGE),log_DIS=log(num(b$DIS)),log_RAD=log(num(b$RAD)),
    TAX=num(b$TAX),PTRATIO=num(b$PTRATIO),B=num(b$B),log_LSTAT=log(num(b$LSTAT)))
  y <- log(b$CMEDV)
  if(any(!is.finite(c(y,X,xy))))
    stop('Invalid transformed values: inspect input; do not silently change 450/56 counts')
  list(y=as.numeric(y), X=X, coords=xy, ids=seq_len(506L), raw=b)
}

raw_subset <- function(raw,index) {
  list(y=raw$y[index],X=raw$X[index,,drop=FALSE],
       coords=raw$coords[index,,drop=FALSE],ids=raw$ids[index])
}

center_training <- function(raw,s) {
  center <- list(y=mean(raw$y),x=colMeans(raw$X))
  data <- list(y=raw$y-center$y,
    X=cbind('(Intercept)'=1,sweep(raw$X,2,center$x,'-')),
    spatial=s,ids=raw$ids)
  list(data=data,center=center)
}

apply_center <- function(raw,s,center) {
  list(y=raw$y-center$y,
       X=cbind('(Intercept)'=1,sweep(raw$X,2,center$x,'-')),
       spatial=s,ids=raw$ids)
}

# Exact minimum-cost assignment with capacities. Successive shortest augmenting
# paths on the small cluster residual graph; costs depend only on coordinates.
capacity_assignment <- function(cost,capacity) {
  cost <- as.matrix(cost); n <- nrow(cost); K <- ncol(cost)
  stopifnot(sum(capacity)==n,all(capacity>0),all(is.finite(cost)))
  if(K==2L) {
    a <- rep(2L,n); a[order(cost[,1]-cost[,2],seq_len(n))[seq_len(capacity[1])]] <- 1L
    return(a)
  }
  a <- integer(n); used <- integer(K)
  for(p in seq_len(n)) {
    change <- matrix(Inf,K,K); mover <- matrix(NA_integer_,K,K)
    for(j in seq_len(K)) {
      ii <- which(a==j)
      if(!length(ii)) next
      diff <- sweep(cost[ii,,drop=FALSE],1,cost[ii,j],'-')
      for(l in setdiff(seq_len(K),j)) {
        m <- which.min(diff[,l]); change[j,l] <- diff[m,l]; mover[j,l] <- ii[m]
      }
    }
    dd <- cost[p,]; paths <- lapply(seq_len(K),function(j)j)
    for(step in seq_len(K-1L)) {
      old <- dd; oldpaths <- paths
      for(j in seq_len(K)) for(l in setdiff(seq_len(K),j)) {
        if(l %in% oldpaths[[j]]) next
        cand <- old[j]+change[j,l]
        if(cand < dd[l]-1e-12) {dd[l]<-cand;paths[[l]]<-c(oldpaths[[j]],l)}
      }
      if(max(abs(dd-old))<1e-12) break
    }
    free <- which(used<capacity); end <- free[which.min(dd[free])]; path <- paths[[end]]
    if(length(path)>1L) for(q in seq_len(length(path)-1L)) {
      j <- path[q]; l <- path[q+1L]; ii <- mover[j,l]
      stopifnot(!is.na(ii),a[ii]==j); a[ii] <- l
    }
    a[p] <- path[1]; used[end] <- used[end]+1L
  }
  stopifnot(identical(as.integer(tabulate(a,K)),as.integer(capacity)))
  a
}

capacity_kmeans <- function(coords,capacity,seed,nstart=10L,max_iter=100L) {
  coords <- as.matrix(coords); n <- nrow(coords); K <- length(capacity)
  stopifnot(sum(capacity)==n,all(capacity>0))
  # One common scale preserves Euclidean geometry; do not z-score axes separately.
  z <- sweep(coords,2,colMeans(coords),'-'); unit <- sqrt(mean(z^2)); z <- z/unit
  set.seed(seed); best <- NULL
  for(start in seq_len(nstart)) {
    centres <- z[sample.int(n,K),,drop=FALSE]; previous <- integer(n)
    converged <- FALSE
    for(it in seq_len(max_iter)) {
      cost <- vapply(seq_len(K),function(j)
        rowSums(sweep(z,2,centres[j,],'-')^2),numeric(n))
      a <- capacity_assignment(cost,capacity)
      centres <- t(vapply(seq_len(K),function(j)colMeans(z[a==j,,drop=FALSE]),numeric(2)))
      if(identical(a,previous)) {converged<-TRUE;break}; previous <- a
    }
    value <- sum((z-centres[a,,drop=FALSE])^2)
    if(is.null(best)||value<best$value) best <- list(cluster=a,value=value,
      iterations=it,start=start,converged=converged,seed=seed,capacity=capacity,
      centres=sweep(centres*unit,2,colMeans(coords),'+'))
  }
  if(!best$converged) stop('Capacity k-means did not converge; inspect clustering budget')
  best
}

make_real_split <- function(raw,cfg) {
  outer <- capacity_kmeans(raw$coords,c(450L,56L),cfg$outer_seed,cfg$cluster_nstart)
  train <- which(outer$cluster==1L); test <- which(outer$cluster==2L)
  inner <- capacity_kmeans(raw$coords[train,,drop=FALSE],rep(90L,5L),
                           cfg$inner_seed,cfg$cluster_nstart)
  folds <- lapply(seq_len(5L),function(f)
    list(train=which(inner$cluster!=f),val=which(inner$cluster==f)))
  list(train=train,test=test,folds=folds,outer=outer,inner=inner)
}


scale_train <- function(X) {
  p <- ncol(X); centers <- numeric(p); scales <- rep(1,p)
  if(p>1L) for(j in 2:p) {
    centers[j] <- median(X[,j]); sc <- mad(X[,j],center=centers[j],constant=1/0.6744897501960817)
    if(!is.finite(sc)||sc<1e-6) sc <- sd(X[,j])
    if(!is.finite(sc)||sc<1e-6) sc <- 1
    scales[j] <- sc
  }
  list(centers=centers,scales=scales)
}

scale_apply <- function(X,sc) {
  XX <- sweep(X,2,sc$centers,'-')
  sweep(XX,2,sc$scales,'/')
}

unscale_beta <- function(b,sc) {
  bout <- b/sc$scales
  bout[1] <- b[1]-sum(bout[-1]*sc$centers[-1])
  as.vector(bout)
}

scale_data <- function(data) {
  sc <- scale_train(data$X); data$X <- scale_apply(data$X,sc)
  data$scale <- sc; data
}

qmle_fit <- function(data,bound=.90) {
  X <- data$X; y<-data$y; s<-data$spatial; z<-w_times(s,y)
  q <- qr(X,tol=1e-9)
  by <- qr.coef(q,y); bz <- qr.coef(q,z)
  if(any(!is.finite(by)) || any(!is.finite(bz))) stop('QMLE design not full rank')
  ry <- y-as.vector(X%*%by); rz <- z-as.vector(X%*%bz)
  A<-sum(ry^2); B<-sum(ry*rz); C<-sum(rz^2)
  obj <- function(r) {
    RSS <- max(A-2*r*B+r^2*C,1e-14)
    .5*length(y)*log(RSS/length(y))-logdet_sar(s,r)
  }
  oo<-optimize(obj,interval=c(-bound,bound),tol=1e-7)
  rho<-oo$minimum; beta<-by-rho*bz
  residual<-y-rho*z-as.vector(X%*%beta)
  list(beta=as.vector(beta), rho=rho, resid=residual)
}

tukey_loss <- function(u, c) {
  ifelse(abs(u) <= c, c^2/6 * (1 - (1 - (u/c)^2)^3), c^2/6)
}

tukey_psi <- function(u, c) {
  result <- numeric(length(u))
  inside <- abs(u) <= c
  result[inside] <- u[inside] * (1 - (u[inside]/c)^2)^2
  result
}

kappa_tukey <- local({
  cache <- new.env(parent=emptyenv())
  function(c) {
    k<-format(c,digits=14)
    if(!exists(k,envir=cache,inherits=FALSE)) {
      val <- integrate(function(z) z*tukey_psi(z,c)*dnorm(z),
                       lower=-c,upper=c,rel.tol=1e-9)$value
      assign(k,val,envir=cache)
    }
    get(k,envir=cache)
  }
})

soft <- function(x,t) sign(x)*pmax(0,abs(x)-t)

prox_beta <- function(y_eff,X,beta0,sigma,c,lambda,w,cfg,Lx) {
  n<-length(y_eff); if(!is.finite(sigma)||sigma<1e-8) stop('bad sigma')

  L<-Lx/sigma^2
  step<-1/max(L,1e-8)
  obj <- function(b) {
    u<-as.vector(y_eff-X%*%b)/sigma
    mean(tukey_loss(u,c)) + lambda*sum(w[-1]*abs(b[-1]))
  }
  b<-as.vector(beta0); z<-b; t<-1; old<-obj(b)
  for(i in seq_len(cfg$max_beta)) {
    zz<-as.vector(y_eff-X%*%z)/sigma
    grad<- -as.vector(crossprod(X,tukey_psi(zz,c)))/(n*sigma)
    v<-z-step*grad; bn<-soft(v,step*lambda*w)
    bn[1]<-v[1]
    ob<-obj(bn)
    if(!is.finite(ob)||ob>old+1e-10) {
      # Momentum reset: monotone objective; gradient re-evaluated at b.
      z<-b; t<-1
      zz<-as.vector(y_eff-X%*%z)/sigma
      grad<- -as.vector(crossprod(X,tukey_psi(zz,c)))/(n*sigma)
      v<-z-step*grad; bn<-soft(v,step*lambda*w); bn[1]<-v[1]
      ob<-obj(bn)
      if(!is.finite(ob) || ob>old+1e-9) {
        # Retry smaller steps; never silently accept an ascent/nonfinite step.
        for(bt in seq_len(25L)) {
          step<-step/2; v<-z-step*grad; bn<-soft(v,step*lambda*w)
          bn[1]<-v[1]; ob<-obj(bn)
          if(is.finite(ob)&&ob<=old+1e-10) break
        }
        if(!is.finite(ob) || ob>old+1e-10) break
      }
    }
    delta<-max(abs(bn-b)); prev<-b; b<-bn
    if(!is.finite(ob)) stop('nonfinite beta objective')
    if(delta < cfg$beta_tol*(1+max(abs(b))) && abs(old-ob)<cfg$beta_tol*(1+abs(old))) {
      break
    }
    tn<-(1+sqrt(1+4*t^2))/2
    z<-b+((t-1)/tn)*(b-prev); t<-tn; old<-ob
  }
  b
}

fixed_lambda <- function(data, lambda, init, cfg, cc, Lx, start=NULL) {
  sigma <- max(mad(init$resid, constant=1/0.6744897501960817), 1e-5)
  n<-length(data$y); X<-data$X; y<-data$y; s<-data$spatial
  lag <- w_times(s, y)
  wt<-rep(1,ncol(X)); wt[1]<-0
  wt[-1] <- 1/(abs(init$beta[-1])+1/sqrt(n))
  if(is.null(start)) {b<-init$beta;rho<-init$rho} else {b<-start$beta;rho<-start$rho}
  kap <- kappa_tukey(cc)
  objective <- function(bb,rr) {
    u<-as.vector(y-rr*lag-X%*%bb)/sigma
    score<-mean(tukey_loss(u,cc))
    score - kap*logdet_sar(s,rr)/n + lambda*sum(wt[-1]*abs(bb[-1]))
  }
  rho_obj <- function(rr) {
    u<-as.vector(y-rr*lag-X%*%b)/sigma
    val<-mean(tukey_loss(u,cc))
    val - kap*logdet_sar(s,rr)/n
  }
  last<-objective(b,rho); converged<-FALSE
  for(t in seq_len(cfg$max_outer)) {
    oldb<-b;oldrho<-rho
    b <- prox_beta(y-rho*lag,X,b,sigma,cc,lambda,wt,cfg,Lx)
    opt<-optimize(rho_obj,c(-cfg$rho_bound,cfg$rho_bound),tol=1e-7)
    nr<-opt$minimum
    val<-objective(b,nr)
    # Guard against optimization raising joint criterion via approximation.
    if(!is.finite(val)||val>last+1e-7) {
      b<-oldb; rho<-oldrho; break
    }
    rho<-nr
    diff<-max(c(abs(rho-oldrho),abs(b-oldb)))
    last_diff<-abs(last-val)
    if(diff < cfg$tol*(1+max(abs(c(b,rho)))) &&
       last_diff < cfg$tol*(1+abs(last))) {converged<-TRUE;last<-val;break}
    last<-val
  }
  u<-as.vector(y-rho*lag-X%*%b)/sigma
  grad<- -as.vector(crossprod(X,tukey_psi(u,cc)))/(n*sigma)
  pen <- lambda*wt
  kk<-numeric(length(b)); kk[1]<-abs(grad[1])
  for(j in seq.int(2,length(b))) {
    kk[j]<-if(abs(b[j])>1e-9) abs(grad[j]+pen[j]*sign(b[j])) else max(0,abs(grad[j])-pen[j])
  }
  maxKKT<-max(kk)
  # rho gradient: d/d rho mean loss = -sum(lag*psi)/(n sigma),
  # with + kappa tr(W (I-rho W)^-1)/n for calibrated methods.
  kap_term <- kap*trace_sar(s,rho)/n
  rho_grad<- -sum(lag*tukey_psi(u,cc))/(n*sigma)+kap_term
  if(rho <= -cfg$rho_bound+1e-5) {
    maxKKT<-max(maxKKT,max(0,-rho_grad))
  } else if(rho >= cfg$rho_bound-1e-5) {
    maxKKT<-max(maxKKT,max(0,rho_grad))
  } else {
    maxKKT<-max(maxKKT,abs(rho_grad))
  }
  list(beta=as.vector(b), rho=rho, lambda=lambda, objective=last,
       converged=converged, kkt=maxKKT)
}

prepare_fit <- function(raw) {
  data <- scale_data(raw)
  n <- length(data$y)
  pilot <- qmle_fit(data)
  # grid stores eta, the mean-loss penalty. The paper's sum-loss lambda is n*eta.
  list(data=data, pilot=pilot, score_scale=max(mad(pilot$resid,
       constant=1/0.6744897501960817), 1e-5),
       grid=10^seq(1, -3, length.out=20L)*(n/200)^(-0.6),
       spectral=max(eigen(crossprod(data$X)/n, symmetric=TRUE, only.values=TRUE)$values))
}

eligible <- function(fit) {
  !inherits(fit, 'error') && isTRUE(fit$converged) && is.finite(fit$kkt) &&
    fit$kkt < 0.005 && all(is.finite(c(fit$beta, fit$rho, fit$objective)))
}

fit_tlasso <- function(raw, folds, cutoff) {
  full <- prepare_fit(raw)
  scores <- matrix(NA_real_, length(full$grid), length(folds))
  for (k in seq_along(folds)) {
    train <- prepare_fit(folds[[k]]$train)
    val <- folds[[k]]$val
    X <- scale_apply(val$X, train$data$scale)
    start <- NULL
    for (j in seq_along(train$grid)) {
      fit <- tryCatch(fixed_lambda(train$data, train$grid[j], train$pilot,
                      solver, cutoff, train$spectral, start), error=identity)
      if (!eligible(fit)) next
      start <- fit
      pred <- sar_solve(val$spatial, fit$rho, as.vector(X %*% fit$beta))
      scores[j,k] <- mean(tukey_loss((val$y-pred)/train$score_scale, cutoff))
    }
  }
  means <- rowMeans(scores)
  valid <- which(is.finite(means))
  if (!length(valid)) stop('No candidate is eligible in all five folds')
  # The first minimum in the descending grid selects the larger penalty in a tie.
  best <- valid[which.min(means[valid])]
  # Refit from the full-data QMLE pilot, with no warm start from the folds.
  fit <- fixed_lambda(full$data, full$grid[best], full$pilot, solver, cutoff, full$spectral)
  if (!eligible(fit)) stop('Selected penalty failed the full-sample refit')
  fit$beta <- unscale_beta(fit$beta, full$data$scale)
  fit
}

fit_boston <- function(raw, split, response) {
  tr <- raw_subset(raw, split$train)
  te <- raw_subset(raw, split$test)
  tr$y <- log(raw$raw[[response]][split$train])
  graph <- function(x) knn_spatial(x$coords, x$ids)
  full <- center_training(tr, graph(tr))
  folds <- lapply(split$folds, function(f) {
    a <- raw_subset(tr, f$train)
    v <- raw_subset(tr, f$val)
    centered <- center_training(a, graph(a))
    list(train=centered$data, val=apply_center(v, graph(v), centered$center))
  })
  fit <- fit_tlasso(full$data, folds, 4.685)
  predict_set <- function(data) full$center$y +
    sar_solve(data$spatial, fit$rho, as.vector(data$X %*% fit$beta))
  train_error <- tr$y - predict_set(full$data)
  test_error <- te$y - predict_set(apply_center(te, graph(te), full$center))
  selected <- abs(fit$beta[-1]) > 1e-5
  metrics <- data.frame(training_response=response, test_response='CMEDV',
    rho=fit$rho, lambda=fit$lambda, Num=sum(selected), TrainMSE=mean(train_error^2),
    TrainMedSE=median(train_error^2), TestMSE=mean(test_error^2), TestMedSE=median(test_error^2))
  slopes <- data.frame(training_response=response, variable=colnames(tr$X),
                       estimate=fit$beta[-1], selected=selected)
  list(metrics=metrics, coefficients=slopes)
}

run_empirical <- function(raw=load_boston_real()) {
  split <- make_real_split(raw, list(outer_seed=2026L, inner_seed=2026L, cluster_nstart=10L))
  fits <- lapply(c('CMEDV','MEDV'), function(y) fit_boston(raw, split, y))
  list(metrics=do.call(rbind, lapply(fits, '[[', 'metrics')),
       coefficients=do.call(rbind, lapply(fits, '[[', 'coefficients')))
}

if (sys.nframe() == 0L) {
  results <- run_empirical()
  write.csv(results$metrics, 'TLASSO_empirical_metrics.csv', row.names=FALSE)
  write.csv(results$coefficients, 'TLASSO_empirical_coefficients.csv', row.names=FALSE)
  print(results$metrics, row.names=FALSE)
}
