# TLASSO simulation study (base R). Run: Rscript TLASSO_simulation.R
# Baseline and sensitivity designs; 100 replications per configuration.
# For a short run: source this file, then run_simulation(build_design()[1, ], 1L).
# Scenario codes: S0 = clean, S1 = mixture errors, S5 = heavy tails, S6 = mixture plus bad leverage.
# p in the design includes the intercept; slopes in the summary exclude it.
solver <- list(max_outer=65L, max_beta=180L, tol=1e-5, beta_tol=1e-6, rho_bound=0.9)

make_B4 <- function(d=3L) {
  if(d==1L) {
    B <- matrix(c(0,1,0,0, 1,0,0,0, 0,0,0,1, 0,0,1,0),4,byrow=TRUE)
  } else if(d==2L) {
    B <- matrix(c(0,1,0,1, 1,0,1,0, 0,1,0,1, 1,0,1,0),4,byrow=TRUE)/2
  } else if(d==3L) {
    B <- (matrix(1,4,4)-diag(4))/3
  } else stop('d must be 1/2/3')
  stopifnot(max(abs(rowSums(B)-1))<1e-12,max(abs(B-t(B)))<1e-12)
  B
}

spatial_spec <- function(n,d=3L) {
  if(n %% 4L !=0L) stop('n must be divisible by four')
  B <- make_B4(as.integer(d))
  ev <- eigen(B, symmetric=TRUE)
  list(n=n, d=d, B=B, eig=ev$values, vec=ev$vectors,
       R=n/4L, density=d/(n-1))
}

block_matrix <- function(x) matrix(as.numeric(x), ncol=4, byrow=TRUE)

flatten_blocks <- function(x) as.vector(t(x))

w_times <- function(s,x) {
  if(is.null(dim(x))) return(flatten_blocks(block_matrix(x) %*% s$B))
  vapply(seq_len(ncol(x)),function(j) w_times(s,x[,j]), numeric(s$n))
}

logdet_sar <- function(s,rho) {
  q <- 1-rho*s$eig
  if(min(abs(q))<1e-9) return(-Inf)
  s$R*sum(log(abs(q)))
}

sar_solve <- function(s,rho,x) {
  stopifnot(is.finite(rho), max(abs(1-rho*s$eig))>0,
            min(abs(1-rho*s$eig))>1e-9)
  Inv <- s$vec %*% diag(1/(1-rho*s$eig),4) %*% t(s$vec)
  if(is.null(dim(x))) return(flatten_blocks(block_matrix(x) %*% t(Inv)))
  vapply(seq_len(ncol(x)),function(j) sar_solve(s,rho,x[,j]),numeric(s$n))
}

trace_sar <- function(s,rho) s$R * sum(s$eig/(1-rho*s$eig))

cv_blocks <- function(n,folds=5L,seed=1L) {
  stopifnot(n %% (4L*folds)==0L)
  set.seed(seed)
  indices<-sample(rep(seq_len(folds),length.out=n/4L))
  lapply(seq_len(folds),function(f) {
    blocks<-which(indices==f)
    val<-unlist(lapply(blocks,function(i) (4*i-3):(4*i)),use.names=FALSE)
    list(val=sort(val),train=setdiff(seq_len(n),val))
  })
}

subset_sar_blocks <- function(data,index) {
  if(length(index)%%4!=0) stop('split by complete 4-node blocks')
  # index MUST contain ordered, complete blocks; supplied by cv_blocks.
  if(any(tapply(index,ceiling(index/4),length)!=4)) stop('partial block')
  list(y=data$y[index],X=data$X[index,,drop=FALSE],
       spatial=spatial_spec(length(index),data$spatial$d),
       beta=data$beta,rho_true=data$rho_true)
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
  minimum <- min(means[valid])
  # The first minimum in the descending grid selects the larger penalty in a tie.
  best <- valid[which(means[valid] <= minimum + (1e-8 + 1e-6*abs(minimum)))[1L]]
  # Refit from the full-data QMLE pilot, with no warm start from the folds.
  fit <- fixed_lambda(full$data, full$grid[best], full$pilot, solver, cutoff, full$spectral)
  if (!eligible(fit)) stop('Selected penalty failed the full-sample refit')
  fit$beta <- unscale_beta(fit$beta, full$data$scale)
  fit
}

new_config <- function(group,n,p,rho=.5,r=0.2,c=4.685,d=3L,scenario='S0',pi=0.1,a=10) {
  # S0 is unpolluted; S5 has t3 tails but no extra contamination fraction/magnitude.
  if(scenario %in% c('S0','S5')) {pi <- 0; a <- 0}
  data.frame(group=group,n=as.integer(n),p=as.integer(p),rho=rho,r=r,c=c,
             d=as.integer(d),scenario=scenario,pi=pi,a=a)
}

build_design <- function() {
  rows <- list(); add <- function(q) rows[[length(rows)+1L]] <<- q
  for(n in c(200L,400L)) for(p in c(11L,101L))
    for(s in c('S0','S1','S5','S6')) add(new_config('G0',n,p,scenario=s))
  # 4 corners, since center (.10,10) is already in G0
  for(p in c(11L,101L)) for(pi in c(.05,.20)) for(a in c(5,15))
    add(new_config('G1',400L,p,.5,scenario='S1',pi=pi,a=a))
  for(p in c(11L,101L)) for(r in c(.5,.8))
    add(new_config('G2',400L,p,r=r,scenario='S1'))
  for(p in c(11L,101L)) for(c in c(3,6))
    add(new_config('G3',400L,p,c=c,scenario='S1'))
  for(p in c(11L,101L)) for(d in 1:2)
    add(new_config('G4',400L,p,d=d,scenario='S1'))
  ans <- do.call(rbind,rows)
  stopifnot(nrow(ans)==36L)
  key <- c('n','p','rho','r','c','d','scenario','pi','a')
  if(anyDuplicated(ans[key])) stop('duplicate configs: check design')
  # Retain archive identifiers for the four published baseline scenarios.
  ans$id <- sprintf('D%03d', c((1:20)[(1:20) %% 5 != 0], 21:40))
  ans[,c('id',setdiff(names(ans),'id'))]
}

make_X <- function(n,p,r) {
  k <- p-1L; Z <- matrix(rnorm(n*k),n,k)
  if(k>1L) for(j in 2:k) Z[,j] <- r*Z[,j-1L]+sqrt(1-r^2)*Z[,j]
  cbind('(Intercept)'=1,Z)
}

make_beta <- function(p) c(0,rep(1,5),rep(0,p-6L))

contam_rows <- function(n,pi) if(pi==0) integer() else sample.int(n, floor(pi*n))

stable_seed <- function(co,rep,cfgseed) {
  # S0/S5 metadata correctly state (pi,a)=(0,0), but we keep the original
  # baseline seed so their clean X/noise can be paired with S1 at (0.10,10).
  pi_seed<-if(co$scenario %in% c('S0','S5')) .10 else co$pi
  a_seed<-if(co$scenario %in% c('S0','S5')) 10 else co$a
  as.integer(cfgseed+rep*103L+co$n*100L+co$p*37L+
               round(co$rho*100)*17L+round(co$r*100)*13L+
               round(pi_seed*100)*181L+round(a_seed*10)*7L)
}



generate_sar <- function(co, n=co$n, test=FALSE) {
  spatial <- spatial_spec(n, co$d)
  beta <- make_beta(co$p)
  X <- make_X(n, co$p, co$r)
  eps <- rnorm(n)
  scenario <- if (test) 'S0' else co$scenario
  if (scenario %in% c('S1','S6')) {
    bad <- which(runif(n) < co$pi)
    eps[bad] <- rnorm(length(bad), co$a, 1)
  }
  if (scenario == 'S5') eps <- rt(n, 3)/sqrt(3)
  # In S6, the response uses the clean design; only the observed X is shifted.
  y <- sar_solve(spatial, co$rho, as.vector(X %*% beta) + eps)
  if (scenario == 'S6') {
    rows <- contam_rows(n, co$pi)
    cells <- cbind(rows, sample.int(5L, length(rows), replace=TRUE) + 1L)
    X[cells] <- X[cells] + rnorm(length(rows), co$a, 1)
  }
  list(y=y, X=X, spatial=spatial, beta=beta, rho_true=co$rho)
}

simulate_once <- function(co, replication) {
  seed <- stable_seed(co, replication, 20261026L)
  set.seed(seed)
  train <- generate_sar(co)
  set.seed(seed + 1000003L)
  test <- generate_sar(co, n=200L, test=TRUE)
  started <- proc.time()[['elapsed']]
  folds <- lapply(cv_blocks(co$n, seed=seed+17L), function(f)
    list(train=subset_sar_blocks(train, f$train), val=subset_sar_blocks(train, f$val)))
  fit <- tryCatch(fit_tlasso(train, folds, co$c), error=identity)
  result <- data.frame(replication, seed, success=!inherits(fit, 'error'),
                       seconds=proc.time()[['elapsed']]-started, error='',
                       lambda=NA_real_, rho=NA_real_, FP=NA_integer_, FN=NA_integer_,
                       Num=NA_integer_, TestMSE=NA_real_, TestMedSE=NA_real_)
  if (!result$success) {
    result$error <- conditionMessage(fit)
    return(result)
  }
  chosen <- abs(fit$beta[-1]) > 1e-5
  truth <- train$beta[-1] != 0
  err <- test$y - sar_solve(test$spatial, fit$rho, as.vector(test$X %*% fit$beta))
  result[1, c('lambda','rho','FP','FN','Num','TestMSE','TestMedSE')] <-
    list(fit$lambda, fit$rho, sum(chosen & !truth), sum(!chosen & truth),
         sum(chosen), mean(err^2), median(err^2))
  result
}

summarize_design <- function(x, co) {
  x <- x[x$success, ]
  n <- nrow(x)
  ratio <- function(a, b) {
    if (!n) return(c(NA_real_, NA_real_))
    if (!sum(b)) return(c(0, NA_real_))
    value <- sum(a)/sum(b)
    c(value, sd(a - value*b)/(sqrt(n)*mean(b)))
  }
  average <- function(v) if (n) c(mean(v), sd(v)/sqrt(n)) else c(NA_real_, NA_real_)
  measures <- c(ratio(x$FP,x$Num), ratio(x$FN,rep(5L,n)),
                average(x$TestMSE), average(x$TestMedSE))
  names(measures) <- c('FSR','FSR_MCSE','NSR','NSR_MCSE','TestMSE','TestMSE_MCSE',
                       'TestMedSE','TestMedSE_MCSE')
  data.frame(co, slopes=co$p-1L, successful=n, as.list(measures),
             rho_bias=if(n) mean(x$rho-co$rho) else NA_real_,
             rho_RMSE=if(n) sqrt(mean((x$rho-co$rho)^2)) else NA_real_,
             rho_SD=sd(x$rho), rho_median=median(x$rho))
}

# Pool successful baseline timings, resampling the same replicate across scenarios.
summarize_timing <- function(details, design, reps) {
  baseline <- merge(details, design[design$group == 'G0', c('id','n','p','scenario')], by='id')
  if (!nrow(baseline)) return(data.frame())
  set.seed(77301L)
  draws <- matrix(sample.int(reps, reps*5000L, replace=TRUE), nrow=reps)
  groups <- split(baseline, interaction(baseline$n, baseline$p, drop=TRUE))
  do.call(rbind, lapply(groups, function(x) {
    x <- x[order(x$replication, x$scenario), ]
    durations <- matrix(ifelse(x$success, x$seconds, NA_real_), ncol=reps)
    boot <- apply(draws, 2, function(index) median(durations[, index], na.rm=TRUE))
    data.frame(n=x$n[1], slopes=x$p[1]-1L, seconds=median(durations, na.rm=TRUE),
               MCSE=sd(boot, na.rm=TRUE))
  }))
}

run_simulation <- function(design=build_design(), reps=100L) {
  records <- summaries <- vector('list', nrow(design))
  for (i in seq_len(nrow(design))) {
    co <- design[i, ]
    message(co$id, ' (', i, '/', nrow(design), ')')
    rows <- do.call(rbind, lapply(seq_len(reps), function(j) simulate_once(co, j)))
    records[[i]] <- data.frame(id=co$id, rows)
    summaries[[i]] <- summarize_design(rows, co)
  }
  details <- do.call(rbind, records)
  list(replicates=details, summary=do.call(rbind, summaries),
       timing=summarize_timing(details, design, reps))
}

if (sys.nframe() == 0L) {
  results <- run_simulation()
  write.csv(results$replicates, 'TLASSO_simulation_replicates.csv', row.names=FALSE)
  write.csv(results$summary, 'TLASSO_simulation_summary.csv', row.names=FALSE)
  write.csv(results$timing, 'TLASSO_simulation_timing.csv', row.names=FALSE)
}
