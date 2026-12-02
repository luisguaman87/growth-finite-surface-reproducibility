# Growth on a Finite Surface — reproducible numerical illustrations
# Guamán-Lazo, Luis | Universidad Técnica de Manabí
# Base R only. From repository root: source('code/Reproducible_model_code.R')
# Outputs are written in ./finite_surface_outputs/
# Outputs are written in ./finite_surface_outputs/
# NOTE: the equilibrium and viability theorems concern the REDUCED
# constant-saving system, NOT an optimal solution to the planner problem.

# Locate the repository root without changing the user's working directory.
resolve_project_root <- function() {
  args <- commandArgs(trailingOnly=FALSE)
  direct <- grep("^--file=", args, value=TRUE)
  if (length(direct)) {
    script <- sub("^--file=", "", direct[1])
    if (grepl("Reproducible_model_code\\.R$", script))
      return(normalizePath(file.path(dirname(script), ".."), mustWork=TRUE))
  }
  frames <- sys.frames()
  source_files <- vapply(frames, function(fr) {
    if (exists("ofile", envir=fr, inherits=FALSE))
      as.character(get("ofile", envir=fr, inherits=FALSE))[1]
    else NA_character_
  }, character(1))
  source_files <- source_files[!is.na(source_files)]
  matching <- grep("Reproducible_model_code\\.R$", source_files, value=TRUE)
  if (length(matching))
    return(normalizePath(file.path(dirname(tail(matching,1)), ".."), mustWork=TRUE))
  # Fallback: when the script contents are pasted into the R console.
  normalizePath(getwd(), mustWork=TRUE)
}
set.seed(20260928)
project_root <- resolve_project_root()
outdir <- file.path(project_root, "finite_surface_outputs")
dir.create(outdir, showWarnings=FALSE, recursive=TRUE)
cat('Project root:', normalizePath(project_root,winslash='/'), '\n')
cat('Figures and CSV output:', normalizePath(outdir,winslash='/'), '\n')
p <- list(Tbar=1, fbar=.18, AF=.65, xi=.50, hbar=.12, AH=.80,
          A=.90, alpha=.35, beta=.25, gamma=.20, s=.22, delta=.05,
          rhoN=.08, Nbar=1, chi=.015, zeta=.005, Ncrit=.20,
          LN_min=.12)
# Explicit parameter alias: prevents undefined defaults in helper functions.
PARAMS <- p
stopifnot(p$Tbar>0,p$fbar>0,p$AF>0,p$xi>0,p$hbar>0,p$AH>0,
          p$A>0,p$alpha>0,p$alpha<1,p$beta>0,p$gamma>=0,
          p$s>0,p$s<1,p$delta>0,p$rhoN>0,p$Nbar>0,
          p$chi>0,p$zeta>0,p$Ncrit>0,p$Ncrit<p$Nbar,
          p$LN_min>=0,p$LN_min<p$Tbar)

land <- function(P,N,LN,p=PARAMS) {
  if(any(!is.finite(c(P,N,LN))) || P<=0 || N<=0 || LN<p$LN_min || LN>p$Tbar)
    stop('Invalid population, ecological stock or conservation allocation')
  LA <- p$fbar*P/(p$AF*N^p$xi)
  LH <- p$hbar*P/p$AH
  LY <- p$Tbar-LA-LH-LN
  c(LA=LA,LH=LH,LY=LY,LN=LN)
}
D <- function(P,N,LN,p=PARAMS) unname(land(P,N,LN,p)['LY'])
Y <- function(K,P,N,LN,p=PARAMS) {
  if(!is.finite(K) || K<=0 || D(P,N,LN,p)<=0) return(NA_real_)
  p$A*K^p$alpha*D(P,N,LN,p)^p$beta*N^p$gamma
}
dD_dP <- function(P,N,p=PARAMS) -p$fbar/(p$AF*N^p$xi)-p$hbar/p$AH
dD_dN <- function(P,N,p=PARAMS) p$xi*p$fbar*P/(p$AF*N^(p$xi+1))
d2D_dN2 <- function(P,N,p=PARAMS) -p$xi*(p$xi+1)*p$fbar*P/(p$AF*N^(p$xi+2))
d2D_dPdN <- function(P,N,p=PARAMS) p$xi*p$fbar/(p$AF*N^(p$xi+1))
dY_dK <- function(K,P,N,LN,p=PARAMS) p$alpha*Y(K,P,N,LN,p)/K
# IMPORTANT: planner partial holds LY fixed; reduced derivative includes D'(N).
dY_dN_partial <- function(K,P,N,LN,p=PARAMS) p$gamma*Y(K,P,N,LN,p)/N
dY_dN_total <- function(K,P,N,LN,p=PARAMS) {
  y <- Y(K,P,N,LN,p)
  y*(p$gamma/N+p$beta*dD_dN(P,N,p)/D(P,N,LN,p))
}
Pmax <- function(N,LN=p$LN_min,p=PARAMS) (p$Tbar-LN)/(p$fbar/(p$AF*N^p$xi)+p$hbar/p$AH)
N_feasibility <- function(P,LN,p=PARAMS) {
  B <- p$Tbar-p$hbar*P/p$AH-LN
  if(B<=0) return(NA_real_)
  (p$fbar*P/(p$AF*B))^(1/p$xi)
}
cdiff <- function(fun,x,h=1e-5) (fun(x+h)-fun(x-h))/(2*h)
P0 <- .75; N0 <- .80; K0 <- 1.50; LN0 <- .22
stopifnot(LN0>=p$LN_min,D(P0,N0,LN0,p)>0)
checks <- data.frame(
  derivative=c('D_P','D_N','D_NN','D_PN','D_LN','Y_K','Y_N_total','Y_N_partial'),
  analytical=c(dD_dP(P0,N0,p),dD_dN(P0,N0,p),d2D_dN2(P0,N0,p),
               d2D_dPdN(P0,N0,p),-1,dY_dK(K0,P0,N0,LN0,p),
               dY_dN_total(K0,P0,N0,LN0,p),dY_dN_partial(K0,P0,N0,LN0,p)),
  numerical=c(cdiff(function(x) D(x,N0,LN0,p),P0),
              cdiff(function(x) D(P0,x,LN0,p),N0),
              cdiff(function(x) dD_dN(P0,x,p),N0),
              cdiff(function(x) dD_dP(P0,x,p),N0),
              cdiff(function(x) D(P0,N0,x,p),LN0),
              cdiff(function(x) Y(x,P0,N0,LN0,p),K0),
              cdiff(function(x) Y(K0,P0,x,LN0,p),N0),
              cdiff(function(x) p$A*K0^p$alpha*D(P0,N0,LN0,p)^p$beta*x^p$gamma,N0)))
checks$absolute_error <- abs(checks$analytical-checks$numerical)
write.csv(checks,file.path(outdir,'derivative_checks.csv'),row.names=FALSE)
stopifnot(all(is.finite(checks$absolute_error)),max(checks$absolute_error)<1e-5)

# Proposition 3: analytic Nf, strict boundary condition and unique root.
solve_reduced <- function(P,LN,p=PARAMS) {
  # Proposition 3 (corrected): the ecological floor is part of the theorem domain.
  nf <- N_feasibility(P,LN,p)
  if(!is.finite(nf) || nf>=p$Nbar)
    return(list(status='Empty territorial feasible interval',Nf=nf))
  nlow <- max(nf,p$Ncrit)
  if(nlow>=p$Nbar)
    return(list(status='Empty ecologically admissible interval',Nf=nf,Nlow=nlow))
  Knull <- function(N) {
    d <- D(P,N,LN,p)
    if(!is.finite(d) || d<0) return(NA_real_)
    ((p$s*p$A/p$delta)*d^p$beta*N^p$gamma)^(1/(1-p$alpha))
  }
  G <- function(N) {
    d <- D(P,N,LN,p)
    if(!is.finite(d) || d<0) return(NA_real_)
    # At the territorial limit d=0, use the continuous extension Y=0.
    yy <- if(d==0) 0 else p$A*Knull(N)^p$alpha*d^p$beta*N^p$gamma
    p$rhoN*LN*(1-N/p$Nbar)-p$chi*yy-p$zeta*p$fbar*P
  }
  margin <- if(nlow<=nf) p$rhoN*LN*(1-nf/p$Nbar)-p$zeta*p$fbar*P else G(nlow)
  if(!is.finite(margin) || margin<=0)
    return(list(status='No interior equilibrium above the ecological threshold',Nf=nf,Nlow=nlow,margin=margin))
  # If nlow=nf (D=0), start slightly inside the open feasible interval.
  lo <- nlow
  if(nlow<=nf) {
    eps <- (p$Nbar-nf)*1e-10
    for(k in 1:14) {
      lo <- nf+eps
      if(is.finite(G(lo)) && G(lo)>0 && D(P,lo,LN,p)>0) break
      eps <- eps/10
    }
    if(!is.finite(G(lo)) || G(lo)<=0 || D(P,lo,LN,p)<=0)
      return(list(status='Numerically unresolved near territorial boundary',Nf=nf,Nlow=nlow,margin=margin))
  }
  hi <- p$Nbar
  if(!(G(hi)<0)) return(list(status='No upper sign change',Nf=nf,Nlow=nlow,margin=margin))
  ns <- uniroot(G,c(lo,hi),tol=1e-12)$root
  ks <- Knull(ns); ys <- p$A*ks^p$alpha*D(P,ns,LN,p)^p$beta*ns^p$gamma
  YK <- dY_dK(ks,P,ns,LN,p); YN <- dY_dN_total(ks,P,ns,LN,p)
  J <- matrix(c(p$s*YK-p$delta,-p$chi*YK,p$s*YN,
                -p$rhoN*LN/p$Nbar-p$chi*YN),2,2,
              dimnames=list(c('Kdot','Ndot'),c('K','N')))
  tr <- sum(diag(J)); determinant <- det(J); eigenvalues <- eigen(J)$values
  tr_theory <- -(1-p$alpha)*p$delta-p$rhoN*LN/p$Nbar-p$chi*YN
  det_theory <- (1-p$alpha)*p$delta*p$rhoN*LN/p$Nbar+p$chi*p$delta*YN
  residualK <- p$s*ys-p$delta*ks; residualN <- G(ns)
  stopifnot(ns>nlow,ns<p$Nbar,D(P,ns,LN,p)>0,
            tr<0,determinant>0,all(Re(eigenvalues)<0),
            abs(tr-tr_theory)<1e-8,abs(determinant-det_theory)<1e-8,
            abs(residualK)<1e-7,abs(residualN)<1e-7)
  list(status='Unique ecologically admissible interior root',Nf=nf,Nlow=nlow,
       margin=margin,Nstar=ns,Kstar=ks,Ystar=ys,J=J,
       trace=tr,determinant=determinant,eigenvalues=eigenvalues,
       trace_theory=tr_theory,determinant_theory=det_theory,
       residualK=residualK,residualN=residualN,Knull=Knull,G=G)
}
sol <- solve_reduced(P0,LN0,p)
if(is.null(sol$Nstar)) stop(sol$status)
write.csv(data.frame(Nf=sol$Nf,Nstar=sol$Nstar,Kstar=sol$Kstar,
                     Ystar=sol$Ystar,trace=sol$trace,determinant=sol$determinant,
                     admissible=sol$Nstar>p$Ncrit),
          file.path(outdir,'equilibrium_v6.csv'),row.names=FALSE)
write.csv(sol$J,file.path(outdir,'jacobian_v6.csv'))
write.csv(data.frame(scenario='baseline',Nf=sol$Nf,Nlow=sol$Nlow,
       Nstar=sol$Nstar,Kstar=sol$Kstar,Ystar=sol$Ystar,
       ecological_margin=sol$Nstar-p$Ncrit,lower_G_margin=sol$margin,
       K_residual=sol$residualK,N_residual=sol$residualN,
       jacobian_trace=sol$trace,trace_formula=sol$trace_theory,
       jacobian_determinant=sol$determinant,det_formula=sol$determinant_theory,
       max_real_eigenvalue=max(Re(sol$eigenvalues))),
       file.path(outdir,'review_equilibrium_audit.csv'),row.names=FALSE)
# Distinguish instantaneous land-output envelope from ecological nondepletion.
# A positive land residual and N>Ncrit DO NOT imply Ndot>=0.
Ndot_for <- function(K,N,P,LN,p=PARAMS) {
   p$rhoN*LN*(1-N/p$Nbar)-p$chi*Y(K,P,N,LN,p)-p$zeta*p$fbar*P
}
land_floor <- p$LN_min
viability_spot <- data.frame(K=c(K0,K0),N=c(N0,N0),P=c(P0,P0),
     LN=c(land_floor,LN0))
viability_spot$LY <- mapply(function(K,N,P,LN) D(P,N,LN,p),
     viability_spot$K,viability_spot$N,viability_spot$P,viability_spot$LN)
viability_spot$Y <- mapply(function(K,N,P,LN) Y(K,P,N,LN,p),
     viability_spot$K,viability_spot$N,viability_spot$P,viability_spot$LN)
viability_spot$Ndot <- mapply(function(K,N,P,LN) Ndot_for(K,N,P,LN,p),
     viability_spot$K,viability_spot$N,viability_spot$P,viability_spot$LN)
viability_spot$instantaneous_nondepletion <- viability_spot$Ndot>=0
write.csv(viability_spot,file.path(outdir,'review_instantaneous_ecological_test.csv'),row.names=FALSE)


# RK4 with no artificial floor or clipping: stop at first detected infeasible step (grid approximation).
rhs <- function(z,LN,P,p=PARAMS) {
  K <- z[1]; N <- z[2]
  if(!is.finite(K) || !is.finite(N) || K<=0 || N<=0 || N>p$Nbar ||
     D(P,N,LN,p)<=0) return(c(NA_real_,NA_real_))
  yy <- Y(K,P,N,LN,p)
  c(p$s*yy-p$delta*K,
    p$rhoN*LN*(1-N/p$Nbar)-p$chi*yy-p$zeta*p$fbar*P)
}
simulate_path <- function(LN,T=150,dt=.05,P=P0,p=PARAMS,Kinit=1,Ninit=.85) {
  tt <- seq(0,T,by=dt); zz <- matrix(NA_real_,length(tt),2)
  zz[1,] <- c(Kinit,Ninit); status <- 'completed'; last <- length(tt)
  for(i in 2:length(tt)) {
    z <- zz[i-1,]; a <- rhs(z,LN,P,p)
    b <- rhs(z+dt*a/2,LN,P,p)
    c <- rhs(z+dt*b/2,LN,P,p)
    d <- rhs(z+dt*c,LN,P,p)
    zn <- z+dt*(a+2*b+2*c+d)/6
    if(any(!is.finite(c(a,b,c,d,zn))) || zn[1]<=0 || zn[2]<=0 ||
       zn[2]>p$Nbar || D(P,zn[2],LN,p)<=0 || zn[2]<p$Ncrit) {
      status <- 'stopped: infeasible or ecological floor reached'
      last <- i-1; break
    }
    zz[i,] <- zn
  }
  zz <- zz[seq_len(last),,drop=FALSE]
  zN <- zz[,2]
  yy <- vapply(seq_len(last),function(i) Y(zz[i,1],P,zN[i],LN,p),numeric(1))
  LL <- t(vapply(zN,function(n) land(P,n,LN,p),numeric(4)))
  df <- data.frame(time=tt[seq_len(last)],K=zz[,1],N=zN,Y=yy,
                   LA=LL[,1],LH=LL[,2],LY=LL[,3],LN=LL[,4],
                   scenario_LN=LN)
  stopifnot(max(abs(rowSums(LL)-p$Tbar))<1e-10,all(df$LY>0))
  attr(df,'status') <- status
  df
}
# Numerical finite-difference Jacobian versus analytical Jacobian (interior point only).
fd_h <- 1e-5
state0 <- c(sol$Kstar,sol$Nstar)
J_fd <- sapply(1:2,function(j) {
  zplus <- state0; zminus <- state0
  zplus[j] <- zplus[j]+fd_h; zminus[j] <- zminus[j]-fd_h
  (rhs(zplus,LN0,P0,p)-rhs(zminus,LN0,P0,p))/(2*fd_h)
})
dimnames(J_fd) <- dimnames(sol$J)
stopifnot(max(abs(J_fd-sol$J))<1e-5)
write.csv(data.frame(row=rep(rownames(sol$J),2),column=rep(colnames(sol$J),each=2),
                    analytic=as.vector(sol$J),numeric=as.vector(J_fd),
                    abs_error=as.vector(abs(sol$J-J_fd))),
          file.path(outdir,'review_jacobian_fd.csv'),row.names=FALSE)

scenarios <- c(.15,.22,.30)
paths <- lapply(scenarios, function(LN) simulate_path(LN=LN, P=P0, p=PARAMS))
allpaths <- do.call(rbind,paths)
write.csv(allpaths,file.path(outdir,'transition_paths.csv'),row.names=FALSE)
write.csv(data.frame(LN=scenarios,status=vapply(paths,function(x) attr(x,'status'),''),
                     last_time=vapply(paths,function(x) tail(x$time,1),0.0)),
          file.path(outdir,'transition_status.csv'),row.names=FALSE)

# Figures: 600 dpi PNG and vector PDF only, from the SAME plotting function.
colors <- c('#284B63','#4C956C','#E4A44B','#B56B45')
export_plot <- function(stem,draw,width=7.5,height=5.2) {
  for(fmt in c('png','pdf')) {
    fn <- file.path(outdir,paste0(stem,'.',fmt))
    if(fmt=='png') png(fn,width=width,height=height,units='in',res=600)
    if(fmt=='pdf') pdf(fn,width=width,height=height,onefile=FALSE)
    draw(); dev.off()
  }
}
# Publication graphics: compact axis/legend sizes, consistent with manuscript order.
figure_phase <- function() {
  nv <- seq(sol$Nf+.002,p$Nbar-.002,length.out=600)
  kn <- vapply(nv,sol$Knull,numeric(1))
  nn <- vapply(nv,function(n) {
    regen <- p$rhoN*LN0*(1-n/p$Nbar)-p$zeta*p$fbar*P0
    if(regen<=0) return(NA_real_)
    (regen/(p$chi*p$A*D(P0,n,LN0,p)^p$beta*n^p$gamma))^(1/p$alpha)
  },numeric(1))
  par(mar=c(4.6,4.9,1.2,1.2),las=1,bty='l')
  plot(nv,kn,type='l',lwd=2.1,col=colors[1],ylim=c(0,max(8,1.4*sol$Kstar)),
       xlab=expression('Functional natural capital, '*italic(N)*' (normalized)'),
       ylab=expression('Produced capital, '*italic(K)*' (normalized)'),cex.lab=1.00,cex.axis=.90)
  lines(nv,nn,lwd=2.1,lty=2,col=colors[2]); points(sol$Nstar,sol$Kstar,pch=19,col=colors[3],cex=1.2)
  text(sol$Nstar,sol$Kstar,labels=expression(group('(',list(N^'*',K^'*'),')')),
       pos=4,offset=.8,cex=.94)
  abline(v=p$Ncrit,lty=3,lwd=1.2,col='grey50')
  legend('topright',bty='n',lwd=c(2.1,2.1,NA,1.2),lty=c(1,2,NA,3),
         pch=c(NA,NA,19,NA),col=c(colors[1:3],'grey50'),
         legend=as.expression(list(bquote(dot(K)==0),bquote(dot(N)==0),
                                   'Steady-state equilibrium',bquote(N[crit]))),cex=.88)
}
figure_land <- function() {
  Pgrid <- seq(.45,1.30,length.out=250)
  MM <- t(vapply(Pgrid,function(P) land(P,N0,LN0,p),numeric(4)))
  stopifnot(all(MM[,'LY']>0)); MM <- MM/p$Tbar
  cum <- t(apply(MM,1,cumsum))
  par(mar=c(7.3,4.7,1.2,1.2),las=1,bty='l')
  plot(Pgrid,Pgrid*0,type='n',ylim=c(0,1),xlab='',
       ylab='Share of total land',cex.lab=1.00,cex.axis=.90)
  for(j in seq_len(4)) {
    low <- if(j==1) rep(0,length(Pgrid)) else cum[,j-1]
    polygon(c(Pgrid,rev(Pgrid)),c(low,rev(cum[,j])),col=colors[j],border=NA)
  }
  mtext(expression('Population, '*italic(P)*' (normalized)'),side=1,line=2.6,cex=1.00)
  legend('bottom',inset=c(0,-.45),xpd=NA,ncol=2,bty='n',
         legend=expression('Agriculture ('*L[A]*')','Housing ('*L[H]*')',
                           'Market production ('*L[Y]*')','Natural land ('*L[N]*')'),
         fill=colors,cex=.88,x.intersp=.8,y.intersp=1.12)
}
figure_paths <- function(field='Y') {
  par(mar=c(4.5,4.8,1.2,1.2),las=1,bty='l')
  yr <- range(unlist(lapply(paths,function(z) z[[field]])),finite=TRUE)
  yl <- switch(field,Y=expression('Market output, '*italic(Y)*' (normalized)'),
               N=expression('Functional natural capital, '*italic(N)*' (normalized)'),
               LY=expression('Market land, '*L[Y]*' (normalized)'),field)
  xlim_all <- range(unlist(lapply(paths,function(z) z$time)),finite=TRUE)
  plot(paths[[1]]$time,paths[[1]][[field]],type='l',lwd=2,col=colors[1],
       xlim=xlim_all,ylim=yr,xlab='Time (model units)',ylab=yl,cex.lab=1.00,cex.axis=.90)
  for(i in 2:length(paths)) lines(paths[[i]]$time,paths[[i]][[field]],
                                  lwd=2,col=colors[i],lty=i)
  legend('topright',bty='n',lwd=2,lty=seq_along(paths),col=colors[seq_along(paths)],
         legend=as.expression(lapply(scenarios,function(z) bquote(L[N]==.(z)))),cex=.88)
}
figure_release <- function() {
  nv <- seq(max(p$Ncrit,.22),p$Nbar,length.out=250)
  ag <- vapply(nv,function(n) unname(land(P0,n,LN0,p)['LA']),numeric(1))/p$Tbar
  pr <- vapply(nv,function(n) D(P0,n,LN0,p),numeric(1))/p$Tbar
  par(mar=c(4.5,4.8,1.2,1.2),las=1,bty='l')
  plot(nv,ag,type='l',lwd=2,col=colors[1],ylim=range(c(ag,pr)),
       xlab=expression('Functional natural capital, '*italic(N)*' (normalized)'),
       ylab='Share of total land',cex.lab=1.00,cex.axis=.90)
  lines(nv,pr,lwd=2,col=colors[2],lty=2)
  legend('right',bty='n',lwd=2,lty=c(1,2),col=colors[1:2],
         legend=expression('Minimum agricultural land ('*L[A]^min*')',
                           'Residual market land ('*L[Y]*')'),
         cex=.88,x.intersp=.8,y.intersp=1.12)
}
# Main Figure 2: all three state/land responses on the SAME full time axis.
# A crossed terminal point means that the admissible-domain check stopped the path.
figure_joint_transition <- function(){
  op <- par(no.readonly=TRUE);on.exit(par(op),add=TRUE)
  par(mfrow=c(3,1),oma=c(3.0,.2,.2,.2),las=1,bty='l')
  xx <- range(unlist(lapply(paths,function(z) z$time)),finite=TRUE)
  keys <- c('Y','N','LY')
  panel_names <- c('A   Market output','B   Functional natural capital','C   Residual market land')
  labs <- expression('Market output ('*italic(Y)*')',
                     'Natural capital ('*italic(N)*')',
                     'Market land ('*L[Y]*')')
  for(j in seq_along(keys)){
    par(mar=if(j==3)c(4.1,5.1,2.1,1.3) else c(1.25,5.1,2.1,1.3),
        mgp=c(2.85,.75,0))
    key <- keys[j]
    vv <- unlist(lapply(paths,function(z) z[[key]]))
    yr <- range(vv,finite=TRUE)
    pad <- max(diff(yr)*.06,.005)
    plot(NA,xlim=xx,ylim=yr+c(-pad,pad),xaxs='i',yaxs='i',xaxt=if(j==3)'s' else 'n',
         xlab=if(j==3)'Time (normalized model units)' else '',ylab=labs[j])
    abline(h=pretty(yr,n=6),col=adjustcolor('grey75',alpha.f=.26))
    if(j==2) abline(h=p$Ncrit,col='#B34545',lty=3,lwd=1.45)
    for(i in seq_along(paths)){
      z <- paths[[i]]
      lines(z$time,z[[key]],col=colors[i],lwd=2.3,lty=i)
      if(!identical(attr(z,'status'),'completed'))
        points(tail(z$time,1),tail(z[[key]],1),pch=4,cex=.85,lwd=1.7,col=colors[i])
    }
    mtext(panel_names[j],side=3,line=.45,adj=0,font=2,cex=.99)
    if(j==1) legend('topright',legend=as.expression(lapply(scenarios,function(z)bquote(L[N]==.(z)))),
                    col=colors[seq_along(paths)],lty=seq_along(paths),lwd=2.3,
                    bty='n',cex=.84)
  }
  mtext('Cross = last feasible point; truncated trajectories are not extended beyond the ecological/territorial domain.',
        side=1,outer=TRUE,line=1.75,cex=.71)
}
# Journal numbering: main Figs 1--5; Appendix uses Supplementary Figs S1--S5.
export_plot('Figure_1_phase_diagram',figure_phase)
export_plot('Supplementary_Figure_S1_land_displacement',figure_land)
export_plot('Figure_2_joint_transitions',figure_joint_transition,width=8.7,height=9.0)
export_plot('Supplementary_Figure_S2_land_release',figure_release)
# Supplementary diagnostics, not numbered as main-text figures.
export_plot('Supplement_Natural_capital_paths',function() figure_paths('N'))
export_plot('Supplement_Productive_land_paths',function() figure_paths('LY'))

# Sensitivity: distinguish theoretical existence, ecological admissibility and failure.
grid <- expand.grid(LN=c(.15,.20,.25,.30),rhoN=c(.05,.08,.11),
                    chi=c(.010,.015,.020),xi=c(.25,.50,.75))
sensitivity <- do.call(rbind,lapply(seq_len(nrow(grid)),function(i) {
  pp <- p; pp$rhoN <- grid$rhoN[i]; pp$chi <- grid$chi[i]; pp$xi <- grid$xi[i]
  ss <- solve_reduced(P0,grid$LN[i],pp)
  data.frame(grid[i,],status=ss$status,Nf=ss$Nf,
             Nstar=if(is.null(ss$Nstar)) NA_real_ else ss$Nstar,
             Kstar=if(is.null(ss$Kstar)) NA_real_ else ss$Kstar)
}))
write.csv(sensitivity,file.path(outdir,'sensitivity.csv'),row.names=FALSE)
cat('Baseline mathematical checks passed. Output directory:',normalizePath(outdir),'\n')
cat(sprintf('Nf=%.6f; N*=%.6f; K*=%.6f; Y*=%.6f; ecological admissible=%s\n',
            sol$Nf,sol$Nstar,sol$Kstar,sol$Ystar,sol$Nstar>p$Ncrit))

# A second solver reports algebraic roots even when ecological threshold is violated.
# It is diagnostic only: an algebraic solution below Ncrit is NOT admissible.
solve_algebraic <- function(P,LN,pp) {
  nf <- N_feasibility(P,LN,pp)
  if(!is.finite(nf) || nf>=pp$Nbar) return(c(Nf=nf,Nstar=NA_real_,Kstar=NA_real_,Ystar=NA_real_))
  kfun <- function(N) ((pp$s*pp$A/pp$delta)*D(P,N,LN,pp)^pp$beta*N^pp$gamma)^(1/(1-pp$alpha))
  gfun <- function(N) pp$rhoN*LN*(1-N/pp$Nbar)-pp$chi*Y(kfun(N),P,N,LN,pp)-pp$zeta*pp$fbar*P
  lo <- nf+1e-8*(pp$Nbar-nf)
  if(!(is.finite(gfun(lo)) && gfun(lo)>0 && gfun(pp$Nbar)<0))
    return(c(Nf=nf,Nstar=NA_real_,Kstar=NA_real_,Ystar=NA_real_))
  ns <- uniroot(gfun,c(lo,pp$Nbar),tol=1e-12)$root
  kk <- kfun(ns)
  c(Nf=nf,Nstar=ns,Kstar=kk,Ystar=Y(kk,P,ns,LN,pp))
}
algebraic_cases <- expand.grid(LN=c(.15,.22,.30),model=c('A','B'),stringsAsFactors=FALSE)
algebraic_cases <- algebraic_cases[!(algebraic_cases$LN==.15 & algebraic_cases$model=='B'),]
algebraic_rows <- lapply(seq_len(nrow(algebraic_cases)),function(i) {
  pp <- p
  if(algebraic_cases$model[i]=='B') pp$gamma <- 0
  root <- solve_algebraic(P0,algebraic_cases$LN[i],pp)
  data.frame(model=algebraic_cases$model[i],LN=algebraic_cases$LN[i],
      gamma=pp$gamma,Nf=root['Nf'],Nstar=root['Nstar'],Kstar=root['Kstar'],Ystar=root['Ystar'],
      ecologically_admissible=is.finite(root['Nstar']) && root['Nstar']>pp$Ncrit)
})
write.csv(do.call(rbind,algebraic_rows),file.path(outdir,'review_algebraic_vs_admissible.csv'),row.names=FALSE)

# MODEL A vs MODEL B: theoretical robustness, gamma=0 (not a planner optimum).
model_comparison <- do.call(rbind,lapply(c('A_direct_and_indirect','B_indirect_only'),function(model) {
  pp <- p; if(model=='B_indirect_only') pp$gamma <- 0
  ss <- solve_reduced(P0,LN0,pp)
  if(is.null(ss$Nstar)) return(data.frame(model=model,gamma=pp$gamma,status=ss$status,Nstar=NA_real_,Kstar=NA_real_,Ystar=NA_real_,trace=NA_real_,determinant=NA_real_))
  data.frame(model=model,gamma=pp$gamma,status=ss$status,Nstar=ss$Nstar,Kstar=ss$Kstar,Ystar=ss$Ystar,trace=ss$trace,determinant=ss$determinant)
}))
write.csv(model_comparison,file.path(outdir,'model_A_vs_B_gamma0.csv'),row.names=FALSE)
# The partial gamma=0 comparison does not prove planner optimality or global viability.
print(model_comparison)
# Dulac sign at benchmark interior grid: analytic sign check, not global-stability proof.
dulac_check <- function(K,N,P,LN,p=PARAMS) {
  yy <- Y(K,P,N,LN,p); yn <- dY_dN_total(K,P,N,LN,p)
  p$s*(p$alpha-1)*yy/K^2-(p$rhoN*LN/p$Nbar+p$chi*yn)/K
}
dulac_grid <- expand.grid(K=seq(.1,8,length.out=30),N=seq(sol$Nf+.01,p$Nbar-.01,length.out=30))
dulac_grid$divergence <- mapply(function(K,N) dulac_check(K,N,P0,LN0,p),dulac_grid$K,dulac_grid$N)
stopifnot(all(is.finite(dulac_grid$divergence)),all(dulac_grid$divergence<0))
write.csv(dulac_grid,file.path(outdir,'dulac_negative_divergence_grid.csv'),row.names=FALSE)

# --- Exogenous demographic sensitivity (not an autonomous stability theorem) ---
# The benchmark population P0 remains fixed in all existing equilibrium results.
# Population varies ONLY in this additional, explicitly nonautonomous exercise.
simulate_demography <- function(gP,LN=LN0,T=100,dt=.05,Pinit=P0,Kinit=1,Ninit=.85,p=PARAMS) {
  stopifnot(gP>=0,LN>=p$LN_min,dt>0,Pinit>0)
  times <- seq(0,T,by=dt); z <- c(Kinit,Ninit)
  data <- data.frame(time=numeric(0),P=numeric(0),K=numeric(0),N=numeric(0),Y=numeric(0),LY=numeric(0),gP=numeric(0))
  status <- 'completed'
  pmax_cap <- Pmax(p$Nbar,LN,p)
  for(i in seq_along(times)) {
    t <- times[i]; pop <- Pinit*exp(gP*t)
    if(!all(is.finite(z)) || z[1]<=0 || z[2]<p$Ncrit || z[2]>p$Nbar || D(pop,z[2],LN,p)<=0) {
      status <- 'stopped: feasibility boundary'; break
    }
    data <- rbind(data,data.frame(time=t,P=pop,K=z[1],N=z[2],Y=Y(z[1],pop,z[2],LN,p),LY=D(pop,z[2],LN,p),gP=gP))
    if(i==length(times)) break
    f <- function(tt,zz) rhs(zz,LN,Pinit*exp(gP*tt),p)
    a <- f(t,z); b <- f(t+dt/2,z+dt*a/2)
    c <- f(t+dt/2,z+dt*b/2); d <- f(t+dt,z+dt*c)
    zn <- z+dt*(a+2*b+2*c+d)/6
    if(any(!is.finite(c(a,b,c,d,zn))) || zn[1]<=0 || zn[2]<p$Ncrit || zn[2]>p$Nbar || D(Pinit*exp(gP*(t+dt)),zn[2],LN,p)<=0) {
      status <- 'stopped: feasibility boundary'; break
    }
    z <- zn
  }
  # Last feasible grid time is not an exact root-located event time.
  data$pressure <- data$P/pmax_cap
  attr(data,'status') <- status
  data
}
demo_rates <- c(0,.005,.01)
demo_paths <- lapply(demo_rates,function(g) simulate_demography(gP=g,LN=LN0,p=PARAMS))
write.csv(do.call(rbind,demo_paths),file.path(outdir,'demographic_sensitivity.csv'),row.names=FALSE)
write.csv(data.frame(gP=demo_rates,status=vapply(demo_paths,function(z) attr(z,'status'),''),
                     last_feasible_time=vapply(demo_paths,function(z) tail(z$time,1),0.0),
                     theoretical_upper_bound=vapply(demo_rates,function(g) if(g==0) Inf else log(Pmax(p$Nbar,LN0,p)/P0)/g,0.0)),
          file.path(outdir,'demographic_sensitivity_status.csv'),row.names=FALSE)
figure_demographic <- function() {
  old <- par(no.readonly=TRUE); on.exit(par(old))
  par(mfrow=c(1,2),mar=c(4.4,4.6,1.5,1),las=1,bty='l')
  yr <- range(unlist(lapply(demo_paths,function(z) z$pressure)),finite=TRUE)
  plot(NA,xlim=c(0,100),ylim=range(c(yr,1)),xlab='Time (model units)',
       ylab=expression('Population pressure, '*P/P[max]),cex.lab=1.00,cex.axis=.90)
  abline(h=1,col='grey60',lty=3)
  for(i in seq_along(demo_paths)) lines(demo_paths[[i]]$time,demo_paths[[i]]$pressure,col=colors[i],lty=i,lwd=2)
  legend('topleft',legend=expression(g[P]==0,g[P]==0.005,g[P]==0.01),col=colors[1:3],lty=1:3,lwd=2,bty='n',cex=.85)
  yr <- range(unlist(lapply(demo_paths,function(z) z$Y)),finite=TRUE)
  plot(NA,xlim=c(0,100),ylim=yr,xlab='Time (model units)',
       ylab=expression('Non-agricultural market output, '*Y*' (normalized)'),cex.lab=1.00,cex.axis=.90)
  for(i in seq_along(demo_paths)) lines(demo_paths[[i]]$time,demo_paths[[i]]$Y,col=colors[i],lty=i,lwd=2)
  legend('bottomleft',legend=expression(g[P]==0,g[P]==0.005,g[P]==0.01),col=colors[1:3],lty=1:3,lwd=2,bty='n',cex=.85)
}
export_plot('Supplementary_Figure_S3_demographic_sensitivity',figure_demographic,width=10.8,height=4.4)
cat('Demographic sensitivity exported; benchmark stability proof applies only to gP=0.\n')

cat("Review diagnostics: equilibrium residuals, Jacobian finite differences, ecological nondepletion test, and Model A/B comparison written to ",outdir,"\n")



# ============================================================================
# PHASE 2: EXACT INSTANTANEOUS JOINT-NONDEPLETION COMPATIBILITY
# This tests Kdot >= 0 and Ndot >= 0 at a given state (K,N,P).
# It does NOT establish an infinite-horizon viability kernel or planner optimum.
# Economic notation: B = land after minimum food/housing, M = minimum LY to
# replace capital depreciation, U = maximum conservation with Kdot >= 0.
# ============================================================================
B_land <- function(N,P,p=PARAMS) {
  if(!is.finite(N) || N<=0 || !is.finite(P) || P<=0) return(NA_real_)
  p$Tbar-p$fbar*P/(p$AF*N^p$xi)-p$hbar*P/p$AH
}
regen_per_land <- function(N,p=PARAMS) p$rhoN*(1-N/p$Nbar)
maintenance_land <- function(K,N,p=PARAMS) {
  if(!is.finite(K) || !is.finite(N) || K<0 || N<=0) return(NA_real_)
  (p$delta*K^(1-p$alpha)/(p$s*p$A*N^p$gamma))^(1/p$beta)
}
phi_joint <- function(K,N,P,p=PARAMS) {
  b <- B_land(N,P,p)
  m <- maintenance_land(K,N,p)
  regen_per_land(N,p)*(b-m)-p$chi*p$delta*K/p$s-p$zeta*p$fbar*P
}
ecological_drift <- function(K,N,P,LN,p=PARAMS) {
  b <- B_land(N,P,p)
  market <- b-LN
  if(!all(is.finite(c(K,N,P,LN,b,market))) || K<=0 || N<=0 || market<=0) return(NA_real_)
  regen_per_land(N,p)*LN-p$chi*p$A*K^p$alpha*N^p$gamma*market^p$beta-p$zeta*p$fbar*P
}
joint_nondepletion <- function(K,N,P,p=PARAMS) {
  b <- B_land(N,P,p)
  m <- maintenance_land(K,N,p)
  upper <- b-m
  land_ok <- is.finite(upper) && upper>=p$LN_min && N>=p$Ncrit && N<p$Nbar && K>0
  phi <- if(land_ok) phi_joint(K,N,P,p) else NA_real_
  compatible <- land_ok && is.finite(phi) && phi>=-1e-12
  lo <- NA_real_
  if(compatible) {
    drift_lower <- ecological_drift(K,N,P,p$LN_min,p)
    if(is.finite(drift_lower) && drift_lower>=0) {
      lo <- p$LN_min
    } else {
      lo <- uniroot(function(ell) ecological_drift(K,N,P,ell,p),
                    interval=c(p$LN_min,upper),tol=1e-12)$root
    }
    stopifnot(lo>=p$LN_min-1e-9,lo<=upper+1e-9,
              ecological_drift(K,N,P,upper,p)>=-1e-9)
  }
  data.frame(K=K,N=N,P=P,B=b,market_land_maintenance=m,
             min_conservation=p$LN_min,max_conservation_maintenance=upper,
             phi=phi,compatible=compatible,
             min_joint_conservation=lo,
             max_joint_conservation=if(compatible) upper else NA_real_)
}
max_maintainable_K <- function(N,P,p=PARAMS) {
  b <- B_land(N,P,p)
  no <- data.frame(N=N,P=P,B=b,K_land_max=NA_real_,K_joint_max=NA_real_,
                   binding='infeasible',conservation_at_Kmax=NA_real_,phi_zero_limit=NA_real_)
  if(!is.finite(b) || N<p$Ncrit || N>=p$Nbar || b<=p$LN_min) return(no)
  # Formula at K approaching 0 is a one-sided limit, not a K=0 interior state.
  phi0 <- regen_per_land(N,p)*b-p$zeta*p$fbar*P
  no$phi_zero_limit <- phi0
  if(phi0<=0) return(no)
  kl <- (p$s*p$A*N^p$gamma*(b-p$LN_min)^p$beta/p$delta)^(1/(1-p$alpha))
  no$K_land_max <- kl
  # Phi is strictly decreasing for K>0; if its value at K_land is
  # nonnegative, the institutional land floor binds before ecology.
  if(phi_joint(kl,N,P,p)>=-1e-12) {
    km <- kl; no$binding <- 'territorial'
  } else {
    km <- uniroot(function(k) phi_joint(k,N,P,p),
                  c(0,kl),tol=1e-12)$root
    no$binding <- 'ecological'
  }
  no$K_joint_max <- km
  no$conservation_at_Kmax <- b-maintenance_land(km,N,p)
  stopifnot(km>0,km<=kl+1e-8,
            no$conservation_at_Kmax>=p$LN_min-1e-8,
            phi_joint(km,N,P,p)>=-1e-8)
  no
}
# The analytical necessary-and-sufficient test is cross-checked against
# numerical optimization of the two instantaneous inequalities.
anchor <- joint_nondepletion(K0,N0,P0,p)
stopifnot(anchor$compatible,
          abs(anchor$min_joint_conservation-0.5595223652649716)<1e-7,
          abs(anchor$max_joint_conservation-0.6413426088987944)<1e-7,
          abs(ecological_drift(K0,N0,P0,anchor$min_joint_conservation,p))<1e-8)
write.csv(anchor,file.path(outdir,'phase2_anchor_compatibility.csv'),row.names=FALSE)
# Algebraic boundary tests, including the failure of the original conservation choice.
case_ells <- c(p$LN_min,LN0,anchor$min_joint_conservation,
               mean(c(anchor$min_joint_conservation,anchor$max_joint_conservation)),
               anchor$max_joint_conservation)
case_results <- do.call(rbind,lapply(case_ells,function(ell) {
  yy <- p$A*K0^p$alpha*N0^p$gamma*(B_land(N0,P0,p)-ell)^p$beta
  data.frame(LN=ell,LY=B_land(N0,P0,p)-ell,
             Kdot=p$s*yy-p$delta*K0,
             Ndot=ecological_drift(K0,N0,P0,ell,p),
             both_nondeclining=(p$s*yy-p$delta*K0>=-1e-10 &&
                                ecological_drift(K0,N0,P0,ell,p)>=-1e-10))
}))
write.csv(case_results,file.path(outdir,'phase2_interval_boundary_tests.csv'),row.names=FALSE)
# Analytic derivative of Phi and derivative of the ecological balance with respect to LN.
dphi_dK <- function(K,N,p=PARAMS) {
  m <- maintenance_land(K,N,p)
  -regen_per_land(N,p)*(1-p$alpha)*m/(p$beta*K)-p$chi*p$delta/p$s
}
de_dLN <- function(K,N,P,LN,p=PARAMS) {
  market <- B_land(N,P,p)-LN
  regen_per_land(N,p)+p$chi*p$beta*p$A*K^p$alpha*N^p$gamma*market^(p$beta-1)
}
h_fd <- 1e-5
fd_a <- (phi_joint(K0+h_fd,N0,P0,p)-phi_joint(K0-h_fd,N0,P0,p))/(2*h_fd)
fd_b <- (ecological_drift(K0,N0,P0,LN0+h_fd,p)-ecological_drift(K0,N0,P0,LN0-h_fd,p))/(2*h_fd)
phase2_deriv <- data.frame(expression=c('dPhi/dK','dNdot/dLN'),
  analytical=c(dphi_dK(K0,N0,p),de_dLN(K0,N0,P0,LN0,p)),
  numerical=c(fd_a,fd_b))
phase2_deriv$abs_error <- abs(phase2_deriv$analytical-phase2_deriv$numerical)
stopifnot(all(phase2_deriv$abs_error<1e-7),
          phase2_deriv$analytical[1]<0,phase2_deriv$analytical[2]>0)
write.csv(phase2_deriv,file.path(outdir,'phase2_derivative_checks.csv'),row.names=FALSE)
# K_max(N,P) envelope: NA explicitly means no positive K can satisfy both drifts.
Ngrid <- seq(p$Ncrit+0.0001,p$Nbar-0.0001,length.out=250)
cap_curve <- do.call(rbind,lapply(Ngrid,function(n) max_maintainable_K(n,P0,p)))
write.csv(cap_curve,file.path(outdir,'phase2_max_maintainable_capital.csv'),row.names=FALSE)
# Selected states for publication table. These are state-contingent capacities,
# not stationary equilibria, except where the baseline nullclines intersect.
N_table <- c(sol$Nstar,.5,.8,.95)
summary_curve <- do.call(rbind,lapply(N_table,function(n) max_maintainable_K(n,P0,p)))
write.csv(summary_curve,file.path(outdir,'phase2_selected_capital_limits.csv'),row.names=FALSE)
# The region under K_max at each N is instantly jointly nondepleting for some LN.
Kgrid <- seq(.02,7,length.out=145)
Ngrid2 <- seq(p$Ncrit+.001,p$Nbar-.001,length.out=170)
phase2_region <- do.call(rbind,lapply(Ngrid2,function(n) {
  km <- max_maintainable_K(n,P0,p)$K_joint_max
  data.frame(N=n,K=Kgrid,exists_joint_LN=is.finite(km) & Kgrid<=km,
             K_joint_max=km)
}))
write.csv(phase2_region,file.path(outdir,'phase2_joint_region.csv'),row.names=FALSE)
figure_joint_compatibility <- function() {
  oldpar <- par(no.readonly=TRUE); on.exit(par(oldpar))
  par(mfrow=c(1,2),mar=c(5.0,5.0,1.2,1.0),las=1,bty='l')
  valid <- cap_curve[is.finite(cap_curve$K_joint_max),]
  plot(valid$N,valid$K_joint_max,type='l',col=colors[1],lwd=2.6,
       xlim=c(p$Ncrit,p$Nbar),ylim=c(0,max(valid$K_joint_max)*1.12),
       xlab=expression('Functional natural capital ('*italic(N)*')'),
       ylab=expression('Maximum jointly maintainable capital ('*K[max]^maint*')'))
  polygon(c(valid$N,rev(valid$N)),c(rep(0,nrow(valid)),rev(valid$K_joint_max)),
          col=adjustcolor(colors[2],alpha.f=.15),border=NA)
  lines(valid$N,valid$K_joint_max,col=colors[1],lwd=2.6)
  abline(v=p$Ncrit,col='grey65',lty=3)
  points(sol$Nstar,sol$Kstar,col=colors[3],pch=16,cex=1.1)
  legend('topright',legend=c('Joint-nondepletion boundary','Baseline steady state'),
         col=c(colors[1],colors[3]),lwd=c(2.5,NA),pch=c(NA,16),bty='n',cex=.8)
  b <- B_land(N0,P0,p)
  ee <- seq(p$LN_min,b-.001,length.out=250)
  drift <- vapply(ee,function(ell) ecological_drift(K0,N0,P0,ell,p),numeric(1))
  plot(ee,drift,type='l',lwd=2.5,col=colors[2],
       xlab=expression('Conserved land ('*L[N]*')'),
       ylab=expression('Natural-capital change ('*dot(N)*')'))
  abline(h=0,col='grey60',lty=3)
  abline(v=anchor$min_joint_conservation,col=colors[3],lty=2)
  abline(v=anchor$max_joint_conservation,col=colors[1],lty=2)
  legend('topleft',legend=c('Ecological drift','Minimum viable conservation',
           'Maximum capital-maintaining conservation'),
         col=c(colors[2],colors[3],colors[1]),lty=c(1,2,2),lwd=2,bty='n',cex=.77)
}
export_plot('Figure_3_joint_nondepletion',figure_joint_compatibility,width=10.8,height=4.9)
cat(sprintf('PHASE 2 PASSED: allowable LN in [%.9f, %.9f] at K=%.2f, N=%.2f; K_max=%.9f.\n',
    anchor$min_joint_conservation,anchor$max_joint_conservation,K0,N0,
    max_maintainable_K(N0,P0,p)$K_joint_max))
cat('PHASE 2 limits are instantaneous; global viability/optimality NOT established.\n')


# ==========================================================================
# PHASE 3: A CONSTRUCTIVE, INFINITE-HORIZON CONTROLLED-INVARIANT SUBSET
# Distinct from Phase 2 pointwise joint nondepletion.  The policy is a
# non-optimal, state-contingent conservation feedback.  Its compact rectangle
# is a certified invariant subset, NOT the maximal viability kernel.
# epsilon regularizes the strictly positive market-land requirement as
# LY >= epsilon, making admissible controls compact and locally Lipschitz.
# ==========================================================================
phase3_eps <- 0.01
phase3_kmin <- 1.0
phase3_kmax <- 4.0
phase3_nmin <- p$Ncrit
phase3_U <- function(N,P=P0,p=PARAMS,eps=phase3_eps) B_land(N,P,p)-eps
phase3_udrift <- function(K,N,u,P=P0,p=PARAMS) {
  ly <- B_land(N,P,p)-u
  if(!is.finite(ly) || ly<=0) return(NA_real_)
  p$rhoN*u*(1-N/p$Nbar)-p$chi*p$A*K^p$alpha*N^p$gamma*ly^p$beta-p$zeta*p$fbar*P
}
phase3_kdrift <- function(K,N,u,P=P0,p=PARAMS) {
  ly <- B_land(N,P,p)-u
  if(!is.finite(ly) || ly<=0) return(NA_real_)
  p$s*p$A*K^p$alpha*N^p$gamma*ly^p$beta-p$delta*K
}
# Minimal conservation that makes ecological drift nonnegative on N=Ncrit.
# All calls use positive market land (LY >= eps).  Its K dependence is
# nondecreasing, continuous and locally Lipschitz on [kmin,kmax].
phase3_u_ecocrit <- function(K,P=P0,p=PARAMS,eps=phase3_eps) {
  lower <- p$LN_min
  upper <- phase3_U(p$Ncrit,P,p,eps)
  if(!is.finite(upper) || upper<lower) stop('Phase3 infeasible conservation interval')
  if(phase3_udrift(K,p$Ncrit,lower,P,p)>=0) return(lower)
  if(phase3_udrift(K,p$Ncrit,upper,P,p)<0) stop('Phase3 ecological tangency impossible')
  uniroot(function(u) phase3_udrift(K,p$Ncrit,u,P,p),c(lower,upper),tol=1e-13)$root
}
phase3_certify <- function(klo=phase3_kmin,khi=phase3_kmax,eps=phase3_eps,P=P0,p=PARAMS) {
  nlo <- p$Ncrit
  bcrit <- B_land(nlo,P,p)
  uc <- phase3_u_ecocrit(klo,P,p,eps)
  cert <- data.frame(criterion=c('nonempty_compact_control_interval',
                                'lower_K_face_at_corner',
                                'lower_N_face_at_upper_K',
                                'upper_K_face_at_Nbar'),
    value=c(bcrit-eps-p$LN_min,
            phase3_kdrift(klo,nlo,uc,P,p),
            phase3_udrift(khi,nlo,bcrit-eps,P,p),
            -phase3_kdrift(khi,p$Nbar,phase3_U(p$Nbar,P,p,eps),P,p)),
    required=c('>= 0','>= 0','>= 0','>= 0'))
  if(any(!is.finite(cert$value)) || any(cert$value < -1e-10))
    stop('Phase3 certificate failed: review boundary criteria')
  attr(cert,'ecocrit_lowerK') <- uc
  attr(cert,'Bcrit') <- bcrit
  cert
}
phase3_certificate <- phase3_certify()
write.csv(phase3_certificate,file.path(outdir,'phase3_boundary_certificate.csv'),row.names=FALSE)
cat(sprintf('PHASE 3 CERTIFICATE: eps=%.4f, rectangle=[%.2f,%.2f] x [%.2f,%.2f], ecological corner control=%.9f\n',
  phase3_eps,phase3_kmin,phase3_kmax,phase3_nmin,p$Nbar,
  attr(phase3_certificate,'ecocrit_lowerK')))
# Explicit Lipschitz feedback. State projection is used ONLY to extend the
# controller to RK stages near the boundary; physical state is never clipped.
phase3_feedback <- function(K,N,P=P0,p=PARAMS,eps=phase3_eps,
                            klo=phase3_kmin,khi=phase3_kmax) {
  kc <- min(khi,max(klo,K))
  nc <- min(p$Nbar,max(p$Ncrit,N))
  w <- (kc-klo)/(khi-klo)
  (1-w)*phase3_u_ecocrit(kc,P,p,eps)+w*phase3_U(nc,P,p,eps)
}
phase3_rhs <- function(t,z,P=P0,p=PARAMS) {
  K <- z[1]; N <- z[2]
  u <- phase3_feedback(K,N,P,p)
  c(phase3_kdrift(K,N,u,P,p),phase3_udrift(K,N,u,P,p))
}
# Four faces have all inward/tangent components; test an entire numerical grid
# as a check of the algebraic proof (the grid is not itself the proof).
phase3_face_grid <- do.call(rbind,lapply(c('Kmin','Kmax','Ncrit','Nbar'),function(face){
  grid <- seq(0,1,length.out=151)
  do.call(rbind,lapply(grid,function(a){
    K <- if(face=='Kmin') phase3_kmin else if(face=='Kmax') phase3_kmax else phase3_kmin+a*(phase3_kmax-phase3_kmin)
    N <- if(face=='Ncrit') phase3_nmin else if(face=='Nbar') p$Nbar else phase3_nmin+a*(p$Nbar-phase3_nmin)
    u <- phase3_feedback(K,N)
    z <- phase3_rhs(0,c(K,N))
    inward <- switch(face,Kmin=z[1],Kmax=-z[1],Ncrit=z[2],Nbar=-z[2])
    data.frame(face=face,K=K,N=N,LN=u,LY=B_land(N,P0,p)-u,
               Kdot=z[1],Ndot=z[2],inward_margin=inward)
  }))
}))
stopifnot(all(is.finite(phase3_face_grid$inward_margin)),
          all(phase3_face_grid$inward_margin>=-1e-9),
          all(phase3_face_grid$LY>=phase3_eps-1e-10),
          all(phase3_face_grid$LN>=p$LN_min-1e-10))
write.csv(phase3_face_grid,file.path(outdir,'phase3_boundary_grid.csv'),row.names=FALSE)
phase3_path <- function(Kinit,Ninit,T=120,dt=.1,P=P0,p=PARAMS) {
  stopifnot(Kinit>=phase3_kmin,Kinit<=phase3_kmax,
            Ninit>=phase3_nmin,Ninit<=p$Nbar)
  t <- seq(0,T,by=dt)
  z <- matrix(NA_real_,nrow=length(t),ncol=2)
  z[1,] <- c(Kinit,Ninit)
  for(i in 2:length(t)){
    x <- z[i-1,]
    a <- phase3_rhs(t[i-1],x,P,p)
    b <- phase3_rhs(t[i-1]+dt/2,x+dt*a/2,P,p)
    cc <- phase3_rhs(t[i-1]+dt/2,x+dt*b/2,P,p)
    d <- phase3_rhs(t[i-1]+dt,x+dt*cc,P,p)
    zz <- x+dt*(a+2*b+2*cc+d)/6
    if(any(!is.finite(zz))) stop('Phase3 integrator produced nonfinite state')
    z[i,] <- zz
  }
  u <- vapply(seq_len(nrow(z)),function(i) phase3_feedback(z[i,1],z[i,2],P,p),numeric(1))
  ly <- vapply(seq_len(nrow(z)),function(i) B_land(z[i,2],P,p)-u[i],numeric(1))
  out <- data.frame(time=t,K=z[,1],N=z[,2],LN=u,LY=ly,
    Kdot=vapply(seq_len(nrow(z)),function(i) phase3_kdrift(z[i,1],z[i,2],u[i],P,p),numeric(1)),
    Ndot=vapply(seq_len(nrow(z)),function(i) phase3_udrift(z[i,1],z[i,2],u[i],P,p),numeric(1)))
  # 1e-7 accommodates finite-step roundoff, NOT a synthetic state projection.
  stopifnot(min(out$K)>=phase3_kmin-1e-7,max(out$K)<=phase3_kmax+1e-7,
            min(out$N)>=phase3_nmin-1e-7,max(out$N)<=p$Nbar+1e-7,
            min(out$LY)>=phase3_eps-1e-7,min(out$LN)>=p$LN_min-1e-7)
  out
}
phase3_initial <- list(c(1.0,.2),c(4.0,.2),c(1.0,.8),c(4.0,.8),c(1.5,.8))
phase3_paths <- lapply(seq_along(phase3_initial),function(i){
  zz <- phase3_path(phase3_initial[[i]][1],phase3_initial[[i]][2])
  zz$scenario <- paste0('corner_or_interior_',i)
  zz
})
phase3_allpaths <- do.call(rbind,phase3_paths)
write.csv(phase3_allpaths,file.path(outdir,'phase3_controlled_paths.csv'),row.names=FALSE)
phase3_path_summary <- do.call(rbind,lapply(seq_along(phase3_paths),function(i){
  xx <- phase3_paths[[i]]
  data.frame(scenario=unique(xx$scenario),K_initial=xx$K[1],N_initial=xx$N[1],
             K_final=tail(xx$K,1),N_final=tail(xx$N,1),
             K_min=min(xx$K),K_max=max(xx$K),N_min=min(xx$N),N_max=max(xx$N),
             LY_min=min(xx$LY),LN_min=min(xx$LN),last_time=tail(xx$time,1))
}))
write.csv(phase3_path_summary,file.path(outdir,'phase3_path_summary.csv'),row.names=FALSE)
# Step-refinement numerical check; not a substitute for the invariance proof.
phase3_refine <- do.call(rbind,lapply(c(.2,.1,.05),function(h){
  path <- phase3_path(1.5,.8,T=40,dt=h)
  data.frame(dt=h,K_terminal=tail(path$K,1),N_terminal=tail(path$N,1),
             LN_terminal=tail(path$LN,1),min_market_land=min(path$LY))
}))
write.csv(phase3_refine,file.path(outdir,'phase3_time_step_check.csv'),row.names=FALSE)
# Main Figure 4: trajectories within the proven invariant rectangle and induced
# conservation controls. No convergence-to-a-specific-equilibrium theorem.
phase3_figure <- function(){
  op <- par(no.readonly=TRUE);on.exit(par(op),add=TRUE)
  par(mfrow=c(1,2),mar=c(5.1,4.9,2.0,1.3),oma=c(1.1,0,0.3,0),las=1,bty='l')
  cp <- c(colors,'#8E689E')
  plot(NA,xlim=c(phase3_kmin-.12,phase3_kmax+.12),
       ylim=c(phase3_nmin-.04,p$Nbar+.04),xaxs='i',yaxs='i',
       xlab=expression('Produced capital ('*italic(K)*')'),
       ylab=expression('Natural capital ('*italic(N)*')'))
  rect(phase3_kmin,phase3_nmin,phase3_kmax,p$Nbar,
       border='grey35',lwd=1.5,col=adjustcolor('#EAF5E9',alpha.f=.24))
  abline(h=p$Ncrit,col='#B34545',lty=3,lwd=1.25)
  for(i in seq_along(phase3_paths)){
    z <- phase3_paths[[i]]
    lines(z$K,z$N,col=cp[i],lwd=2.25)
    points(z$K[1],z$N[1],pch=1,col=cp[i],cex=1.16,lwd=1.6)
    points(tail(z$K,1),tail(z$N,1),pch=16,col=cp[i],cex=.65)
  }
  mtext('A   Controlled paths inside a certified region',side=3,line=.65,adj=0,font=2,cex=.88)
  legend('topright',inset=c(.05,.065),legend=c('Boundary: invariant rectangle','Open: initial / solid: terminal'),
         lwd=c(1.5,NA),lty=c(1,NA),pch=c(NA,1),col=c('grey35','grey35'),cex=.70,bty='n')
  xx <- range(phase3_allpaths$time)
  plot(NA,xlim=xx,ylim=c(p$LN_min,max(phase3_allpaths$LN)*1.10),xaxs='i',yaxs='i',
       xlab='Time (normalized model units)',ylab=expression('Conserved land ('*L[N]*')'))
  for(i in seq_along(phase3_paths)){
    z <- phase3_paths[[i]]
    lines(z$time,z$LN,col=cp[i],lwd=2.15,lty=i)
  }
  legend('bottomright',legend=c('(1.0, 0.2)','(4.0, 0.2)','(1.0, 0.8)','(4.0, 0.8)','(1.5, 0.8)'),
         title='Initial (K, N)',col=cp,lty=1:5,lwd=2.15,bty='n',cex=.73)
  mtext('B   State-dependent conservation control',side=3,line=.65,adj=0,font=2,cex=.88)
  mtext('The theorem guarantees invariance, not convergence to a common equilibrium.',
        side=1,outer=TRUE,line=.2,cex=.66)
}
export_plot('Figure_4_controlled_invariance',phase3_figure,width=10.7,height=4.5)
cat('PHASE 3 PASSED: analytic boundary certificate, 604 boundary evaluations, five controlled paths and time-step check.\n')
# ============================================================================
# PHASE 4: REPRODUCIBLE TWO-PANEL LAND-CONVERSION / ECOLOGICAL-OUTPUT REGIMES
# Same deterministic benchmark; constant P and constant actual conservation u.
# All red-branch steady states are ALGEBRAIC EXTRAPOLATIONS: Nstar < Ncrit.
# The three regions are descriptions of this NORMALIZED parameter experiment,
# not universal ecological laws. Never conflate the institutional conservation
# floor LN_min with the endogenous equilibrium-ecological cutoff LN_critical.
# The highest stationary Y is NOT a maximum social-welfare policy.
# ============================================================================
phase4_uhi <- 0.66
phase4_ulo <- p$LN_min
phase4_B <- function(N,P=P0,p=PARAMS) p$Tbar-p$fbar*P/(p$AF*N^p$xi)-p$hbar*P/p$AH
phase4_stationary <- function(u,P=P0,p=PARAMS) {
  nf <- N_feasibility(P,u,p)
  if(!is.finite(nf) || nf>=p$Nbar) stop('No positive stationary productive land at the supplied u')
  kcond <- function(n) {
    d <- phase4_B(n,P,p)-u
    if(d<=0) return(NA_real_)
    (p$s*p$A*d^p$beta*n^p$gamma/p$delta)^(1/(1-p$alpha))
  }
  gfun <- function(n) {
    d <- phase4_B(n,P,p)-u
    if(d<=0) return(p$rhoN*u*(1-n/p$Nbar)-p$zeta*p$fbar*P)
    k <- kcond(n)
    y <- p$delta*k/p$s
    p$rhoN*u*(1-n/p$Nbar)-p$chi*y-p$zeta*p$fbar*P
  }
  lower_margin <- p$rhoN*u*(1-nf/p$Nbar)-p$zeta*p$fbar*P
  if(lower_margin<=0) stop('Algebraic stationary root does not exist at the supplied u')
  lower <- nf+1e-11*(p$Nbar-nf)
  if(gfun(lower)<=0) stop('Unresolved stationary root near the land-feasibility boundary')
  nstar <- uniroot(gfun,c(lower,p$Nbar),tol=1e-12)$root
  kstar <- kcond(nstar)
  ystar <- p$delta*kstar/p$s
  la <- p$fbar*P/(p$AF*nstar^p$xi)
  lh <- p$hbar*P/p$AH
  ly <- phase4_B(nstar,P,p)-u
  stopifnot(ly>0,abs(la+lh+ly+u-p$Tbar)<1e-10,
            abs(p$s*ystar-p$delta*kstar)<1e-8,abs(gfun(nstar))<1e-8)
  c(LN=u,Nstar=nstar,Kstar=kstar,Ystar=ystar,LA=la,LH=lh,LY=ly,
    admissible=as.numeric(nstar>=p$Ncrit))
}
phase4_critical_balance <- function(u,P=P0,p=PARAMS) {
  n <- p$Ncrit
  d <- phase4_B(n,P,p)-u
  stopifnot(d>0)
  k <- (p$s*p$A*d^p$beta*n^p$gamma/p$delta)^(1/(1-p$alpha))
  y <- p$delta*k/p$s
  p$rhoN*u*(1-n/p$Nbar)-p$chi*y-p$zeta*p$fbar*P
}
phase4_ucritical <- uniroot(phase4_critical_balance,
  interval=c(phase4_ulo,LN0),tol=1e-12)$root
phase4_upeak <- optimize(function(u) -phase4_stationary(u)['Ystar'],
  interval=c(phase4_ucritical,0.60),tol=1e-11)$minimum
phase4_peak <- phase4_stationary(phase4_upeak)
phase4_cutoff <- phase4_stationary(phase4_ucritical)
stopifnot(abs(phase4_ucritical-0.16963871620035467)<1e-8,
          abs(phase4_upeak-0.3475586)<5e-6,
          abs(phase4_peak['Ystar']-0.88715536867)<1e-8,
          abs(phase4_cutoff['Nstar']-p$Ncrit)<1e-9,
          phase4_ulo<phase4_ucritical,phase4_ucritical<phase4_upeak,
          phase4_upeak<phase4_uhi)
# The comparison is a parameter sweep over distinct steady states. It is NOT
# a single transition trajectory and does not imply permanent positive growth.
phase4_uvec <- sort(unique(c(seq(phase4_ulo,phase4_uhi,length.out=1201),
                             phase4_ucritical,phase4_upeak)),decreasing=TRUE)
phase4_scan <- as.data.frame(t(vapply(phase4_uvec,phase4_stationary,numeric(8))))
phase4_scan$region <- ifelse(phase4_scan$LN<phase4_ucritical-1e-10,
  'algebraic_ecologically_inadmissible',
  ifelse(phase4_scan$LN>=phase4_upeak,'higher_conservation_smaller_footprint',
         'ecologically_admissible_output_tradeoff'))
phase4_scan$Y_fixed_state <- vapply(phase4_scan$LN,function(u){
  d <- phase4_B(N0,P0,p)-u
  if(d<=0) return(NA_real_)
  p$A*K0^p$alpha*d^p$beta*N0^p$gamma
},numeric(1))
phase4_scan$K_residual <- p$s*phase4_scan$Ystar-p$delta*phase4_scan$Kstar
phase4_scan$N_residual <- p$rhoN*phase4_scan$LN*(1-phase4_scan$Nstar/p$Nbar)-
  p$chi*phase4_scan$Ystar-p$zeta*p$fbar*P0
stopifnot(max(abs(phase4_scan$K_residual))<1e-7,
          max(abs(phase4_scan$N_residual))<1e-7,
          max(abs(rowSums(phase4_scan[,c('LA','LH','LY','LN')])-p$Tbar))<1e-10,
          all(phase4_scan$LY>0))
write.csv(phase4_scan,file.path(outdir,'phase4_land_regimes.csv'),row.names=FALSE)
phase4_cases <- c(institutional_floor=phase4_ulo,ecological_cutoff=phase4_ucritical,
                  benchmark_actual_conservation=LN0,stationary_output_peak=phase4_upeak,
                  high_conservation=0.60)
phase4_landmarks <- do.call(rbind,lapply(names(phase4_cases),function(name){
  x <- phase4_stationary(phase4_cases[[name]])
  data.frame(case=name,t(x),check.names=FALSE)
}))
write.csv(phase4_landmarks,file.path(outdir,'phase4_landmarks.csv'),row.names=FALSE)
# Implicit function theorem on G(Nstar,u)=0. See Online Appendix I.
phase4_slopes <- function(u,P=P0,p=PARAMS) {
  x <- phase4_stationary(u,P,p)
  N <- unname(x['Nstar']);Y <- unname(x['Ystar']);D <- unname(x['LY'])
  BN <- p$xi*p$fbar*P/(p$AF*N^(p$xi+1))
  YN <- Y/(1-p$alpha)*(p$gamma/N+p$beta*BN/D)
  Yu <- -Y*p$beta/((1-p$alpha)*D)
  GN <- -p$rhoN*u/p$Nbar-p$chi*YN
  Gu <- p$rhoN*(1-N/p$Nbar)-p$chi*Yu
  Nu <- -Gu/GN
  logYu <- ((p$gamma/N+p$beta*BN/D)*Nu-p$beta/D)/(1-p$alpha)
  c(Nu=Nu,logYu=logYu,GN=GN,Gu=Gu)
}
phase4_derivs <- do.call(rbind,lapply(c(.15,.18,.22,.30,phase4_upeak,.45,.60),function(u){
  h <- 1e-5
  a <- phase4_slopes(u)
  Nfd <- (phase4_stationary(u+h)['Nstar']-phase4_stationary(u-h)['Nstar'])/(2*h)
  Yfd <- (log(phase4_stationary(u+h)['Ystar'])-log(phase4_stationary(u-h)['Ystar']))/(2*h)
  data.frame(LN=u,analytical_dNdu=unname(a['Nu']),numerical_dNdu=Nfd,
             analytical_dlogYdu=unname(a['logYu']),numerical_dlogYdu=Yfd,
             error_N=abs(unname(a['Nu'])-Nfd),error_Y=abs(unname(a['logYu'])-Yfd))
}))
stopifnot(all(phase4_derivs$error_N<1e-5),
          all(phase4_derivs$error_Y<1e-5),
          all(phase4_derivs$analytical_dNdu>0),
          abs(phase4_slopes(phase4_upeak)['logYu'])<2e-5)
write.csv(phase4_derivs,file.path(outdir,'phase4_implicit_derivative_checks.csv'),row.names=FALSE)

# Two vertically aligned panels. x-axis decreases to the right: more
# conservation conversion. Red segment is ALGEBRAIC, NOT an admissible path.
# Main Figure 5: the two panels share a single, nonduplicated horizontal scale.
# Dark dashed curve in B is a NATURAL-CAPITAL STOCK, not an area allocation.
# The red part is an algebraic stationary root below Ncrit (inadmissible).
phase4_figure <- function(){
  op <- par(no.readonly=TRUE);on.exit(par(op),add=TRUE)
  par(mfrow=c(2,1),oma=c(3.0,.2,.1,.2),las=1,bty='l')
  x <- phase4_scan$LN
  xmin <- phase4_ulo;xmax <- phase4_uhi
  limit <- c(xmax,xmin) # reversed to display conversion increasing to the right
  x_ticks <- sort(c(.66,.55,.45,phase4_upeak,.30,.22,phase4_ucritical,.12),decreasing=TRUE)
  x_labels <- sprintf('%.2f',x_ticks)
  x_labels[which.min(abs(x_ticks-phase4_upeak))] <- sprintf('%.3f',phase4_upeak)
  x_labels[which.min(abs(x_ticks-phase4_ucritical))] <- sprintf('%.3f',phase4_ucritical)
  gt <- x>=phase4_upeak-1e-10
  mid <- x<=phase4_upeak+1e-10 & x>=phase4_ucritical-1e-10
  bad <- x<=phase4_ucritical+1e-10
  par(mar=c(1.15,5.1,2.7,1.35),mgp=c(2.8,.72,0))
  plot(NA,xlim=limit,ylim=c(0,1.07),xaxs='i',yaxs='i',xaxt='n',
       xlab='',ylab=expression('Stationary market output ('*italic(Y)^'*'*')'))
  rect(xmax,0,phase4_upeak,1.07,col='#EAF0F6',border=NA)
  rect(phase4_upeak,0,phase4_ucritical,1.07,col='#EAF5E9',border=NA)
  rect(phase4_ucritical,0,xmin,1.07,col='#FFF0EF',border=NA)
  abline(h=seq(0,1,by=.2),col=adjustcolor('grey75',alpha.f=.33))
  lines(x[gt],phase4_scan$Ystar[gt],col='#366584',lwd=3)
  lines(x[mid],phase4_scan$Ystar[mid],col='#257B54',lwd=3)
  lines(x[bad],phase4_scan$Ystar[bad],col='#C9514D',lwd=2, lty=2)
  abline(v=phase4_upeak,col='#257B54',lty=2,lwd=1.5)
  abline(v=phase4_ucritical,col='#B34545',lty=2,lwd=2.3)
  points(c(phase4_upeak,phase4_ucritical),
         c(unname(phase4_peak['Ystar']),unname(phase4_cutoff['Ystar'])),
         col=c('#257B54','#B34545'),pch=16,cex=1.03)
  text(phase4_upeak+0.018,1.002,sprintf('Maximum Y* = %.3f',unname(phase4_peak['Ystar'])),
       cex=.77,col='#1B6845',pos=4)
  text(phase4_ucritical,.590,
       labels=bquote(atop("Ecological cutoff: "*L[N]*" = "*.(sprintf("%.3f",phase4_ucritical)),
         N^"*"*" = "*N[crit]*" = "*.(sprintf("%.2f",p$Ncrit)))),
       cex=.78,col='#9F3636',pos=2,offset=.7)
  legend('topleft',legend=c('Admissible, higher conservation','Admissible trade-off',
    'Red dashed curve: inadmissible algebraic roots'),col=c('#366584','#257B54','#C9514D'),
    lty=c(1,1,2),lwd=c(2.5,2.5,2.5),bty='n',cex=.79)
  mtext('A   Market output across stationary conservation scenarios',side=3,
        line=.66,adj=0,font=2,cex=1.04)
  # PANEL B contains AREA SHARES ONLY. N* is a stock and is NOT on this scale.
  par(mar=c(4.4,5.1,2.7,1.35),mgp=c(2.75,.76,0))
  plot(NA,xlim=limit,ylim=c(0,1),xaxs='i',yaxs='i',xaxt='n',
       xlab='',ylab='Share of fixed land')
  y0 <- rep(0,length(x))
  band <- function(z,col){
    y1 <- y0+z
    polygon(c(x,rev(x)),c(y0,rev(y1)),col=col,border=NA)
    y0 <<- y1
  }
  band(phase4_scan$LN,'#74B66E')
  band(phase4_scan$LY,'#9D86C5')
  band(phase4_scan$LH,'#8DB9D9')
  band(phase4_scan$LA,'#E5BE62')
  rect(phase4_ucritical,0,xmin,1,col=adjustcolor('white',alpha.f=.43),border=NA)
  abline(h=seq(0,1,.2),col=adjustcolor('grey70',alpha.f=.20))
  abline(v=phase4_upeak,col='#257B54',lty=2,lwd=1.5)
  abline(v=phase4_ucritical,col='#B34545',lty=2,lwd=2.3)
  # Show ordinary ticks once, then emphasize the two mathematically derived vertical cutoffs.
  regular_ticks <- !(abs(x_ticks-phase4_upeak)<1e-8 | abs(x_ticks-phase4_ucritical)<1e-8)
  axis(1,at=x_ticks[regular_ticks],labels=x_labels[regular_ticks],cex.axis=.84)
  axis(1,at=phase4_upeak,labels=sprintf('%.3f',phase4_upeak),col.axis='#257B54',
       col.ticks='#257B54',cex.axis=.84)
  axis(1,at=phase4_ucritical,labels=sprintf('%.3f',phase4_ucritical),col.axis='#B34545',
       col.ticks='#B34545',cex.axis=.84)
  mtext(expression('Actual conserved land ('*L[N]*'), decreasing to the right'),
        side=1,line=2.60,cex=.93)
  legend('topright',ncol=2,cex=.79,bty='o',bg=adjustcolor('white',alpha.f=.95),
         box.col='grey88',fill=c('#74B66E','#9D86C5','#8DB9D9','#E5BE62'),
         legend=expression('Natural land ('*L[N]*')','Market land ('*L[Y]*')',
                           'Housing land ('*L[H]*')','Agricultural land ('*L[A]*')'))
  mtext(bquote("VERTICAL dashed lines: green = output peak ("*italic(L)[N]*" = "*.(sprintf("%.3f",phase4_upeak))*"); red = ecological cutoff ("*italic(L)[N]*" = "*.(sprintf("%.3f",phase4_ucritical))*")."),side=1,outer=TRUE,line=.40,cex=.78)
  mtext(bquote("At the red vertical cutoff, "*italic(N)^"*"*" = "*italic(N)[crit]*" = "*.(sprintf("%.2f",p$Ncrit))*"; the red dashed output curve beyond it is inadmissible."),
        side=1,outer=TRUE,line=1.55,cex=.76)
}
export_plot('Figure_5_stationary_land_regimes',phase4_figure,width=9.3,height=9.0)
cat(sprintf('PHASE 4 PASSED: ecological cutoff LN=%.9f; stationary-output maximum LN=%.9f, Y*=%.9f; all %d stationary algebraic roots checked.\n',
 phase4_ucritical,phase4_upeak,phase4_peak['Ystar'],nrow(phase4_scan)))
cat('Phase 4 red range contains algebraic roots below Ncrit, NOT ecologically admissible equilibria.\n')


# ============================================================================
# PHASE 5: IRREVERSIBLE, SATURATING HOUSING LAND (optional extension)
# The benchmark results above continue to describe fixed P and binding housing
# minimum. Here actual L_H is a third state, can exceed its subsistence floor,
# and cannot decline: L_H'=kappa*(Hcap-L_H). 50% is an ASSUMED physical upper
# bound, NOT an estimate and NOT a guarantee of territorial/ecological viability.
# ============================================================================
phase5_Hmin <- unname(p$hbar*P0/p$AH)
phase5_H0 <- phase5_Hmin
phase5_Hcap <- 0.30*p$Tbar
phase5_Hpolicy_max <- 0.50*p$Tbar
phase5_kappa <- 0.02
phase5_eps <- phase3_eps
phase5_klo <- phase3_kmin
phase5_khi <- phase3_kmax
stopifnot(phase5_H0>=phase5_Hmin,phase5_H0<phase5_Hcap,phase5_Hcap<=phase5_Hpolicy_max,phase5_kappa>0)
phase5_B <- function(N,H,P=P0,p=PARAMS) p$Tbar-p$fbar*P/(p$AF*N^p$xi)-H
phase5_U <- function(N,H,P=P0,p=PARAMS,eps=phase5_eps) phase5_B(N,H,P,p)-eps
phase5_Y <- function(K,N,H,u,P=P0,p=PARAMS){
  ly <- phase5_B(N,H,P,p)-u
  if(any(!is.finite(c(K,N,H,u,ly)))||K<=0||N<=0||ly<=0) return(NA_real_)
  p$A*K^p$alpha*N^p$gamma*ly^p$beta
}
phase5_kdrift <- function(K,N,H,u,P=P0,p=PARAMS) p$s*phase5_Y(K,N,H,u,P,p)-p$delta*K
phase5_ndrift <- function(K,N,H,u,P=P0,p=PARAMS) p$rhoN*u*(1-N/p$Nbar)-p$chi*phase5_Y(K,N,H,u,P,p)-p$zeta*p$fbar*P
phase5_hdrift <- function(H) phase5_kappa*(phase5_Hcap-H)
phase5_hpath_exact <- function(t) phase5_Hcap-(phase5_Hcap-phase5_H0)*exp(-phase5_kappa*t)
phase5_u_ecocrit <- function(K,H,P=P0,p=PARAMS,eps=phase5_eps){
  lo <- p$LN_min
  hi <- phase5_U(p$Ncrit,H,P,p,eps)
  if(!is.finite(hi)||hi<lo) stop('Phase5 has an empty conservation interval')
  if(phase5_ndrift(K,p$Ncrit,H,lo,P,p)>=0) return(lo)
  if(phase5_ndrift(K,p$Ncrit,H,hi,P,p)<0) stop('Phase5 ecological boundary not protectable')
  uniroot(function(u) phase5_ndrift(K,p$Ncrit,H,u,P,p),c(lo,hi),tol=1e-12)$root
}
phase5_certify <- function(Hbar=phase5_Hcap,P=P0,p=PARAMS,eps=phase5_eps){
  uc <- phase5_u_ecocrit(phase5_klo,Hbar,P,p,eps)
  un <- phase5_U(p$Ncrit,Hbar,P,p,eps)
  cert <- data.frame(test=c('institutional_housing_cap','housing_above_service_minimum',
    'conservation_interval_at_ecological_floor','lower_produced_capital_face',
    'lower_ecological_face_at_upper_capital','upper_produced_capital_face'),
    signed_margin=c(phase5_Hpolicy_max-Hbar,phase5_H0-phase5_Hmin,
      un-p$LN_min,phase5_kdrift(phase5_klo,p$Ncrit,Hbar,uc,P,p),
      phase5_ndrift(phase5_khi,p$Ncrit,Hbar,un,P,p),
      -phase5_kdrift(phase5_khi,p$Nbar,Hbar,phase5_U(p$Nbar,Hbar,P,p,eps),P,p)))
  cert$passes <- is.finite(cert$signed_margin)&cert$signed_margin>=-1e-10
  cert
}
phase5_certificate <- phase5_certify()
stopifnot(all(phase5_certificate$passes))
write.csv(phase5_certificate,file.path(outdir,'phase5_housing_invariance_certificate.csv'),row.names=FALSE)
phase5_feedback <- function(K,N,H,P=P0,p=PARAMS,eps=phase5_eps){
  kc <- max(phase5_klo,min(phase5_khi,K))
  nc <- max(p$Ncrit,min(p$Nbar,N))
  hc <- max(phase5_H0,min(phase5_Hcap,H))
  w <- (kc-phase5_klo)/(phase5_khi-phase5_klo)
  (1-w)*phase5_u_ecocrit(kc,hc,P,p,eps)+w*phase5_U(nc,hc,P,p,eps)
}
phase5_rhs <- function(t,z,P=P0,p=PARAMS){
  K <- unname(z[1]);N <- unname(z[2]);H <- unname(z[3])
  u <- phase5_feedback(K,N,H,P,p)
  c(phase5_kdrift(K,N,H,u,P,p),phase5_ndrift(K,N,H,u,P,p),phase5_hdrift(H))
}
phase5_path <- function(Kinit,Ninit,Hinit=phase5_H0,T=120,dt=.1,P=P0,p=PARAMS){
  stopifnot(Kinit>=phase5_klo,Kinit<=phase5_khi,Ninit>=p$Ncrit,Ninit<=p$Nbar,
    Hinit>=phase5_H0,Hinit<=phase5_Hcap,dt>0,T>0)
  tt <- seq(0,T,by=dt)
  state <- matrix(NA_real_,nrow=length(tt),ncol=3)
  state[1,] <- c(Kinit,Ninit,Hinit)
  for(i in 2:length(tt)){
    zz <- state[i-1,]
    a <- phase5_rhs(tt[i-1],zz,P,p)
    b <- phase5_rhs(tt[i-1]+dt/2,zz+dt*a/2,P,p)
    cc <- phase5_rhs(tt[i-1]+dt/2,zz+dt*b/2,P,p)
    d <- phase5_rhs(tt[i-1]+dt,zz+dt*cc,P,p)
    state[i,] <- zz+dt*(a+2*b+2*cc+d)/6
  }
  K <- state[,1];N <- state[,2];H <- state[,3]
  uu <- vapply(seq_along(tt),function(i) phase5_feedback(K[i],N[i],H[i],P,p),numeric(1))
  LA <- p$fbar*P/(p$AF*N^p$xi)
  LY <- p$Tbar-LA-H-uu
  YY <- p$A*K^p$alpha*N^p$gamma*LY^p$beta
  data <- data.frame(time=tt,K=K,N=N,LH=H,LA=LA,LY=LY,LN=uu,Y=YY,
    Kdot=p$s*YY-p$delta*K,
    Ndot=p$rhoN*uu*(1-N/p$Nbar)-p$chi*YY-p$zeta*p$fbar*P,
    LHdot=phase5_kappa*(phase5_Hcap-H))
  stopifnot(all(is.finite(as.matrix(data))),min(K)>=phase5_klo-1e-7,
    max(K)<=phase5_khi+1e-7,min(N)>=p$Ncrit-1e-7,max(N)<=p$Nbar+1e-7,
    min(H)>=phase5_H0-1e-7,max(H)<=phase5_Hcap+1e-7,
    all(diff(H)>=-1e-10),min(LY)>=phase5_eps-1e-7,
    max(abs(LA+H+LY+uu-p$Tbar))<1e-10)
  data
}
phase5_starts <- list(c(1,p$Ncrit),c(4,p$Ncrit),c(1,.8),c(4,.8),c(1.5,.8))
phase5_paths <- lapply(seq_along(phase5_starts),function(i){
  z <- phase5_path(phase5_starts[[i]][1],phase5_starts[[i]][2])
  z$scenario <- paste0('housing_irreversible_',i)
  z
})
phase5_allpaths <- do.call(rbind,phase5_paths)
write.csv(phase5_allpaths,file.path(outdir,'phase5_housing_controlled_paths.csv'),row.names=FALSE)
phase5_summary <- do.call(rbind,lapply(seq_along(phase5_paths),function(i){
  z <- phase5_paths[[i]]
  data.frame(scenario=unique(z$scenario),K_final=tail(z$K,1),N_final=tail(z$N,1),
    LH_initial=z$LH[1],LH_final=tail(z$LH,1),Y_final=tail(z$Y,1),
    min_LY=min(z$LY),min_N=min(z$N),max_LH=max(z$LH))
}))
write.csv(phase5_summary,file.path(outdir,'phase5_housing_path_summary.csv'),row.names=FALSE)
phase5_primary <- phase5_paths[[5]]
phase5_refined <- do.call(rbind,lapply(c(.2,.1,.05),function(h){
  z <- phase5_path(1.5,.8,T=40,dt=h)
  data.frame(dt=h,K_terminal=tail(z$K,1),N_terminal=tail(z$N,1),
    LH_terminal=tail(z$LH,1),max_H_exact_error=max(abs(z$LH-phase5_hpath_exact(z$time))))
}))
stopifnot(max(phase5_refined$max_H_exact_error)<1e-8)
write.csv(phase5_refined,file.path(outdir,'phase5_housing_time_step_check.csv'),row.names=FALSE)
# Phase5 sensitivity: 50% is a ceiling, but not every ceiling is viable.
phase5_caps <- seq(phase5_H0,0.42,length.out=70)
phase5_cap_results <- do.call(rbind,lapply(phase5_caps,function(hcap){
  z <- tryCatch(phase5_certify(hcap),error=function(e) NULL)
  data.frame(housing_cap=hcap,certified=!is.null(z)&&all(z$passes),
    min_certificate_margin=if(is.null(z)) NA_real_ else min(z$signed_margin),
    spatial_margin=phase5_U(p$Ncrit,hcap,P0,p)-p$LN_min)
}))
write.csv(phase5_cap_results,file.path(outdir,'phase5_housing_cap_sensitivity.csv'),row.names=FALSE)
# Supplementary Figure S4: TRUE TIME trajectories; unlike Main Figure 5 (distinct stationary economies).
phase5_figure <- function(){
  op <- par(no.readonly=TRUE);on.exit(par(op),add=TRUE)
  par(mfrow=c(3,1),oma=c(2.2,.15,.2,.15),las=1,bty='l')
  z <- phase5_primary
  x <- z$time
  xx <- range(x)
  par(mar=c(1.05,5.0,2.25,1.35),mgp=c(2.70,.70,0))
  plot(x,z$Y,type='l',xlim=xx,xaxs='i',xaxt='n',
       ylim=range(z$Y)+c(-.025,.025),lwd=2.8,col='#245B7C',
       xlab='',ylab=expression('Market output ('*italic(Y)*')'))
  abline(h=pretty(z$Y),col=adjustcolor('grey75',alpha.f=.28))
  mtext('A   Market output during residential expansion',side=3,line=.6,adj=0,font=2,cex=1.02)
  par(mar=c(1.05,5.0,2.30,1.35),mgp=c(2.70,.70,0))
  plot(NA,xlim=xx,ylim=c(0,1),xaxs='i',yaxs='i',xaxt='n',
       xlab='',ylab='Share of fixed land')
  y0 <- rep(0,length(x))
  band <- function(v,cl){y1<-y0+v;polygon(c(x,rev(x)),c(y0,rev(y1)),col=cl,border=NA);y0<<-y1}
  band(z$LH,'#78AED1')
  band(z$LA,'#E2B95F')
  band(z$LY,'#A98AC1')
  band(z$LN,'#6CA66C')
  legend('topright',ncol=2,bty='o',bg=adjustcolor('white',alpha.f=.95),
         cex=.77,fill=c('#78AED1','#E2B95F','#A98AC1','#6CA66C'),
         legend=expression('Housing ('*L[H]*')','Agriculture ('*L[A]*')',
                           'Market land ('*L[Y]*')','Conservation ('*L[N]*')'))
  mtext('B   Exclusive territorial allocations',side=3,line=.6,adj=0,font=2,cex=1.02)
  par(mar=c(4.05,5.0,2.30,1.35),mgp=c(2.70,.70,0))
  plot(x,z$N,type='l',xlim=xx,xaxs='i',ylim=c(p$Ncrit-.03,p$Nbar),
       col='#273440',lwd=2.6,xlab='Time (normalized model units)',
       ylab=expression('Functional natural capital ('*italic(N)*')'))
  abline(h=p$Ncrit,col='#B64A4A',lty=3,lwd=1.6)
  legend('topright',legend=expression('Natural capital ('*italic(N)*')',
         'Ecological stock floor ('*N[crit]*')'),
         col=c('#273440','#B64A4A'),lty=c(1,3),lwd=c(2.6,1.6),bty='n',cex=.77)
  mtext('C   Ecological-state trajectory',side=3,line=.6,adj=0,font=2,cex=1.02)
}
export_plot('Supplementary_Figure_S4_irreversible_housing',phase5_figure,width=9.3,height=10.0)
cat(sprintf('PHASE 5 PASSED: monotonically increasing housing from %.6f toward %.2f; 3D invariant certificate with %d checks; final housing %.6f.\n',
  phase5_H0,phase5_Hcap,nrow(phase5_certificate),tail(phase5_primary$LH,1)))
cat('Phase5 is a bounded exogenous housing-stock extension; it does not revise the fixed-housing benchmark or solve a housing market or planner optimum.\n')

cat('\nALL REPLICATION OUTPUTS:',normalizePath(outdir,winslash='/'),'\n')



# ==========================================================================
# PHASE 6. CROSS-CALIBRATION ROBUSTNESS (REVIEWER'S MAJOR REVISION)
# Two predeclared designs: 20 one-at-a-time +/-20% shocks across ten
# primitives, and 3^5 = 243 full-factorial perturbations of rhoN, chi,
# xi, gamma and initial population P. The reference is additionally saved.
# No parameter estimates, confidence intervals, global-bifurcation claims,
# welfare optimum or verification of a policy with adjustment delays.
# ==========================================================================
robustness_ucrit <- function(P,pp) {
  lower <- pp$LN_min
  upper <- min(0.8, B_land(pp$Ncrit,P,pp)-1e-6)
  if (!is.finite(upper) || upper <= lower) return(NA_real_)
  critical_balance <- function(u) {
    dd <- B_land(pp$Ncrit,P,pp)-u
    if (!is.finite(dd) || dd <= 0) return(NA_real_)
    kk <- (pp$s*pp$A*dd^pp$beta*pp$Ncrit^pp$gamma/pp$delta)^(1/(1-pp$alpha))
    pp$rhoN*u*(1-pp$Ncrit/pp$Nbar)-pp$chi*pp$delta*kk/pp$s-pp$zeta*pp$fbar*P
  }
  pts <- seq(lower,upper,length.out=50)
  yy <- vapply(pts,critical_balance,numeric(1))
  for (j in seq_len(length(pts)-1L)) {
    if (is.finite(yy[j]) && yy[j] == 0) return(pts[j])
    if (all(is.finite(yy[j:(j+1)])) && yy[j]*yy[j+1] < 0)
      return(uniroot(critical_balance,c(pts[j],pts[j+1]),tol=1e-12)$root)
  }
  NA_real_  # No interior cutoff, NOT a numerical zero.
}
robustness_state <- function(u,P,pp) {
  tryCatch(phase4_stationary(u,P,pp),error=function(e) NULL)
}
robustness_peak <- function(P,pp,cutoff) {
  lower <- max(pp$LN_min,if(is.finite(cutoff)) cutoff else pp$LN_min)
  upper <- min(0.70,B_land(pp$Nbar,P,pp)-1e-5)
  if (!is.finite(upper) || upper-lower < 1e-4)
    return(c(upeak=NA_real_,Ypeak=NA_real_,interior_peak=0))
  grid <- seq(lower+1e-7,upper,length.out=80)
  vals <- vapply(grid,function(u){
    x <- robustness_state(u,P,pp)
    if(is.null(x)) NA_real_ else unname(x['Ystar'])
  },numeric(1))
  if(sum(is.finite(vals)) < 15)
    return(c(upeak=NA_real_,Ypeak=NA_real_,interior_peak=0))
  ix <- which.max(replace(vals,!is.finite(vals),-Inf))
  a <- grid[max(1,ix-2)]; b <- grid[min(length(grid),ix+2)]
  if (b <= a) return(c(upeak=NA_real_,Ypeak=NA_real_,interior_peak=0))
  valfun <- function(u) {
    x <- robustness_state(u,P,pp)
    if(is.null(x)) return(-1e6)
    unname(x['Ystar'])
  }
  fit <- optimize(valfun,c(a,b),maximum=TRUE,tol=1e-11)
  ends <- vals[c(1,length(vals))]
  ends <- ends[is.finite(ends)]
  is_int <- fit$maximum > lower+.005 && fit$maximum < upper-.005 &&
            (length(ends)==0 || fit$objective >= max(ends)-1e-8)
  c(upeak=fit$maximum,Ypeak=fit$objective,interior_peak=as.integer(is_int))
}
robustness_certificate <- function(P,pp) {
  tryCatch({
    z <- phase3_certify(P=P,p=pp)
    c(passes=as.integer(all(z$value>=-1e-9)),min_margin=min(z$value))
  },error=function(e) c(passes=0,min_margin=NA_real_))
}
robustness_case <- function(label,P,pp) {
  cut <- robustness_ucrit(P,pp)
  pk <- robustness_peak(P,pp,cut)
  st <- robustness_state(0.22,P,pp)
  cert <- robustness_certificate(P,pp)
  data.frame(scenario=label,P=P,rhoN=pp$rhoN,chi=pp$chi,
    xi=pp$xi,gamma=pp$gamma,AF=pp$AF,AH=pp$AH,beta=pp$beta,
    Ncrit=pp$Ncrit,zeta=pp$zeta,
    ucrit=cut,upeak=unname(pk['upeak']),Ypeak=unname(pk['Ypeak']),
    interior_peak=as.logical(pk['interior_peak']),
    peak_above_cutoff=is.finite(cut) && isTRUE(as.logical(pk['interior_peak'])) && unname(pk['upeak'])>cut,
    benchmark_admissible=!is.null(st) && st['Nstar']>=pp$Ncrit,
    benchmark_Nstar=if(is.null(st)) NA_real_ else unname(st['Nstar']),
    certificate_pass=as.logical(cert['passes']),
    certificate_min_margin=unname(cert['min_margin']))
}
robustness_results <- list(robustness_case('baseline',P0,p))
for (par in c('rhoN','chi','xi','gamma','AF','AH','beta','zeta','Ncrit','P')) {
  for (mult in c(0.8,1.2)) {
    pp <- p; pop <- P0
    if(par=='P') pop <- P0*mult else pp[[par]] <- pp[[par]]*mult
    robustness_results[[length(robustness_results)+1L]] <-
      robustness_case(sprintf('one_at_a_time_%s_%.1f',par,mult),pop,pp)
  }
}
full_grid <- expand.grid(rho_mult=c(.8,1,1.2),chi_mult=c(.8,1,1.2),
  xi_mult=c(.8,1,1.2),gamma_mult=c(.8,1,1.2),P_mult=c(.8,1,1.2))
for (i in seq_len(nrow(full_grid))) {
  gg <- full_grid[i,];pp <- p
  pp$rhoN <- p$rhoN*gg$rho_mult
  pp$chi <- p$chi*gg$chi_mult
  pp$xi <- p$xi*gg$xi_mult
  pp$gamma <- p$gamma*gg$gamma_mult
  robustness_results[[length(robustness_results)+1L]] <-
    robustness_case('factorial',P0*gg$P_mult,pp)
}
robustness_table <- do.call(rbind,robustness_results)
stopifnot(nrow(robustness_table)==264L,
  abs(robustness_table$ucrit[1]-phase4_ucritical)<1e-8,
  abs(robustness_table$upeak[1]-phase4_upeak)<5e-5,
  abs(robustness_table$Ypeak[1]-phase4_peak['Ystar'])<1e-7)
write.csv(robustness_table,file.path(outdir,'robustness_full_264_scenarios.csv'),row.names=FALSE)
robustness_summary <- do.call(rbind,lapply(c('baseline','one_at_a_time','factorial'),function(group){
  x <- if(group=='one_at_a_time') robustness_table[grepl('^one_at_a_time',robustness_table$scenario),] else robustness_table[robustness_table$scenario==group,]
  data.frame(group=group,n=nrow(x),cutoff_identified=sum(is.finite(x$ucrit)),
   interior_output_peaks=sum(x$interior_peak,na.rm=TRUE),
   peak_above_identified_cutoff=sum(x$peak_above_cutoff,na.rm=TRUE),
   benchmark_equilibrium_admissible=sum(x$benchmark_admissible,na.rm=TRUE),
   invariant_rectangle_certified=sum(x$certificate_pass,na.rm=TRUE),
   cutoff_min=if(all(is.na(x$ucrit))) NA_real_ else min(x$ucrit,na.rm=TRUE),
   cutoff_max=if(all(is.na(x$ucrit))) NA_real_ else max(x$ucrit,na.rm=TRUE),
   peak_min=min(x$upeak,na.rm=TRUE),peak_max=max(x$upeak,na.rm=TRUE),
   Ypeak_min=min(x$Ypeak,na.rm=TRUE),Ypeak_max=max(x$Ypeak,na.rm=TRUE))
}))
write.csv(robustness_summary,file.path(outdir,'robustness_summary.csv'),row.names=FALSE)
# Supplementary Fig. S5: 243 scenario thresholds, with missing cutoffs
# explicitly encoded (not filled by interpolation).
figure_sensitivity <- function() {
  op<-par(no.readonly=TRUE);on.exit(par(op),add=TRUE)
  z<-robustness_table[robustness_table$scenario=='factorial',]
  par(mfrow=c(1,2),mar=c(5.0,5.0,2.2,1.0),las=1,bty='l')
  plot(z$ucrit,z$upeak,pch=16,cex=.8,col=adjustcolor('#2B6385',.6),
    xlab=expression('Ecological cutoff ('*u[crit]*')'),
    ylab=expression('Stationary-output peak ('*u[peak]*')'),
    main='A   Identified cutoff scenarios')
  abline(0,1,lty=3,col='grey50')
  legend('topleft',bty='n',cex=.78,
    legend=sprintf('%d of %d have an interior ecological cutoff',sum(is.finite(z$ucrit)),nrow(z)))
  boxplot(z$upeak,z$Ypeak,names=c('Conservation peak','Peak output'),
    col=c('#9FC5D8','#9DCDA9'),main='B   Distribution across all 243 scenarios',
    ylab='Normalized model values',outline=TRUE,cex.axis=.84)
  mtext('All axes refer to deterministic perturbations, not statistical confidence intervals.',
    side=1,outer=TRUE,line=-.7,cex=.68)
}
export_plot('Supplementary_Figure_S5_numerical_sensitivity',figure_sensitivity,width=10.5,height=4.8)
print(robustness_summary)
cat('PHASE 6: 264 sensitivity records and Supplementary Figure S5 exported.\n')

# PHASE 7 — AUDITED PROPOSITION 5: sufficient global single-peak criterion.
# D=L_Y>0; L_A=fbar*P/(AF*N^xi); C=gamma/beta.
# If gamma/beta <= 1+xi, Q'(u)<0 and H'(u)<0 on every connected,
# differentiable stationary branch (proof in Online Appendix I.5).
# A sign reversal of H at two interior points then certifies exactly
# one stationary output maximum on THAT connected branch.
# The former D>=N*B_N condition is NOT REQUIRED and fails on part of
# the reference branch. Theoretical proof is separate from grid checks.
prop5_diagnostic <- function(u,P,pp) {
  z <- robustness_state(u,P,pp)
  if (is.null(z)) return(c(N=NA,D=NA,LA=NA,H=NA,Qprime=NA,Hprime=NA,
                        Nprime=NA,old_margin=NA,new_slack=NA))
  n <- unname(z['Nstar']);dd <- unname(z['LY']);la <- unname(z['LA'])
  yy <- unname(z['Ystar'])
  BN <- pp$xi*la/n
  aa <- (pp$gamma/n+pp$beta*BN/dd)/(1-pp$alpha)
  bb <- pp$beta/((1-pp$alpha)*dd)
  gn <- -pp$rhoN*u/pp$Nbar-pp$chi*aa*yy
  gu <- pp$rhoN*(1-n/pp$Nbar)+pp$chi*bb*yy
  Nprime <- -gu/gn
  C <- pp$gamma/pp$beta
  Q <- (C*dd+pp$xi*la)/n
  Qprime <- -C/n+Nprime/n^2*(pp$xi*(C-pp$xi-1)*la-C*dd)
  H <- Q*(pp$Nbar-n)-u
  Hprime <- Qprime*(pp$Nbar-n)-Q*Nprime-1
  c(N=n,D=dd,LA=la,H=H,Qprime=Qprime,Hprime=Hprime,
    Nprime=Nprime,old_margin=dd-pp$xi*la,
    new_slack=1+pp$xi-C)
}
# Baseline scan: independently check all 1,203 stationary roots.
prop5_reference <- as.data.frame(t(vapply(phase4_scan$LN,
  function(u) prop5_diagnostic(u,P0,p),numeric(9))))
prop5_reference$u <- phase4_scan$LN
prop5_reference$admissible <- phase4_scan$admissible==1
stopifnot(nrow(prop5_reference)==1203,
 all(prop5_reference$new_slack>0),
 all(prop5_reference$Qprime<0),all(prop5_reference$Hprime<0),
 all(prop5_reference$Nprime>0),
 max(abs(prop5_reference$H[which.min(abs(prop5_reference$u-phase4_upeak))]))<1e-6)
write.csv(prop5_reference,file.path(outdir,'Proposition5_full_reference_branch.csv'),row.names=FALSE)
# Cross-check exact H sign with independently coded analytic output slope.
prop5_slope <- vapply(seq_len(nrow(phase4_scan)),function(i) {
 u <- phase4_scan$LN[i];z <- prop5_reference[i,]
 n <- z$N;d <- z$D;la <- z$LA
 bn <- p$xi*la/n;a <- (p$gamma/n+p$beta*bn/d)/(1-p$alpha)
 b <- p$beta/((1-p$alpha)*d)
 den <- p$rhoN*u/p$Nbar+p$chi*a*phase4_scan$Ystar[i]
 p$rhoN*b*z$H/(p$Nbar*den)
},numeric(1))
prop5_slope2 <- vapply(phase4_scan$LN,function(u) unname(phase4_slopes(u)['logYu']),numeric(1))
stopifnot(max(abs(prop5_slope-prop5_slope2))<1e-7)
# All 264 parameter configurations: evaluate H at peak +/- 0.005,
# check parameter slack and analytic Q',H' at the identified peak.
prop5_audit <- do.call(rbind,lapply(seq_len(nrow(robustness_table)), function(i) {
 row <- robustness_table[i,];pp <- p
 for(nm in c('rhoN','chi','xi','gamma','AF','AH','beta','Ncrit','zeta'))
   pp[[nm]] <- row[[nm]]
 up <- row$upeak; P <- row$P
 cen <- prop5_diagnostic(up,P,pp)
 lef <- prop5_diagnostic(up-0.005,P,pp)
 rig <- prop5_diagnostic(up+0.005,P,pp)
 data.frame(scenario=row$scenario,upeak=up,
  uniqueness_slack=unname(cen['new_slack']),
  old_state_margin_at_peak=unname(cen['old_margin']),
  H_at_peak=unname(cen['H']),
  H_left=unname(lef['H']),H_right=unname(rig['H']),
  Qprime_at_peak=unname(cen['Qprime']),
  Hprime_at_peak=unname(cen['Hprime']),
  correct_crossing=is.finite(lef['H'])&&is.finite(rig['H'])&&lef['H']>0&&rig['H']<0)
}))
stopifnot(nrow(prop5_audit)==264,
  all(is.finite(prop5_audit$uniqueness_slack)),
  all(prop5_audit$uniqueness_slack>=0),
  all(prop5_audit$correct_crossing),
  all(prop5_audit$Qprime_at_peak<0),
  all(prop5_audit$Hprime_at_peak<0),
  max(abs(prop5_audit$H_at_peak))<1e-5)
write.csv(prop5_audit,file.path(outdir,'Proposition5_uniqueness_audit_264.csv'),row.names=FALSE)
cat('PROPOSITION 5: analytic parameter sufficient condition verified in all',
  nrow(prop5_audit),'scenarios. Reference Hprime range:',
  range(prop5_reference$Hprime),'\n')
cat('Note: this is a conditional guarantee on a CONNECTED differentiable stationary branch, not across all possible technologies.\n')

# PHASE 8 — FINITE-HORIZON SPEED-LIMITED CONSERVATION (institutional sensitivity)
# Existing target u*(K,N) is phase3_feedback. Actual conserved area is a state.
# v = clip((u* - u)/tau, -nu, nu); tau = 1 normalized model time unit.
# The limiting 'instantaneous' case uses the original two-state feedback.
# A failed near-boundary simulation does NOT disprove existence of other policies.
# This is a diagnostic finite-horizon integration, NOT an invariant-set theorem.
phase8_tau <- 1.0
phase8_horizon <- 120
phase8_dt <- 0.025
phase8_cases <- list(
  interior=c(K=1.5,N=.8,u=.22),
  near_ecological_floor=c(K=2.5,N=.205,u=p$LN_min))
phase8_rates <- c(.005,.02,.10)
phase8_speed <- function(K,N,u,nu) {
  desired <- phase3_feedback(K,N)
  v <- min(nu,max(-nu,(desired-u)/phase8_tau))
  if (u<=p$LN_min && v<0) v <- 0
  if (u>=phase3_U(max(p$Ncrit,min(p$Nbar,N))) && v>0) v <- 0
  v
}
phase8_rhs <- function(t,z,nu) {
  K <- z[1];N <- z[2];u <- z[3]
  if(!all(is.finite(z)) || K<=0 || N<=0 || B_land(N,P0,p)-u<=0)
    return(rep(NA_real_,3))
  c(phase3_kdrift(K,N,u),phase3_udrift(K,N,u),
    phase8_speed(K,N,u,nu))
}
phase8_integrate <- function(start,nu=NA_real_,T=phase8_horizon,dt=phase8_dt) {
  instant <- is.na(nu)
  z <- if(instant) unname(start[c('K','N')]) else unname(start)
  t <- 0; status <- 'completed'
  records <- list()
  evaluate <- function(t,z) {
    if(instant){K<-z[1];N<-z[2];u<-phase3_feedback(K,N)}
    else {K<-z[1];N<-z[2];u<-z[3]}
    target<-phase3_feedback(K,N)
    c(time=t,K=K,N=N,u=u,LY=B_land(N,P0,p)-u,
      target=target,gap=abs(target-u))
  }
  records[[1]]<-evaluate(t,z)
  while(t<T-1e-12) {
    h<-min(dt,T-t)
    rhs <- if(instant) function(tt,x) phase3_rhs(tt,x) else function(tt,x) phase8_rhs(tt,x,nu)
    a<-rhs(t,z);b<-rhs(t+h/2,z+h*a/2)
    cc<-rhs(t+h/2,z+h*b/2);d<-rhs(t+h,z+h*cc)
    nextz<-z+h*(a+2*b+2*cc+d)/6
    if(any(!is.finite(c(a,b,cc,d,nextz)))) {
      status <- 'integration_or_territorial_failure';break
    }
    current<-evaluate(t,z); nxt<-evaluate(t+h,nextz)
    # Stop at the first detected boundary; linearly interpolate the crossing
    # solely for reporting. Neither economic state nor policy is clipped.
    margins0 <- c(ecological=current['N']-p$Ncrit,
                  market=current['LY']-phase3_eps,
                  land_floor=current['u']-p$LN_min,
                  upper_control=phase3_U(current['N'])-current['u'])
    margins1 <- c(ecological=nxt['N']-p$Ncrit,
                  market=nxt['LY']-phase3_eps,
                  land_floor=nxt['u']-p$LN_min,
                  upper_control=phase3_U(nxt['N'])-nxt['u'])
    cross <- which(margins1< -1e-8 & margins0>=-1e-8)
    if(length(cross)>0) {
      frac <- min(pmax(0,pmin(1,margins0[cross]/(margins0[cross]-margins1[cross]))))
      event_z <- z+frac*(nextz-z)
      t <- t+frac*h
      records[[length(records)+1]] <- evaluate(t,event_z)
      status <- paste0('boundary:',names(margins0)[cross[which.min(margins0[cross]/(margins0[cross]-margins1[cross]))]])
      break
    }
    t <- t+h;z<-nextz
    records[[length(records)+1]]<-nxt
  }
  path <- as.data.frame(do.call(rbind,records))
  list(summary=data.frame(initial_case='',rate=if(instant) 'instantaneous' else sprintf('%.3f',nu),
    status=status,t_end=tail(path$time,1),N_min=min(path$N),
    LY_min=min(path$LY),u_final=tail(path$u,1),
    max_abs_target_gap=max(path$gap),
    ecological_floor_respected=min(path$N)>=p$Ncrit-1e-7,
    market_buffer_respected=min(path$LY)>=phase3_eps-1e-7), path=path)
}
phase8_results <- list();phase8_paths <- list()
for (name in names(phase8_cases)) {
  for(rate in c(NA_real_,phase8_rates)) {
    z <- phase8_integrate(phase8_cases[[name]],nu=rate)
    z$summary$initial_case <- name
    z$path$initial_case <- name
    z$path$rate <- z$summary$rate
    phase8_results[[length(phase8_results)+1]] <- z$summary
    phase8_paths[[length(phase8_paths)+1]] <- z$path
  }
}
phase8_summary <- do.call(rbind,phase8_results)
phase8_allpaths <- do.call(rbind,phase8_paths)
write.csv(phase8_summary,file.path(outdir,'institutional_adjustment_rate_summary.csv'),row.names=FALSE)
write.csv(phase8_allpaths,file.path(outdir,'institutional_adjustment_rate_paths.csv'),row.names=FALSE)
stopifnot(nrow(phase8_summary)==8,
  all(phase8_summary$market_buffer_respected),
  sum(grepl('boundary:ecological',phase8_summary$status))>=1)
print(phase8_summary)
cat('PHASE 8: finite-horizon institutional adjustment sensitivity exported.\n')
