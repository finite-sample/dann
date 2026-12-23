C Output from Public domain Ratfor, version 1.01
      subroutine dann(n,p,x,y,class,x0,cv,ntest,predict,kmetric,kn,iter,
     *fullw,scalar, epsilon,neps,which,dist,covw,covmin,means,weight,uni
     *f,scratch)
      implicit double precision (a-h,o-z)
      logical fullw,singul,cv,scalar
      real unif(ntest),tie_draw
      integer n, ntest, p, class, kmetric,kn, which(n), y(n),iter, neps,
     *predict(ntest,neps)
      double precision x(n,p), weight(n), means(class,p),
     *dist(max(n,p)),
     *scratch(n+3*p+2*p*merge(p,1,fullw)),
     *x0(p,*),covw(p,merge(p,1,fullw))
      double precision epsilon(neps), fit_eps,covmin, cvmax
      integer matrix_size
      matrix_size=size(covw)
      test=0d0
      cvmax=sqrt(huge(1d0)/2d0)
      do23000 i=1,ntest
      if(cv)then
      itest=1
      icv=i 
      else
      itest=i
      icv=0 
      endif
      do23004 ieps=1,neps
C A single pass shares a neighborhood. Later passes depend on epsilon.
      if(ieps.eq.1.or.iter.gt.1)then
      fit_eps=epsilon(ieps)
      if(iter.eq.1) fit_eps=0d0
      call nndist(n,p,class,kmetric,x,x0(1,itest),icv,y,iter,
     * fullw,scalar,fit_eps,which,dist,covw,covmin,means,
     * weight,scratch,scratch(p+1),
     * scratch(matrix_size+p+1),scratch(2*matrix_size+p+1))
      endif
      if(iter.eq.1)then
      scratch(1:n)=sqrt(weight+epsilon(ieps)*dist(1:n))
      else
      scratch(1:n)=sqrt(weight)
      endif
      if(cv) scratch(icv)=cvmax
C The voting routine updates its random draw when breaking ties.
      tie_draw=unif(i)
      call knn(kn,n,1,1,scratch,y,test,predict(i,ieps),tie_draw,d)
23004 continue
23005 continue
23000 continue
23001 continue
      return
      end
