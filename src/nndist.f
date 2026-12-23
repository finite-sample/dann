C Output from Public domain Ratfor, version 1.01
      subroutine nndist(n,p,class,kmetric,x,x0,cv,y,iter,fullw,scalar,ep
     *silon,which, dist,covw,covmin,means,weight,values,vectors,scramat,
     *scratch)
      implicit double precision (a-h,o-z)
      logical fullw,singul,scalar
      integer n, p, class, kmetric, which(n), y(n), iter, neps, cv
      double precision x(n,p), weight(n), means(class,p),dist(n),x0(p),c
     *ovw(p,merge(p,1,fullw)),values(p),scratch(n+2*p)
      double precision vectors(p,merge(p,1,fullw)),
     *scramat(p,merge(p,1,fullw))
      double precision epsilon, cvmax
      integer niter,k
      double precision covmin
      cvmax=huge(1d0)
      if(cv.gt.0)then
      do23002 j=1,p 
      x0(j)=x(cv,j)
23002 continue
23003 continue
      endif
      niter=iter
      do23004 i=1,n
      weight(i)=0d0
      do23006 j=1,p
      weight(i)=weight(i)+(x(i,j)-x0(j))**2
23006 continue
23007 continue
23004 continue
23005 continue
23010 if(niter.gt.0)then
      do23012 i=1,n 
      which(i)=i
23012 continue
23013 continue
C Recomputed distances reset the held-out row to zero each pass.
      if(cv.gt.0) weight(cv)=cvmax
      call sortdi(weight,n,which,1,n)
      call tricube_weights(weight,kmetric)
      call withmean(n,p,class,x,y,kmetric,weight,which,covw,fullw,scalar
     *,singul, means,scratch,dist)
      if(scalar)then
      fullw=.false.
      endif
      if(.not.fullw)then
      do23024 j=1,p
      if(covw(j,1).lt.covmin)then
      covw(j,1)=covmin
      endif
23024 continue
23025 continue
      do23028 i=1,n
      dist(i)=0d0

      do23030 j=1,p
      dist(i)=dist(i)+ ((x(i,j)-x0(j))**2)/covw(j,1)
23030 continue
23031 continue
      do23032 k=1,class
      scratch(k)=0d0
23032 continue
23033 continue
      do23034 j=1,p
      dd=(x(i,j)-x0(j))/covw(j,1)
      do23036 k=1,class
      scratch(k)=scratch(k)+means(k,j)*dd
23036 continue
23037 continue
23034 continue
23035 continue
      weight(i)=0d0
      do23038 k=1,class
      weight(i)=weight(i)+scratch(k)**2
23038 continue
23039 continue
      weight(i)=weight(i)+epsilon*dist(i)
23028 continue
23029 continue
      else
      imatz=1
      call rs(p,p,covw,values,imatz,vectors,scratch(1),scratch(p+1),ierr
     *)
      do23040 j=1,p
      if(values(j).lt.covmin)then
      values(j)=covmin
      endif
23040 continue
23041 continue
      do23044 i=1,n
      dist(i)=0d0

      do23046 j=1,p
      dutx=0d0
      do23048 k=1,p
      dutx=dutx+vectors(k,j)*(x(i,k)-x0(k))
23048 continue
23049 continue
      dist(i)=dist(i)+dutx*dutx/values(j)
23046 continue
23047 continue
23044 continue
23045 continue
      do23050 j=1,p
      do23052 k=1,p
      dd=0d0
      do23054 jj=1,p
      dd=dd+vectors(j,jj)*vectors(k,jj)/values(jj)
23054 continue
23055 continue
      scramat(j,k)=dd
23052 continue
23053 continue
23050 continue
23051 continue
C Class projections have class rows. The eigenvector array has p.
      block
      double precision projected(class,p),scores(class)
      projected=matmul(means,scramat)
      do i=1,n
      scores=matmul(projected,x(i,:)-x0)
      weight(i)=dot_product(scores,scores)+epsilon*dist(i)
      end do
      end block
      endif
      niter=niter-1
      goto 23010
      endif
23011 continue
      return
      end

      subroutine tricube_weights(distance,k)
      implicit none
      integer k,i
      double precision distance(k),radius_squared,ratio
C Sorted squared distances are replaced by local fitting weights.
      radius_squared=distance(k)
      if(radius_squared.gt.0d0)then
         do i=1,k
            ratio=sqrt(distance(i)/radius_squared)
            distance(i)=(1d0-ratio**3)**3
         end do
C The nearest point has the largest weight. If it is zero,
C every selected point lies at the cutoff, including when k=1.
         if(distance(1).gt.0d0)return
      endif
      distance=1d0
      end
