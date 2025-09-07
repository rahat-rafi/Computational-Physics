c
c       This progrm just test Gaussian quadrature integration
c       The integral tested is
c
c       Int_(-/infty)^(\infty) exp(-x**2)dx = \sqrt(pi) /2
c
c
	integer i,j,k,l,m,ntrue,nint
	real*8 y,wy,arg,pi,roots(100),weights(100),sum
	Print *,'put in n points'
	read*,ntrue
	call pts_and_wts(ntrue,roots,weights)
	do k=1,ntrue
	   print *,roots(k),weights(k)
	enddo
	
	nint=ntrue
	pi=2.d0*dasin(1.d0)
	      sum=0.d0
	      do k=1,nint
		 arg=pi/4.d0*(roots(k)+1.d0)
	      y=dtan(arg)
	      wy=pi/4.d0/dcos(arg)/dcos(arg)*weights(k)
	      sum=sum+dexp(-y*y)*wy
	   enddo
	   print*,'sum sqrt(pi)',sum,dsqrt(pi)/2.d0
	   end
c********************************************************************
c
c       This routines calculate the Standard points and standard weights
c       for Gaussian quadrature.
c       It take in an integer N=ntrue for the number of Gauss points you want to use.
c       The standards points are the roots of P_N(x). i.e. the roots of the Legendre
c       polynomial of order N. There will be N number of roots.
c       They are stored in the array ROOTS(100). The roots are found by using mid-point
c       method. The roots agree with roots from Abrahamowitz and Stegun to the last 3 digits.
c       The weights are found by the formula
c
c       W(i)= 2./[1-x(i)**2]/[ P'_N(x_i)]**2
c
c       P'_N(x_i) is the derivative of P_N(x) evaluated at x(i)
c
c       P'_N(x)= N*[ P_(N-1)(x) - x* P_N(x)]/[1-x(i)**2]
c
c       The weights are stored in the array WEIGHTS(100)
c
c
c
c
	subroutine pts_and_wts(ntrue,roots,weights)
	integer i,j,k,l,m,n,norder,ntrue,s,nhalf,nint
	real*8 delta,xs,xe,xa,xb,fofxa,fofxb,Root,factor,fnm1,pnprime
	real*8 Roots(100),p(100),zza,zzb,yy,wi,y,sum,weights(100),fofy,z
	real*8 pi,arg
	pi=2.d0*dasin(1.d0)
c	print *,'put in xs and xe'
c	read *,xs,xe
c	print *,'put in n the order of Pn(x)'
c	read *,ntrue
	norder=ntrue+1
	i=1
	xs=0.d0
	xe=1.d0
	xa=xs
	delta=0.0001d0
	xb=xa+delta
c       
	Do while (xb.lt.xe)
	   call pnofx(norder,xa,p)
	   zza=p(norder)
c       functionf(xa,fofxa) is subroutine in roots-so.f program( I calculated
c	between two points)  
	   call pnofx(norder,xb,p)
	   zzb=p(norder)
        if (zza.lt.0.d0.and.zzb.gt.0.d0)then
        call midpoint(norder,xa,xb,Root)
        Roots(i)=Root
        i=i+1
	xa=root+delta
	xb=xa+delta
c	
        else if (zza.gt.0.d0.and.zzb.lt.0.d0)then
        call midpoint(norder,xb,xa,Root)	
        Roots(i)=Root
        i=i+1
	xa=root+delta
	xb=xa+delta
        else
        xa=xb
        xb=xa+delta
        end if
c
        end do
c
	nhalf=ntrue/2
c        Do j=1,nhalf
c        Print *,'Roots(i)',Roots(j)
c        end do
c
c       Now make it NTRUE points. I.E get the other half of the roots
c       from -1 to 0
c
	do j=1,nhalf
	   roots(nhalf+j)=-roots(j)
	enddo
c
c       check
c	do k=1,ntrue
c	   print *,roots(k)
c	   enddo
c
c       Now find Weights
c
	   do k=1,nhalf
	      root=roots(k)
	      call pnofx(norder,root,p)
	      factor=1.d0-root**2
	      fnm1=dfloat(norder-1)
	      pnprime=fnm1*(p(norder-1)-root*p(norder))/factor
	      weights(k)=2.d0/factor/pnprime**2
	      weights(k+nhalf)=weights(k)
	   enddo
c
	   do k=1,2*nhalf
c	      print*,roots(k),weights(k)
	      enddo
c	      
c	      nint=2*nhalf
c	      sum=0.d0
c	      do k=1,nint
c		 arg=pi/4.d0*(roots(k)+1.d0)
c	      y=dtan(arg)
c	      wy=pi/4.d0/dcos(arg)/dcos(arg)*weights(k)
c	      sum=sum+dexp(-y*y)*wy
c	   enddo
c	   print*,'sum sqrt(pi)',sum,dsqrt(pi)/2.d0
	      
c
c
c
	end
c************************************************** 
      subroutine midpoint(norder,xn,xp,xm)     
      integer i,j,k,m,norder
      real*8 xn,xp,xm,fofxm,diff,tol,p(100)
c       In this program,xn is smallar than xp.The value of the function
c	is negative at xn and positive at xp.
c     print *,'put in xn and xp'
c       read *,xn,xp
      xm=(xn+xp)/2.d0
      diff=xp-xn
      tol=1.d-14
	call pnofx(norder,xm,p)
	fofxm=p(norder)
      do while (dabs(diff).gt.tol)
         if(fofxm.gt.0.d0)then
         xp=xm
         xm=(xn+xp)/2.d0
c         print *,'fofxm gt zero case xm=',xm
         call pnofx(norder,xm,p)
	 fofxm=p(norder)
         diff=xp-xn
          else if (fofxm.lt.0.d0)then
             xn=xm
             xm=(xn+xp)/2.d0
c             print *,'fofxm lt zero case xm=',xm
             call pnofx(norder,xm,p)
	     fofxm=p(norder)
             diff=xp-xn
          else
             exit
          end if
       end do
c       print *,'xm, twopi, fofxm',xm,twopi,fofxm
       return
       end         
c*************************************************************
	 subroutine functionf(x,fofx)
      real*8 x,fofx
c     fofx=x-1
      fofx=dsin(x)
      return
      end
c************************************************************
      subroutine pnofx(n,x,p) 
	integer n,m
	Real*8 x,p(100)
	real*8 f2mm1,fmm1,fm
c     Print *,'Put in x'
c     Read *,x
c     Print *,'Put in N'
c     Read *,N
      p(1)=1.d0
      p(2)=x
c
	Do m=2,n
	   f2mm1=dfloat(2*M-1)
	   fmm1=dfloat(m-1)
	   fm=dfloat(m)
	   p(m+1)=(f2mm1*x*p(m)-fmm1*p(m-1))/fm
      end do
c      print *,'p',n,'=',p(n+1)
      return
      end
