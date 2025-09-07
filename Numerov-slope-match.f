      implicit double precision (a-h,o-z)
c
c     This program solves Schrodinger equation for a given V(r)
c     It finds the eigen value and normalized wavefunction
c     For your choice of V(r), you need to find your own classical turning point
c     In this program harmonic oscillator is used as an example.
c     If you have more than one potential you might need to solve
c     the roots of a polynomial to find the classical turning point.
c
      dimension r(10000),g(10000),v(10000),veff(10000),U(10000)
      dimension bu(10000),bu1(10000)
      hbar=1.d0
      hbar2=hbar*hbar
      c=1.d0
      fm=1.d0
      omega=1.d0
      omega2=omega*omega
      h=0.002
      h2=h*h
      print *,'Put in E'
      read *,e
      print *,'Put in ntotal'
      read *,ntotal
      fk=dsqrt(2.d0*fm*e/hbar2)
c
c     Find classical turning point for
c     3-dimensional harmonic oscillator  V(r) = (1/2)m w^2 r^2
c
      classtpt=dsqrt(2.d0*E/fm/omega2)

c
c     Prepare g(r) functions for forward integration
c     Note: if  L=/= 0 m then you will have L(L+1)/r^2 term
c     in Veff(r). Figure it out your self.
c
      do i=1,ntotal
         r(i)=dfloat(i)*h
         r2=r(i)*r(i)
         v(i)=1.d0/2.d0*fm*omega2*r2
         veff(i)=v(i)
         g(i)=2.d0*fm/hbar2*(e-veff(i))
      enddo
c
c     Following is the grid point where the classical turning point is
c     ie.  r(iclasstpt)=classtpt   (approximately; that's all we need)
c
      iclasstpt=int(classtpt/h)
      print *,'iclasstpt and r(iclasstpt)=', iclasstpt,r(iclasstpt)
c
c     For small r,  neglect the potential term (for l=0)
c     and solve analytically and find the first two u(r)
c
      u(1)=dsin(fk*r(1))
      u(2)=dsin(fk*r(2))
c     
c
      do i=2,ntotal
         fact1=1.d0-5.d0*h2/12.d0*g(i)
         fact2=1.d0+h2/12.d0*g(i-1)
         fact3=1.d0+h2/12.d0*g(i+1)
         u(i+1)=(2.d0*u(i)*fact1-u(i-1)*fact2)/fact3
      enddo
c
      do i=1,ntotal
         write(10,*)r(i),u(i)
      enddo
c
      zero=1.d-12
      do i=1,ntotal
         j=ntotal-(i-1)
         r(j)=dfloat(j)*h
         r2=r(j)*r(j)
         v(j)=1.d0/2.d0*fm*omega2*r2
         veff(j)=v(j)
         g(j)=2.d0*fm/hbar2*(e-veff(j))
      enddo

      
      bu(ntotal)=dexp(-fm*omega/hbar/2.d0*r(ntotal)*r(ntotal))
      bu(ntotal-1)=dexp(-fm*omega/hbar/2.d0*r(ntotal-1)*r(ntotal-1))
      
      do i=1,ntotal-2
         j=ntotal-i
         fact1=1.d0-5.d0*h2/12.d0*g(j)
         fact2=1.d0+h2/12.d0*g(j-1)
         fact3=1.d0+h2/12.d0*g(j+1)
         bu(j-1)=(2.d0*bu(j)*fact1-bu(j+1)*fact3)/fact2
      enddo
c
      ratio=u(iclasstpt)/bu(iclasstpt)
      print *,'ratio=',ratio
c
c     Now we make the wave functions continuous at r(iclasstpt)
c     The scaled backward wave function is called bu1(i)
c
      do i=1,ntotal
         bu1(i)=bu(i)*ratio
         write(12,*)r(i),bu1(i)
      enddo
c
c     Find the slope (1 st derivative) at r(iclasstpt)
c     use 5 point formula. Find the derivitive at the middle point
c     From table 25.2  Abramowitz and Stegun page 914
c
      factor=1.d0/24.d0/h
      sum=2.d0*u(iclasstpt-2)-16.d0*u(iclasstpt-1)+
     $16.d0*u(iclasstpt+1)-2.d0*u(iclasstpt+2)
      slope=factor*sum
      sumb=2.d0*bu1(iclasstpt-2)-16.d0*bu1(iclasstpt-1)+
     $     16.d0*bu1(iclasstpt+1)-2.d0*bu1(iclasstpt+2)
      slopeb=factor*sumb
      per_diff=(dabs(slope)-dabs(slopeb))/dabs(slope)*100.
       print *,'percent difference=',per_diff
      stop
      end
      
         
