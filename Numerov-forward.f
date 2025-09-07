      implicit double precision (a-h,o-z)
      dimension r(10000),g(10000),v(10000),veff(10000),U(10000)
      hbar=1.d0
      hbar2=hbar*hbar
      c=1.d0
      fm=1.d0
      omega=1.d0
      omega2=omega*omega
      h=0.005
      h2=h*h
      print *,'Put in E'
      read *,e
      fk=dsqrt(2.d0*fm*e/hbar2)

      do i=1,1000
         r(i)=dfloat(i)*h
         r2=r(i)*r(i)
         v(i)=1.d0/2.d0*fm*omega2*r2
         veff(i)=v(i)
         g(i)=2.d0*fm/hbar2*(e-veff(i))
         write(11,*)r(i),v(i)
      enddo
      u(1)=dsin(fk*r(1))
      u(2)=dsin(fk*r(2))
c      u(1)=fk*r(1)
c      u(2)=fk*r(2)
c
      do i=2,1000
         fact1=1.d0-5.d0*h2/12.d0*g(i)
         fact2=1.d0+h2/12.d0*g(i-1)
         fact3=1.d0+h2/12.d0*g(i+1)
         u(i+1)=(2.d0*u(i)*fact1-u(i-1)*fact2)/fact3
      enddo
c
      do i=1,800
         write(10,*)r(i),u(i)
      enddo
      stop
      end
      
         
