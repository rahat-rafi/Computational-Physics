      implicit double precision (a-h,o-z)
      dimension r(10000),g(10000),v(10000),veff(10000),U(10000)
      hbarc=0.197
      hbarc2=hbarc*hbarc
      c=1.d0
      fm1=1.3
      fm2=1.3
      fm=fm1*fm2/(fm1+fm2)
      fk=0.2
      h=0.01
      h2=h*h
      print *,'Put in E'
      read *,e
      fkss=dsqrt(2.d0*fm*e/hbarc2)

      do i=1,400
         r(i)=dfloat(i)*h
         r2=r(i)*r(i)
         v(i)=2.*fm/hbarc2*fk*r(i)
         g(i)=2*fm/hbarc2*e-v(i)
         write(11,*)r(i),v(i)
      enddo
      u(1)=0.
      u(2)=dsin(fkss*r(2))
c      u(1)=fk*r(1)
c      u(2)=fk*r(2)
c
      do i=2,400
         fact1=1.d0-5.d0*h2/12.d0*g(i)
         fact2=1.d0+h2/12.d0*g(i-1)
         fact3=1.d0+h2/12.d0*g(i+1)
         u(i+1)=(2.d0*u(i)*fact1-u(i-1)*fact2)/fact3
      enddo
c
      do i=1,400
         write(10,*)r(i),u(i)
      enddo
      stop
      end
      
         
