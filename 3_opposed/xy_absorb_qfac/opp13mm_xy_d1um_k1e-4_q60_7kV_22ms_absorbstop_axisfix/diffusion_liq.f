
       subroutine diffusion_liq
       include 'subcom.inc'

       
       real inex(m), jnex(m)
       real vp(m), sp(m)
       real l1(m), l2(m), l3(m), l4(m)
c      real clt(1000), cltmx(1000)
c      real cl(1000), clt(1000), cltmx(1000)

c      kk = 0.5
c      kk = 1.6

       rhol = 1027.
       pi = 4.*atan(1.)


c      ------ particle position search ------


       do 10 k=1, ip

       do 11 i=1, nx-1

       if( x(i,1) .gt. xp(k) )then
         inex(k) = i-1
         go to 12
       end if

 11    continue
 12    continue


       do 13 j=1, ny-1

       if( y(1,j) .gt. yp(k) )then
         jnex(k) = j-1
         go to 14
       end if

 13    continue
 14    continue

c      両端で有効な内部セルに収める（左右対称化。左端 inex=0 の無効参照を防ぐ）
       if( inex(k) .lt. 1. ) inex(k) = 1.
       if( inex(k) .gt. nx-2 ) inex(k) = nx-2
       if( jnex(k) .lt. 1. ) jnex(k) = 1.
       if( jnex(k) .gt. ny-2 ) jnex(k) = ny-2

 10    continue


c      ------ closest lattice search ------

       do 20 k=1, ip

       l1(k) = sqrt( (xp(k)-x(inex(k),jnex(k)))
     &              *(xp(k)-x(inex(k),jnex(k)))
     &              +(yp(k)-y(inex(k),jnex(k)))
     &              *(yp(k)-y(inex(k),jnex(k))) )

       l2(k) = sqrt( (x(inex(k)+1,jnex(k))-xp(k))
     &              *(x(inex(k)+1,jnex(k))-xp(k))
     &              +(yp(k)-y(inex(k)+1,jnex(k)))
     &              *(yp(k)-y(inex(k)+1,jnex(k))) )

       l3(k) = sqrt( (x(inex(k)+1,jnex(k)+1)-xp(k))
     &              *(x(inex(k)+1,jnex(k)+1)-xp(k))
     &              +(y(inex(k)+1,jnex(k)+1)-yp(k))
     &              *(y(inex(k)+1,jnex(k)+1)-yp(k)) )

       l4(k) = sqrt( (xp(k)-x(inex(k),jnex(k)+1))
     &              *(xp(k)-x(inex(k),jnex(k)+1))
     &              +(y(inex(k),jnex(k)+1)-yp(k))
     &              *(y(inex(k),jnex(k)+1)-yp(k)) )

       
c      ------ concentration interpolation ------

       sp(k) = pi*dp(k)*dp(k)
c      sp(k) = pi*dp(k)*dp(k)/4.
       vp(k) = pi*dp(k)*dp(k)*dp(k)/6.

c      --- 2026-11-18: 電極などに付着した液滴は二酸化炭素を吸収しない ---
       if( pout(k) .ne. 0. ) go to 24
       if( clt(k) .gt. cltmx(k) )then 
         go to 24
       end if

c      abco2 = 1.e-2
c      abco2 = 1.e-12
c      abco2 = 1.e-20
c      abco2 = 1.e-21
c      abco2 = 1.e-25    ! 旧: 川谷さんの値（実験と約20桁合わない）
c      --- 吸収係数 = 総括物質移動係数 kc [m/s] ---
c      首藤ら（マイクロ流路内気液二相流によるイオン液体の CO2 吸収特性評価）
c      の kc = 4〜15 ×10^-5 m/s の平均値。液滴中の濃度が飽和より十分低い
c      ときは、同論文の式(9) Γ = kc/H (Cst - Cl) は Γ = kc*Cg と同じ形になる。
       abco2 = 1.0e-4

       if( l1(k) .le. l2(k)  .and.  l1(k) .le. l4(k) )then
c        cl(k) = cl(k) + dt*abco2*cg(inex(k),jnex(k))*sp(k)/vp(k)
         clt(k) = clt(k) + dt*abco2*cg(inex(k),jnex(k))*sp(k)/vp(k)
         go to 22
       end if

       if( l2(k) .le. l1(k)  .and.  l2(k) .le. l3(k) )then
c        cl(k) = cl(k) + dt*abco2*cg(inex(k)+1,jnex(k))*sp(k)/vp(k)
         clt(k) = clt(k) + dt*abco2*cg(inex(k)+1,jnex(k))*sp(k)/vp(k)
         go to 22
       end if

       if( l3(k) .lt. l4(k)  .and.  l3(k) .lt. l2(k) )then
c        cl(k) = cl(k) + dt*abco2*cg(inex(k)+1,jnex(k)+1)*sp(k)/vp(k)
         clt(k) =clt(k) + dt*abco2*cg(inex(k)+1,jnex(k)+1)*sp(k)/vp(k)
         go to 22
       end if

       if( l4(k) .lt. l3(k)  .and.  l4(k) .lt. l1(k) )then
c        cl(k) = cl(k) + dt*abco2*cg(inex(k),jnex(k)+1)*sp(k)/vp(k)
         clt(k) = clt(k) + dt*abco2*cg(inex(k),jnex(k)+1)*sp(k)/vp(k)
         go to 22
       end if

 22    continue

c      write(*,*) clt(k)
 24    continue
 
 20    continue

c      cltotal = 0.

       do 30 k=1, ip

c      cltotal = cltotal + clt(k)

30     continue

c      write(*,*) clt(1), clt(2)
       
c      write(*,*) 'co2 total absorption',cltotal

       call bound1

       return 

       end



