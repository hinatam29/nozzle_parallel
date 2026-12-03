
       subroutine pcount
       include 'subcom.inc'
      include 'opposed.inc'

       real vp(m),vq(m)
       real fe(m), fint(m)

       save nbad
       data nbad /0/


       xhol = 5.e-3 
c      yhol1 = 96.e-3
       yhol1 = 93.e-3
c      yhol2 = 95.e-3
       yhol2 = 92.e-3
c      xlen = 2.e-2   旧。geo.f と同じ値にすること（ノズル間隔）
c      xlen = 1.6e-2
       xlen = 3.7500e-02     ! 2026-12-01: 対向 xy、容器の半径
c      xlen = 50.e-3
       ylen = 1.e-1


       do 5 k=1, ip

       if( pout(k) .ne. 0. )then
       
       go to 6
       
       else

       rhol = 1027.
       pi = 4.*atan(1.)

       vp(k) = rhol*pi*dp(k)*dp(k)*dp(k)/6.

       eps0 = 8.8542e-12
       fs = 42.9e-3

       vq(k) = 8.*eps0*fs*dp(k)*dp(k)*dp(k)
       vq(k) = pi*sqrt( vq(k) )
       vq(k) = vq(k)/vp(k)
c      --- 2026-11-17: 帯電量を限界帯電量の 0.3 倍にする ---
       vq(k) = 0.3 * vq(k)
c      vq(k) = vq(k)/rhol


       gv = 9.8

c      --- 抗力は陰解法で安定化（小液滴で dt >> 緩和時間τ のため）---
c      抗力率 beta = |F_drag|/(質量*|u|)。非抗力の力は陽的に加える。
c      2026-11-10: 空気との相対速度の大きさ
       umag = sqrt( uxp(k)*uxp(k) + (uyp(k)+ugas)**2 )
       fmag = sqrt( fvisx(k)*fvisx(k) + fvisy(k)*fvisy(k) )
       if( umag .gt. 1.e-12 )then
          beta = fmag / ( vp(k)*umag )
       else
          beta = 0.
       end if

       uxp(k) = ( uxp(k)
     &          + dt*fer(k)
     &          + dt*vq(k)*ftxt(k)/4./pi/eps0 ) / ( 1.+dt*beta )

       uyp(k) = ( uyp(k)
     &          - dt*gv     ! 2026-12-01: 重力は下向き（元は + で上向きになっていた）
     &          - dt*beta*ugas
     &          + dt*fez(k)
     &          + dt*vq(k)*ftyt(k)/4./pi/eps0 ) / ( 1.+dt*beta )

c      --- 発散粒子の検出・隔離（1粒子の発散が全粒子へ伝播するのを防ぐ）---
c      粘性/電場/クーロンのどの力が原因かを最大20回だけ出力する
       vmag = sqrt( uxp(k)*uxp(k) + uyp(k)*uyp(k) )
       if( vmag.ne.vmag .or. vmag.gt.1.e4 )then
          if( nbad.lt.20 )then
          write(*,*) 'BADP k=',k,' istp=',istp,
     &      ' x=',xp(k),' y=',yp(k),
     &      ' vis=',-dt*fvisx(k)/vp(k),
     &      ' fer=',dt*fer(k),
     &      ' coul=',dt*vq(k)*ftxt(k)/4./pi/eps0
          end if
          nbad = nbad + 1
          uxp(k) = 0.
          uyp(k) = 0.
          xp(k)  = 0.
          yp(k)  = 0.
          pout(k) = 9.
       end if


c      fe(k) = sqrt( fer(k)*fer(k) + fez(k)*fez(k) )
c      fint(k) = vq(k)*sqrt(ftxt(k)*ftxt(k)+ftyt(k)*ftyt(k))/4./pi/eps0

c           if( fint(k) .eq. 0. )then
c            fcom(k) = 0.
c           else
c            fcom(k) = fe(k) / fint(k)
c           end if

       end if

 6     continue
 5     continue

c      write(*,*) xp(1),yp(1)
c      write(*,*) fvisx(1),fvisy(1)
c      write(*,*) fer(1),fez(1)
c      write(*,*) ftxt(1),ftyt(1)

       do 7 k=1, ip

c      --- reflect at left axis (x=0) ---
       if( xp(k) + dt*uxp(k) .lt. 0. )then
       uxp(k) = -uxp(k)
       end if

c      --- reflect at right mirror plane (x=xlen, nozzle 2) ---
c      2026-12-01: 対向 xy。右端は容器の壁（はね返さず、届いたら付着 pout = 5）

 7     continue


       do 8 k=1, ip

       if( pout(k) .ne. 0. )then

       go to 9

       else

c           if( xp(k) + dt*uxp(k) .lt. 0. )then
       
c           xp(k) = xp(k)
c           yp(k) = yp(k) + dt*uyp(k)

c           else 

            xp(k) = xp(k) + dt*uxp(k)
            yp(k) = yp(k) + dt*uyp(k)

c           end if

       end if

 9     continue
 8     continue       


       do 10 k=1, ip


c      ------ counter electrode ------

c      並列版: 対向電極は xhol ≤ xp ≤ xlen-xhol が固体(両側に穴)
c      旧: 未定義スカラー i,j を使用(単ノズル版から継承したバグ)
c      if( i .ge. ihol  .and.  j .ge. jhol2  .and.  j .le. jhol1 )then
c      2026-12-01: 対向 xy。リング（1 枚または 2 枚）に付着 pout = 1、ノズルに付着 pout = 3
       if( xp(k) .ge. xrin .and. xp(k) .le. xrout .and.
     &     ( ( yp(k) .ge. yr1lo .and. yp(k) .le. yr1hi ) .or.
     &       ( nring .eq. 2 .and.
     &         yp(k) .ge. yr2lo .and. yp(k) .le. yr2hi ) ) )then

       pout(k) = 1.
c      write(*,*) k

c      ------ out of area ------

       else if( xp(k) .le. xnozw .and.
     &   ( yp(k) .ge. ytip1 .or. yp(k) .le. ytip2 ) )then

       pout(k) = 3.

       else if( xp(k) .ge. 0.  .and.  yp(k) .ge. ylen )then  

       pout(k) = 2.
       xp(k) = xp(k)
       yp(k) = ylen

       else if( yp(k) .ge. 0.  .and.  xp(k) .ge. xlen )then

c      --- 2026-12-01: 対向 xy。右端は容器の壁：付着 ---
       pout(k) = 5.
       xp(k) = xlen
       yp(k) = yp(k)

       else if( xp(k) .ge. 0.  .and.  yp(k) .le. 0. )then

       pout(k) = 4.
       xp(k) = xp(k)
       yp(k) = 0.

c      ------ axial ------

c      else if( xp(k) .le. 1.e-7 ) then
c      else if( xp(k) .lt. 0. ) then

c      pout(k) = 1.

       else if( xp(k) .lt. 0. )then

       pout(k) = 0. 
       xp(k) = 0.
       yp(k) = yp(k)

       else
    
       pout(k) = 0.

       end if

 10    continue



c      ------ out of area ------

       do 20 k=1,ip

c      if( xp(k) .lt. 0. )then
c      write(*,*) k, dp(k), xp(k), yp(k)
c      end if

c      if( yp(k) .le. 0. )then
c      pout(k) = 1.
c      end if

c      if( xp(k) .ge. xlen )then
c      pout(k) = 1.
c      end if

 20    continue


       return 

       end



