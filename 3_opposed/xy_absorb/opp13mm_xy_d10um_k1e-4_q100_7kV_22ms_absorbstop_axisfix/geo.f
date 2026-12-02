
      subroutine geo
      include 'subcom.inc'
      include 'opposed.inc'

c     xlen = 0.165e-3 
c     xlen = 1.e-1     旧: ノズル間隔 10cm
c     平面2次元では 領域幅 = ノズル間隔。16mm に変更（実験と同条件）。
c     xlen = 1.6e-2
      xlen = 3.7500e-02     ! 2026-12-01: 対向 xy、容器の半径
c     xlen = 50.e-3
c     xlen = 20.e-3 
c     ylen = 1.43e-3
c     ylen = 0.53e-3
      ylen = 1.e-1
c     dx = xlen/real(nx)   ! 旧: 電位を解く格子点 i=1〜nx-1 の右端が x = xlen - 2*dx に
c                          なり、右のノズル（x = xlen）が電位の右端から 2 マスずれていた
c     --- 修正(2026-10-20): 電位の格子点 i = 1〜nx-1 が x = 0〜xlen ちょうどになるように ---
      dx = xlen/real(nx-2)
      dy = ylen/real(ny)

      xnoz = 0.4e-3
c     xnoz = 1.e-3
      ynoz = ylen - ytip1   ! 2026-12-01: 上のノズルの先端
c     ynoz = 1.5e-3
      xhol = xrin
c     yhol1 = 96.e-3
      yhol1 = yr1hi
c     yhol2 = 95.e-3
      yhol2 = yr1lo

      do 50 j=1, ny-1
      do 50 i=1, nx-1
        ijk = (i-1)*(ny-1)+j
        jj(i,j) = ijk
50    continue

c     do 55 i=1, nx
c     do 55 j=1, ny
c       jj(i,j) = ijk
c       write(*,*) i,j, ijk
c55    continue

c     open(10,file='./grid79.dat',status='old')

      do 100 j=1, ny
      do 100 i=1, nx
c     do 100 j=1, ny
c       read(10,*) x(i,j), y(i,j)
c       x(i,j) = 0.5*x(i,j)
c       y(i,j) = 0.37*y(i,j)
        x(i,j) = 1.e-15 + dx*(i-1)
        y(i,j) = 0. + dy*(j-1)
 100   continue

      do 120 j=1, ny
        x(0,j) = x(1,j) - (x(2,j)-x(1,j))
        y(0,j) = y(1,j) - (y(2,j)-y(1,j))
        x(nx+1,j) = x(nx,j) + (x(nx,j)-x(nx-1,j))
        y(nx+1,j) = y(nx,j) + (y(nx,j)-y(nx-1,j))
120   continue

      do 130 i=1, nx
        x(i,0) = x(i,1) - (x(i,2)-x(i,1))
        y(i,0) = y(i,1) - (y(i,2)-y(i,1))
        x(i,ny+1) = x(i,ny) + (x(i,ny)-x(i,ny-1))
        y(i,ny+1) = y(i,ny) + (y(i,ny)-y(i,ny-1))
130   continue

      do 300 i=0, nx
      do 300 j=0, ny+1
        sdx(i,j) = x(i+1,j)-x(i,j) 
c       sdx(i,j) = x(i,j)-x(i-1,j) 
c       sdx(i,j) = x(1,j)-x(0,j) 
c       write(*,*) x(i+1,j)-x(i,j)-sdx(i,j)
 300   continue

      do 305 i=1, nx
      do 305 j=1, ny-1
        sdx1(i,j) = 0.5*(x(i+1,j)+x(i-1,j))
 305   continue

      do 400 i=0, nx+1
      do 400 j=0, ny
        sdy(i,j) = y(i,j+1)-y(i,j)
c       sdy(i,j) = y(i,2)-y(i,1) 
c       write(*,*) y(i,j+1)-y(i,j), sdy(i,j)
400   continue

      do 405 i=1, nx-1
      do 405 j=1, ny
       sdy1(i,j) = 0.5*(y(i,j+1)+y(i,j-1))
405   continue

      do 500 j=0, ny+1
       sdx(nx+1,j) = x(nx+1,j)-x(nx,j)
500   continue

      do 600 i=0, nx+1
       sdy(i,ny+1) = y(i,ny+1)-y(i,ny)
600   continue

      do 700 i=1, nx
        if( x(i,1) .lt. xnoz ) then
            inoz = i-1
        end if
 700   continue

      do 800 j=1, ny
        if( y(1,j) .lt. ylen-ynoz) then
            jnoz = j
         end if
 800   continue

      do 900 i=1, nx
        if( x(i,1) .lt. xhol )then
            ihol = i-1
        end if
 900   continue

      do 1000 j=1, ny
        if( y(nx,j) .lt. yhol1 )then
            jhol1 = j-1
        end if
 1000  continue

      do 1100 j=1, ny
        if( y(nx,j) .lt. yhol2 )then
            jhol2 = j
        end if
 1100  continue


c     --- v3 (2026-10-22): ノズルと電極の端を一番近い格子点に合わせる ---
c     旧: ノズル先端 98.8 mm、電極 91.8〜92.6 mm と 0.2 mm 下にずれていた
c     格子点 i の座標は x = (i-1)*dx、j の座標は y = (j-1)*dy
      inoz  = nint( xnoz/dx ) + 1
      jnoz  = nint( (ylen-ynoz)/dy ) + 1
      ihol  = nint( xhol/dx ) + 1
      jhol1 = nint( yhol1/dy ) + 1
      jhol2 = nint( yhol2/dy ) + 1
      write(*,*) 'v3 nozzle tip y=', y(1,jnoz),
     &           ' half-width x=', x(inoz,1)
      write(*,*) 'v3 electrode y=', y(1,jhol2), '-', y(1,jhol1),
     &           ' x from ', x(ihol,1)

c     --- 2nd nozzle (mirror image at right boundary, x=xlen) ---
c     right nozzle inner edge : mirror of left nozzle (i=1..inoz)
c     about the right boundary i=nx-1  ->  i=inoz2..nx-1
      inoz2 = nx - inoz
c     right hole of counter electrode : mirror of left hole (i<ihol)
      ihol2 = nint( xrout/dx ) + 1
      write(*,*) 'opposed tips y=', ytip1, ytip2, ' rings=', nring,
     &  yr1lo, yr1hi, yr2lo, yr2hi, ' x=', xrin, xrout, ' wall=', xlen

c     write(*,*) inoz,jnoz,ihol,jhol1,jhol2

      write(*,*) 'nozzle1: ', x(inoz,ny)
      write(*,*) 'nozzle2 (mirror): ', x(inoz2,ny)
      write(*,*) 'counter electrode: ', x(ihol,jhol1)
      write(*,*) 'electrode right hole: ', x(ihol2,jhol1)

      return
      end

