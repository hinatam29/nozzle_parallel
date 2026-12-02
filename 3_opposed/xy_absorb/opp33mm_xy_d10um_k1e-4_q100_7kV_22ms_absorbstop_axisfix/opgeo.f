
      integer function inring(i,j)
c     --- 2026-12-01: 格子点 (i,j) がリングの中なら 1 ---
      include 'subcom.inc'
      include 'opposed.inc'
      xx = x(i,j)
      yy = y(i,j)
      inring = 0
      if( xx .ge. xrin-1.e-9 .and. xx .le. xrout+1.e-9 )then
        if( yy .ge. yr1lo-1.e-9 .and. yy .le. yr1hi+1.e-9 ) inring = 1
        if( nring .eq. 2 .and.
     &      yy .ge. yr2lo-1.e-9 .and. yy .le. yr2hi+1.e-9 ) inring = 1
      end if
      return
      end

      integer function innoz(i,j)
c     --- 2026-12-01: 格子点 (i,j) がノズル（上下 2 本）の中なら 1 ---
      include 'subcom.inc'
      include 'opposed.inc'
      innoz = 0
      if( x(i,j) .le. xnozw+1.e-9 .and.
     &    ( y(i,j) .ge. ytip1-1.e-9 .or. y(i,j) .le. ytip2+1.e-9 ) )
     &   innoz = 1
      return
      end
