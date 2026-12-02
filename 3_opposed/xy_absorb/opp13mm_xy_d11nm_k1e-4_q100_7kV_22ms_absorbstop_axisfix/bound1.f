
      subroutine bound1
      include 'subcom.inc'


c     --- right side ---

      do 100  j=1, ny

      cg(nx,j) = -cg(nx-1,j)

c     ux0(nx-1,j) = ux0(nx-2,j)
c     ux_sx(nx-1,j) = ux_sx(nx-2,j)
c     ux_sy(nx-1,j) = ux_sy(nx-2,j)

 100  continue      

c     --- left side ---

      do 200 j=1, ny-1

c     cg(1,j) = cg(2,j)

c     ux0(1,j) = ux0(2,j)
c     ux_sx(1,j) = ux_sx(2,j)
c     ux_sy(1,j) = ux_sy(2,j)

 200  continue

c     --- top ---

      do 300 i=1, nx-1

      cg(i,ny) = -cg(i,ny-1)

c     ux0(i,ny-1) = ux0(i,ny-2)
c     ux_sx(i,ny-1) = ux_sx(i,ny-2)
c     ux_sy(i,ny-1) = ux_sy(i,ny-2)

 300  continue

c     --- bottom ---

      do 400 i=1, nx-1

      cg(i,0) = -cg(i,1)

c     ux0(i,1) = ux0(i,2)
c     ux_sx(i,1) = ux_sx(i,2)
c     ux_sy(i,1) = ux_sy(i,2)

 400  continue

c     --- side nozzle ---

c     2026-12-01: 対向 xy。ノズル・電極のまわりは diffusion1.f で壁として扱う


      end



