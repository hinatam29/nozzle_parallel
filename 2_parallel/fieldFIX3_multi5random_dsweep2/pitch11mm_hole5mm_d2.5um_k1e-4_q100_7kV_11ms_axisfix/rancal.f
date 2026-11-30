
      subroutine rancal
      include 'subcom.inc'

      do 10 k = 1, ipmx

c     --- uniform random number ---

      x1 = rand()
      x2 = rand()

c     --- standard normal distribution ---


      sig1 = 1.
c     sig1 = 1.2
c     myu1 = 1.
c     myu1 = 4.
      myu1 = 5.
c     myu1 = 9.
c     myu1 = 7.
c     myu1 = 6.

      pi = 4.*atan(1.)
      xnorm1 = sqrt( -2.*log(x1) )*cos( 2.*pi*x2 )
      xnorm2 = sqrt( -2.*log(x1) )*sin( 2.*pi*x2 )

c     xnorm1 = exp( xnorm1 )

c     xnorm1 = xnorm1*sig1 + myu1      ! 旧: 平均500nm・標準偏差100nmの正規分布
c     xnorm1 = xnorm1*1.e-7
c     xnorm1 = xnorm1*1.e-6
c     dp(k) = xnorm1

c     --- 液滴径: 対数正規分布（実験 Single, 7.0kV に合わせる）---
c     平均径 d10 = 11.37 nm, ザウター平均径 d32 = 15.62 nm（卒論の計測値）
c     対数正規分布では d32/d10 = exp(2 s^2) より s = 0.3985,
c     中央値 dmed = d10*exp(-s^2/2) = 10.50 nm
c     --- 2026-11-19: 平均径 d10 = 2.5e-06 m（分布の形は同じ、中央値 = d10*exp(-s^2/2)）---
      dmed = 2.3092e-06
      slog = 0.3985
      dp(k) = exp( log(dmed) + slog*xnorm1 )

c     dp(1) = dp(1)*0.1
c     dp(2) = 1.e-6

c     if( dp(k) .gt. 1.e-4 )then
c     dp(k) = dp(k)*1.e-1
c     end if

c     if( dp(k) .lt. 9.e-6 )then
c     dp(k) = dp(k)*10.
c     end if

      if( dp(k) .le. 0. )then
      dp(k) = -dp(k)
      end if

c     write(*,*) k, dp(k)
 10   continue


c     dp(1) = 4.e-6
c     dp(1) = 9.e-7
c     dp(1) = 5.e-7
      dp(1) = 2.3092e-06    ! 1個目の液滴も分布の中央値にする
c     dp(1) = 7.e-7
c     dp(1) = 5.e-6
c     dp(1) = 6.e-6
c     write(*,*) dp(1)

      return
      end



