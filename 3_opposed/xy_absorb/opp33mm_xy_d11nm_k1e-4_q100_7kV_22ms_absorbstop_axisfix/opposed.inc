c     --- 2026-12-01: 対向ノズル xy の形（tools/make_opposed_xy.py が作成）---
c     ytip1 = 上のノズルの先端、ytip2 = 下のノズルの先端（ノズル間隔 33 mm、真ん中 y = 50.1 mm）
c     リング（x = xrin〜xrout）：1 枚目 yr1lo〜yr1hi、2 枚目 yr2lo〜yr2hi（nring = 1 なら 1 枚だけ）
      parameter( ytip1 = 6.660000e-02 )
      parameter( ytip2 = 3.360000e-02 )
      parameter( xnozw = 0.4e-3 )
      parameter( xrin = 5.0e-3, xrout = 6.0e-3 )
      parameter( nring = 2 )
      parameter( yr1lo = 5.960000e-02 )
      parameter( yr1hi = 6.060000e-02 )
      parameter( yr2lo = 3.960000e-02 )
      parameter( yr2hi = 4.060000e-02 )
      parameter( xwall = 3.750000e-02 )
