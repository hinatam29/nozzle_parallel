"""対向ノズルを xy（平面 2 次元、並列と同じ座標）で計算するフォルダを作る（2026-12-01）。
使い方:
  python3 tools/make_opposed_xy.py <元の並列フォルダ(11 mm)> <新フォルダ> --gap 13|33 [make_variant.py のオプション]
  例: python3 tools/make_opposed_xy.py 2_parallel/fieldFIX3_multi5r/pitch11mm_hole5mm_d11nm_k1e-4_q100 \\
        3_opposed/xy_absorb/opp13mm_xy_d1um_... --gap 13 --dmean 1e-6 --vlog --dragfix --axisfix --absorbstop --ftime 22
形（小野寺さんの修論の実験に合わせる）:
  - x = 0 がノズルの軸（鏡面）、x = 37.5 mm が容器の壁（内径 75 mm、アクリル＝電場が壁を横切らない条件）
  - 2 本のノズル（半幅 0.4 mm、+7 kV）が向かい合う。先端の真ん中が y = 50.1 mm
    （格子 0.2 mm の上にリングの端が乗るように 50.1 にした）
  - リング（内径 10 mm・外径 12 mm・厚さ 1 mm、0 V）：平面 2 次元では x = 5〜6 mm の棒
    13 mm：真ん中に 1 枚。それ以外：各ノズルの先端から 6 mm（リングの近い面まで）に 1 枚ずつ
  - 液滴は上のノズルから下向き 3 m/s、下のノズルから上向き 3 m/s で出す
  - 付着：リング pout = 1、上の端 2、ノズル 3、下の端 4、容器の壁 5
  - 重力の向きを直した（元のコードは上向きに足していた）
"""
import sys, os, re, subprocess, argparse
ap = argparse.ArgumentParser()
ap.add_argument('src'); ap.add_argument('dst')
ap.add_argument('--gap', type=float, required=True, help='ノズル先端どうしの間隔 [mm]')
ap.add_argument('--width', type=float, default=37.5, help='横の広さ [mm]（容器の半径）')
ap.add_argument('--nx', type=int, default=1002, help='横の格子の数（37.5 mm で 0.0375 mm 間隔）')
a, rest = ap.parse_known_args()
here = os.path.dirname(os.path.abspath(__file__))
subprocess.check_call([sys.executable, os.path.join(here, 'make_variant.py'), a.src, a.dst] + rest)
os.chdir(a.dst)

def sub(fn, old, new, count=1):
    t = open(fn, errors='replace').read()
    assert t.count(old) == count, (fn, old[:60], t.count(old))
    open(fn, 'w').write(t.replace(old, new))

yc = 50.1e-3; g = a.gap * 1e-3; W = a.width * 1e-3
TIP1, TIP2 = yc + g / 2, yc - g / 2
if abs(a.gap - 13) < 1e-9:
    rings = [(yc - 0.5e-3, yc + 0.5e-3)]
else:
    rings = [(TIP1 - 7e-3, TIP1 - 6e-3), (TIP2 + 6e-3, TIP2 + 7e-3)]
r2 = rings[1] if len(rings) == 2 else rings[0]
open('opposed.inc', 'w').write(f"""c     --- 2026-12-01: 対向ノズル xy の形（tools/make_opposed_xy.py が作成）---
c     ytip1 = 上のノズルの先端、ytip2 = 下のノズルの先端（ノズル間隔 {a.gap:g} mm、真ん中 y = 50.1 mm）
c     リング（x = xrin〜xrout）：1 枚目 yr1lo〜yr1hi、2 枚目 yr2lo〜yr2hi（nring = 1 なら 1 枚だけ）
      parameter( ytip1 = {TIP1:.6e} )
      parameter( ytip2 = {TIP2:.6e} )
      parameter( xnozw = 0.4e-3 )
      parameter( xrin = 5.0e-3, xrout = 6.0e-3 )
      parameter( nring = {len(rings)} )
      parameter( yr1lo = {rings[0][0]:.6e} )
      parameter( yr1hi = {rings[0][1]:.6e} )
      parameter( yr2lo = {r2[0]:.6e} )
      parameter( yr2hi = {r2[1]:.6e} )
      parameter( xwall = {W:.6e} )
""")
open('opgeo.f', 'w').write("""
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
""")
# Makefile
sub('Makefile', ' restart.o', ' restart.o opgeo.o')
# 格子：横 nx
t = open('subcom.inc').read(); L = t.split('\n')
hit = [k for k, l in enumerate(L) if l.startswith('      parameter(') and 'nx = 500' in l]; assert len(hit) == 1
L[hit[0]] = re.sub(r'nx = 500, ny = 500,  nn = 550', f'nx = {a.nx}, ny = 500,  nn = {a.nx + 50}', L[hit[0]])
assert f'nx = {a.nx}' in L[hit[0]]
open('subcom.inc', 'w').write('\n'.join(L))
# 横の広さ
for fn in ['geo.f', 'initial.f', 'intraction.f', 'pcount.f']:
    t = open(fn, errors='replace').read()
    t2, n = re.subn(r'^(\s+xlen = )1\.1e-2(.*)$', lambda m: m.group(1) + f'{W:.4e}     ! 2026-12-01: 対向 xy、容器の半径', t, flags=re.M)
    assert n == 1, fn; open(fn, 'w').write(t2)
for fn in ['geo.f', 'initial.f', 'pcount.f', 'potential.f']:
    sub(fn, "      include 'subcom.inc'\n", "      include 'subcom.inc'\n      include 'opposed.inc'\n")
# geo.f：上のノズルの先端 = ytip1、電極 1 枚目、ログに形を書く
sub('geo.f', '      ynoz = 1.e-3\n', '      ynoz = ylen - ytip1   ! 2026-12-01: 上のノズルの先端\n')
sub('geo.f', '      xhol = 5.e-3\n', '      xhol = xrin\n')
sub('geo.f', '      yhol1 = 93.e-3\n', '      yhol1 = yr1hi\n')
sub('geo.f', '      yhol2 = 92.e-3\n', '      yhol2 = yr1lo\n')
sub('geo.f', '      ihol2 = nx - ihol\n', """      ihol2 = nint( xrout/dx ) + 1
      write(*,*) 'opposed tips y=', ytip1, ytip2, ' rings=', nring,
     &  yr1lo, yr1hi, yr2lo, yr2hi, ' x=', xrin, xrout, ' wall=', xlen
""")
# potential.f：ノズルと電極の部分を作り直し、左右の平均（並列用）をやめる
t = open('potential.f').read()
i0 = t.index('      do 720 i=1, inoz-1\n'); i1 = t.index('  780 continue\n') + len('  780 continue\n')
t = t[:i0] + """c     --- 2026-12-01: 対向 xy。ノズル（上下 2 本）は +V、リングは 0 V（格子点で判定）---
      do 790 i=1, nx-1
      do 790 k=1, ny-1
         if( innoz(i,k) .eq. 1 .or. inring(i,k) .eq. 1 )then
            ijk = jj(i,k)
            A(ijk,5) = 1.0
            A(ijk,2) = 0.
            A(ijk,4) = 0.
            A(ijk,6) = 0.
            A(ijk,8) = 0.
            if( innoz(i,k) .eq. 1 )then
               B(ijk) = vanode
            else
               B(ijk) = 0.
            end if
         end if
  790 continue
""" + t[i1:]
assert t.count('         if( im .gt. i )then\n') == 1
t = t.replace('         if( im .gt. i )then\n', '         if( .false. )then   ! 2026-12-01: 対向 xy は左右対称ではない\n')
open('potential.f', 'w').write(t)
# diffusion1.f：リングとノズルの中は壁（気体の計算をせず、隣から気体が出入りしない）
sub('diffusion1.f', "       double precision vcell(0:nn,0:nn)\n", """       double precision vcell(0:nn,0:nn)
c      2026-12-01: 対向 xy。リング・ノズルの中の格子点（msol = 1）は壁
       integer msol(0:nn,0:nn)
       save msol, minit
       data minit /0/
""")
sub('diffusion1.f', "       do 10 i=1, nx-1\n       do 10 j=1, ny-1\n       cgnn(i,j) = 0.\n 10    continue\n",
    """       do 10 i=1, nx-1
       do 10 j=1, ny-1
       cgnn(i,j) = 0.
 10    continue

       if( minit .eq. 0 )then
         do 12 i=0, nn
         do 12 j=0, nn
         msol(i,j) = 0
 12      continue
         do 14 i=1, nx-1
         do 14 j=1, ny-1
         if( inring(i,j) .eq. 1 .or. innoz(i,j) .eq. 1 ) msol(i,j) = 1
 14      continue
         minit = 1
       end if
""")
sub('diffusion1.f', "       if( i .ge. ihol  .and.  i .le. ihol2  .and.\n     &     j .ge. jhol2  .and.  j .le. jhol1 ) go to 105\n",
    "       if( msol(i,j) .eq. 1 ) go to 105\n")
sub('diffusion1.f', "       cg6 = cg(i,j+1)\n", """       cg6 = cg(i,j+1)
c      2026-12-01: 隣が壁（リング・ノズル）なら、その向きには気体が出入りしない
       if( i .eq. 1 )then
         if( msol(2,j) .eq. 1 ) cg2 = cg0
       else
         if( msol(i-1,j) .eq. 1 ) cg2 = cg0
       end if
       if( i .eq. nx-1 )then
         if( msol(nx-2,j) .eq. 1 ) cg8 = cg0
       else
         if( msol(i+1,j) .eq. 1 ) cg8 = cg0
       end if
       if( msol(i,j-1) .eq. 1 ) cg4 = cg0
       if( msol(i,j+1) .eq. 1 ) cg6 = cg0
""")
sub('diffusion1.f', "       if( i .gt. ihol .and. i .lt. ihol2 .and.\n     &     j .gt. jhol2 .and. j .lt. jhol1 )then\n",
    "       if( msol(i,j) .eq. 1 )then\n")
sub('diffusion1.f', "       if( i .gt. ihol .and. i .lt. ihol2 .and.\n     &     j .gt. jhol2 .and. j .lt. jhol1 ) go to 400\n",
    "       if( msol(i,j) .eq. 1 ) go to 400\n")
# bound1.f：並列用の電極・ノズルのまわりの書き換えをやめる（diffusion1.f の壁の扱いに置きかえた）
t = open('bound1.f').read()
j0 = t.index('      do 500 j=jnoz, ny-1'); j1 = t.index(' 950  continue\n') + len(' 950  continue\n')
t = t[:j0] + "c     2026-12-01: 対向 xy。ノズル・電極のまわりは diffusion1.f で壁として扱う\n" + t[j1:]
open('bound1.f', 'w').write(t)
# initial.f：上下のノズルから出す
sub('initial.f', "      if( kk6 .ge. 3 )then\n         xp(k) = xlen - xoff\n      else\n         xp(k) = xoff\n      end if\n",
    "      xp(k) = xoff   ! 2026-12-01: 対向 xy。どちらのノズルも軸 x = 0 のまわり\n")
sub('initial.f', "      yp(k) = 98.2e-3\n", """c     2026-12-01: 対向 xy。(k-1) mod 6 = 0,1,2 は上のノズル（下向き）、3,4,5 は下のノズル（上向き）
      if( kk6 .ge. 3 )then
         yp(k) = ytip2 + 0.8e-3
         usgn = -1.
      else
         yp(k) = ytip1 - 0.8e-3
         usgn = 1.
      end if
""")
t = open('initial.f').read()
t2, n = re.subn(r"^      uyp\(k\) = -3\.0 .*$|^      uyp\(k\) = -([0-9.]+) .*$",
                lambda m: "      uyp(k) = -%s*usgn   ! 2026-12-01: 上のノズルは下向き、下のノズルは上向き" % (m.group(1) or "3.0"), t, flags=re.M)
assert n == 1; open('initial.f', 'w').write(t2)
# pcount.f：重力の向き、壁、付着
sub('pcount.f', "     &          + dt*gv\n", "     &          - dt*gv     ! 2026-12-01: 重力は下向き（元は + で上向きになっていた）\n")
sub('pcount.f', "       if( xp(k) + dt*uxp(k) .gt. xlen )then\n       uxp(k) = -uxp(k)\n       end if\n",
    "c      2026-12-01: 対向 xy。右端は容器の壁（はね返さず、届いたら付着 pout = 5）\n")
sub('pcount.f', "       if( xp(k) .ge. xhol  .and.  xp(k) .le. xlen-xhol\n     &     .and.  yp(k) .ge. yhol2\n     &     .and.  yp(k) .le. yhol1 )then\n",
    """c      2026-12-01: 対向 xy。リング（1 枚または 2 枚）に付着 pout = 1、ノズルに付着 pout = 3
       if( xp(k) .ge. xrin .and. xp(k) .le. xrout .and.
     &     ( ( yp(k) .ge. yr1lo .and. yp(k) .le. yr1hi ) .or.
     &       ( nring .eq. 2 .and.
     &         yp(k) .ge. yr2lo .and. yp(k) .le. yr2hi ) ) )then
""")
sub('pcount.f', "       else if( xp(k) .ge. 0.  .and.  yp(k) .ge. ylen )then  \n",
    """       else if( xp(k) .le. xnozw .and.
     &   ( yp(k) .ge. ytip1 .or. yp(k) .le. ytip2 ) )then

       pout(k) = 3.

       else if( xp(k) .ge. 0.  .and.  yp(k) .ge. ylen )then  
""")
sub('pcount.f', "c      --- right side is a mirror plane (nozzle 2): keep in domain ---\n       pout(k) = 0.\n",
    "c      --- 2026-12-01: 対向 xy。右端は容器の壁：付着 ---\n       pout(k) = 5.\n")
# visualize.py：形の描き方と既定の表示範囲
if os.path.exists('visualize.py'):
    v = open('visualize.py').read()
    v = re.sub(r'^XLEN = 1\.1e-2.*$', f'XLEN = {W:.4e}       # 2026-12-01: 対向 xy、容器の半径', v, count=1, flags=re.M)
    v = v.replace("    if mx < 1.0e-3 or mx > 1.0:\n", "    if True:   # 2026-12-01: 対向 xy は横の広さが決まっている\n")
    old = """    rect(0.0, XNOZ * 1e3, zn0, zn1)                    # ノズル1
    rect(xl - XNOZ * 1e3, xl, zn0, zn1)                # ノズル2
    rect(XHOL * 1e3, xl - XHOL * 1e3, ze0, ze1)        # 電極（両端に穴）
"""
    assert v.count(old) == 1
    rs = "".join(f"    rect(5.0, 6.0, {lo*1e3:.3f}, {hi*1e3:.3f})   # リング\n" for lo, hi in rings)
    v = v.replace(old, f"""    # 2026-12-01: 対向 xy（上下のノズルとリング）
    rect(0.0, XNOZ * 1e3, {TIP1*1e3:.3f}, YLEN * 1e3)   # 上のノズル
    rect(0.0, XNOZ * 1e3, 0.0, {TIP2*1e3:.3f})          # 下のノズル
""" + rs)
    v = v.replace('    ap.add_argument("--zmin", type=float, default=86.0)\n', '    ap.add_argument("--zmin", type=float, default=30.0)   # 2026-12-01: 対向 xy\n')
    v = v.replace('    ap.add_argument("--zmax", type=float, default=100.0)\n', '    ap.add_argument("--zmax", type=float, default=70.0)\n')
    open('visualize.py', 'w').write(v)
    subprocess.check_call([sys.executable, os.path.join(here, 'patch_vis_xmax.py'), 'visualize.py'])
print('opposed xy done', a.dst, 'tips', TIP1, TIP2, 'rings', rings)
