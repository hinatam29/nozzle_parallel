"""対向の計算で、上のノズルの液滴と下のノズルの液滴がどこまで近づくかを調べる（2026-12-02）。
使い方: python3 tools/opp_closest.py <spray.dat> <ステップ番号をカンマ区切り（例 10000,55000,110000）>
出力: 飛んでいる液滴の数（上・下）、上下で一番近い組の中心間距離（直径の何倍か、µm）、直径の 20 倍以内の組の数と、その組の近づく速さ（0.2 ms 前のコマとの差からの粗い見積もり）"""
import sys,re,numpy as np
fn=sys.argv[1]; want=[int(s) for s in sys.argv[2].split(',')]
need=set(); [need.update((w-1000,w)) for w in want]
fr={}
f=open(fn,errors='replace'); line=f.readline()
while line:
    if 'zone t=' not in line: line=f.readline(); continue
    istp=int(re.search(r'n=\s*(\d+)',line).group(1)); n=int(re.search(r'i=\s*(\d+)',line).group(1))
    if istp not in need:
        for _ in range(n): f.readline()
        line=f.readline(); continue
    buf=[f.readline() for _ in range(n)]; line=f.readline()
    s=re.sub(r'(\d)([+-]\d{3})(?=\s)',r'\1E\2',''.join(buf))
    fr[istp]=np.array(s.split(),float).reshape(n,5)
for w in want:
    a=fr[w]; b=fr[w-1000]; n=len(a); k=np.arange(n)
    fly=a[:,4]==0; top=(k%6)<3
    ok=fly.copy(); ok[len(b):]=False
    vel=np.zeros((n,2)); m=np.arange(n)<len(b)
    vel[m]=(a[m,:2]-b[:m.sum(),:2])/2e-4   # 0.2 ms あたりの平均速度
    T=np.where(fly&top)[0]; B=np.where(fly&~top)[0]
    dmin=np.inf; close=[]
    d50=np.median(a[fly,2])
    for i0 in range(0,len(T),500):
        ti=T[i0:i0+500]
        dx=a[ti,0][:,None]-a[B,0][None,:]; dy=a[ti,1][:,None]-a[B,1][None,:]
        r=np.hypot(dx,dy); dsum=0.5*(a[ti,2][:,None]+a[B,2][None,:])
        dmin=min(dmin,(r/dsum).min()); rmin_um=None
        ii,jj=np.where(r<20*dsum)
        for p,q in zip(ii,jj): close.append((ti[p],B[q],r[p,q],dsum[p,q]))
    # 近い組の近づく速さ（0.2 ms の平均速度から）
    vr=[]
    for p,q,r,ds in close:
        if ok[p] and ok[q]:
            rel=a[p,:2]-a[q,:2]; dv=vel[p]-vel[q]
            vr.append(-(rel@dv)/max(np.hypot(*rel),1e-12))
    vr=np.array(vr)
    print(f"t={w*2e-4:.1f}ms 飛行 上{len(T)} 下{len(B)}  上と下の最も近い組: 中心間距離 = 直径の {dmin:.1f} 倍 ({dmin*d50*1e6:.0f} µm)  直径の20倍以内の組 {len(close)}"+(f"  その組の近づく速さ 中央 {np.median(vr):.2f} 最大 {vr.max():.2f} m/s" if len(vr) else ""))
