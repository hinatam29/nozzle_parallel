"""visualize.py に --xmax（横の表示範囲の右端 [mm]、対向 xy 用、既定 12 mm）を足す（2026-12-02）。使い方: python3 tools/patch_vis_xmax.py <visualize.py> ..."""
import sys
for p in sys.argv[1:]:
    s=open(p).read()
    if '"--xmax"' in s: print('skip',p); continue
    s=s.replace('    args = ap.parse_args()\n','    ap.add_argument("--xmax", type=float, default=12.0, help="横の表示範囲の右端 [mm]（対向 xy。0 なら容器の壁まで全部）")\n    args = ap.parse_args()\n    globals()["XMAX_MM"] = args.xmax\n',1)
    assert s.count("xlims = [(0, xlen_m * 1e3)]")==1
    s=s.replace("xlims = [(0, xlen_m * 1e3)]","xlims = [(0, XMAX_MM or xlen_m * 1e3)]")
    assert s.count("ax.set_xlim(0, xlen_m * 1e3)")==2
    s=s.replace("ax.set_xlim(0, xlen_m * 1e3)","ax.set_xlim(0, XMAX_MM or xlen_m * 1e3)")
    s=s.replace("XNOZ = 0.4e-3","XMAX_MM = None     # 2026-12-02: 対向 xy の横の表示範囲 [mm]（--xmax）\nXNOZ = 0.4e-3",1)
    open(p,'w').write(s); print('ok',p)
