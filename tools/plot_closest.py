"""対向の計算で、上のノズルの液滴と下のノズルの液滴が一番近づいた距離を図にする（2026-12-03）。
使い方（パソコンの WSL で。Windows のフォント（メイリオ・Times New Roman）を使う）:
  python3 tools/plot_closest.py <計算フォルダ> [<計算フォルダ> ...] [--every 1000]
出力: viz_compare/closest_<計算ごとに違う条件>__<共通の条件>/
  closest_time.png   … 上下で一番近い組の中心間距離 ÷ 平均直径 の時間変化（縦軸は対数、1 = 接触）
  closest_zoom_<フォルダの頭>.png … 一番近づいた時刻の、その組のまわりの拡大図（液滴を本当の大きさの円で描く）
  closest.csv        … 時刻ごとの数値
  README.txt         … 何を比べたか
各フォルダの closest_every<N>.npz に読んだ結果を残す（2 回目からはそれを使う）
"""
import sys, os, re, argparse, datetime
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Circle

ap = argparse.ArgumentParser()
ap.add_argument("dirs", nargs="+")
ap.add_argument("--every", type=int, default=1000, help="何ステップごとのコマを使うか（1000 = 0.2 ms）")
ap.add_argument("--out", default=None)
a = ap.parse_args()
sys.stdout.reconfigure(line_buffering=True)

# ---- フォント：日本語はメイリオ、英数字は Times New Roman、変数（数式）は Times New Roman の斜体 ----
def setup_fonts():
    fdir = "/mnt/c/Windows/Fonts"
    found = []
    for fn in ["times.ttf", "timesi.ttf", "timesbd.ttf", "timesbi.ttf", "meiryo.ttc", "meiryob.ttc"]:
        p = os.path.join(fdir, fn)
        if os.path.exists(p):
            try:
                font_manager.fontManager.addfont(p); found.append(fn)
            except Exception as e:
                print("フォントを読めない:", p, e)
    names = {f.name for f in font_manager.fontManager.ttflist}
    en = "Times New Roman" if "Times New Roman" in names else "DejaVu Serif"
    jp = "Meiryo" if "Meiryo" in names else next((n for n in ["Noto Serif CJK JP", "Noto Sans CJK JP", "IPAexGothic"] if n in names), "DejaVu Sans")
    if en != "Times New Roman" or jp != "Meiryo":
        print(f"注意: Windows のフォントが見つからないので {en} / {jp} で描く（WSL で動かすとメイリオ・Times New Roman になる）")
    plt.rcParams["font.family"] = [en, jp]       # 英数字は Times New Roman、それにない文字（日本語）はメイリオ
    plt.rcParams["mathtext.fontset"] = "custom"
    plt.rcParams["mathtext.rm"] = en
    plt.rcParams["mathtext.it"] = en + ":italic"
    plt.rcParams["mathtext.bf"] = en + ":bold"
    plt.rcParams["axes.unicode_minus"] = True
    plt.rcParams["font.size"] = 11
setup_fonts()

def frames(fn, every):
    f = open(fn, errors="replace"); line = f.readline()
    while line:
        if "zone t=" not in line:
            line = f.readline(); continue
        istp = int(re.search(r"n=\s*(\d+)", line).group(1)); n = int(re.search(r"i=\s*(\d+)", line).group(1))
        if istp % every or n == 0:
            for _ in range(n): f.readline()
            line = f.readline(); continue
        buf = [f.readline() for _ in range(n)]; line = f.readline()
        if len(buf) < n or not buf[-1].strip(): continue
        s = re.sub(r"(\d)([+-]\d{3})(?=\s)", r"\1E\2", "".join(buf))
        try: yield istp, np.array(s.split(), float).reshape(n, 5)
        except ValueError: continue

def analyse(d):
    cache = os.path.join(d, "closest_every%d.npz" % a.every)
    sp = os.path.join(d, "spray.dat")
    if os.path.exists(cache) and os.path.getmtime(cache) > os.path.getmtime(sp):
        return dict(np.load(cache))
    print("読み込み中:", os.path.basename(os.path.normpath(d)), "（1 本 1 分ほど）")
    T, R, RUM = [], [], []
    best = None
    for istp, x in frames(sp, a.every):
        k = np.arange(len(x)); fly = x[:, 4] == 0; top = (k % 6) < 3
        I = np.where(fly & top)[0]; J = np.where(fly & ~top)[0]
        if len(I) == 0 or len(J) == 0: continue
        rbest = np.inf; pair = None
        for i0 in range(0, len(I), 400):
            ii = I[i0:i0 + 400]
            r = np.hypot(x[ii, 0][:, None] - x[J, 0][None, :], x[ii, 1][:, None] - x[J, 1][None, :])
            dm = 0.5 * (x[ii, 2][:, None] + x[J, 2][None, :])
            q = r / dm; p = np.unravel_index(np.argmin(q), q.shape)
            if q[p] < rbest: rbest = q[p]; pair = (ii[p[0]], J[p[1]], r[p])
        T.append(istp * 2e-4); R.append(rbest); RUM.append(pair[2] * 1e6)
        if best is None or rbest < best["ratio"]:
            c = 0.5 * (x[pair[0], :2] + x[pair[1], :2])
            dmean = 0.5 * (x[pair[0], 2] + x[pair[1], 2])
            box = max(3 * pair[2], 6 * dmean)
            m = fly & (np.abs(x[:, 0] - c[0]) < box) & (np.abs(x[:, 1] - c[1]) < box)
            best = dict(ratio=rbest, t=istp * 2e-4, c=c, box=box, pos=x[m, :2], dia=x[m, 2], top=top[m],
                        p1=x[pair[0], :2], p2=x[pair[1], :2], d1=x[pair[0], 2], d2=x[pair[1], 2], r=pair[2])
    out = dict(t=np.array(T), ratio=np.array(R), r_um=np.array(RUM))
    for kk, v in best.items(): out["best_" + kk] = np.asarray(v)
    np.savez(cache, **out)
    return out

def label(d):
    b = os.path.basename(os.path.normpath(d))
    p = re.search(r"(?:pitch|opp)(\d+)mm", b); s = re.search(r"_d([0-9.]+)(nm|um)", b); q = re.search(r"_q(\d+)_", b)
    parts = []
    if p: parts.append(f"$L$ = {p.group(1)} mm")
    if s: parts.append(f"$d$ = {s.group(1)} " + ("µm" if s.group(2) == "um" else "nm"))
    if q and q.group(1) != "100": parts.append(f"$q$ = {q.group(1)} % $q_\\mathrm{{R}}$")
    return ", ".join(parts) if parts else b

res = {}
for d in a.dirs:
    if os.path.exists(os.path.join(d, "spray.dat")):
        res[d] = analyse(d)
    else:
        print("spray.dat がない:", d)
if not res: sys.exit("データなし")

# 出力先（absorb_eff.py と同じ決め方）
toks = [os.path.basename(os.path.normpath(d)).split("_") for d in res]
common = [t for t in toks[0] if all(t in tk for tk in toks)]
vary = [[t for t in tk if t not in common] for tk in toks]
def key_of(t):
    m = re.match(r"([a-zA-Z]+)", t); return m.group(1) if m else t
vkeys = []
for v in vary:
    for t in v:
        if key_of(t) not in vkeys: vkeys.append(key_of(t))
vparts = []
for kk in vkeys:
    vals = [next((t[len(kk):] for t in v if key_of(t) == kk), "none") for v in vary]
    vparts.append(kk + "-" + "-".join(vals))
cname = "closest_" + ("_".join(vparts) if vparts else "same") + "__" + "_".join(common)
odir = a.out or os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "viz_compare", cname)
os.makedirs(odir, exist_ok=True)

# ---- 図 1：時間変化 ----
# 色は液滴径、線の種類はノズル間隔（それ以外の条件で分けるときは順番に色を変える）
def style(d, i):
    b = os.path.basename(os.path.normpath(d))
    s_ = re.search(r"_d([0-9.]+)(nm|um)", b); p_ = re.search(r"(?:pitch|opp)(\d+)mm", b)
    dcol = {"11nm": "#1f77b4", "1um": "#ff7f0e", "3um": "#9467bd", "10um": "#2ca02c", "30um": "#d62728"}
    key = (s_.group(1) + s_.group(2)) if s_ else ""
    col = dcol.get(key, plt.cm.tab10(i % 10))
    gaps = sorted({int(re.search(r"(?:pitch|opp)(\d+)mm", os.path.basename(os.path.normpath(x))).group(1))
                   for x in res if re.search(r"(?:pitch|opp)(\d+)mm", os.path.basename(os.path.normpath(x)))})
    ls = ["-", "--", ":", "-."][gaps.index(int(p_.group(1))) % 4] if (p_ and gaps) else "-"
    qs = re.search(r"_q(\d+)_", b)
    if len({re.search(r"_q(\d+)_", os.path.basename(os.path.normpath(x))).group(1) for x in res if re.search(r"_q(\d+)_", x)}) > 1:
        col = plt.cm.viridis(i / max(1, len(res) - 1) * 0.85)
    return col, ls
fig, ax = plt.subplots(figsize=(8.2, 4.4))
for i, (d, r) in enumerate(res.items()):
    col, ls = style(d, i)
    ax.plot(r["t"], r["ratio"], ls, color=col, lw=1.3, label=label(d))
ax.axhline(1.0, color="k", lw=1.0, ls=(0, (4, 2)))
ax.text(0.3, 1.12, "接触", fontsize=10, va="bottom")   # 日本語と数式を同じ文字列に入れるとメイリオが使われないので分ける
ax.set_yscale("log")
ax.set_xlim(0, max(r["t"].max() for r in res.values()))
ymax = max(np.nanmax(r["ratio"]) for r in res.values())
ax.set_ylim(0.5, ymax * 2)
ax.set_xlabel("$t$ [ms]")
ax.set_ylabel("$r_\\mathrm{min}$ / $\\bar{d}$ [–]")
ax.grid(alpha=0.3, which="major")
ax.legend(fontsize=9.5, loc="upper left", bbox_to_anchor=(1.01, 1.0), frameon=False)
fig.tight_layout(); fig.savefig(os.path.join(odir, "closest_time.png"), dpi=200); plt.close(fig)

# ---- 図 2：一番近づいた時刻の拡大図 ----
for d, r in res.items():
    c = r["best_c"]; sc = 1e6   # µm
    box = max(3 * float(r["best_r"]), 3 * (float(r["best_d1"]) + float(r["best_d2"])))   # 一番近い組の距離の 3 倍、または平均直径の 6 倍
    fig, ax = plt.subplots(figsize=(5.2, 5.2))
    for (px, py), dd, tp in zip(r["best_pos"], r["best_dia"], r["best_top"]):
        ax.add_patch(Circle(((px - c[0]) * sc, (py - c[1]) * sc), dd * sc / 2,
                            facecolor=("#d62728" if tp else "#1f77b4"), edgecolor="none", alpha=0.85))
    p1 = (r["best_p1"] - c) * sc; p2 = (r["best_p2"] - c) * sc
    ax.plot([p1[0], p2[0]], [p1[1], p2[1]], "k-", lw=0.8)
    ax.annotate(f"$r_\\mathrm{{min}}$ = {float(r['best_r']) * 1e6:.1f} µm", xy=(0.5 * (p1[0] + p2[0]), 0.5 * (p1[1] + p2[1])),
                xytext=(0, 0.72 * box * sc), ha="center", fontsize=10,
                arrowprops=dict(arrowstyle="-", color="0.4", lw=0.7),
                bbox=dict(facecolor="white", edgecolor="none", alpha=0.85, pad=1.5))
    ax.set_xlim(-box * sc, box * sc); ax.set_ylim(-box * sc, box * sc); ax.set_aspect("equal")
    ax.set_xlabel("$x$ − $x_\\mathrm{c}$ [µm]"); ax.set_ylabel("$y$ − $y_\\mathrm{c}$ [µm]")
    ax.plot([], [], "o", color="#d62728", label="上のノズルの液滴"); ax.plot([], [], "o", color="#1f77b4", label="下のノズルの液滴")
    ax.legend(fontsize=9, loc="upper right", framealpha=0.9)
    ax.text(0.02, 0.02, f"{label(d)},  $t$ = {float(r['best_t']):.1f} ms\n$x_\\mathrm{{c}}$ = {c[0] * 1e3:.3f} mm, $y_\\mathrm{{c}}$ = {c[1] * 1e3:.3f} mm",
            transform=ax.transAxes, fontsize=8.5, va="bottom", bbox=dict(facecolor="white", edgecolor="none", alpha=0.8))
    fig.tight_layout()
    nm = os.path.basename(os.path.normpath(d)).split("_k1e")[0]
    fig.savefig(os.path.join(odir, f"closest_zoom_{nm}.png"), dpi=200); plt.close(fig)

with open(os.path.join(odir, "closest.csv"), "w") as g:
    g.write("folder,t_ms,rmin_over_dmean,rmin_um\n")
    for d, r in res.items():
        for t, q, u in zip(r["t"], r["ratio"], r["r_um"]):
            g.write(f"{os.path.basename(os.path.normpath(d))},{t:.4g},{q:.6g},{u:.6g}\n")
with open(os.path.join(odir, "README.txt"), "w") as g:
    g.write("上のノズルの液滴と下のノズルの液滴が一番近づいた距離（tools/plot_closest.py で作成）\n")
    g.write("作成日時: %s\n\n" % datetime.datetime.now(datetime.timezone(datetime.timedelta(hours=9))).strftime("%Y-%m-%d %H:%M（日本時間）"))
    g.write("比べたもの: %s\n共通の条件: %s\n\n" % (", ".join(vparts) if vparts else "なし", " ".join(common)))
    g.write("r_min: 飛んでいる液滴のうち、上のノズルの液滴と下のノズルの液滴で一番近い組の中心間の距離\n")
    g.write("d̄: その組の 2 個の直径の平均。r_min / d̄ = 1 で 2 個の表面が接する\n")
    g.write("コマの間隔: %d ステップ（%.1f ms）。コマの間に一瞬もっと近づいた可能性はある\n\n" % (a.every, a.every * 2e-4))
    for d, r in res.items():
        g.write("  %-40s 一番近づいたとき t = %.1f ms, r_min = %.1f µm（平均直径の %.1f 倍）\n    %s\n" %
                (label(d).replace("$", ""), float(r["best_t"]), float(r["best_r"]) * 1e6, float(r["best_ratio"]), d))
    g.write("\n図: closest_time.png（時間変化）、closest_zoom_*.png（一番近づいた時刻の拡大図。液滴は本当の大きさの円、赤 = 上のノズル、青 = 下のノズル）\n")
print("保存先:", os.path.normpath(odir))
