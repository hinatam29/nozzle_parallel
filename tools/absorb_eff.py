"""液の量あたりの二酸化炭素吸収量（効率）を、計算フォルダどうしで比べる図を作る（2026-11-27）。
使い方:
  python3 tools/absorb_eff.py <計算フォルダ> [<計算フォルダ> ...] --out <出力ファイル名の頭>
  例: python3 tools/absorb_eff.py 2_parallel/fieldFIX3_multi5random_absorb_um/pitch* --out viz_compare/absorb_um
出すもの（spray.dat から、1 ms ごと）:
  - 噴霧した液の体積の合計（それまでに出た全部の液滴の体積の和）
  - 液滴が吸収した二酸化炭素の量の合計（飛んでいる液滴＋付着した液滴。付着した液滴は付着するまでに吸った分）
  - 効率 = 吸収量 ÷ 噴霧した液の体積 [mol/m³]（＝噴霧した液の平均の濃度。液 1 mL あたりにすると ÷10⁶ mol/mL）
  - 電極に付着した割合、下流（y < 80 mm）まで行った割合
図: <頭>_time.png（時間変化 4 枚）、最後の時刻の棒グラフを 1 枚ずつ <頭>_final_efficiency.png（効率）・_final_absorbed.png（吸収量）・_final_deposited.png（付着）・_final_downstream.png（下流）、<頭>.csv
重み: --axisfix の計算（intraction.f が sa(na) = 1 だけ）はすべての液滴が 2、それ以前は k-1 が 3 の倍数の液滴が 1、ほかは 2
"""
import sys, os, re, argparse
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ap = argparse.ArgumentParser()
ap.add_argument("dirs", nargs="+")
ap.add_argument("--out", required=True)
ap.add_argument("--every", type=int, default=5000, help="何ステップごとのコマを使うか（5000 = 1 ms）")
ap.add_argument("--ydown", type=float, default=80.0, help="下流とみなす高さ [mm]")
a = ap.parse_args()
sys.stdout.reconfigure(line_buffering=True)   # 1 本ずつ終わったら表示する

def label(d):
    b = os.path.basename(os.path.normpath(d))
    p = re.search(r"pitch(\d+)mm", b); s = re.search(r"_d([0-9.]+(?:nm|um))", b)
    return (p.group(1) + " mm" if p else b) + ("  " + s.group(1).replace("um", " µm").replace("nm", " nm") if s else "")

def weights(d, n):
    k = np.arange(n)
    t = open(os.path.join(d, "intraction.f"), errors="replace").read()
    allpair = re.search(r"^\s+sa\(na\) = 1\.\s*$", t, re.M) and not re.search(r"^\s+sa\(na\) = 0\.\s*$", t, re.M)
    return np.full(n, 2.0) if allpair else np.where(k % 3 == 0, 1.0, 2.0)

def read(d):
    fn = os.path.join(d, "spray.dat"); rows = []
    f = open(fn, errors="replace"); line = f.readline()
    while line:
        if "zone t=" not in line:
            line = f.readline(); continue
        istp = int(re.search(r"n=\s*(\d+)", line).group(1)); n = int(re.search(r"i=\s*(\d+)", line).group(1))
        if istp % a.every and istp != 1:
            for _ in range(n): f.readline()
            line = f.readline(); continue
        buf = [f.readline() for _ in range(n)]
        line = f.readline()
        if n == 0 or len(buf) < n or not buf[-1].strip(): continue
        s = re.sub(r"(\d)([+-]\d{3})(?=\s)", r"\1E\2", "".join(buf))
        try: x = np.array(s.split(), float).reshape(n, 5)
        except ValueError: continue
        w = weights(d, n); vol = np.pi * x[:, 2] ** 3 / 6
        po = x[:, 4]; fly = po == 0; y = x[:, 1] * 1e3
        V = (w * vol).sum(); A = (w * x[:, 3] * vol).sum(); W = w.sum()
        rows.append((istp * 2e-4, V, A, A / V, (w * (po == 1)).sum() / W * 100,
                     (w * (fly & (y < a.ydown))).sum() / W * 100, (w * fly).sum() / W * 100))
    return np.array(rows)

res = {}
for d in a.dirs:
    if not os.path.exists(os.path.join(d, "spray.dat")):
        print("spray.dat がない:", d); continue
    cache = os.path.join(d, "absorb_eff_every%d_y%g.npy" % (a.every, a.ydown))
    sp = os.path.join(d, "spray.dat")
    if os.path.exists(cache) and os.path.getmtime(cache) > os.path.getmtime(sp):
        r = np.load(cache)   # 前に読んだ結果（spray.dat が新しくなっていなければ使う）
    else:
        print("読み込み中:", label(d), "（1 本 1 分ほど）")
        r = read(d)
        if len(r): np.save(cache, r)
    if len(r): res[d] = r; print(f"{label(d):22s} t={r[-1,0]:.1f} ms  液 {r[-1,1]:.3e} m³  吸収 {r[-1,2]:.3e} mol  効率 {r[-1,3]:.3e} mol/m³  付着 {r[-1,4]:.1f}%  下流 {r[-1,5]:.2f}%")
if not res: sys.exit("データなし")
os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
with open(a.out + ".csv", "w") as g:
    g.write("folder,t_ms,liquid_volume_m3,absorbed_mol,efficiency_mol_per_m3,deposited_pct,below%gmm_pct,flying_pct\n" % a.ydown)
    for d, r in res.items():
        for row in r: g.write(os.path.basename(os.path.normpath(d)) + "," + ",".join("%.6g" % v for v in row) + "\n")

cols = plt.cm.viridis(np.linspace(0, 0.9, len(res)))
fig, ax = plt.subplots(2, 2, figsize=(11, 7.5))
for (d, r), c in zip(res.items(), cols):
    m = r[:, 0] > 0
    ax[0, 0].plot(r[m, 0], r[m, 3], "o-", color=c, ms=3, label=label(d))
    ax[0, 1].plot(r[m, 0], r[m, 2], "o-", color=c, ms=3)
    ax[1, 0].plot(r[m, 0], r[m, 4], "o-", color=c, ms=3)
    ax[1, 1].plot(r[m, 0], r[m, 5], "o-", color=c, ms=3)
ax[0, 0].set_ylabel("efficiency = absorbed / sprayed liquid [mol/m³]"); ax[0, 0].set_yscale("log")
ax[0, 1].set_ylabel("absorbed CO₂ (droplets) [mol]"); ax[0, 1].set_yscale("log")
ax[1, 0].set_ylabel("deposited on electrode [%]")
ax[1, 1].set_ylabel(f"downstream (y < {a.ydown:g} mm) [%]")
for x in ax.flat: x.set_xlabel("t [ms]"); x.grid(alpha=0.3)
ax[0, 0].legend(fontsize=8)
fig.tight_layout(); fig.savefig(a.out + "_time.png", dpi=130); plt.close(fig)

names = [label(d) for d in res]; last = np.array([r[-1] for r in res.values()])
xs = np.arange(len(names))
ttl = f"t = {last[0,0]:.1f} ms" if np.allclose(last[:, 0], last[0, 0]) else "last frame of each run"
# 2026-12-01: 最後の時刻の棒グラフを 1 枚ずつ出す（吸収量だけのグラフも追加）
finals = []
for key, j, yl, lg in [("efficiency", 3, "efficiency = absorbed / sprayed liquid [mol/m³]", True),
                       ("absorbed", 2, "absorbed CO₂ (droplets) [mol]", True),
                       ("deposited", 4, "deposited on electrode [%]", False),
                       ("downstream", 5, f"downstream (y < {a.ydown:g} mm) [%]", False)]:
    fig, x = plt.subplots(figsize=(max(4.5, 1.1 * len(names) + 1.5), 4.2))
    x.bar(xs, last[:, j], color=cols)
    x.set_xticks(xs); x.set_xticklabels(names, rotation=30, ha="right", fontsize=8)
    x.set_ylabel(yl); x.grid(axis="y", alpha=0.3); x.set_title(ttl, fontsize=9)
    if lg: x.set_yscale("log")
    for i, v in enumerate(last[:, j]): x.text(i, v, ("%.2g" % v), ha="center", va="bottom", fontsize=7)
    fig.tight_layout(); fn = f"{a.out}_final_{key}.png"; fig.savefig(fn, dpi=130); plt.close(fig); finals.append(fn)
print("保存:", a.out + "_time.png", *finals, a.out + ".csv")
