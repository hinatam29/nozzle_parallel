上のノズルの液滴と下のノズルの液滴が一番近づいた距離（tools/plot_closest.py で作成）
作成日時: 2026-12-03 13:48（日本時間）

比べたもの: opp-13mm-13mm-13mm-33mm-33mm-33mm, d-11nm-1um-10um-11nm-1um-10um
共通の条件: xy k1e-4 q100 7kV 22ms absorbstop axisfix

r_min: 飛んでいる液滴のうち、上のノズルの液滴と下のノズルの液滴で一番近い組の中心間の距離
d̄: その組の 2 個の直径の平均。r_min / d̄ = 1 で 2 個の表面が接する
コマの間隔: 1000 ステップ（0.2 ms）。コマの間に一瞬もっと近づいた可能性はある

  L = 13 mm, d = 11 nm                     一番近づいたとき t = 4.0 ms, r_min = 1.9 µm（平均直径の 164.4 倍）
    3_opposed/xy_absorb/opp13mm_xy_d11nm_k1e-4_q100_7kV_22ms_absorbstop_axisfix
  L = 13 mm, d = 1 µm                      一番近づいたとき t = 19.0 ms, r_min = 13.4 µm（平均直径の 17.3 倍）
    3_opposed/xy_absorb/opp13mm_xy_d1um_k1e-4_q100_7kV_22ms_absorbstop_axisfix
  L = 13 mm, d = 10 µm                     一番近づいたとき t = 9.2 ms, r_min = 10.0 µm（平均直径の 0.9 倍）
    3_opposed/xy_absorb/opp13mm_xy_d10um_k1e-4_q100_7kV_22ms_absorbstop_axisfix
  L = 33 mm, d = 11 nm                     一番近づいたとき t = 9.2 ms, r_min = 13396.8 µm（平均直径の 281189.4 倍）
    3_opposed/xy_absorb/opp33mm_xy_d11nm_k1e-4_q100_7kV_22ms_absorbstop_axisfix
  L = 33 mm, d = 1 µm                      一番近づいたとき t = 15.8 ms, r_min = 17359.0 µm（平均直径の 4015.8 倍）
    3_opposed/xy_absorb/opp33mm_xy_d1um_k1e-4_q100_7kV_22ms_absorbstop_axisfix
  L = 33 mm, d = 10 µm                     一番近づいたとき t = 8.0 ms, r_min = 58.5 µm（平均直径の 3.6 倍）
    3_opposed/xy_absorb/opp33mm_xy_d10um_k1e-4_q100_7kV_22ms_absorbstop_axisfix

図: closest_time.png（時間変化）、closest_zoom_*.png（一番近づいた時刻の拡大図。液滴は本当の大きさの円、赤 = 上のノズル、青 = 下のノズル）
