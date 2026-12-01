液の量あたりの二酸化炭素吸収量（効率）などの比較（tools/absorb_eff.py で作成）
作成日時: 2026-12-01 13:08（日本時間）

比べたもの（計算ごとに違う条件）: d-11nm-1um-3um-10um-30um
共通の条件: pitch11mm hole5mm k1e-4 q100 7kV 22ms absorbstop axisfix

比べた計算フォルダ（ラベル / 液滴を出す間隔 fss / 最後の時刻）:
  11 mm  11 nm           fss=7.     t=22.0 ms  2_parallel/fieldFIX3_multi5random_absorb_dsweep/pitch11mm_hole5mm_d11nm_k1e-4_q100_7kV_22ms_absorbstop_axisfix
  11 mm  1 µm            fss=7.     t=22.0 ms  2_parallel/fieldFIX3_multi5random_absorb_dsweep/pitch11mm_hole5mm_d1um_k1e-4_q100_7kV_22ms_absorbstop_axisfix
  11 mm  3 µm            fss=7.     t=22.0 ms  2_parallel/fieldFIX3_multi5random_absorb_um/pitch11mm_hole5mm_d3um_k1e-4_q100_7kV_22ms_absorbstop_axisfix
  11 mm  10 µm           fss=253.   t=22.0 ms  2_parallel/fieldFIX3_multi5random_absorb_dsweep/pitch11mm_hole5mm_d10um_k1e-4_q100_7kV_22ms_absorbstop_axisfix
  11 mm  30 µm           fss=6829.  t=22.0 ms  2_parallel/fieldFIX3_multi5random_absorb_dsweep/pitch11mm_hole5mm_d30um_k1e-4_q100_7kV_22ms_absorbstop_axisfix

図:
  final_efficiency.png  効率 = 液滴が吸収した二酸化炭素 ÷ 噴霧した液の体積 [mol/m³]（最後の時刻、縦軸は対数）
  final_absorbed.png    液滴が吸収した二酸化炭素の量 [mol]（最後の時刻、縦軸は対数）
  final_deposited.png   電極に付着した液滴の割合 [%]（最後の時刻）
  final_downstream.png  下流（y < 80 mm）まで行った液滴の割合 [%]（最後の時刻）
  time.png              上の 4 つ（効率・吸収量・付着・下流）の時間変化
  data.csv              1 ms ごとの数値

注意: 液の量（fss と液滴径で決まる）が違う計算どうしでは、吸収量そのものではなく効率で比べる
