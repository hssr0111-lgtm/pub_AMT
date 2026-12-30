#+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#	装置		:	AMeDAS気温データを基にした気温分布解析
#	ファイル名	:	stdat_stat.py
#	目的		:	*stdat.nc を読み込んで年月×観測点の統計TSVを出力
#	作成		:	2026/05/01	渡辺　裕朗
#+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
stdat_stat.py - *stdat.nc を読み込んで年月×観測点の統計TSVを出力

出力形式:
  行: 年月×観測点
  列: 固定列 + 時刻グループ(全体/0-6/7-12/13-18/19-23)×10統計列

使用方法:
    python stdat_stat.py <stdat.nc> [<stdat.nc> ...]
"""

import sys
import os
import numpy as np
from datetime import datetime, timezone
import netCDF4 as nc_lib

FILL_VALUE      = -9999.0
FILL_THRESHOLD  = -9000.0   # この値以下はfill_value扱い

TIME_GROUPS = [
    ("全体",     None, None),
    ("0-5時",       0,    6),
    ("6-10時",      6,   11),
    ("11-16時",    11,   17),
    ("17-21時",    17,   22),
    ("22-23時",    22,   24),
]

OBS_COLS = ["obs_count", "obs_mean", "obs_min", "obs_max"]

DIFF_COLS = ["diff_mean", "diff_min", "diff_max", "diff_std", "diff_p50", "diff_p99"]

LOOCV_DIFF_COLS = ["loocv_mean", "loocv_min", "loocv_max", "loocv_std", "loocv_p50", "loocv_p99"]

# グループあたりの列数: obs×4 + interp差分×6 + loocv差分×6 = 16
GROUP_NCOLS = len(OBS_COLS) + len(DIFF_COLS) + len(LOOCV_DIFF_COLS)

LAPSE_RATE = -6.5 / 1000.0  # ℃/m（乾燥断熱減率近似）

FIXED_HEADER = [
    "ID", "観測点名", "緯度", "経度",
    "メッシュY", "メッシュX", "観測点高度", "メッシュ高度", "高度差", "lapse_rate_bias", "年月",
]


def compute_obs_stats(obs_arr):
    """obs_tempの基本統計4列を返す（obs_count, obs_mean, obs_min, obs_max）"""
    valid_obs = obs_arr[obs_arr > FILL_THRESHOLD]
    if len(valid_obs) == 0:
        return ["0", "", "", ""]
    return [
        str(len(valid_obs)),
        f"{float(np.mean(valid_obs)):.4f}",
        f"{float(np.min(valid_obs)):.4f}",
        f"{float(np.max(valid_obs)):.4f}",
    ]


def compute_diff_stats(obs_arr, pred_arr):
    """差分(pred - obs)の6統計列を返す（両方有効な時刻のみ）"""
    mask = (obs_arr > FILL_THRESHOLD) & (pred_arr > FILL_THRESHOLD)
    if not np.any(mask):
        return [""] * 6
    diff = pred_arr[mask] - obs_arr[mask]
    ddof = 1 if len(diff) > 1 else 0
    return [
        f"{float(np.mean(diff)):.4f}",
        f"{float(np.min(diff)):.4f}",
        f"{float(np.max(diff)):.4f}",
        f"{float(np.std(diff, ddof=ddof)):.4f}",
        f"{float(np.percentile(diff, 50)):.4f}",
        f"{float(np.percentile(diff, 99)):.4f}",
    ]


def decode_entity_name(name_row):
    """NC_CHAR配列行(shape=64)を文字列にデコード（UTF-8、旧版の出力はShift-JIS）"""
    raw = np.asarray(name_row).tobytes().rstrip(b"\x00")
    for enc in ("utf-8", "shift-jis"):
        try:
            return raw.decode(enc)
        except UnicodeDecodeError:
            continue
    return raw.decode("latin-1", errors="replace")

def process_nc(nc_path):
    tsv_path = os.path.splitext(nc_path)[0] + ".tsv"

    ds = nc_lib.Dataset(nc_path, "r")

    # 時間軸 → datetime リスト（num2dateでNC_INT64型の差異を吸収）
    time_var  = ds.variables["time"]
    time_cft  = nc_lib.num2date(time_var[:], units=time_var.units,
                                calendar=getattr(time_var, "calendar", "standard"))
    times_dt  = [datetime(t.year, t.month, t.day, t.hour, tzinfo=timezone.utc)
                 for t in np.asarray(time_cft).ravel()]
    hours_arr = np.array([t.hour for t in times_dt], dtype=np.int32)

    # 観測点属性
    entity_ids    = np.asarray(ds.variables["entity_id"][:],   dtype=np.int32)
    entity_names  = ds.variables["entity_name"][:]             # (entity, 64) char
    lats          = np.asarray(ds.variables["lat"][:],         dtype=np.float32)
    lons          = np.asarray(ds.variables["lon"][:],         dtype=np.float32)
    alts          = np.asarray(ds.variables["alt"][:],         dtype=np.float32)
    mesh_xs       = np.asarray(ds.variables["mesh_x"][:],      dtype=np.int32)
    mesh_ys       = np.asarray(ds.variables["mesh_y"][:],      dtype=np.int32)
    alt_meshs     = np.asarray(ds.variables["alt_mesh"][:],    dtype=np.float32)

    # データ (time, entity)
    obs_raw    = ds.variables["obs_temp"][:]
    interp_raw = ds.variables["interp_temp"][:]
    loocv_raw  = ds.variables["loocv_temp"][:] if "loocv_temp" in ds.variables else None
    ds.close()

    def _to_array(raw):
        if raw is None:
            return None
        arr = raw.filled(FILL_VALUE) if hasattr(raw, "filled") else np.asarray(raw)
        return np.asarray(arr, dtype=np.float32)

    obs_all    = _to_array(obs_raw)
    interp_all = _to_array(interp_raw)
    loocv_all  = _to_array(loocv_raw)   # None if not in file

    # 観測点名デコード
    n_entities     = len(entity_ids)
    station_names  = [decode_entity_name(entity_names[i]) for i in range(n_entities)]

    # 年月リスト（昇順）
    ym_list = sorted(set((t.year, t.month) for t in times_dt))

    # ヘッダ行1: 固定列 + グループ名（各16列に跨る）
    hdr1 = FIXED_HEADER[:]
    for gname, _, _ in TIME_GROUPS:
        hdr1 += [f"<{gname}>"] + [""] * (GROUP_NCOLS - 1)

    # ヘッダ行2: 固定列 + obs×4 + interp差分×6 + loocv差分×6 をグループ数分
    hdr2 = FIXED_HEADER[:]
    for _ in TIME_GROUPS:
        hdr2 += OBS_COLS + DIFF_COLS + LOOCV_DIFF_COLS

    with open(tsv_path, "w", encoding="utf-8-sig", newline="\n") as f:
        f.write("\t".join(hdr1) + "\n")
        f.write("\t".join(hdr2) + "\n")

        for (y, m) in ym_list:
            ym_mask   = np.array(
                [t.year == y and t.month == m for t in times_dt], dtype=bool
            )
            ym_hours  = hours_arr[ym_mask]
            obs_ym    = obs_all[ym_mask]                                    # (T_ym, entity)
            interp_ym = interp_all[ym_mask]                                 # (T_ym, entity)
            loocv_ym  = loocv_all[ym_mask] if loocv_all is not None else None

            for s in range(n_entities):
                alt_diff   = float(alt_meshs[s]) - float(alts[s])
                lapse_bias = alt_diff * LAPSE_RATE
                fixed = [
                    str(int(entity_ids[s])),
                    station_names[s],
                    f"{float(lats[s]):.4f}",
                    f"{float(lons[s]):.4f}",
                    str(int(mesh_ys[s])),
                    str(int(mesh_xs[s])),
                    f"{float(alts[s]):.1f}",
                    f"{float(alt_meshs[s]):.1f}",
                    f"{alt_diff:.1f}",
                    f"{lapse_bias:.4f}",
                    f"{y:04d}{m:02d}",
                ]

                row = fixed[:]
                for _, h0, h1 in TIME_GROUPS:
                    if h0 is None:
                        t_mask = np.ones(len(ym_hours), dtype=bool)
                    else:
                        t_mask = (ym_hours >= h0) & (ym_hours < h1)

                    obs_g    = obs_ym[t_mask, s]
                    interp_g = interp_ym[t_mask, s]
                    row += compute_obs_stats(obs_g)
                    row += compute_diff_stats(obs_g, interp_g)
                    if loocv_ym is not None:
                        row += compute_diff_stats(obs_g, loocv_ym[t_mask, s])
                    else:
                        row += [""] * len(LOOCV_DIFF_COLS)

                f.write("\t".join(row) + "\n")

    print(f"出力完了: {tsv_path}")


def main():
    if len(sys.argv) < 2:
        print("Usage: python stdat_stat.py <stdat.nc> [<stdat.nc> ...]")
        sys.exit(1)

    for path in sys.argv[1:]:
        if not os.path.isfile(path):
            print(f"ファイルが見つかりません: {path}", file=sys.stderr)
            continue
        print(f"処理中: {path}")
        try:
            process_nc(path)
        except Exception as e:
            print(f"エラー: {path}: {e}", file=sys.stderr)
            raise


if __name__ == "__main__":
    main()
