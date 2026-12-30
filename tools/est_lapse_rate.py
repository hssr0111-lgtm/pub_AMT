#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#	装置		:	AMeDAS気温データを基にした気温分布解析
#	ファイル名	:	est_lapse_rate.py
#	目的		:	AMeDASバイナリデータから季節・緯度帯別高度減率を実測推定
#	作成		:	2026/05/03
#++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
"""
使用方法:
  python est_lapse_rate.py <開始年> <終了年> <緯度閾値1> <緯度閾値2> <緯度閾値3> <緯度閾値4> [時刻引数...]

  時刻引数なし   : 全時刻（00～23時）
  時刻引数2個   : 単一時間帯  例: 22 5  → 22～05時（深夜またぎ可）
  時刻引数3～4個 : 複数時間帯（各帯の開始時刻を昇順で指定、データ読み込みは1回）
    例(3帯): 6 14 22    → 夜間(22～05) / 昇温(06～13) / 午後(14～21)
    例(4帯): 6 14 18 22 → 夜間(22～05) / 昇温(06～13) / 高温(14～17) / 降温(18～21)

  閾値4値で最大5ゾーンを定義（999.0 は実質「上限なし」）:
    ゾーン1: lat <  閾値1
    ゾーン2: 閾値1 <= lat < 閾値2
    ゾーン3: 閾値2 <= lat < 閾値3
    ゾーン4: 閾値3 <= lat < 閾値4
    ゾーン5: 閾値4 <= lat

推定ロジック:
  各時刻ごとに重回帰  T = b0 + b1*alt + b2*lat + b3*lon  を実施。
  b1 [℃/m] が高度減率推定値。lat/lon を共変量とすることで
  水平温度傾度の影響を除去する。
  各ゾーン・季節・時間帯の全時刻分の b1 を IQR フィルタリング後に中央値集計。

出力:
  時間帯ごとに結果テーブルと cfg 直貼り可能な VALUE 行を表示
"""

import os
import sys
import struct
import calendar
import time
import numpy as np

# ─── 設定（環境に応じて変更） ─────────────────────────────────────────────────
AMEDAS_ROOT = r"U:\AMeDAS"
MIN_POINTS  = 20      # 1時刻あたりの最小有効観測点数
IQR_FACTOR  = 1.5     # 外れ値除去の IQR 係数

# ─── AMeDAS バイナリ定数 ──────────────────────────────────────────────────────
AMD_STRUCT   = struct.Struct('<hihhhh' + 'hBBhh' * 24 + 'h' * 17 + '16x')
IDX_REC_SIZE = 54
AMD_REC_SIZE = 256
TEMP_MISSING = 32767   # int16 欠測値

# ─── 季節定義 ────────────────────────────────────────────────────────────────
SEASONS       = ['WINTER', 'SPRING', 'SUMMER', 'AUTUMN']
SEASON_MONTHS = {
    'SPRING': {3, 4, 5},
    'SUMMER': {6, 7, 8},
    'AUTUMN': {9, 10, 11},
    'WINTER': {12, 1, 2},
}

def get_season(month):
    for s, ms in SEASON_MONTHS.items():
        if month in ms:
            return s
    return 'WINTER'

def get_zone(lat, thresholds):
    for i, t in enumerate(thresholds):
        if lat < t:
            return i + 1
    return len(thresholds) + 1


# ─── 時間帯パース ─────────────────────────────────────────────────────────────

def _make_hours(s, e_excl):
    """s から e_excl の1時間前まで（深夜またぎ対応）のリストを返す"""
    hours = []
    h = s
    while h != e_excl:
        hours.append(h)
        h = (h + 1) % 24
    return hours

def parse_time_bands(time_args):
    """
    Returns: list of (label, hour_indices)
      0 args : [('全時刻', 0-23)]
      2 args : 単一帯 [start, end]（深夜またぎ可）
      3-4 args: 各帯の開始時刻（昇順）→ N帯、夜間帯を先頭に並べ替え
    """
    n = len(time_args)

    if n == 0:
        return [('全時刻', list(range(24)))]

    if n == 1 or n > 4:
        print("エラー: 時刻引数は 0個 / 2個 / 3～4個 で指定してください")
        sys.exit(1)

    if n == 2:
        s, e = int(time_args[0]), int(time_args[1])
        if not (0 <= s <= 23 and 0 <= e <= 23):
            print("エラー: 時刻は 0～23 の範囲で指定してください")
            sys.exit(1)
        hours = _make_hours(s, (e + 1) % 24)
        return [(f'{s:02d}～{e:02d}時', hours)]

    # 3 or 4 args: multi-band
    starts = sorted(int(a) for a in time_args)
    if any(not (0 <= h <= 23) for h in starts):
        print("エラー: 時刻は 0～23 の範囲で指定してください")
        sys.exit(1)

    nb    = len(starts)
    bands = []
    for i in range(nb):
        s     = starts[i]
        e_ex  = starts[(i + 1) % nb]       # 次帯の開始 = この帯の終了+1
        hours = _make_hours(s, e_ex)
        end_h = (e_ex - 1) % 24
        bands.append((f'{s:02d}～{end_h:02d}時', hours))

    # 最後に定義された帯（starts[-1]→starts[0]-1）が夜間帯 → 先頭へ
    return [bands[-1]] + bands[:-1]


# ─── IDX 読み込み ─────────────────────────────────────────────────────────────

def load_idx(year, month):
    """Returns: {stn_id(int): (lat°, lon°, alt_m)} or None"""
    path = os.path.join(AMEDAS_ROOT, str(year), "STNIDX", "IDX",
                        f"IDX{year}.{month:02d}")
    if not os.path.exists(path):
        return None

    stations = {}
    with open(path, 'rb') as f:
        raw = f.read()

    for i in range(len(raw) // IDX_REC_SIZE):
        rec = raw[i * IDX_REC_SIZE:(i + 1) * IDX_REC_SIZE]
        try:
            number = int(rec[0:5].decode('ascii').strip())
            lat_d  = int(rec[37:39].decode('ascii').strip())
            lat_m  = int(rec[39:42].decode('ascii').strip()) / 600.0
            lon_d  = int(rec[42:45].decode('ascii').strip())
            lon_m  = int(rec[45:48].decode('ascii').strip()) / 600.0
            alt_s  = rec[48:52].decode('ascii').strip()
            alt    = float(alt_s) if alt_s else 0.0
            stations[number] = (lat_d + lat_m, lon_d + lon_m, alt)
        except Exception:
            continue

    return stations if stations else None


# ─── AMD 読み込み ─────────────────────────────────────────────────────────────

def load_amd_temps(year, month, valid_stn_ids):
    """Returns: {stn_id: ndarray(days, 24, float32)}  欠測=nan"""
    path = os.path.join(AMEDAS_ROOT, str(year), f"AMD{year}.{month:02d}")
    if not os.path.exists(path):
        return {}

    days = calendar.monthrange(year, month)[1]
    buf  = {}

    with open(path, 'rb') as f:
        raw = f.read()

    for i in range(len(raw) // AMD_REC_SIZE):
        rec  = raw[i * AMD_REC_SIZE:(i + 1) * AMD_REC_SIZE]
        vals = AMD_STRUCT.unpack(rec)
        if vals[0] != 256:
            continue
        sid = vals[1]
        day = vals[5]
        if sid not in valid_stn_ids or not 1 <= day <= days:
            continue
        if sid not in buf:
            buf[sid] = np.full((days, 24), TEMP_MISSING, dtype=np.int16)
        for h in range(24):
            buf[sid][day - 1, h] = vals[6 + h * 5 + 4]

    result = {}
    for sid, arr in buf.items():
        fa = arr.astype(np.float32)
        fa[arr == TEMP_MISSING] = np.nan
        fa /= 10.0
        result[sid] = fa

    return result


# ─── 重回帰 ───────────────────────────────────────────────────────────────────

def regress_lapse_batch(alts, lats, lons, temp_flat):
    """
    temp_flat: (n_steps, n_stn) float32
    Returns: list[float] — 各時刻の b1 [℃/m]（フルランク採用分のみ）
    """
    n_stn  = len(alts)
    X_full = np.column_stack([np.ones(n_stn, dtype=np.float64),
                               alts.astype(np.float64),
                               lats.astype(np.float64),
                               lons.astype(np.float64)])
    betas  = []
    for ti in range(temp_flat.shape[0]):
        t_row = temp_flat[ti]
        valid = ~np.isnan(t_row)
        if valid.sum() < MIN_POINTS:
            continue
        try:
            coef, _, rank, _ = np.linalg.lstsq(X_full[valid],
                                                t_row[valid].astype(np.float64),
                                                rcond=None)
            if rank == 4:
                betas.append(float(coef[1]))
        except Exception:
            pass
    return betas


# ─── IQR 統計 ─────────────────────────────────────────────────────────────────

def robust_stats(values):
    """Returns: (中央値, σ, CI下限, CI上限, n)"""
    if not values:
        return None, None, None, None, 0
    arr     = np.array(values, dtype=np.float64)
    q1, q3  = np.percentile(arr, [25, 75])
    iqr     = q3 - q1
    flt     = arr[(arr >= q1 - IQR_FACTOR * iqr) & (arr <= q3 + IQR_FACTOR * iqr)]
    if len(flt) == 0:
        return None, None, None, None, 0
    med  = float(np.median(flt))
    std  = float(np.std(flt, ddof=1)) if len(flt) > 1 else 0.0
    n    = len(flt)
    ci95 = 1.96 * std / np.sqrt(n) if n > 1 else 0.0
    return med, std, med - ci95, med + ci95, n


# ─── ゾーンラベル ─────────────────────────────────────────────────────────────

def zone_label(z, thresholds):
    lo = thresholds[z - 2] if z > 1 else None
    hi = thresholds[z - 1] if z <= len(thresholds) else None
    if lo is None:
        return f"lat<{hi}°"
    if hi is None or hi >= 999.0:
        return f"lat≥{lo}°"
    return f"{lo}°-{hi}°"


# ─── 1時間帯の結果出力 ────────────────────────────────────────────────────────

def print_band_result(band_label, n_hours, res_band, active_zones, thresholds,
                      start_year, end_year):
    col_w = 22
    sep   = "=" * (10 + col_w * len(active_zones))

    print(sep)
    print(f"  [{band_label}  {n_hours}時間/日]   {start_year}～{end_year}年   [℃/m]")
    print(sep)
    print(f"  {'季節':<8}", end="")
    for z in active_zones:
        print(f"  {zone_label(z, thresholds):>{col_w-2}}", end="")
    print()
    print("-" * (10 + col_w * len(active_zones)))

    table = {}
    for season in SEASONS:
        table[season] = {}
        print(f"  {season:<8}", end="")
        for z in active_zones:
            med, std, _, _, _ = robust_stats(res_band[season][z])
            table[season][z] = med
            cell = f"{med:+.4f} ±{std:.4f}" if med is not None else "---"
            print(f"  {cell:>{col_w-2}}", end="")
        print()

    print()
    print("  ※ IQR フィルタリング後の中央値 ± 標準偏差  [℃/m]")
    print()
    print("  # cfg VALUE （季節順: WINTER / SPRING / SUMMER / AUTUMN）")
    for z in active_zones:
        vals = []
        for s in ['WINTER', 'SPRING', 'SUMMER', 'AUTUMN']:
            m = table[s].get(z)
            vals.append(f"{m:.4f}" if m is not None else "0.0000")
        print(f"  VALUE{z}   = {'/'.join(vals)}")

    return table


# ─── メイン ───────────────────────────────────────────────────────────────────

def main():
    if len(sys.argv) < 7:
        print(__doc__)
        sys.exit(1)

    start_year = int(sys.argv[1])
    end_year   = int(sys.argv[2])
    thresholds = [float(sys.argv[i]) for i in range(3, 7)]
    n_zones    = len(thresholds) + 1

    bands = parse_time_bands(sys.argv[7:])

    print(f"期間      : {start_year}～{end_year}年")
    print(f"緯度閾値  : {' / '.join(str(t) for t in thresholds)}")
    if len(bands) == 1:
        print(f"時刻      : {bands[0][0]}  ({len(bands[0][1])}時間/日)")
    else:
        for lbl, hrs in bands:
            print(f"  時間帯  : {lbl}  ({len(hrs)}時間/日)")
    print(f"AMEDAS    : {AMEDAS_ROOT}")
    print(f"最小点数  : {MIN_POINTS}")
    print()

    # results[band_label][season][zone] = [b1, ...]
    results = {
        lbl: {s: {z: [] for z in range(1, n_zones + 1)} for s in SEASONS}
        for lbl, _ in bands
    }

    total = (end_year - start_year + 1) * 12
    done  = 0
    t0    = time.time()

    for year in range(start_year, end_year + 1):
        for month in range(1, 13):
            done += 1
            elapsed = time.time() - t0
            eta     = elapsed / done * (total - done) if done > 0 else 0.0
            print(f"\r{year}/{month:02d}  [{done}/{total}]"
                  f"  経過:{elapsed:5.0f}s  残:{eta:5.0f}s   ",
                  end='', flush=True)

            season = get_season(month)

            stations = load_idx(year, month)
            if not stations:
                continue
            temps = load_amd_temps(year, month, set(stations.keys()))
            if not temps:
                continue

            stn_ids   = sorted(temps.keys())
            stn_lats  = np.array([stations[s][0] for s in stn_ids])
            stn_lons  = np.array([stations[s][1] for s in stn_ids])
            stn_alts  = np.array([stations[s][2] for s in stn_ids])
            stn_zones = np.array([get_zone(stations[s][0], thresholds) for s in stn_ids])

            days     = calendar.monthrange(year, month)[1]
            n_stn    = len(stn_ids)
            temp_arr = np.full((n_stn, days, 24), np.nan, dtype=np.float32)
            for si, sid in enumerate(stn_ids):
                temp_arr[si] = temps[sid]

            # 帯ごとに回帰（AMeDAS 読み込みは上記1回で共用）
            for band_label, band_hours in bands:
                h_idx     = np.array(band_hours, dtype=np.int32)
                temp_flat = temp_arr[:, :, h_idx].reshape(n_stn, -1).T  # (days*n_h, n_stn)

                for z in range(1, n_zones + 1):
                    zmask = (stn_zones == z)
                    if zmask.sum() < MIN_POINTS:
                        continue
                    betas = regress_lapse_batch(
                        stn_alts[zmask], stn_lats[zmask], stn_lons[zmask],
                        temp_flat[:, zmask]
                    )
                    results[band_label][season][z].extend(betas)

    elapsed_total = time.time() - t0
    print(f"\r完了  [{total}/{total}]  経過:{elapsed_total:.0f}s" + " " * 20)
    print()

    active_zones = [z for z in range(1, n_zones + 1)
                    if any(results[lbl][s][z] for lbl, _ in bands for s in SEASONS)]

    # ─── 時間帯別テーブル ─────────────────────────────────────────────────────
    all_tables = {}
    for band_label, band_hours in bands:
        all_tables[band_label] = print_band_result(
            band_label, len(band_hours),
            results[band_label], active_zones, thresholds,
            start_year, end_year
        )
        print()

    # ─── 詳細統計 ─────────────────────────────────────────────────────────────
    col_w = 22
    sep   = "=" * (10 + col_w * len(active_zones))
    print(sep)
    print("  詳細統計")
    print(sep)
    for band_label, _ in bands:
        print(f"\n  【{band_label}】")
        for season in SEASONS:
            for z in active_zones:
                med, std, ci_lo, ci_hi, n = robust_stats(results[band_label][season][z])
                if n == 0:
                    continue
                print(f"  {season:<8} ゾーン{z} ({zone_label(z, thresholds):<12}) : "
                      f"中央値={med:+.4f}  σ={std:.4f}  "
                      f"95%CI=[{ci_lo:+.4f}, {ci_hi:+.4f}]  n={n:,}")

    print()
    print("処理完了")


if __name__ == "__main__":
    main()
