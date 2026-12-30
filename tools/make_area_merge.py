#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
make_area_merge.py
AMT 解析出力 (pass 分割) を全エリア統合月別 TSV に変換する

使用法:
    python make_area_merge.py <入力ディレクトリ> <出力ディレクトリ> <ファイルプレフィックス>

例:
    python make_area_merge.py ^
        C:\\AMT_RES\\20260515_北海道_1979-2025_冬\\ ^
        C:\\AMT_ANALYZE2\\01_merge\\ ^
        HOK250_ALLMUNI_P
"""

import sys
import os
import re
import ctypes
import importlib
from collections import defaultdict
from datetime import datetime, timezone

# =============================================================================
# 定数
# =============================================================================

# 閾値[℃] → ラベル。ファイル内の列位置は各ファイルの閾値ヘッダから求める
THR_LABEL = {-30: 'm30', -25: 'm25', -20: 'm20', -15: 'm15', -10: 'm10', -5: 'm05', 0: '000', 5: 'p05', 10: 'p10', 15: 'p15'}

# threshold_lo 出力対象: lo_m25..lo_000
THR_LO_OUT = [(t, THR_LABEL[t]) for t in (-25, -20, -15, -10, -5, 0)]
# threshold_hi 出力対象: hi_p05
THR_HI_OUT = [(5, 'p05')]

# prob_lo/hi も threshold と同じ
PROB_LO_OUT = THR_LO_OUT
PROB_HI_OUT = THR_HI_OUT

# prob_hist は全 10 閾値
PROB_HIST_ALL = list(THR_LABEL)

# threshold ファイルの raw メトリクス (ファイル内カラム順)
THR_RAW = ['exist_steps', 'area_mean_mesh', 'area_max_mesh', 'disappear_count', 'appear_count']
# 算出追加メトリクス
THR_COMPUTED = ['area_mean_ratio', 'area_max_ratio']
THR_ALL = THR_RAW + THR_COMPUTED

# prob ファイルのメトリクス (ファイル内カラム順)
# 逐次(count), 比率%(ratio), 最大(prob_max), 平均(prob_mean)
PROB_METRICS = ['positive_area_count', 'positive_area_ratio', 'prob_max', 'prob_mean']

# prob_hist 出力メトリクス
PROB_HIST_METRICS = [
    'hist_eq_00_area_ratio',
    'hist_gt_00_area_ratio',
    'hist_gt_05_area_ratio',
    'hist_gt_10_area_ratio',
    'hist_gt_20_area_ratio',
    'hist_gt_50_area_ratio',
    'hist_p50_prob',
    'hist_p90_prob',
]

# temp_stat メトリクス名 (出力ファイル名にそのまま使用)
TEMP_STAT_VARS = [
    ('temp_avg', 'avg', 'mean'),
    ('temp_min', 'temp_min', 'min'),
    ('temp_max', 'temp_max', 'max'),
]

# temp_hist 分位点
TEMP_HIST_QUANTILES = [
    ('temp_p05',    0.05),
    ('temp_p10',    0.10),
    ('temp_median', 0.50),
    ('temp_p90',    0.90),
    ('temp_p95',    0.95),
]


# =============================================================================
# ユーティリティ
# =============================================================================

def get_short_path(long_path):
    """日本語パスを Windows 短縮パス (8.3 形式) に変換する"""
    try:
        buf = ctypes.create_unicode_buffer(512)
        needed = ctypes.windll.kernel32.GetShortPathNameW(str(long_path), buf, 512)
        if needed > 0 and needed <= 512:
            return buf.value
    except Exception:
        pass
    return long_path


def write_tsv(path, header_cols, rows, float_fmt=None):
    """UTF-8 BOMなし CR+LF で TSV を書き出す"""
    if float_fmt is None:
        float_fmt = lambda v: f'{v:.4f}'
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w', encoding='utf-8', newline='') as f:
        f.write('\t'.join(header_cols) + '\r\n')
        for row in rows:
            parts = []
            for v in row:
                if v is None:
                    parts.append('')
                elif isinstance(v, float):
                    parts.append(float_fmt(v))
                else:
                    parts.append(str(v))
            f.write('\t'.join(parts) + '\r\n')


def decode_nc_names(var):
    """netCDF4 の文字配列変数 (shape: N×strlen) をリストに変換する"""
    result = []
    data = var[:]
    for i in range(data.shape[0]):
        row_bytes = b''.join(bytes(b) for b in data[i, :])
        null_pos = row_bytes.find(b'\x00')
        if null_pos >= 0:
            row_bytes = row_bytes[:null_pos]
        result.append(row_bytes.decode('utf-8', errors='replace').strip())
    return result


def open_nc(nc_path):
    """netCDF4.Dataset を開く。日本語パスは短縮パスに変換してリトライする"""
    import netCDF4 as nc
    try:
        return nc.Dataset(nc_path)
    except Exception:
        short = get_short_path(nc_path)
        return nc.Dataset(short)


def build_ym_groups(times_list):
    """times_list (seconds since epoch) を {(year, month): [t_idx, ...]} に変換する"""
    groups = defaultdict(list)
    for t_idx, ts in enumerate(times_list):
        dt = datetime.fromtimestamp(int(ts), tz=timezone.utc)
        groups[(dt.year, dt.month)].append(t_idx)
    return groups


# =============================================================================
# 自動検出・マニフェスト読み込み
# =============================================================================

def discover_passes_and_range(input_dir, prefix):
    """
    入力ディレクトリからパス番号と日付範囲文字列を自動検出する

    Returns:
        date_range (str): "1979-2025_1-2-3-12" 形式
        passes (list): [('01', 'HOK250_ALLMUNI_P01'), ...]
    """
    pattern = re.compile(
        r'^' + re.escape(prefix) + r'(\d+)_(.+?)_prob_lo_monthly\.txt$'
    )
    date_range = None
    pass_nums = []

    for fname in os.listdir(input_dir):
        m = pattern.match(fname)
        if m:
            num = m.group(1)
            dr = m.group(2)
            pass_nums.append(num)
            if date_range is None:
                date_range = dr

    if not pass_nums:
        raise FileNotFoundError(
            f"入力ディレクトリにマッチするファイルが見つかりません: {input_dir}\n"
            f"プレフィックス: {prefix}"
        )

    pass_nums.sort()
    passes = [(n, f'{prefix}{n}') for n in pass_nums]
    return date_range, passes


def read_manifest(input_dir):
    """hok_allmuni_manifest.tsv を読み込む"""
    path = os.path.join(input_dir, 'hok_allmuni_manifest.tsv')
    rows = []
    with open(path, 'r', encoding='utf-8') as f:
        header = None
        for line in f:
            cols = line.rstrip('\r\n').split('\t')
            if header is None:
                header = cols
                continue
            row = dict(zip(header, cols))
            rows.append(row)
    return rows


def build_area_order(manifest_rows):
    """
    マニフェストから canonical なエリア順を構築する
    全域 (pass=0) を先頭として pass/area_no 昇順

    Returns:
        list of dict: column_no, jis, area, pass_no, cfg, file_key_st, area_no
    """
    areas = [{
        'column_no': 1, 'jis': '', 'area': '全域',
        'pass_no': 0, 'cfg': '', 'file_key_st': '', 'area_no': 0,
    }]
    for col, row in enumerate(
        sorted(manifest_rows,
               key=lambda r: (int(r.get('pass', 0)), int(r.get('area_no', 0)))),
        start=2
    ):
        areas.append({
            'column_no': col,
            'jis': row.get('jis', ''),
            'area': row.get('area', ''),
            'pass_no': int(row.get('pass', 0)),
            'cfg': row.get('cfg', ''),
            'file_key_st': row.get('file_key_st', ''),
            'area_no': int(row.get('area_no', 0)),
        })
    return areas


# =============================================================================
# ヘッダ解析ユーティリティ
# =============================================================================

def parse_threshold_row(cols, start, path):
    """
    ヘッダの閾値行 ("-30℃" 等) から {閾値[℃]: ファイル内の閾値番号} を作る

    同じ閾値が再出現したら (次エリアの繰り返し) 打ち切る
    """
    index = {}
    for col in cols[start:]:
        m = re.match(r'\s*([+-]?\d+)\s*℃', col)
        if not m:
            continue
        temp = int(m.group(1))
        if temp in index:
            break
        index[temp] = len(index)
    if not index:
        raise ValueError(f'閾値ヘッダを解析できません: {path}')
    return index


def parse_threshold_header(path):
    """
    threshold_stat_monthly.txt のヘッダを解析する

    Returns:
        n_areas (int): ファイル内エリア数 (全域含む)
        n_thresholds (int): 閾値数
        area_names (list[str]): エリア名リスト (index 0 = 全域)
        thr_index (dict): 閾値[℃] → ファイル内の閾値番号
    """
    with open(path, 'r', encoding='utf-8') as f:
        lines = [f.readline().rstrip('\r\n').split('\t') for _ in range(5)]

    # L1: HSSAMEDAS_AREA_STAT  AREAS=32  BITS=10
    n_areas_pass, n_thresholds = 32, 10
    for col in lines[1]:
        m = re.match(r'AREAS=(\d+)', col)
        if m:
            n_areas_pass = int(m.group(1))
        m = re.match(r'BITS=(\d+)', col)
        if m:
            n_thresholds = int(m.group(1))

    n_areas = n_areas_pass + 1  # 全域含む

    # L3: エリア名 (col 3 + a*5 に出現, 最初の閾値グループ分のみ取得)
    l3 = lines[3]
    area_names = []
    for a in range(n_areas):
        col_idx = 3 + a * 5
        name = l3[col_idx].strip() if col_idx < len(l3) else ''
        area_names.append(name)

    return n_areas, n_thresholds, area_names, parse_threshold_row(lines[2], 1, path)


def parse_prob_header(path):
    """
    prob_monthly.txt のヘッダを解析する

    Returns:
        n_areas (int), n_thresholds (int), area_names (list[str]), thr_index (dict)
    """
    with open(path, 'r', encoding='utf-8') as f:
        lines = [f.readline().rstrip('\r\n').split('\t') for _ in range(4)]

    # L2: エリア名行 (col 0 = ラベル, col 1 = 全域, col 5 = 次エリア, ...)
    l2 = lines[2]
    area_names = []
    a = 0
    while True:
        col_idx = 1 + a * 4
        if col_idx >= len(l2):
            break
        name = l2[col_idx].strip()
        if not name:
            break
        # 全域が再出現したら次の閾値グループ: 停止
        if a > 0 and name == area_names[0]:
            break
        area_names.append(name)
        a += 1

    n_areas = len(area_names)
    n_thresholds = (len(l2) - 1) // (n_areas * 4) if n_areas > 0 else 10

    return n_areas, n_thresholds, area_names, parse_threshold_row(lines[1], 1, path)


def parse_histgram_header(path):
    """
    prob_histgram.txt のヘッダを解析する

    Returns:
        n_areas (int), n_thresholds (int), area_names (list[str]), thr_index (dict)
    """
    with open(path, 'r', encoding='utf-8') as f:
        lines = [f.readline().rstrip('\r\n').split('\t') for _ in range(3)]

    # L1: エリア名行 (col 2 + a*n_thr に出現)
    # L2: 年月, BIN, 閾値ラベル × n_areas

    l2 = lines[2]
    # L2[2..] の閾値ラベルが繰り返す周期 = n_thresholds
    first_thr = l2[2].strip() if len(l2) > 2 else ''
    n_thresholds = 0
    for c in range(2, len(l2)):
        v = l2[c].strip()
        if not v:
            break
        if n_thresholds > 0 and v == first_thr:
            break
        n_thresholds += 1
    if n_thresholds == 0:
        n_thresholds = 10

    l1 = lines[1]
    area_names = []
    a = 0
    while True:
        col_idx = 2 + a * n_thresholds
        if col_idx >= len(l1):
            break
        name = l1[col_idx].strip()
        if not name:
            break
        area_names.append(name)
        a += 1

    return len(area_names), n_thresholds, area_names, parse_threshold_row(l2, 2, path)


# =============================================================================
# threshold_lo/hi_stat_monthly.txt 処理
# =============================================================================

def process_threshold_files(passes, area_order, input_dir, output_dir,
                            file_base, date_range, land_pixels_map):
    """threshold_lo/hi_stat_monthly.txt を処理して TSV を出力する"""
    print("  threshold ファイル処理中...")

    out_area_names = [a['area'] for a in area_order]

    for direction, out_targets in [('lo', THR_LO_OUT), ('hi', THR_HI_OUT)]:

        # {(year, month): {area_name: {col_key: value}}}
        mdata = defaultdict(lambda: defaultdict(dict))

        for pass_num, file_key in passes:
            is_first_pass = (pass_num == passes[0][0])
            fname = f'{file_key}_{date_range}_threshold_{direction}_stat_monthly.txt'
            path = os.path.join(input_dir, fname)
            if not os.path.exists(path):
                print(f"    警告: {fname} なし。スキップ。")
                continue

            n_areas, n_thresholds, area_names_in, thr_index = parse_threshold_header(path)

            with open(path, 'r', encoding='utf-8') as f:
                for line_no, line in enumerate(f):
                    if line_no < 5:
                        continue
                    cols = line.rstrip('\r\n').split('\t')
                    if len(cols) < 3:
                        continue
                    try:
                        year, month = int(cols[0]), int(cols[1])
                    except ValueError:
                        continue
                    ym = (year, month)

                    for temp, thr_label in out_targets:
                        t_idx = thr_index.get(temp)
                        if t_idx is None:
                            continue    # このファイルには該当閾値がない
                        for a_idx, aname in enumerate(area_names_in):
                            if not aname:
                                continue
                            # 全域は先頭 pass の値を採用
                            if aname == '全域' and not is_first_pass:
                                continue

                            base = 3 + t_idx * (n_areas * 5) + a_idx * 5
                            if base + 4 >= len(cols):
                                continue
                            try:
                                exist   = int(cols[base])
                                avg_m   = int(cols[base + 1])
                                max_m   = int(cols[base + 2])
                                disapp  = int(cols[base + 3])
                                appear  = int(cols[base + 4])
                            except ValueError:
                                continue

                            pfx = f'{direction}_{thr_label}'
                            mdata[ym][aname][pfx + '_exist_steps']    = exist
                            mdata[ym][aname][pfx + '_area_mean_mesh'] = avg_m
                            mdata[ym][aname][pfx + '_area_max_mesh']  = max_m
                            mdata[ym][aname][pfx + '_appear_count']   = appear
                            mdata[ym][aname][pfx + '_disappear_count']= disapp

        # 比率メトリクス算出
        for ym, area_dict in mdata.items():
            for aname, metrics in area_dict.items():
                lp = land_pixels_map.get(aname)
                for t_idx, thr_label in out_targets:
                    pfx = f'{direction}_{thr_label}'
                    avg_m = metrics.get(pfx + '_area_mean_mesh')
                    max_m = metrics.get(pfx + '_area_max_mesh')
                    if lp and lp > 0 and avg_m is not None:
                        metrics[pfx + '_area_mean_ratio'] = avg_m / lp
                        metrics[pfx + '_area_max_ratio']  = (max_m / lp
                                                              if max_m is not None else None)
                    else:
                        metrics[pfx + '_area_mean_ratio'] = None
                        metrics[pfx + '_area_max_ratio']  = None

        ym_list = sorted(mdata.keys())
        header = ['year', 'month'] + out_area_names

        for t_idx, thr_label in out_targets:
            for metric in THR_ALL:
                col_key = f'{direction}_{thr_label}_{metric}'
                fname = f'{file_base}_threshold_{direction}_{thr_label}_{metric}_monthly.tsv'
                out_path = os.path.join(output_dir, 'threshold', fname)
                is_ratio = metric in ('area_mean_ratio', 'area_max_ratio')
                fmt = (lambda v: f'{v:.6f}') if is_ratio else None
                rows = []
                for ym in ym_list:
                    row = [ym[0], ym[1]]
                    for a in area_order:
                        v = mdata[ym].get(a['area'], {}).get(col_key)
                        row.append(v)
                    rows.append(row)
                write_tsv(out_path, header, rows, float_fmt=fmt)

        print(f"    threshold_{direction}: {len(out_targets)} 閾値 × {len(THR_ALL)} メトリクス 完了")


# =============================================================================
# prob_lo/hi_monthly.txt 処理
# =============================================================================

def process_prob_files(passes, area_order, input_dir, output_dir, file_base, date_range):
    """prob_lo/hi_monthly.txt を処理して TSV を出力する"""
    print("  prob ファイル処理中...")

    out_area_names = [a['area'] for a in area_order]

    for direction, out_targets in [('lo', PROB_LO_OUT), ('hi', PROB_HI_OUT)]:

        mdata = defaultdict(lambda: defaultdict(dict))

        for pass_num, file_key in passes:
            is_first_pass = (pass_num == passes[0][0])
            fname = f'{file_key}_{date_range}_prob_{direction}_monthly.txt'
            path = os.path.join(input_dir, fname)
            if not os.path.exists(path):
                print(f"    警告: {fname} なし。スキップ。")
                continue

            n_areas, n_thresholds, area_names_in, thr_index = parse_prob_header(path)

            with open(path, 'r', encoding='utf-8') as f:
                for line_no, line in enumerate(f):
                    if line_no < 4:
                        continue
                    cols = line.rstrip('\r\n').split('\t')
                    if not cols or not cols[0]:
                        continue
                    m = re.match(r'(\d{4})/(\d{2})', cols[0])
                    if not m:
                        continue
                    year, month = int(m.group(1)), int(m.group(2))
                    ym = (year, month)

                    for temp, thr_label in out_targets:
                        t_idx = thr_index.get(temp)
                        if t_idx is None:
                            continue    # このファイルには該当閾値がない
                        for a_idx, aname in enumerate(area_names_in):
                            if aname == '全域' and not is_first_pass:
                                continue

                            base = 1 + t_idx * (n_areas * 4) + a_idx * 4
                            if base + 3 >= len(cols):
                                continue
                            try:
                                count = int(cols[base])
                                ratio = float(cols[base + 1])
                                pmax  = float(cols[base + 2])
                                pmean = float(cols[base + 3])
                            except ValueError:
                                continue

                            pfx = f'{direction}_{thr_label}'
                            mdata[ym][aname][pfx + '_positive_area_count'] = count
                            mdata[ym][aname][pfx + '_positive_area_ratio'] = ratio
                            mdata[ym][aname][pfx + '_prob_max']            = pmax
                            mdata[ym][aname][pfx + '_prob_mean']           = pmean

        ym_list = sorted(mdata.keys())
        header = ['year', 'month'] + out_area_names

        for t_idx, thr_label in out_targets:
            for metric in PROB_METRICS:
                col_key = f'{direction}_{thr_label}_{metric}'
                fname = f'{file_base}_prob_{direction}_{thr_label}_{metric}_monthly.tsv'
                out_path = os.path.join(output_dir, 'prob', fname)
                rows = []
                for ym in ym_list:
                    row = [ym[0], ym[1]]
                    for a in area_order:
                        v = mdata[ym].get(a['area'], {}).get(col_key)
                        row.append(v)
                    rows.append(row)
                write_tsv(out_path, header, rows, float_fmt=lambda v: f'{v:.2f}')

        print(f"    prob_{direction}: {len(out_targets)} 閾値 × {len(PROB_METRICS)} メトリクス 完了")


# =============================================================================
# prob_lo/hi_histgram.txt 処理
# =============================================================================

def _hist_metrics(bv):
    """
    BIN 値リスト (長さ 21, BIN 0..100 の面積比率%) から
    PROB_HIST_METRICS に対応する値の dict を返す

    bv[0] = BIN 0  (prob = 0%)
    bv[1] = BIN 5  (0% < prob <= 5%)
    bv[2] = BIN 10 (5% < prob <= 10%)
    ...
    bv[20]= BIN 100 (95% < prob <= 100%)
    """
    hist_eq_00 = bv[0]
    hist_gt_00 = sum(bv[1:])     # prob > 0%
    hist_gt_05 = sum(bv[2:])     # prob > 5%  (BIN 10 以上)
    hist_gt_10 = sum(bv[3:])     # prob > 10% (BIN 15 以上)
    hist_gt_20 = sum(bv[5:])     # prob > 20% (BIN 25 以上)
    hist_gt_50 = sum(bv[11:])    # prob > 50% (BIN 55 以上)

    total = sum(bv)

    def find_q(q):
        if total <= 0:
            return None
        target = total * q
        cum = 0.0
        for i, v in enumerate(bv):
            cum += v
            if cum >= target:
                return float(i * 5)
        return float((len(bv) - 1) * 5)

    return {
        'hist_eq_00_area_ratio': hist_eq_00,
        'hist_gt_00_area_ratio': hist_gt_00,
        'hist_gt_05_area_ratio': hist_gt_05,
        'hist_gt_10_area_ratio': hist_gt_10,
        'hist_gt_20_area_ratio': hist_gt_20,
        'hist_gt_50_area_ratio': hist_gt_50,
        'hist_p50_prob': find_q(0.50),
        'hist_p90_prob': find_q(0.90),
    }


def process_prob_hist_files(passes, area_order, input_dir, output_dir, file_base, date_range):
    """prob_lo/hi_histgram.txt を処理して TSV を出力する"""
    print("  prob_hist ファイル処理中...")

    out_area_names = [a['area'] for a in area_order]

    for direction in ['lo', 'hi']:

        # {(year, month): {area_name: {thr_label: {metric: value}}}}
        mdata = {}

        for pass_num, file_key in passes:
            is_first_pass = (pass_num == passes[0][0])
            fname = f'{file_key}_{date_range}_prob_{direction}_histgram.txt'
            path = os.path.join(input_dir, fname)
            if not os.path.exists(path):
                print(f"    警告: {fname} なし。スキップ。")
                continue

            n_areas, n_thresholds, area_names_in, thr_index = parse_histgram_header(path)

            # {(ym, a_idx, 閾値[℃]): [bv0..bv20]}
            pass_bins = defaultdict(lambda: [0.0] * 21)

            with open(path, 'r', encoding='utf-8') as f:
                for line_no, line in enumerate(f):
                    if line_no < 3:
                        continue
                    cols = line.rstrip('\r\n').split('\t')
                    if len(cols) < 2:
                        continue
                    m = re.match(r'(\d{4})/(\d{2})', cols[0])
                    if not m:
                        continue
                    year, month = int(m.group(1)), int(m.group(2))
                    ym = (year, month)
                    try:
                        bin_val = int(cols[1])  # 0, 5, 10, ..., 100
                    except ValueError:
                        continue

                    slot = bin_val // 5  # BIN 0→0, BIN 5→1, ...

                    for a_idx in range(n_areas):
                        for temp in PROB_HIST_ALL:
                            t_idx = thr_index.get(temp)
                            if t_idx is None:
                                continue
                            col_idx = 2 + a_idx * n_thresholds + t_idx
                            if col_idx >= len(cols):
                                continue
                            try:
                                v = float(cols[col_idx])
                            except ValueError:
                                v = 0.0
                            pass_bins[(ym, a_idx, temp)][slot] = v

            # pass_bins → mdata に格納
            for (ym, a_idx, temp), bv in pass_bins.items():
                aname = area_names_in[a_idx] if a_idx < len(area_names_in) else ''
                if not aname:
                    continue
                aname = '全域' if aname == '全領域' else aname
                # 全域は先頭 pass のみ採用
                if aname == '全域' and not is_first_pass:
                    continue
                if ym not in mdata:
                    mdata[ym] = {}
                if aname not in mdata[ym]:
                    mdata[ym][aname] = {}
                thr_label = THR_LABEL[temp]
                mdata[ym][aname][thr_label] = _hist_metrics(bv)

        ym_list = sorted(mdata.keys())
        header = ['year', 'month'] + out_area_names

        for temp in PROB_HIST_ALL:
            thr_label = THR_LABEL[temp]
            for metric in PROB_HIST_METRICS:
                fname = f'{file_base}_prob_{direction}_{thr_label}_{metric}_monthly.tsv'
                out_path = os.path.join(output_dir, 'prob_hist', fname)
                rows = []
                for ym in ym_list:
                    row = [ym[0], ym[1]]
                    for a in area_order:
                        v = (mdata.get(ym, {})
                             .get(a['area'], {})
                             .get(thr_label, {})
                             .get(metric))
                        row.append(v)
                    rows.append(row)
                write_tsv(out_path, header, rows,
                          float_fmt=lambda v: f'{round(v, 3):.3f}'.rstrip('0').rstrip('.'))

        print(f"    prob_hist_{direction}: {len(PROB_HIST_ALL)} 閾値 × {len(PROB_HIST_METRICS)} メトリクス 完了")


# =============================================================================
# temp_stat_hourly.nc 処理
# =============================================================================

def process_temp_stat_nc(passes, area_order, input_dir, output_dir, file_base, date_range):
    """
    temp_stat_hourly.nc から temp_avg / temp_min / temp_max を出力する
    land_pixels_map を返す
    """
    import numpy as np

    print("  temp_stat_hourly.nc 処理中...")

    out_area_names = [a['area'] for a in area_order]
    land_pixels_map = {}

    # {(year,month): {area_name: [sum_avg, min_min, max_max, count]}}
    mstat = defaultdict(lambda: defaultdict(lambda: [0.0, None, None, 0]))

    for pass_num, file_key in passes:
        nc_fname = f'{file_key}_{date_range}_temp_stat_hourly.nc'
        nc_path = os.path.join(input_dir, nc_fname)
        if not os.path.exists(nc_path):
            print(f"    警告: {nc_fname} なし。スキップ。")
            continue
        try:
            ds = open_nc(nc_path)
        except Exception as e:
            print(f"    警告: {nc_fname} 開けず ({e})。スキップ。")
            continue

        times   = ds.variables['time'][:].tolist()
        enames  = decode_nc_names(ds.variables['entity_name'])
        lp_arr  = ds.variables['land_pixels'][:]
        avg_arr = np.ma.filled(ds.variables['avg'][:], -9999.0).astype(np.float64)     # (T, E)
        tmin_arr= np.ma.filled(ds.variables['temp_min'][:], -9999.0)
        tmax_arr= np.ma.filled(ds.variables['temp_max'][:], -9999.0)
        ds.close()

        for i, ename in enumerate(enames):
            if ename and ename not in land_pixels_map:
                land_pixels_map[ename] = int(lp_arr[i])

        # 時刻 → 年月グループ
        ym_groups = build_ym_groups(times)

        for ym, t_indices in ym_groups.items():
            ta = np.array(t_indices)
            avg_chunk  = avg_arr[ta, :]   # (n_t, n_e)
            tmin_chunk = tmin_arr[ta, :]
            tmax_chunk = tmax_arr[ta, :]

            for e_idx, ename in enumerate(enames):
                if not ename:
                    continue
                # 全域は先頭 pass のみ
                if ename == '全域' and pass_num != passes[0][0]:
                    continue
                s = mstat[ym][ename]
                # 全点欠測の時刻 (-9999) は平均・最低・最高の対象にしない
                ok = avg_chunk[:, e_idx] > -9000.0
                n_ok = int(np.count_nonzero(ok))
                if n_ok == 0:
                    continue
                s[0] += float(np.sum(avg_chunk[ok, e_idx]))
                mn = float(np.min(tmin_chunk[ok, e_idx]))
                mx = float(np.max(tmax_chunk[ok, e_idx]))
                s[1] = mn if s[1] is None else min(s[1], mn)
                s[2] = mx if s[2] is None else max(s[2], mx)
                s[3] += n_ok

    ym_list = sorted(mstat.keys())
    header = ['year', 'month'] + out_area_names

    for metric_name, nc_var, agg in TEMP_STAT_VARS:
        fname = f'{file_base}_{metric_name}_monthly.tsv'
        out_path = os.path.join(output_dir, 'temp', fname)
        rows = []
        for ym in ym_list:
            row = [ym[0], ym[1]]
            for a in area_order:
                s = mstat[ym].get(a['area'])
                if s is None or s[3] == 0:
                    row.append(None)
                elif agg == 'mean':
                    row.append(round(s[0] / s[3], 4))
                elif agg == 'min':
                    row.append(round(s[1], 4) if s[1] is not None else None)
                else:
                    row.append(round(s[2], 4) if s[2] is not None else None)
            rows.append(row)
        write_tsv(out_path, header, rows)

    print(f"    temp_stat: {len(TEMP_STAT_VARS)} メトリクス 完了")
    return land_pixels_map


# =============================================================================
# temp_hist_hourly.nc 処理
# =============================================================================

def process_temp_hist_nc(passes, area_order, input_dir, output_dir, file_base, date_range):
    """
    temp_hist_hourly.nc から分位点系列を月別 TSV に出力する
    メモリ節約のため月単位でバッチ読み込みする
    """
    import numpy as np

    print("  temp_hist_hourly.nc 処理中...")

    out_area_names = [a['area'] for a in area_order]

    # pass ごとに NC を開いておく
    opened = []  # [(pass_num, ds, entity_names, ym_groups, count_var)]
    all_ym = set()
    bin_centers = None

    for pass_num, file_key in passes:
        nc_fname = f'{file_key}_{date_range}_temp_hist_hourly.nc'
        nc_path = os.path.join(input_dir, nc_fname)
        if not os.path.exists(nc_path):
            print(f"    警告: {nc_fname} なし。スキップ。")
            continue
        try:
            ds = open_nc(nc_path)
        except Exception as e:
            print(f"    警告: {nc_fname} 開けず ({e})。スキップ。")
            continue

        times = ds.variables['time'][:].tolist()
        enames = decode_nc_names(ds.variables['area_name'])
        if bin_centers is None:
            bin_centers = ds.variables['bin_center'][:].tolist()
        ym_grp = build_ym_groups(times)
        all_ym.update(ym_grp.keys())
        opened.append((pass_num, ds, enames, ym_grp, ds.variables['count']))

    if not opened or bin_centers is None:
        print("    警告: 処理できる NC ファイルなし。")
        return

    bin_arr = bin_centers  # list of float

    def find_q(hist, q):
        total = float(sum(int(v) for v in hist))
        if total <= 0:
            return None
        target = total * q
        cum = 0.0
        for i, cnt in enumerate(hist):
            cum += float(int(cnt))
            if cum >= target:
                return float(bin_arr[i])
        return float(bin_arr[-1])

    # {(ym): {area_name: {metric_name: value}}}
    result = defaultdict(lambda: defaultdict(dict))

    for ym in sorted(all_ym):
        for pass_num, ds, enames, ym_grp, count_var in opened:
            t_indices = ym_grp.get(ym, [])
            if not t_indices:
                continue

            # 月内の時刻が連続している前提でスライス読み込み
            t_start = t_indices[0]
            t_end   = t_indices[-1] + 1
            # shape: (n_time, n_entity, n_bin)
            chunk = np.array(count_var[t_start:t_end, :, :], dtype=np.int64)
            # 時刻方向に合計: shape (n_entity, n_bin)
            month_hist = np.sum(chunk, axis=0)

            for e_idx, ename in enumerate(enames):
                if not ename:
                    continue
                if ename == '全域' and pass_num != opened[0][0]:
                    continue
                if ym in result and ename in result[ym]:
                    continue  # 既に記録済み

                hist = month_hist[e_idx, :]
                entry = {}
                for metric_name, q in TEMP_HIST_QUANTILES:
                    v = find_q(hist, q)
                    entry[metric_name] = round(v, 4) if v is not None else None
                result[ym][ename] = entry

    # NC を閉じる
    for pass_num, ds, *_ in opened:
        try:
            ds.close()
        except Exception:
            pass

    ym_list = sorted(result.keys())
    header = ['year', 'month'] + out_area_names

    for metric_name, q in TEMP_HIST_QUANTILES:
        fname = f'{file_base}_{metric_name}_monthly.tsv'
        out_path = os.path.join(output_dir, 'temp', fname)
        rows = []
        for ym in ym_list:
            row = [ym[0], ym[1]]
            for a in area_order:
                v = result[ym].get(a['area'], {}).get(metric_name)
                row.append(v)
            rows.append(row)
        write_tsv(out_path, header, rows)

    print(f"    temp_hist: {len(TEMP_HIST_QUANTILES)} メトリクス 完了")


# =============================================================================
# メタファイル出力
# =============================================================================

def write_meta_files(passes, area_order, input_dir, output_dir,
                     file_base, date_range, land_pixels_map):
    """meta/ に area_order / area_land_mesh_count / merge_source_manifest を出力する"""
    meta_dir = os.path.join(output_dir, 'meta')
    os.makedirs(meta_dir, exist_ok=True)

    # area_order.tsv
    path = os.path.join(meta_dir, f'{file_base}_area_order.tsv')
    with open(path, 'w', encoding='utf-8', newline='') as f:
        f.write('column_no\tjis\tarea\tpass\tcfg\tfile_key_st\tarea_no\r\n')
        for a in area_order:
            f.write('\t'.join([
                str(a['column_no']), a['jis'], a['area'],
                str(a['pass_no']), a['cfg'], a['file_key_st'], str(a['area_no']),
            ]) + '\r\n')
    print(f"    meta: {os.path.basename(path)} 完了")

    # area_land_mesh_count.tsv
    path = os.path.join(meta_dir, f'{file_base}_area_land_mesh_count.tsv')
    with open(path, 'w', encoding='utf-8', newline='') as f:
        f.write('column_no\tjis\tarea\tland_pixels\r\n')
        for a in area_order:
            lp = land_pixels_map.get(a['area'], '')
            f.write(f"{a['column_no']}\t{a['jis']}\t{a['area']}\t{lp}\r\n")
    print(f"    meta: {os.path.basename(path)} 完了")

    # merge_source_manifest.tsv
    path = os.path.join(meta_dir, f'{file_base}_merge_source_manifest.tsv')
    manifest_src = os.path.join(input_dir, 'hok_allmuni_manifest.tsv')
    area_land_path = os.path.join(input_dir, '01_merge', 'meta', f'{file_base}_area_land_mesh_count.tsv')
    with open(path, 'w', encoding='utf-8', newline='') as f:
        f.write('kind\tpath\r\n')
        f.write(f'manifest\t{manifest_src}\r\n')
        f.write(f'area_land\t{area_land_path}\r\n')
        for pass_num, file_key in passes:
            f.write(f'prob\t{os.path.join(input_dir, f"{file_key}_{date_range}_prob_lo_monthly.txt")}\r\n')
            f.write(f'prob\t{os.path.join(input_dir, f"{file_key}_{date_range}_prob_hi_monthly.txt")}\r\n')
            f.write(f'threshold\t{os.path.join(input_dir, f"{file_key}_{date_range}_threshold_lo_stat_monthly.txt")}\r\n')
            f.write(f'threshold\t{os.path.join(input_dir, f"{file_key}_{date_range}_threshold_hi_stat_monthly.txt")}\r\n')
    print(f"    meta: {os.path.basename(path)} 完了")


# =============================================================================
# メイン
# =============================================================================

def check_libraries():
    """
    必要なライブラリを読み込めるか調べ、1つでも読み込めなければエラーで終了する
    結果の一部だけが作られるのを防ぐため、出力を始める前に呼ぶ
    """
    errors = []
    for name in ('numpy', 'netCDF4'):
        try:
            importlib.import_module(name)
        except ImportError as e:
            errors.append(f"  {name}: {e}")
    if errors:
        print("エラー: 必要なライブラリを読み込めません。処理を中止します。", file=sys.stderr)
        print("\n".join(errors), file=sys.stderr)
        print(f"  使用中の Python: {sys.executable}", file=sys.stderr)
        print("  導入方法: pip install numpy netCDF4"
              "（Ubuntu は sudo apt install python3-numpy python3-netcdf4）", file=sys.stderr)
        sys.exit(1)


def main():
    if len(sys.argv) < 4:
        print(__doc__)
        sys.exit(1)

    check_libraries()

    input_dir  = sys.argv[1].rstrip('\\/').rstrip()
    output_dir = sys.argv[2].rstrip('\\/').rstrip()
    prefix     = sys.argv[3]

    print(f"入力ディレクトリ : {input_dir}")
    print(f"出力ディレクトリ : {output_dir}")
    print(f"プレフィックス   : {prefix}")

    print("\n[1] pass 番号・日付範囲を自動検出...")
    date_range, passes = discover_passes_and_range(input_dir, prefix)
    print(f"    日付範囲 : {date_range}")
    print(f"    pass 数  : {len(passes)} {[p[0] for p in passes]}")

    # 出力ファイル共通ベース名 (例: HOK250_1979-2025_1-2-3-12)
    output_key = prefix.split('_')[0]
    file_base  = f'{output_key}_{date_range}'
    print(f"    ベース名 : {file_base}")

    print("\n[2] マニフェスト読み込み・エリア順構築...")
    manifest_rows = read_manifest(input_dir)
    area_order    = build_area_order(manifest_rows)
    print(f"    エリア数 : {len(area_order)} (全域 + {len(area_order)-1} 行政区分)")

    # 出力サブディレクトリ作成
    for sub in ['meta', 'temp', 'threshold', 'prob', 'prob_hist']:
        os.makedirs(os.path.join(output_dir, sub), exist_ok=True)

    print("\n[3] temp_stat_hourly.nc 処理...")
    land_pixels_map = process_temp_stat_nc(
        passes, area_order, input_dir, output_dir, file_base, date_range)

    print("\n[4] temp_hist_hourly.nc 処理...")
    process_temp_hist_nc(passes, area_order, input_dir, output_dir, file_base, date_range)

    print("\n[5] threshold_stat_monthly.txt 処理...")
    process_threshold_files(
        passes, area_order, input_dir, output_dir, file_base, date_range, land_pixels_map)

    print("\n[6] prob_monthly.txt 処理...")
    process_prob_files(passes, area_order, input_dir, output_dir, file_base, date_range)

    print("\n[7] prob_histgram.txt 処理...")
    process_prob_hist_files(passes, area_order, input_dir, output_dir, file_base, date_range)

    print("\n[8] メタファイル出力...")
    write_meta_files(passes, area_order, input_dir, output_dir,
                     file_base, date_range, land_pixels_map)

    print("\n完了。")


if __name__ == '__main__':
    main()
