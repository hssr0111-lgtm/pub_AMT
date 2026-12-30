# -*- coding: utf-8 -*-
#+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#	装置		:	AMeDAS気温データを基にした気温分布解析
#	ファイル名	:	cnv_tstat_nc2tsv.py
#	目的		:	temp_stat_hourly.nc を temp_stat_*.tsv に変換
#	作成		:	2026/05/10
#	使い方		:
#		python tools\cnv_tstat_nc2tsv.py --nc <temp_stat_hourly.nc> --mode hourly
#		python tools\cnv_tstat_nc2tsv.py --nc <temp_stat_hourly.nc> --mode daily --months 1/2/3
#		python tools\cnv_tstat_nc2tsv.py --nc <temp_stat_hourly.nc> --mode daily/monthly
#		python tools\cnv_tstat_nc2tsv.py --nc <temp_stat_hourly.nc> --mode monthly --hours 22
#		python tools\cnv_tstat_nc2tsv.py --nc <temp_stat_hourly.nc> --mode total
#
#	[出力レイヤ設計思想 5-B-5/8-10対応、VER.0.4.6.171]
#	* 本スクリプトは AMT C++ 出力 (OutputTempStat*.txt) との完全同一性を保つ。
#	* 同期対象:
#		hourly  : AMT TXT (OutputTempStatHour) と完全一致
#		daily   : AMT TXT (OutputTempStatDay)  と完全一致
#		monthly : AMT TXT (OutputTempStatMth)  と完全一致
#		total   : AMT TXT (OutputTempStatAll)  と完全一致
#	* 同期ルール:「同じ集計式に基づき、同じ入力から同じ数値」を担保。
#		- カラム名・順序・書式（%.1f/%.2f）変更不可
#		- 集計式（重み付き平均、ヒストグラム合算中央値、最小/最大）を AnalCore.cpp と一致させる
#		- 利用者は丸目誤差を許容しない（「同じデータ→同じ数値」が要件）
#	* 関連定義（変更時は3者連動更新）:
#		- AnalCore.cpp:OutputTempStat{Hour,Day,Mth,All} の出力ロジック
#		- HourlyStatNetCDF.h:CTempStatHourNC のスキーマ
#		- 本スクリプトの出力ロジック
#+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

import argparse
import ctypes
import math
import re
import shutil
import sys
import tempfile
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from netCDF4 import Dataset


INVALID_FILENAME_CHARS	= r'\/:*?"<>|'
TEMP_HIST_MIN			= np.float32(-50.0)
THIST_BINS				= 200
THIST_RES				= np.float32(0.5)
RAW_PER_THIST			= 5
TEMP_HIST_BINS			= 1000
CHUNK_TIMES				= 256


def get_short_path(long_path):
	"""Windowsで日本語などを含むパスを8.3 short nameへ変換する。失敗時は元パスを返す。"""
	path = Path(long_path)
	if sys.platform != "win32":
		return str(path)
	long_name = str(path)
	try:
		buf = ctypes.create_unicode_buffer(32768)
		ret = ctypes.windll.kernel32.GetShortPathNameW(long_name, buf, len(buf))
		if ret == 0 or ret >= len(buf):
			return long_name
		short_name = buf.value
		return short_name if short_name else long_name
	except Exception:
		return long_name


def open_netcdf_with_ascii_fallback(path):
	"""netCDF4/HDF5がWindowsの非ASCIIパスを開けない場合、ASCII一時パスへコピーして開く。"""
	nc_path = Path(path)
	short_path = Path(get_short_path(nc_path))
	try:
		if short_path.exists():
			return Dataset(str(short_path), "r"), None
		return Dataset(str(nc_path), "r"), None
	except Exception:
		tmp_dir = Path(tempfile.mkdtemp(prefix="amt_nc_"))
		tmp_path = tmp_dir / "input.nc"
		shutil.copy2(nc_path, tmp_path)
		print(f"INFO: NetCDFライブラリが元パスを直接開けないため、一時ASCIIパスで読み込みます: {tmp_path}")
		return Dataset(str(tmp_path), "r"), tmp_dir


def cleanup_tmp(tmp_dir):
	if tmp_dir:
		shutil.rmtree(tmp_dir, ignore_errors=True)


def decode_names(var):
	"""NetCDF char配列から文字列リストを作成する。"""
	arr = var[:]
	if np.ma.isMaskedArray(arr):
		arr = np.ma.filled(arr, b"\x00")
	out = []
	for row in arr:
		buf = bytearray()
		for c in row:
			if np.ma.is_masked(c):
				break
			if isinstance(c, bytes):
				if c == b"\x00":
					break
				buf.extend(c)
			else:
				v = int(c)
				if v == 0:
					break
				buf.append(v & 0xFF)
		out.append(buf.decode("utf-8", errors="replace").strip())
	return out


def as_array(data, fill_value=0):
	if np.ma.isMaskedArray(data):
		data = np.ma.filled(data, fill_value)
	return np.asarray(data)


def safe_filename_part(value):
	s = str(value).strip()
	s = s.replace(",", "-")
	for ch in INVALID_FILENAME_CHARS:
		s = s.replace(ch, "_")
	s = re.sub(r"\s+", "_", s)
	return s if s else "all"


def parse_slash_or_range(text, name, min_value=None, max_value=None):
	"""1/2/3 または 1,3 を整数リストに変換する。commaは範囲指定。"""
	if text is None or str(text).strip() == "":
		return None
	try:
		if "," in text:
			parts = [p.strip() for p in text.split(",") if p.strip()]
			if len(parts) != 2:
				raise ValueError
			v0 = int(parts[0])
			v1 = int(parts[1])
			lo = min(v0, v1)
			hi = max(v0, v1)
			values = list(range(lo, hi + 1))
		else:
			values = [int(x.strip()) for x in text.split("/") if x.strip()]
	except ValueError as ex:
		raise ValueError(f"{name} の指定が不正です: {text}") from ex
	if not values:
		raise ValueError(f"{name} に有効な値がありません")
	for v in values:
		if min_value is not None and v < min_value:
			raise ValueError(f"{name} の値が小さすぎます: {v}")
		if max_value is not None and v > max_value:
			raise ValueError(f"{name} の値が大きすぎます: {v}")
	return values


def parse_modes(text):
	valid = {"hourly", "daily", "monthly", "total"}
	modes = [x.strip().lower() for x in text.split("/") if x.strip()]
	if not modes:
		raise ValueError("--mode に有効な値がありません")
	for mode in modes:
		if mode not in valid:
			raise ValueError(f"--mode の値が不正です: {mode}")
	return list(dict.fromkeys(modes))


def parse_dates(text, name, fmt):
	if text is None:
		return None
	try:
		if "," in text:
			parts = [p.strip() for p in text.split(",") if p.strip()]
			if len(parts) != 2:
				raise ValueError
			d0 = datetime.strptime(parts[0], fmt)
			d1 = datetime.strptime(parts[1], fmt)
			if d1 < d0:
				d0, d1 = d1, d0
			return ("range", d0, d1)
		values = [datetime.strptime(p.strip(), fmt) for p in text.split("/") if p.strip()]
		if not values:
			raise ValueError
		return ("list", set(values))
	except ValueError as ex:
		raise ValueError(f"{name} の指定が不正です: {text}") from ex


def parse_area_spec(text, n_areas):
	if text is None or str(text).strip().lower() == "all":
		return list(range(n_areas)), False
	areas = parse_slash_or_range(text, "--area", 0, n_areas - 1)
	return areas, True


def nc_attr(ds, name, default):
	try:
		v = getattr(ds, name)
	except AttributeError:
		return default
	if isinstance(v, np.ndarray):
		if v.size == 0:
			return default
		return v.item(0)
	return v


def hs_round(value, n):
	"""C++ HsRound(value, n) の正確な再現。
	C++実装: number *= pow(10, (double)n-1); number = round(number); number /= pow(10, (double)n-1);
	float32 × double → double → float32 の暗黙昇格を再現するため float() 経由で計算する。
	呼び出し側で n = num_dec + 1 を渡すこと（C++ と同様 nDec+1 で 2桁丸め）。"""
	scale  = 10.0 ** (n - 1)
	number = np.float32(value)
	number = np.float32(float(number) * scale)
	fv     = float(number)
	number = np.float32(math.floor(abs(fv) + 0.5) * (1 if fv >= 0 else -1))
	number = np.float32(float(number) / scale)
	return float(number)


def fmt_median(value, num_dec):
	"""medianのフォーマット（7-4: 2026/06/06）。
	中央値も avg/min/max と同じ四捨五入で統一する。本体 C++ OutputTempStat* は
	HsRoundNoNegZero(fMed, num_dec+1) で出力するため、こちらも hs_round(num_dec+1) を通す
	（hs_round は float32・half-away-from-zero を再現し C++ と一致。NCには素のfMedを格納し読取側で丸め）。"""
	if math.isnan(value):
		return ""
	return fmt_float(hs_round(value, num_dec + 1), num_dec)


def fmt_float(value, num_dec):
	if value == 0.0:
		value = 0.0
	return f"{value:.{num_dec}f}"


def unix_to_utc(sec):
	return datetime.fromtimestamp(int(sec), timezone.utc).replace(tzinfo=None)


def build_time_mask(datetimes, args):
	years     = parse_slash_or_range(args.years,  "--years")          if args.years  else None
	months    = parse_slash_or_range(args.months, "--months", 1, 12)  if args.months else None
	days      = parse_slash_or_range(args.days,   "--days",   1, 31)  if args.days   else None
	hours     = parse_slash_or_range(args.hours,  "--hours",  0, 23)  if args.hours  else None
	date_spec = parse_dates(args.date, "--date", "%Y%m%d")            if args.date   else None
	ym_spec   = parse_dates(args.ym,   "--ym",   "%Y%m")              if args.ym     else None

	selected = []
	for idx, dt in enumerate(datetimes):
		ok = True
		if date_spec:
			if date_spec[0] == "range":
				d0 = date_spec[1].date()
				d1 = date_spec[2].date()
				ok = d0 <= dt.date() <= d1
			else:
				ok = datetime(dt.year, dt.month, dt.day) in date_spec[1]
		elif ym_spec:
			if ym_spec[0] == "range":
				d0 = ym_spec[1]
				d1 = ym_spec[2]
				ok = (d0.year, d0.month) <= (dt.year, dt.month) <= (d1.year, d1.month)
			else:
				ok = datetime(dt.year, dt.month, 1) in ym_spec[1]
		else:
			if years  is not None and dt.year  not in years:   ok = False
			if months is not None and dt.month not in months:  ok = False
			if days   is not None and dt.day   not in days:    ok = False
		if ok and hours is not None and dt.hour not in hours:
			ok = False
		if ok:
			selected.append(idx)

	step = max(1, int(args.step))
	if step > 1:
		selected = selected[::step]
	return selected


def raw_to_thist(raw_counts):
	"""0.1℃ raw [area, 1000] を 0.5℃ THIST [area, 200] へ集約する。"""
	raw = as_array(raw_counts, 0).astype(np.uint64, copy=False)
	if raw.shape[-1] != TEMP_HIST_BINS:
		raise ValueError(f"bin数が想定外です: {raw.shape[-1]} / expected={TEMP_HIST_BINS}")
	return raw.reshape(raw.shape[0], THIST_BINS, RAW_PER_THIST).sum(axis=2, dtype=np.uint64)


def compute_median_thist(thist):
	"""thist [n_areas, THIST_BINS] → 中央値 float array [n_areas]。
	C++: fMed = TEMP_HIST_MIN + (b + 0.5f) * THIST_RES"""
	n_areas = thist.shape[0]
	totals  = thist.sum(axis=1, dtype=np.int64)
	halves  = (totals + 1) // 2
	cumsum  = np.cumsum(thist.astype(np.int64), axis=1)
	result  = np.full(n_areas, np.nan)
	for ai in range(n_areas):
		if totals[ai] == 0:
			continue
		b = int(np.searchsorted(cumsum[ai], halves[ai]))
		if b < THIST_BINS:
			result[ai] = float(TEMP_HIST_MIN + np.float32(b + 0.5) * THIST_RES)
	return result


def find_hist_nc_path(stat_nc_path):
	"""_temp_stat_hourly → _temp_hist_hourly に置換してパスを返す。存在しない場合はNone。"""
	path = Path(stat_nc_path)
	stem = path.stem
	if "_temp_stat_hourly" not in stem:
		return None
	new_stem  = stem.replace("_temp_stat_hourly", "_temp_hist_hourly")
	candidate = path.parent / (new_stem + path.suffix)
	return candidate if candidate.exists() else None


def filter_token(args, area_specified):
	tokens = []
	for name, value in [
		("ym",   args.ym),
		("date", args.date),
		("y",    args.years),
		("m",    args.months),
		("d",    args.days),
		("h",    args.hours),
	]:
		if value:
			tokens.append(f"{name}{safe_filename_part(value)}")
	if args.step and int(args.step) > 1:
		tokens.append(f"step{int(args.step)}")
	if area_specified:
		tokens.append(f"a{safe_filename_part(args.area)}")
	if args.num_dec is not None:
		tokens.append(f"dec{args.num_dec}")
	return "_".join(tokens)


def output_filename(nc_path, mode, args, area_specified):
	stem = Path(nc_path).stem
	if stem.endswith("_temp_stat_hourly"):
		stem = stem[:-len("_hourly")]
	tokens = [stem, mode]
	ft = filter_token(args, area_specified)
	if ft:
		tokens.append(ft)
	name = "_".join(safe_filename_part(t) for t in tokens) + ".tsv"
	return Path(nc_path).parent / "TempStat" / name


def make_total_key(datetimes, selected):
	sel_dt = [datetimes[i] for i in selected]
	years  = [dt.year for dt in sel_dt]
	months = []
	for dt in sel_dt:
		if dt.month not in months:
			months.append(dt.month)
	return f"{min(years):04d}-{max(years):04d}_" + "-".join(str(m) for m in months)


STAT_LABELS = ["平均", "最低", "最高", "中央値"]


def make_header(mode, area_names):
	prefix_tabs = {
		"hourly":  "\t\t\t\t\t",
		"daily":   "\t\t\t\t",
		"monthly": "\t\t\t",
		"total":   "\t",
	}[mode]
	line1 = f"Temperature Stat {mode}"
	# 行2: エリア名グループヘッダ（4統計列ごと）
	line2 = "エリア" + prefix_tabs + "\t\t\t\t".join(area_names) + "\t\t\t"
	# 行3: 時刻列ヘッダ + 統計列ヘッダ（エリア×4統計）
	if mode == "hourly":
		time_hdr = "日時\t年\t月\t日\t時"
	elif mode == "daily":
		time_hdr = "日時\t年\t月\t日"
	elif mode == "monthly":
		time_hdr = "日時\t年\t月"
	else:
		time_hdr = "期間"
	stat_hdr = "\t".join(s for _ in area_names for s in STAT_LABELS)
	line3 = (f"{time_hdr}\t{stat_hdr}" if time_hdr else stat_hdr)
	return [line1, line2, line3]


def validate_hist_pair(ds_stat, ds_hist, stat_times, stat_area_names):
	"""temp_stat_hourly.nc と temp_hist_hourly.nc の対応関係を検証する。"""
	for v in ("time", "area_name", "count"):
		if v not in ds_hist.variables:
			raise ValueError(f"temp_hist_hourly.ncに必要変数がありません: {v}")

	hist_times = as_array(ds_hist.variables["time"][:], 0)
	if len(hist_times) != len(stat_times):
		raise ValueError(f"stat/hist NCのtime数が一致しません: stat={len(stat_times)} hist={len(hist_times)}")
	if not np.array_equal(hist_times, stat_times):
		raise ValueError("stat/hist NCのtime値が一致しません")

	hist_area_names = decode_names(ds_hist.variables["area_name"])
	if len(hist_area_names) != len(stat_area_names):
		raise ValueError(f"stat/hist NCのarea数が一致しません: stat={len(stat_area_names)} hist={len(hist_area_names)}")
	if hist_area_names != stat_area_names:
		raise ValueError("stat/hist NCのarea/entity名が一致しません")

	count_shape = ds_hist.variables["count"].shape
	if len(count_shape) != 3 or count_shape[1] != len(stat_area_names) or count_shape[2] != TEMP_HIST_BINS:
		raise ValueError(f"temp_hist_hourly.nc の count 形状が不正です: {count_shape}")


def row_prefix(mode, key):
	if mode == "hourly":
		dt = key
		return f"{dt:%Y/%m/%d %H:00}\t{dt.year}\t{dt.month}\t{dt.day}\t{dt.hour}"
	if mode == "daily":
		y, m, d = key
		return f"{y:04d}/{m:02d}/{d:02d}\t{y}\t{m}\t{d}"
	if mode == "monthly":
		y, m = key
		return f"{y:04d}/{m:02d}\t{y}\t{m}"
	return str(key)


def write_stat_row(fp, mode, key, avg_arr, min_arr, max_arr, med_arr, num_dec, n_areas):
	parts = [row_prefix(mode, key)]
	for ai in range(n_areas):
		avg = float(avg_arr[ai])
		mn  = float(min_arr[ai])
		mx  = float(max_arr[ai])
		med = float(med_arr[ai])
		if math.isnan(avg):
			parts.extend(["", "", "", ""])
		else:
			parts.append(fmt_float(hs_round(avg, num_dec + 1), num_dec))
			parts.append(fmt_float(hs_round(mn,  num_dec + 1), num_dec))
			parts.append(fmt_float(hs_round(mx,  num_dec + 1), num_dec))
			parts.append("" if math.isnan(med) else fmt_median(med, num_dec))
	fp.write("\t".join(parts) + "\n")


def process(args):
	nc_path = Path(args.nc)
	if not nc_path.exists():
		raise FileNotFoundError(str(nc_path))

	modes      = parse_modes(args.mode)
	need_hist  = any(m in modes for m in ("daily", "monthly", "total"))

	ds_stat  = None
	ds_hist  = None
	tmp_stat = None
	tmp_hist = None

	try:
		ds_stat, tmp_stat = open_netcdf_with_ascii_fallback(nc_path)

		for v in ("time", "entity_name", "avg", "temp_min", "temp_max"):
			if v not in ds_stat.variables:
				raise ValueError(f"temp_stat_hourly.ncに必要変数がありません: {v}")
		has_median_var = "median" in ds_stat.variables

		num_dec = int(args.num_dec) if args.num_dec is not None else int(nc_attr(ds_stat, "num_decimals", 1))

		times      = as_array(ds_stat.variables["time"][:], 0)
		datetimes  = [unix_to_utc(t) for t in times]
		selected   = build_time_mask(datetimes, args)
		if not selected:
			raise ValueError("指定条件に該当するtimeがありません")
		selected_set = set(selected)
		total_key    = make_total_key(datetimes, selected)

		area_names_all    = decode_names(ds_stat.variables["entity_name"])

		if need_hist:
			hist_path = find_hist_nc_path(nc_path)
			if hist_path is None:
				raise FileNotFoundError(
					"temp_hist_hourly.nc が見つかりません（daily/monthly/totalのmedian計算に必要）。\n"
					f"同ディレクトリに配置し、ファイル名の _temp_stat_ を _temp_hist_ に変えてください: {nc_path.parent}"
				)
			ds_hist, tmp_hist = open_netcdf_with_ascii_fallback(hist_path)
			validate_hist_pair(ds_stat, ds_hist, times, area_names_all)

		n_areas_all       = len(area_names_all)
		area_idx, area_specified = parse_area_spec(args.area, n_areas_all)
		area_names = [area_names_all[i] for i in area_idx]
		n_areas    = len(area_idx)

		out_dir = nc_path.parent / "TempStat"
		out_dir.mkdir(parents=True, exist_ok=True)

		out_files = {}
		for mode in modes:
			out_path = output_filename(nc_path, mode, args, area_specified)
			fp = open(out_path, "w", encoding="utf-8", newline="\r\n")
			for line in make_header(mode, area_names):
				fp.write(line + "\n")
			out_files[mode] = (out_path, fp)

		# 集計バッファ: key → {avg_sum, avg_cnt, min, max, thist}
		agg = {mode: {} for mode in modes if mode != "hourly"}

		var_avg  = ds_stat.variables["avg"]
		var_min  = ds_stat.variables["temp_min"]
		var_max  = ds_stat.variables["temp_max"]
		var_med  = ds_stat.variables["median"] if has_median_var else None
		var_hist = ds_hist.variables["count"]   if need_hist     else None

		fill_f32 = float(getattr(var_avg, "_FillValue", np.finfo(np.float32).max))
		n_time   = len(times)

		for start in range(0, n_time, CHUNK_TIMES):
			end           = min(n_time, start + CHUNK_TIMES)
			chunk_indices = [i for i in range(start, end) if i in selected_set]
			if not chunk_indices:
				continue

			# stat NC チャンク: [chunk, n_areas_all] → [chunk, n_areas]
			def load_stat(var):
				d = as_array(var[start:end, :], fill_f32)[:, area_idx].astype(np.float64)
				d[d == fill_f32] = np.nan
				return d

			chunk_avg = load_stat(var_avg)
			chunk_min = load_stat(var_min)
			chunk_max = load_stat(var_max)
			if var_med is not None:
				chunk_med = load_stat(var_med)
			else:
				chunk_med = np.full_like(chunk_avg, np.nan)

			if need_hist:
				raw_chunk = as_array(var_hist[start:end, :, :], 0)
				raw_chunk = raw_chunk[:, area_idx, :]
				fv_hist   = getattr(var_hist, "_FillValue", None)
				if fv_hist is not None:
					raw_chunk = np.where(raw_chunk == fv_hist, 0, raw_chunk)

			for idx in chunk_indices:
				local = idx - start
				dt    = datetimes[idx]

				avg_row = chunk_avg[local]
				min_row = chunk_min[local]
				max_row = chunk_max[local]
				med_row = chunk_med[local]

				if "hourly" in out_files:
					write_stat_row(out_files["hourly"][1], "hourly", dt,
								   avg_row, min_row, max_row, med_row, num_dec, n_areas)

				for agg_mode in agg:
					if agg_mode == "daily":
						key = (dt.year, dt.month, dt.day)
					elif agg_mode == "monthly":
						key = (dt.year, dt.month)
					else:
						key = total_key

					if key not in agg[agg_mode]:
						agg[agg_mode][key] = {
							"avg_sum": np.zeros(n_areas, dtype=np.float64),
							"avg_cnt": np.zeros(n_areas, dtype=np.int64),
							"min":     np.full(n_areas, np.inf),
							"max":     np.full(n_areas, -np.inf),
							"thist":   np.zeros((n_areas, THIST_BINS), dtype=np.uint64),
						}
					buf = agg[agg_mode][key]

					for ai in range(n_areas):
						av = avg_row[ai]
						mn = min_row[ai]
						mx = max_row[ai]
						if not math.isnan(av):
							buf["avg_sum"][ai] += av
							buf["avg_cnt"][ai] += 1
							if mn < buf["min"][ai]:
								buf["min"][ai] = mn
							if mx > buf["max"][ai]:
								buf["max"][ai] = mx

					if need_hist:
						thist_row         = raw_to_thist(raw_chunk[local])
						buf["thist"]     += thist_row.astype(np.uint64)

		# 集計モード出力
		for agg_mode, mode_agg in agg.items():
			fp = out_files[agg_mode][1]
			for key in sorted(mode_agg.keys()):
				buf     = mode_agg[key]
				cnt     = buf["avg_cnt"]
				avg_out = np.where(cnt > 0, buf["avg_sum"] / cnt,    np.nan)
				min_out = np.where(cnt > 0, buf["min"],               np.nan)
				max_out = np.where(cnt > 0, buf["max"],               np.nan)
				med_out = compute_median_thist(buf["thist"])
				write_stat_row(fp, agg_mode, key, avg_out, min_out, max_out, med_out, num_dec, n_areas)

		for mode, (path, fp) in out_files.items():
			fp.close()
			print(f"output: {path}")

	finally:
		if ds_stat is not None:
			ds_stat.close()
		if ds_hist is not None:
			ds_hist.close()
		cleanup_tmp(tmp_stat)
		cleanup_tmp(tmp_hist)


def build_parser():
	parser = argparse.ArgumentParser(
		description="temp_stat_hourly.nc を temp_stat_*.tsv に変換します。"
	)
	parser.add_argument("--nc",     required=True,
						help="入力 temp_stat_hourly.nc")
	parser.add_argument("--mode",   default="hourly",
						help="hourly/daily/monthly/total。/区切りで複数指定可（例: daily/monthly）。既定: hourly")
	parser.add_argument("--area",
						help="出力area index。例: 0, 0/1/2, 0,5, all。未指定はall")
	parser.add_argument("--years",
						help="対象年。例: 1999,2001 または 1999/2001")
	parser.add_argument("--months",
						help="対象月。例: 1/2/3/12 または 1,3")
	parser.add_argument("--days",
						help="対象日。例: 15 または 1,10")
	parser.add_argument("--hours",
						help="対象時刻。例: 22, 9,17, 0/6/12/18")
	parser.add_argument("--date",
						help="対象日付。例: 19990112 または 19990112,19990120")
	parser.add_argument("--ym",
						help="対象年月。例: 199901 または 199901,199912")
	parser.add_argument("--num_dec", type=int, choices=[1, 2],
						help="出力小数桁数（1または2）。未指定時はNC属性 num_decimals")
	parser.add_argument("--step",   type=int, default=1,
						help="抽出後の時刻間引き。既定1")
	return parser


def main():
	parser = build_parser()
	args   = parser.parse_args()
	try:
		process(args)
	except Exception as ex:
		print(f"ERROR: {ex}", file=sys.stderr)
		sys.exit(1)


if __name__ == "__main__":
	main()
