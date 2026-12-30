# -*- coding: utf-8 -*-
#+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#	装置		:	AMeDAS気温データを基にした気温分布解析
#	ファイル名	:	cnv_thist_nc2tsv.py
#	目的		:	temp_hist_hourly.nc を temp_hist_*.tsv に変換
#	作成		:	2026/05/10
#	使い方		:
#		python tools\cnv_thist_nc2tsv.py --nc <temp_hist_hourly.nc> --mode monthly
#		python tools\cnv_thist_nc2tsv.py --nc <temp_hist_hourly.nc> --mode daily/monthly --min -30 --max 15 --hours 22
#		python tools\cnv_thist_nc2tsv.py --nc <temp_hist_hourly.nc> --mode hourly --min -30 --max 15 --date 20230112 --hours 22
#
#	[出力レイヤ設計思想 5-B-5/8-10対応、VER.0.4.6.171]
#	* 本スクリプトは AMT C++ 出力 (OutputTempHist*.txt) との完全同一性を保つ。
#	* 同期対象:
#		hourly  : AMT TXT (OutputTempHistHour) と完全一致
#		daily   : AMT TXT (OutputTempHistDay)  と完全一致
#		monthly : AMT TXT (OutputTempHistMth)  と完全一致
#		total   : AMT TXT (OutputTempHistAll)  と完全一致
#	* ビン定義定数は AMTCore.h の定数と厳密一致必須:
#		TEMP_HIST_MIN, TEMP_HIST_MAX, TEMP_HIST_RES, TEMP_HIST_BINS, THIST_BINS, RAW_PER_THIST
#	* 同期ルール:「同じ集計式・同じ入力 → 同じ数値」（利用者は丸目誤差を許容しない）。
#		- 集計式（時間→日→月→全の累積ヒストグラム合算）を AnalCore.cpp と一致させる
#		- カラム名・順序・書式変更不可
#	* 関連定義（変更時は3者連動更新）:
#		- AnalCore.cpp:OutputTempHist{Hour,Day,Mth,All}
#		- HourlyStatNetCDF.h:CTempHistHourNC のスキーマ
#		- 本スクリプトの定数および出力ロジック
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


INVALID_FILENAME_CHARS = r'\/:*?"<>|'
TEMP_HIST_MIN = -50
TEMP_HIST_MAX = 50
TEMP_HIST_RES = 0.1
TEMP_HIST_BINS = 1000
THIST_BINS = 200
RAW_PER_THIST = 5
CHUNK_TIMES = 256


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
	if text is None or text.strip().lower() == "all":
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


def hs_round(value, num_dec):
	"""C++ HsRound(value, num_dec + 1) 相当。正値比率用。"""
	scale = 10 ** num_dec
	number = np.float32(value)
	number = np.float32(number * scale)
	number = np.float32(math.floor(float(number) + 0.5))
	number = np.float32(number / scale)
	return float(number)


def format_ratio(value, num_dec):
	value = hs_round(value, num_dec)
	if value == 0.0:
		value = 0.0
	return f"{value:.{num_dec}f}"


def unix_to_utc(sec):
	return datetime.fromtimestamp(int(sec), timezone.utc).replace(tzinfo=None)


def build_time_mask(datetimes, args):
	years = parse_slash_or_range(args.years, "--years") if args.years else None
	months = parse_slash_or_range(args.months, "--months", 1, 12) if args.months else None
	days = parse_slash_or_range(args.days, "--days", 1, 31) if args.days else None
	hours = parse_slash_or_range(args.hours, "--hours", 0, 23) if args.hours else None
	date_spec = parse_dates(args.date, "--date", "%Y%m%d") if args.date else None
	ym_spec = parse_dates(args.ym, "--ym", "%Y%m") if args.ym else None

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
			if years is not None and dt.year not in years:
				ok = False
			if months is not None and dt.month not in months:
				ok = False
			if days is not None and dt.day not in days:
				ok = False

		if ok and hours is not None and dt.hour not in hours:
			ok = False
		if ok:
			selected.append(idx)

	step = max(1, int(args.step))
	if step > 1:
		selected = selected[::step]
	return selected


def raw_to_thist(raw_counts):
	"""0.1℃ raw [area,1000] を 0.5℃ THIST [area,200] へ集約する。"""
	raw = as_array(raw_counts, 0).astype(np.uint64, copy=False)
	if raw.shape[-1] != TEMP_HIST_BINS:
		raise ValueError(f"bin数が想定外です: {raw.shape[-1]} / expected={TEMP_HIST_BINS}")
	return raw.reshape(raw.shape[0], THIST_BINS, RAW_PER_THIST).sum(axis=2, dtype=np.uint64)


def output_bin_counts(thist, out_min, out_max, out_bin):
	n_out_bins = (out_max - out_min) // out_bin + 1
	out = np.zeros((n_out_bins, thist.shape[0]), dtype=np.uint64)
	for ob in range(n_out_bins):
		label = out_min + ob * out_bin
		b_center = (label - TEMP_HIST_MIN) * 2
		b_start = 0 if ob == 0 else b_center - out_bin
		b_end = THIST_BINS if ob == n_out_bins - 1 else b_center + out_bin
		b_start = max(0, int(b_start))
		b_end = min(THIST_BINS, int(b_end))
		if b_end > b_start:
			out[ob, :] = thist[:, b_start:b_end].sum(axis=1, dtype=np.uint64)
	return out


def make_header(mode, area_names, out_bin, fg_cnt):
	lines = []
	title = {
		"hourly": "Temperature Histogram hourly",
		"daily": "Temperature Histogram daily",
		"monthly": "Temperature Histogram monthly",
		"total": "Temperature Histogram total",
	}[mode]
	lines.append(f"{title} (bin={out_bin})")
	prefix_tabs = {
		"hourly": "\t\t\t\t",
		"daily": "\t\t\t",
		"monthly": "\t\t",
		"total": "",
	}[mode]
	line2 = prefix_tabs + "\t\t比率 %"
	for _ in area_names[1:]:
		line2 += "\t"
	if fg_cnt > 0:
		line2 += "\tカウント"
	lines.append(line2)

	if mode == "hourly":
		line3 = "日時\t年\t月\t日\t時\tbin(°C)\t" + "\t".join(area_names)
	elif mode == "daily":
		line3 = "日時\t年\t月\t日\tbin(°C)\t" + "\t".join(area_names)
	elif mode == "monthly":
		line3 = "日時\t年\t月\tbin(°C)\t" + "\t".join(area_names)
	else:
		line3 = "期間\tbin(°C)\t" + "\t".join(area_names)
	if fg_cnt > 0:
		line3 += "\t" + "\t".join(area_names)
	lines.append(line3)
	return lines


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


def write_hist_rows(fp, mode, key, thist, out_min, out_max, out_bin, fg_cnt, num_dec):
	counts = output_bin_counts(thist, out_min, out_max, out_bin)
	totals = counts.sum(axis=0, dtype=np.uint64)
	prefix = row_prefix(mode, key)
	for ob in range(counts.shape[0]):
		label = out_min + ob * out_bin
		parts = [prefix, f"{label:+d}"]
		for ai in range(counts.shape[1]):
			ratio = 0.0 if totals[ai] == 0 else float(counts[ob, ai]) * 100.0 / float(totals[ai])
			parts.append(format_ratio(ratio, num_dec))
		if fg_cnt > 0:
			for ai in range(counts.shape[1]):
				parts.append(str(int(counts[ob, ai])))
		fp.write("\t".join(parts) + "\n")


def filter_token(args, area_specified):
	tokens = []
	for name, value in [
		("ym", args.ym),
		("date", args.date),
		("y", args.years),
		("m", args.months),
		("d", args.days),
		("h", args.hours),
	]:
		if value:
			tokens.append(f"{name}{safe_filename_part(value)}")
	if args.step and int(args.step) > 1:
		tokens.append(f"step{int(args.step)}")
	if area_specified:
		tokens.append(f"a{safe_filename_part(args.area)}")
	return "_".join(tokens)


def make_total_key(datetimes, selected):
	sel_dt = [datetimes[i] for i in selected]
	years = [dt.year for dt in sel_dt]
	months = []
	for dt in sel_dt:
		if dt.month not in months:
			months.append(dt.month)
	return f"{min(years):04d}-{max(years):04d}_" + "-".join(str(m) for m in months)


def output_filename(nc_path, mode, args, area_specified,
					explicit_min, explicit_max, explicit_bin, explicit_fg_cnt, explicit_num_dec):
	stem = Path(nc_path).stem
	if stem.endswith("_temp_hist_hourly"):
		stem = stem[:-len("_hourly")]
	tokens = [stem, mode]
	ft = filter_token(args, area_specified)
	if ft:
		tokens.append(ft)
	if explicit_min:
		tokens.append(f"min{args.out_min}")
	if explicit_max:
		tokens.append(f"max{args.out_max}")
	if explicit_bin:
		tokens.append(f"bin{args.out_bin}")
	if explicit_fg_cnt:
		tokens.append(f"cnt{args.fg_cnt}")
	if explicit_num_dec:
		tokens.append(f"dec{args.num_dec}")
	name = "_".join(safe_filename_part(t) for t in tokens) + ".tsv"
	return Path(nc_path).parent / "TempHist" / name


def validate_args(args, out_bin):
	if args.out_min >= args.out_max:
		raise ValueError("--min は --max より小さくしてください")
	if out_bin <= 0:
		raise ValueError("--bin は1以上を指定してください")
	if (args.out_max - args.out_min) % out_bin != 0:
		raise ValueError("--max - --min は --bin で割り切れる必要があります")
	if args.out_min < TEMP_HIST_MIN or args.out_max > TEMP_HIST_MAX:
		raise ValueError(f"--min/--max は {TEMP_HIST_MIN}～{TEMP_HIST_MAX} の範囲で指定してください")
	if ((args.out_max - args.out_min) // out_bin + 1) > 101:
		raise ValueError("出力bin数が101を超えます。既存TXT互換のため範囲またはbinを見直してください")


def process(args):
	nc_path = Path(args.nc)
	if not nc_path.exists():
		raise FileNotFoundError(str(nc_path))

	ds = None
	tmp_dir = None
	try:
		ds, tmp_dir = open_netcdf_with_ascii_fallback(nc_path)
		for v in ("time", "area_name", "count"):
			if v not in ds.variables:
				raise ValueError(f"NetCDFに必要変数がありません: {v}")

		explicit_min		= args.out_min is not None
		explicit_max		= args.out_max is not None
		explicit_bin		= args.out_bin is not None
		explicit_fg_cnt		= args.fg_cnt is not None
		explicit_num_dec	= args.num_dec is not None

		args.out_min = int(args.out_min) if explicit_min else int(nc_attr(ds, "output_bin_min", -30))
		args.out_max = int(args.out_max) if explicit_max else int(nc_attr(ds, "output_bin_max", 15))
		out_bin = int(args.out_bin) if explicit_bin else int(nc_attr(ds, "output_bin_width", 1))
		fg_cnt = int(args.fg_cnt) if explicit_fg_cnt else int(nc_attr(ds, "count_flag", 0))
		num_dec = int(args.num_dec) if explicit_num_dec else int(nc_attr(ds, "num_decimals", 1))
		validate_args(args, out_bin)

		modes = parse_modes(args.mode)
		times = as_array(ds.variables["time"][:], 0)
		datetimes = [unix_to_utc(t) for t in times]
		selected = build_time_mask(datetimes, args)
		if not selected:
			raise ValueError("指定条件に該当するtimeがありません")
		selected_set = set(selected)
		total_key = make_total_key(datetimes, selected)

		area_names_all = decode_names(ds.variables["area_name"])
		n_areas = len(area_names_all)
		area_idx, area_specified = parse_area_spec(args.area, n_areas)
		area_names = [area_names_all[i] for i in area_idx]

		out_dir = nc_path.parent / "TempHist"
		out_dir.mkdir(parents=True, exist_ok=True)

		out_files = {}
		for mode in modes:
			out_path = output_filename(nc_path, mode, args, area_specified,
					explicit_min, explicit_max, explicit_bin, explicit_fg_cnt, explicit_num_dec)
			fp = open(out_path, "w", encoding="utf-8", newline="\r\n")
			for line in make_header(mode, area_names, out_bin, fg_cnt):
				fp.write(line + "\n")
			out_files[mode] = (out_path, fp)

		agg = {mode: {} for mode in modes if mode != "hourly"}
		count_var = ds.variables["count"]
		n_time = len(times)

		for start in range(0, n_time, CHUNK_TIMES):
			end = min(n_time, start + CHUNK_TIMES)
			chunk_indices = [i for i in range(start, end) if i in selected_set]
			if not chunk_indices:
				continue
			data = as_array(count_var[start:end, :, :], 0)
			data = data[:, area_idx, :]
			fill_value = getattr(count_var, "_FillValue", None)
			if fill_value is not None:
				data = np.where(data == fill_value, 0, data)

			for idx in chunk_indices:
				local = idx - start
				dt = datetimes[idx]
				thist = raw_to_thist(data[local])

				if "hourly" in modes:
					write_hist_rows(out_files["hourly"][1], "hourly", dt, thist,
							args.out_min, args.out_max, out_bin, fg_cnt, num_dec)

				if "daily" in agg:
					key = (dt.year, dt.month, dt.day)
					if key not in agg["daily"]:
						agg["daily"][key] = np.zeros_like(thist, dtype=np.uint64)
					agg["daily"][key] += thist

				if "monthly" in agg:
					key = (dt.year, dt.month)
					if key not in agg["monthly"]:
						agg["monthly"][key] = np.zeros_like(thist, dtype=np.uint64)
					agg["monthly"][key] += thist

				if "total" in agg:
					key = total_key
					if key not in agg["total"]:
						agg["total"][key] = np.zeros_like(thist, dtype=np.uint64)
					agg["total"][key] += thist

		for mode, mode_agg in agg.items():
			fp = out_files[mode][1]
			for key in sorted(mode_agg.keys()):
				write_hist_rows(fp, mode, key, mode_agg[key],
						args.out_min, args.out_max, out_bin, fg_cnt, num_dec)

		for mode, (path, fp) in out_files.items():
			fp.close()
			print(f"output: {path}")
	finally:
		if ds is not None:
			ds.close()
		cleanup_tmp(tmp_dir)


def build_parser():
	parser = argparse.ArgumentParser(
		description="temp_hist_hourly.nc を temp_hist_*.tsv に変換します。"
	)
	parser.add_argument("--nc", required=True, help="入力 temp_hist_hourly.nc")
	parser.add_argument("--mode", required=True, help="hourly/daily/monthly/total。/区切りで複数指定可")
	parser.add_argument("--min", type=int, dest="out_min", help="出力bin最低気温[℃]。未指定時はNetCDF属性 output_bin_min")
	parser.add_argument("--max", type=int, dest="out_max", help="出力bin最高気温[℃]。未指定時はNetCDF属性 output_bin_max")
	parser.add_argument("--bin", type=int, dest="out_bin", help="出力bin幅[℃]。未指定時はNetCDF属性 output_bin_width")
	parser.add_argument("--fg_cnt", type=int, choices=[0, 1], help="カウント列出力。未指定時はNetCDF属性 count_flag")
	parser.add_argument("--num_dec", type=int, choices=[1, 2], help="比率出力小数点桁。未指定時はNetCDF属性 num_decimals")
	parser.add_argument("--area", help="出力area index。例: 0, 0/1/2, 0,5, all。未指定はall")
	parser.add_argument("--years", help="対象年。例: 1999,2001 または 1999/2001")
	parser.add_argument("--months", help="対象月。例: 1/2/3/12 または 1,3")
	parser.add_argument("--days", help="対象日。例: 15 または 1,10")
	parser.add_argument("--date", help="対象日付。例: 20230112 または 20230112,20230120")
	parser.add_argument("--ym", help="対象年月。例: 202301 または 202301,202312")
	parser.add_argument("--hours", help="対象時刻。例: 22, 9,17, 0/6/12/18")
	parser.add_argument("--step", type=int, default=1, help="抽出後の時刻間引き。既定1")
	return parser


def main():
	parser = build_parser()
	args = parser.parse_args()
	try:
		process(args)
	except Exception as ex:
		print(f"ERROR: {ex}", file=sys.stderr)
		sys.exit(1)


if __name__ == "__main__":
	main()
