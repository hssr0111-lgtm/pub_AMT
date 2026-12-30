# -*- coding: utf-8 -*-
#+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#	装置		:	AMeDAS気温空間分布解析
#	ファイル名	:	cnv_thrstat_nc2tsv.py
#	目的		:	threshold_stat_hourly.nc を threshold_stat_*.tsv に変換・集約
#	作成		:	2026/05/11
#
#	[出力レイヤ設計思想 5-B-5/8-10対応、VER.0.4.6.171]
#	* 本スクリプトは AMT C++ 出力 (OutputThrStat*.txt) との完全同一性を保つ。
#	* 同期対象:
#		hourly  : AMT TXT (OutputThrStatHour)  と完全一致
#		monthly : AMT TXT (OutputThrStatMonth) と完全一致
#	* 同期ルール:「同じ集計式・同じ入力 → 同じ数値」（利用者は丸目誤差を許容しない）。
#		- 閾値順序・エリア順序・列書式（ratio/cnt）変更不可
#		- 比率(ratio)算出式（cnt / area_land_pixels × 100）を AnalCore.cpp と一致させる
#	* 関連定義（変更時は3者連動更新）:
#		- AnalCore.cpp:OutputThrStat{Hour,Month}
#		- HourlyStatNetCDF.h:CThrStatHourNC のスキーマ
#		- 本スクリプトの出力ロジック
#+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

import argparse
import ctypes
import re
import shutil
import sys
import tempfile
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from netCDF4 import Dataset


INVALID_FILENAME_CHARS = r'\/:*?"<>|'
CHUNK_TIMES = 256


def get_short_path(long_path):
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


def nc_attr(ds, name, default):
	try:
		v = getattr(ds, name)
	except AttributeError:
		return default
	if isinstance(v, np.ndarray):
		if v.size == 0:
			return default
		return v.tolist()
	return v


def format_ratio(value, num_dec):
	value = float(np.float32(value))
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
		if years is not None and dt.year not in years:
			continue
		if months is not None and dt.month not in months:
			continue
		if days is not None and dt.day not in days:
			continue
		if hours is not None and dt.hour not in hours:
			continue
		if date_spec is not None:
			d0 = datetime(dt.year, dt.month, dt.day)
			if date_spec[0] == "range":
				if d0 < date_spec[1] or d0 > date_spec[2]:
					continue
			elif d0 not in date_spec[1]:
				continue
		if ym_spec is not None:
			ym = datetime(dt.year, dt.month, 1)
			if ym_spec[0] == "range":
				if ym < ym_spec[1] or ym > ym_spec[2]:
					continue
			elif ym not in ym_spec[1]:
				continue
		selected.append(idx)

	step = max(1, int(args.step))
	if step > 1:
		selected = selected[::step]
	return selected


def parse_area_spec(text, n_entities):
	if text is None or str(text).strip().lower() == "all":
		return list(range(n_entities)), False
	areas = parse_slash_or_range(text, "--area", 0, n_entities - 1)
	return areas, True


def parse_threshold_spec(text, thresholds):
	if text is None or str(text).strip().lower() == "all":
		return list(range(len(thresholds))), False
	if "," in text:
		parts = [p.strip() for p in text.split(",") if p.strip()]
		if len(parts) != 2:
			raise ValueError(f"--threshold の範囲指定が不正です: {text}")
		v0 = int(parts[0])
		v1 = int(parts[1])
		lo = min(v0, v1)
		hi = max(v0, v1)
		idx = [i for i, v in enumerate(thresholds) if lo <= v <= hi]
		if not idx:
			raise ValueError(f"--threshold 範囲内にNetCDF内の閾値がありません: {text}")
		return idx, True
	values = parse_slash_or_range(text, "--threshold")
	idx = []
	for v in values:
		if v not in thresholds:
			raise ValueError(f"--threshold にNetCDF内に存在しない閾値が指定されました: {v}")
		idx.append(thresholds.index(v))
	return idx, True


def ratio_var_names(ds):
	return sorted([k for k in ds.variables if k.startswith("ratio_c")], key=lambda k: int(k[7:]))


def cnt_var_names(ds):
	return sorted([k for k in ds.variables if k.startswith("cnt_c")], key=lambda k: int(k[5:]))


def filter_token(args, area_specified, threshold_specified):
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
	if threshold_specified:
		tokens.append(f"thr{safe_filename_part(args.threshold)}")
	if area_specified:
		tokens.append(f"a{safe_filename_part(args.area)}")
	return "_".join(tokens)


def output_filename(nc_path, mode, args, area_specified, threshold_specified, explicit_cnt, explicit_num_dec):
	stem = Path(nc_path).stem
	if stem.endswith("_threshold_stat_hourly"):
		stem = stem[:-len("_hourly")]
	tokens = [stem, mode]
	ft = filter_token(args, area_specified, threshold_specified)
	if ft:
		tokens.append(ft)
	if explicit_cnt:
		tokens.append(f"cnt{args.fg_cnt}")
	if explicit_num_dec:
		tokens.append(f"dec{args.num_dec}")
	name = "_".join(safe_filename_part(t) for t in tokens) + ".tsv"
	return Path(nc_path).parent / "ThresholdStat" / name


def make_total_key(datetimes, selected):
	sel_dt = [datetimes[i] for i in selected]
	years = [dt.year for dt in sel_dt]
	months = []
	for dt in sel_dt:
		if dt.month not in months:
			months.append(dt.month)
	return f"{min(years):04d}-{max(years):04d}_" + "-".join(str(m) for m in months)


def make_hourly_header(thresholds, entity_names, fg_cnt):
	lines = []
	header = ["日時", "年", "月", "日", "時"]
	for th in thresholds:
		for nm in entity_names:
			header.append(f"ratio_{th:+d}_{nm}")
	if fg_cnt > 0:
		for th in thresholds:
			for nm in entity_names:
				header.append(f"cnt_{th:+d}_{nm}")
	lines.append("\t".join(header))
	return lines


def make_agg_header():
	return "\t".join([
		"集計", "年", "月", "日", "時刻数", "閾値", "エリア",
		"ratio_avg", "ratio_min", "ratio_max",
		"cnt_avg", "cnt_min", "cnt_max", "cnt_sum", "exist_steps",
	])


def init_agg(threshold_count, entity_count):
	shape = (threshold_count, entity_count)
	return {
		"steps": 0,
		"ratio_sum": np.zeros(shape, dtype=np.float64),
		"ratio_min": np.full(shape, np.inf, dtype=np.float64),
		"ratio_max": np.full(shape, -np.inf, dtype=np.float64),
		"cnt_sum": np.zeros(shape, dtype=np.uint64),
		"cnt_min": np.full(shape, np.iinfo(np.uint32).max, dtype=np.uint64),
		"cnt_max": np.zeros(shape, dtype=np.uint64),
		"exist_steps": np.zeros(shape, dtype=np.uint32),
	}


def update_agg(agg, ratio, cnt):
	agg["steps"] += 1
	agg["ratio_sum"] += ratio
	agg["ratio_min"] = np.minimum(agg["ratio_min"], ratio)
	agg["ratio_max"] = np.maximum(agg["ratio_max"], ratio)
	cnt_u = cnt.astype(np.uint64, copy=False)
	agg["cnt_sum"] += cnt_u
	agg["cnt_min"] = np.minimum(agg["cnt_min"], cnt_u)
	agg["cnt_max"] = np.maximum(agg["cnt_max"], cnt_u)
	agg["exist_steps"] += (cnt_u > 0).astype(np.uint32)


def write_hourly_row(fp, dt, thresholds, entity_names, ratio, cnt, fg_cnt, num_dec):
	row = [dt.strftime("%Y/%m/%d %H:%M"), str(dt.year), str(dt.month), str(dt.day), str(dt.hour)]
	for ti in range(len(thresholds)):
		for ei in range(len(entity_names)):
			row.append(format_ratio(float(ratio[ti, ei]), num_dec))
	if fg_cnt > 0:
		for ti in range(len(thresholds)):
			for ei in range(len(entity_names)):
				row.append(str(int(cnt[ti, ei])))
	fp.write("\t".join(row) + "\n")


def agg_key(mode, dt, total_key):
	if mode == "daily":
		return (dt.year, dt.month, dt.day)
	if mode == "monthly":
		return (dt.year, dt.month)
	return total_key


def write_agg_rows(fp, mode, key, agg, thresholds, entity_names, num_dec):
	if mode == "daily":
		year, month, day = key
		label = f"{year:04d}/{month:02d}/{day:02d}"
	elif mode == "monthly":
		year, month = key
		day = ""
		label = f"{year:04d}/{month:02d}"
	else:
		year, month, day = "", "", ""
		label = str(key)
	steps = int(agg["steps"])
	if steps <= 0:
		return
	ratio_avg = agg["ratio_sum"] / float(steps)
	cnt_avg = agg["cnt_sum"].astype(np.float64) / float(steps)
	for ti, th in enumerate(thresholds):
		for ei, nm in enumerate(entity_names):
			row = [
				label, str(year), str(month), str(day), str(steps), str(th), nm,
				format_ratio(float(ratio_avg[ti, ei]), num_dec),
				format_ratio(float(agg["ratio_min"][ti, ei]), num_dec),
				format_ratio(float(agg["ratio_max"][ti, ei]), num_dec),
				str(int(round(float(cnt_avg[ti, ei])))),
				str(int(agg["cnt_min"][ti, ei])),
				str(int(agg["cnt_max"][ti, ei])),
				str(int(agg["cnt_sum"][ti, ei])),
				str(int(agg["exist_steps"][ti, ei])),
			]
			fp.write("\t".join(row) + "\n")


def read_step(ds, ratio_vars, cnt_vars, threshold_idx, entity_idx, local_idx):
	ratio = np.empty((len(threshold_idx), len(entity_idx)), dtype=np.float32)
	cnt = np.empty((len(threshold_idx), len(entity_idx)), dtype=np.uint32)
	for oi, vi in enumerate(threshold_idx):
		r = as_array(ds.variables[ratio_vars[vi]][local_idx, :], -9999.0)
		c = as_array(ds.variables[cnt_vars[vi]][local_idx, :], 0)
		ratio[oi, :] = r[entity_idx]
		cnt[oi, :] = c[entity_idx]
	return ratio, cnt


def process(args):
	nc_path = Path(args.nc)
	if not nc_path.exists():
		raise FileNotFoundError(str(nc_path))

	ds = None
	tmp_dir = None
	try:
		ds, tmp_dir = open_netcdf_with_ascii_fallback(nc_path)
		for v in ("time", "entity_name", "land_pixels"):
			if v not in ds.variables:
				raise ValueError(f"NetCDFに必要変数がありません: {v}")

		ratio_vars = ratio_var_names(ds)
		cnt_vars = cnt_var_names(ds)
		if not ratio_vars or not cnt_vars or len(ratio_vars) != len(cnt_vars):
			raise ValueError("ratio_c* / cnt_c* 変数が不足、または個数不一致です")

		thresholds = [int(v) for v in nc_attr(ds, "threshold_degC", list(range(len(ratio_vars))))]
		if len(thresholds) != len(ratio_vars):
			thresholds = list(range(len(ratio_vars)))

		explicit_cnt = args.fg_cnt is not None
		explicit_num_dec = args.num_dec is not None
		fg_cnt = int(args.fg_cnt) if explicit_cnt else 1
		num_dec = int(args.num_dec) if explicit_num_dec else int(nc_attr(ds, "num_decimals", 1))

		modes = parse_modes(args.mode)
		times = as_array(ds.variables["time"][:], 0)
		datetimes = [unix_to_utc(t) for t in times]
		selected = build_time_mask(datetimes, args)
		if not selected:
			raise ValueError("指定条件に該当するtimeがありません")
		selected_set = set(selected)
		total_key = make_total_key(datetimes, selected)

		entity_names_all = decode_names(ds.variables["entity_name"])
		entity_idx, area_specified = parse_area_spec(args.area, len(entity_names_all))
		entity_names = [entity_names_all[i] for i in entity_idx]
		threshold_idx, threshold_specified = parse_threshold_spec(args.threshold, thresholds)
		threshold_names = [thresholds[i] for i in threshold_idx]

		out_dir = nc_path.parent / "ThresholdStat"
		out_dir.mkdir(parents=True, exist_ok=True)

		out_files = {}
		for mode in modes:
			out_path = output_filename(nc_path, mode, args, area_specified,
									   threshold_specified, explicit_cnt, explicit_num_dec)
			fp = open(out_path, "w", encoding="utf-8", newline="\r\n")
			if mode == "hourly":
				for line in make_hourly_header(threshold_names, entity_names, fg_cnt):
					fp.write(line + "\n")
			else:
				fp.write(make_agg_header() + "\n")
			out_files[mode] = (out_path, fp)

		agg = {mode: {} for mode in modes if mode != "hourly"}
		n_time = len(times)
		for start in range(0, n_time, CHUNK_TIMES):
			end = min(n_time, start + CHUNK_TIMES)
			chunk_indices = [i for i in range(start, end) if i in selected_set]
			if not chunk_indices:
				continue
			for idx in chunk_indices:
				dt = datetimes[idx]
				ratio, cnt = read_step(ds, ratio_vars, cnt_vars, threshold_idx, entity_idx, idx)
				if "hourly" in modes:
					write_hourly_row(out_files["hourly"][1], dt, threshold_names,
									 entity_names, ratio, cnt, fg_cnt, num_dec)
				for mode in agg:
					key = agg_key(mode, dt, total_key)
					if key not in agg[mode]:
						agg[mode][key] = init_agg(len(threshold_idx), len(entity_idx))
					update_agg(agg[mode][key], ratio, cnt)

		for mode, mode_agg in agg.items():
			fp = out_files[mode][1]
			for key in sorted(mode_agg.keys()):
				write_agg_rows(fp, mode, key, mode_agg[key], threshold_names, entity_names, num_dec)

		for mode, (path, fp) in out_files.items():
			fp.close()
			print(f"output: {path}")
	finally:
		if ds is not None:
			ds.close()
		cleanup_tmp(tmp_dir)


def build_parser():
	parser = argparse.ArgumentParser(
		description="threshold_stat_hourly.nc を threshold_stat_*.tsv に変換・集約します。"
	)
	parser.add_argument("--nc", required=True, help="入力 threshold_stat_hourly.nc")
	parser.add_argument("--mode", required=True, help="hourly/daily/monthly/total。/区切りで複数指定可")
	parser.add_argument("--threshold", help="対象閾値[℃]。例: -20/-15/-10 または -20,-10。未指定はall")
	parser.add_argument("--area", help="対象entity index。全域は0。例: 0, 0/1/2, 0,5, all。未指定はall")
	parser.add_argument("--fg_cnt", type=int, choices=[0, 1], help="hourlyでcnt列を出力するか。未指定は1")
	parser.add_argument("--num_dec", type=int, choices=[1, 2], help="ratio出力小数点以下桁数。未指定はNetCDF属性")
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
	# 負号始まりの --threshold 値（-20/-15 等）をargparseがオプション扱いしないよう結合する
	argv = sys.argv[1:]
	for i in range(len(argv) - 1, 0, -1):
		if argv[i - 1] == "--threshold" and not argv[i].startswith("--"):
			argv[i - 1:i + 1] = [f"--threshold={argv[i]}"]
	args = parser.parse_args(argv)
	try:
		process(args)
	except Exception as ex:
		print(f"ERROR: {ex}", file=sys.stderr)
		sys.exit(1)


if __name__ == "__main__":
	main()
