# -*- coding: utf-8 -*-
#+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#	装置		:	AMeDAS気温データを基にした気温分布解析
#	ファイル名	:	cnv_bcen_nc2gpx.py
#	目的		:	bound_centroid.nc を GPX に変換
#	作成		:	2026/05/10
#	使い方		:
#		python tools\cnv_bcen_nc2gpx.py --nc <bound_centroid.nc> --threshold -10 --target 0 --year 1999
#		python tools\cnv_bcen_nc2gpx.py --nc <bound_centroid.nc> --threshold -20/-15/-10 --target 0/1 --year 1999
#		python tools\cnv_bcen_nc2gpx.py --nc <bound_centroid.nc> --threshold -20,-10 --target 0 --year 1999 --months 12/1/2/3
#		python tools\cnv_bcen_nc2gpx.py --nc <bound_centroid.nc> --threshold -10 --target 0 --year 1999 --hours 22
#		python tools\cnv_bcen_nc2gpx.py --nc <bound_centroid.nc> --threshold -10 --target 0 --year 1999 --step 6
#+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

import argparse
import math
import re
import shutil
import sys
import tempfile
import ctypes
from datetime import datetime, timezone
from pathlib import Path
from xml.sax.saxutils import escape

import numpy as np
from netCDF4 import Dataset


GPX_HEADER = """<?xml version="1.0" encoding="UTF-8"?>
<gpx version="1.1" creator="cnv_bcen_nc2gpx.py"
     xmlns="http://www.topografix.com/GPX/1/1"
     xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance"
     xsi:schemaLocation="http://www.topografix.com/GPX/1/1
       http://www.topografix.com/GPX/1/1/gpx.xsd">
"""


INVALID_FILENAME_CHARS = r'\/:*?"<>|'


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


def e(value):
	"""XML escape."""
	return escape(str(value), {"'": "&apos;", '"': "&quot;"})


def safe_filename_part(value):
	"""Windowsのファイル名禁止文字を置換する。日本語は保持する。"""
	s = str(value).strip()
	for ch in INVALID_FILENAME_CHARS:
		s = s.replace(ch, "_")
	s = re.sub(r"\s+", "_", s)
	return s if s else "unknown"


def threshold_token(thr):
	"""閾値をファイル名用トークンへ変換する。-10 -> m10C, 5 -> p05C。"""
	thr = int(thr)
	prefix = "m" if thr < 0 else "p"
	return f"{prefix}{abs(thr):02d}C"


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


def as_array(var, fill_value=None):
	"""masked arrayを通常配列へ変換する。"""
	data = var[:]
	if np.ma.isMaskedArray(data):
		if fill_value is None:
			fill_value = getattr(var, "_FillValue", None)
			if fill_value is None:
				fill_value = np.nan if np.issubdtype(data.dtype, np.floating) else 0
		data = np.ma.filled(data, fill_value)
	return np.asarray(data)


def parse_int_list_slash(text, name):
	try:
		return [int(x.strip()) for x in text.split("/") if x.strip()]
	except ValueError as ex:
		raise ValueError(f"{name} の指定が不正です: {text}") from ex


def parse_threshold_spec(text, available_thresholds):
	"""--threshold を解析する。

	単独: -10
	複数: -20/-15/-10
	範囲: -20,-10  -> NetCDF内の閾値から -20 <= thr <= -10 を選択
	"""
	available = [int(x) for x in available_thresholds]
	available_set = set(available)

	if "," in text:
		parts = [p.strip() for p in text.split(",") if p.strip()]
		if len(parts) != 2:
			raise ValueError("--threshold の範囲指定は min,max の2値にしてください")
		v0 = int(parts[0])
		v1 = int(parts[1])
		lo = min(v0, v1)
		hi = max(v0, v1)
		selected = [v for v in available if lo <= v <= hi]
		if not selected:
			raise ValueError(f"指定範囲 {v0},{v1} に該当する閾値がNetCDF内にありません")
		return selected

	selected = parse_int_list_slash(text, "--threshold")
	missing = [v for v in selected if v not in available_set]
	if missing:
		raise ValueError(f"指定閾値がNetCDF内にありません: {missing} / available={available}")
	return selected


def parse_target_spec(text, target_ids):
	selected = parse_int_list_slash(text, "--target")
	target_set = set(int(x) for x in target_ids)
	missing = [v for v in selected if v not in target_set]
	if missing:
		raise ValueError(f"指定targetがNetCDF内にありません: {missing} / available={sorted(target_set)}")
	return selected


def parse_months(text):
	months = parse_int_list_slash(text, "--months")
	for m in months:
		if m < 1 or m > 12:
			raise ValueError(f"月指定が不正です: {m}")
	return months


def parse_hours(text):
	hours = parse_int_list_slash(text, "--hours")
	for h in hours:
		if h < 0 or h > 23:
			raise ValueError(f"時刻指定が不正です: {h}")
	if not hours:
		raise ValueError("--hours に有効な時刻がありません")
	return hours


def normalize_argv(argv):
	"""argparseが負号始まりの--threshold値をオプション扱いしないよう補正する。"""
	out = []
	i = 0
	while i < len(argv):
		if argv[i] == "--threshold" and i + 1 < len(argv) and not argv[i + 1].startswith("--"):
			out.append(f"--threshold={argv[i + 1]}")
			i += 2
			continue
		out.append(argv[i])
		i += 1
	return out


def unix_to_utc_dt(sec):
	return datetime.fromtimestamp(int(sec), tz=timezone.utc)


def open_netcdf_with_ascii_fallback(nc_path):
	"""netCDF4/HDF5がWindowsの非ASCIIパスを開けない場合、ASCII一時パスへコピーして開く。"""
	try:
		return Dataset(str(nc_path), "r"), None
	except (FileNotFoundError, OSError) as ex:
		tmp_dir = tempfile.TemporaryDirectory(prefix="amt_nc_")
		tmp_path = Path(tmp_dir.name) / "input.nc"
		try:
			shutil.copy2(nc_path, tmp_path)
			ds = Dataset(str(tmp_path), "r")
			print(f"INFO: NetCDFライブラリが元パスを直接開けないため、一時ASCIIパスで読み込みます: {tmp_path}")
			return ds, tmp_dir
		except Exception:
			tmp_dir.cleanup()
			raise ex


def make_time_filter(times_dt, ym, year, months):
	"""出力対象時刻を選択し、ファイル名suffixを返す。"""
	if ym:
		if not re.fullmatch(r"\d{6}", ym):
			raise ValueError("--ym は YYYYMM 形式で指定してください")
		y = int(ym[:4])
		m = int(ym[4:6])
		if m < 1 or m > 12:
			raise ValueError("--ym の月が不正です")
		mask = [(dt.year == y and dt.month == m) for dt in times_dt]
		return mask, ym

	if year is None:
		return [True] * len(times_dt), "all"

	if not months:
		mask = [dt.year == year for dt in times_dt]
		return mask, f"{year:04d}"

	first_m = months[0]
	last_m = months[-1]
	if first_m > last_m:
		# 例: --year 1999 --months 12/1/2/3 => 1999年12月 + 2000年1～3月
		month_set = set(months)
		mask = [
			((dt.year == year and dt.month in month_set and dt.month >= first_m) or
			 (dt.year == year + 1 and dt.month in month_set and dt.month <= last_m))
			for dt in times_dt
		]
		return mask, f"{year:04d}冬"

	month_set = set(months)
	mask = [(dt.year == year and dt.month in month_set) for dt in times_dt]
	return mask, f"{year:04d}"


def apply_hour_step_filter(times_dt, indices, hours, step):
	"""期間選択後に時刻抽出とステップ間引きを適用し、suffix追加文字列を返す。"""
	suffix_parts = []
	selected = list(indices)

	if hours:
		hour_set = set(hours)
		selected = [i for i in selected if times_dt[i].hour in hour_set]
		hour_suffix = "h" + "-".join(f"{h:02d}" for h in hours)
		suffix_parts.append(hour_suffix)

	if step > 1:
		selected = selected[::step]
		suffix_parts.append(f"step{step}")

	return selected, "_".join(suffix_parts)


def grouped_indices_by_ym(times_dt, selected_indices):
	"""月単位のtrkseg用に連続グループを作る。"""
	groups = []
	cur_key = None
	cur = []
	for idx in selected_indices:
		dt = times_dt[idx]
		key = dt.year * 100 + dt.month
		if cur and key != cur_key:
			groups.append((cur_key, cur))
			cur = []
		cur_key = key
		cur.append(idx)
	if cur:
		groups.append((cur_key, cur))
	return groups


def point_is_valid(lat, lon, valid, pixel_count, min_pixels):
	if int(valid) == 0:
		return False
	if int(pixel_count) < min_pixels:
		return False
	if not math.isfinite(float(lat)) or not math.isfinite(float(lon)):
		return False
	if float(lat) < -90.0 or float(lat) > 90.0:
		return False
	if float(lon) < -180.0 or float(lon) > 180.0:
		return False
	return True


def write_gpx(
	out_path,
	nc_name,
	threshold,
	target_id,
	target_name,
	times_dt,
	groups,
	lat,
	lon,
	x_px,
	y_px,
	pixel_count,
	min_x,
	max_x,
	min_y,
	max_y,
	width,
	height,
	valid,
	min_pixels,
):
	with open(out_path, "w", encoding="utf-8", newline="\n") as f:
		f.write(GPX_HEADER)
		f.write("  <metadata>\n")
		f.write(f"    <name>{e(out_path.stem)}</name>\n")
		f.write(f"    <desc>source={e(nc_name)} threshold={threshold} target_id={target_id} target_name={e(target_name)}</desc>\n")
		f.write("  </metadata>\n")
		f.write("  <trk>\n")
		f.write(f"    <name>{e(target_name)} {threshold:+d}C</name>\n")

		n_points = 0
		for ym_key, indices in groups:
			seg_points = []
			for i in indices:
				if point_is_valid(lat[i], lon[i], valid[i], pixel_count[i], min_pixels):
					seg_points.append(i)
			if not seg_points:
				continue

			f.write("    <trkseg>\n")
			for i in seg_points:
				dt = times_dt[i]
				iso = dt.strftime("%Y-%m-%dT%H:%M:%S+09:00")	# NC内の時刻は日本時間
				desc = (
					f"source={nc_name}; "
					f"threshold={threshold:+d}C; "
					f"target_id={target_id}; "
					f"target_name={target_name}; "
					f"pixel_count={int(pixel_count[i])}; "
					f"centroid_x_px={float(x_px[i]):.3f}; "
					f"centroid_y_px={float(y_px[i]):.3f}; "
					f"bbox_min_x={int(min_x[i])}; "
					f"bbox_max_x={int(max_x[i])}; "
					f"bbox_min_y={int(min_y[i])}; "
					f"bbox_max_y={int(max_y[i])}; "
					f"bbox_width={int(width[i])}; "
					f"bbox_height={int(height[i])}; "
					f"segment_ym={ym_key}"
				)
				f.write(f'      <trkpt lat="{float(lat[i]):.7f}" lon="{float(lon[i]):.7f}">\n')
				f.write(f"        <time>{iso}</time>\n")
				f.write(f"        <desc>{e(desc)}</desc>\n")
				f.write("      </trkpt>\n")
				n_points += 1
			f.write("    </trkseg>\n")

		f.write("  </trk>\n")
		f.write("</gpx>\n")
	return n_points


def main():
	parser = argparse.ArgumentParser(
		description="bound_centroid.nc をGPXへ変換します。",
		formatter_class=argparse.ArgumentDefaultsHelpFormatter,
	)
	parser.add_argument("--nc", required=True, help="入力 bound_centroid.nc")
	parser.add_argument("--threshold", required=True, help="閾値指定。単独=-10、複数=-20/-15/-10、範囲=-20,-10")
	parser.add_argument("--target", default="0", help="target_id指定。全域=0。複数は 0/1/2")
	parser.add_argument("--ym", default=None, help="特定年月 YYYYMM")
	parser.add_argument("--year", type=int, default=None, help="特定年。--months が年跨ぎの場合は冬季指定扱い")
	parser.add_argument("--months", default=None, help="対象月。例: 1/2/3, 7/8/9, 12/1/2/3")
	parser.add_argument("--hours", default=None, help="出力対象時刻。例: 22, 0/6/12/18, 22/23/0/1/2/3")
	parser.add_argument("--step", type=int, default=1, help="期間・時刻抽出後のN点間引き。1で間引きなし")
	parser.add_argument("--min-pixels", type=int, default=1, help="GPXに出力する最小境界ピクセル数")
	args = parser.parse_args(normalize_argv(sys.argv[1:]))

	nc_path = Path(args.nc)
	if not nc_path.exists():
		raise FileNotFoundError(str(nc_path))
	nc_read_path = Path(get_short_path(nc_path))
	if not nc_read_path.exists():
		nc_read_path = nc_path
	if args.ym and args.year is not None:
		raise ValueError("--ym と --year は同時指定できません")

	months = parse_months(args.months) if args.months else None
	hours = parse_hours(args.hours) if args.hours else None
	if args.step < 1:
		raise ValueError("--step は1以上で指定してください")

	ds = None
	tmp_dir = None
	try:
		ds, tmp_dir = open_netcdf_with_ascii_fallback(nc_read_path)
		required = [
			"time", "threshold", "target_id", "target_name",
			"centroid_lat", "centroid_lon", "centroid_x_px", "centroid_y_px",
			"pixel_count", "min_x_px", "max_x_px", "min_y_px", "max_y_px",
			"width_px", "height_px", "valid_flag",
		]
		missing = [name for name in required if name not in ds.variables]
		if missing:
			raise ValueError(f"必要な変数がありません: {missing}")

		times = as_array(ds.variables["time"], 0)
		times_dt = [unix_to_utc_dt(sec) for sec in times]
		thresholds = [int(x) for x in as_array(ds.variables["threshold"], 0)]
		target_ids = [int(x) for x in as_array(ds.variables["target_id"], 0)]
		target_names = decode_names(ds.variables["target_name"])

		selected_thresholds = parse_threshold_spec(args.threshold, thresholds)
		selected_targets = parse_target_spec(args.target, target_ids)
		time_mask, suffix = make_time_filter(times_dt, args.ym, args.year, months)
		selected_time_indices = [i for i, ok in enumerate(time_mask) if ok]
		selected_time_indices, suffix_add = apply_hour_step_filter(times_dt, selected_time_indices, hours, args.step)
		if suffix_add:
			suffix = f"{suffix}_{suffix_add}"
		if not selected_time_indices:
			raise ValueError("指定期間に該当するtimeがありません")

		thr_index = {thr: i for i, thr in enumerate(thresholds)}
		target_index = {tid: i for i, tid in enumerate(target_ids)}

		lat_all = as_array(ds.variables["centroid_lat"])
		lon_all = as_array(ds.variables["centroid_lon"])
		x_all = as_array(ds.variables["centroid_x_px"])
		y_all = as_array(ds.variables["centroid_y_px"])
		cnt_all = as_array(ds.variables["pixel_count"], 0)
		min_x_all = as_array(ds.variables["min_x_px"], 65535)
		max_x_all = as_array(ds.variables["max_x_px"], 65535)
		min_y_all = as_array(ds.variables["min_y_px"], 65535)
		max_y_all = as_array(ds.variables["max_y_px"], 65535)
		width_all = as_array(ds.variables["width_px"], 65535)
		height_all = as_array(ds.variables["height_px"], 65535)
		valid_all = as_array(ds.variables["valid_flag"], 0)
	finally:
		if ds is not None:
			ds.close()
		if tmp_dir is not None:
			tmp_dir.cleanup()

	out_dir = nc_path.parent / "GPX"
	out_dir.mkdir(parents=True, exist_ok=True)
	base = nc_path.stem

	total_files = 0
	total_points = 0
	groups = grouped_indices_by_ym(times_dt, selected_time_indices)

	for thr in selected_thresholds:
		ti = thr_index[thr]
		for target_id in selected_targets:
			gi = target_index[target_id]
			target_name = target_names[gi] if gi < len(target_names) else f"target{target_id}"
			out_name = (
				f"{base}_{threshold_token(thr)}_"
				f"{safe_filename_part(target_name)}_"
				f"{safe_filename_part(suffix)}.gpx"
			)
			out_path = out_dir / out_name
			n_points = write_gpx(
				out_path=out_path,
				nc_name=nc_path.name,
				threshold=thr,
				target_id=target_id,
				target_name=target_name,
				times_dt=times_dt,
				groups=groups,
				lat=lat_all[:, ti, gi],
				lon=lon_all[:, ti, gi],
				x_px=x_all[:, ti, gi],
				y_px=y_all[:, ti, gi],
				pixel_count=cnt_all[:, ti, gi],
				min_x=min_x_all[:, ti, gi],
				max_x=max_x_all[:, ti, gi],
				min_y=min_y_all[:, ti, gi],
				max_y=max_y_all[:, ti, gi],
				width=width_all[:, ti, gi],
				height=height_all[:, ti, gi],
				valid=valid_all[:, ti, gi],
				min_pixels=args.min_pixels,
			)
			total_files += 1
			total_points += n_points
			print(f"GPX: {out_path} points={n_points}")

	print(f"done: files={total_files} points={total_points}")


if __name__ == "__main__":
	try:
		main()
	except Exception as ex:
		print(f"ERROR: {ex}", file=sys.stderr)
		sys.exit(1)
