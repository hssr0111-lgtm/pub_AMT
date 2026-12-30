#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#	装置		:	AMeDAS気温データを基にした気温分布解析
#	ファイル名	:	est_lapse_rate_robust.py
#	目的		:	AMeDASバイナリデータから高度補正係数を安定推定し、AMT cfg形式で出力
#	作成		:	2026/05/04
#++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
"""
AMeDAS 2000年以前バイナリ(AMDyyyy.mm / IDXyyyy.mm)から lapse_rate [degC/m] を推定する。

特徴:
  - 仕様(f_amedas.txt)に沿って AMD/IDX を読み込む
  - 時刻ごとに T = b0 + b1*alt + b2*lat + b3*lon を OLS 推定
  - 説明変数を時刻ごとの有効観測点で中心化・標準化し、数値安定性を上げる
  - 高度レンジ、条件数、係数範囲で異常な時刻を除外
  - 時間帯ありの場合、AMT がそのまま読める VALUE<zone>_<band> を出力

例:
  python tools/est_lapse_rate_robust.py 1979 2000 --root U:\\AMeDAS --lat 31.5/33.0/40.0/43.0 --hours 6/11/17/22
"""

from __future__ import annotations

import argparse
import calendar
import os
import struct
import sys
import time
from collections import defaultdict

import numpy as np


AMD_STRUCT = struct.Struct("<hihhhh" + "hBBhh" * 24 + "h" * 17 + "16x")
IDX_REC_SIZE = 54
AMD_REC_SIZE = 256
TEMP_MISSING = 32767

SEASONS = ("WINTER", "SPRING", "SUMMER", "AUTUMN")
SEASON_MONTHS = {
	"WINTER": {12, 1, 2},
	"SPRING": {3, 4, 5},
	"SUMMER": {6, 7, 8},
	"AUTUMN": {9, 10, 11},
}


def parse_float_list(text: str, n: int, name: str) -> list[float]:
	parts = [p.strip() for p in text.replace(",", "/").split("/") if p.strip()]
	if len(parts) != n:
		raise ValueError(f"{name} は {n} 個指定してください: {text}")
	return [float(p) for p in parts]


def parse_int_list(text: str, name: str) -> list[int]:
	parts = [p.strip() for p in text.replace(",", "/").split("/") if p.strip()]
	vals = [int(p) for p in parts]
	if any(h < 0 or h > 23 for h in vals):
		raise ValueError(f"{name} は 0..23 の範囲で指定してください: {text}")
	return vals


def make_hours(start: int, end_exclusive: int) -> list[int]:
	hours = []
	h = start
	while h != end_exclusive:
		hours.append(h)
		h = (h + 1) % 24
	return hours


def make_time_bands(hours_arg: str | None) -> list[tuple[int, str, list[int]]]:
	if not hours_arg:
		return [(0, "全時刻", list(range(24)))]

	start = parse_int_list(hours_arg, "hours")
	if len(start) == 2:
		s, e = start
		return [(0, f"{s:02d}-{e:02d}", make_hours(s, (e + 1) % 24))]

	if len(start) != 4:
		raise ValueError("--hours は未指定、2個、またはAMT形式の4個で指定してください")

	if start != sorted(start):
		raise ValueError("--hours の4個指定は昇順にしてください")

	raw = []
	for i, s in enumerate(start):
		e_ex = start[(i + 1) % 4]
		e = (e_ex - 1) % 24
		raw.append((i, f"{s:02d}-{e:02d}", make_hours(s, e_ex)))

	# AMT側: band0=夜間(hour<th0 or hour>=th3), band1=昇温, band2=高温, band3=降温
	return [
		(0, raw[3][1], raw[3][2]),
		(1, raw[0][1], raw[0][2]),
		(2, raw[1][1], raw[1][2]),
		(3, raw[2][1], raw[2][2]),
	]


def get_season(month: int) -> str:
	for season, months in SEASON_MONTHS.items():
		if month in months:
			return season
	return "WINTER"


def get_zone(lat: float, thresholds: list[float]) -> int:
	for i, th in enumerate(thresholds):
		if lat < th:
			return i + 1
	return len(thresholds) + 1


def zone_label(zone: int, thresholds: list[float]) -> str:
	lo = thresholds[zone - 2] if zone > 1 else None
	hi = thresholds[zone - 1] if zone <= len(thresholds) else None
	if lo is None:
		return f"lat<{hi:g}"
	if hi is None or hi >= 900:
		return f"lat>={lo:g}"
	return f"{lo:g}<=lat<{hi:g}"


def load_idx(root: str, year: int, month: int) -> dict[int, tuple[float, float, float]]:
	path = os.path.join(root, str(year), "STNIDX", "IDX", f"IDX{year}.{month:02d}")
	if not os.path.exists(path):
		return {}

	stations: dict[int, tuple[float, float, float]] = {}
	with open(path, "rb") as fp:
		raw = fp.read()

	for off in range(0, len(raw) - IDX_REC_SIZE + 1, IDX_REC_SIZE):
		rec = raw[off:off + IDX_REC_SIZE]
		try:
			sid = int(rec[0:5].decode("ascii").strip())
			lat_d = int(rec[37:39].decode("ascii").strip())
			lat_m = int(rec[39:42].decode("ascii").strip()) / 600.0
			lon_d = int(rec[42:45].decode("ascii").strip())
			lon_m = int(rec[45:48].decode("ascii").strip()) / 600.0
			alt_s = rec[48:52].decode("ascii").strip()
			alt = float(alt_s) if alt_s else np.nan
		except ValueError:
			continue
		if np.isfinite(alt):
			stations[sid] = (lat_d + lat_m, lon_d + lon_m, alt)
	return stations


def load_amd_temps(root: str, year: int, month: int, station_ids: set[int]) -> dict[int, np.ndarray]:
	path = os.path.join(root, str(year), f"AMD{year}.{month:02d}")
	if not os.path.exists(path):
		return {}

	days = calendar.monthrange(year, month)[1]
	out: dict[int, np.ndarray] = {}
	with open(path, "rb") as fp:
		raw = fp.read()

	for off in range(0, len(raw) - AMD_REC_SIZE + 1, AMD_REC_SIZE):
		rec = raw[off:off + AMD_REC_SIZE]
		vals = AMD_STRUCT.unpack(rec)
		if vals[0] not in (0, AMD_REC_SIZE):
			continue
		sid = int(vals[1])
		kind = int(vals[2])
		day = int(vals[5])
		if sid not in station_ids or kind != 4 or day < 1 or day > days:
			continue
		arr = out.get(sid)
		if arr is None:
			arr = np.full((days, 24), np.nan, dtype=np.float32)
			out[sid] = arr
		for h in range(24):
			v = vals[6 + h * 5 + 4]
			if v != TEMP_MISSING:
				arr[day - 1, h] = np.float32(v * 0.1)
	return out


def ols_lapse_one(alts: np.ndarray, lats: np.ndarray, lons: np.ndarray, temps: np.ndarray,
				  min_points: int, min_alt_range: float, max_cond: float,
				  slope_min: float, slope_max: float) -> tuple[float | None, str]:
	valid = np.isfinite(temps) & np.isfinite(alts) & np.isfinite(lats) & np.isfinite(lons)
	if int(valid.sum()) < min_points:
		return None, "few_points"

	a = alts[valid].astype(np.float64)
	la = lats[valid].astype(np.float64)
	lo = lons[valid].astype(np.float64)
	t = temps[valid].astype(np.float64)

	if float(a.max() - a.min()) < min_alt_range:
		return None, "low_alt_range"

	X = np.column_stack((a, la, lo))
	mu = X.mean(axis=0)
	sd = X.std(axis=0)
	if np.any(sd <= 0.0):
		return None, "zero_std"

	Xs = (X - mu) / sd
	A = np.column_stack((np.ones(len(t)), Xs))
	cond = float(np.linalg.cond(A))
	if not np.isfinite(cond) or cond > max_cond:
		return None, "ill_conditioned"

	try:
		coef, _, rank, _ = np.linalg.lstsq(A, t, rcond=None)
	except np.linalg.LinAlgError:
		return None, "linalg"
	if rank != 4:
		return None, "rank"

	slope = float(coef[1] / sd[0])
	if slope < slope_min or slope > slope_max:
		return None, "slope_range"
	return slope, "ok"


def robust_summary(vals: list[float], iqr_factor: float) -> dict[str, float | int | None]:
	if not vals:
		return {"n": 0, "median": None, "std": None, "q25": None, "q75": None, "mad": None}

	arr = np.array(vals, dtype=np.float64)
	q25, q75 = np.percentile(arr, [25, 75])
	iqr = q75 - q25
	if iqr > 0.0:
		arr = arr[(arr >= q25 - iqr_factor * iqr) & (arr <= q75 + iqr_factor * iqr)]

	if len(arr) == 0:
		return {"n": 0, "median": None, "std": None, "q25": None, "q75": None, "mad": None}

	med = float(np.median(arr))
	mad = float(np.median(np.abs(arr - med)))
	std = float(np.std(arr, ddof=1)) if len(arr) > 1 else 0.0
	q25, q75 = np.percentile(arr, [25, 75])
	return {"n": int(len(arr)), "median": med, "std": std, "q25": float(q25), "q75": float(q75), "mad": mad}


def print_cfg(results, thresholds: list[float], bands, hours_arg: str | None, iqr_factor: float) -> None:
	print()
	print("[LAPSE]")
	print("LAT   = " + " / ".join(f"{x:g}" for x in thresholds))
	if hours_arg and len(bands) == 4:
		print("HOUR  = " + " / ".join(str(x) for x in parse_int_list(hours_arg, "hours")))
	print("SEASON = 3 / 6 / 9")

	for z in range(1, len(thresholds) + 2):
		print(f"# ゾーン{z}: {zone_label(z, thresholds)}")
		if hours_arg and len(bands) == 4:
			for band_idx, _, _ in bands:
				vals = []
				for season in SEASONS:
					s = robust_summary(results[(band_idx, season, z)], iqr_factor)
					vals.append("0.0000" if s["median"] is None else f"{s['median']:.4f}")
				print(f"VALUE{z}_{band_idx} = " + "/".join(vals))
		else:
			vals = []
			for season in SEASONS:
				s = robust_summary(results[(0, season, z)], iqr_factor)
				vals.append("0.0000" if s["median"] is None else f"{s['median']:.4f}")
			print(f"VALUE{z}   = " + "/".join(vals))


def print_diagnostics(results, rejects, thresholds: list[float], bands, iqr_factor: float) -> None:
	print()
	print("詳細統計")
	for band_idx, band_label, hours in bands:
		print(f"\n[{band_idx}] {band_label} ({len(hours)}時間/日)")
		for season in SEASONS:
			for z in range(1, len(thresholds) + 2):
				s = robust_summary(results[(band_idx, season, z)], iqr_factor)
				if s["n"] == 0:
					continue
				print(f"  {season:<6} zone{z} {zone_label(z, thresholds):<16} "
					  f"median={s['median']:+.4f} std={s['std']:.4f} "
					  f"q25={s['q25']:+.4f} q75={s['q75']:+.4f} n={s['n']:,}")

	print()
	print("除外理由")
	for reason, n in sorted(rejects.items(), key=lambda x: (-x[1], x[0])):
		print(f"  {reason:<16} {n:,}")


def main() -> int:
	ap = argparse.ArgumentParser(description="AMeDASバイナリから高度補正係数を推定")
	ap.add_argument("start_year", type=int)
	ap.add_argument("end_year", type=int)
	ap.add_argument("--root", default=r"U:\AMeDAS")
	ap.add_argument("--lat", default="31.5/33.0/40.0/43.0")
	ap.add_argument("--hours", default=None, help="例: 6/11/17/22。未指定なら全時刻")
	ap.add_argument("--min-points", type=int, default=30)
	ap.add_argument("--min-alt-range", type=float, default=150.0)
	ap.add_argument("--max-cond", type=float, default=200.0)
	ap.add_argument("--slope-min", type=float, default=-0.020)
	ap.add_argument("--slope-max", type=float, default=0.010)
	ap.add_argument("--iqr", type=float, default=1.5)
	args = ap.parse_args()

	thresholds = parse_float_list(args.lat, 4, "lat")
	bands = make_time_bands(args.hours)

	print(f"期間      : {args.start_year}-{args.end_year}")
	print(f"AMEDAS    : {args.root}")
	print(f"緯度境界  : {' / '.join(f'{x:g}' for x in thresholds)}")
	for band_idx, label, hours in bands:
		print(f"時間帯    : band{band_idx} {label} ({len(hours)}時間/日)")
	print(f"採用条件  : min_points={args.min_points} min_alt_range={args.min_alt_range:g}m max_cond={args.max_cond:g}")

	results = defaultdict(list)
	rejects = defaultdict(int)
	total = (args.end_year - args.start_year + 1) * 12
	done = 0
	t0 = time.time()

	for year in range(args.start_year, args.end_year + 1):
		for month in range(1, 13):
			done += 1
			elapsed = time.time() - t0
			eta = elapsed / done * (total - done) if done else 0.0
			print(f"\r{year}/{month:02d} [{done}/{total}] 経過:{elapsed:6.0f}s 残:{eta:6.0f}s", end="", flush=True)

			stations = load_idx(args.root, year, month)
			if not stations:
				continue
			temps = load_amd_temps(args.root, year, month, set(stations))
			if not temps:
				continue

			ids = sorted(temps)
			lats = np.array([stations[s][0] for s in ids], dtype=np.float64)
			lons = np.array([stations[s][1] for s in ids], dtype=np.float64)
			alts = np.array([stations[s][2] for s in ids], dtype=np.float64)
			zones = np.array([get_zone(float(stations[s][0]), thresholds) for s in ids], dtype=np.int16)
			temp = np.stack([temps[s] for s in ids], axis=0)
			season = get_season(month)

			for band_idx, _, hours in bands:
				for day in range(temp.shape[1]):
					for hour in hours:
						row = temp[:, day, hour]
						for z in range(1, len(thresholds) + 2):
							mask = zones == z
							if int(mask.sum()) < args.min_points:
								continue
							slope, reason = ols_lapse_one(
								alts[mask], lats[mask], lons[mask], row[mask],
								args.min_points, args.min_alt_range, args.max_cond,
								args.slope_min, args.slope_max)
							if slope is None:
								rejects[reason] += 1
							else:
								results[(band_idx, season, z)].append(slope)

	print(f"\r完了 [{total}/{total}] 経過:{time.time() - t0:.0f}s" + " " * 24)
	print_cfg(results, thresholds, bands, args.hours, args.iqr)
	print_diagnostics(results, rejects, thresholds, bands, args.iqr)
	return 0


if __name__ == "__main__":
	sys.exit(main())
