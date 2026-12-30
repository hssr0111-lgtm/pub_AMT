#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#	装置		:	AMeDAS気温空間分布解析
#	ファイル名	:	extract_dem_terrain.py
#	目的		:	観測点メッシュ周辺のDEM地形特徴量を抽出する
#	作成		:	2026/05/04
#++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
"""
観測点別のTSV（例: analyze_stnbr.py の *_station.tsv）とDEM GeoTIFFから、
各観測点メッシュ周辺の地形特徴量を作成する。

出力は 1行 = target_id の地形特徴量TSV。
近傍・LOOCV集計とは分け、target_id / target_x / target_y で後から結合する前提。

例:
  python tools\\extract_dem_terrain.py ^
    --dem U:\\DEM\\Gunma-Toyama_50m.tif ^
    --station C:\\AMT\\Result\\20260504\\stnbr_20230112_station.tsv ^
    --out C:\\AMT\\Result\\20260504\\gnt50_terrain.tsv

半径を変える例:
  python tools\\extract_dem_terrain.py ^
    --dem U:\\DEM\\Gunma-Toyama_50m.tif ^
    --station C:\\AMT\\Result\\20260504\\stnbr_20230112_station.tsv ^
    --radii-px 3,5,10,20,40 ^
    --out C:\\AMT\\Result\\20260504\\gnt50_terrain.tsv

物理距離半径で抽出する例（緯度による東西ピクセル距離差を吸収）:
  python tools\\extract_dem_terrain.py ^
    --dem U:\\DEM\\Japan_50m.tif ^
    --station C:\\AMT\\Result\\20260504\\StNbrDump\\*\\HOK250_stnbr_*.tsv ^
    --include-neighbors ^
    --radii-m 250,500,1000,2000 ^
    --out C:\\AMT\\Result\\20260504\\hok_stnbr12_jpn50_terrain_m.tsv

ST_NBR_DUMPの近傍点も含める例:
  python tools\\extract_dem_terrain.py ^
    --dem U:\\DEM\\Japan_50m.tif ^
    --station C:\\AMT\\Result\\20260504\\GNT250_stnbr_20230112_*.tsv ^
    --include-neighbors ^
    --out C:\\AMT\\Result\\20260504\\jpn50_terrain_with_nbr.tsv

依存:
  pip install numpy rasterio
"""

from __future__ import annotations

import argparse
import csv
import glob
import math
from dataclasses import dataclass

import numpy as np
import rasterio


BASE_COLS = [
	"target_id",
	"target_name",
	"target_x",
	"target_y",
	"target_lat",
	"target_lon",
	"station_alt",
	"station_mesh_alt",
	"dem_alt",
	"dem_station_alt_diff",
	"dem_mesh_alt_diff",
	"slope_deg_3x3",
	"aspect_deg_3x3",
	"northness_3x3",
	"eastness_3x3",
]


@dataclass
class Station:
	target_id: str
	target_name: str
	x: int
	y: int
	lat: str
	lon: str
	station_alt: float
	mesh_alt: float


def parse_float(text: str | None) -> float:
	if text is None or text == "":
		return math.nan
	try:
		return float(text.replace(",", ""))
	except ValueError:
		return math.nan


def parse_int(text: str | None) -> int | None:
	if text is None or text == "":
		return None
	try:
		return int(float(text.replace(",", "")))
	except ValueError:
		return None


def finite(v: float) -> bool:
	return math.isfinite(v)


def fmt(v: float, nd: int = 6) -> str:
	if not finite(v):
		return ""
	return f"{v:.{nd}f}"


def read_station_points(path: str, transform=None, dem_shape: tuple[int, int] | None = None, xy_from_lonlat: bool = False) -> list[Station]:
	points: dict[str, Station] = {}
	for p in expand_paths([path]):
		read_station_points_one(p, points, transform, dem_shape, xy_from_lonlat)
	return list(points.values())


def read_station_points_one(
	path: str,
	points: dict[str, Station],
	transform=None,
	dem_shape: tuple[int, int] | None = None,
	xy_from_lonlat: bool = False,
) -> None:
	for enc in ("utf-8-sig", "utf-8", "cp932"):
		try:
			with open(path, "r", encoding=enc, newline="") as f:
				rows = list(csv.DictReader(f, delimiter="\t"))
			break
		except UnicodeDecodeError:
			continue
	else:
		raise UnicodeDecodeError("utf-8", b"", 0, 1, f"cannot decode {path}")

	for r in rows:
		target_id = r.get("target_id") or r.get("ID")
		if not target_id or target_id in points:
			continue
		lat_text = r.get("target_lat") or r.get("緯度") or ""
		lon_text = r.get("target_lon") or r.get("経度") or ""
		if xy_from_lonlat and transform is not None:
			x, y = xy_from_lonlat_value(transform, parse_float(lon_text), parse_float(lat_text))
		else:
			x = parse_int(r.get("target_x") or r.get("メッシュX"))
			y = parse_int(r.get("target_y") or r.get("メッシュY"))
		if x is None or y is None:
			continue
		if dem_shape is not None:
			h, w = dem_shape
			if x < 0 or x >= w or y < 0 or y >= h:
				continue
		points[target_id] = Station(
			target_id=target_id,
			target_name=r.get("target_name") or r.get("観測点名") or "",
			x=x,
			y=y,
			lat=lat_text,
			lon=lon_text,
			station_alt=parse_float(r.get("target_alt") or r.get("観測点高度")),
			mesh_alt=parse_float(r.get("target_mesh_alt") or r.get("メッシュ高度")),
		)


def expand_paths(patterns: list[str]) -> list[str]:
	paths: list[str] = []
	for pat in patterns:
		matches = glob.glob(pat)
		if matches:
			paths.extend(matches)
		else:
			paths.append(pat)
	return sorted(dict.fromkeys(paths))


def read_rows(path: str) -> list[dict[str, str]]:
	for enc in ("utf-8-sig", "utf-8", "cp932"):
		try:
			with open(path, "r", encoding=enc, newline="") as f:
				return list(csv.DictReader(f, delimiter="\t"))
		except UnicodeDecodeError:
			continue
	raise UnicodeDecodeError("utf-8", b"", 0, 1, f"cannot decode {path}")


def xy_from_lonlat_value(transform, lon: float, lat: float) -> tuple[int | None, int | None]:
	if not finite(lon) or not finite(lat):
		return None, None
	col, row = (~transform) * (lon, lat)
	return int(math.floor(col)), int(math.floor(row))


def append_neighbor_points(paths: list[str], points: dict[str, Station], transform, dem_shape: tuple[int, int]) -> None:
	h, w = dem_shape
	for path in expand_paths(paths):
		for r in read_rows(path):
			nbr_id = r.get("nbr_id", "")
			if not nbr_id or nbr_id == "-1" or nbr_id in points:
				continue
			lon = parse_float(r.get("nbr_lon"))
			lat = parse_float(r.get("nbr_lat"))
			x, y = xy_from_lonlat_value(transform, lon, lat)
			if x is None or y is None:
				continue
			if x < 0 or x >= w or y < 0 or y >= h:
				continue
			points[nbr_id] = Station(
				target_id=nbr_id,
				target_name=r.get("nbr_name", ""),
				x=x,
				y=y,
				lat=r.get("nbr_lat", ""),
				lon=r.get("nbr_lon", ""),
				station_alt=parse_float(r.get("nbr_alt")),
				mesh_alt=parse_float(r.get("nbr_mesh_alt")),
			)


def parse_radii_px(text: str) -> list[int]:
	out = []
	for p in text.replace("/", ",").split(","):
		p = p.strip()
		if not p:
			continue
		v = int(p)
		if v > 0:
			out.append(v)
	if not out:
		raise ValueError("--radii-px に有効な半径がありません")
	return sorted(dict.fromkeys(out))


def parse_radii_m(text: str) -> list[float]:
	out = []
	for p in text.replace("/", ",").split(","):
		p = p.strip()
		if not p:
			continue
		v = float(p)
		if v > 0.0:
			out.append(v)
	if not out:
		raise ValueError("--radii-m に有効な半径がありません")
	return sorted(dict.fromkeys(out))


def valid_values(arr: np.ndarray) -> np.ndarray:
	vals = arr[np.isfinite(arr)]
	return vals.astype(np.float64, copy=False)


def window_values(dem: np.ndarray, x: int, y: int, radius: int) -> np.ndarray:
	h, w = dem.shape
	x0 = max(0, x - radius)
	x1 = min(w, x + radius + 1)
	y0 = max(0, y - radius)
	y1 = min(h, y + radius + 1)
	return dem[y0:y1, x0:x1]


def metric_window_values(dem: np.ndarray, x: int, y: int, radius_m: float, dx_m: float, dy_m: float) -> np.ndarray:
	h, w = dem.shape
	rx = max(1, int(math.ceil(radius_m / dx_m)))
	ry = max(1, int(math.ceil(radius_m / dy_m)))
	x0 = max(0, x - rx)
	x1 = min(w, x + rx + 1)
	y0 = max(0, y - ry)
	y1 = min(h, y + ry + 1)
	win = dem[y0:y1, x0:x1]
	yy, xx = np.ogrid[y0:y1, x0:x1]
	dist = np.sqrt(((xx - x) * dx_m) ** 2 + ((yy - y) * dy_m) ** 2)
	return win[dist <= radius_m]


def ring_values(dem: np.ndarray, x: int, y: int, r_inner: int, r_outer: int) -> np.ndarray:
	win = window_values(dem, x, y, r_outer)
	yy, xx = np.ogrid[:win.shape[0], :win.shape[1]]
	cy = min(r_outer, y)
	cx = min(r_outer, x)
	dist = np.sqrt((yy - cy) ** 2 + (xx - cx) ** 2)
	mask = (dist > r_inner) & (dist <= r_outer)
	return win[mask]


def metric_ring_values(dem: np.ndarray, x: int, y: int, r_inner_m: float, r_outer_m: float, dx_m: float, dy_m: float) -> np.ndarray:
	h, w = dem.shape
	rx = max(1, int(math.ceil(r_outer_m / dx_m)))
	ry = max(1, int(math.ceil(r_outer_m / dy_m)))
	x0 = max(0, x - rx)
	x1 = min(w, x + rx + 1)
	y0 = max(0, y - ry)
	y1 = min(h, y + ry + 1)
	win = dem[y0:y1, x0:x1]
	yy, xx = np.ogrid[y0:y1, x0:x1]
	dist = np.sqrt(((xx - x) * dx_m) ** 2 + ((yy - y) * dy_m) ** 2)
	mask = (dist > r_inner_m) & (dist <= r_outer_m)
	return win[mask]


def safe_percentile(vals: np.ndarray, p: float) -> float:
	if vals.size == 0:
		return math.nan
	return float(np.percentile(vals, p))


def terrain_window_features(dem: np.ndarray, x: int, y: int, radius: int, center: float) -> dict[str, float]:
	vals = valid_values(window_values(dem, x, y, radius))
	if vals.size == 0:
		return {}

	mean = float(np.mean(vals))
	minv = float(np.min(vals))
	maxv = float(np.max(vals))
	std = float(np.std(vals, ddof=1)) if vals.size > 1 else 0.0
	p10 = safe_percentile(vals, 10)
	p50 = safe_percentile(vals, 50)
	p90 = safe_percentile(vals, 90)

	pfx = f"r{radius}px"
	out = {
		f"{pfx}_n": float(vals.size),
		f"{pfx}_mean_alt": mean,
		f"{pfx}_min_alt": minv,
		f"{pfx}_max_alt": maxv,
		f"{pfx}_std_alt": std,
		f"{pfx}_range_alt": maxv - minv,
		f"{pfx}_p10_alt": p10,
		f"{pfx}_p50_alt": p50,
		f"{pfx}_p90_alt": p90,
		f"{pfx}_tpi_mean": center - mean if finite(center) else math.nan,
		f"{pfx}_tpi_p50": center - p50 if finite(center) else math.nan,
		f"{pfx}_valley_depth_p90": p90 - center if finite(center) else math.nan,
		f"{pfx}_ridge_height_p10": center - p10 if finite(center) else math.nan,
	}

	ring = valid_values(ring_values(dem, x, y, max(0, radius // 2), radius))
	if ring.size > 0:
		ring_mean = float(np.mean(ring))
		ring_p90 = safe_percentile(ring, 90)
		out[f"{pfx}_ring_mean_alt"] = ring_mean
		out[f"{pfx}_ring_p90_alt"] = ring_p90
		out[f"{pfx}_center_minus_ring_mean"] = center - ring_mean if finite(center) else math.nan
		out[f"{pfx}_ring_p90_minus_center"] = ring_p90 - center if finite(center) else math.nan
	else:
		out[f"{pfx}_ring_mean_alt"] = math.nan
		out[f"{pfx}_ring_p90_alt"] = math.nan
		out[f"{pfx}_center_minus_ring_mean"] = math.nan
		out[f"{pfx}_ring_p90_minus_center"] = math.nan

	return out


def terrain_metric_features(dem: np.ndarray, x: int, y: int, radius_m: float, center: float, dx_m: float, dy_m: float) -> dict[str, float]:
	vals = valid_values(metric_window_values(dem, x, y, radius_m, dx_m, dy_m))
	if vals.size == 0:
		return {}

	mean = float(np.mean(vals))
	minv = float(np.min(vals))
	maxv = float(np.max(vals))
	std = float(np.std(vals, ddof=1)) if vals.size > 1 else 0.0
	p10 = safe_percentile(vals, 10)
	p50 = safe_percentile(vals, 50)
	p90 = safe_percentile(vals, 90)

	pfx = f"r{int(round(radius_m))}m"
	out = {
		f"{pfx}_n": float(vals.size),
		f"{pfx}_mean_alt": mean,
		f"{pfx}_min_alt": minv,
		f"{pfx}_max_alt": maxv,
		f"{pfx}_std_alt": std,
		f"{pfx}_range_alt": maxv - minv,
		f"{pfx}_p10_alt": p10,
		f"{pfx}_p50_alt": p50,
		f"{pfx}_p90_alt": p90,
		f"{pfx}_tpi_mean": center - mean if finite(center) else math.nan,
		f"{pfx}_tpi_p50": center - p50 if finite(center) else math.nan,
		f"{pfx}_valley_depth_p90": p90 - center if finite(center) else math.nan,
		f"{pfx}_ridge_height_p10": center - p10 if finite(center) else math.nan,
	}

	ring = valid_values(metric_ring_values(dem, x, y, radius_m * 0.5, radius_m, dx_m, dy_m))
	if ring.size > 0:
		ring_mean = float(np.mean(ring))
		ring_p90 = safe_percentile(ring, 90)
		out[f"{pfx}_ring_mean_alt"] = ring_mean
		out[f"{pfx}_ring_p90_alt"] = ring_p90
		out[f"{pfx}_center_minus_ring_mean"] = center - ring_mean if finite(center) else math.nan
		out[f"{pfx}_ring_p90_minus_center"] = ring_p90 - center if finite(center) else math.nan
	else:
		out[f"{pfx}_ring_mean_alt"] = math.nan
		out[f"{pfx}_ring_p90_alt"] = math.nan
		out[f"{pfx}_center_minus_ring_mean"] = math.nan
		out[f"{pfx}_ring_p90_minus_center"] = math.nan

	return out


def local_slope_aspect(dem: np.ndarray, x: int, y: int, dx_m: float, dy_m: float) -> tuple[float, float, float, float]:
	h, w = dem.shape
	if x <= 0 or x >= w - 1 or y <= 0 or y >= h - 1:
		return math.nan, math.nan, math.nan, math.nan
	win = dem[y - 1:y + 2, x - 1:x + 2].astype(np.float64)
	if not np.all(np.isfinite(win)):
		return math.nan, math.nan, math.nan, math.nan

	# Horn法相当の3x3勾配
	dzdx = ((win[0, 2] + 2.0 * win[1, 2] + win[2, 2]) - (win[0, 0] + 2.0 * win[1, 0] + win[2, 0])) / (8.0 * dx_m)
	dzdy = ((win[2, 0] + 2.0 * win[2, 1] + win[2, 2]) - (win[0, 0] + 2.0 * win[0, 1] + win[0, 2])) / (8.0 * dy_m)
	slope = math.degrees(math.atan(math.sqrt(dzdx * dzdx + dzdy * dzdy)))
	aspect = math.degrees(math.atan2(-dzdx, dzdy))	# 斜面の下り方向（dzdyは南向き正）
	if aspect < 0.0:
		aspect += 360.0
	northness = math.cos(math.radians(aspect))
	eastness = math.sin(math.radians(aspect))
	return slope, aspect, northness, eastness


def approx_pixel_size_m(transform, lat_deg: float) -> tuple[float, float]:
	lat = math.radians(lat_deg if finite(lat_deg) else 36.5)
	dx = abs(transform.a) * 111_320.0 * math.cos(lat)
	dy = abs(transform.e) * 110_540.0
	return dx, dy


def load_dem(path: str) -> tuple[np.ndarray, object, float | None]:
	with rasterio.open(path) as ds:
		arr = ds.read(1).astype(np.float32)
		nodata = ds.nodata
		if nodata is not None:
			arr[arr == nodata] = np.nan
		arr[~np.isfinite(arr)] = np.nan
		return arr, ds.transform, nodata


def make_feature_fields(prefix: str) -> list[str]:
	return [
		f"{prefix}_n",
		f"{prefix}_mean_alt",
		f"{prefix}_min_alt",
		f"{prefix}_max_alt",
		f"{prefix}_std_alt",
		f"{prefix}_range_alt",
		f"{prefix}_p10_alt",
		f"{prefix}_p50_alt",
		f"{prefix}_p90_alt",
		f"{prefix}_tpi_mean",
		f"{prefix}_tpi_p50",
		f"{prefix}_valley_depth_p90",
		f"{prefix}_ridge_height_p10",
		f"{prefix}_ring_mean_alt",
		f"{prefix}_ring_p90_alt",
		f"{prefix}_center_minus_ring_mean",
		f"{prefix}_ring_p90_minus_center",
	]


def make_fieldnames(radii_px: list[int], radii_m: list[float]) -> list[str]:
	fields = BASE_COLS[:]
	for r in radii_px:
		fields += make_feature_fields(f"r{r}px")
	for r in radii_m:
		fields += make_feature_fields(f"r{int(round(r))}m")
	return fields


def extract_features(dem: np.ndarray, transform, st: Station, radii_px: list[int], radii_m: list[float]) -> dict[str, str]:
	h, w = dem.shape
	center = dem[st.y, st.x] if 0 <= st.x < w and 0 <= st.y < h else math.nan
	lat = parse_float(st.lat)
	dx_m, dy_m = approx_pixel_size_m(transform, lat)
	slope, aspect, northness, eastness = local_slope_aspect(dem, st.x, st.y, dx_m, dy_m)

	row: dict[str, str] = {
		"target_id": st.target_id,
		"target_name": st.target_name,
		"target_x": str(st.x),
		"target_y": str(st.y),
		"target_lat": st.lat,
		"target_lon": st.lon,
		"station_alt": fmt(st.station_alt, 3),
		"station_mesh_alt": fmt(st.mesh_alt, 3),
		"dem_alt": fmt(center, 3),
		"dem_station_alt_diff": fmt(center - st.station_alt if finite(center) and finite(st.station_alt) else math.nan, 3),
		"dem_mesh_alt_diff": fmt(center - st.mesh_alt if finite(center) and finite(st.mesh_alt) else math.nan, 3),
		"slope_deg_3x3": fmt(slope, 6),
		"aspect_deg_3x3": fmt(aspect, 6),
		"northness_3x3": fmt(northness, 6),
		"eastness_3x3": fmt(eastness, 6),
	}
	for r in radii_px:
		for k, v in terrain_window_features(dem, st.x, st.y, r, center).items():
			row[k] = fmt(v, 6)
	for r in radii_m:
		for k, v in terrain_metric_features(dem, st.x, st.y, r, center, dx_m, dy_m).items():
			row[k] = fmt(v, 6)
	return row


def write_tsv(path: str, rows: list[dict[str, str]], fieldnames: list[str]) -> None:
	with open(path, "w", encoding="utf-8", newline="") as f:
		w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
		w.writeheader()
		w.writerows(rows)


def main() -> None:
	ap = argparse.ArgumentParser(description="観測点メッシュ周辺のDEM地形特徴量を抽出する")
	ap.add_argument("--dem", required=True, help="DEM GeoTIFF")
	ap.add_argument("--station", nargs="+", required=True, help="target_x/target_yを持つTSV。ワイルドカード指定可")
	ap.add_argument("--out", required=True, help="出力TSV")
	ap.add_argument("--radii-px", default="5,10,20,40", help="集計半径[pixel]。カンマまたは/区切り")
	ap.add_argument("--radii-m", default="", help="集計半径[m]。カンマまたは/区切り。緯度による東西距離差を吸収")
	ap.add_argument("--include-neighbors", action="store_true", help="ST_NBR_DUMP TSVのnbr_lat/nbr_lonから近傍点も追加")
	ap.add_argument("--xy-from-lonlat", action="store_true", help="target_x/target_yではなく緯度経度からDEM上の座標を計算")
	args = ap.parse_args()

	radii_px = parse_radii_px(args.radii_px) if args.radii_px else []
	radii_m = parse_radii_m(args.radii_m) if args.radii_m else []
	if not radii_px and not radii_m:
		raise SystemExit("--radii-px または --radii-m を指定してください")
	dem, transform, _ = load_dem(args.dem)
	points: dict[str, Station] = {}
	xy_from_lonlat = args.xy_from_lonlat or args.include_neighbors
	for p in expand_paths(args.station):
		read_station_points_one(p, points, transform, dem.shape, xy_from_lonlat)
	if args.include_neighbors:
		append_neighbor_points(args.station, points, transform, dem.shape)
	stations = list(points.values())
	if not stations:
		raise SystemExit("station TSVから対象点を取得できませんでした")

	rows = [extract_features(dem, transform, st, radii_px, radii_m) for st in stations]
	write_tsv(args.out, rows, make_fieldnames(radii_px, radii_m))
	print(f"出力完了: {args.out} ({len(rows)} stations)")


if __name__ == "__main__":
	main()
