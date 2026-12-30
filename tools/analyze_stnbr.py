#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#	装置		:	AMeDAS気温空間分布解析
#	ファイル名	:	analyze_stnbr.py
#	目的		:	ST_NBR_DUMP TSVを地点単位・近傍ペア単位に集計する
#	作成		:	2026/05/04
#++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
"""
ST_NBR_DUMPで出力した *_stnbr_YYYYMMDD_HH.tsv を集計する。

主な出力:
  <out>_station.tsv   : 1行 = 日時×対象観測点。LOOCV残差と近傍構造特徴量
  <out>_pair.tsv      : 1行 = 対象観測点×近傍観測点。時刻平均の寄与量
  <out>_summary.txt   : 残差統計、特徴量との相関、時刻間相関

例:
  python tools\\analyze_stnbr.py ^
    --stnbr C:\\AMT\\Result\\20260504\\GNT250_stnbr_20230112_21.tsv ^
            C:\\AMT\\Result\\20260504\\GNT250_stnbr_20230112_22.tsv ^
            C:\\AMT\\Result\\20260504\\GNT250_stnbr_20230112_23.tsv ^
    --out C:\\AMT\\Result\\20260504\\stnbr_20230112

月次の stdat_stat.py 出力と結合する場合:
  python tools\\analyze_stnbr.py ^
    --stnbr C:\\AMT\\Result\\20260504\\GNT250_stnbr_20230112_*.tsv ^
    --stdat C:\\AMT\\Result\\20260504\\GNT050D1_2023-2023_1_stdat.tsv ^
    --out C:\\AMT\\Result\\20260504\\stnbr_20230112

DEM地形特徴量と結合する場合（対象点側 + 近傍点側の加重平均差分）:
  python tools\\analyze_stnbr.py ^
    --stnbr C:\\AMT\\Result\\20260504\\GNT250_stnbr_20230112_*.tsv ^
    --terrain C:\\AMT\\Result\\20260504\\gnt50_terrain_opt.tsv ^
    --out C:\\AMT\\Result\\20260504\\stnbr_20230112_terrain
"""

from __future__ import annotations

import argparse
import csv
import glob
import math
import os
from collections import defaultdict
from dataclasses import dataclass
from typing import Iterable


STATION_FEATURES = [
	"loocv_diff",
	"abs_loocv_diff",
	"interp_diff",
	"target_alt",
	"target_mesh_alt",
	"target_alt_diff",
	"target_coast_m",
	"self_weight_all",
	"self_rank",
	"neighbor_count",
	"loo_effective_n",
	"loo_weight_max",
	"loo_wmean_dist_m",
	"loo_wrms_dist_m",
	"loo_wmean_nbr_alt",
	"loo_wmean_nbr_mesh_alt",
	"loo_wmean_alt_diff_m",
	"loo_wmean_altW",
	"loo_wmean_nbr_obs_temp",
	"loo_wmean_nbr_adj_temp",
	"loo_wmean_nbr_coast_m",
	"loo_min_dist_m",
	"loo_max_weight_dist_m",
]


def parse_float(text: str | None) -> float:
	if text is None or text == "":
		return math.nan
	try:
		return float(text.replace(",", ""))
	except ValueError:
		return math.nan


def finite(v: float) -> bool:
	return math.isfinite(v)


def mean(vals: Iterable[float]) -> float:
	xs = [v for v in vals if finite(v)]
	if not xs:
		return math.nan
	return sum(xs) / len(xs)


def rmse(vals: Iterable[float]) -> float:
	xs = [v for v in vals if finite(v)]
	if not xs:
		return math.nan
	return math.sqrt(sum(v * v for v in xs) / len(xs))


def percentile(vals: Iterable[float], p: float) -> float:
	xs = sorted(v for v in vals if finite(v))
	if not xs:
		return math.nan
	pos = (len(xs) - 1) * p
	lo = int(math.floor(pos))
	hi = int(math.ceil(pos))
	if lo == hi:
		return xs[lo]
	return xs[lo] * (hi - pos) + xs[hi] * (pos - lo)


def pearson(xs: Iterable[float], ys: Iterable[float]) -> float:
	pairs = [(x, y) for x, y in zip(xs, ys) if finite(x) and finite(y)]
	if len(pairs) < 3:
		return math.nan
	xv = [p[0] for p in pairs]
	yv = [p[1] for p in pairs]
	mx = sum(xv) / len(xv)
	my = sum(yv) / len(yv)
	vx = sum((x - mx) ** 2 for x in xv)
	vy = sum((y - my) ** 2 for y in yv)
	if vx <= 0.0 or vy <= 0.0:
		return math.nan
	return sum((x - mx) * (y - my) for x, y in pairs) / math.sqrt(vx * vy)


def ranks(vals: list[float]) -> list[float]:
	order = sorted((v, i) for i, v in enumerate(vals) if finite(v))
	out = [math.nan] * len(vals)
	i = 0
	while i < len(order):
		j = i + 1
		while j < len(order) and order[j][0] == order[i][0]:
			j += 1
		r = (i + j - 1) / 2.0 + 1.0
		for _, idx in order[i:j]:
			out[idx] = r
		i = j
	return out


def spearman(xs: Iterable[float], ys: Iterable[float]) -> float:
	pairs = [(x, y) for x, y in zip(xs, ys) if finite(x) and finite(y)]
	if len(pairs) < 3:
		return math.nan
	return pearson(ranks([p[0] for p in pairs]), ranks([p[1] for p in pairs]))


def fmt(v: float, nd: int = 6) -> str:
	if not finite(v):
		return ""
	return f"{v:.{nd}f}"


def expand_paths(patterns: list[str]) -> list[str]:
	paths: list[str] = []
	for pat in patterns:
		matches = glob.glob(pat)
		if matches:
			paths.extend(matches)
		else:
			paths.append(pat)
	return sorted(dict.fromkeys(paths))


def read_tsv(path: str) -> list[dict[str, str]]:
	for enc in ("utf-8-sig", "utf-8", "cp932"):
		try:
			with open(path, "r", encoding=enc, newline="") as f:
				return list(csv.DictReader(f, delimiter="\t"))
		except UnicodeDecodeError:
			continue
	raise UnicodeDecodeError("utf-8", b"", 0, 1, f"cannot decode {path}")


def weighted(rows: list[dict[str, str]], col: str, weight_col: str = "weight_norm_loocv") -> float:
	num = 0.0
	den = 0.0
	for r in rows:
		w = parse_float(r.get(weight_col))
		v = parse_float(r.get(col))
		if finite(w) and finite(v):
			num += w * v
			den += w
	return num / den if den > 0.0 else math.nan


def weighted_rms(rows: list[dict[str, str]], col: str, weight_col: str = "weight_norm_loocv") -> float:
	num = 0.0
	den = 0.0
	for r in rows:
		w = parse_float(r.get(weight_col))
		v = parse_float(r.get(col))
		if finite(w) and finite(v):
			num += w * v * v
			den += w
	return math.sqrt(num / den) if den > 0.0 else math.nan


def build_stdat_header(row1: list[str], row2: list[str]) -> list[str]:
	fixed = 11
	header = row2[:fixed]
	group = ""
	for i in range(fixed, len(row2)):
		if i < len(row1) and row1[i].strip():
			group = row1[i].strip().strip("<>")
		name = row2[i].strip()
		header.append(f"{group}_{name}" if group else name)
	return header


def read_stdat(path: str) -> dict[tuple[str, str], dict[str, str]]:
	for enc in ("utf-8-sig", "utf-8", "cp932"):
		try:
			with open(path, "r", encoding=enc, newline="") as f:
				rows = list(csv.reader(f, delimiter="\t"))
			break
		except UnicodeDecodeError:
			continue
	else:
		raise UnicodeDecodeError("utf-8", b"", 0, 1, f"cannot decode {path}")

	if len(rows) < 3:
		return {}

	header = build_stdat_header(rows[0], rows[1])
	out: dict[tuple[str, str], dict[str, str]] = {}
	for row in rows[2:]:
		if not row:
			continue
		rec = {header[i]: row[i] if i < len(row) else "" for i in range(len(header))}
		out[(rec.get("ID", ""), rec.get("年月", ""))] = rec
	return out


@dataclass
class StationAgg:
	row: dict[str, str]
	rows: list[dict[str, str]]


def aggregate_station(group: StationAgg) -> dict[str, str]:
	b = group.row
	rows = group.rows
	loo_rows = [r for r in rows if r.get("used_loocv") == "1"]

	self_weight = math.nan
	self_rank = parse_float(b.get("self_rank"))
	for r in rows:
		if r.get("is_self") == "1":
			self_weight = parse_float(r.get("weight_norm_all"))
			break

	weights = [parse_float(r.get("weight_norm_loocv")) for r in loo_rows]
	weights = [w for w in weights if finite(w)]
	eff_n = 1.0 / sum(w * w for w in weights) if weights else math.nan
	max_w = max(weights) if weights else math.nan

	max_w_row = None
	for r in loo_rows:
		if max_w_row is None or parse_float(r.get("weight_norm_loocv")) > parse_float(max_w_row.get("weight_norm_loocv")):
			max_w_row = r

	obs = parse_float(b.get("obs_temp"))
	interp = parse_float(b.get("interp_temp"))
	loocv = parse_float(b.get("loocv_temp"))
	target_alt = parse_float(b.get("target_alt"))
	target_mesh_alt = parse_float(b.get("target_mesh_alt"))

	out = {
		"datetime": b.get("datetime", ""),
		"target_id": b.get("target_id", ""),
		"target_name": b.get("target_name", ""),
		"target_lat": b.get("target_lat", ""),
		"target_lon": b.get("target_lon", ""),
		"target_x": b.get("target_x", ""),
		"target_y": b.get("target_y", ""),
		"land_idx": b.get("land_idx", ""),
		"obs_temp": fmt(obs),
		"interp_temp": fmt(interp),
		"loocv_temp": fmt(loocv),
		"loocv_diff": fmt(loocv - obs if finite(loocv) and finite(obs) else math.nan),
		"abs_loocv_diff": fmt(abs(loocv - obs) if finite(loocv) and finite(obs) else math.nan),
		"interp_diff": fmt(interp - obs if finite(interp) and finite(obs) else math.nan),
		"target_alt": fmt(target_alt),
		"target_mesh_alt": fmt(target_mesh_alt),
		"target_alt_diff": fmt(target_mesh_alt - target_alt if finite(target_mesh_alt) and finite(target_alt) else math.nan),
		"target_coast_m": fmt(parse_float(b.get("target_coast_m"))),
		"self_weight_all": fmt(self_weight),
		"self_rank": fmt(self_rank),
		"neighbor_count": b.get("nbr_count", ""),
		"loo_used_count": str(len(loo_rows)),
		"loo_effective_n": fmt(eff_n),
		"loo_weight_max": fmt(max_w),
		"loo_wmean_dist_m": fmt(weighted(loo_rows, "dist_m")),
		"loo_wrms_dist_m": fmt(weighted_rms(loo_rows, "dist_m")),
		"loo_wmean_nbr_alt": fmt(weighted(loo_rows, "nbr_alt")),
		"loo_wmean_nbr_mesh_alt": fmt(weighted(loo_rows, "nbr_mesh_alt")),
		"loo_wmean_alt_diff_m": fmt(weighted(loo_rows, "alt_diff_m")),
		"loo_wmean_altW": fmt(weighted(loo_rows, "altW")),
		"loo_wmean_nbr_obs_temp": fmt(weighted(loo_rows, "nbr_obs_temp")),
		"loo_wmean_nbr_adj_temp": fmt(weighted(loo_rows, "nbr_adj_temp")),
		"loo_wmean_nbr_coast_m": fmt(weighted(loo_rows, "nbr_coast_m")),
		"loo_min_dist_m": fmt(min((parse_float(r.get("dist_m")) for r in loo_rows), default=math.nan)),
		"loo_max_weight_dist_m": fmt(parse_float(max_w_row.get("dist_m")) if max_w_row else math.nan),
	}
	return out


def aggregate_pair(rows: list[dict[str, str]]) -> list[dict[str, str]]:
	groups: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
	for r in rows:
		groups[(r.get("target_id", ""), r.get("nbr_id", ""))].append(r)

	out = []
	for (target_id, nbr_id), rs in sorted(groups.items()):
		b = rs[0]
		used = [r for r in rs if r.get("used_loocv") == "1"]
		out.append({
			"target_id": target_id,
			"target_name": b.get("target_name", ""),
			"nbr_id": nbr_id,
			"nbr_name": b.get("nbr_name", ""),
			"n_time": str(len(rs)),
			"n_used_loocv": str(len(used)),
			"mean_rank": fmt(mean(parse_float(r.get("rank")) for r in rs)),
			"mean_dist_m": fmt(mean(parse_float(r.get("dist_m")) for r in rs)),
			"mean_alt_diff_m": fmt(mean(parse_float(r.get("alt_diff_m")) for r in rs)),
			"mean_altW": fmt(mean(parse_float(r.get("altW")) for r in rs)),
			"mean_weight_norm_loocv": fmt(mean(parse_float(r.get("weight_norm_loocv")) for r in used)),
			"mean_contrib_loocv": fmt(mean(parse_float(r.get("contrib_loocv")) for r in used)),
			"mean_nbr_obs_temp": fmt(mean(parse_float(r.get("nbr_obs_temp")) for r in used)),
		})
	return out


def write_tsv(path: str, rows: list[dict[str, str]], fieldnames: list[str]) -> None:
	with open(path, "w", encoding="utf-8", newline="") as f:
		w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
		w.writeheader()
		w.writerows(rows)


def read_simple_tsv(path: str) -> list[dict[str, str]]:
	for enc in ("utf-8-sig", "utf-8", "cp932"):
		try:
			with open(path, "r", encoding=enc, newline="") as f:
				return list(csv.DictReader(f, delimiter="\t"))
		except UnicodeDecodeError:
			continue
	raise UnicodeDecodeError("utf-8", b"", 0, 1, f"cannot decode {path}")


def append_stdat(station_rows: list[dict[str, str]], stdat_path: str | None) -> list[str]:
	if not stdat_path:
		return []
	stdat = read_stdat(stdat_path)
	add_cols = [
		"stdat_年月",
		"stdat_全体_obs_count",
		"stdat_全体_obs_mean",
		"stdat_全体_diff_mean",
		"stdat_全体_diff_std",
		"stdat_全体_loocv_mean",
		"stdat_全体_loocv_std",
		"stdat_22-23時_obs_count",
		"stdat_22-23時_loocv_mean",
		"stdat_22-23時_loocv_std",
	]
	for r in station_rows:
		ym = r["datetime"][:6]
		rec = stdat.get((r["target_id"], ym))
		r["stdat_年月"] = ym
		if not rec:
			for c in add_cols[1:]:
				r[c] = ""
			continue
		mapping = {
			"stdat_全体_obs_count": "全体_obs_count",
			"stdat_全体_obs_mean": "全体_obs_mean",
			"stdat_全体_diff_mean": "全体_diff_mean",
			"stdat_全体_diff_std": "全体_diff_std",
			"stdat_全体_loocv_mean": "全体_loocv_mean",
			"stdat_全体_loocv_std": "全体_loocv_std",
			"stdat_22-23時_obs_count": "22-23時_obs_count",
			"stdat_22-23時_loocv_mean": "22-23時_loocv_mean",
			"stdat_22-23時_loocv_std": "22-23時_loocv_std",
		}
		for dst, src in mapping.items():
			r[dst] = rec.get(src, "")
	return add_cols


def append_terrain(station_rows: list[dict[str, str]], all_rows: list[dict[str, str]], terrain_path: str | None) -> list[str]:
	if not terrain_path:
		return []

	terrain_rows = read_simple_tsv(terrain_path)
	if not terrain_rows:
		return []

	skip_cols = {"target_id", "target_name", "target_x", "target_y", "target_lat", "target_lon"}
	terrain_cols = [c for c in terrain_rows[0].keys() if c not in skip_cols]
	add_cols = [f"terrain_{c}" for c in terrain_cols]
	add_cols += ["nbr_terrain_used_count", "nbr_terrain_used_weight"]
	add_cols += [f"nbr_terrain_wmean_{c}" for c in terrain_cols]
	add_cols += [f"diff_terrain_{c}" for c in terrain_cols]
	terrain_by_id = {r.get("target_id", ""): r for r in terrain_rows}
	nbr_groups: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
	for r in all_rows:
		nbr_groups[(r.get("datetime", ""), r.get("target_id", ""))].append(r)

	for r in station_rows:
		tr = terrain_by_id.get(r["target_id"])
		for src in terrain_cols:
			r[f"terrain_{src}"] = tr.get(src, "") if tr else ""

		nbr_rows = [nr for nr in nbr_groups.get((r["datetime"], r["target_id"]), []) if nr.get("used_loocv") == "1"]
		used_count = 0
		used_weight = 0.0
		for nr in nbr_rows:
			if nr.get("nbr_id") in terrain_by_id:
				w = parse_float(nr.get("weight_norm_loocv"))
				if finite(w):
					used_count += 1
					used_weight += w
		r["nbr_terrain_used_count"] = str(used_count)
		r["nbr_terrain_used_weight"] = fmt(used_weight)

		for src in terrain_cols:
			num = 0.0
			den = 0.0
			for nr in nbr_rows:
				ntr = terrain_by_id.get(nr.get("nbr_id", ""))
				if not ntr:
					continue
				w = parse_float(nr.get("weight_norm_loocv"))
				v = parse_float(ntr.get(src))
				if finite(w) and finite(v):
					num += w * v
					den += w
			nbr_v = num / den if den > 0.0 else math.nan
			target_v = parse_float(r.get(f"terrain_{src}"))
			r[f"nbr_terrain_wmean_{src}"] = fmt(nbr_v)
			r[f"diff_terrain_{src}"] = fmt(target_v - nbr_v if finite(target_v) and finite(nbr_v) else math.nan)
	return add_cols


def make_summary(path: str, station_rows: list[dict[str, str]], input_files: list[str], extra_corr_cols: list[str] | None = None) -> None:
	diffs = [parse_float(r.get("loocv_diff")) for r in station_rows]
	extra_corr_cols = extra_corr_cols or []
	lines = []
	lines.append("ST_NBR_DUMP aggregate summary")
	lines.append("")
	lines.append("input_files:")
	for p in input_files:
		lines.append(f"  {p}")
	lines.append("")
	lines.append(f"station_rows\t{len(station_rows)}")
	lines.append(f"valid_loocv_diff\t{sum(1 for v in diffs if finite(v))}")
	lines.append(f"loocv_diff_mean\t{fmt(mean(diffs), 4)}")
	lines.append(f"loocv_diff_mae\t{fmt(mean(abs(v) for v in diffs if finite(v)), 4)}")
	lines.append(f"loocv_diff_rmse\t{fmt(rmse(diffs), 4)}")
	lines.append(f"loocv_diff_p10\t{fmt(percentile(diffs, 0.10), 4)}")
	lines.append(f"loocv_diff_p50\t{fmt(percentile(diffs, 0.50), 4)}")
	lines.append(f"loocv_diff_p90\t{fmt(percentile(diffs, 0.90), 4)}")
	lines.append("")
	lines.append("correlation_with_loocv_diff:")
	for feat in STATION_FEATURES[2:] + extra_corr_cols:
		xs = [parse_float(r.get(feat)) for r in station_rows]
		lines.append(f"  {feat}\tpearson={fmt(pearson(xs, diffs), 4)}\tspearman={fmt(spearman(xs, diffs), 4)}")

	by_time: dict[str, dict[str, float]] = defaultdict(dict)
	for r in station_rows:
		by_time[r["datetime"]][r["target_id"]] = parse_float(r.get("loocv_diff"))
	times = sorted(by_time)
	if len(times) >= 2:
		lines.append("")
		lines.append("time_cross_correlation:")
		for i in range(len(times)):
			for j in range(i + 1, len(times)):
				ids = sorted(set(by_time[times[i]]) & set(by_time[times[j]]))
				xs = [by_time[times[i]][sid] for sid in ids]
				ys = [by_time[times[j]][sid] for sid in ids]
				lines.append(f"  {times[i]}-{times[j]}\tn={len(ids)}\tpearson={fmt(pearson(xs, ys), 4)}\tspearman={fmt(spearman(xs, ys), 4)}")

	lines.append("")
	lines.append("top_positive_loocv_diff:")
	for r in sorted(station_rows, key=lambda x: parse_float(x.get("loocv_diff")), reverse=True)[:10]:
		lines.append(f"  {r['datetime']}\t{r['target_id']}\t{r['target_name']}\t{r['loocv_diff']}\talt={r['target_alt']}\tdist={r['loo_wmean_dist_m']}\taltW={r['loo_wmean_altW']}")
	lines.append("")
	lines.append("top_negative_loocv_diff:")
	for r in sorted(station_rows, key=lambda x: parse_float(x.get("loocv_diff")))[:10]:
		lines.append(f"  {r['datetime']}\t{r['target_id']}\t{r['target_name']}\t{r['loocv_diff']}\talt={r['target_alt']}\tdist={r['loo_wmean_dist_m']}\taltW={r['loo_wmean_altW']}")

	with open(path, "w", encoding="utf-8", newline="\n") as f:
		f.write("\n".join(lines) + "\n")


def main() -> None:
	ap = argparse.ArgumentParser(description="ST_NBR_DUMP TSVを地点・近傍ペア単位に集計する")
	ap.add_argument("--stnbr", nargs="+", required=True, help="*_stnbr_YYYYMMDD_HH.tsv。ワイルドカード指定可")
	ap.add_argument("--stdat", default=None, help="stdat_stat.py が作成した月次TSV。指定時は代表列を結合")
	ap.add_argument("--terrain", default=None, help="extract_dem_terrain.py が作成した地形特徴TSV。指定時は target_id で結合")
	ap.add_argument("--out", required=True, help="出力プレフィックス")
	args = ap.parse_args()

	input_files = expand_paths(args.stnbr)
	if not input_files:
		raise SystemExit("--stnbr に該当するファイルがありません")

	all_rows: list[dict[str, str]] = []
	station_groups: dict[tuple[str, str], StationAgg] = {}
	for path in input_files:
		rows = read_tsv(path)
		all_rows.extend(rows)
		for r in rows:
			key = (r.get("datetime", ""), r.get("target_id", ""))
			if key not in station_groups:
				station_groups[key] = StationAgg(row=r, rows=[])
			station_groups[key].rows.append(r)

	station_rows = [aggregate_station(g) for _, g in sorted(station_groups.items())]
	extra_cols = append_stdat(station_rows, args.stdat)
	terrain_cols = append_terrain(station_rows, all_rows, args.terrain)
	pair_rows = aggregate_pair(all_rows)

	station_fields = [
		"datetime", "target_id", "target_name", "target_lat", "target_lon", "target_x", "target_y", "land_idx",
		"obs_temp", "interp_temp", "loocv_temp",
	] + STATION_FEATURES + ["loo_used_count"] + extra_cols + terrain_cols
	pair_fields = [
		"target_id", "target_name", "nbr_id", "nbr_name", "n_time", "n_used_loocv",
		"mean_rank", "mean_dist_m", "mean_alt_diff_m", "mean_altW",
		"mean_weight_norm_loocv", "mean_contrib_loocv", "mean_nbr_obs_temp",
	]

	write_tsv(args.out + "_station.tsv", station_rows, station_fields)
	write_tsv(args.out + "_pair.tsv", pair_rows, pair_fields)
	make_summary(args.out + "_summary.txt", station_rows, input_files, terrain_cols)

	print(f"出力完了: {args.out}_station.tsv")
	print(f"出力完了: {args.out}_pair.tsv")
	print(f"出力完了: {args.out}_summary.txt")


if __name__ == "__main__":
	main()
