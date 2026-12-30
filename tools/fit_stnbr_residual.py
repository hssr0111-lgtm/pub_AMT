#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#	装置		:	AMeDAS気温空間分布解析
#	ファイル名	:	fit_stnbr_residual.py
#	目的		:	近傍・地形特徴量からLOOCV残差補正式候補を評価する
#	作成		:	2026/05/04
#++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
"""
analyze_stnbr.py が作成した *_station.tsv を読み込み、
LOOCV残差(loocv_diff = loocv_temp - obs_temp)を地形差分特徴量で回帰する。

主な出力:
  <out>_summary.txt : 補正前後のRMSE/MAE、係数、単変量ランキング
  <out>_pred.tsv    : 各行の補正前残差、予測残差、補正後残差
  <out>_by_*.tsv    : --by 指定時のグループ別係数・改善量

既定では target_id 単位の Leave-One-Station-Out で評価する。
同じ観測点の21/22/23時が学習と評価に同時に入ることを避けるため。

例:
  python tools\\fit_stnbr_residual.py ^
    --station C:\\AMT\\Result\\20260504\\stnbr_20230112_terrain_nbr_jpn_station.tsv ^
    --out C:\\AMT\\Result\\20260504\\stnbr_20230112_resid_fit

特徴量を明示する例:
  python tools\\fit_stnbr_residual.py ^
    --station C:\\AMT\\Result\\20260504\\stnbr_20230112_terrain_nbr_jpn_station.tsv ^
    --features diff_terrain_r40px_ridge_height_p10,diff_terrain_r20px_ridge_height_p10 ^
    --out C:\\AMT\\Result\\20260504\\stnbr_20230112_resid_fit

海岸距離で係数推定対象を絞る例:
  python tools\\fit_stnbr_residual.py ^
    --station C:\\AMT\\Result\\20260504\\hok_stnbr12_terrain_nbr_jpn_station.tsv ^
    --features diff_terrain_r40px_ridge_height_p10 ^
    --min-target-coast-m 20000 ^
    --out C:\\AMT\\Result\\20260504\\hok_stnbr12_resid_fit_r40_inland20k

依存:
  pip install numpy
"""

from __future__ import annotations

import argparse
import csv
import math
from dataclasses import dataclass

import numpy as np


DEFAULT_FEATURES = [
	"diff_terrain_r40px_ridge_height_p10",
	"diff_terrain_r20px_ridge_height_p10",
	"diff_terrain_r10px_ridge_height_p10",
	"diff_terrain_r5px_ridge_height_p10",
	"diff_terrain_r3px_ridge_height_p10",
	"diff_terrain_r3px_tpi_p50",
	"diff_terrain_r5px_tpi_p50",
	"diff_terrain_slope_deg_3x3",
	"loo_wmean_altW",
	"loo_wmean_dist_m",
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


def fmt(v: float, nd: int = 6) -> str:
	if not finite(v):
		return ""
	return f"{v:.{nd}f}"


def read_tsv(path: str) -> list[dict[str, str]]:
	for enc in ("utf-8-sig", "utf-8", "cp932"):
		try:
			with open(path, "r", encoding=enc, newline="") as f:
				return list(csv.DictReader(f, delimiter="\t"))
		except UnicodeDecodeError:
			continue
	raise UnicodeDecodeError("utf-8", b"", 0, 1, f"cannot decode {path}")


def metrics(y: np.ndarray) -> dict[str, float]:
	y = y[np.isfinite(y)]
	if y.size == 0:
		return {"n": 0.0, "mean": math.nan, "mae": math.nan, "rmse": math.nan, "p50": math.nan, "p90_abs": math.nan}
	return {
		"n": float(y.size),
		"mean": float(np.mean(y)),
		"mae": float(np.mean(np.abs(y))),
		"rmse": float(np.sqrt(np.mean(y * y))),
		"p50": float(np.percentile(y, 50)),
		"p90_abs": float(np.percentile(np.abs(y), 90)),
	}


def pearson(x: np.ndarray, y: np.ndarray) -> float:
	mask = np.isfinite(x) & np.isfinite(y)
	if np.count_nonzero(mask) < 3:
		return math.nan
	xv = x[mask]
	yv = y[mask]
	vx = xv - np.mean(xv)
	vy = yv - np.mean(yv)
	den = float(np.sqrt(np.sum(vx * vx) * np.sum(vy * vy)))
	if den <= 0.0:
		return math.nan
	return float(np.sum(vx * vy) / den)


def build_matrix(rows: list[dict[str, str]], features: list[str]) -> tuple[np.ndarray, np.ndarray, list[str], list[str], list[dict[str, str]]]:
	used = []
	for r in rows:
		y = parse_float(r.get("loocv_diff"))
		if not finite(y):
			continue
		ok = True
		for f in features:
			if not finite(parse_float(r.get(f))):
				ok = False
				break
		if ok:
			used.append(r)

	if not used:
		raise ValueError("有効な学習行がありません")

	x = np.array([[parse_float(r.get(f)) for f in features] for r in used], dtype=np.float64)
	y = np.array([parse_float(r.get("loocv_diff")) for r in used], dtype=np.float64)
	groups = [r.get("target_id", "") for r in used]
	return x, y, groups, features, used


def filter_rows(
	rows: list[dict[str, str]],
	min_target_coast_m: float | None,
	min_nbr_coast_m: float | None,
	min_nbr_terrain_weight: float | None,
) -> list[dict[str, str]]:
	out = []
	for r in rows:
		if min_target_coast_m is not None:
			v = parse_float(r.get("target_coast_m"))
			if not finite(v) or v < min_target_coast_m:
				continue
		if min_nbr_coast_m is not None:
			v = parse_float(r.get("loo_wmean_nbr_coast_m"))
			if not finite(v) or v < min_nbr_coast_m:
				continue
		if min_nbr_terrain_weight is not None:
			v = parse_float(r.get("nbr_terrain_used_weight"))
			if not finite(v) or v < min_nbr_terrain_weight:
				continue
		out.append(r)
	return out


@dataclass
class Standardizer:
	mean: np.ndarray
	scale: np.ndarray

	def transform(self, x: np.ndarray) -> np.ndarray:
		return (x - self.mean) / self.scale


def fit_standardizer(x: np.ndarray) -> Standardizer:
	m = np.mean(x, axis=0)
	s = np.std(x, axis=0, ddof=0)
	s[s <= 0.0] = 1.0
	return Standardizer(m, s)


def fit_ridge(x: np.ndarray, y: np.ndarray, alpha: float) -> tuple[np.ndarray, Standardizer]:
	std = fit_standardizer(x)
	xs = std.transform(x)
	xa = np.column_stack([np.ones(xs.shape[0]), xs])
	pen = np.eye(xa.shape[1], dtype=np.float64) * alpha
	pen[0, 0] = 0.0
	beta = np.linalg.pinv(xa.T @ xa + pen) @ xa.T @ y
	return beta, std


def predict(beta: np.ndarray, std: Standardizer, x: np.ndarray) -> np.ndarray:
	xs = std.transform(x)
	xa = np.column_stack([np.ones(xs.shape[0]), xs])
	return xa @ beta


def loso_predict(x: np.ndarray, y: np.ndarray, groups: list[str], alpha: float) -> np.ndarray:
	out = np.full(y.shape, np.nan, dtype=np.float64)
	uniq = sorted(set(groups))
	for g in uniq:
		test = np.array([v == g for v in groups], dtype=bool)
		train = ~test
		if np.count_nonzero(train) < x.shape[1] + 2:
			continue
		beta, std = fit_ridge(x[train], y[train], alpha)
		out[test] = predict(beta, std, x[test])
	return out


def kfold_group_predict(x: np.ndarray, y: np.ndarray, groups: list[str], alpha: float, k: int) -> np.ndarray:
	out = np.full(y.shape, np.nan, dtype=np.float64)
	uniq = sorted(set(groups))
	for fold in range(k):
		test_groups = {g for i, g in enumerate(uniq) if i % k == fold}
		test = np.array([g in test_groups for g in groups], dtype=bool)
		train = ~test
		if np.count_nonzero(test) == 0 or np.count_nonzero(train) < x.shape[1] + 2:
			continue
		beta, std = fit_ridge(x[train], y[train], alpha)
		out[test] = predict(beta, std, x[test])
	return out


def aggregate_station_mean(rows: list[dict[str, str]], features: list[str]) -> list[dict[str, str]]:
	groups: dict[str, list[dict[str, str]]] = {}
	for r in rows:
		groups.setdefault(r.get("target_id", ""), []).append(r)

	out = []
	for _, rs in sorted(groups.items()):
		b = rs[0].copy()
		for col in ["loocv_diff"] + features:
			vals = [parse_float(r.get(col)) for r in rs]
			vals = [v for v in vals if finite(v)]
			b[col] = fmt(float(np.mean(vals))) if vals else ""
		b["datetime"] = "station_mean"
		out.append(b)
	return out


def write_predictions(path: str, rows: list[dict[str, str]], y: np.ndarray, yhat_cv: np.ndarray, yhat_fit: np.ndarray) -> None:
	fieldnames = [
		"datetime", "target_id", "target_name", "obs_temp", "loocv_temp",
		"loocv_diff", "pred_resid_cv", "corrected_resid_cv",
		"pred_resid_fit", "corrected_resid_fit",
	]
	with open(path, "w", encoding="utf-8", newline="") as f:
		w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
		w.writeheader()
		for r, yy, pcv, pfit in zip(rows, y, yhat_cv, yhat_fit):
			out = {k: r.get(k, "") for k in fieldnames}
			out["loocv_diff"] = fmt(yy)
			out["pred_resid_cv"] = fmt(pcv)
			out["corrected_resid_cv"] = fmt(yy - pcv if finite(float(pcv)) else math.nan)
			out["pred_resid_fit"] = fmt(pfit)
			out["corrected_resid_fit"] = fmt(yy - pfit if finite(float(pfit)) else math.nan)
			w.writerow(out)


def write_summary(
	path: str,
	x: np.ndarray,
	y: np.ndarray,
	yhat_cv: np.ndarray,
	yhat_fit: np.ndarray,
	beta: np.ndarray,
	std: Standardizer,
	features: list[str],
	mode: str,
	alpha: float,
	filter_desc: str = "",
) -> None:
	cv_mask = np.isfinite(yhat_cv)
	corr_rows = []
	for i, f in enumerate(features):
		corr_rows.append((abs(pearson(x[:, i], y)), pearson(x[:, i], y), f))
	corr_rows.sort(reverse=True)

	lines = []
	lines.append("ST_NBR residual model summary")
	lines.append("")
	lines.append(f"mode\t{mode}")
	lines.append(f"alpha\t{alpha}")
	if filter_desc:
		lines.append(f"filter\t{filter_desc}")
	lines.append(f"rows\t{len(y)}")
	lines.append(f"cv_valid_rows\t{int(np.count_nonzero(cv_mask))}")
	lines.append("")

	raw = metrics(y)
	cv = metrics(y[cv_mask] - yhat_cv[cv_mask])
	fit = metrics(y - yhat_fit)
	lines.append("metrics:")
	for name, m in [("raw", raw), ("corrected_cv", cv), ("corrected_fit", fit)]:
		lines.append(
			f"  {name}\tn={int(m['n'])}\tmean={fmt(m['mean'], 4)}\tmae={fmt(m['mae'], 4)}\trmse={fmt(m['rmse'], 4)}\tp50={fmt(m['p50'], 4)}\tp90_abs={fmt(m['p90_abs'], 4)}"
		)

	if raw["rmse"] and finite(raw["rmse"]):
		lines.append("")
		lines.append(f"cv_rmse_improve\t{fmt(raw['rmse'] - cv['rmse'], 4)}")
		lines.append(f"cv_rmse_improve_ratio\t{fmt((raw['rmse'] - cv['rmse']) / raw['rmse'], 4)}")

	lines.append("")
	lines.append("coefficients_standardized:")
	lines.append(f"  intercept\t{fmt(float(beta[0]), 8)}")
	for f, b in zip(features, beta[1:]):
		lines.append(f"  {f}\t{fmt(float(b), 8)}")

	lines.append("")
	lines.append("coefficients_original_scale:")
	lines.append("  # residual = intercept + sum(coef * feature)")
	coef_orig = beta[1:] / std.scale
	intercept_orig = beta[0] - float(np.sum(beta[1:] * std.mean / std.scale))
	lines.append(f"  intercept\t{fmt(float(intercept_orig), 10)}")
	for f, b in zip(features, coef_orig):
		lines.append(f"  {f}\t{fmt(float(b), 10)}")

	lines.append("")
	lines.append("single_feature_correlation:")
	for _, c, f in corr_rows:
		lines.append(f"  {f}\tpearson={fmt(c, 6)}")

	with open(path, "w", encoding="utf-8", newline="\n") as f:
		f.write("\n".join(lines) + "\n")


def group_key(row: dict[str, str], mode: str) -> str:
	dt = row.get("datetime", "")
	month = dt[4:6] if len(dt) >= 6 else ""
	hour = dt[8:10] if len(dt) >= 10 else ""
	if mode == "datetime":
		return dt
	if mode == "hour":
		return hour
	if mode == "month":
		return dt[:6]
	if mode == "month_of_year":
		return month
	if mode == "month_hour":
		return f"{month}_{hour}"
	if mode == "year":
		return dt[:4]
	if mode == "season":
		return season_key(month)
	if mode == "season_hour":
		return f"{season_key(month)}_{hour}"
	return "all"


def season_key(month: str) -> str:
	if month in ("12", "01", "02"):
		return "winter"
	if month in ("03", "04", "05"):
		return "spring"
	if month in ("06", "07", "08"):
		return "summer"
	if month in ("09", "10", "11"):
		return "autumn"
	return "unknown"


def write_group_summary(
	path: str,
	rows: list[dict[str, str]],
	features: list[str],
	by: str,
	alpha: float,
	cv: str,
) -> None:
	if by == "none":
		return

	groups: dict[str, list[dict[str, str]]] = {}
	for r in rows:
		groups.setdefault(group_key(r, by), []).append(r)

	fieldnames = [
		"group", "rows", "stations", "raw_mean", "raw_mae", "raw_rmse",
		"cv_mean", "cv_mae", "cv_rmse", "cv_rmse_improve", "cv_rmse_improve_ratio",
		"fit_rmse", "intercept",
	]
	fieldnames += [f"coef_{f}" for f in features]
	fieldnames += [f"corr_{f}" for f in features]

	with open(path, "w", encoding="utf-8", newline="") as f:
		w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
		w.writeheader()
		for key in sorted(groups):
			try:
				x, y, gids, _, used_rows = build_matrix(groups[key], features)
			except ValueError:
				continue
			if len(y) < max(4, len(features) + 2):
				continue
			beta, std = fit_ridge(x, y, alpha)
			yhat_fit = predict(beta, std, x)
			if cv == "loso":
				yhat_cv = loso_predict(x, y, gids, alpha)
			elif cv == "group5":
				yhat_cv = kfold_group_predict(x, y, gids, alpha, 5)
			else:
				yhat_cv = yhat_fit.copy()

			cv_mask = np.isfinite(yhat_cv)
			raw = metrics(y)
			cv_m = metrics(y[cv_mask] - yhat_cv[cv_mask])
			fit_m = metrics(y - yhat_fit)
			coef_orig = beta[1:] / std.scale
			intercept_orig = beta[0] - float(np.sum(beta[1:] * std.mean / std.scale))

			out = {
				"group": key,
				"rows": str(len(y)),
				"stations": str(len(set(r.get("target_id", "") for r in used_rows))),
				"raw_mean": fmt(raw["mean"], 6),
				"raw_mae": fmt(raw["mae"], 6),
				"raw_rmse": fmt(raw["rmse"], 6),
				"cv_mean": fmt(cv_m["mean"], 6),
				"cv_mae": fmt(cv_m["mae"], 6),
				"cv_rmse": fmt(cv_m["rmse"], 6),
				"cv_rmse_improve": fmt(raw["rmse"] - cv_m["rmse"], 6),
				"cv_rmse_improve_ratio": fmt((raw["rmse"] - cv_m["rmse"]) / raw["rmse"] if raw["rmse"] > 0.0 else math.nan, 6),
				"fit_rmse": fmt(fit_m["rmse"], 6),
				"intercept": fmt(float(intercept_orig), 10),
			}
			for ftr, coef in zip(features, coef_orig):
				out[f"coef_{ftr}"] = fmt(float(coef), 10)
			for i, ftr in enumerate(features):
				out[f"corr_{ftr}"] = fmt(pearson(x[:, i], y), 6)
			w.writerow(out)


def parse_features(text: str | None) -> list[str]:
	if not text:
		return DEFAULT_FEATURES[:]
	return [p.strip() for p in text.replace("/", ",").split(",") if p.strip()]


def main() -> None:
	ap = argparse.ArgumentParser(description="ST_NBRのLOOCV残差を地形差分特徴量で回帰評価する")
	ap.add_argument("--station", required=True, help="analyze_stnbr.py の *_station.tsv")
	ap.add_argument("--out", required=True, help="出力プレフィックス")
	ap.add_argument("--features", default=None, help="説明変数列。カンマまたは/区切り")
	ap.add_argument("--alpha", type=float, default=0.0, help="Ridge正則化係数。0でOLS")
	ap.add_argument("--cv", default="loso", choices=["loso", "group5", "fit"], help="評価方法")
	ap.add_argument("--aggregate", default="rows", choices=["rows", "station_mean"], help="rows=時刻行単位、station_mean=地点平均")
	ap.add_argument(
		"--by",
		default="none",
		choices=["none", "datetime", "hour", "month", "month_of_year", "month_hour", "season", "season_hour", "year"],
		help="グループ別係数TSVを追加出力",
	)
	ap.add_argument("--min-coast-m", type=float, default=None, help="対象点・近傍加重平均の両方に適用する最小海岸距離[m]")
	ap.add_argument("--min-target-coast-m", type=float, default=None, help="対象点の最小海岸距離[m]")
	ap.add_argument("--min-nbr-coast-m", type=float, default=None, help="近傍点加重平均の最小海岸距離[m]")
	ap.add_argument("--min-nbr-terrain-weight", type=float, default=None, help="近傍点地形の有効加重合計の最小値")
	args = ap.parse_args()

	features = parse_features(args.features)
	rows = read_tsv(args.station)
	if args.aggregate == "station_mean":
		rows = aggregate_station_mean(rows, features)
	min_target_coast_m = args.min_target_coast_m
	min_nbr_coast_m = args.min_nbr_coast_m
	if args.min_coast_m is not None:
		if min_target_coast_m is None:
			min_target_coast_m = args.min_coast_m
		if min_nbr_coast_m is None:
			min_nbr_coast_m = args.min_coast_m
	rows = filter_rows(rows, min_target_coast_m, min_nbr_coast_m, args.min_nbr_terrain_weight)

	missing = [f for f in features if rows and f not in rows[0]]
	if missing:
		raise SystemExit("存在しない特徴量列: " + ", ".join(missing))

	x, y, groups, features, used_rows = build_matrix(rows, features)
	beta, std = fit_ridge(x, y, args.alpha)
	yhat_fit = predict(beta, std, x)
	if args.cv == "loso":
		yhat_cv = loso_predict(x, y, groups, args.alpha)
	elif args.cv == "group5":
		yhat_cv = kfold_group_predict(x, y, groups, args.alpha, 5)
	else:
		yhat_cv = yhat_fit.copy()

	write_predictions(args.out + "_pred.tsv", used_rows, y, yhat_cv, yhat_fit)
	filter_parts = []
	if min_target_coast_m is not None:
		filter_parts.append(f"target_coast_m>={min_target_coast_m:g}")
	if min_nbr_coast_m is not None:
		filter_parts.append(f"loo_wmean_nbr_coast_m>={min_nbr_coast_m:g}")
	if args.min_nbr_terrain_weight is not None:
		filter_parts.append(f"nbr_terrain_used_weight>={args.min_nbr_terrain_weight:g}")
	filter_desc = ",".join(filter_parts)
	write_summary(args.out + "_summary.txt", x, y, yhat_cv, yhat_fit, beta, std, features, args.cv + "/" + args.aggregate, args.alpha, filter_desc)
	write_group_summary(args.out + f"_by_{args.by}.tsv", rows, features, args.by, args.alpha, args.cv)
	print(f"出力完了: {args.out}_pred.tsv")
	print(f"出力完了: {args.out}_summary.txt")
	if args.by != "none":
		print(f"出力完了: {args.out}_by_{args.by}.tsv")


if __name__ == "__main__":
	main()
