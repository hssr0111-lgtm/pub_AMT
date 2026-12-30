# -*- coding: utf-8 -*-
#+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#	ファイル名	:	make_hok_area_cfg_passes.py
#	目的		:	北海道全市区町村をAREA_DEF_MAX単位に分割したCFGを生成する
#	作成		:	2026/05/12
#+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

import argparse
import math
import os
import re
import struct
from pathlib import Path


def read_cpg(path):
	cpg_path = path.with_suffix(".cpg")
	if not cpg_path.exists():
		return "cp932"
	text = cpg_path.read_text(encoding="ascii", errors="ignore").strip()
	if not text:
		return "cp932"
	if text.upper() in ("UTF-8", "UTF8", "65001"):
		return "utf-8"
	if text.upper() in ("CP932", "SHIFT_JIS", "SJIS", "932"):
		return "cp932"
	return text


def dbf_read_header(dbf_path):
	with open(dbf_path, "rb") as f:
		header = f.read(32)
		if len(header) != 32:
			raise ValueError("DBF header is too short")
		num_records = struct.unpack("<I", header[4:8])[0]
		header_len = struct.unpack("<H", header[8:10])[0]
		record_len = struct.unpack("<H", header[10:12])[0]
		fields = []
		pos = 32
		while pos < header_len - 1:
			desc = f.read(32)
			pos += 32
			if not desc or desc[0] == 0x0D:
				break
			name = desc[:11].split(b"\x00", 1)[0].decode("ascii", errors="ignore")
			ftype = chr(desc[11])
			length = desc[16]
			decimals = desc[17]
			fields.append((name, ftype, length, decimals))
	return num_records, header_len, record_len, fields


def dbf_field_offset(fields, field_name):
	offset = 1
	for name, _ftype, length, _decimals in fields:
		if name == field_name:
			return offset, length
		offset += length
	raise ValueError(f"DBF field not found: {field_name}")


def decode_dbf_text(raw, encoding):
	return raw.rstrip(b" \x00").decode(encoding, errors="replace").strip()


NORTHERN_TERRITORY_JIS = set(str(v) for v in range(1695, 1701))
NORTHERN_TERRITORY_JIS = set(f"0{x}" for x in NORTHERN_TERRITORY_JIS)


def read_hokkaido_municipalities(shp_path, include_northern_territories=False, add_sapporo_aggregate=False):
	shp_path = Path(shp_path)
	dbf_path = shp_path.with_suffix(".dbf")
	encoding = read_cpg(shp_path)
	num_records, header_len, record_len, fields = dbf_read_header(dbf_path)
	field_map = {}
	for name in ("N03_001", "N03_003", "N03_004", "N03_005", "N03_007"):
		field_map[name] = dbf_field_offset(fields, name)

	areas = {}
	with open(dbf_path, "rb") as f:
		f.seek(header_len)
		for _i in range(num_records):
			record = f.read(record_len)
			if len(record) != record_len or record[:1] == b"*":
				continue

			values = {}
			for name, (offset, length) in field_map.items():
				values[name] = decode_dbf_text(record[offset:offset + length], encoding)

			pref = values["N03_001"]
			jis = values["N03_007"]
			if pref != "北海道" or not jis.startswith("01"):
				continue
			if not include_northern_territories and jis in NORTHERN_TERRITORY_JIS:
				continue

			city = values["N03_003"]
			town = values["N03_004"]
			ward = values["N03_005"]
			if not town or not jis:
				continue

			if jis.startswith("011") and town == "札幌市" and ward:
				name = f"{town}{ward}"
			else:
				name = town

			if jis not in areas:
				areas[jis] = name

	items = [(jis, areas[jis]) for jis in sorted(areas)]
	if add_sapporo_aggregate:
		insert_at = 0
		while insert_at < len(items) and items[insert_at][0].startswith("011"):
			insert_at += 1
		items.insert(insert_at, ("01101-01110", "札幌市"))
	return items


def build_area_block(items, shp_path):
	lines = [
		"[AREA]",
		f"NUM          = {len(items)}",
	]
	for i, (jis, name) in enumerate(items, 1):
		lines.append(f"AREA_{i:<7}= {name},shp:{shp_path},N03_007,{jis}")
	return "\n".join(lines) + "\n"


def replace_file_key_st(text, file_key):
	pattern = re.compile(r"^(\s*FILE_KEY_ST\s*=\s*)(\S+)(.*)$", re.MULTILINE)
	if not pattern.search(text):
		raise ValueError("FILE_KEY_ST line was not found")
	return pattern.sub(lambda m: f"{m.group(1)}{file_key}{m.group(3)}", text, count=1)


def replace_area_section(text, area_block):
	pattern = re.compile(r"(?ms)^\[AREA\]\s*.*?(?=^\[[^\]]+\]\s*|\Z)")
	if not pattern.search(text):
		raise ValueError("[AREA] section was not found")
	return pattern.sub(lambda _m: area_block, text, count=1)


def write_manifest(path, passes):
	with open(path, "w", encoding="utf-8", newline="\n") as f:
		f.write("pass\tcfg\tfile_key_st\tarea_no\tarea\tjis\n")
		for p in passes:
			for i, (jis, name) in enumerate(p["items"], 1):
				f.write(f"{p['pass_no']}\t{p['cfg']}\t{p['file_key']}\t{i}\t{name}\t{jis}\n")


def parse_args():
	parser = argparse.ArgumentParser(
		description="N03 SHPから北海道全市区町村を読み、FILE_KEY_ST行と[AREA]だけを差し替えた複数CFGを生成する"
	)
	parser.add_argument("--base-cfg", required=True, help="ベースCFG")
	parser.add_argument("--out-dir", required=True, help="出力ディレクトリ")
	parser.add_argument("--source-shp", default=r"C:\AMT\GIS\N03-20250101.shp", help="行政区域SHP")
	parser.add_argument("--file-key-prefix", default="HOK250_ALLMUNI", help="FILE_KEY_STの接頭辞")
	parser.add_argument("--cfg-prefix", default="hok_allmuni", help="出力CFGファイル名の接頭辞")
	parser.add_argument("--pass-size", type=int, default=32, help="1CFGあたりAREA数")
	parser.add_argument("--newline", choices=("keep", "crlf", "lf"), default="keep", help="出力改行コード")
	parser.add_argument("--include-northern-territories", action="store_true", help="01695-01700の北方領土6村を含める")
	parser.add_argument("--add-sapporo-aggregate", action="store_true", help="札幌市全体(01101-01110)を区別AREAに加えて出力する")
	return parser.parse_args()


def main():
	args = parse_args()
	if args.pass_size <= 0:
		raise ValueError("--pass-size must be positive")

	base_path = Path(args.base_cfg)
	out_dir = Path(args.out_dir)
	source_shp = Path(args.source_shp)
	out_dir.mkdir(parents=True, exist_ok=True)

	base_bytes = base_path.read_bytes()
	base_text = base_bytes.decode("utf-8-sig")
	if args.newline == "keep":
		newline = "\r\n" if b"\r\n" in base_bytes else "\n"
	elif args.newline == "crlf":
		newline = "\r\n"
	else:
		newline = "\n"

	areas = read_hokkaido_municipalities(
		source_shp,
		include_northern_territories=args.include_northern_territories,
		add_sapporo_aggregate=args.add_sapporo_aggregate,
	)
	pass_count = math.ceil(len(areas) / args.pass_size)
	passes = []
	for pass_idx in range(pass_count):
		items = areas[pass_idx * args.pass_size:(pass_idx + 1) * args.pass_size]
		pass_no = pass_idx + 1
		file_key = f"{args.file_key_prefix}_P{pass_no:02d}"
		cfg_name = f"{args.cfg_prefix}_p{pass_no:02d}.cfg"
		cfg_path = out_dir / cfg_name

		text = replace_file_key_st(base_text, file_key)
		text = replace_area_section(text, build_area_block(items, str(source_shp)))
		text = text.replace("\r\n", "\n").replace("\r", "\n")
		if newline != "\n":
			text = text.replace("\n", newline)
		cfg_path.write_text(text, encoding="utf-8", newline="")

		passes.append({
			"pass_no": pass_no,
			"cfg": cfg_name,
			"file_key": file_key,
			"items": items,
		})

	write_manifest(out_dir / f"{args.cfg_prefix}_manifest.tsv", passes)

	print(f"areas={len(areas)}")
	print(f"passes={pass_count}")
	print(f"out_dir={out_dir}")
	for p in passes:
		first = p["items"][0][1] if p["items"] else ""
		last = p["items"][-1][1] if p["items"] else ""
		print(f"P{p['pass_no']:02d}: {p['cfg']} {len(p['items'])} areas {first} - {last}")


if __name__ == "__main__":
	main()
