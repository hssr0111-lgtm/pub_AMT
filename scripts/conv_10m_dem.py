import os
import glob
import zipfile
import numpy as np
import tifffile
import re
import subprocess
import sys

# --- 設定（引数で変えられる: python conv_10m_dem.py <zipのフォルダ> <出力フォルダ>） ---
src_dir = sys.argv[1] if len(sys.argv) > 1 else r"U:\DEM10B\SRC"
cnv_dir = sys.argv[2] if len(sys.argv) > 2 else r"U:\DEM10B\CNV"
os.makedirs(cnv_dir, exist_ok=True)

# JGD2011 (EPSG:6668) の定義を直接記述 (proj.dbが見つからない場合用)
JGD2011_WKT = 'GEOGCS["JGD2011",DATUM["Japanese_Geodetic_Datum_2011",SPHEROID["GRS 1980",6378137,298.257222101,AUTHORITY["EPSG","7019"]],AUTHORITY["EPSG","6655"]],PRIMEM["Greenwich",0,AUTHORITY["EPSG","8901"]],UNIT["degree",0.0174532925199433,AUTHORITY["EPSG","9122"]],AUTHORITY["EPSG","6668"]]'

for mesh1 in range(3036, 6848 + 1):
    mesh1_str = str(mesh1)
    zip_files = glob.glob(os.path.join(src_dir, f"FG-GML-{mesh1_str}*-DEM10B-*.zip"))
    if not zip_files: continue

    print(f"--- 処理中: {mesh1_str} (ZIP: {len(zip_files)}) ---")
    full_data = np.full((6000, 9000), -9999.0, dtype=np.float32)
    valid_file_count = 0

    for z_file in zip_files:
        with zipfile.ZipFile(z_file, 'r') as z:
            for member in z.namelist():
                if not member.endswith('.xml'): continue
                with z.open(member) as f:
                    content = f.read().decode('utf-8', errors='ignore')

                    m = re.search(r'<mesh>(\d{4})(\d)(\d)</mesh>', content)
                    if not m: m = re.search(fr'GML-{mesh1_str}-?(\d)(\d)', member)
                    if not m: continue
                    m2_y, m2_x = int(m.group(2)), int(m.group(3))

                    start_tag = content.find('tupleList')
                    if start_tag == -1: continue
                    data_start = content.find('>', start_tag) + 1
                    data_end = content.find('</', data_start)
                    data_str = content[data_start:data_end].strip()

                    raw_items = re.split(r'[\s,]+', data_str)
                    vals = []
                    for item in raw_items:
                        if not item or item == 'その他':
                            continue
                        try:
                            # 「その他,291.60」や「データなし」に対応
                            v_str = item.split(',')[-1]
                            v = float(v_str)
                            vals.append(v if v > -900.0 else -9999.0)
                        except ValueError:
                            # 「データなし」などの文字列を数値の -9999.0 に変換
                            vals.append(-9999.0)

                    if not vals: continue
                    arr_flat = np.full(843750, -9999.0, dtype=np.float32)
                    arr_flat[:len(vals)] = vals[:843750]
                    arr = arr_flat.reshape((750, 1125))

                    if np.any(arr > -900.0):
                        full_data[(7-m2_y)*750:(8-m2_y)*750, m2_x*1125:(m2_x+1)*1125] = arr
                        valid_file_count += 1

    if valid_file_count > 0:
        out_tiff = os.path.join(cnv_dir, f"{mesh1_str}.tiff")
        temp_tiff = os.path.join(cnv_dir, f"temp_{mesh1_str}.tif")
        tifffile.imwrite(temp_tiff, full_data)

        lat, lon = int(mesh1_str[:2])/1.5, int(mesh1_str[2:])+100.0
        west, north, east, south = lon, lat + 2/3, lon + 1.0, lat

        # GDAL変換 (EPSG番号ではなくWKTを直接渡す)
        result = subprocess.run([
            "gdal_translate", "-of", "GTiff",
            "-a_srs", JGD2011_WKT,
            "-a_nodata", "-9999",
            "-a_ullr", str(west), str(north), str(east), str(south),
            "-co", "COMPRESS=LZW", "-stats",
            temp_tiff, out_tiff
        ], capture_output=True, text=True)

        if result.returncode == 0:
            os.remove(temp_tiff)
            # 中間ファイルの統計キャッシュ(*.aux.xml)を掃除
            for aux in glob.glob(temp_tiff + "*"):
                try: os.remove(aux)
                except: pass
            print(f"  【成功】{mesh1_str}.tiff (タイル: {valid_file_count})")
        else:
            print(f"  【エラー】{mesh1_str}: {result.stderr}")
