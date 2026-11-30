"""
步骤2：DEM 高程提取 + Diff 计算 + |Diff|<10m 筛选
=================================================
参考 extract_DEM_diff_v3.py，路径改为显式配置，便于复用。

输入 : INPUT_DIR 下所有 Barnes_PIXC_YYYYMM.gpkg（自动排除 *_10mDiff.gpkg）
DEM  : ArcticDEM_Barnes_correct.tif（EPSG:3413，2m）
输出 : OUTPUT_DIR / Barnes_PIXC_YYYYMM_10mDiff.gpkg（单图层 layer="pixc_points"）

处理 : 点云坐标 EPSG:4326 -> EPSG:3413，向量化数组索引采样 DEM 高程写入 "DEM" 字段；
       Diff = height - DEM（两者均为椭球高，不做高程基准转换）；
       仅保留 |Diff| < 10 的点。

说明 :
  1) DEM 一次性加载进共享内存（所有 worker 共享同一份物理内存），避免重复加载。
  2) 断点续跑：已存在且非空的 *_10mDiff.gpkg 会自动跳过。
"""
from __future__ import annotations

import gc
import sys
import time
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from multiprocessing import shared_memory
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio as rio
from geopandas import GeoDataFrame
from pyproj import Transformer
from pyogrio import read_dataframe as ogr_read

try:
    sys.stdout.reconfigure(line_buffering=True)
    sys.stderr.reconfigure(line_buffering=True)
except Exception:
    pass

# ============================================================
# 配置区（处理新数据时只需修改这里）
# ============================================================
INPUT_DIR = Path(r"G:\20260710Test\Barnes\Extract_output\PIXC3")
DEM_PATH = INPUT_DIR / "DEM筛选" / "ArcticDEM_Barnes_correct.tif"
OUTPUT_DIR = INPUT_DIR / "DEM筛选"

CHUNK_SIZE = 500_000            # 每块读取点数
MAX_WORKERS = 2                 # 并行月数（控制内存）
FILTERED_FLUSH_SIZE = 3_000_000 # 筛选版每累积这么多点 flush 一次
LAYER_NAME = "pixc_points"


def get_month_key(filepath: Path) -> str:
    return filepath.stem.replace("Barnes_PIXC_", "")


def pixel_coords(xs: np.ndarray, ys: np.ndarray, dem_info: dict):
    """EPSG:3413 坐标 -> 像素行列号（向量化）"""
    a, c = dem_info["a"], dem_info["c"]
    e, f = dem_info["e"], dem_info["f"]
    height, width = dem_info["height"], dem_info["width"]
    col = ((xs - c) / a).astype(int)
    row = ((ys - f) / e).astype(int)
    valid = (row >= 0) & (row < height) & (col >= 0) & (col < width)
    return row, col, valid


def worker_process_month(month_key: str, shm_name: str, dem_info: dict) -> dict:
    """在子进程中处理单个月份"""
    input_path = INPUT_DIR / f"Barnes_PIXC_{month_key}.gpkg"
    output_filtered = OUTPUT_DIR / f"Barnes_PIXC_{month_key}_10mDiff.gpkg"

    if not input_path.exists():
        return {"month": month_key, "status": "skip", "reason": "输入不存在"}
    if output_filtered.exists() and output_filtered.stat().st_size > 0:
        return {"month": month_key, "status": "skip", "reason": "已存在"}

    t0 = time.time()
    print(f"[{month_key}] 开始处理...", flush=True)

    transformer = Transformer.from_crs("EPSG:4326", "EPSG:3413", always_xy=True)
    nodata = dem_info["nodata"]
    height, width = dem_info["height"], dem_info["width"]

    dem_shm = shared_memory.SharedMemory(name=shm_name)
    dem = np.ndarray((height, width), dtype=np.float32, buffer=dem_shm.buf)

    total_points = 0
    filtered_points = 0
    offset = 0
    first_filt_write = True
    filtered_chunks = []
    filtered_chunk_size = 0

    try:
        while True:
            try:
                gdf = ogr_read(str(input_path), max_features=CHUNK_SIZE, skip_features=offset)
            except Exception:
                break
            if len(gdf) == 0:
                break

            chunk_n = len(gdf)
            total_points += chunk_n

            # 坐标转换 + DEM 采样（向量化）
            lons = gdf["longitude"].values.astype(float)
            lats = gdf["latitude"].values.astype(float)
            xs, ys = transformer.transform(lons, lats)
            row, col, valid = pixel_coords(xs, ys, dem_info)

            dem_vals = np.full(chunk_n, np.nan, dtype=np.float32)
            if valid.any():
                dem_vals[valid] = dem[row[valid], col[valid]]
            dem_vals[dem_vals == nodata] = np.nan

            # 添加字段
            gdf["DEM"] = dem_vals.astype("float32")
            gdf["Diff"] = (gdf["height"].values - dem_vals).astype("float32")

            # 筛选 |Diff| < 10
            mask = np.abs(gdf["Diff"].values) < 10
            if mask.any():
                filt = gdf[mask].copy()
                filtered_chunks.append(filt)
                filtered_chunk_size += len(filt)
                filtered_points += len(filt)

            # 增量写出筛选版
            if filtered_chunk_size >= FILTERED_FLUSH_SIZE:
                combined = GeoDataFrame(pd.concat(filtered_chunks, ignore_index=True), crs="EPSG:4326")
                mode = "w" if first_filt_write else "a"
                combined.to_file(output_filtered, driver="GPKG", mode=mode, layer=LAYER_NAME)
                first_filt_write = False
                filtered_chunks.clear()
                filtered_chunk_size = 0
                gc.collect()

            offset += chunk_n
            if offset % (CHUNK_SIZE * 4) == 0:
                elapsed = time.time() - t0
                print(f"[{month_key}] 进度: {offset:,} pts, 筛选 {filtered_points:,}, {elapsed:.0f}s", flush=True)

        # 刷新剩余筛选版
        if filtered_chunks:
            combined = GeoDataFrame(pd.concat(filtered_chunks, ignore_index=True), crs="EPSG:4326")
            mode = "w" if first_filt_write else "a"
            combined.to_file(output_filtered, driver="GPKG", mode=mode, layer=LAYER_NAME)
            filtered_chunks.clear()

        dem_shm.close()

        elapsed = time.time() - t0
        f_mb = output_filtered.stat().st_size / 1024**2 if output_filtered.exists() else 0
        print(f"[{month_key}] 完成: {total_points:,} pts, |Diff|<10: {filtered_points:,}, "
              f"输出 {f_mb:.0f}MB, 耗时 {elapsed:.0f}s", flush=True)
        return {"month": month_key, "status": "done", "total": total_points,
                "filtered": filtered_points, "elapsed": elapsed}

    except Exception as e:
        try:
            dem_shm.close()
        except Exception:
            pass
        traceback.print_exc()
        return {"month": month_key, "status": "error", "reason": str(e)}


def main():
    print("[INFO] 加载 DEM 到共享内存...", flush=True)
    t_load = time.time()

    with rio.open(DEM_PATH) as src:
        dem_data = src.read(1)
        dem_info = {
            "a": src.transform.a, "b": src.transform.b,
            "c": src.transform.c, "d": src.transform.d,
            "e": src.transform.e, "f": src.transform.f,
            "height": src.height, "width": src.width,
            "nodata": src.nodata,
        }
    print(f"[INFO] DEM 大小: {dem_data.nbytes / 1024**3:.2f} GB", flush=True)

    dem_shm = shared_memory.SharedMemory(create=True, size=dem_data.nbytes)
    dem_shared = np.ndarray(dem_data.shape, dtype=dem_data.dtype, buffer=dem_shm.buf)
    np.copyto(dem_shared, dem_data)
    del dem_data, dem_shared
    gc.collect()
    print(f"[INFO] DEM 加载完成，共享内存名: {dem_shm.name}, 耗时 {time.time()-t_load:.0f}s", flush=True)

    input_files = sorted(INPUT_DIR.glob("Barnes_PIXC_20*.gpkg"))
    input_files = [f for f in input_files if "_10mDiff" not in f.name]
    month_keys = [get_month_key(f) for f in input_files]
    print(f"[INFO] {len(month_keys)} 个月份: {month_keys[0]} ~ {month_keys[-1]}", flush=True)
    print(f"[INFO] MAX_WORKERS={MAX_WORKERS}, CHUNK={CHUNK_SIZE:,}, 输出: {OUTPUT_DIR}", flush=True)

    t_start = time.time()
    results = []

    try:
        with ProcessPoolExecutor(max_workers=MAX_WORKERS) as executor:
            futures = {
                executor.submit(worker_process_month, mk, dem_shm.name, dem_info): mk
                for mk in month_keys
            }
            for future in as_completed(futures):
                result = future.result()
                results.append(result)
                if result["status"] == "skip":
                    print(f"[汇总] {result['month']}: 跳过 ({result.get('reason','')})", flush=True)
                elif result["status"] == "done":
                    print(f"[汇总] {result['month']}: 完成 ({result['total']:,} pts, "
                          f"筛选 {result['filtered']:,} pts, {result['elapsed']:.0f}s)", flush=True)
                else:
                    print(f"[汇总] {result['month']}: 失败 - {result.get('reason','')}", flush=True)
    finally:
        dem_shm.close()
        dem_shm.unlink()

    total_elapsed = time.time() - t_start
    done = sum(1 for r in results if r["status"] in ("done", "skip"))
    errors = sum(1 for r in results if r["status"] == "error")
    print(f"\n[INFO] ========== 全部完成 ==========", flush=True)
    print(f"[INFO] 成功/跳过: {done}, 失败: {errors}, 耗时 {total_elapsed:.0f}s", flush=True)

    filtered_files = sorted(OUTPUT_DIR.glob("Barnes_PIXC_*_10mDiff.gpkg"))
    print(f"[INFO] 筛选版: {len(filtered_files)} 个", flush=True)


if __name__ == "__main__":
    main()
