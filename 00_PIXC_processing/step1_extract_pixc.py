"""
步骤1：SWOT PIXC NC 文件 → 月度点云 GPKG
=================================================
参考 extract_PIXC3_v1.py，将路径改为显式配置，便于复用。

输入 : NC_DIR 目录下所有 *.nc 文件（含子目录需在配置里直接指向）
输出 : OUT_DIR / Barnes_PIXC_YYYYMM.gpkg（单图层 layer="pixc_points"）

字段 : longitude, latitude, height, geoid, wse, classification, sig0,
       geolocation_qual, time(YYYYMMDDHH), geometry

筛选 : classification == 4 且 sig0 > 0
WSE  : height - geoid - solid_earth_tide - pole_tide - load_tide(fes→got 回退)

说明 :
  1) 处理新一期数据时，只需把 NC_DIR 改成新 NC 文件所在的目录（如 2026Q3 子目录）。
  2) 断点续跑：已存在 Barnes_PIXC_YYYYMM.gpkg 的月份会自动跳过。
"""
from __future__ import annotations

import gc
import re
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import geopandas as gpd
import netCDF4
import numpy as np
import pandas as pd
import shapely

# ============================================================
# 配置区（处理新数据时只需修改这里）
# ============================================================
NC_DIR = Path(r"G:\20260710Test\Barnes\SWOT_L2_HR_PIXC_D\2026Q3")  # 待提取 NC 所在目录
GLACIER_PATH = Path(r"G:\20260710Test\Barnes\VectorBoundary\Barnes_ice_cap.gpkg")
OUT_DIR = Path(r"G:\20260710Test\Barnes\Extract_output\PIXC3")      # 输出月度 GPKG
MAX_WORKERS = 2  # 并行月度数（控制内存）

# ============================================================
# 输出字段定义 — 8 个指定属性 + 新增 time 字段（YYYYMMDDHH）
# ============================================================
OUTPUT_COLUMNS = [
    "longitude",
    "latitude",
    "height",
    "geoid",
    "wse",
    "classification",
    "sig0",
    "geolocation_qual",
    "time",
    "geometry",
]

# 从文件名提取时间：_YYYYMMDDTHHMMSS_ -> YYYYMMDDHH
TIME_PATTERN = re.compile(r"_(\d{8})T(\d{6})_")


# ============================================================
# 工具函数
# ============================================================
def log(msg: str) -> None:
    print(f"[INFO] {msg}", flush=True)


def warn(msg: str) -> None:
    print(f"[WARN] {msg}", flush=True)


def safe_numeric(arr) -> np.ndarray:
    x = np.array(arr).reshape(-1)
    return x.astype(float, copy=False)


def get_point_values(pc, idx: np.ndarray, name: str, default=np.nan) -> np.ndarray:
    """安全读取变量，缺失时返回默认值。"""
    if name not in pc.variables:
        return np.full(idx.size, default, dtype=float)
    return safe_numeric(pc.variables[name][idx])


def extract_time_from_filename(name: str):
    """从 NC 文件名解析 YYYYMMDDHH（整数）。失败返回 None。"""
    m = TIME_PATTERN.search(name)
    if not m:
        return None
    date_str = m.group(1)  # YYYYMMDD
    hour = m.group(2)[:2]  # HH
    return int(date_str + hour)


# ============================================================
# WSE 计算
# ============================================================
def compute_wse(df: pd.DataFrame) -> pd.Series:
    """WSE = height - geoid - solid_earth_tide - pole_tide - load_tide"""
    load_tide = (
        df["load_tide_fes"]
        .where(np.isfinite(df["load_tide_fes"]), df["load_tide_got"])
        .fillna(0.0)
    )
    return (
        pd.to_numeric(df["height"], errors="coerce")
        - pd.to_numeric(df["geoid"], errors="coerce").fillna(0.0)
        - pd.to_numeric(df["solid_earth_tide"], errors="coerce").fillna(0.0)
        - pd.to_numeric(df["pole_tide"], errors="coerce").fillna(0.0)
        - pd.to_numeric(load_tide, errors="coerce").fillna(0.0)
    )


# ============================================================
# 单 NC 文件读取（冰川范围内）
# ============================================================
def read_pixc_points_in_glacier(
    nc_path: Path,
    glacier_geom_wgs84,
    time_value: int,
    chunk_size: int = 1000000,
) -> pd.DataFrame | None:
    """
    从单个 PIXC NetCDF 文件中提取冰川范围内的像素点。
    返回 DataFrame，仅包含必要字段（含潮汐字段用于 WSE 计算）。
    返回 None 表示无有效数据。
    """
    parts: list[pd.DataFrame] = []

    try:
        with netCDF4.Dataset(str(nc_path), "r") as ds:
            pc = ds.groups["pixel_cloud"] if "pixel_cloud" in ds.groups else ds
            point_count = int(pc.variables["longitude"].shape[0])
            minx, miny, maxx, maxy = glacier_geom_wgs84.bounds

            for start in range(0, point_count, chunk_size):
                end = min(start + chunk_size, point_count)
                slc = slice(start, end)
                lon = safe_numeric(pc.variables["longitude"][slc])
                lat = safe_numeric(pc.variables["latitude"][slc])

                # ---- 第一级：边界盒过滤 ----
                bbox_mask = (lon >= minx) & (lon <= maxx) & (lat >= miny) & (lat <= maxy)
                bbox_idx = np.where(bbox_mask)[0]
                if bbox_idx.size == 0:
                    continue

                lon2 = lon[bbox_idx]
                lat2 = lat[bbox_idx]

                # ---- 第二级：精确几何相交 ----
                inside_mask = shapely.intersects_xy(glacier_geom_wgs84, lon2, lat2)
                inside_idx = bbox_idx[np.where(inside_mask)[0]]
                if inside_idx.size == 0:
                    continue

                source_idx = inside_idx + start

                # ---- 构建简洁 DataFrame ----
                df_chunk = pd.DataFrame(
                    {
                        "longitude": lon[inside_idx],
                        "latitude": lat[inside_idx],
                        "height": get_point_values(pc, source_idx, "height"),
                        "geoid": get_point_values(pc, source_idx, "geoid", 0.0),
                        "classification": get_point_values(pc, source_idx, "classification"),
                        "sig0": get_point_values(pc, source_idx, "sig0"),
                        "geolocation_qual": get_point_values(pc, source_idx, "geolocation_qual"),
                        "time": time_value,
                        # 仅用于 WSE 计算，不入最终输出
                        "solid_earth_tide": get_point_values(pc, source_idx, "solid_earth_tide", 0.0),
                        "pole_tide": get_point_values(pc, source_idx, "pole_tide", 0.0),
                        "load_tide_fes": get_point_values(pc, source_idx, "load_tide_fes", np.nan),
                        "load_tide_got": get_point_values(pc, source_idx, "load_tide_got", np.nan),
                    }
                )
                parts.append(df_chunk)
    except Exception as exc:
        warn(f"  读取失败 {nc_path.name}: {exc}")
        return None

    if not parts:
        return None

    df = pd.concat(parts, ignore_index=True)

    # ========== 筛选：classification == 4 且 sig0 > 0 ==========
    df["classification"] = pd.to_numeric(df["classification"], errors="coerce")
    df["sig0"] = pd.to_numeric(df["sig0"], errors="coerce")
    df = df[(df["classification"] == 4) & (df["sig0"] > 0)].copy()
    if df.empty:
        return None

    # ========== 计算 WSE ==========
    df["wse"] = compute_wse(df)

    return df


# ============================================================
# 单月处理函数（供多进程调用）
# ============================================================
def process_month(args: tuple) -> tuple[str, str | None, int]:
    """处理一个月度的所有 NC 文件。返回 (yyyymm, output_path_or_None, total_points)。"""
    yyyymm, file_list_str, glacier_geom_wkb, out_dir = args

    glacier_geom = shapely.from_wkb(glacier_geom_wkb)
    file_paths = [Path(p) for p in file_list_str]
    out_dir = Path(out_dir)

    log(f"[{yyyymm}] 开始处理，共 {len(file_paths)} 个 NC 文件")

    all_dfs: list[pd.DataFrame] = []
    total_points = 0

    for idx, nc_path in enumerate(file_paths, start=1):
        time_value = extract_time_from_filename(nc_path.name)
        if time_value is None:
            warn(f"[{yyyymm}]  无法解析时间，跳过 {nc_path.name}")
            continue

        df = read_pixc_points_in_glacier(nc_path, glacier_geom, time_value)
        if df is not None and not df.empty:
            all_dfs.append(df)
            total_points += len(df)
            log(f"[{yyyymm}]   [{idx}/{len(file_paths)}] {nc_path.name} -> {len(df)} pts (累计 {total_points})")

    if not all_dfs:
        warn(f"[{yyyymm}] 未提取到任何有效点，跳过输出")
        return (yyyymm, None, 0)

    # ---- 合并当月所有 NC 数据为一个 DataFrame ----
    merged = pd.concat(all_dfs, ignore_index=True)
    del all_dfs
    gc.collect()

    # ---- 转为 GeoDataFrame（单图层） ----
    gdf = gpd.GeoDataFrame(
        merged,
        geometry=gpd.points_from_xy(merged["longitude"], merged["latitude"]),
        crs="EPSG:4326",
    )
    gdf = gdf[OUTPUT_COLUMNS].copy()

    del merged
    gc.collect()

    # ---- 写入单图层 GPKG ----
    gpkg_path = out_dir / f"Barnes_PIXC_{yyyymm}.gpkg"
    gdf.to_file(gpkg_path, layer="pixc_points", driver="GPKG")
    log(f"[{yyyymm}] 输出: {gpkg_path}  ({len(gdf)} 个点, 单图层)")

    del gdf
    gc.collect()

    return (yyyymm, str(gpkg_path), total_points)


# ============================================================
# 主函数
# ============================================================
def main() -> int:
    # ---- 检查冰川文件 ----
    if not GLACIER_PATH.exists():
        raise FileNotFoundError(f"冰川矢量文件不存在: {GLACIER_PATH}")
    log(f"读取冰川矢量: {GLACIER_PATH}")

    glacier_gdf = gpd.read_file(GLACIER_PATH)
    if glacier_gdf.empty:
        raise ValueError("冰川矢量文件为空")
    if glacier_gdf.crs is None:
        raise ValueError("冰川矢量缺少 CRS 定义")
    glacier_wgs84 = glacier_gdf.to_crs("EPSG:4326")
    glacier_geom = glacier_wgs84.geometry.union_all()
    log(f"冰川范围: {glacier_geom.bounds}")

    glacier_geom_wkb = glacier_geom.wkb

    # ---- 创建输出目录 ----
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    # ---- 扫描 NC 文件并按月度分组 ----
    if not NC_DIR.exists():
        raise FileNotFoundError(f"NC 数据目录不存在: {NC_DIR}")

    nc_files = sorted(NC_DIR.glob("*.nc"))
    if not nc_files:
        raise FileNotFoundError(f"NC 数据目录无文件: {NC_DIR}")

    month_groups: dict[str, list[Path]] = {}
    pattern = re.compile(r"_(\d{8})T")
    for f in nc_files:
        m = pattern.search(f.name)
        if m:
            yyyymm = m.group(1)[:6]
            month_groups.setdefault(yyyymm, []).append(f)

    if not month_groups:
        raise ValueError("未能从任何 NC 文件名中解析出日期")

    sorted_months = sorted(month_groups.keys())
    log(f"共发现 {len(nc_files)} 个 NC 文件，覆盖 {len(sorted_months)} 个月份 ({sorted_months[0]} ~ {sorted_months[-1]})")

    # ---- 检查已有输出（支持断点续跑） ----
    existing = set()
    for existing_gpkg in OUT_DIR.glob("Barnes_PIXC_*.gpkg"):
        m = re.search(r"Barnes_PIXC_(\d{6})\.gpkg", existing_gpkg.name)
        if m:
            existing.add(m.group(1))

    pending_months = [m for m in sorted_months if m not in existing]
    if existing:
        log(f"已有 {len(existing)} 个月份的输出文件，跳过")
    if not pending_months:
        log("所有月份已完成，无需处理")
        return 0

    log(f"待处理: {len(pending_months)} 个月份")
    for m in pending_months:
        log(f"  {m}: {len(month_groups[m])} 个 NC 文件")

    # ---- 准备任务列表 ----
    tasks = []
    for yyyymm in pending_months:
        file_list_str = [str(p) for p in month_groups[yyyymm]]
        tasks.append((yyyymm, file_list_str, glacier_geom_wkb, str(OUT_DIR)))

    # ---- 多进程并行处理 ----
    t0 = time.time()
    success_count = 0
    fail_count = 0
    total_pts = 0

    log(f"启动多进程处理，最大并行月度数: {MAX_WORKERS}")

    with ProcessPoolExecutor(max_workers=MAX_WORKERS) as executor:
        future_map = {executor.submit(process_month, t): t[0] for t in tasks}

        for future in as_completed(future_map):
            yyyymm = future_map[future]
            try:
                month, path, pts = future.result()
                if path:
                    success_count += 1
                    total_pts += pts
                    log(f"[汇总] {month}: 完成 ✓ ({pts} pts)")
                else:
                    fail_count += 1
                    log(f"[汇总] {month}: 无有效数据 ✗")
            except Exception as exc:
                fail_count += 1
                warn(f"[汇总] {yyyymm}: 处理异常 - {exc}")

    elapsed = time.time() - t0
    log(f"========== 全部完成 ==========")
    log(f"成功: {success_count} 个月份, 失败/空: {fail_count} 个月份")
    log(f"总计 {total_pts} 个点, 耗时 {elapsed:.1f}s ({elapsed/60:.1f}min)")
    log(f"输出目录: {OUT_DIR}")

    return 0


if __name__ == "__main__":
    try:
        import multiprocessing
        multiprocessing.freeze_support()
    except Exception:
        pass
    raise SystemExit(main())
