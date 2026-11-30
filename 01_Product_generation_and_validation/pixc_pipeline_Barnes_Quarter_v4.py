# -*- coding: utf-8 -*-
"""
Barnes冰川时序DEM生产 v4 — SWOT PIXC(带时间属性) → 滤波 → 导出最终点云 → DEM → ATL06 验证
=============================================================================================
在 v3 基础上针对“带时间属性的 PIXC3 点云”做以下调整：

  1. 输入为 PIXC3/10mDiff_Quarter 的季度点云（图层名 pixc_points，含 time 等属性）；
  2. 读取时保留全部原始属性列与原始几何，异常值剔除后导出每季度最终点云
     （同名 GPKG，图层仍为 pixc_points，EPSG:4326），供后续敏感性/穿透性分析；
  3. IDW 小空洞填补默认关闭（FILL_HOLES=False）；
  4. ATL06 验证默认不剔除 |diff| 阈值（ATL06_MAX_DIFF=None），保留全部有效匹配点，
     后续由用户自行选择剔除方案；
  5. DEM 构建、格网 MAD、QA 栅格与总体验证沿用 v3 逻辑。

滤波模式：
  "fast"   —— 快速空间密度滤波 + 向量化格网 MAD（默认，适合 5000 万~1 亿点）
  "dbscan" —— sklearn 3D DBSCAN + 向量化格网 MAD（保留经典语义，数据量小时可用）

输入：
  PIXC 季度点云: {PIXC_DIR}/Barnes_PIXC_{quarter}.gpkg
                 (单图层 pixc_points, EPSG:4326, Point)
  格网:          {GRID_DIR}/Barnes_grid_30m.gpkg
  ATL06:         {ATL06_GPKG}

输出：
  {OUTPUT_DIR}/PIXC_output/Barnes_PIXC_{quarter}.gpkg  —— 最终滤波点云（全部原始属性）
  {OUTPUT_DIR}/{quarter}_DEM_30m.tif                  —— 季度 DEM
  {OUTPUT_DIR}/{quarter}_UNC_30m.tif                  —— 格网内高程标准差
  {OUTPUT_DIR}/{quarter}_COUNT_30m.tif                —— 格网点数
  {OUTPUT_DIR}/{quarter}_MAD_30m.tif                  —— 格网高程 MAD
  {OUTPUT_DIR}/{quarter}_report.txt                   —— 逐季度报告
  {OUTPUT_DIR}/{quarter}_30m_ATL06_validation.csv     —— 逐季度验证点
  {OUTPUT_DIR}/Quarterly_summary.xlsx                 —— 逐季度汇总
  {OUTPUT_DIR}/Quarterly_ATL06_validation_all.csv     —— 全量验证点
  {OUTPUT_DIR}/Quarterly_ATL06_validation_scatter.pdf/png
=============================================================================================
"""

import os
import sys
import time
import re
import argparse
import sqlite3

import numpy as np
import pandas as pd
from pyproj import Transformer
import rasterio
from rasterio.transform import from_origin
from datetime import datetime
from scipy import ndimage
from scipy import stats

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


# ============================================================
# >>>>> 用户配置区 <<<<<
# ============================================================

# ---- PIXC 季度点云输入目录（带时间属性的 PIXC3，10mDiff 先验筛选后）----
PIXC_DIR = r"G:\20260710Test\Barnes\Extract_output\PIXC3\DEM筛选\10mDiff_Quarter"
PIXC_FILE_PATTERN = "Barnes_PIXC_{quarter}.gpkg"

# ---- 季度范围 ----
QUARTER_START = "2023Q3"
QUARTER_END = "2026Q2"

# ---- 格网文件目录 (EPSG:3413) ----
GRID_DIR = r"G:\20260710Test\Barnes\Extract_output\Grid"

# ---- 输出目录 ----
OUTPUT_DIR = r"G:\20260710Test\Barnes\Extract_output\PIXC3\DEM_output"
PIXC_OUTPUT_DIR = r"G:\20260710Test\Barnes\Extract_output\PIXC3\DEM_output\PIXC_output"

# ---- 目标投影 EPSG ----
TARGET_EPSG = 3413

# ---- 高程字段名 ----
WSE_FIELD = "height"

# ============================================================
# 滤波模式与参数
# ============================================================
FILTER_MODE = "fast"              # "fast" | "dbscan"

# fast 模式：空间密度滤波
DENSITY_CELL_M = 60
DENSITY_WIN = 3
MIN_SPATIAL_NEIGHBORS = 5

# dbscan 模式：3D DBSCAN 参数
SPATIAL_SCALE = 60
ELEV_SCALE = 10
EPS = 1.0
MIN_SAMPLES = 5

# 格网级 MAD 高程滤波
GRID_SIZE = 30
N_MAD = 4.0
MAD_FLOOR_M = 0.2
MIN_CELL_POINTS = 3

# 全局高程百分位粗筛（默认关闭）
PRE_FILTER_LOW = None
PRE_FILTER_HIGH = None

# DEM
DEM_RES = 30
DEM_AGG = "mean"

# 空洞填补：默认关闭
FILL_HOLES = False
FILL_MAX_CELLS = 3
FILL_MIN_NEIGHBORS = 2

# 填充格不确定性
UNC_FILL_FLOOR_M = 0.5
UNC_MEASURED_FALLBACK_M = 0.5

# 时间一致性筛选（可选，默认关闭）
TEMPORAL_SCREEN = False
TEMPORAL_MIN_QUARTERS = 3
TEMPORAL_MAX_DEV_M = 15.0

# QA 栅格
SAVE_QA_RASTERS = True

# ATL06 验证
DO_ATL06_VALIDATION = True
ATL06_GPKG = r"G:\20260710Test\Barnes\Extract_output\ATL06_Barnes.gpkg"
ATL06_HEIGHT_FIELD = "h_li"
# 默认不剔除 |diff| 阈值；如需剔除可设为 100 等正数
ATL06_MAX_DIFF = None
SAVE_PER_QUARTER_XLSX = False
DPI_VAL = 600


# ============================================================
# 工具函数
# ============================================================

def generate_quarter_list(start_q, end_q):
    quarters = []
    m_start = re.match(r"^(\d{4})Q([1-4])$", start_q)
    m_end = re.match(r"^(\d{4})Q([1-4])$", end_q)
    if not m_start or not m_end:
        raise ValueError(f"季度格式错误，应为 YYYYQX: {start_q}, {end_q}")
    y, q = int(m_start.group(1)), int(m_start.group(2))
    ey, eq = int(m_end.group(1)), int(m_end.group(2))
    while (y < ey) or (y == ey and q <= eq):
        quarters.append(f"{y}Q{q}")
        q += 1
        if q > 4:
            q = 1
            y += 1
    return quarters


def quarter_to_month_range(quarter_label):
    m = re.match(r"^(\d{4})Q([1-4])$", quarter_label)
    if not m:
        raise ValueError(f"季度标签格式错误: {quarter_label}")
    year = int(m.group(1))
    q = int(m.group(2))
    start_month = (q - 1) * 3 + 1
    end_month = q * 3
    return f"{year}{start_month:02d}", f"{year}{end_month:02d}"


def generate_month_list(start_yyyymm, end_yyyymm):
    months = []
    y, m = int(start_yyyymm[:4]), int(start_yyyymm[4:])
    ey, em = int(end_yyyymm[:4]), int(end_yyyymm[4:])
    while (y < ey) or (y == ey and m <= em):
        months.append(f"{y}{m:02d}")
        m += 1
        if m > 12:
            m = 1
            y += 1
    return months


def get_grid_meta(grid_path, res):
    """从 gpkg_contents 读取格网范围，推导行列数。"""
    table_name = os.path.splitext(os.path.basename(grid_path))[0]
    con = sqlite3.connect(grid_path)
    try:
        row = con.execute(
            "SELECT min_x, min_y, max_x, max_y, srs_id FROM gpkg_contents "
            "WHERE table_name=?", (table_name,)).fetchone()
    finally:
        con.close()
    if not row or any(v is None for v in row[:4]):
        import geopandas as gpd
        gdf_tmp = gpd.read_file(grid_path, rows=1)
        xmin, ymin, xmax, ymax = gdf_tmp.geometry.iloc[0].bounds
    else:
        xmin, ymin, xmax, ymax = row[0], row[1], row[2], row[3]

    ncols = int(round((xmax - xmin) / res))
    nrows = int(round((ymax - ymin) / res))
    if nrows <= 0 or ncols <= 0 or nrows * ncols > 200_000_000:
        raise ValueError(f"格网行列数异常: {nrows} x {ncols}")
    print(f"  格网元数据: {nrows} x {ncols}, 分辨率={res:.0f}m, "
          f"origin=({xmin:.0f},{ymax:.0f})")
    return {"nrows": nrows, "ncols": ncols, "res": res,
            "xmin": xmin, "ymin": ymin, "xmax": xmax, "ymax": ymax}


def get_single_layer(gpkg_path):
    """返回 GPKG 中唯一的图层名。"""
    import fiona
    layers = fiona.listlayers(gpkg_path)
    if len(layers) == 0:
        raise ValueError(f"GPKG 无图层: {gpkg_path}")
    if len(layers) > 1:
        raise ValueError(f"GPKG 含多个图层，请手动指定: {layers}")
    return layers[0]


def project_arrays(xs_wgs84, ys_wgs84, transformer):
    x, y = transformer.transform(xs_wgs84, ys_wgs84)
    return np.asarray(x, dtype=np.float32), np.asarray(y, dtype=np.float32)


def spatial_density_filter(x, y, xmin, ymax, cell_m, win, min_nbrs):
    if len(x) == 0:
        return np.zeros(0, dtype=bool)
    dcol = np.floor((x - xmin) / cell_m).astype(np.int64)
    drow = np.floor((ymax - y) / cell_m).astype(np.int64)
    r0, c0 = drow.min(), dcol.min()
    r = drow - r0
    c = dcol - c0
    H = int(r.max()) + 1
    W = int(c.max()) + 1
    flat = r * W + c
    counts = np.bincount(flat, minlength=H * W).reshape(H, W).astype(np.int64)
    padded = np.zeros((H + 2, W + 2), dtype=np.int64)
    padded[1:H + 1, 1:W + 1] = counts
    nbr = np.zeros((H, W), dtype=np.int64)
    for dr in range(win):
        for dc in range(win):
            nbr += padded[dr:dr + H, dc:dc + W]
    return nbr[r, c] >= min_nbrs


def dbscan_filter(x, y, z, spatial_scale, elev_scale, eps, min_samples):
    from sklearn.cluster import DBSCAN
    coords = np.column_stack([
        x / spatial_scale, y / spatial_scale, z / elev_scale])
    labels = DBSCAN(eps=eps, min_samples=min_samples, metric="euclidean",
                    algorithm="auto", n_jobs=-1).fit_predict(coords)
    return labels != -1


def mad_filter_numpy(rows, cols, z, n_mad, mad_floor, min_pts, ncols):
    n = len(z)
    keep = np.zeros(n, dtype=bool)
    cell_flat = np.empty(0, dtype=np.int64)
    cell_med = np.empty(0, dtype=np.float64)
    cell_mad = np.empty(0, dtype=np.float64)
    if n == 0:
        return keep, cell_flat, cell_med, cell_mad

    flat = rows.astype(np.int64) * ncols + cols.astype(np.int64)
    order = np.lexsort((z, flat))
    fs = flat[order]
    zs = z[order]

    boundaries = np.flatnonzero(fs[1:] != fs[:-1]) + 1
    starts = np.concatenate(([0], boundaries))
    ends = np.concatenate((boundaries, [n]))
    counts = ends - starts

    med_lo = zs[starts + (counts - 1) // 2]
    med_hi = zs[starts + counts // 2]
    meds = 0.5 * (med_lo + med_hi)

    med_per_pt = np.repeat(meds, counts)
    dev = np.abs(zs - med_per_pt)
    order2 = np.lexsort((dev, fs))
    devs = dev[order2]
    d_lo = devs[starts + (counts - 1) // 2]
    d_hi = devs[starts + counts // 2]
    mads = 0.5 * (d_lo + d_hi)

    mad_per_pt = np.repeat(mads, counts)
    cnt_per_pt = np.repeat(counts, counts)
    keep_sorted = (cnt_per_pt < min_pts) | (
        np.abs(zs - med_per_pt) <= n_mad * np.maximum(mad_per_pt, mad_floor))
    keep[order] = keep_sorted
    cell_flat = fs[starts]
    return keep, cell_flat, meds, mads


def write_raster(path, arr, nrows, ncols, transform, crs, nodata,
                 dtype=None, compress="lzw"):
    if dtype is None:
        dtype = arr.dtype
    arr = arr.astype(dtype, copy=False)
    with rasterio.open(path, "w", driver="GTiff", height=nrows, width=ncols,
                       count=1, dtype=dtype, crs=crs, transform=transform,
                       nodata=nodata, compress=compress) as dst:
        dst.write(arr, 1)
    print(f"  {os.path.basename(path)}")


def fill_small_holes(dem, unc, nrows, ncols, max_cells, min_neighbors, res):
    dem_filled = dem.copy()
    unc_filled = unc.copy()
    fill_mask = np.zeros(dem.shape, dtype=np.uint8)
    valid = np.isfinite(dem)
    if valid.all():
        return dem_filled, fill_mask, unc_filled

    lbl, ncomp = ndimage.label(~valid, structure=np.ones((3, 3)))
    R = max_cells + 1
    slices = ndimage.find_objects(lbl)
    for i, sl in enumerate(slices, start=1):
        if sl is None:
            continue
        sub = lbl[sl]
        ys_s, xs_s = np.nonzero(sub == i)
        if len(ys_s) == 0 or len(ys_s) > max_cells:
            continue
        r0 = sl[0].start + int(ys_s.min())
        r1 = sl[0].start + int(ys_s.max())
        c0 = sl[1].start + int(xs_s.min())
        c1 = sl[1].start + int(xs_s.max())
        w0 = max(0, r0 - R)
        w1 = min(nrows, r1 + R + 1)
        h0 = max(0, c0 - R)
        h1 = min(ncols, c1 + R + 1)
        win = dem_filled[w0:w1, h0:h1]
        unc_win = unc_filled[w0:w1, h0:h1]
        yy = np.arange(win.shape[0])
        xx = np.arange(win.shape[1])
        for rr0, cc0 in zip(ys_s, xs_s):
            rr0 = int(rr0) + sl[0].start
            cc0 = int(cc0) + sl[1].start
            rr = int(rr0) - w0
            cc = int(cc0) - h0
            wvalid = np.isfinite(win)
            d2 = (yy[:, None] - rr) ** 2 + (xx[None, :] - cc) ** 2
            sel = wvalid & (d2 > 0) & (d2 <= R * R)
            if int(sel.sum()) < min_neighbors:
                continue
            wgt = 1.0 / (d2[sel] + 1e-6)
            z_n = win[sel]
            w = wgt / wgt.sum()
            dem_filled[rr0, cc0] = float(np.sum(w * z_n))
            fill_mask[rr0, cc0] = 1
            unc_n = unc_win[sel]
            unc_n = np.where(np.isfinite(unc_n) & (unc_n > 0),
                             unc_n, UNC_MEASURED_FALLBACK_M)
            sigma_idw2 = float(np.sum((w ** 2) * (unc_n ** 2)))
            gamma = float(np.median(np.abs(z_n - np.median(z_n))) / res)
            d_min_m = float(np.sqrt(np.min(d2[sel])) * res)
            sigma_fill = np.sqrt(sigma_idw2 + (gamma * d_min_m) ** 2
                                 + UNC_FILL_FLOOR_M ** 2)
            unc_filled[rr0, cc0] = sigma_fill
    return dem_filled, fill_mask, unc_filled


# ============================================================
# ATL06 匹配与验证
# ============================================================

def _list_atl06_layers(atl06_gpkg):
    import fiona
    return sorted(fiona.listlayers(atl06_gpkg))


def match_atl06_same_quarter(quarter_label, atl06_gpkg):
    all_layers = _list_atl06_layers(atl06_gpkg)
    start_mm, end_mm = quarter_to_month_range(quarter_label)
    month_list = generate_month_list(start_mm, end_mm)
    candidates = []
    for layer in all_layers:
        for yyymm in month_list:
            if layer.startswith(f"ATL06_{yyymm}"):
                candidates.append(layer)
                break
    if candidates:
        print(f"  [{quarter_label}] 同季度 ATL06: {len(candidates)} 期 "
              f"({start_mm}~{end_mm})")
        return candidates
    print(f"  [{quarter_label}] 无同季度 ATL06 数据，跳过验证")
    return []


def validate_with_atl06(dem_tif_path, unc_tif_path, fill_tif_path,
                        atl06_gpkg, atl06_layers, height_field, target_epsg,
                        prefix, output_dir, max_diff=None):
    """同期 ATL06 验证；默认不剔除 |diff| 阈值。"""
    import geopandas as gpd
    print(f"  读取 ATL06 数据 ({len(atl06_layers)} 期)...")
    frames = [gpd.read_file(atl06_gpkg, layer=layer) for layer in atl06_layers]
    atl06 = gpd.GeoDataFrame(pd.concat(frames, ignore_index=True),
                             geometry="geometry", crs=frames[0].crs)
    print(f"  ATL06 总点数: {len(atl06):,}")

    atl06_proj = atl06.to_crs(f"EPSG:{target_epsg}")
    xs, ys = atl06_proj.geometry.x.values, atl06_proj.geometry.y.values

    with rasterio.open(dem_tif_path) as src:
        dem_values = np.array([v[0] for v in src.sample(zip(xs, ys))],
                              dtype=np.float64)
    unc_values = np.full_like(dem_values, np.nan, dtype=np.float64)
    if unc_tif_path and os.path.exists(unc_tif_path):
        with rasterio.open(unc_tif_path) as src:
            unc_values = np.array([v[0] for v in src.sample(zip(xs, ys))],
                                  dtype=np.float64)
    fill_values = np.zeros_like(dem_values, dtype=np.uint8)
    if fill_tif_path and os.path.exists(fill_tif_path):
        with rasterio.open(fill_tif_path) as src:
            fill_values = np.array([v[0] for v in src.sample(zip(xs, ys))],
                                   dtype=np.uint8)

    atl06_z = atl06[height_field].values.astype(np.float64)
    valid = (~np.isnan(dem_values) & (dem_values > -9998)
             & (fill_values == 0) & np.isfinite(atl06_z))
    if int(valid.sum()) == 0:
        print("  *** 无有效验证点（含填充格剔除后）***")
        return {"n_valid": 0, "valid_df": None, "fill_metrics": {"n": 0}}

    fill_metrics = {"n": 0}
    valid_fill = (fill_values == 1) & ~np.isnan(dem_values) & np.isfinite(atl06_z)
    if int(valid_fill.sum()) > 0:
        d_fill = atl06_z[valid_fill] - dem_values[valid_fill]
        if max_diff is not None and np.isfinite(max_diff):
            d_fill = d_fill[np.abs(d_fill) <= max_diff]
        if len(d_fill) > 0:
            fill_metrics = {
                "n": int(len(d_fill)),
                "bias": float(np.mean(d_fill)),
                "mae": float(np.mean(np.abs(d_fill))),
                "rmse": float(np.sqrt(np.mean(d_fill ** 2)))}
            print(f"  [填充格验证] N={fill_metrics['n']:,} "
                  f"Bias={fill_metrics['bias']:+.3f} "
                  f"MAE={fill_metrics['mae']:.3f} "
                  f"RMSE={fill_metrics['rmse']:.3f} m")

    source_idx = np.zeros(len(atl06), dtype=np.int64)
    offset = 0
    for i, gdf in enumerate(frames):
        source_idx[offset:offset + len(gdf)] = i
        offset += len(gdf)
    source_labels = [atl06_layers[int(i)] for i in source_idx[valid]]

    df_out = pd.DataFrame({
        "quarter": prefix,
        "x_3413": atl06_proj.geometry.x.values[valid],
        "y_3413": atl06_proj.geometry.y.values[valid],
        "atl06_z": atl06_z[valid],
        "dem_z": dem_values[valid],
        "dem_unc": unc_values[valid],
        "diff": atl06_z[valid] - dem_values[valid],
        "atl06_source": source_labels,
    })

    n_before = len(df_out)
    if max_diff is not None and np.isfinite(max_diff):
        df_out = df_out[np.abs(df_out["diff"]) <= max_diff].copy()
        n_removed = n_before - len(df_out)
        if n_removed > 0:
            print(f"  剔除 |diff|>{max_diff}m: {n_removed:,} / {n_before:,} "
                  f"({n_removed / n_before * 100:.1f}%)")
    else:
        print(f"  未设置 |diff| 阈值，保留全部 {n_before:,} 个有效验证点")

    n_valid = len(df_out)
    csv_path = os.path.join(output_dir, f"{prefix}_{DEM_RES}m_ATL06_validation.csv")
    df_out.to_csv(csv_path, index=False, encoding="utf-8-sig")
    print(f"  验证数据: {csv_path}  (N={n_valid:,})")
    if SAVE_PER_QUARTER_XLSX:
        xlsx_path = os.path.join(
            output_dir, f"{prefix}_{DEM_RES}m_ATL06_validation.xlsx")
        df_out.to_excel(xlsx_path, index=False, engine="openpyxl")
        print(f"  验证数据: {xlsx_path}")
    return {"n_valid": n_valid, "valid_df": df_out,
            "fill_metrics": fill_metrics}


# ============================================================
# DEM 构建
# ============================================================

def build_dem_from_stats(meta, g_count, g_sum, g_sumsq, g_med, g_mad,
                         output_dir, prefix):
    nrows, ncols = meta["nrows"], meta["ncols"]
    res = meta["res"]
    transform = from_origin(meta["xmin"], meta["ymax"], res, res)
    crs = f"EPSG:{TARGET_EPSG}"

    has = g_count > 0
    dem = np.full(nrows * ncols, np.nan, dtype=np.float32)
    dem[has] = g_sum[has] / g_count[has]
    dem = dem.reshape(nrows, ncols)

    std = np.full(nrows * ncols, np.nan, dtype=np.float32)
    mean2 = g_sum[has] / g_count[has]
    var = g_sumsq[has] / g_count[has] - mean2 ** 2
    std[has] = np.sqrt(np.maximum(var, 0.0))
    single = has & (g_count == 1)
    std[single] = UNC_MEASURED_FALLBACK_M
    std = std.reshape(nrows, ncols)

    count_r = np.zeros(nrows * ncols, dtype=np.int32)
    count_r[has] = g_count[has]
    count_r = count_r.reshape(nrows, ncols)

    mad_r = np.full(nrows * ncols, np.nan, dtype=np.float32)
    mad_r[has] = g_mad[has]
    mad_r = mad_r.reshape(nrows, ncols)

    n_measured = int(has.sum())
    fill_mask = np.zeros((nrows, ncols), dtype=np.uint8)
    unc_out = std.copy()
    fill_unc_stats = {"mean": np.nan, "median": np.nan, "max": np.nan}
    if FILL_HOLES:
        dem, fill_mask, unc_out = fill_small_holes(
            dem, std, nrows, ncols, FILL_MAX_CELLS, FILL_MIN_NEIGHBORS, res)
        if fill_mask.sum() > 0:
            fu = unc_out[fill_mask == 1]
            fill_unc_stats = {"mean": float(np.nanmean(fu)),
                              "median": float(np.nanmedian(fu)),
                              "max": float(np.nanmax(fu))}
    n_filled = int(fill_mask.sum())

    dem_path = os.path.join(output_dir, f"{prefix}_DEM_{res}m.tif")
    write_raster(dem_path, dem, nrows, ncols, transform, crs, np.nan)
    unc_path = os.path.join(output_dir, f"{prefix}_UNC_{res}m.tif")
    write_raster(unc_path, unc_out, nrows, ncols, transform, crs, -9999)
    if SAVE_QA_RASTERS:
        cnt_path = os.path.join(output_dir, f"{prefix}_COUNT_{res}m.tif")
        write_raster(cnt_path, count_r, nrows, ncols, transform, crs, 0,
                     dtype="int32")
        mad_path = os.path.join(output_dir, f"{prefix}_MAD_{res}m.tif")
        write_raster(mad_path, mad_r, nrows, ncols, transform, crs, np.nan)
        if FILL_HOLES:
            fill_path = os.path.join(
                output_dir, f"{prefix}_FILL_MASK_{res}m.tif")
            write_raster(fill_path, fill_mask, nrows, ncols, transform, crs,
                         None, dtype="uint8")

    return {"res": res,
            "cells_measured": n_measured,
            "cells_filled": n_filled,
            "fill_pct": n_filled / max(n_measured, 1) * 100.0,
            "fill_unc": fill_unc_stats,
            "dem_tif": dem_path,
            "unc_tif": unc_path,
            "fill_tif": os.path.join(
                output_dir, f"{prefix}_FILL_MASK_{res}m.tif")
            if FILL_HOLES and SAVE_QA_RASTERS else None}


# ============================================================
# 主流程
# ============================================================

def discover_quarterly_files(pixc_dir, quarter_list):
    available = []
    for q in quarter_list:
        fname = PIXC_FILE_PATTERN.format(quarter=q)
        fpath = os.path.join(pixc_dir, fname)
        if os.path.exists(fpath):
            available.append((q, fpath))
        else:
            print(f"  *** 文件不存在，跳过: {fname} ***")
    return available


def process_one(gpkg_path, quarter_label):
    """处理单个季度：读取全属性点云 → 滤波 → 导出最终点云 → DEM → ATL06 验证。"""
    import geopandas as gpd
    t_start = time.time()
    stages = {}
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    os.makedirs(PIXC_OUTPUT_DIR, exist_ok=True)

    grid_path = os.path.join(GRID_DIR, f"Barnes_grid_{DEM_RES}m.gpkg")
    if not os.path.exists(grid_path):
        raise FileNotFoundError(f"格网文件不存在: {grid_path}")
    meta = get_grid_meta(grid_path, DEM_RES)
    nrows, ncols = meta["nrows"], meta["ncols"]
    ngrid = nrows * ncols
    layer = get_single_layer(gpkg_path)
    tr = Transformer.from_crs("EPSG:4326", f"EPSG:{TARGET_EPSG}",
                              always_xy=True)

    print("\n" + "=" * 72)
    print(f"  处理: {os.path.basename(gpkg_path)}  ->  {quarter_label}")
    print(f"  {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    print("=" * 72)
    print(f"  输入图层: {layer} | 输出: {OUTPUT_DIR}")
    print(f"  模式: {FILTER_MODE}  FILL_HOLES={FILL_HOLES}")
    if FILTER_MODE == "fast":
        print(f"  密度滤波: cell={DENSITY_CELL_M}m win={DENSITY_WIN}x"
              f"{DENSITY_WIN} min_nbrs={MIN_SPATIAL_NEIGHBORS}")
    else:
        print(f"  DBSCAN: spatial={SPATIAL_SCALE}m elev={ELEV_SCALE}m "
              f"eps={EPS} min_samples={MIN_SAMPLES}")
    print(f"  MAD: n_mad={N_MAD} floor={MAD_FLOOR_M}m "
          f"min_cell_pts={MIN_CELL_POINTS}")

    # ------------------------------------------------------------
    # Phase 1/5: 读取全部属性点云
    # ------------------------------------------------------------
    t0 = time.time()
    print(f"\n[Phase 1/5] 读取输入点云（全属性）")
    gdf = gpd.read_file(gpkg_path, layer=layer, engine="pyogrio")
    if WSE_FIELD not in gdf.columns:
        raise KeyError(f"缺少字段 '{WSE_FIELD}'。可用字段: {list(gdf.columns)}")
    valid = gdf[WSE_FIELD].notna() & gdf.geometry.notna()
    if not valid.all():
        gdf = gdf[valid].copy()
    n_raw = len(gdf)
    print(f"  输入点数: {n_raw:,} | 字段: {list(gdf.columns)}")

    x_wgs = gdf.geometry.x.values
    y_wgs = gdf.geometry.y.values
    z = gdf[WSE_FIELD].values.astype(np.float64)
    proj_x, proj_y = project_arrays(x_wgs, y_wgs, tr)
    stages["read"] = time.time() - t0
    print(f"  读取/投影耗时: {stages['read']:.1f}s")

    # 可选百分位粗筛
    n_pre_removed = 0
    if PRE_FILTER_LOW is not None and PRE_FILTER_HIGH is not None:
        p_lo = float(np.percentile(z, PRE_FILTER_LOW))
        p_hi = float(np.percentile(z, PRE_FILTER_HIGH))
        m = (z >= p_lo) & (z <= p_hi)
        n_pre_removed = int((~m).sum())
        gdf = gdf[m].copy()
        proj_x, proj_y, z = proj_x[m], proj_y[m], z[m]

    # ------------------------------------------------------------
    # Phase 2/5: 异常值剔除（空间滤波 + 格网 MAD）
    # ------------------------------------------------------------
    t0 = time.time()
    print(f"\n[Phase 2/5] 异常值剔除")
    if FILTER_MODE == "fast":
        keep = spatial_density_filter(
            proj_x, proj_y, meta["xmin"], meta["ymax"],
            DENSITY_CELL_M, DENSITY_WIN, MIN_SPATIAL_NEIGHBORS)
    else:
        keep = dbscan_filter(proj_x, proj_y, z, SPATIAL_SCALE, ELEV_SCALE,
                             EPS, MIN_SAMPLES)
    n_spatial_removed = int((~keep).sum())

    spatial_idx = np.flatnonzero(keep)
    px = proj_x[spatial_idx]
    py = proj_y[spatial_idx]
    pz = z[spatial_idx]
    cols = np.floor((px - meta["xmin"]) / DEM_RES).astype(np.int64)
    rows = np.floor((meta["ymax"] - py) / DEM_RES).astype(np.int64)
    keep2, cell_flat, cell_med, cell_mad = mad_filter_numpy(
        rows, cols, pz, N_MAD, MAD_FLOOR_M, MIN_CELL_POINTS, ncols)
    n_mad_removed = int((~keep2).sum())

    final_idx = spatial_idx[keep2]
    n_final = int(len(final_idx))
    stages["filter"] = time.time() - t0
    print(f"  空间滤波剔除: {n_spatial_removed:,} "
          f"({n_spatial_removed / max(n_raw, 1) * 100:.1f}%)")
    print(f"  MAD 剔除: {n_mad_removed:,} "
          f"({n_mad_removed / max(n_raw, 1) * 100:.1f}%)")
    print(f"  最终点数: {n_final:,} ({n_final / max(n_raw, 1) * 100:.1f}%)")

    # 最终点云（全属性）
    final_mask = np.zeros(len(gdf), dtype=bool)
    final_mask[final_idx] = True
    final_gdf = gdf[final_mask].copy()
    del gdf, x_wgs, y_wgs, keep, spatial_idx, px, py, pz

    # 累积格网统计（仅最终点）
    fx = proj_x[final_idx]
    fy = proj_y[final_idx]
    fz = z[final_idx]
    cols_f = np.floor((fx - meta["xmin"]) / DEM_RES).astype(np.int64)
    rows_f = np.floor((meta["ymax"] - fy) / DEM_RES).astype(np.int64)
    in_bounds = (cols_f >= 0) & (cols_f < ncols) & (rows_f >= 0) & (rows_f < nrows)
    flat = rows_f[in_bounds] * ncols + cols_f[in_bounds]
    z_in = fz[in_bounds]
    g_count = np.bincount(flat, minlength=ngrid)
    g_sum = np.bincount(flat, weights=z_in, minlength=ngrid)
    g_sumsq = np.bincount(flat, weights=z_in * z_in, minlength=ngrid)
    g_med = np.full(ngrid, np.nan, dtype=np.float32)
    g_mad = np.full(ngrid, np.nan, dtype=np.float32)
    if len(cell_flat):
        g_med[cell_flat] = cell_med
        g_mad[cell_flat] = cell_mad

    # ------------------------------------------------------------
    # Phase 3/5: 导出最终点云
    # ------------------------------------------------------------
    t0 = time.time()
    print(f"\n[Phase 3/5] 导出最终点云")
    pixc_out = os.path.join(PIXC_OUTPUT_DIR, os.path.basename(gpkg_path))
    final_gdf.to_file(pixc_out, layer=layer, driver="GPKG", engine="pyogrio")
    stages["export"] = time.time() - t0
    print(f"  最终点云: {pixc_out}  (N={n_final:,}, {stages['export']:.1f}s)")
    del final_gdf

    # ------------------------------------------------------------
    # Phase 4/5: DEM 构建
    # ------------------------------------------------------------
    t0 = time.time()
    print(f"\n[Phase 4/5] DEM 构建 ({DEM_RES}m)")
    dem_report = None
    try:
        dem_report = build_dem_from_stats(
            meta, g_count, g_sum, g_sumsq, g_med, g_mad,
            OUTPUT_DIR, quarter_label)
        dem_report["elapsed"] = time.time() - t0
        print(f"  实测格网: {dem_report['cells_measured']:,}  "
              f"填充格网: {dem_report['cells_filled']:,} "
              f"耗时 {dem_report['elapsed']:.1f}s")
    except Exception as e:
        print(f"  DEM 构建失败: {e}")
        import traceback
        traceback.print_exc()

    # ------------------------------------------------------------
    # Phase 5/5: ATL06 验证
    # ------------------------------------------------------------
    atl06_metrics = {}
    if DO_ATL06_VALIDATION and dem_report and os.path.exists(
            dem_report.get("dem_tif", "")):
        print(f"\n[Phase 5/5] ICESat-2 ATL06 同期验证")
        atl06_layers = match_atl06_same_quarter(quarter_label, ATL06_GPKG)
        if atl06_layers:
            try:
                atl06_metrics = validate_with_atl06(
                    dem_report["dem_tif"], dem_report.get("unc_tif", ""),
                    dem_report.get("fill_tif", ""),
                    ATL06_GPKG, atl06_layers, ATL06_HEIGHT_FIELD,
                    TARGET_EPSG, quarter_label, OUTPUT_DIR,
                    max_diff=ATL06_MAX_DIFF)
            except Exception as e:
                print(f"    验证失败: {e}")
                import traceback
                traceback.print_exc()

    # ------------------------------------------------------------
    # 报告
    # ------------------------------------------------------------
    lines = []
    lines.append("=" * 72)
    lines.append("                    处  理  报  告  (v4)")
    lines.append("=" * 72)
    lines.append(f"  季度: {quarter_label}")
    lines.append(f"  图层: {layer}")
    lines.append(f"  模式: {FILTER_MODE}")
    lines.append(f"  FILL_HOLES: {FILL_HOLES}")
    lines.append(f"  ATL06_MAX_DIFF: {ATL06_MAX_DIFF}")
    lines.append(f"  原始点数: {n_raw:>14,}")
    if n_pre_removed:
        lines.append(f"  百分位预筛剔除: {n_pre_removed:>10,}")
    lines.append(f"  空间滤波剔除: {n_spatial_removed:>10,} "
                 f"({n_spatial_removed / max(n_raw, 1) * 100:.1f}%)")
    lines.append(f"  MAD 剔除:    {n_mad_removed:>10,} "
                 f"({n_mad_removed / max(n_raw, 1) * 100:.1f}%)")
    lines.append(f"  最终点数:    {n_final:>10,} "
                 f"({n_final / max(n_raw, 1) * 100:.1f}%)")
    lines.append(f"  最终点云:    {pixc_out}")
    if dem_report:
        lines.append(f"  DEM 实测格网: {dem_report['cells_measured']:>10,}")
        lines.append(f"  DEM 填充格网: {dem_report['cells_filled']:>10,} "
                     f"({dem_report['fill_pct']:.2f}%)")
    if atl06_metrics.get("n_valid", 0) > 0:
        vdf = atl06_metrics["valid_df"]
        d = vdf["diff"].values
        lines.append(f"  ATL06 验证点(实测格): {len(d):>10,}")
        lines.append(f"    Bias = {np.mean(d):+.3f} m")
        lines.append(f"    MAE  = {np.mean(np.abs(d)):.3f} m")
        lines.append(f"    RMSE = {np.sqrt(np.mean(d ** 2)):.3f} m")
    fm = atl06_metrics.get("fill_metrics", {})
    if fm.get("n", 0) > 0:
        lines.append(f"  ATL06 验证点(填充格): {fm['n']:>10,}")
        lines.append(f"    Bias = {fm['bias']:+.3f} m")
        lines.append(f"    MAE  = {fm['mae']:.3f} m")
        lines.append(f"    RMSE = {fm['rmse']:.3f} m")
    elapsed = time.time() - t_start
    lines.append(f"  各阶段耗时: " + ", ".join(
        f"{k}={v:.1f}s" for k, v in stages.items()))
    lines.append(f"  总耗时: {elapsed:.1f}s ({elapsed / 60:.1f} min)")
    lines.append("=" * 72)

    report_text = "\n".join(lines)
    print("\n" + report_text)
    report_txt = os.path.join(OUTPUT_DIR, f"{quarter_label}_report.txt")
    with open(report_txt, "w", encoding="utf-8") as f:
        f.write(report_text)
    print(f"\n  报告已保存: {report_txt}")

    return {"base_name": quarter_label,
            "n_raw": n_raw,
            "n_final": n_final,
            "elapsed": elapsed,
            "dem_reports": [dem_report] if dem_report else [],
            "atl06_metrics": atl06_metrics}


# ============================================================
# 汇总
# ============================================================

def aggregate_validation(all_results, output_dir):
    print("\n" + "=" * 72)
    print("  季度精度验证汇总")
    print("=" * 72)

    all_dfs = []
    summary_rows = []
    for r in all_results:
        if r is None:
            continue
        name = r.get("base_name", "unknown")
        for rep in r.get("dem_reports", []):
            valid_df = r.get("atl06_metrics", {}).get("valid_df")
            if valid_df is not None and len(valid_df) > 0:
                all_dfs.append(valid_df)
            metrics = r.get("atl06_metrics", {})
            vdf = metrics.get("valid_df")
            n_valid = metrics.get("n_valid", 0)
            bias = mae = rmse = np.nan
            if vdf is not None and len(vdf) > 0:
                d = vdf["diff"].values
                bias = np.mean(d)
                mae = np.mean(np.abs(d))
                rmse = np.sqrt(np.mean(d ** 2))
            fm = metrics.get("fill_metrics", {})
            summary_rows.append({
                "quarter": name,
                "res": rep.get("res", np.nan),
                "n_raw": r.get("n_raw", np.nan),
                "n_final": r.get("n_final", np.nan),
                "cells_measured": rep.get("cells_measured", np.nan),
                "cells_filled": rep.get("cells_filled", 0),
                "n_valid": n_valid,
                "bias_m": bias,
                "mae_m": mae,
                "rmse_m": rmse,
                "fill_n_valid": fm.get("n", 0),
                "fill_rmse_m": fm.get("rmse", np.nan),
            })

    summary_df = pd.DataFrame(summary_rows)
    summary_xlsx = os.path.join(output_dir, "Quarterly_summary.xlsx")
    summary_df.to_excel(summary_xlsx, index=False, engine="openpyxl")
    print(f"  逐季度统计: {summary_xlsx}")
    print(summary_df.to_string(index=False))

    if not all_dfs:
        print("  无有效验证数据，跳过总体散点图")
        return

    merged_df = pd.concat(all_dfs, ignore_index=True)
    filter_txt = (f"已剔除 |diff|>{ATL06_MAX_DIFF}m 及填充格"
                  if ATL06_MAX_DIFF is not None and np.isfinite(ATL06_MAX_DIFF)
                  else "已剔除填充格，未剔除 |diff| 阈值")
    print(f"\n  合并验证点总数: {len(merged_df):,} ({filter_txt})")
    merged_csv = os.path.join(output_dir, "Quarterly_ATL06_validation_all.csv")
    merged_df.to_csv(merged_csv, index=False, encoding="utf-8-sig")
    print(f"  全量验证点: {merged_csv}")

    atl06_z = merged_df["atl06_z"].values
    dem_z = merged_df["dem_z"].values
    diff = atl06_z - dem_z
    n_all = len(dem_z)
    bias_all = np.mean(diff)
    mae_all = np.mean(np.abs(diff))
    rmse_all = np.sqrt(np.mean(diff ** 2))
    ss_res = np.sum(diff ** 2)
    ss_tot = np.sum((atl06_z - np.mean(atl06_z)) ** 2)
    r2_all = 1 - ss_res / ss_tot if ss_tot > 0 else np.nan

    print(f"\n  总体精度 (N={n_all:,}):")
    print(f"    R^2   = {r2_all:.4f}")
    print(f"    Bias = {bias_all:+.3f} m")
    print(f"    MAE  = {mae_all:.3f} m")
    print(f"    RMSE = {rmse_all:.3f} m")

    try:
        from matplotlib.ticker import AutoMinorLocator
        xx = atl06_z
        yy = dem_z
        xy_min = min(xx.min(), yy.min()) - 20
        xy_max = max(xx.max(), yy.max()) + 20
        slope_plot, intercept_plot, _r, _p, _se = stats.linregress(xx, yy)

        fig_width_in = 86 / 25.4
        fig_height_in = fig_width_in * 0.9
        plt.rcParams.update({
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "DejaVu Sans", "Helvetica"],
            "font.size": 7,
            "axes.titlesize": 9, "axes.labelsize": 8,
            "xtick.labelsize": 7, "ytick.labelsize": 7,
            "legend.fontsize": 7,
            "figure.dpi": 300,
            "savefig.dpi": DPI_VAL,
            "savefig.bbox": "tight",
            "savefig.pad_inches": 0.02,
            "axes.linewidth": 0.5,
            "xtick.major.width": 0.5, "ytick.major.width": 0.5,
            "xtick.major.size": 3, "ytick.major.size": 3,
            "xtick.minor.width": 0.4, "ytick.minor.width": 0.4,
            "xtick.minor.size": 1.5, "ytick.minor.size": 1.5,
        })
        fig, ax = plt.subplots(figsize=(fig_width_in, fig_height_in))
        hb = ax.hexbin(xx, yy, gridsize=60, cmap="YlOrRd",
                       bins="log", mincnt=1, linewidths=0, alpha=0.92,
                       extent=(xx.min(), xx.max(), yy.min(), yy.max()))
        cbar = fig.colorbar(hb, ax=ax, pad=0.02, aspect=20, shrink=0.85)
        cbar.set_label("Point Density", fontsize=7, labelpad=1)
        cbar.ax.tick_params(labelsize=6, width=0.4, size=2)
        cbar.outline.set_linewidth(0.3)
        ax.plot([xy_min, xy_max], [xy_min, xy_max],
                color="#333333", linestyle="--", linewidth=0.7,
                alpha=0.7, zorder=4, label="1:1 line")
        x_fit = np.linspace(xx.min(), xx.max(), 200)
        y_fit = slope_plot * x_fit + intercept_plot
        ax.plot(x_fit, y_fit, color="#2166AC", linestyle="-", linewidth=0.9,
                alpha=0.9, zorder=5,
                label=f"$y = {slope_plot:.4f}x {intercept_plot:+.1f}$")
        ax.set_xlim(xy_min, xy_max)
        ax.set_ylim(xy_min, xy_max)
        ax.set_aspect("equal")
        ax.xaxis.set_minor_locator(AutoMinorLocator(2))
        ax.yaxis.set_minor_locator(AutoMinorLocator(2))
        ax.set_xlabel("ICESat-2 ATL06 Elevation (m)", fontsize=8)
        ax.set_ylabel("SWOT PIXC DEM Elevation (m)", fontsize=8)
        annot_lines = [
            f"$N = {n_all:,}$",
            f"$R^2 = {r2_all:.4f}$",
            f"$Bias = {bias_all:+.2f}$ m",
            f"$MAE = {mae_all:.2f}$ m",
            f"$RMSE = {rmse_all:.2f}$ m",
        ]
        ax.text(0.04, 0.97, "\n".join(annot_lines),
                transform=ax.transAxes, fontsize=6.5, family="monospace",
                verticalalignment="top",
                bbox=dict(boxstyle="round,pad=0.3", facecolor="white",
                          edgecolor="#999999", linewidth=0.4, alpha=0.85),
                zorder=10)
        ax.legend(loc="lower right", framealpha=0.9,
                  edgecolor="#cccccc", fontsize=6, borderpad=0.4,
                  handlelength=1.0, handletextpad=0.5)
        ax.tick_params(direction="in", pad=1.5)
        scatter_pdf = os.path.join(
            output_dir, "Quarterly_ATL06_validation_scatter.pdf")
        scatter_png = os.path.join(
            output_dir, "Quarterly_ATL06_validation_scatter.png")
        fig.savefig(scatter_pdf, format="pdf", dpi=DPI_VAL)
        fig.savefig(scatter_png, format="png", dpi=DPI_VAL)
        plt.close(fig)
        print(f"  总体散点图: {scatter_pdf}")
        print(f"  总体散点图: {scatter_png}")
        plt.rcdefaults()
    except Exception as e:
        print(f"  *** 总体散点图绘制失败: {e} ***")
        plt.rcdefaults()

    return {"n_all": n_all, "r2": r2_all, "bias": bias_all,
            "mae": mae_all, "rmse": rmse_all}


def apply_temporal_screen(quarter_labels, output_dir):
    import warnings
    dems, paths = [], []
    for q in quarter_labels:
        p = os.path.join(output_dir, f"{q}_DEM_{DEM_RES}m.tif")
        if os.path.exists(p):
            with rasterio.open(p) as src:
                dems.append(src.read(1).astype(np.float32))
                transform, crs = src.transform, src.crs
            paths.append(p)
    if len(dems) < TEMPORAL_MIN_QUARTERS:
        print(f"  时间筛选跳过: 有效季度 {len(dems)} < {TEMPORAL_MIN_QUARTERS}")
        return

    stack = np.stack(dems, axis=0)
    nvalid = np.isfinite(stack).sum(axis=0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        med = np.nanmedian(np.where(np.isfinite(stack), stack, np.nan), axis=0)
    med = np.where(nvalid >= TEMPORAL_MIN_QUARTERS, med, np.nan)
    n_eff = int(np.isfinite(med).sum())
    if n_eff == 0:
        print("  时间筛选跳过: 无足够格网")
        return

    n_total = 0
    for i, (q, p) in enumerate(zip(quarter_labels, paths)):
        dev = np.abs(stack[i] - med)
        flag = np.isfinite(med) & np.isfinite(stack[i]) & (dev > TEMPORAL_MAX_DEV_M)
        n_q = int(flag.sum())
        n_total += n_q
        if n_q == 0:
            continue
        arr = stack[i].copy()
        arr[flag] = med[flag]
        write_raster(p, arr, stack.shape[1], stack.shape[2], transform, crs,
                     np.nan)
        mask_path = os.path.join(
            output_dir, f"{q}_SCREEN_MASK_{DEM_RES}m.tif")
        write_raster(mask_path, flag.astype(np.uint8), stack.shape[1],
                     stack.shape[2], transform, crs, None, dtype="uint8")
        print(f"  [{q}] 时间筛选替换 {n_q:,} 格网 "
              f"({100.0 * n_q / max(n_eff, 1):.2f}%)")
    print(f"  时间一致性筛选完成: 共替换 {n_total:,} 格网")


# ============================================================
# 主入口
# ============================================================

def parse_args():
    p = argparse.ArgumentParser(description="Barnes 冰川季度 DEM 生产 v4")
    p.add_argument("--quarter", nargs="*", default=None)
    p.add_argument("--start", default=None)
    p.add_argument("--end", default=None)
    p.add_argument("--pixc-dir", default=None)
    p.add_argument("--pixc-output-dir", default=None)
    p.add_argument("--grid-dir", default=None)
    p.add_argument("--output-dir", default=None)
    p.add_argument("--atl06", default=None)
    p.add_argument("--mode", choices=["fast", "dbscan"], default=None)
    p.add_argument("--fill", action="store_true", help="开启 IDW 小空洞填补")
    p.add_argument("--no-validation", action="store_true")
    p.add_argument("--n-mad", type=float, default=None)
    p.add_argument("--min-neighbors", type=int, default=None)
    p.add_argument("--min-samples", type=int, default=None)
    p.add_argument("--max-diff", type=float, default=None,
                   help="ATL06 验证 |diff| 剔除阈值（默认不剔除）")
    p.add_argument("--prefilter", nargs=2, type=float, default=None,
                   metavar=("LOW", "HIGH"))
    p.add_argument("--temporal-screen", action="store_true")
    p.add_argument("--temporal-max-dev", type=float, default=None)
    return p.parse_args()


def main():
    global PIXC_DIR, PIXC_OUTPUT_DIR, GRID_DIR, OUTPUT_DIR, ATL06_GPKG
    global FILTER_MODE, FILL_HOLES, DO_ATL06_VALIDATION
    global N_MAD, MIN_SPATIAL_NEIGHBORS, MIN_SAMPLES
    global PRE_FILTER_LOW, PRE_FILTER_HIGH, QUARTER_START, QUARTER_END
    global TEMPORAL_SCREEN, TEMPORAL_MAX_DEV_M, ATL06_MAX_DIFF

    args = parse_args()
    if args.pixc_dir:
        PIXC_DIR = args.pixc_dir
    if args.pixc_output_dir:
        PIXC_OUTPUT_DIR = args.pixc_output_dir
    if args.grid_dir:
        GRID_DIR = args.grid_dir
    if args.output_dir:
        OUTPUT_DIR = args.output_dir
    if args.atl06:
        ATL06_GPKG = args.atl06
    if args.mode:
        FILTER_MODE = args.mode
    if args.fill:
        FILL_HOLES = True
    if args.no_validation:
        DO_ATL06_VALIDATION = False
    if args.n_mad is not None:
        N_MAD = args.n_mad
    if args.min_neighbors is not None:
        MIN_SPATIAL_NEIGHBORS = args.min_neighbors
    if args.min_samples is not None:
        MIN_SAMPLES = args.min_samples
    if args.max_diff is not None:
        ATL06_MAX_DIFF = args.max_diff
    if args.prefilter is not None:
        PRE_FILTER_LOW, PRE_FILTER_HIGH = args.prefilter
    if args.temporal_screen:
        TEMPORAL_SCREEN = True
    if args.temporal_max_dev is not None:
        TEMPORAL_MAX_DEV_M = args.temporal_max_dev

    t_total = time.time()
    print("=" * 72)
    print("  Barnes冰川时序DEM生产 v4 — 最终点云导出 + DEM + ATL06 验证")
    print(f"  {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    print("=" * 72)

    if args.quarter:
        quarter_list = args.quarter
    else:
        start_q = args.start or QUARTER_START
        end_q = args.end or QUARTER_END
        quarter_list = generate_quarter_list(start_q, end_q)

    print(f"\n  季度范围: {quarter_list[0]} ~ {quarter_list[-1]}  "
          f"({len(quarter_list)} 个季度)")
    print(f"  PIXC 目录: {PIXC_DIR}")
    print(f"  最终点云输出: {PIXC_OUTPUT_DIR}")
    print(f"  格网目录: {GRID_DIR}")
    print(f"  输出: {OUTPUT_DIR}")
    print(f"  模式: {FILTER_MODE}  FILL_HOLES={FILL_HOLES}  "
          f"ATL06_MAX_DIFF={ATL06_MAX_DIFF}")

    available_files = discover_quarterly_files(PIXC_DIR, quarter_list)
    print(f"\n  发现 {len(available_files)}/{len(quarter_list)} 个季度文件:")
    for q, p in available_files:
        size_gb = os.path.getsize(p) / 1e9
        print(f"    {q}: {os.path.basename(p)} ({size_gb:.2f} GB)")
    if not available_files:
        print("\n  *** 无可用 PIXC 文件，退出 ***")
        return

    all_results = []
    for quarter_label, gpkg_path in available_files:
        print(f"\n{'~' * 72}")
        print(f"  >>> {quarter_label}")
        print(f"{'~' * 72}")
        try:
            result = process_one(gpkg_path, quarter_label)
            if result:
                all_results.append(result)
        except Exception as e:
            print(f"  *** {quarter_label} 处理失败: {e} ***")
            import traceback
            traceback.print_exc()

    print("\n" + "=" * 72)
    print("                    季  度  批  量  处  理  完  成")
    print("=" * 72)
    print(f"  成功: {len(all_results)}")
    for r in all_results:
        m0 = r.get("atl06_metrics", {})
        val_flag = f" [ATL06 N={m0.get('n_valid', 0):,}]" \
            if m0.get("n_valid", 0) > 0 else ""
        rep = r["dem_reports"][0] if r.get("dem_reports") else {}
        print(f"    {r['base_name']}: {r['n_raw']:,} -> {r['n_final']:,} "
              f"({r['elapsed']:.0f}s) cells={rep.get('cells_measured', '?'):,}"
              f"{val_flag}")

    if all_results and DO_ATL06_VALIDATION:
        aggregate_validation(all_results, OUTPUT_DIR)

    if all_results and TEMPORAL_SCREEN:
        print("\n" + "=" * 72)
        print("  跨季度时间一致性筛选")
        print("=" * 72)
        try:
            apply_temporal_screen([r["base_name"] for r in all_results],
                                  OUTPUT_DIR)
        except Exception as e:
            print(f"  *** 时间筛选失败: {e} ***")
            import traceback
            traceback.print_exc()

    print(f"\n  总耗时: {(time.time() - t_total):.0f}s "
          f"({(time.time() - t_total) / 60:.1f} min)")
    print("=" * 72)


if __name__ == "__main__":
    main()
