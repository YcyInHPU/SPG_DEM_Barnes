# -*- coding: utf-8 -*-
"""
点云穿透性分析：筛选 10 m 距离 × ±1 天时间窗口内的 SWOT PIXC 点云
================================================================================
输入：20 m 范围内、同季度匹配的 PIXC 点云（未做异常值剔除）
      G:\\...\\PIXC_analysis_v2\\20m_PIXC\\Barnes_PIXC_YYYYQX.gpkg
字段：
  Distance    PIXC 点到最近 ATL06 点的水平距离（米）
  DiffATL06   PIXC.height - ATL06.h_li（米，WGS84 椭球高差）
  time_diff   PIXC.time 与 ATL06time 相差的天数（整数，>= 0）

筛选条件（穿透性分析）：
  Distance <= 10 m  且  time_diff <= 1 天（即 ±1 天时间窗口）

输出：
  1) 逐季度同名文件 -> 10m_±1day_PIXC\\Barnes_PIXC_YYYYQX.gpkg
  2) Statistics_10m_1day.xlsx（分季度统计表）
"""

import os
import re
import time
import glob

import numpy as np
import pandas as pd
import geopandas as gpd
import pyogrio
from openpyxl import Workbook
from openpyxl.styles import PatternFill, Border, Side, Font, Alignment


# ============================================================
# 配置参数
# ============================================================
SRC_DIR = r"G:\20260710Test\Barnes\Extract_output\PIXC3\DEM_output\PIXC_analysis_v2\20m_PIXC"
DST_DIR = r"G:\20260710Test\Barnes\Extract_output\PIXC3\DEM_output\PIXC_analysis_v2\10m_±1day_PIXC"

DISTANCE_MAX = 10.0    # 米
TIME_DIFF_MAX = 1      # 天
CRS = "EPSG:4326"


def log(msg):
    print(msg, flush=True)


def parse_quarter(fname):
    m = re.search(r"(\d{4})Q([1-4])", fname)
    return f"{m.group(1)}Q{m.group(2)}" if m else None


def remove_stale(out_path):
    for stale in (out_path, out_path + "-journal", out_path + "-wal",
                  out_path + "-shm", out_path + ".tmp_rtree_pixc_points.db"):
        if os.path.exists(stale):
            os.remove(stale)


def write_gpkg(df_sub, out_path):
    remove_stale(out_path)
    gdf = gpd.GeoDataFrame(
        df_sub,
        geometry=gpd.points_from_xy(df_sub["longitude"], df_sub["latitude"]),
        crs=CRS,
    )
    pyogrio.write_dataframe(gdf, out_path, layer="pixc_points", driver="GPKG")


def summary_stats(dist, td, diff):
    n = len(diff)
    if n == 0:
        return {
            "Count": 0, "time_diff_0": 0, "time_diff_1": 0,
            "Dist_min": np.nan, "Dist_mean": np.nan, "Dist_max": np.nan,
            "Diff_min": np.nan, "Diff_mean": np.nan, "Diff_median": np.nan,
            "Diff_max": np.nan, "Diff_std": np.nan,
            "MAE": np.nan, "RMSE": np.nan,
        }
    d = diff
    return {
        "Count": n,
        "time_diff_0": int((td == 0).sum()),
        "time_diff_1": int((td == 1).sum()),
        "Dist_min": float(dist.min()),
        "Dist_mean": float(dist.mean()),
        "Dist_max": float(dist.max()),
        "Diff_min": float(d.min()),
        "Diff_mean": float(d.mean()),
        "Diff_median": float(np.median(d)),
        "Diff_max": float(d.max()),
        "Diff_std": float(d.std()),
        "MAE": float(np.mean(np.abs(d))),
        "RMSE": float(np.sqrt(np.mean(d ** 2))),
    }


# ========== 样式 ==========
HDR_FILL = PatternFill(fill_type="solid", fgColor="2B579A")
HDR_FONT = Font(bold=True, color="FFFFFF", size=11, name="Arial")
ZEBRA_1 = PatternFill(fill_type="solid", fgColor="FFFFFF")
ZEBRA_2 = PatternFill(fill_type="solid", fgColor="F0F4FA")
THIN_BORDER = Border(
    left=Side(style="thin", color="C8D4E4"),
    right=Side(style="thin", color="C8D4E4"),
    top=Side(style="thin", color="C8D4E4"),
    bottom=Side(style="thin", color="C8D4E4"),
)
HDR_BORDER = Border(
    left=Side(style="thin", color="1A3A6E"),
    right=Side(style="thin", color="1A3A6E"),
    top=Side(style="thin", color="1A3A6E"),
    bottom=Side(style="medium", color="1A3A6E"),
)


def style_header(ws, headers):
    for c, h in enumerate(headers, 1):
        cell = ws.cell(1, c, h)
        cell.font = HDR_FONT
        cell.fill = HDR_FILL
        cell.border = HDR_BORDER
        cell.alignment = Alignment(horizontal="center", vertical="center")


def write_value(ws, row, col, value, number_format="General"):
    cell = ws.cell(row, col)
    if isinstance(value, float) and np.isnan(value):
        cell.value = "N/A"
    else:
        cell.value = value
    if cell.value != "N/A":
        cell.number_format = number_format
    cell.fill = ZEBRA_1 if (row - 2) % 2 == 0 else ZEBRA_2
    cell.border = THIN_BORDER
    cell.alignment = Alignment(horizontal="center", vertical="center")


def main():
    log("=" * 64)
    log("点云穿透性筛选：Distance<=10 m 且 time_diff<=1 天")
    log("=" * 64)
    os.makedirs(DST_DIR, exist_ok=True)

    files = sorted(glob.glob(os.path.join(SRC_DIR, "*.gpkg")))
    files = [f for f in files if parse_quarter(os.path.basename(f))]
    log(f"输入文件: {len(files)} 个")

    summary = {}
    for f in files:
        q = parse_quarter(os.path.basename(f))
        t0 = time.time()
        log(f"\n[{q}] 读取 {os.path.basename(f)} ...")

        df = pyogrio.read_dataframe(f, read_geometry=False)
        dist = df["Distance"].to_numpy(dtype=np.float64)
        td = df["time_diff"].to_numpy(dtype=np.int64)
        diff = df["DiffATL06"].to_numpy(dtype=np.float64)

        mask = (dist <= DISTANCE_MAX) & (td <= TIME_DIFF_MAX)
        n = int(mask.sum())
        out_path = os.path.join(DST_DIR, os.path.basename(f))
        write_gpkg(df.iloc[mask].copy(), out_path)

        summary[q] = summary_stats(dist[mask], td[mask], diff[mask])
        log(f"  保留: {n:,} 点 (time_diff=0: {summary[q]['time_diff_0']:,}, "
            f"time_diff=1: {summary[q]['time_diff_1']:,})  ({time.time()-t0:.1f}s)")
        del df, dist, td, diff

    # ========== 分季度统计表 ==========
    quarters = sorted(summary.keys())
    headers = [
        "Quarter", "Distance_threshold_m", "Time_diff_threshold_days",
        "Count", "time_diff_0_count", "time_diff_1_count",
        "Distance_min_m", "Distance_mean_m", "Distance_max_m",
        "DiffATL06_min_m", "DiffATL06_mean_m", "DiffATL06_median_m",
        "DiffATL06_max_m", "DiffATL06_std_m", "MAE_m", "RMSE_m",
    ]
    num_fmt = {4: "#,##0", 5: "#,##0", 6: "#,##0"}
    for i in range(7, 17):
        num_fmt[i] = "0.000"

    wb = Workbook()
    ws = wb.active
    ws.title = "Quarterly"
    style_header(ws, headers)
    for r, q in enumerate(quarters, start=2):
        s = summary[q]
        row_vals = [
            q, DISTANCE_MAX, TIME_DIFF_MAX,
            s["Count"], s["time_diff_0"], s["time_diff_1"],
            s["Dist_min"], s["Dist_mean"], s["Dist_max"],
            s["Diff_min"], s["Diff_mean"], s["Diff_median"],
            s["Diff_max"], s["Diff_std"], s["MAE"], s["RMSE"],
        ]
        for c, v in enumerate(row_vals, start=1):
            write_value(ws, r, c, v, num_fmt.get(c, "General"))
    for col, w in zip("ABCDEFGHIJKLMNOP",
                      [9, 20, 21, 12, 16, 16, 15, 15, 15,
                       15, 15, 17, 15, 15, 13, 13]):
        ws.column_dimensions[col].width = w
    ws.freeze_panes = "A2"
    out = os.path.join(DST_DIR, "Statistics_10m_1day.xlsx")
    wb.save(out)
    log(f"\n统计表: {out}")

    log("\n" + "=" * 64)
    log("全部完成！")


if __name__ == "__main__":
    main()
