# -*- coding: utf-8 -*-
"""
点云穿透性分析：多种 DiffATL06 异常值剔除方法对比
================================================================================
输入：10m_±1day_PIXC 根目录下 12 个季度点云（未做异常值剔除）
方法（按季度独立处理）：
  - Median_MAD3      中位数 ± 3*1.4826*MAD（稳健）
  - IQR_3            Tukey 围栏 Q1-3*IQR ~ Q3+3*IQR
  - Percentile_1_99  百分位截断 [P1, P99]
  - Absolute_2m      物理绝对阈值 |DiffATL06| <= 2 m
  - Sigma3           经典 3 倍标准差（对照）
  - Sigma1           经典 1 倍标准差（对照）

每种方法输出到同名子文件夹：
  - 12 个季度剔除后点云 Barnes_PIXC_YYYYQX.gpkg
  - Statistics_<method>.xlsx（分季度统计表）
  - Bias_Boxplot_12Q_violin.png、Count_Bar_12Q.png
并在根目录生成 Outlier_Methods_Comparison.xlsx（全方法对比）。
"""

import os
import re
import glob
import time

import numpy as np
import pandas as pd
import geopandas as gpd
import pyogrio
from openpyxl import Workbook
from openpyxl.styles import PatternFill, Border, Side, Font, Alignment

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import warnings
warnings.filterwarnings("ignore")


BASE = r"G:\20260710Test\Barnes\Extract_output\PIXC3\DEM_output\PIXC_analysis_v2\10m_±1day_PIXC"
CRS = "EPSG:4326"
EXCLUDE_QUARTERS = ["2023Q3"]   # 绘图排除稀疏季度

METHODS = {
    "Median_MAD3": ("median_mad", dict(k=3.0)),
    "IQR_3": ("iqr", dict(k=3.0)),
    "Percentile_1_99": ("percentile", dict(lo=1.0, hi=99.0)),
    "Absolute_2m": ("absolute", dict(thr=2.0)),
    "Sigma3": ("sigma", dict(k=3.0)),
    "Sigma1": ("sigma", dict(k=1.0)),
}


def log(msg):
    print(msg, flush=True)


def parse_quarter(fname):
    m = re.search(r"(\d{4})Q([1-4])", fname)
    return f"{m.group(1)}Q{m.group(2)}" if m else None


def outlier_mask(diff, method, params):
    """返回布尔数组：True 表示保留。"""
    if len(diff) == 0:
        return np.zeros(0, dtype=bool)
    if method == "sigma":
        m = np.mean(diff)
        s = np.std(diff)
        if s == 0:
            return np.ones(len(diff), dtype=bool)
        return np.abs(diff - m) <= params["k"] * s
    if method == "median_mad":
        med = np.median(diff)
        mad = np.median(np.abs(diff - med))
        if mad == 0:
            mad = np.std(diff)
        if mad == 0:
            return np.ones(len(diff), dtype=bool)
        thresh = params["k"] * 1.4826 * mad
        return np.abs(diff - med) <= thresh
    if method == "iqr":
        q1, q3 = np.percentile(diff, [25, 75])
        iqr = q3 - q1
        if iqr == 0:
            return np.ones(len(diff), dtype=bool)
        lo = q1 - params["k"] * iqr
        hi = q3 + params["k"] * iqr
        return (diff >= lo) & (diff <= hi)
    if method == "percentile":
        lo = np.percentile(diff, params["lo"])
        hi = np.percentile(diff, params["hi"])
        return (diff >= lo) & (diff <= hi)
    if method == "absolute":
        return np.abs(diff) <= params["thr"]
    raise ValueError(f"未知方法: {method}")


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


def quarter_stats(diff, td, total):
    n = len(diff)
    if n == 0:
        return {
            "Total": total, "Removed": total, "Kept": 0,
            "Diff_min": np.nan, "Diff_mean": np.nan, "Diff_median": np.nan,
            "Diff_max": np.nan, "Diff_std": np.nan,
            "MAE": np.nan, "RMSE": np.nan,
            "time_diff_0": 0, "time_diff_1": 0,
        }
    return {
        "Total": total, "Removed": total - n, "Kept": n,
        "Diff_min": float(diff.min()), "Diff_mean": float(diff.mean()),
        "Diff_median": float(np.median(diff)), "Diff_max": float(diff.max()),
        "Diff_std": float(diff.std()),
        "MAE": float(np.mean(np.abs(diff))),
        "RMSE": float(np.sqrt(np.mean(diff ** 2))),
        "time_diff_0": int((td == 0).sum()), "time_diff_1": int((td == 1).sum()),
    }


# ========== Excel 样式 ==========
HDR_FILL = PatternFill(fill_type="solid", fgColor="2B579A")
HDR_FONT = Font(bold=True, color="FFFFFF", size=11, name="Arial")
ZEBRA_1 = PatternFill(fill_type="solid", fgColor="FFFFFF")
ZEBRA_2 = PatternFill(fill_type="solid", fgColor="F0F4FA")
THIN_BORDER = Border(
    left=Side(style="thin", color="C8D4E4"), right=Side(style="thin", color="C8D4E4"),
    top=Side(style="thin", color="C8D4E4"), bottom=Side(style="thin", color="C8D4E4"))
HDR_BORDER = Border(
    left=Side(style="thin", color="1A3A6E"), right=Side(style="thin", color="1A3A6E"),
    top=Side(style="thin", color="1A3A6E"), bottom=Side(style="medium", color="1A3A6E"))


def style_header(ws, headers):
    for c, h in enumerate(headers, 1):
        cell = ws.cell(1, c, h)
        cell.font = HDR_FONT; cell.fill = HDR_FILL; cell.border = HDR_BORDER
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


# ========== 绘图 ==========
def _setup_font():
    import matplotlib.font_manager as fm
    available = {f.name for f in fm.fontManager.ttflist}
    sans = next((f for f in ["Arial", "Helvetica", "DejaVu Sans"] if f in available),
                "DejaVu Sans")
    plt.rcParams["font.sans-serif"] = [sans]
    plt.rcParams["mathtext.fontset"] = "stix"
    plt.rcParams["axes.unicode_minus"] = False
    plt.rcParams["font.size"] = 11


def _year_layout(ax, labels, fontsize=20):
    prev_year = None
    year_ranges = {}
    for i, q in enumerate(labels):
        year = q[:4]
        if prev_year is not None and year != prev_year:
            ax.axvline(x=i - 0.5, color="black", linestyle="--",
                       linewidth=0.8, alpha=0.5, zorder=2)
        if year not in year_ranges:
            year_ranges[year] = [i, i]
        else:
            year_ranges[year][1] = i
        prev_year = year
    return year_ranges


def plot_boxplot(clean, folder):
    quarters = sorted(clean.keys())
    labels = [q for q in quarters if q not in EXCLUDE_QUARTERS]
    data_list = [clean[q] for q in labels]
    ns = [len(d) for d in data_list]
    means = [np.mean(d) if len(d) else np.nan for d in data_list]

    _setup_font()
    fig, ax = plt.subplots(figsize=(12, 5))
    positions = np.arange(len(labels))
    for i, d in enumerate(data_list):
        if len(d) == 0:
            continue
        parts = ax.violinplot(d, positions=[positions[i]], widths=0.65,
                              showmeans=False, showmedians=False,
                              showextrema=False, bw_method=0.15, points=200)
        for pc in parts["bodies"]:
            pc.set_facecolor("#C8C8C8"); pc.set_edgecolor("black")
            pc.set_linewidth(1.5); pc.set_alpha(0.85)

    HW, CAP = 0.06, 0.02
    for i, d in enumerate(data_list):
        if len(d) == 0:
            continue
        vmin, q1, med, q3, vmax = np.percentile(d, [0, 25, 50, 75, 100])
        x = positions[i]
        ax.fill_between([x - HW, x + HW], q1, q3, color="black",
                        edgecolor="#222222", linewidth=0.6, alpha=0.75, zorder=3)
        ax.plot([x - HW * 1.5, x + HW * 1.5], [med, med], color="white",
                linewidth=1.5, solid_capstyle="butt", zorder=5)
        for y_box, y_end in ((q1, vmin), (q3, vmax)):
            ax.plot([x, x], [y_box, y_end], color="#222222",
                    linewidth=1.3, solid_capstyle="butt", zorder=4)
        for y_val in (vmin, vmax):
            ax.plot([x - HW - CAP, x + HW + CAP], [y_val, y_val],
                    color="#222222", linewidth=1.3, solid_capstyle="butt", zorder=4)

    for i, m in enumerate(means):
        if not np.isnan(m):
            ax.scatter(i, m, marker="o", s=72, color="#D55E00",
                       edgecolors="white", linewidths=0.8, zorder=5)

    ax.axhline(y=0, color="black", linestyle="--", linewidth=1.5, alpha=0.7, zorder=1)
    for i, n_count in enumerate(ns):
        if n_count > 0:
            ax.annotate(f"n={n_count}", xy=(i, ax.get_ylim()[0]),
                        ha="center", va="top", fontsize=6, color="#555555",
                        xytext=(0, -6), textcoords="offset points")
    ax.set_ylabel("Bias (m)", fontsize=23)
    ax.tick_params(axis="y", labelsize=19)
    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels([q[4:] for q in labels], fontsize=20)
    year_ranges = _year_layout(ax, labels, fontsize=20)
    ax.grid(axis="y", linestyle=":", linewidth=0.4, alpha=0.6, zorder=0)
    ax.set_axisbelow(True)
    for spine in ax.spines.values():
        spine.set_visible(True); spine.set_color("black"); spine.set_linewidth(2)
    ymin, ymax = ax.get_ylim()
    ax.set_ylim(max(ymin, -1.2), min(ymax, 0.7))
    y_top = ax.get_ylim()[1]
    for year, (s, e) in year_ranges.items():
        ax.text((s + e) / 2, y_top - 0.08, str(year), ha="center", va="top",
                fontsize=20, fontweight="bold", color="#333333", zorder=6)
    plt.tight_layout()
    out_png = os.path.join(folder, "Bias_Boxplot_12Q_violin.png")
    fig.savefig(out_png, dpi=300, bbox_inches="tight", pad_inches=0.15)
    plt.close(fig)


def plot_count_bar(clean, folder):
    quarters = sorted(clean.keys())
    labels = [q for q in quarters if q not in EXCLUDE_QUARTERS]
    counts = [len(clean[q]) for q in labels]

    _setup_font()
    fig, ax = plt.subplots(figsize=(12, 5))
    positions = np.arange(len(labels))
    ax.bar(positions, counts, width=0.58, color="#C8C8C8",
           edgecolor="black", linewidth=1.2, zorder=3)
    for i, c in enumerate(counts):
        ax.annotate(f"{c:,}", xy=(i, c), ha="center", va="bottom",
                    fontsize=14, color="black", xytext=(0, 2),
                    textcoords="offset points", zorder=5)
    ax.set_ylabel("Count", fontsize=23)
    ax.tick_params(axis="y", labelsize=19)
    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels([q[4:] for q in labels], fontsize=20)
    year_ranges = _year_layout(ax, labels, fontsize=20)
    ax.grid(axis="y", linestyle=":", linewidth=0.4, alpha=0.6, zorder=0)
    ax.set_axisbelow(True)
    for spine in ax.spines.values():
        spine.set_visible(True); spine.set_color("black"); spine.set_linewidth(2)
    ymax = max(counts) if counts else 1
    ax.set_ylim(0, ymax * 1.18)
    y_top = ax.get_ylim()[1]
    for year, (s, e) in year_ranges.items():
        ax.text((s + e) / 2, y_top * 0.97, str(year), ha="center", va="top",
                fontsize=20, fontweight="bold", color="#333333", zorder=6)
    plt.tight_layout()
    out_png = os.path.join(folder, "Count_Bar_12Q.png")
    fig.savefig(out_png, dpi=300, bbox_inches="tight", pad_inches=0.15)
    plt.close(fig)


def main():
    log("=" * 64)
    log("DiffATL06 异常值剔除方法对比")
    log("=" * 64)

    files = sorted(glob.glob(os.path.join(BASE, "*.gpkg")))
    files = [f for f in files if parse_quarter(os.path.basename(f))]
    quarters = sorted(parse_quarter(os.path.basename(f)) for f in files)
    log(f"输入季度文件: {len(files)} 个")

    # 一次读入基础数据（内存中处理，避免重复 IO）
    base = {}
    for f in files:
        q = parse_quarter(os.path.basename(f))
        df = pyogrio.read_dataframe(f, read_geometry=False)
        base[q] = df
        log(f"  读取 {q}: {len(df):,} 点")

    comparison_rows = []
    for method_name, (method, params) in METHODS.items():
        folder = os.path.join(BASE, method_name)
        os.makedirs(folder, exist_ok=True)
        t0 = time.time()
        clean = {}
        stats = {}
        log(f"\n[{method_name}] ...")

        for q in quarters:
            df = base[q]
            diff = df["DiffATL06"].to_numpy(dtype=np.float64)
            td = df["time_diff"].to_numpy(dtype=np.int64)
            total = len(df)
            mask = outlier_mask(diff, method, params)
            out_path = os.path.join(folder, f"Barnes_PIXC_{q}.gpkg")
            write_gpkg(df.iloc[mask].copy(), out_path)
            clean[q] = diff[mask]
            stats[q] = quarter_stats(diff[mask], td[mask], total)
            comparison_rows.append([
                method_name, q, total, stats[q]["Removed"], stats[q]["Kept"],
                stats[q]["Diff_mean"], stats[q]["MAE"], stats[q]["RMSE"],
            ])
            log(f"    {q}: 总 {total:,} -> 剔除 {stats[q]['Removed']:,} -> 保留 {stats[q]['Kept']:,}, "
                f"Bias={stats[q]['Diff_mean']:.3f}, MAE={stats[q]['MAE']:.3f}, RMSE={stats[q]['RMSE']:.3f}")

        # 分季度统计表
        headers = ["Quarter", "Method", "Total_points", "Removed", "Kept",
                   "DiffATL06_min_m", "DiffATL06_mean_m", "DiffATL06_median_m",
                   "DiffATL06_max_m", "DiffATL06_std_m", "MAE_m", "RMSE_m"]
        wb = Workbook()
        ws = wb.active
        ws.title = "Quarterly"
        style_header(ws, headers)
        for r, q in enumerate(quarters, start=2):
            s = stats[q]
            vals = [q, method_name, s["Total"], s["Removed"], s["Kept"],
                    s["Diff_min"], s["Diff_mean"], s["Diff_median"],
                    s["Diff_max"], s["Diff_std"], s["MAE"], s["RMSE"]]
            fmt = {3: "#,##0", 4: "#,##0", 5: "#,##0"}
            for i in range(6, 13):
                fmt[i] = "0.000"
            for c, v in enumerate(vals, start=1):
                write_value(ws, r, c, v, fmt.get(c, "General"))
        for col, w in zip("ABCDEFGHIJKL", [9, 16, 12, 10, 10, 14, 15, 16, 14, 14, 12, 12]):
            ws.column_dimensions[col].width = w
        ws.freeze_panes = "A2"
        out_xlsx = os.path.join(folder, f"Statistics_{method_name}.xlsx")
        wb.save(out_xlsx)

        plot_boxplot(clean, folder)
        plot_count_bar(clean, folder)
        log(f"  -> {folder} ({time.time()-t0:.1f}s)")

    # ========== 根目录全方法对比表 ==========
    cmp_headers = ["Method", "Quarter", "Total_points", "Removed", "Kept",
                   "Bias_m", "MAE_m", "RMSE_m"]
    wb2 = Workbook()
    ws2 = wb2.active
    ws2.title = "By_Quarter"
    style_header(ws2, cmp_headers)
    for r, row in enumerate(comparison_rows, start=2):
        fmt = {3: "#,##0", 4: "#,##0", 5: "#,##0", 6: "0.000", 7: "0.000", 8: "0.000"}
        for c, v in enumerate(row, start=1):
            write_value(ws2, r, c, v, fmt.get(c, "General"))
    for col, w in zip("ABCDEFGH", [16, 9, 12, 10, 10, 10, 10, 10]):
        ws2.column_dimensions[col].width = w
    ws2.freeze_panes = "A2"

    out_cmp = os.path.join(BASE, "Outlier_Methods_Comparison.xlsx")
    wb2.save(out_cmp)
    log(f"\n对比表: {out_cmp}")
    log("\n" + "=" * 64)
    log("全部完成！")


if __name__ == "__main__":
    main()
