# -*- coding: utf-8 -*-
"""
点云穿透性分析：合并 12 季度图层 / 导出属性表 / 绘制箱线图与柱状图
================================================================================
输入：10m_±1day_PIXC 下的 12 个季度 gpkg
输出（同目录）：
  - Barnes_PIXC.gpkg            12 个图层（每季度一个）
  - Barnes_PIXC.xlsx            12 个标签页（每季度全部属性字段）
  - Bias_Boxplot_12Q_violin.png 12 季度 Bias(DiffATL06) 小提琴 + 箱线图
  - Count_Bar_12Q.png           12 季度点云数量柱状图

说明：与参考文件夹 Penetration_analysis\\10Distance_1timediff 保持一致，
      绘图排除稀疏季度 2023Q3。
"""

import os
import re
import glob
import time

import numpy as np
import pandas as pd
import pyogrio

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import warnings
warnings.filterwarnings("ignore")


ROOT = r"G:\20260710Test\Barnes\Extract_output\PIXC3\DEM_output\PIXC_analysis_v2\10m_±1day_PIXC"
EXCLUDE_QUARTERS = ["2023Q3"]   # 排除稀疏季度，与参考一致


def log(msg):
    print(msg, flush=True)


def parse_quarter(fname):
    m = re.search(r"(\d{4})Q([1-4])", fname)
    return f"{m.group(1)}Q{m.group(2)}" if m else None


def remove_stale(path):
    for stale in (path, path + "-journal", path + "-wal", path + "-shm",
                  path + ".tmp_rtree_pixc_points.db"):
        if os.path.exists(stale):
            os.remove(stale)


def _setup_font():
    import matplotlib.font_manager as fm
    available = {f.name for f in fm.fontManager.ttflist}
    sans = next((f for f in ["Arial", "Helvetica", "DejaVu Sans"] if f in available),
                "DejaVu Sans")
    plt.rcParams["font.sans-serif"] = [sans]
    plt.rcParams["mathtext.fontset"] = "stix"
    plt.rcParams["axes.unicode_minus"] = False
    plt.rcParams["font.size"] = 11


def merge_folder():
    merged = os.path.join(ROOT, "Barnes_PIXC.gpkg")
    remove_stale(merged)
    files = [
        f for f in glob.glob(os.path.join(ROOT, "*.gpkg"))
        if os.path.basename(f) != "Barnes_PIXC.gpkg"
        and parse_quarter(os.path.basename(f))
    ]
    files = sorted(files, key=lambda f: parse_quarter(os.path.basename(f)))
    for i, f in enumerate(files):
        q = parse_quarter(os.path.basename(f))
        gdf = pyogrio.read_dataframe(f)
        pyogrio.write_dataframe(gdf, merged, layer=q, driver="GPKG", append=(i > 0))
    return merged, len(files)


def write_xlsx(merged):
    xlsx = os.path.join(ROOT, "Barnes_PIXC.xlsx")
    layers = sorted([name for name, _geom in pyogrio.list_layers(merged)])
    with pd.ExcelWriter(xlsx, engine="openpyxl") as writer:
        for q in layers:
            df = pyogrio.read_dataframe(merged, layer=q, read_geometry=False)
            df.to_excel(writer, sheet_name=q, index=False)
    return xlsx, layers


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


def plot_boxplot(xlsx):
    sheets = pd.read_excel(xlsx, sheet_name=None)
    quarters = sorted(sheets.keys())
    data_list = [sheets[q]["DiffATL06"].dropna().values for q in quarters]
    labels = list(quarters)
    ns = [len(d) for d in data_list]
    means = [np.mean(d) if len(d) else np.nan for d in data_list]

    if EXCLUDE_QUARTERS:
        keep = [q not in EXCLUDE_QUARTERS for q in labels]
        labels = [l for l, k in zip(labels, keep) if k]
        data_list = [d for d, k in zip(data_list, keep) if k]
        ns = [n for n, k in zip(ns, keep) if k]
        means = [m for m, k in zip(means, keep) if k]

    _setup_font()
    fig, ax = plt.subplots(figsize=(12, 5))
    positions = np.arange(len(labels))

    # 灰色小提琴体
    for i, d in enumerate(data_list):
        parts = ax.violinplot(d, positions=[positions[i]], widths=0.65,
                              showmeans=False, showmedians=False,
                              showextrema=False, bw_method=0.15, points=200)
        for pc in parts["bodies"]:
            pc.set_facecolor("#C8C8C8")
            pc.set_edgecolor("black")
            pc.set_linewidth(1.5)
            pc.set_alpha(0.85)

    # 内部窄 IQR 黑箱 + 白中位线 + 须线
    HW, CAP = 0.06, 0.02
    for i, d in enumerate(data_list):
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
                    color="#222222", linewidth=1.3,
                    solid_capstyle="butt", zorder=4)

    # 均值标记
    for i, m in enumerate(means):
        ax.scatter(i, m, marker="o", s=72, color="#D55E00",
                   edgecolors="white", linewidths=0.8, zorder=5)

    ax.axhline(y=0, color="black", linestyle="--", linewidth=1.5, alpha=0.7, zorder=1)

    for i, n_count in enumerate(ns):
        ax.annotate(f"n={n_count}", xy=(i, ax.get_ylim()[0]),
                    ha="center", va="top", fontsize=6, color="#555555",
                    xytext=(0, -6), textcoords="offset points")

    ax.set_ylabel("Bias (m)", fontsize=23)
    ax.tick_params(axis="y", labelsize=19)
    tick_labels = [q[4:] for q in labels]
    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels(tick_labels, fontsize=20)

    year_ranges = _year_layout(ax, labels, fontsize=20)
    ax.grid(axis="y", linestyle=":", linewidth=0.4, alpha=0.6, zorder=0)
    ax.set_axisbelow(True)
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_color("black")
        spine.set_linewidth(2)

    ymin, ymax = ax.get_ylim()
    ax.set_ylim(max(ymin, -1.2), min(ymax, 0.7))
    y_top = ax.get_ylim()[1]
    for year, (s, e) in year_ranges.items():
        ax.text((s + e) / 2, y_top - 0.08, str(year), ha="center", va="top",
                fontsize=20, fontweight="bold", color="#333333", zorder=6)

    plt.tight_layout()
    out_png = os.path.join(ROOT, "Bias_Boxplot_12Q_violin.png")
    fig.savefig(out_png, dpi=300, bbox_inches="tight", pad_inches=0.15)
    plt.close(fig)
    return out_png


def plot_count_bar(xlsx):
    sheets = pd.read_excel(xlsx, sheet_name=None, usecols=["DiffATL06"])
    quarters = sorted(sheets.keys())
    labels = []
    counts = []
    for q in quarters:
        if q in EXCLUDE_QUARTERS:
            continue
        labels.append(q)
        counts.append(int(sheets[q]["DiffATL06"].dropna().size))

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
    tick_labels = [q[4:] for q in labels]
    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels(tick_labels, fontsize=20)

    year_ranges = _year_layout(ax, labels, fontsize=20)
    ax.grid(axis="y", linestyle=":", linewidth=0.4, alpha=0.6, zorder=0)
    ax.set_axisbelow(True)
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_color("black")
        spine.set_linewidth(2)

    ymax = max(counts) if counts else 1
    ax.set_ylim(0, ymax * 1.18)
    y_top = ax.get_ylim()[1]
    for year, (s, e) in year_ranges.items():
        ax.text((s + e) / 2, y_top * 0.97, str(year), ha="center", va="top",
                fontsize=20, fontweight="bold", color="#333333", zorder=6)

    plt.tight_layout()
    out_png = os.path.join(ROOT, "Count_Bar_12Q.png")
    fig.savefig(out_png, dpi=300, bbox_inches="tight", pad_inches=0.15)
    plt.close(fig)
    return out_png, len(labels), int(sum(counts))


def main():
    log("=" * 64)
    log("合并图层 / 导出属性表 / 绘制穿透性分析图")
    log("=" * 64)
    t0 = time.time()

    merged, n_files = merge_folder()
    log(f"合并: {n_files} 个图层 -> {os.path.basename(merged)}")

    xlsx, layers = write_xlsx(merged)
    log(f"属性表: {len(layers)} 个标签页 -> {os.path.basename(xlsx)}")

    png1 = plot_boxplot(xlsx)
    log(f"箱线图: {os.path.basename(png1)}")

    png2, n_q, n_total = plot_count_bar(xlsx)
    log(f"柱状图: {os.path.basename(png2)} ({n_q} 个季度, 总 {n_total:,} 点)")

    log(f"\n全部完成！总耗时 {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
