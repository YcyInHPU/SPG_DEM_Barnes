# -*- coding: utf-8 -*-
'''
=============================================================================
  Fig7  SPG DEM vs ATL11: CommonPixel 区域 vs 整个 Barnes 冰川
=============================================================================
  运行环境: Test1 (rasterio / pandas / matplotlib / openpyxl)
    D:\\software\\Anaconda\\envs\\Test1\\python.exe

  三条线 (均带 ±1 Std 误差带):
    - SPG DEM                  : 全部 CommonPixel 像元
    - ATL11 (CommonPixel)      : 781/789/842/850 四条 RGT, 与 CommonPixel 相交
    - ATL11 (whole glacier)    : 同样 4 条 RGT 和同一套 QC, 仅用 Barnes 冰帽边界约束

  输出:
    Fig7_timeseries_spg_atl11_common_vs_whole.png
    Fig7_series_statistics.xlsx / .csv
=============================================================================
'''

import os
import io
import sys
import warnings

import numpy as np
import pandas as pd
import rasterio
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.lines as mlines
import matplotlib.patches as mpatches
from matplotlib.ticker import AutoMinorLocator

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
warnings.filterwarnings('ignore')

ROOT = r"D:\Projects\20260123SWOT_Greenland\20260728变化分析"
OUT_DIR = os.path.join(ROOT, "ATL11", "Test20261109")
COMMON_DIR = os.path.join(ROOT, "Quarterly_10mDiff", "CommonPixels")
COMMON_CSV = os.path.join(OUT_DIR, "atl11_line_points.csv")
WHOLE_CSV = os.path.join(OUT_DIR, "atl11_wholeglacier_line_points.csv")

QUARTERS = ["2023Q4", "2024Q1", "2024Q2", "2024Q3", "2024Q4",
            "2025Q1", "2025Q2", "2025Q3", "2025Q4", "2026Q1", "2026Q2"]

C_SPG = "#0072B2"
C_COMMON = "#D55E00"
C_WHOLE = "#009E73"


def read_raster(path):
    with rasterio.open(path) as src:
        arr = src.read(1).astype(np.float32)
        arr[arr < -9990] = np.nan
    return arr


def setup_style():
    plt.rcParams.update({
        'font.family': 'serif',
        'font.serif': ['Times New Roman', 'Liberation Serif', 'DejaVu Serif'],
        'font.size': 8, 'axes.titlesize': 10, 'axes.labelsize': 11,
        'xtick.labelsize': 10, 'ytick.labelsize': 10, 'legend.fontsize': 8,
        'figure.dpi': 150, 'savefig.dpi': 300, 'savefig.bbox': 'tight',
        'savefig.pad_inches': 0.08, 'axes.linewidth': 0.7,
        'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
        'xtick.major.size': 3.5, 'ytick.major.size': 3.5,
        'xtick.minor.width': 0.4, 'ytick.minor.width': 0.4,
        'xtick.minor.size': 2.0, 'ytick.minor.size': 2.0,
        'lines.linewidth': 1.2, 'lines.markersize': 4.0,
        'text.usetex': False,
    })


def group_atl11(path):
    df = pd.read_csv(path, encoding="utf-8")
    g = df.groupby("quarter").agg(
        mean=("dh_atl11", "mean"),
        std=("dh_atl11", lambda s: s.std(ddof=1)),
        n=("dh_atl11", "size"),
    ).reindex(QUARTERS).reset_index().rename(columns={"quarter": "period"})
    return g


def compute_spg():
    ref = read_raster(os.path.join(COMMON_DIR, "2023Q4_DEM_30m.tif"))
    rows = []
    for q in QUARTERS:
        dem = read_raster(os.path.join(COMMON_DIR, q + "_DEM_30m.tif"))
        m = np.isfinite(dem) & np.isfinite(ref)
        dh = dem[m] - ref[m]
        rows.append({
            "period": q,
            "mean": float(np.mean(dh)),
            "std": float(np.std(dh, ddof=1)),
            "n": int(m.sum()),
        })
    return pd.DataFrame(rows)


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    spg = compute_spg().rename(columns={"mean": "spg_mean", "std": "spg_std", "n": "n_spg"})
    common = group_atl11(COMMON_CSV).rename(columns={
        "mean": "common_mean", "std": "common_std", "n": "n_common"})
    whole = group_atl11(WHOLE_CSV).rename(columns={
        "mean": "whole_mean", "std": "whole_std", "n": "n_whole"})

    df = spg.merge(common, on="period", how="left").merge(whole, on="period", how="left")
    df["whole_minus_common"] = df["whole_mean"] - df["common_mean"]

    n = len(QUARTERS)
    x = np.arange(n)
    y_s = df["spg_mean"].to_numpy(float)
    s_s = df["spg_std"].to_numpy(float)
    y_c = df["common_mean"].to_numpy(float)
    s_c = df["common_std"].to_numpy(float)
    y_w = df["whole_mean"].to_numpy(float)
    s_w = df["whole_std"].to_numpy(float)

    setup_style()
    fig, ax = plt.subplots(figsize=(14 / 2.54, 7 / 2.54))
    for spine in ax.spines.values():
        spine.set_linewidth(1)

    ax.plot(x, y_s, color=C_SPG, linewidth=1.6, marker='o', markersize=3.5,
            markerfacecolor='white', markeredgecolor=C_SPG, markeredgewidth=1.0,
            zorder=6)
    ax.fill_between(x, y_s - s_s, y_s + s_s, color=C_SPG, alpha=0.14, zorder=3)

    valid_c = np.isfinite(y_c)
    ax.plot(x[valid_c], y_c[valid_c], color=C_COMMON, linewidth=1.6, marker='^',
            markersize=4.0, markerfacecolor='white', markeredgecolor=C_COMMON,
            markeredgewidth=1.0, zorder=6)
    ax.fill_between(x[valid_c], (y_c - s_c)[valid_c], (y_c + s_c)[valid_c],
                    color=C_COMMON, alpha=0.14, zorder=3)

    valid_w = np.isfinite(y_w)
    ax.plot(x[valid_w], y_w[valid_w], color=C_WHOLE, linewidth=1.6, marker='s',
            markersize=3.5, markerfacecolor='white', markeredgecolor=C_WHOLE,
            markeredgewidth=1.0, zorder=6)
    ax.fill_between(x[valid_w], (y_w - s_w)[valid_w], (y_w + s_w)[valid_w],
                    color=C_WHOLE, alpha=0.14, zorder=3)

    ax.axhline(0, color='#888888', linestyle='--', linewidth=0.7, alpha=0.6)
    ax.set_xticks(x)
    ax.set_xlim(-0.5, n - 0.5)
    ax.set_xticklabels(['Q' + q[-1] for q in QUARTERS], fontsize=10)

    years = sorted(set(q[:4] for q in QUARTERS))
    ypos = {}
    for i, q in enumerate(QUARTERS):
        ypos.setdefault(q[:4], []).append(i)
    for yr in years[:-1]:
        idx = max(ypos[yr])
        ax.axvline(x=idx + 0.5, color='#999999', linestyle='--', linewidth=0.5,
                   alpha=0.6, zorder=0)
    for yr in years:
        idxs = ypos[yr]
        center = (min(idxs) + max(idxs)) / 2
        ax.text(center, 0.94, yr, transform=ax.get_xaxis_transform(), fontsize=9,
                ha='center', va='top', color='#444444', fontweight='bold')

    lo = float(np.nanmin(np.concatenate([y_s - s_s, y_c - s_c, y_w - s_w])))
    hi = float(np.nanmax(np.concatenate([y_s + s_s, y_c + s_c, y_w + s_w])))
    ax.set_ylim(lo * 1.05 if lo < 0 else -0.5, hi * 1.05 if hi > 0 else 0.5)
    ax.set_xlabel('Quarterly', fontsize=11, labelpad=2)
    ax.set_ylabel('Elevation Change (m)', fontsize=11, labelpad=2)

    handles = [
        mlines.Line2D([], [], color=C_SPG, linewidth=1.6, marker='o',
                      markersize=3.5, markerfacecolor='white',
                      markeredgecolor=C_SPG, markeredgewidth=1.0,
                      label='SPG DEM'),
        mlines.Line2D([], [], color=C_COMMON, linewidth=1.6, marker='^',
                      markersize=4.0, markerfacecolor='white',
                      markeredgecolor=C_COMMON, markeredgewidth=1.0,
                      label='ATL11 (CommonPixel)'),
        mlines.Line2D([], [], color=C_WHOLE, linewidth=1.6, marker='s',
                      markersize=3.5, markerfacecolor='white',
                      markeredgecolor=C_WHOLE, markeredgewidth=1.0,
                      label='ATL11 (whole glacier)'),
        mpatches.Patch(color='#808080', alpha=0.35, label='\u00b11 Std'),
    ]
    ax.legend(handles=handles, fontsize=8, loc='lower left', frameon=True,
              edgecolor='#cccccc', ncol=2, columnspacing=0.8, handlelength=1.6)
    ax.yaxis.set_minor_locator(AutoMinorLocator(2))
    ax.tick_params(direction='in', pad=1.5, which='both')
    fig.tight_layout()

    fp = os.path.join(OUT_DIR, "Fig7_timeseries_spg_atl11_common_vs_whole.png")
    fig.savefig(fp, dpi=300)
    plt.close(fig)
    print("  ->", fp)

    xlsx = os.path.join(OUT_DIR, "Fig7_series_statistics.xlsx")
    csv = os.path.join(OUT_DIR, "Fig7_series_statistics.csv")
    df.to_csv(csv, index=False, encoding="utf-8")
    with pd.ExcelWriter(xlsx, engine="openpyxl") as w:
        df.to_excel(w, sheet_name="series", index=False)
    print("  ->", csv)
    print("  ->", xlsx)

    print("\nFig7 series:")
    print(df.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
