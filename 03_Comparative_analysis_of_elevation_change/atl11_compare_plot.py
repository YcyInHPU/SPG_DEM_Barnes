# -*- coding: utf-8 -*-
'''
=============================================================================
  ATL11 vs SPG DEM 统一对比: 散点图 + 折线图
=============================================================================
  运行环境: Test1 (rasterio + pandas + matplotlib + openpyxl)
    D:\\software\\Anaconda\\envs\\Test1\\python.exe

  输入:
    atl11_scatter_points.csv  (atl11_extract_commonpixel.py 生成)
    atl11_line_points.csv
    rgt_intersection_summary.csv
    Quarterly_10mDiff/CommonPixels/{Q}_DEM_30m.tif

  输出:
    Fig1_ATL11_vs_SPG_quarter_change.png
    Fig2_ATL11_vs_SPG_RGT_period.png
    Fig3_timeseries_spg_atl11.png
    ATL11_SPG_comparison_statistics.xlsx / .csv
    comparison_old_vs_new.csv
=============================================================================
'''

import os
import io
import sys
import warnings

import numpy as np
import pandas as pd
import rasterio
from scipy.stats import linregress
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.lines as mlines
import matplotlib.patches as mpatches
import matplotlib.ticker as mticker
from matplotlib.ticker import AutoMinorLocator

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
warnings.filterwarnings('ignore')

ROOT = r"D:\Projects\20260123SWOT_Greenland\20260728变化分析"
OUT_DIR = os.path.join(ROOT, "ATL11", "Test20261109")
COMMON_DIR = os.path.join(ROOT, "Quarterly_10mDiff", "CommonPixels")
SCATTER_CSV = os.path.join(OUT_DIR, "atl11_scatter_points.csv")
LINE_CSV = os.path.join(OUT_DIR, "atl11_line_points.csv")
RGT_SUMMARY_CSV = os.path.join(OUT_DIR, "rgt_intersection_summary.csv")
OLD_RGT_CSV = os.path.join(ROOT, "ATL11", "ExtractOutput", "04Test2", "05_RGT_period_summary_statistics.csv")
OLD_PERIOD_CSV = os.path.join(ROOT, "ATL11", "ExtractOutput", "04Test2", "04_multi_track_summary_statistics.csv")

QUARTERS = ["2023Q4", "2024Q1", "2024Q2", "2024Q3", "2024Q4",
            "2025Q1", "2025Q2", "2025Q3", "2025Q4", "2026Q1", "2026Q2"]
PERIODS = ["%s-%s" % (QUARTERS[i], QUARTERS[i + 1]) for i in range(len(QUARTERS) - 1)]
MIN_N_PLOT = 10

C_SPG = "#0072B2"
C_ATL = "#D55E00"


def read_raster(path):
    with rasterio.open(path) as src:
        arr = src.read(1).astype(np.float32)
        arr[arr < -9990] = np.nan
        tr = src.transform
    return arr, tr


def sample(arr, tr, x, y):
    col = np.floor((x - tr.c) / tr.a).astype(np.int64)
    row = np.floor((tr.f - y) / -tr.e).astype(np.int64)
    nrows, ncols = arr.shape
    ok = (col >= 0) & (col < ncols) & (row >= 0) & (row < nrows)
    out = np.full(len(x), np.nan, dtype=np.float64)
    out[ok] = arr[row[ok], col[ok]]
    return out


def setup_style(serif=True):
    if serif:
        plt.rcParams.update({
            'font.family': 'serif',
            'font.serif': ['Times New Roman', 'Liberation Serif', 'DejaVu Serif'],
        })
    else:
        plt.rcParams.update({
            'font.family': 'sans-serif',
            'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
        })
    plt.rcParams.update({
        'font.size': 8, 'axes.titlesize': 9, 'axes.labelsize': 10,
        'xtick.labelsize': 9, 'ytick.labelsize': 9, 'legend.fontsize': 6.8,
        'figure.dpi': 150, 'savefig.dpi': 600, 'savefig.bbox': 'tight',
        'savefig.pad_inches': 0.05, 'axes.linewidth': 1.0,
        'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
        'xtick.major.size': 3.0, 'ytick.major.size': 3.0,
        'xtick.direction': 'in', 'ytick.direction': 'in',
        'pdf.fonttype': 42, 'ps.fonttype': 42,
    })


def sample_spg(df):
    """在每个 ATL11 点位置采样 SPG 早/晚期 DEM, 得到 SPG dh。"""
    cache = {q: read_raster(os.path.join(COMMON_DIR, q + "_DEM_30m.tif")) for q in QUARTERS}
    spg_dh = np.full(len(df), np.nan, dtype=np.float64)
    for (qe, ql), idx in df.groupby(["q_early", "q_late"]).groups.items():
        sub = df.loc[idx]
        arr_e, tr_e = cache[qe]
        arr_l, tr_l = cache[ql]
        he = sample(arr_e, tr_e, sub["x_3413"].to_numpy(), sub["y_3413"].to_numpy())
        hl = sample(arr_l, tr_l, sub["x_3413"].to_numpy(), sub["y_3413"].to_numpy())
        spg_dh[idx] = hl - he
    df = df.copy()
    df["spg_dh"] = spg_dh
    return df[np.isfinite(df["spg_dh"])].copy()


def summarize(df, keys):
    rows = []
    for key, sub in df.groupby(keys, sort=False):
        if not isinstance(key, tuple):
            key = (key,)
        x = sub["dh_atl11"].to_numpy(dtype=float)
        y = sub["spg_dh"].to_numpy(dtype=float)
        n = len(sub)
        d = y - x
        r = float(np.corrcoef(x, y)[0, 1]) if n > 2 and np.std(x) > 0 and np.std(y) > 0 else np.nan
        rec = {k: v for k, v in zip(keys, key)}
        rec.update({
            "n_points": int(n),
            "ATL11_mean": float(np.mean(x)),
            "ATL11_std": float(np.std(x, ddof=1)) if n > 1 else np.nan,
            "SPG_mean": float(np.mean(y)),
            "SPG_std": float(np.std(y, ddof=1)) if n > 1 else np.nan,
            "bias_SPG_minus_ATL11": float(np.mean(d)),
            "RMSE": float(np.sqrt(np.mean(d * d))),
            "r": r,
            "R2": r * r if np.isfinite(r) else np.nan,
        })
        rows.append(rec)
    return pd.DataFrame(rows)


def quarter_change(period):
    early, late = period.split("-")
    return f"{early[-2:]}→{late[-2:]}"


QUARTER_CHANGE_ORDER = ["Q1→Q2", "Q2→Q3", "Q3→Q4", "Q4→Q1"]


def nice_step(span, target=8):
    if span <= 0:
        return 1.0
    raw = span / target
    mag = 10 ** np.floor(np.log10(raw))
    for m in (1, 2, 5, 10):
        if raw <= m * mag:
            return m * mag
    return 10 * mag


def metric_text(x, y):
    diff = y - x
    bias = float(np.mean(diff))
    rmse = float(np.sqrt(np.mean(diff * diff)))
    r = float(np.corrcoef(x, y)[0, 1]) if len(x) > 1 else np.nan
    r2 = r * r if np.isfinite(r) else np.nan
    return ("$N = %d$ (groups)\n$R^2 = %.2f$\n$Bias = %+.2f$ m\n$RMSE = %.2f$ m"
            % (len(x), r2, bias, rmse))


def group_mean_plot(stats, color_col, order, out_name):
    """与 04Test2 旧图一致: 每个 RGT×period 组合一个均值点 + x/y 误差棒。"""
    setup_style(serif=True)
    plt.rcParams.update({
        'axes.labelsize': 10, 'xtick.labelsize': 10, 'ytick.labelsize': 10,
        'legend.fontsize': 8, 'savefig.pad_inches': 0.03,
    })
    fig, ax = plt.subplots(figsize=(8.8 / 2.54, 7.5 / 2.54), dpi=150)
    # 与 04Test2 旧图完全一致的取色方式
    palette = plt.cm.tab10(np.linspace(0, 1, len(order)))
    colors = {k: c for k, c in zip(order, palette)}

    for k in order:
        sub = stats[stats[color_col] == k]
        if sub.empty:
            continue
        ax.errorbar(
            sub["ATL11_mean"], sub["SPG_mean"],
            xerr=sub["ATL11_std"], yerr=sub["SPG_std"],
            fmt="o", color=colors[k], ecolor="#AAAAAA",
            elinewidth=0.8, capsize=1.8, markersize=4,
            markeredgecolor="black", markeredgewidth=0.4,
            label=("RGT %s" % k if color_col == "RGT" else str(k)),
            zorder=5,
        )

    x = stats["ATL11_mean"].to_numpy(dtype=float)
    y = stats["SPG_mean"].to_numpy(dtype=float)
    lo = min(np.nanmin(x), np.nanmin(y))
    hi = max(np.nanmax(x), np.nanmax(y))
    pad = (hi - lo) * 0.10 if hi > lo else 0.1
    lo -= pad
    hi += pad
    lim = max(abs(lo), abs(hi))
    lo, hi = -lim, lim

    ax.plot([lo, hi], [lo, hi], color="#D55E00", linestyle="--",
            linewidth=0.9, label="1:1 line", zorder=2)
    ax.axhline(0, color="#AAAAAA", linewidth=0.5, linestyle=":")
    ax.axvline(0, color="#AAAAAA", linewidth=0.5, linestyle=":")
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_aspect("equal", adjustable="box")
    step = nice_step(hi - lo)
    ax.xaxis.set_major_locator(mticker.MultipleLocator(step))
    ax.yaxis.set_major_locator(mticker.MultipleLocator(step))
    ax.text(0.03, 0.97, metric_text(x, y), transform=ax.transAxes,
            va="top", ha="left", fontsize=8, family="serif",
            bbox=dict(boxstyle="round,pad=0.35", facecolor="white",
                      edgecolor="#888888", alpha=0.9))
    ax.set_xlabel("ICESat-2 ATL11 Elevation Change (m)", labelpad=2)
    ax.set_ylabel("SPG DEM Elevation Change (m)", labelpad=2)
    ax.grid(True, color="#EEEEEE", linewidth=0.5, zorder=0)
    ax.legend(loc="lower right", frameon=True, edgecolor="#CCCCCC", fontsize=7)
    fig.tight_layout()

    fp = os.path.join(OUT_DIR, out_name)
    fig.savefig(fp, dpi=600)
    plt.close(fig)
    print("  ->", fp)


def line_plot(line_df):
    setup_style(serif=True)
    # 与 Fig6 完全一致的字体大小
    plt.rcParams.update({
        'font.size': 8, 'axes.labelsize': 11,
        'xtick.labelsize': 10, 'ytick.labelsize': 10, 'legend.fontsize': 8,
        'savefig.pad_inches': 0.08,
    })
    ref, _ = read_raster(os.path.join(COMMON_DIR, "2023Q4_DEM_30m.tif"))
    spg_rows = []
    for q in QUARTERS:
        dem, _ = read_raster(os.path.join(COMMON_DIR, q + "_DEM_30m.tif"))
        m = np.isfinite(dem) & np.isfinite(ref)
        dh = dem[m] - ref[m]
        spg_rows.append({
            "period": q,
            "spg_mean": float(np.mean(dh)),
            "spg_std": float(np.std(dh, ddof=1)),
            "n_spg": int(m.sum()),
        })
    spg = pd.DataFrame(spg_rows)
    atl = line_df.groupby("quarter").agg(
        atl11_mean=("dh_atl11", "mean"),
        atl11_std=("dh_atl11", lambda s: s.std(ddof=1)),
        n_atl11=("dh_atl11", "size"),
    ).reindex(QUARTERS).reset_index().rename(columns={"quarter": "period"})
    series = spg.merge(atl, on="period", how="left")

    n = len(QUARTERS)
    x = np.arange(n)
    y_s = series["spg_mean"].to_numpy(float)
    s_s = series["spg_std"].to_numpy(float)
    y_a = series["atl11_mean"].to_numpy(float)
    s_a = series["atl11_std"].to_numpy(float)

    fig, ax = plt.subplots(figsize=(14 / 2.54, 7 / 2.54))
    for spine in ax.spines.values():
        spine.set_linewidth(1)

    ax.plot(x, y_s, color=C_SPG, linewidth=1.6, marker='o', markersize=3.5,
            markerfacecolor='white', markeredgecolor=C_SPG, markeredgewidth=1.0,
            zorder=5, label='SPG DEM')
    ax.fill_between(x, y_s - s_s, y_s + s_s, color=C_SPG, alpha=0.16, zorder=3)
    valid = np.isfinite(y_a)
    ax.plot(x[valid], y_a[valid], color=C_ATL, linewidth=1.6, marker='^',
            markersize=4.0, markerfacecolor='white', markeredgecolor=C_ATL,
            markeredgewidth=1.0, zorder=5, label='ATL11')
    ax.fill_between(x[valid], (y_a - s_a)[valid], (y_a + s_a)[valid],
                    color=C_ATL, alpha=0.16, zorder=3)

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

    lo = float(np.nanmin(np.concatenate([y_s - s_s, y_a - s_a])))
    hi = float(np.nanmax(np.concatenate([y_s + s_s, y_a + s_a])))
    ax.set_ylim(lo * 1.05 if lo < 0 else -0.5, hi * 1.05 if hi > 0 else 0.5)
    ax.set_xlabel('Quarterly', fontsize=11, labelpad=2)
    ax.set_ylabel('Elevation Change (m)', fontsize=11, labelpad=2)

    handles = [
        mlines.Line2D([], [], color=C_SPG, linewidth=1.6, marker='o',
                      markersize=3.5, markerfacecolor='white',
                      markeredgecolor=C_SPG, markeredgewidth=1.0, label='SPG DEM'),
        mlines.Line2D([], [], color=C_ATL, linewidth=1.6, marker='^',
                      markersize=4.0, markerfacecolor='white',
                      markeredgecolor=C_ATL, markeredgewidth=1.0, label='ATL11'),
        mpatches.Patch(color='#808080', alpha=0.35, label='\u00b11 Std'),
    ]
    ax.legend(handles=handles, fontsize=8, loc='lower left', frameon=True,
              edgecolor='#cccccc', ncol=2, columnspacing=0.8, handlelength=1.6)
    ax.yaxis.set_minor_locator(AutoMinorLocator(2))
    ax.tick_params(direction='in', pad=1.5, which='both')
    fig.tight_layout()
    fp = os.path.join(OUT_DIR, "Fig6_timeseries_spg_atl11.png")
    fig.savefig(fp, dpi=300)
    plt.close(fig)
    print("  ->", fp)
    return series


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    scatter = pd.read_csv(SCATTER_CSV, encoding="utf-8")
    scatter["period"] = scatter["q_early"] + "-" + scatter["q_late"]
    scatter = sample_spg(scatter)

    period_stats = summarize(scatter, ["period"])
    period_stats["_order"] = period_stats["period"].map({p: i for i, p in enumerate(PERIODS)})
    period_stats = period_stats.sort_values("_order").drop(columns="_order").reset_index(drop=True)

    rgt_stats = summarize(scatter, ["RGT", "period"])
    rgt_stats["_r"] = rgt_stats["RGT"].astype(int)
    rgt_stats["_p"] = rgt_stats["period"].map({p: i for i, p in enumerate(PERIODS)})
    rgt_stats = rgt_stats.sort_values(["_r", "_p"]).drop(columns=["_r", "_p"]).reset_index(drop=True)

    period_plot = period_stats[period_stats["n_points"] >= MIN_N_PLOT].copy()
    rgt_plot = rgt_stats[rgt_stats["n_points"] >= MIN_N_PLOT].copy()

    # 只画 n>=10 的组合; 每个 RGT×period 一个均值点 + x/y 误差棒
    rgt_plot["qchange"] = rgt_plot["period"].map(quarter_change)
    group_mean_plot(rgt_plot, "qchange", QUARTER_CHANGE_ORDER,
                    "Fig1_ATL11_vs_SPG_quarter_change.png")
    group_mean_plot(rgt_plot, "RGT", sorted(rgt_plot["RGT"].astype(int).unique()),
                    "Fig2_ATL11_vs_SPG_RGT_period.png")

    line_df = pd.read_csv(LINE_CSV, encoding="utf-8")
    series = line_plot(line_df)

    # 统计表
    rgt_usage = pd.read_csv(RGT_SUMMARY_CSV, encoding="utf-8")
    xlsx = os.path.join(OUT_DIR, "ATL11_SPG_comparison_statistics.xlsx")
    with pd.ExcelWriter(xlsx, engine="openpyxl") as w:
        period_stats.to_excel(w, sheet_name="period_all", index=False)
        period_plot.to_excel(w, sheet_name="period_plot_n10", index=False)
        rgt_stats.to_excel(w, sheet_name="rgt_period_all", index=False)
        rgt_plot.to_excel(w, sheet_name="rgt_period_plot_n10", index=False)
        series.to_excel(w, sheet_name="line_series", index=False)
        rgt_usage.to_excel(w, sheet_name="rgt_usage", index=False)
    period_stats.to_csv(os.path.join(OUT_DIR, "period_statistics_all.csv"), index=False, encoding="utf-8")
    rgt_stats.to_csv(os.path.join(OUT_DIR, "rgt_period_statistics_all.csv"), index=False, encoding="utf-8")

    # 与旧 04Test2 结果对比 (重叠的 8 个 period)
    old_p = pd.read_csv(OLD_PERIOD_CSV, encoding="utf-8")
    cmp = old_p.merge(period_stats, on="period", how="inner", suffixes=("_old", "_new"))
    cmp["dn_points"] = cmp["n_points_new"] - cmp["n_points_old"]
    cmp["d_ATL11_mean"] = cmp["ATL11_mean_new"] - cmp["ATL11_mean_old"]
    cmp["d_SPG_mean"] = cmp["SPG_mean"] - cmp["SPG_raw_mean"]
    cmp.to_csv(os.path.join(OUT_DIR, "comparison_old_vs_new.csv"), index=False, encoding="utf-8")

    print("\n== Period statistics (all) ==")
    print(period_stats.round(4).to_string(index=False))
    print("\n== RGT usage ==")
    print(rgt_usage.to_string(index=False))
    print("\n== Old vs new (overlap) ==")
    print(cmp[["period", "n_points_old", "n_points_new", "dn_points",
               "ATL11_mean_old", "ATL11_mean_new", "d_ATL11_mean",
               "SPG_raw_mean", "SPG_mean", "d_SPG_mean"]].round(4).to_string(index=False))
    print("  ->", xlsx)


if __name__ == "__main__":
    main()
