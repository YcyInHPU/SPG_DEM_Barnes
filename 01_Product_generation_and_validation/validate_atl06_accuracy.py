# -*- coding: utf-8 -*-
"""
Barnes 冰川 2023Q4-2026Q2 SWOT DEM 与 ICESat-2 ATL06 精度验证.

数据匹配规则沿用 pixc_pipeline_Barnes_Quarter_v4.py:
  1. 仅使用 DEM 同季度的 ATL06 轨道;
  2. ATL06 点从 EPSG:4326 投影到 EPSG:3413;
  3. DEM 在 ATL06 点位处采样;
  4. 误差定义为 DEM - ATL06，正值表示 DEM 高于 ATL06;
  5. 不按误差大小剔除验证点.

出图版式参考 0819 精度验证脚本，保持 hexbin、1:1 线、OLS 拟合、
误差直方图、KDE、零线和均值线的信息结构。所有图片仅输出 PNG.
"""

from __future__ import annotations

from collections import OrderedDict
from datetime import datetime
import os
from pathlib import Path
import re

import fiona
import geopandas as gpd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.ticker import AutoMinorLocator, MultipleLocator
import numpy as np
import pandas as pd
import rasterio
from scipy import stats
from scipy.stats import gaussian_kde


# ---------------------------------------------------------------------------
# 输入与输出
# ---------------------------------------------------------------------------
OUT_DIR = Path(
    r"G:\20260710Test\Barnes\Extract_output\PIXC3\DEM_output\AccuracyValidation"
)
PIXC_DEM_DIR = Path(
    r"G:\20260710Test\Barnes\Extract_output\PIXC3\DEM_output"
)
RASTER_DEM_DIR = Path(
    r"G:\20260710Test\Barnes\Extract_output\Raster\wse_Quarter"
)
ATL06_GPKG = Path(
    r"G:\20260710Test\Barnes\Extract_output\ATL06_Barnes_v2.gpkg"
)

QUARTER_START = "2023Q4"
QUARTER_END = "2026Q2"
TARGET_EPSG = 3413
ATL06_HEIGHT_FIELD = "h_li"
ATL06_SLOPE_FIELD = "slope_total"

PRODUCTS = OrderedDict(
    [
        (
            "PIXC",
            {
                "dir": PIXC_DEM_DIR,
                "pattern": "{quarter}_DEM_30m.tif",
                "scatter_ylabel": "SWOT PIXC DEM Elevation (m)",
                "error_label": "SPG DEM",
                "error_xlim": (-5.0, 5.0),
                "error_major_step": 2.0,
                "error_minor_step": 1.0,
                "color": "#0072B2",
            },
        ),
        (
            "Raster",
            {
                "dir": RASTER_DEM_DIR,
                "pattern": "Raster_{quarter}.tif",
                "scatter_ylabel": "SWOT Raster DEM Elevation (m)",
                "error_label": "SWOT Raster DEM",
                "error_xlim": (-60.0, 110.0),
                "error_major_step": 50.0,
                "error_minor_step": 25.0,
                "color": "#D55E00",
            },
        ),
    ]
)

ELEV_BINS = [0, 600, 700, 800, 900, 1000, 2000]
ELEV_LABELS = ["<600", "600–700", "700–800", "800–900", "900–1000", ">1000"]
SLOPE_BINS = [0, 1, 2, 3, 4, 5, 100]
SLOPE_LABELS = ["0–1", "1–2", "2–3", "3–4", "4–5", ">5"]
BOX_SLOPE_COLORS = {"PIXC": "#E69F00", "Raster": "#56B4E9"}
BOX_YLIMS = {"PIXC": (-3.5, 3.5), "Raster": (-90.0, 110.0)}


# ---------------------------------------------------------------------------
# 出图配置
# ---------------------------------------------------------------------------
class FigureConfig:
    """固定物理尺寸，保证散点图和误差图的可比性."""

    AXES_W_IN = 2.80
    AXES_H_IN = 2.80
    LEFT_MARGIN_IN = 0.78
    BOTTOM_MARGIN_IN = 0.72
    TOP_MARGIN_IN = 0.22
    RIGHT_MARGIN_IN = 0.20

    CBAR_WIDTH_IN = 0.20
    CBAR_PAD_IN = 0.12

    BOX_AXES_IN = 3.60
    BOX_LEFT_MARGIN_IN = 0.85
    BOX_RIGHT_MARGIN_IN = 0.35
    BOX_BOTTOM_MARGIN_IN = 0.95
    BOX_TOP_MARGIN_IN = 0.72

    FONT_TITLE = 10.5
    FONT_LABEL = 12.0
    FONT_TICK = 11.0
    FONT_LEGEND = 9.5
    FONT_SCATTER_LEGEND = 10.3
    FONT_ERROR_LEGEND = 9.0
    FONT_MEAN_LABEL = 9.5
    FONT_ANNOT = 9.0
    FONT_CBAR = 8.0
    FONT_CBAR_TICK = 7.5

    AXIS_LW = 0.9
    TICK_MAJOR_W = 0.8
    TICK_MINOR_W = 0.6
    TICK_MAJOR_SIZE = 4.0
    TICK_MINOR_SIZE = 2.2
    ONE_TO_ONE_LW = 0.8
    OLS_FIT_LW = 1.5
    BOX_LW = 0.7
    MEDIAN_LW = 0.9
    WHISKER_LW = 0.7
    CAP_LW = 0.7
    KDE_LW = 1.1
    ZERO_LINE_LW = 1.5
    MEAN_LINE_LW = 1.5

    DPI_SAVE = 600
    FIGURE_DPI = 600
    HEXBIN_CMAP = "YlOrRd"
    HEXBIN_GRIDSIZE = 45
    HEXBIN_ALPHA = 0.88

    ANNOT_BOX_COLOR = "white"
    ANNOT_BOX_EDGE = "#888888"
    ANNOT_BOX_LW = 0.35
    ANNOT_BOX_ALPHA = 0.90

    FONT_FAMILY = "serif"
    FONT_SERIF = ["Times New Roman", "Liberation Serif", "DejaVu Serif"]

    ONE_TO_ONE_COLOR = "#333333"
    ONE_TO_ONE_STYLE = (0, (4, 3))
    ZERO_LINE_COLOR = "#555555"
    ZERO_LINE_STYLE = "--"
    MEAN_LINE_COLOR = "#56B4E9"

    @classmethod
    def scatter_figsize_in(cls):
        return (
            cls.LEFT_MARGIN_IN
            + cls.AXES_W_IN
            + cls.CBAR_PAD_IN
            + cls.CBAR_WIDTH_IN
            + cls.RIGHT_MARGIN_IN,
            cls.BOTTOM_MARGIN_IN + cls.AXES_H_IN + cls.TOP_MARGIN_IN,
        )

    @classmethod
    def error_figsize_in(cls):
        return (
            cls.LEFT_MARGIN_IN + cls.AXES_W_IN + cls.RIGHT_MARGIN_IN,
            cls.BOTTOM_MARGIN_IN + cls.AXES_H_IN + cls.TOP_MARGIN_IN,
        )

    @classmethod
    def box_figsize_in(cls):
        return (
            cls.BOX_LEFT_MARGIN_IN + cls.BOX_AXES_IN + cls.BOX_RIGHT_MARGIN_IN,
            cls.BOX_BOTTOM_MARGIN_IN + cls.BOX_AXES_IN + cls.BOX_TOP_MARGIN_IN,
        )

    @classmethod
    def apply_style(cls):
        plt.rcParams.update(
            {
                "font.family": cls.FONT_FAMILY,
                "font.serif": cls.FONT_SERIF,
                "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans", "sans-serif"],
                "svg.fonttype": "none",
                "pdf.fonttype": 42,
                "font.size": 7,
                "axes.titlesize": cls.FONT_TITLE,
                "axes.labelsize": cls.FONT_LABEL,
                "xtick.labelsize": cls.FONT_TICK,
                "ytick.labelsize": cls.FONT_TICK,
                "legend.fontsize": cls.FONT_LEGEND,
                "figure.dpi": cls.FIGURE_DPI,
                "savefig.dpi": cls.DPI_SAVE,
                "savefig.bbox": "tight",
                "savefig.pad_inches": 0.03,
                "axes.linewidth": cls.AXIS_LW,
                "axes.unicode_minus": False,
                "xtick.major.width": cls.TICK_MAJOR_W,
                "ytick.major.width": cls.TICK_MAJOR_W,
                "xtick.major.size": cls.TICK_MAJOR_SIZE,
                "ytick.major.size": cls.TICK_MAJOR_SIZE,
                "xtick.minor.width": cls.TICK_MINOR_W,
                "ytick.minor.width": cls.TICK_MINOR_W,
                "xtick.minor.size": cls.TICK_MINOR_SIZE,
                "ytick.minor.size": cls.TICK_MINOR_SIZE,
                "lines.linewidth": 1.0,
                "lines.markersize": 3.5,
            }
        )

    @classmethod
    def reset_style(cls):
        plt.rcdefaults()


def add_axes_in_inches(fig, left_in, bottom_in, width_in, height_in):
    fig_w, fig_h = fig.get_size_inches()
    return fig.add_axes(
        [
            left_in / fig_w,
            bottom_in / fig_h,
            width_in / fig_w,
            height_in / fig_h,
        ]
    )


# ---------------------------------------------------------------------------
# 季度与输入检查
# ---------------------------------------------------------------------------
def generate_quarter_list(start_q: str, end_q: str) -> list[str]:
    m_start = re.fullmatch(r"(\d{4})Q([1-4])", start_q)
    m_end = re.fullmatch(r"(\d{4})Q([1-4])", end_q)
    if not m_start or not m_end:
        raise ValueError(f"季度格式应为 YYYYQX: {start_q}, {end_q}")

    year, quarter = int(m_start.group(1)), int(m_start.group(2))
    end_year, end_quarter = int(m_end.group(1)), int(m_end.group(2))
    quarters: list[str] = []
    while (year < end_year) or (year == end_year and quarter <= end_quarter):
        quarters.append(f"{year}Q{quarter}")
        quarter += 1
        if quarter > 4:
            year += 1
            quarter = 1
    return quarters


def quarter_months(quarter_label: str) -> list[str]:
    m = re.fullmatch(r"(\d{4})Q([1-4])", quarter_label)
    if not m:
        raise ValueError(f"季度标签错误: {quarter_label}")
    year = int(m.group(1))
    first_month = (int(m.group(2)) - 1) * 3 + 1
    return [f"{year}{month:02d}" for month in range(first_month, first_month + 3)]


def matching_atl06_layers(all_layers: list[str], quarter_label: str) -> list[str]:
    months = set(quarter_months(quarter_label))
    result = []
    for layer in all_layers:
        fields = layer.split("_")
        if len(fields) < 2 or not fields[0] == "ATL06":
            continue
        if fields[1][:6] in months:
            result.append(layer)
    return result


def check_inputs(quarters: list[str]) -> None:
    if not ATL06_GPKG.exists():
        raise FileNotFoundError(f"ATL06 文件不存在: {ATL06_GPKG}")

    missing: list[str] = []
    for quarter in quarters:
        for product, config in PRODUCTS.items():
            path = Path(config["dir"]) / config["pattern"].format(quarter=quarter)
            if not path.exists():
                missing.append(f"{product}: {path}")
    if missing:
        raise FileNotFoundError("以下 DEM 文件缺失:\n" + "\n".join(missing))


# ---------------------------------------------------------------------------
# 精度指标
# ---------------------------------------------------------------------------
def compute_metrics(atl06_z: np.ndarray, dem_z: np.ndarray, diff: np.ndarray) -> dict:
    """计算参考脚本同口径的精度指标，误差定义为 DEM - ATL06."""
    atl06_z = np.asarray(atl06_z, dtype=np.float64)
    dem_z = np.asarray(dem_z, dtype=np.float64)
    diff = np.asarray(diff, dtype=np.float64)

    valid = np.isfinite(atl06_z) & np.isfinite(dem_z) & np.isfinite(diff)
    atl06_z = atl06_z[valid]
    dem_z = dem_z[valid]
    diff = diff[valid]
    if diff.size < 2:
        raise ValueError("有效验证点少于 2，无法计算精度指标")

    slope, intercept, r_val, p_val, _ = stats.linregress(atl06_z, dem_z)
    ss_res = float(np.sum((dem_z - atl06_z) ** 2))
    ss_tot = float(np.sum((dem_z - np.mean(dem_z)) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else np.nan
    median_diff = float(np.median(diff))
    nmad = float(1.4826 * np.median(np.abs(diff - median_diff)))

    return {
        "n": int(diff.size),
        "bias_m": float(np.mean(diff)),
        "mae_m": float(np.mean(np.abs(diff))),
        "rmse_m": float(np.sqrt(np.mean(diff**2))),
        "std_m": float(np.std(diff, ddof=1)),
        "median_m": median_diff,
        "nmad_m": nmad,
        "r2": float(r2),
        "slope": float(slope),
        "intercept_m": float(intercept),
        "pearson_r": float(r_val),
        "p_value": float(p_val),
    }


# ---------------------------------------------------------------------------
# 数据匹配
# ---------------------------------------------------------------------------
def sample_raster(path: Path, xs: np.ndarray, ys: np.ndarray) -> np.ndarray:
    """按 EPSG:3413 坐标采样单波段 DOY DEM."""
    with rasterio.open(path) as src:
        if src.crs is None or src.crs.to_epsg() != TARGET_EPSG:
            raise ValueError(f"DEM 投影不是 EPSG:{TARGET_EPSG}: {path}")
        values = np.fromiter(
            (item[0] for item in src.sample(zip(xs, ys))),
            dtype=np.float64,
            count=xs.size,
        )
        nodata = src.nodata

    valid = np.isfinite(values) & (values > -9998)
    if nodata is not None and np.isfinite(nodata):
        valid &= values != nodata
    values[~valid] = np.nan
    return values


def read_atl06_quarter(layer_names: list[str]) -> gpd.GeoDataFrame:
    frames = []
    source_labels = []
    for layer in layer_names:
        frame = gpd.read_file(
            ATL06_GPKG,
            layer=layer,
            columns=[ATL06_HEIGHT_FIELD, ATL06_SLOPE_FIELD],
            engine="pyogrio",
        )
        if len(frame) > 0:
            frames.append(frame)
            source_labels.append(np.repeat(layer, len(frame)))
    if not frames:
        raise ValueError("季度图层中没有 ATL06 点")

    gdf = gpd.GeoDataFrame(
        pd.concat(frames, ignore_index=True),
        geometry="geometry",
        crs=frames[0].crs,
    )
    gdf["atl06_source"] = np.concatenate(source_labels)
    if gdf.crs is None:
        raise ValueError("ATL06 图层缺少 CRS")
    gdf = gdf.to_crs(f"EPSG:{TARGET_EPSG}")
    return gdf


def validate_all_quarters(quarters: list[str]) -> tuple[dict, pd.DataFrame, dict]:
    all_layers = sorted(fiona.listlayers(ATL06_GPKG))
    all_points = {
        product: {"atl06": [], "dem": [], "diff": [], "slope": []}
        for product in PRODUCTS
    }
    summary_rows: list[dict] = []
    layer_counts: dict[str, int] = {}

    print("=" * 78)
    print("Barnes DEM × ATL06 同期季度精度验证")
    print(f"季度范围: {quarters[0]}–{quarters[-1]} ({len(quarters)} 期)")
    print(f"ATL06: {ATL06_GPKG}")
    print("=" * 78)

    for index, quarter in enumerate(quarters, start=1):
        layers = matching_atl06_layers(all_layers, quarter)
        if not layers:
            raise ValueError(f"{quarter} 未找到同季度 ATL06 图层")
        layer_counts[quarter] = len(layers)
        print(f"\n[{index:02d}/{len(quarters)}] {quarter}: {len(layers)} 个 ATL06 图层")

        atl06 = read_atl06_quarter(layers)
        height = pd.to_numeric(
            atl06[ATL06_HEIGHT_FIELD], errors="coerce"
        ).to_numpy(dtype=np.float64)
        slope = pd.to_numeric(
            atl06[ATL06_SLOPE_FIELD], errors="coerce"
        ).to_numpy(dtype=np.float64)
        finite_height = np.isfinite(height) & (height > -9998)
        if finite_height.sum() < 2:
            raise ValueError(f"{quarter} 的有效 ATL06 点不足")

        points = atl06.loc[finite_height]
        height = height[finite_height]
        slope = slope[finite_height]
        xs = points.geometry.x.to_numpy(dtype=np.float64)
        ys = points.geometry.y.to_numpy(dtype=np.float64)
        n_atl06 = int(height.size)
        print(f"  ATL06 有效点: {n_atl06:,}")

        for product, config in PRODUCTS.items():
            dem_path = Path(config["dir"]) / config["pattern"].format(quarter=quarter)
            dem_z = sample_raster(dem_path, xs, ys)
            valid = np.isfinite(dem_z)
            if valid.sum() < 2:
                raise ValueError(f"{product} {quarter} 的有效匹配点不足")

            a = height[valid]
            z = dem_z[valid]
            d = z - a
            s = slope[valid]
            metrics = compute_metrics(a, z, d)
            metrics.update(
                {
                    "quarter": quarter,
                    "product": product,
                    "n_atl06": n_atl06,
                    "match_pct": 100.0 * metrics["n"] / n_atl06,
                    "atl06_layers": len(layers),
                    "dem_file": dem_path.name,
                }
            )
            summary_rows.append(metrics)

            buffers = all_points[product]
            buffers["atl06"].append(a)
            buffers["dem"].append(z)
            buffers["diff"].append(d)
            buffers["slope"].append(s)

            print(
                f"  {product:<6s} N={metrics['n']:,}  "
                f"Bias={metrics['bias_m']:+.3f} m  "
                f"MAE={metrics['mae_m']:.3f} m  "
                f"RMSE={metrics['rmse_m']:.3f} m"
            )

    combined = {
        product: {
            key: np.concatenate(values)
            for key, values in buffers.items()
        }
        for product, buffers in all_points.items()
    }
    return combined, pd.DataFrame(summary_rows), layer_counts


# ---------------------------------------------------------------------------
# 出图
# ---------------------------------------------------------------------------
def choose_shared_axis_limits(combined: dict) -> tuple[float, float]:
    """根据两套产品的中心 99.8% 数据确定共享、等比例坐标范围."""
    x_values = []
    y_values = []
    for values in combined.values():
        x = values["atl06"]
        y = values["dem"]
        x_values.append(np.quantile(x, [0.001, 0.999]))
        y_values.append(np.quantile(y, [0.001, 0.999]))

    low = min(float(np.min(v)) for v in x_values + y_values)
    high = max(float(np.max(v)) for v in x_values + y_values)
    margin = max(20.0, 0.03 * (high - low))
    low = np.floor((low - margin) / 50.0) * 50.0
    high = np.ceil((high + margin) / 50.0) * 50.0
    return float(low), float(high)


def plot_hexbin_validation(
    values: dict,
    metrics: dict,
    product: str,
    config: dict,
    axis_limits: tuple[float, float],
) -> None:
    cfg = FigureConfig
    cfg.apply_style()

    fig = plt.figure(figsize=cfg.scatter_figsize_in())
    ax = add_axes_in_inches(
        fig,
        cfg.LEFT_MARGIN_IN,
        cfg.BOTTOM_MARGIN_IN,
        cfg.AXES_W_IN,
        cfg.AXES_H_IN,
    )

    x = values["atl06"]
    y = values["dem"]
    hb = ax.hexbin(
        x,
        y,
        gridsize=cfg.HEXBIN_GRIDSIZE,
        cmap=cfg.HEXBIN_CMAP,
        bins="log",
        mincnt=1,
        linewidths=0,
        alpha=cfg.HEXBIN_ALPHA,
        extent=(
            axis_limits[0],
            axis_limits[1],
            axis_limits[0],
            axis_limits[1],
        ),
    )
    ax.plot(
        axis_limits,
        axis_limits,
        color=cfg.ONE_TO_ONE_COLOR,
        linestyle=cfg.ONE_TO_ONE_STYLE,
        linewidth=cfg.ONE_TO_ONE_LW,
        alpha=0.55,
        zorder=4,
        label="1:1 Line",
    )

    x_fit = np.linspace(axis_limits[0], axis_limits[1], 200)
    ax.plot(
        x_fit,
        metrics["slope"] * x_fit + metrics["intercept_m"],
        color=config["color"],
        linewidth=cfg.OLS_FIT_LW,
        zorder=5,
        label="OLS Fit",
    )

    ax.set_xlim(axis_limits)
    ax.set_ylim(axis_limits)
    ax.set_aspect("equal", adjustable="box")
    ax.xaxis.set_major_locator(MultipleLocator(200.0))
    ax.yaxis.set_major_locator(MultipleLocator(200.0))
    ax.xaxis.set_minor_locator(MultipleLocator(100.0))
    ax.yaxis.set_minor_locator(MultipleLocator(100.0))
    ax.tick_params(
        axis="both",
        which="major",
        direction="in",
        pad=1.5,
        labelsize=cfg.FONT_TICK,
    )
    ax.tick_params(axis="both", which="minor", direction="in")
    ax.set_xlabel("ICESat-2 ATL06 Elevation (m)", fontsize=cfg.FONT_LABEL, labelpad=3)
    ax.set_ylabel(config["scatter_ylabel"], fontsize=cfg.FONT_LABEL, labelpad=1)

    annotation = (
        f"N = {metrics['n']:,}\n"
        f"R² = {metrics['r2']:.4f}\n"
        f"Bias = {metrics['bias_m']:+.2f} m\n"
        f"MAE = {metrics['mae_m']:.2f} m\n"
        f"RMSE = {metrics['rmse_m']:.2f} m"
    )
    ax.text(
        0.04,
        0.97,
        annotation,
        transform=ax.transAxes,
        fontsize=cfg.FONT_ANNOT,
        verticalalignment="top",
        bbox={
            "boxstyle": "round,pad=0.3",
            "facecolor": cfg.ANNOT_BOX_COLOR,
            "edgecolor": cfg.ANNOT_BOX_EDGE,
            "linewidth": cfg.ANNOT_BOX_LW,
            "alpha": cfg.ANNOT_BOX_ALPHA,
        },
        zorder=10,
    )
    ax.legend(
        fontsize=cfg.FONT_SCATTER_LEGEND,
        loc="lower right",
        frameon=True,
        edgecolor="#cccccc",
        framealpha=0.9,
    )

    cbar_left = cfg.LEFT_MARGIN_IN + cfg.AXES_W_IN + cfg.CBAR_PAD_IN
    cax = add_axes_in_inches(
        fig,
        cbar_left,
        cfg.BOTTOM_MARGIN_IN,
        cfg.CBAR_WIDTH_IN,
        cfg.AXES_H_IN,
    )
    cbar = fig.colorbar(hb, cax=cax)
    cbar.set_label("Point Density", fontsize=cfg.FONT_CBAR, labelpad=1.5)
    cbar.ax.tick_params(
        labelsize=cfg.FONT_CBAR_TICK,
        width=cfg.TICK_MAJOR_W,
        direction="in",
        which="major",
        size=3.5,
        pad=1.5,
    )
    cbar.ax.tick_params(
        width=cfg.TICK_MINOR_W,
        direction="in",
        which="minor",
        size=2.0,
    )
    cbar.outline.set_linewidth(cfg.AXIS_LW * 0.5)

    fpath = OUT_DIR / f"{product}_AllQuarters_scatter.png"
    fig.savefig(fpath, format="png", dpi=cfg.DPI_SAVE, bbox_inches="tight", pad_inches=0.03)
    plt.close(fig)
    cfg.reset_style()
    print(f"  -> {fpath.name}")


def plot_error_distribution(
    values: dict,
    product: str,
    config: dict,
) -> tuple[float, float, int, int]:
    cfg = FigureConfig
    cfg.apply_style()

    diff = values["diff"]
    diff_finite = diff[np.isfinite(diff)]
    mean_diff = float(np.mean(diff_finite))
    display_lo, display_hi = config["error_xlim"]
    display_mask = (diff_finite >= display_lo) & (diff_finite <= display_hi)
    diff_display = diff_finite[display_mask]
    if diff_display.size < 10:
        raise ValueError(f"{product} 误差分布的有效显示点不足")

    fig = plt.figure(figsize=cfg.error_figsize_in())
    ax = add_axes_in_inches(
        fig,
        cfg.LEFT_MARGIN_IN,
        cfg.BOTTOM_MARGIN_IN,
        cfg.AXES_W_IN,
        cfg.AXES_H_IN,
    )
    ax.hist(
        diff_display,
        bins=100,
        density=True,
        alpha=0.70,
        color=config["color"],
        edgecolor="#333333",
        linewidth=0.12,
        label=config["error_label"],
    )

    if diff_display.size > 120000:
        rng = np.random.default_rng(0)
        kde_data = rng.choice(diff_display, size=120000, replace=False)
    else:
        kde_data = diff_display
    kde_x = np.linspace(float(diff_display.min()), float(diff_display.max()), 500)
    ax.plot(
        kde_x,
        gaussian_kde(kde_data)(kde_x),
        color="#333333",
        linewidth=cfg.KDE_LW,
        label="KDE",
    )
    ax.axvline(
        0,
        color=cfg.ZERO_LINE_COLOR,
        linestyle=cfg.ZERO_LINE_STYLE,
        linewidth=cfg.ZERO_LINE_LW,
        alpha=0.55,
    )
    ax.axvline(
        mean_diff,
        color=cfg.MEAN_LINE_COLOR,
        linestyle=":",
        linewidth=cfg.MEAN_LINE_LW,
        alpha=0.85,
        label=f"Mean = {mean_diff:+.2f} m",
    )
    ax.set_xlim(display_lo, display_hi)
    ax.set_xlabel(
        "Elevation Different (m)",
        fontsize=cfg.FONT_LABEL + 0.5,
        labelpad=1,
    )
    ax.set_ylabel("Probability Density", fontsize=cfg.FONT_LABEL + 0.5, labelpad=1)
    ax.legend(
        fontsize=cfg.FONT_ERROR_LEGEND,
        frameon=True,
        edgecolor="#cccccc",
        loc="upper right",
    )
    ax.tick_params(direction="in", pad=1.5, labelsize=cfg.FONT_TICK + 0.5)
    ax.xaxis.set_major_locator(MultipleLocator(config["error_major_step"]))
    ax.xaxis.set_minor_locator(MultipleLocator(config["error_minor_step"]))
    ax.tick_params(axis="x", which="minor", labelbottom=False)
    ax.yaxis.set_minor_locator(AutoMinorLocator(2))

    fpath = OUT_DIR / f"{product}_AllQuarters_error_dist.png"
    fig.savefig(fpath, format="png", dpi=cfg.DPI_SAVE, bbox_inches="tight", pad_inches=0.03)
    plt.close(fig)
    cfg.reset_style()
    print(f"  -> {fpath.name}")
    return display_lo, display_hi, int(diff_display.size), int(diff_finite.size)


def prepare_bin_data(
    frame: pd.DataFrame,
    bin_column: str,
    bins: list[float],
    labels: list[str],
) -> list[np.ndarray]:
    """按指定变量分箱，返回各箱内的高程差数组."""
    temp_column = "_bin_temp"
    work = frame[[bin_column, "diff"]].copy()
    work[temp_column] = pd.cut(work[bin_column], bins=bins, labels=labels)
    work = work.dropna(subset=[temp_column])
    return [
        work.loc[work[temp_column] == label, "diff"].to_numpy(dtype=np.float64)
        for label in labels
    ]


def draw_box_set(
    axes,
    data_sets: list[np.ndarray],
    positions: np.ndarray,
    color: str,
    width: float,
) -> None:
    """绘制一组无离群点符号的填充箱线图."""
    cfg = FigureConfig
    valid_data = []
    valid_positions = []
    for values, position in zip(data_sets, positions):
        values = values[np.isfinite(values)]
        if values.size >= 10:
            valid_data.append(values)
            valid_positions.append(position)
    if not valid_data:
        return

    boxplot = axes.boxplot(
        valid_data,
        positions=valid_positions,
        widths=width,
        patch_artist=True,
        showfliers=False,
        medianprops={"color": "#222222", "linewidth": cfg.MEDIAN_LW},
        flierprops={
            "markersize": 0.8,
            "marker": ".",
            "alpha": 0.18,
            "markerfacecolor": "#777777",
            "markeredgecolor": "#777777",
        },
        whiskerprops={"linewidth": cfg.WHISKER_LW},
        capprops={"linewidth": cfg.CAP_LW},
        boxprops={"linewidth": cfg.BOX_LW},
    )
    for patch in boxplot["boxes"]:
        patch.set_facecolor(color)
        patch.set_edgecolor("#333333")
        patch.set_linewidth(cfg.BOX_LW)
        patch.set_alpha(0.68)


def plot_elevation_slope_boxplot(
    values: dict,
    product: str,
    config: dict,
) -> None:
    """按参考版式绘制高程区间和坡度区间的双轴箱线图."""
    cfg = FigureConfig
    cfg.apply_style()

    frame = pd.DataFrame(
        {
            "atl06_z": values["atl06"],
            "diff": values["diff"],
            "slope_total": values["slope"],
        }
    )
    elevation_color = config["color"]
    slope_color = BOX_SLOPE_COLORS[product]
    fig = plt.figure(figsize=cfg.box_figsize_in())

    ax_elevation = add_axes_in_inches(
        fig,
        cfg.BOX_LEFT_MARGIN_IN,
        cfg.BOX_BOTTOM_MARGIN_IN,
        cfg.BOX_AXES_IN,
        cfg.BOX_AXES_IN,
    )
    ax_slope = fig.add_axes(ax_elevation.get_position())
    ax_slope.patch.set_visible(False)

    elevation_data = prepare_bin_data(frame, "atl06_z", ELEV_BINS, ELEV_LABELS)
    slope_data = prepare_bin_data(frame, "slope_total", SLOPE_BINS, SLOPE_LABELS)

    centers = np.arange(1, len(ELEV_LABELS) + 1)
    box_width = 0.28
    group_offset = 0.17
    elevation_positions = centers - group_offset
    slope_positions = centers + group_offset
    draw_box_set(
        ax_elevation,
        elevation_data,
        elevation_positions,
        elevation_color,
        box_width,
    )
    draw_box_set(
        ax_slope,
        slope_data,
        slope_positions,
        slope_color,
        box_width,
    )

    y_limits = BOX_YLIMS[product]
    ax_elevation.set_ylim(y_limits)
    ax_slope.set_ylim(y_limits)

    # 主坐标轴：底部高程区间、左侧高程差。
    ax_elevation.set_xlim(0.5, len(ELEV_LABELS) + 0.5)
    ax_elevation.set_xticks(elevation_positions)
    ax_elevation.set_xlabel(
        "Elevation Intervals (m)",
        fontsize=cfg.FONT_LABEL + 4.0,
    )
    ax_elevation.set_ylabel(
        "Elevation Difference (m)",
        fontsize=cfg.FONT_LABEL + 4.0,
    )
    ax_elevation.xaxis.set_ticks_position("bottom")
    ax_elevation.yaxis.set_ticks_position("left")
    ax_elevation.tick_params(
        axis="both",
        direction="in",
        pad=1.5,
        labelsize=cfg.FONT_TICK + 3.0,
    )
    elevation_tick_labels = [
        label + "\n" if index % 2 == 0 else "\n" + label
        for index, label in enumerate(ELEV_LABELS)
    ]
    ax_elevation.set_xticklabels(
        elevation_tick_labels,
        fontsize=cfg.FONT_TICK + 4.0,
    )
    ax_elevation.axhline(
        0,
        color=cfg.ZERO_LINE_COLOR,
        linestyle=cfg.ZERO_LINE_STYLE,
        linewidth=cfg.ZERO_LINE_LW,
        alpha=0.45,
    )

    # 叠层坐标轴：顶部坡度区间、右侧隐藏标签。
    ax_slope.set_xlim(0.5, len(SLOPE_LABELS) + 0.5)
    ax_slope.set_xticks(slope_positions)
    ax_slope.set_xticklabels(
        SLOPE_LABELS,
        fontsize=cfg.FONT_TICK + 4.0,
    )
    ax_slope.set_xlabel(
        "Slope Intervals (°)",
        fontsize=cfg.FONT_LABEL + 4.0,
    )
    ax_slope.xaxis.set_ticks_position("top")
    ax_slope.xaxis.set_label_position("top")
    ax_slope.yaxis.set_ticks_position("right")
    ax_slope.yaxis.set_label_position("right")
    ax_slope.tick_params(
        axis="x",
        direction="in",
        pad=1.5,
        labelsize=cfg.FONT_TICK + 3.0,
    )
    ax_slope.tick_params(
        axis="y",
        direction="in",
        pad=1.5,
        labelsize=cfg.FONT_TICK + 3.0,
        labelleft=False,
        labelright=False,
    )

    ax_elevation.spines["top"].set_visible(False)
    ax_elevation.spines["right"].set_visible(False)
    ax_slope.spines["top"].set_visible(True)
    ax_slope.spines["right"].set_visible(True)
    ax_slope.spines["bottom"].set_visible(False)
    ax_slope.spines["left"].set_visible(False)

    legend_handles = [
        Patch(
            facecolor=elevation_color,
            edgecolor="#333333",
            linewidth=cfg.BOX_LW,
            alpha=0.68,
            label="Elevation bins",
        ),
        Patch(
            facecolor=slope_color,
            edgecolor="#333333",
            linewidth=cfg.BOX_LW,
            alpha=0.68,
            label="Slope bins",
        ),
    ]
    ax_elevation.legend(
        handles=legend_handles,
        loc="upper right" if product == "Raster" else "upper left",
        fontsize=cfg.FONT_LEGEND + 3.0,
        frameon=True,
        edgecolor="#cccccc",
        framealpha=0.85,
    )

    fpath = OUT_DIR / f"{product}_elevation_slope_boxplot.png"
    fig.savefig(
        fpath,
        format="png",
        dpi=cfg.DPI_SAVE,
        bbox_inches="tight",
        pad_inches=0.03,
    )
    plt.close(fig)
    cfg.reset_style()
    print(f"  -> {fpath.name}")


# ---------------------------------------------------------------------------
# 主流程
# ---------------------------------------------------------------------------
def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    quarters = generate_quarter_list(QUARTER_START, QUARTER_END)
    if len(quarters) != 11:
        raise ValueError(f"预期 11 个季度，实际生成 {len(quarters)} 个")
    check_inputs(quarters)

    combined, summary_df, layer_counts = validate_all_quarters(quarters)
    overall_rows = []
    overall_metrics = {}
    for product, values in combined.items():
        metrics = compute_metrics(
            values["atl06"], values["dem"], values["diff"]
        )
        metrics.update({"quarter": "AllQuarters", "product": product})
        overall_metrics[product] = metrics
        overall_rows.append(metrics)

    summary_out = pd.concat(
        [summary_df, pd.DataFrame(overall_rows)],
        ignore_index=True,
        sort=False,
    )
    summary_out = summary_out[
        [
            "quarter",
            "product",
            "n_atl06",
            "n",
            "match_pct",
            "bias_m",
            "mae_m",
            "rmse_m",
            "std_m",
            "median_m",
            "nmad_m",
            "r2",
            "slope",
            "intercept_m",
            "pearson_r",
            "p_value",
            "atl06_layers",
            "dem_file",
        ]
    ]
    summary_out.to_csv(
        OUT_DIR / "ATL06_accuracy_summary.csv",
        index=False,
        encoding="utf-8-sig",
        float_format="%.8f",
    )

    axis_limits = choose_shared_axis_limits(combined)
    print("\n" + "-" * 78)
    print(f"共享散点坐标范围: {axis_limits[0]:.0f}–{axis_limits[1]:.0f} m")
    display_notes = {}
    for product, values in combined.items():
        config = PRODUCTS[product]
        plot_hexbin_validation(
            values,
            overall_metrics[product],
            product,
            config,
            axis_limits,
        )
        display = plot_error_distribution(values, product, config)
        display_notes[product] = display
        plot_elevation_slope_boxplot(values, product, config)

    print("\n" + "=" * 78)
    print("总体精度")
    print("=" * 78)
    for product, metrics in overall_metrics.items():
        lo, hi, shown, total = display_notes[product]
        print(
            f"{product:<6s} N={metrics['n']:,}  "
            f"Bias={metrics['bias_m']:+.3f} m  "
            f"MAE={metrics['mae_m']:.3f} m  "
            f"RMSE={metrics['rmse_m']:.3f} m  "
            f"R²={metrics['r2']:.5f}"
        )
        print(
            f"       error display range={lo:+.2f}–{hi:+.2f} m, "
            f"shown={shown:,}/{total:,}"
        )

    run_summary = OUT_DIR / "ATL06_accuracy_run_summary.txt"
    with run_summary.open("w", encoding="utf-8") as file:
        file.write("Barnes DEM × ATL06 quarterly accuracy validation\n")
        file.write(f"Run: {datetime.now():%Y-%m-%d %H:%M:%S}\n")
        file.write(f"Quarters: {quarters[0]}-{quarters[-1]} ({len(quarters)})\n")
        file.write(f"ATL06: {ATL06_GPKG}\n")
        for quarter in quarters:
            file.write(f"{quarter}: {layer_counts[quarter]} layers\n")
        file.write("\nMatching and statistics:\n")
        file.write("- Same-quarter ATL06 only; EPSG:3413; nearest raster sample.\n")
        file.write("- Difference = DEM elevation - ATL06 h_li.\n")
        file.write("- Boxplots use ATL06 slope_total for slope intervals.\n")
        file.write("- No filtering by difference magnitude.\n")
        file.write("- Metrics use all valid matched points.\n")
        file.write("- Error-distribution display limits are fixed per product.\n")
        file.write("- KDE uses a fixed-seed random subsample of at most 120,000 points.\n")
        file.write("\nOverall metrics:\n")
        for product, metrics in overall_metrics.items():
            file.write(f"{product}: {metrics}\n")

    print(f"\n汇总表: {OUT_DIR / 'ATL06_accuracy_summary.csv'}")
    print(f"运行记录: {run_summary}")
    print("全部完成。")


if __name__ == "__main__":
    main()
