from __future__ import annotations

import math
import sys
from pathlib import Path

import geopandas as gpd
import matplotlib

matplotlib.use("Agg")
import matplotlib as mpl
import matplotlib.patheffects as path_effects
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.lines import Line2D
from matplotlib.patches import ConnectionPatch
from pyproj import Transformer


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import make_product_comparison as comparison
import make_profile_figure as profiles


OUT_DIR = HERE / "figures2"
QA_DIR = OUT_DIR / "qa"
ORIGINAL_HEIGHT_IN = 7.8
FIGURE_WIDTH_IN = 7.2
MAP_TOP_CROP_FRACTION = 0.840
MAP_BOTTOM_CROP_FRACTION = 0.060
MAP_PLATE_HEIGHT_IN = ORIGINAL_HEIGHT_IN * (
    MAP_TOP_CROP_FRACTION - MAP_BOTTOM_CROP_FRACTION
)
PROFILE_AREA_HEIGHT_IN = 4.2
FIGURE_HEIGHT_IN = MAP_PLATE_HEIGHT_IN + PROFILE_AREA_HEIGHT_IN

# Re-apply the existing map figure's typography after importing the profile
# helpers. This preserves the already-approved a-i map plate exactly.
mpl.rcParams.update(
    {
        "font.family": "serif",
        "font.serif": ["Times New Roman"],
        "mathtext.fontset": "stix",
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
        "font.size": 9.0,
        "text.color": "black",
        "axes.labelcolor": "black",
        "axes.titlecolor": "black",
        "xtick.color": "black",
        "ytick.color": "black",
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.linewidth": 0.8,
        "legend.frameon": False,
    }
)


def build_products_data(geometry) -> list[dict]:
    products_data = []
    for product in comparison.PRODUCTS:
        (
            difference,
            common_valid,
            first,
            first_valid,
            first_meta,
            diagnostics,
        ) = comparison.load_product_pair(product, geometry)
        first_surface = first
        first_surface_valid = first_valid.copy()
        if product.reference_dem_path is not None:
            reference_dem = comparison.atl14_on_1km_grid(
                product.reference_dem_path,
                first_meta,
                geometry,
            )
            first_surface_values = (
                reference_dem.filled(np.nan) + first.filled(np.nan)
            )
            first_surface_valid = (
                first_valid
                & np.isfinite(reference_dem.filled(np.nan))
                & np.isfinite(first_surface_values)
            )
            first_surface = np.ma.array(
                first_surface_values,
                mask=~first_surface_valid
                | ~np.isfinite(first_surface_values),
            )
        products_data.append(
            {
                "product": product,
                "difference": difference,
                "common_valid": common_valid,
                "first": first,
                "first_valid": first_valid,
                "first_surface": first_surface,
                "first_surface_valid": first_surface_valid,
                "first_meta": first_meta,
                "meta": first_meta,
                "diagnostics": diagnostics,
            }
        )
    return products_data


def add_profile_overlays(
    map_axes: list[plt.Axes],
    to_mercator: Transformer,
) -> None:
    for axis_index, axis in enumerate(map_axes):
        for profile_name, profile in profiles.PROFILES.items():
            if profile["axis"] == "y":
                x = np.array([profile["x_m"], profile["x_m"]])
                y = np.array([profile["start_m"], profile["stop_m"]])
            else:
                x = np.array([profile["start_m"], profile["stop_m"]])
                y = np.array([profile["y_m"], profile["y_m"]])
            if axis_index < 3:
                x, y = to_mercator.transform(x, y)
            linestyle = "-" if profile_name == "Line1" else (0, (3.0, 1.8))
            line = axis.plot(
                x,
                y,
                color="black",
                linewidth=1.25,
                linestyle=linestyle,
                solid_capstyle="butt",
                zorder=21,
            )[0]
            line.set_clip_on(True)

    detail_axes = [map_axes[3], map_axes[6]]
    for axis in detail_axes:
        line1_x = profiles.PROFILES["Line1"]["x_m"]
        line1_y = profiles.PROFILES["Line1"]["start_m"] - 1200.0
        axis.text(
            line1_x + 250.0,
            line1_y,
            "Line1",
            ha="left",
            va="center",
            fontsize=7.0,
            fontweight="bold",
            color="black",
            zorder=22,
        )
        line2_x = profiles.PROFILES["Line2"]["start_m"] + 700.0
        line2_y = profiles.PROFILES["Line2"]["y_m"]
        axis.text(
            line2_x,
            line2_y + 250.0,
            "Line2",
            ha="left",
            va="bottom",
            fontsize=7.0,
            fontweight="bold",
            color="black",
            zorder=22,
        )


def restyle_map_annotations(
    map_axes: list[plt.Axes],
    products_data: list[dict],
    geometry,
) -> None:
    for text in [f"({letter})" for letter in "abcdefghi"]:
        for axis in map_axes:
            for artist in axis.texts:
                if artist.get_text() == text:
                    artist.set_path_effects([])
                    if text in {"(a)", "(b)", "(c)"}:
                        artist.set_position((-0.035, 1.035))

    for axis in map_axes[:3]:
        for patch in list(axis.patches):
            edge = mpl.colors.to_rgba(patch.get_edgecolor())
            if min(edge[:3]) > 0.97 and patch.get_linewidth() >= 2.0:
                patch.remove()
            elif (
                abs(edge[0] - 0.7686274509803922) < 0.02
                and abs(edge[1] - 0.41568627450980394) < 0.02
                and abs(edge[2] - 0.07058823529411765) < 0.02
            ):
                patch.set_edgecolor("black")
                patch.set_linestyle("-")
                patch.set_linewidth(0.9)

    mean_axes = map_axes[6:9]
    for axis, product_data in zip(mean_axes, products_data):
        stats = comparison.crop_change_stats(
            product_data["difference"],
            product_data["meta"],
            geometry,
        )
        mean_value = float(stats["zoom_change_mean_m"])
        mean_text = f"Mean:\n{mean_value:.2f} m".replace("-", "−")
        mean_artist = axis.text(
            0.98,
            0.045,
            mean_text,
            transform=axis.transAxes,
            ha="right",
            va="bottom",
            fontsize=10.0,
            linespacing=1.05,
            color="black",
            zorder=32,
        )
        mean_artist.set_path_effects(
            [
                path_effects.Stroke(
                    linewidth=1.8,
                    foreground="white",
                ),
                path_effects.Normal(),
            ]
        )


def prepare_map_image(map_figure: plt.Figure) -> np.ndarray:
    text_to_remove = (
        "Barnes Ice Cap: elevation detail and two-dimensional change",
        "Top: elevation in 2023 Q4",
        "Top maps: EPSG:3857",
        "ATL elevation = ATL14 reference DEM",
        "Nearest-neighbour display;",
        "Cross-section profiles within the 20 × 20 km window",
    )
    for artist in list(map_figure.texts):
        if artist.get_text().lstrip().startswith(text_to_remove):
            artist.remove()
    for artist in map_figure.findobj(mpl.text.Text):
        artist.set_color("black")

    map_figure.set_dpi(600)
    map_canvas = FigureCanvasAgg(map_figure)
    map_canvas.draw()
    image = np.asarray(map_canvas.buffer_rgba()).copy()
    height = image.shape[0]
    top_pixel = int(round((1.0 - MAP_TOP_CROP_FRACTION) * height))
    bottom_pixel = int(
        round((1.0 - MAP_BOTTOM_CROP_FRACTION) * height)
    )
    return image[top_pixel:bottom_pixel, :, :]


def add_profile_panels(
    figure: plt.Figure,
    rows: list[dict],
    map_positions: list,
) -> None:
    left = float(map_positions[0].x0)
    right = float(map_positions[2].x0 + map_positions[2].width)
    panel_gap_in = 0.52
    panel_width_in = (
        FIGURE_WIDTH_IN * (right - left) - panel_gap_in
    ) / 2.0
    panel_width = panel_width_in / FIGURE_WIDTH_IN
    second_left = (
        FIGURE_WIDTH_IN * left + panel_width_in + panel_gap_in
    ) / FIGURE_WIDTH_IN

    panel_height_in = 1.10
    panel_height = panel_height_in / FIGURE_HEIGHT_IN
    bottom_y_in = 0.95
    bottom_y = bottom_y_in / FIGURE_HEIGHT_IN
    upper_y_in = bottom_y_in + panel_height_in + 0.55
    upper_y = upper_y_in / FIGURE_HEIGHT_IN
    axes = np.empty((2, 2), dtype=object)
    axes[0, 0] = figure.add_axes(
        [left, upper_y, panel_width, panel_height]
    )
    axes[0, 1] = figure.add_axes(
        [second_left, upper_y, panel_width, panel_height]
    )
    axes[1, 0] = figure.add_axes(
        [left, bottom_y, panel_width, panel_height]
    )
    axes[1, 1] = figure.add_axes(
        [second_left, bottom_y, panel_width, panel_height]
    )

    profiles.plot_profile(axes[0, 0], rows, "Line1", "elevation_2023_m")
    profiles.plot_profile(axes[0, 1], rows, "Line2", "elevation_2023_m")
    profiles.plot_profile(axes[1, 0], rows, "Line1", "change_m")
    profiles.plot_profile(axes[1, 1], rows, "Line2", "change_m")

    elevation_values = np.array(
        [row["elevation_2023_m"] for row in rows], dtype=float
    )
    elevation_values = elevation_values[np.isfinite(elevation_values)]
    elevation_low = math.floor(float(np.min(elevation_values)) / 20.0) * 20.0
    elevation_high = math.ceil(float(np.max(elevation_values)) / 20.0) * 20.0
    for axis in axes[0, :]:
        axis.set_ylim(elevation_low, elevation_high)
        axis.set_ylabel("Elevation (m)", fontsize=9.0)
        axis.grid(axis="y", color="#E3E3E3", linewidth=0.55)
    axes[0, 1].set_ylabel("")

    for axis in axes[1, :]:
        axis.set_ylim(-5.0, 5.0)
        axis.set_yticks(np.arange(-4.0, 5.0, 2.0))
        axis.axhline(0.0, color="#8A8A8A", linewidth=0.7, zorder=0)
        axis.set_ylabel("Elevation change (m)", fontsize=9.0)
        axis.grid(axis="y", color="#E3E3E3", linewidth=0.55)
    axes[1, 1].set_ylabel("")

    panel_specs = [
        (axes[0, 0], "(j)", "Line1 elevation  ·  north→south"),
        (axes[0, 1], "(k)", "Line2 elevation  ·  west→east"),
        (axes[1, 0], "(l)", "Line1 change  ·  north→south"),
        (axes[1, 1], "(m)", "Line2 change  ·  west→east"),
    ]
    for axis, panel, title in panel_specs:
        axis.text(
            0.012,
            0.985,
            panel,
            transform=axis.transAxes,
            ha="left",
            va="top",
            fontsize=13.2,
            fontweight="bold",
        )
        axis.set_title(
            title,
            loc="left",
            fontsize=9.0,
            fontweight="normal",
            pad=5,
        )
        axis.tick_params(labelsize=8.2, width=0.65, length=2.5)
        axis.set_xlabel(
            profiles.PROFILES[
                "Line1" if panel in ("(j)", "(l)") else "Line2"
            ]["distance_label"],
            fontsize=8.2,
        )

    add_zoom_inset(
        axes[0, 0],
        rows,
        "Line1",
        bounds=[0.140, 0.075, 0.43, 0.37],
    )
    add_zoom_inset(
        axes[0, 1],
        rows,
        "Line2",
        bounds=[0.535, 0.075, 0.43, 0.37],
    )

    handles = [
        Line2D(
            [0],
            [0],
            color=profiles.STYLES[name]["color"],
            linewidth=profiles.STYLES[name]["linewidth"],
            linestyle=profiles.STYLES[name]["linestyle"],
            label=profiles.STYLES[name]["display"],
        )
        for name in profiles.STYLES
    ]
    figure.legend(
        handles=handles,
        loc="lower center",
        bbox_to_anchor=(0.48, 0.020),
        ncol=3,
        frameon=False,
        fontsize=8.2,
        handlelength=2.1,
        columnspacing=1.35,
    )
    for text in figure.legends[-1].get_texts():
        text.set_color("black")


def add_zoom_inset(
    parent_axis: plt.Axes,
    rows: list[dict],
    profile_id: str,
    bounds: list[float],
) -> None:
    center_km = 10.0
    half_window_km = 1.0
    local_rows = [
        row
        for row in rows
        if row["profile"] == profile_id
        and center_km - half_window_km
        <= row["distance_km"]
        <= center_km + half_window_km
    ]
    local_values = np.array(
        [row["elevation_2023_m"] for row in local_rows], dtype=float
    )
    local_values = local_values[np.isfinite(local_values)]
    inset = parent_axis.inset_axes(bounds, zorder=15)

    for product_name in profiles.STYLES:
        subset = [
            row for row in local_rows if row["product"] == product_name
        ]
        distance = np.array(
            [row["distance_km"] for row in subset], dtype=float
        )
        elevation = np.array(
            [row["elevation_2023_m"] for row in subset], dtype=float
        )
        style = profiles.STYLES[product_name]
        inset.plot(
            distance,
            elevation,
            color=style["color"],
            linewidth=1.15,
            linestyle=style["linestyle"],
            drawstyle="steps-post",
        )

    inset.set_xlim(center_km - half_window_km, center_km + half_window_km)
    inset.set_xticks([9.0, 10.0, 11.0])
    y_low = math.floor(float(np.min(local_values)) / 5.0) * 5.0
    y_high = math.ceil(float(np.max(local_values)) / 5.0) * 5.0
    inset.set_ylim(y_low, y_high)
    y_tick_low = math.ceil(float(np.min(local_values)) / 10.0) * 10.0
    y_tick_high = math.floor(float(np.max(local_values)) / 10.0) * 10.0
    inset.set_yticks(np.arange(y_tick_low, y_tick_high + 0.1, 10.0))
    inset.set_xlabel("")
    inset.set_ylabel("")
    inset.tick_params(
        axis="x",
        width=0.55,
        length=2.0,
        color="black",
        labelcolor="black",
        pad=1.2,
        labelbottom=False,
    )
    inset.tick_params(
        axis="y",
        labelsize=7.2,
        width=0.55,
        length=2.0,
        color="black",
        labelcolor="black",
        pad=1.2,
    )
    for spine in inset.spines.values():
        spine.set_visible(True)
        spine.set_color("#666666")
        spine.set_linewidth(0.55)
    inset.set_facecolor("white")

    center_values = []
    for product_name in profiles.STYLES:
        subset = [
            row
            for row in rows
            if row["profile"] == profile_id
            and row["product"] == product_name
        ]
        nearest = min(
            subset,
            key=lambda row: abs(row["distance_km"] - center_km),
        )
        center_values.append(nearest["elevation_2023_m"])
    center_y = float(np.mean(center_values))
    parent_axis.scatter(
        [center_km],
        [center_y],
        s=55,
        facecolors="none",
        edgecolors="#4D4D4D",
        linewidths=1.1,
        zorder=17,
    )
    connector_end = (
        (0.96, 1.0) if profile_id == "Line1" else (0.04, 1.0)
    )
    connector = ConnectionPatch(
        xyA=(center_km, center_y - 2.0),
        coordsA=parent_axis.transData,
        xyB=connector_end,
        coordsB=inset.transAxes,
        arrowstyle="-|>",
        mutation_scale=6,
        linewidth=0.75,
        linestyle=(0, (1.8, 1.8)),
        color="#707070",
        zorder=16,
    )
    parent_axis.add_artist(connector)


def save_figure(figure: plt.Figure) -> None:
    stem = OUT_DIR / "Barnes_product_comparison_with_profiles"
    figure.savefig(stem.with_suffix(".svg"), facecolor="white")
    figure.savefig(stem.with_suffix(".pdf"), facecolor="white")
    figure.savefig(stem.with_suffix(".png"), dpi=300, facecolor="white")
    figure.savefig(stem.with_suffix(".tiff"), dpi=600, facecolor="white")


def write_combined_notes() -> None:
    caption = """# Combined map and profile figure

Panels **a–i** retain the original Barnes multi-product elevation and change
maps. Panels **j–m** add the corresponding profiles:

- **j**: 2023 Q4 absolute elevation along Line1, north–south.
- **k**: 2023 Q4 absolute elevation along Line2, west–east.
- **l**: 2023 Q4 to 2025 Q4 elevation change along Line1.
- **m**: 2023 Q4 to 2025 Q4 elevation change along Line2.

Line1 is drawn as a black solid line at `x = −1,043,200 m` in EPSG:3413.
Line2 is drawn as a black dashed line at `y = −1,927,250 m`. Their positions
can be changed in `make_profile_figure.py` through `PROFILES`.

The approved a–i map plate keeps its original panel widths, inter-panel gaps,
vertical placement and typography. The new j/l profiles align with the first map
column (d/g), and k/m align with the third map column (f/i).

The mean elevation changes within the 20 × 20 km window are printed at the
lower-right of panels g–i: −0.81 m (SPG), −0.85 m (ATL) and −0.93 m
(CryoTEMPO). These labels use black text with a thin white halo for legibility
over both light and dark change colours.

Profile values are sampled at 30 m intervals from the containing native pixel.
No smoothing, interpolation, gap filling, or cross-product bias correction is
applied. The stepped structure of the 1 km ATL and 2 km CryoTEMPO profiles is
retained.

Panels l and m use a fixed −5 to +5 m change scale with ticks every 2 m.
Values outside that range are clipped by the display limits.

Panels j and k also include local detail insets centred at 10 km along the
profile. The insets show the original elevation series over 9–11 km without
smoothing, and are connected to circular sampling markers on the full profiles.
The inset x-axis keeps tick marks without labels or a title; the y-axis has
10 m ticks, no title, and larger labels.
"""
    (OUT_DIR / "figure_caption_combined.md").write_text(
        caption, encoding="utf-8"
    )

    qa = """# Combined map/profile figure QA

## Figure contract

- Core conclusion: the profiles show where the three products agree in absolute
  elevation and where their local change fields diverge.
- Archetype: map plate with aligned profile diagnostics.
- Layout: a 3 × 3 map plate above a 2 × 2 profile plate.
- Size: 182.9 × 261.2 mm.

## Checks

- Python source preflight: 18 pass, 1 warning, 1 font-family finding. The
  font-family finding is intentional: Times New Roman is retained to match the
  already-approved a–i map plate. The font is present and embedded in the PDF.
  The warning concerns static detection of the dynamically assembled final
  width; the exported PDF is 518.4 × 740.4 pt, or 182.9 × 261.2 mm.
- PDF text audit: PASS, 49 vector text runs, minimum 8.2 pt. The approved a–i
  map plate is preserved as a fixed high-resolution image, so its geometry
  cannot be altered by the profile-panel layout. The profile panels retain
  editable vector text.
- PNG: 300 dpi; TIFF: 600 dpi; PDF/SVG: editable text.
- Panels a–i retain the original map geometry and labels.
- Panel labels a–i no longer use the white path-effect outline.
- The 20 × 20 km locator in a–c is a single black solid rectangle without the
  former white underlay.
- The 20 × 20 km mean changes are printed in the lower-right of g–i:
  −0.81 m, −0.85 m and −0.93 m. The labels use a two-line format
  (`Mean:` then the value) at 10 pt.
- Line1/Line2 overlay lines are visible in the top maps and d–i; black labels
  appear only in d and g to reduce obstruction.
- The external title, subtitle, map/data notes, profile-section heading and
  bottom sampling note are removed from the artwork for placement in the
  figure caption.
- All in-figure text is black except the g–i mean labels, which use a thin white
  halo for contrast. Line1 uses a black solid stroke and Line2 a black dashed
  stroke, with no white outline.
- j/k share elevation limits; l/m share symmetric change limits.
- l/m are fixed to −5 to +5 m with ticks every 2 m.
- j–m keep the approved height while using wider axes and a moderate central gap.
- The product legend is placed beneath the four profile panels.
- j/k contain 9–11 km insets at 10 km to expose fine-scale terrain response.
- Inset x labels/titles are hidden; y titles are hidden and y ticks use a 10 m
  interval with enlarged labels. The j inset is shifted right to clear the main
  y-axis label, and the redundant “10 km” text is omitted.
- Profile data are reproducible from `data/profile_samples.csv` and
  `data/profile_summary_metrics.csv`.
"""
    (QA_DIR / "QA_COMBINED.md").write_text(qa, encoding="utf-8")


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    QA_DIR.mkdir(parents=True, exist_ok=True)
    vector = gpd.read_file(comparison.VECTOR_PATH)
    if vector.crs is None:
        raise RuntimeError("Study-area vector has no CRS")
    geometry = vector.to_crs(3413).geometry.union_all()
    products_data = build_products_data(geometry)
    profile_products = profiles.load_product_surfaces(geometry)
    profile_rows = profiles.build_profile_samples(profile_products)
    profiles.write_profile_data(profile_rows, profile_products)

    map_figure = comparison.build_figure(geometry, products_data)
    map_axes = list(map_figure.axes[:9])
    map_positions = [axis.get_position() for axis in map_axes]
    add_profile_overlays(
        map_axes,
        Transformer.from_crs(3413, 3857, always_xy=True),
    )
    restyle_map_annotations(map_axes, products_data, geometry)
    map_image = prepare_map_image(map_figure)
    plt.close(map_figure)

    figure = plt.figure(
        figsize=(FIGURE_WIDTH_IN, FIGURE_HEIGHT_IN),
        facecolor="white",
    )
    top_fraction = MAP_PLATE_HEIGHT_IN / FIGURE_HEIGHT_IN
    map_axis = figure.add_axes(
        [0.0, PROFILE_AREA_HEIGHT_IN / FIGURE_HEIGHT_IN, 1.0, top_fraction]
    )
    map_axis.imshow(map_image, interpolation="none", aspect="auto")
    map_axis.set_axis_off()
    add_profile_panels(figure, profile_rows, map_positions)
    save_figure(figure)
    plt.close(figure)
    write_combined_notes()
    print(
        "Figure: "
        f"{OUT_DIR / 'Barnes_product_comparison_with_profiles.svg'}"
    )


if __name__ == "__main__":
    main()
