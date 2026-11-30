# -*- coding: utf-8 -*-
'''
=============================================================================
  ATL11 整个 Barnes 冰川范围的高程变化提取 (4 条 RGT)
=============================================================================
  运行环境: icesat_processing (h5py + pyproj + geopandas + shapely)
    D:\\software\\Anaconda\\envs\\icesat_processing\\python.exe

  与 CommonPixel 折线使用完全相同的 4 条 RGT (781/789/842/850) 和 QC:
    quality_summary == 0
    h_corr 有限且 < 1e30
    h_corr_sigma 为 0-15 m
    seg_count > 0
    fit_quality == 0
  并同样剔除 |dh| > 10 m 的异常点。

  区别: 本脚本不做 CommonPixel 掩膜, 而是用 Barnes 冰帽边界
        (Basin/Barnes/Barnes_ice_cap_Dissolve.shp) 约束整个冰川范围。

  输出:
    atl11_wholeglacier_line_points.csv
    atl11_wholeglacier_summary.csv
=============================================================================
'''

import os

import h5py
import numpy as np
import pandas as pd
from pyproj import Transformer
import geopandas as gpd
from shapely import contains_xy


ROOT = r"D:\Projects\20260123SWOT_Greenland\20260728变化分析"
ATL11_DIR = os.path.join(ROOT, "ATL11", "ATL11_Barnes")
COMPARABLE_CSV = os.path.join(ROOT, "ATL11", "ExtractOutput", "ATL11_Barnes_comparable_cycles.csv")
GLACIER_SHP = r"D:\Projects\20260123SWOT_Greenland\Basin\Barnes\Barnes_ice_cap_Dissolve.shp"
OUT_DIR = os.path.join(ROOT, "ATL11", "Test20261109")

RGT_USE = [781, 789, 842, 850]
QUARTERS = ["2023Q4", "2024Q1", "2024Q2", "2024Q3", "2024Q4",
            "2025Q1", "2025Q2", "2025Q3", "2025Q4", "2026Q1", "2026Q2"]
REF_Q = "2023Q4"
DH_OUTLIER = 10.0


def build_maps():
    comp = pd.read_csv(COMPARABLE_CSV, encoding="utf-8")
    comp = comp[comp["quarter_middle"] & comp["in_spg_period"]].copy()
    comp["RGT"] = comp["RGT"].astype(int)
    rgt_file = {}
    rgt_q2c = {}
    for rgt, sub in comp.groupby("RGT"):
        if rgt not in RGT_USE:
            continue
        rgt_file[rgt] = os.path.join(ATL11_DIR, sub["file"].iloc[0])
        rgt_q2c[rgt] = {
            f"{row.date[:4]}{row.quarter}": int(row.cycle)
            for row in sub.itertuples(index=False)
        }
    return rgt_file, rgt_q2c


def cycle_valid(h, sigma, quality, seg, fit_quality):
    return (
        (quality == 0)
        & np.isfinite(h) & (h < 1e30)
        & np.isfinite(sigma) & (sigma > 0) & (sigma <= 15)
        & (seg > 0)
        & (fit_quality == 0)
    )


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    glacier = gpd.read_file(GLACIER_SHP).to_crs("EPSG:3413")
    poly = glacier.geometry.union_all() if hasattr(glacier.geometry, "union_all") else glacier.geometry.unary_union
    print("glacier bounds:", poly.bounds)

    rgt_file, rgt_q2c = build_maps()
    print("RGTs:", sorted(rgt_file))
    transformer = Transformer.from_crs("EPSG:4326", "EPSG:3413", always_xy=True)

    rows = []
    for rgt in sorted(rgt_file):
        q2c = rgt_q2c[rgt]
        if REF_Q not in q2c:
            print("skip RGT", rgt, "no 2023Q4")
            continue
        print("RGT", rgt, "quarters:", list(q2c.keys()))
        with h5py.File(rgt_file[rgt], "r") as f:
            cycle_array = np.asarray(f["/pt1/cycle_number"][:]).astype(int)
            pos = {int(c): i for i, c in enumerate(cycle_array)}
            ref_ci = pos.get(int(q2c[REF_Q]))
            if ref_ci is None:
                continue

            for pair in ["pt1", "pt2", "pt3"]:
                g = f[pair]
                lat = g["latitude"][:]
                lon = g["longitude"][:]
                ref_pt = g["ref_pt"][:]
                fit_quality = g["ref_surf/fit_quality"][:]
                x, y = transformer.transform(lon, lat)
                inside = contains_xy(poly, x, y)
                if not inside.any():
                    continue

                h_ref = g["h_corr"][:, ref_ci]
                sig_ref = g["h_corr_sigma"][:, ref_ci]
                qa_ref = g["quality_summary"][:, ref_ci]
                seg_ref = g["cycle_stats/seg_count"][:, ref_ci]
                v_ref = cycle_valid(h_ref, sig_ref, qa_ref, seg_ref, fit_quality) & inside

                for q in QUARTERS:
                    if q not in q2c:
                        continue
                    if q == REF_Q:
                        valid = v_ref
                    else:
                        ci = pos.get(int(q2c[q]))
                        if ci is None:
                            continue
                        h_q = g["h_corr"][:, ci]
                        sig_q = g["h_corr_sigma"][:, ci]
                        qa_q = g["quality_summary"][:, ci]
                        seg_q = g["cycle_stats/seg_count"][:, ci]
                        v_q = cycle_valid(h_q, sig_q, qa_q, seg_q, fit_quality) & inside
                        valid = v_ref & v_q
                    if not valid.any():
                        continue
                    idx = np.where(valid)[0]
                    dh = (np.zeros(idx.size, dtype=np.float64)
                          if q == REF_Q else (h_q[idx] - h_ref[idx]))
                    keep = np.abs(dh) <= DH_OUTLIER
                    idx = idx[keep]
                    dh = dh[keep]
                    if idx.size == 0:
                        continue
                    rows.append(pd.DataFrame({
                        "RGT": rgt,
                        "pair_track": pair,
                        "ref_pt": ref_pt[idx].astype(int),
                        "latitude": lat[idx],
                        "longitude": lon[idx],
                        "x_3413": x[idx],
                        "y_3413": y[idx],
                        "quarter": q,
                        "cycle": int(q2c[q]),
                        "dh_atl11": dh.astype(np.float64),
                    }))

    if not rows:
        print("no rows")
        return
    df = pd.concat(rows, ignore_index=True)
    csv = os.path.join(OUT_DIR, "atl11_wholeglacier_line_points.csv")
    df.to_csv(csv, index=False, encoding="utf-8")

    summary = df.groupby("quarter").agg(
        n_points=("dh_atl11", "size"),
        ATL11_mean=("dh_atl11", "mean"),
        ATL11_std=("dh_atl11", lambda s: s.std(ddof=1)),
    ).reindex(QUARTERS).reset_index()
    summary.to_csv(os.path.join(OUT_DIR, "atl11_wholeglacier_summary.csv"), index=False, encoding="utf-8")

    print("\nwhole-glacier rows:", len(df))
    print(summary.round(6).to_string(index=False))
    print("\nper RGT:")
    print(df.groupby("RGT").agg(n=("dh_atl11", "size"),
                                 quarters=("quarter", "nunique")).to_string())
    print("  ->", csv)


if __name__ == "__main__":
    main()
