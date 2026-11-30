# -*- coding: utf-8 -*-
'''
=============================================================================
  ATL11 与 CommonPixel 统一提取脚本 (散点 + 折线共用)
=============================================================================
  运行环境: icesat_processing (h5py + pyproj + pandas + numpy)
    D:\\software\\Anaconda\\envs\\icesat_processing\\python.exe

  统一口径:
    1) 只用"季度中间月份"(2/5/8/11 月)的 ATL11 cycle;
       cycle 与季度的对应来自 ATL11 元数据中 ATL06 lineage 文件名日期。
    2) 参考周期和目标周期同时满足:
         quality_summary == 0
         h_corr 有限且 < 1e30
         h_corr_sigma 有限且 0 < sigma <= 15 m
         seg_count > 0
         fit_quality == 0
    3) 额外剔除 |dh| > 10 m 的明显异常点 (两类图完全一致)。
    4) 仅保留与 CommonPixel 30 m 网格相交的点。

  两条分析:
    - 散点: 相邻季度差分 dh = h(Q_late) - h(Q_early)
    - 折线: 相对 2023Q4 的累积变化 dh = h(Q) - h(2023Q4)

  输出:
    atl11_scatter_points.csv
    atl11_line_points.csv
    rgt_cycle_map.csv
    rgt_intersection_summary.csv
=============================================================================
'''

import os
import datetime

import h5py
import numpy as np
import pandas as pd
from pyproj import Transformer


ROOT = r"D:\Projects\20260123SWOT_Greenland\20260728变化分析"
ATL11_DIR = os.path.join(ROOT, "ATL11", "ATL11_Barnes")
COMPARABLE_CSV = os.path.join(ROOT, "ATL11", "ExtractOutput", "ATL11_Barnes_comparable_cycles.csv")
MASK_NPZ = os.path.join(ROOT, "ATL11", "ExtractOutput", "04Test2", "_common_pixel_mask.npz")
OUT_DIR = os.path.join(ROOT, "ATL11", "Test20261109")

QUARTERS = ["2023Q4", "2024Q1", "2024Q2", "2024Q3", "2024Q4",
            "2025Q1", "2025Q2", "2025Q3", "2025Q4", "2026Q1", "2026Q2"]
SCATTER_PAIRS = [(QUARTERS[i], QUARTERS[i + 1]) for i in range(len(QUARTERS) - 1)]
REF_Q = "2023Q4"
DH_OUTLIER = 10.0


def load_mask():
    z = np.load(MASK_NPZ)
    mask = z["mask"].astype(bool)
    gt = z["gt"]
    x0, dx, _, ytop, _, dy = [float(v) for v in gt]
    return mask, x0, dx, ytop, abs(dy)


def pixel_xy_to_colrow(x, y, x0, dx, ytop, dy, ncols, nrows):
    col = np.floor((x - x0) / dx).astype(np.int64)
    row = np.floor((ytop - y) / dy).astype(np.int64)
    ok = (col >= 0) & (col < ncols) & (row >= 0) & (row < nrows)
    return col, row, ok


def build_maps():
    comp = pd.read_csv(COMPARABLE_CSV, encoding="utf-8")
    comp = comp[comp["quarter_middle"] & comp["in_spg_period"]].copy()
    comp["RGT"] = comp["RGT"].astype(int)
    rgt_file = {}
    rgt_q2c = {}
    meta_rows = []
    for rgt, sub in comp.groupby("RGT"):
        rgt_file[rgt] = os.path.join(ATL11_DIR, sub["file"].iloc[0])
        rgt_q2c[rgt] = {
            f"{row.date[:4]}{row.quarter}": int(row.cycle)
            for row in sub.itertuples(index=False)
        }
        for row in sub.itertuples(index=False):
            meta_rows.append({
                "RGT": rgt,
                "quarter": f"{row.date[:4]}{row.quarter}",
                "cycle": int(row.cycle),
                "date": row.date,
                "file": row.file,
                "has_2023Q4": bool(f"{row.date[:4]}{row.quarter}" == REF_Q or REF_Q in rgt_q2c[rgt]),
            })
    return rgt_file, rgt_q2c, pd.DataFrame(meta_rows)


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
    mask, x0, dx, ytop, dy = load_mask()
    nrows, ncols = mask.shape
    transformer = Transformer.from_crs("EPSG:4326", "EPSG:3413", always_xy=True)

    rgt_file, rgt_q2c, meta_df = build_maps()
    print("候选 RGT (季度中间月份, SPG 期内):", sorted(rgt_file))

    scatter_rows = []
    line_rows = []
    usage = []

    for rgt in sorted(rgt_file):
        fp = rgt_file[rgt]
        q2c = rgt_q2c[rgt]
        print("RGT", rgt, "quarters:", list(q2c.keys()))
        with h5py.File(fp, "r") as f:
            cycle_array = np.asarray(f["/pt1/cycle_number"][:]).astype(int)
            pos = {int(c): i for i, c in enumerate(cycle_array)}

            for pair in ["pt1", "pt2", "pt3"]:
                g = f[pair]
                lat = g["latitude"][:]
                lon = g["longitude"][:]
                ref_pt = g["ref_pt"][:]
                fit_quality = g["ref_surf/fit_quality"][:]
                x, y = transformer.transform(lon, lat)
                col, row, ok = pixel_xy_to_colrow(x, y, x0, dx, ytop, dy, ncols, nrows)
                in_common = np.zeros(lat.shape, dtype=bool)
                in_common[ok] = mask[row[ok], col[ok]]
                if not in_common.any():
                    continue

                # 缓存本 RGT 本 pair 用到的 cycle
                cache = {}
                for q, c in q2c.items():
                    ci = pos.get(int(c))
                    if ci is None:
                        continue
                    h = g["h_corr"][:, ci]
                    sig = g["h_corr_sigma"][:, ci]
                    qa = g["quality_summary"][:, ci]
                    seg = g["cycle_stats/seg_count"][:, ci]
                    v = cycle_valid(h, sig, qa, seg, fit_quality) & in_common
                    cache[q] = (h, v)

                # 散点: 相邻季度差分
                for qe, ql in SCATTER_PAIRS:
                    if qe not in cache or ql not in cache:
                        continue
                    he, ve = cache[qe]
                    hl, vl = cache[ql]
                    valid = ve & vl
                    if not valid.any():
                        continue
                    idx = np.where(valid)[0]
                    dh = hl[idx] - he[idx]
                    keep = np.abs(dh) <= DH_OUTLIER
                    idx = idx[keep]
                    dh = dh[keep]
                    if idx.size == 0:
                        continue
                    scatter_rows.append(pd.DataFrame({
                        "RGT": rgt,
                        "pair_track": pair,
                        "ref_pt": ref_pt[idx].astype(int),
                        "latitude": lat[idx],
                        "longitude": lon[idx],
                        "x_3413": x[idx],
                        "y_3413": y[idx],
                        "q_early": qe,
                        "q_late": ql,
                        "cycle_early": int(q2c[qe]),
                        "cycle_late": int(q2c[ql]),
                        "dh_atl11": dh.astype(np.float64),
                    }))

                # 折线: 相对 2023Q4 的累积变化
                if REF_Q in cache:
                    href, vref = cache[REF_Q]
                    for q in QUARTERS:
                        if q not in cache:
                            continue
                        hq, vq = cache[q]
                        valid = vref if q == REF_Q else (vref & vq)
                        if not valid.any():
                            continue
                        idx = np.where(valid)[0]
                        dh = (np.zeros(idx.size, dtype=np.float64)
                              if q == REF_Q else (hq[idx] - href[idx]))
                        keep = np.abs(dh) <= DH_OUTLIER
                        idx = idx[keep]
                        dh = dh[keep]
                        if idx.size == 0:
                            continue
                        line_rows.append(pd.DataFrame({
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

        usage.append({
            "RGT": rgt,
            "file": os.path.basename(fp),
            "time_quarters": len(q2c),
            "has_2023Q4": REF_Q in q2c,
        })

    scatter = pd.concat(scatter_rows, ignore_index=True) if scatter_rows else pd.DataFrame()
    line = pd.concat(line_rows, ignore_index=True) if line_rows else pd.DataFrame()
    scatter.to_csv(os.path.join(OUT_DIR, "atl11_scatter_points.csv"), index=False, encoding="utf-8")
    line.to_csv(os.path.join(OUT_DIR, "atl11_line_points.csv"), index=False, encoding="utf-8")
    meta_df.to_csv(os.path.join(OUT_DIR, "rgt_cycle_map.csv"), index=False, encoding="utf-8")

    # 逐轨道统计
    usage_df = pd.DataFrame(usage)
    if not scatter.empty:
        ss = scatter.groupby("RGT").agg(
            scatter_records=("dh_atl11", "size"),
            scatter_quarters=("q_late", "nunique"),
        )
        usage_df = usage_df.merge(ss, on="RGT", how="left")
    if not line.empty:
        ll = line.groupby("RGT").agg(
            line_records=("dh_atl11", "size"),
            line_quarters=("quarter", "nunique"),
        )
        usage_df = usage_df.merge(ll, on="RGT", how="left")
    usage_df = usage_df.fillna(0)
    usage_df["used_scatter"] = usage_df.get("scatter_records", 0) > 0
    usage_df["used_line"] = usage_df.get("line_records", 0) > 0
    usage_df.to_csv(os.path.join(OUT_DIR, "rgt_intersection_summary.csv"), index=False, encoding="utf-8")

    print("\nscatter rows:", len(scatter))
    print("line rows:", len(line))
    print("\nRGT usage:")
    print(usage_df.to_string(index=False))


if __name__ == "__main__":
    main()
