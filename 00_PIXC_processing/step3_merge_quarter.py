"""
步骤3：逐月 _10mDiff.gpkg → 季度合并
=================================================
参考 merge_quarterly_v5.py，路径改为显式配置，并把 2026Q3 纳入季度定义。

输入 : INPUT_DIR / Barnes_PIXC_YYYYMM_10mDiff.gpkg
输出 : OUTPUT_DIR / Barnes_PIXC_YYYYQX.gpkg（单图层 layer="pixc_points"）

说明 :
  1) 逐月追加写入，单文件内存占用可控，避免 OOM。
  2) 断点续跑：已存在且非空的季度文件会自动跳过。
  3) 新增季度时，在 QUARTER_DEF 里加一行即可。
"""
from __future__ import annotations

import gc
import sys
import time
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

from pyogrio import read_dataframe as ogr_read

try:
    sys.stdout.reconfigure(line_buffering=True)
    sys.stderr.reconfigure(line_buffering=True)
except Exception:
    pass

# ============================================================
# 配置区（处理新数据时只需修改这里）
# ============================================================
INPUT_DIR = Path(r"G:\20260710Test\Barnes\Extract_output\PIXC3\DEM筛选")
OUTPUT_DIR = INPUT_DIR / "10mDiff_Quarter"

MAX_WORKERS = 2  # 并行季度数
LAYER_NAME = "pixc_points"

# 季度定义（新增季度在此追加）
QUARTER_DEF = {
    "2023Q3": ["202307", "202308", "202309"],
    "2023Q4": ["202310", "202311", "202312"],
    "2024Q1": ["202401", "202402", "202403"],
    "2024Q2": ["202404", "202405", "202406"],
    "2024Q3": ["202407", "202408", "202409"],
    "2024Q4": ["202410", "202411", "202412"],
    "2025Q1": ["202501", "202502", "202503"],
    "2025Q2": ["202504", "202505", "202506"],
    "2025Q3": ["202507", "202508", "202509"],
    "2025Q4": ["202510", "202511", "202512"],
    "2026Q1": ["202601", "202602", "202603"],
    "2026Q2": ["202604", "202605", "202606"],
    "2026Q3": ["202607", "202608", "202609"],
}


def merge_quarter(quarter_name: str, months: list) -> dict:
    """逐月读取、逐月追加写入，避免同时加载3个月数据到内存"""
    output_path = OUTPUT_DIR / f"Barnes_PIXC_{quarter_name}.gpkg"
    t0 = time.time()

    if output_path.exists() and output_path.stat().st_size > 0:
        sz = output_path.stat().st_size / 1024**2
        print(f"[{quarter_name}] 已存在，跳过 ({sz:.0f}MB)", flush=True)
        return {"quarter": quarter_name, "status": "skip", "size_mb": sz}

    input_files = [INPUT_DIR / f"Barnes_PIXC_{m}_10mDiff.gpkg" for m in months]
    for f in input_files:
        if not f.exists():
            print(f"[{quarter_name}] 缺失: {f.name}", flush=True)
            return {"quarter": quarter_name, "status": "error", "reason": f"缺失: {f.name}"}

    print(f"[{quarter_name}] 开始合并 {len(months)} 个月 (逐月追加)...", flush=True)
    total_points = 0

    try:
        for i, fpath in enumerate(input_files):
            t_read = time.time()
            gdf = ogr_read(str(fpath))
            pts = len(gdf)
            total_points += pts
            read_sz = fpath.stat().st_size / 1024**2
            print(f"[{quarter_name}] 读取 {months[i]}: {pts:,} pts ({read_sz:.0f}MB, {time.time()-t_read:.0f}s)", flush=True)

            mode = "w" if i == 0 else "a"
            t_write = time.time()
            gdf.to_file(output_path, driver="GPKG", mode=mode, layer=LAYER_NAME)
            print(f"[{quarter_name}] 写入 (mode={mode}): {time.time()-t_write:.0f}s", flush=True)

            del gdf
            gc.collect()

        elapsed = time.time() - t0
        sz = output_path.stat().st_size / 1024**2
        print(f"[{quarter_name}] ✓ 完成: {total_points:,} pts, {sz:.0f}MB, 耗时 {elapsed:.0f}s", flush=True)
        return {"quarter": quarter_name, "status": "done",
                "points": total_points, "size_mb": sz, "elapsed": elapsed}

    except Exception as e:
        traceback.print_exc()
        if output_path.exists():
            try:
                output_path.unlink()
            except Exception:
                pass
        return {"quarter": quarter_name, "status": "error", "reason": str(e)}


def main():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    print(f"[INFO] 输入: {INPUT_DIR}", flush=True)
    print(f"[INFO] 输出: {OUTPUT_DIR}", flush=True)
    print(f"[INFO] 季度数: {len(QUARTER_DEF)}, MAX_WORKERS={MAX_WORKERS}", flush=True)

    t_start = time.time()
    results = []

    with ProcessPoolExecutor(max_workers=MAX_WORKERS) as executor:
        futures = {
            executor.submit(merge_quarter, qname, months): qname
            for qname, months in QUARTER_DEF.items()
        }
        for future in as_completed(futures):
            result = future.result()
            results.append(result)
            if result["status"] == "skip":
                print(f"[汇总] {result['quarter']}: 跳过 (已存在)", flush=True)
            elif result["status"] == "done":
                print(f"[汇总] {result['quarter']}: 完成 ({result['points']:,} pts, "
                      f"{result['size_mb']:.0f}MB, {result['elapsed']:.0f}s)", flush=True)
            else:
                print(f"[汇总] {result['quarter']}: 失败 - {result.get('reason','')}", flush=True)

    total_elapsed = time.time() - t_start
    done = sum(1 for r in results if r["status"] in ("done", "skip"))
    errors = sum(1 for r in results if r["status"] == "error")
    total_pts = sum(r.get("points", 0) for r in results if r["status"] == "done")
    total_mb = sum(r.get("size_mb", 0) for r in results if r["status"] in ("done", "skip"))

    print(f"\n[INFO] ========== 全部完成 ==========", flush=True)
    print(f"[INFO] 成功/跳过: {done}/{len(QUARTER_DEF)}, 失败: {errors}", flush=True)
    print(f"[INFO] 总点数: {total_pts:,}", flush=True)
    print(f"[INFO] 总大小: {total_mb:.0f}MB ({total_mb/1024:.1f}GB)", flush=True)
    print(f"[INFO] 总耗时: {total_elapsed:.0f}s ({total_elapsed/60:.1f}min)", flush=True)

    for f in sorted(OUTPUT_DIR.glob("Barnes_PIXC_*.gpkg")):
        print(f"  {f.name}: {f.stat().st_size/1024**2:.0f}MB", flush=True)


if __name__ == "__main__":
    main()
