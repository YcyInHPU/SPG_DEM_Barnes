# Barnes 冰川 SWOT PIXC 数据处理工作流

本目录包含一套可复用的三步处理流程，用于把新下载的 SWOT L2_HR_PIXC 的 NC 文件
处理成「季度筛选后的点云 GPKG」。每次拿到新一期数据，只需按下面的「复用方法」
改配置、依次运行三个脚本即可，不必重新推导每一步。

## 整体流程

```
SWOT PIXC *.nc
   │  step1_extract_pixc.py
   ▼
Barnes_PIXC_YYYYMM.gpkg          （逐月，单图层，10 字段）
   │  step2_dem_diff.py
   ▼
Barnes_PIXC_YYYYMM_10mDiff.gpkg  （逐月，|Diff|<10m 筛选版）
   │  step3_merge_quarter.py
   ▼
Barnes_PIXC_YYYYQX.gpkg          （季度合并）
```

## 目录与文件约定

| 路径 | 说明 |
| --- | --- |
| `SWOT_L2_HR_PIXC_D\` | 原始 NC 文件根目录（新一期通常放在子文件夹，如 `2026Q3`） |
| `VectorBoundary\Barnes_ice_cap.gpkg` | Barnes 冰川矢量边界 |
| `Extract_output\PIXC3\` | 步骤1输出（逐月点云） |
| `Extract_output\PIXC3\DEM筛选\ArcticDEM_Barnes_correct.tif` | 步骤2用到的 DEM（EPSG:3413，2m） |
| `Extract_output\PIXC3\DEM筛选\` | 步骤2输出（逐月 10mDiff 筛选版） |
| `Extract_output\PIXC3\DEM筛选\10mDiff_Quarter\` | 步骤3输出（季度合并） |

## 环境依赖

- Python 解释器：`D:\software\Anaconda\envs\Test1\python.exe`
- 主要包：`geopandas`、`pyogrio`、`rasterio`、`shapely`、`pyproj`、`netCDF4`、`numpy`、`pandas`
- 内存：机器约 63.5 GB，DEM 约 10 GB 会加载进共享内存，脚本默认 `MAX_WORKERS=2` 控制内存

## 各步骤说明

### 步骤1：NC 提取为逐月点云（`step1_extract_pixc.py`）

- 输入：`NC_DIR` 目录下所有 `*.nc`
- 输出：`Barnes_PIXC_YYYYMM.gpkg`，单图层 `pixc_points`
- 字段：`longitude, latitude, height, geoid, wse, classification, sig0, geolocation_qual, time, geometry`
  - `time` 为 `YYYYMMDDHH` 整数，从文件名 `_YYYYMMDDTHHMMSS_` 解析
- 筛选条件：`classification == 4` 且 `sig0 > 0`
- `wse = height - geoid - solid_earth_tide - pole_tide - load_tide`（load_tide 取 `load_tide_fes`，缺失回退 `load_tide_got`）
- 空间裁剪：先 bbox 粗筛，再 `shapely.intersects_xy` 精确相交冰川边界

### 步骤2：DEM 高程提取 + Diff 筛选（`step2_dem_diff.py`）

- 输入：`Barnes_PIXC_YYYYMM.gpkg`
- 输出：`Barnes_PIXC_YYYYMM_10mDiff.gpkg`
- 处理：点云坐标从 EPSG:4326 投影到 EPSG:3413，用 DEM 数组索引采样，写入 `DEM` 字段
- `Diff = height - DEM`（两者均为椭球高，**不做高程基准转换**）
- 只保留 `|Diff| < 10` 的点
- DEM 一次性加载进共享内存，多个 worker 共享同一份物理内存

### 步骤3：季度合并（`step3_merge_quarter.py`）

- 输入：三个月的 `Barnes_PIXC_YYYYMM_10mDiff.gpkg`
- 输出：`Barnes_PIXC_YYYYQX.gpkg`
- 逐月追加写入（`mode="w"` 后 `"a"`），避免同时加载三个月数据导致内存溢出

## 复用方法（处理新一期数据）

1. 把新下载的 NC 文件放到某个目录（如 `SWOT_L2_HR_PIXC_D\2026Q4`）。
2. 打开 `step1_extract_pixc.py`，把 `NC_DIR` 改成该目录；运行（输出会自动落到 `PIXC3`）。
3. 运行 `step2_dem_diff.py`：无需改路径，脚本会自动扫描 `PIXC3` 下所有 `Barnes_PIXC_20*.gpkg`，已有 `_10mDiff` 的自动跳过，只处理新增月份。
4. 打开 `step3_merge_quarter.py`，在 `QUARTER_DEF` 里新增一行季度（如 `"2026Q4": ["202610","202611","202612"]`）；运行。

三个脚本都带「断点续跑」逻辑：已存在且非空的输出文件会自动跳过，中断后重新运行即可续上。

## 运行命令示例

```powershell
& "D:\software\Anaconda\envs\Test1\python.exe" -u "G:\20260710Test\Barnes\Extract_output\workflow\step1_extract_pixc.py" *> "G:\20260710Test\Barnes\Extract_output\workflow\step1.log"
& "D:\software\Anaconda\envs\Test1\python.exe" -u "G:\20260710Test\Barnes\Extract_output\workflow\step2_dem_diff.py" *> "G:\20260710Test\Barnes\Extract_output\workflow\step2.log"
& "D:\software\Anaconda\envs\Test1\python.exe" -u "G:\20260710Test\Barnes\Extract_output\workflow\step3_merge_quarter.py" *> "G:\20260710Test\Barnes\Extract_output\workflow\step3.log"
```

## 注意事项

- 步骤2 的 `Diff` 不含高程基准转换，因为 ArcticDEM 与 SWOT 的 `height` 均为椭球高。
- NC 文件放在子目录时，步骤1 的 `NC_DIR` 必须指向该子目录（脚本用 `glob("*.nc")` 只扫描该目录顶层）。
- 多进程在 Windows 下通过 `ProcessPoolExecutor` 启动，主脚本需在 `if __name__ == "__main__"` 保护下运行。
- 个别 NC 文件可能损坏，步骤1 会对单文件做 try/except 跳过并记录 `[WARN]`，不影响整体。
