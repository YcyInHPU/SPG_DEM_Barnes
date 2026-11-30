# 点云穿透性分析（10 m 距离 × ±1 天时间窗口）

本流程基于 `Penetration_analysis` 文件夹下的以往处理方法，用于点云穿透性分析。
输入为 20 m 范围内、同季度匹配且**未做异常值剔除**的 SWOT PIXC 点云，
筛选出距离 ATL06 10 m 以内、且时间差 ±1 天以内的点云，并绘制穿透性分析图。

## 1. 筛选条件

对每个季度的点云：

- `Distance <= 10 m`（到最近 ATL06 点的水平距离）
- `time_diff <= 1` 天（PIXC.time 与 ATL06time 相差的绝对天数，即 ±1 天窗口）

其中 `DiffATL06 = PIXC.height - ATL06.h_li`（均为 WGS84 椭球高）。
不再做 1 倍标准差异常值剔除（SPG DEM 构建算法在多步处理时已剔除异常值）。

## 2. 输入 / 输出

- 输入：`PIXC_analysis_v2/20m_PIXC/Barnes_PIXC_YYYYQX.gpkg`
- 输出目录：`PIXC_analysis_v2/10m_±1day_PIXC`
  - 逐季度筛选点云：`Barnes_PIXC_YYYYQX.gpkg`
  - 合并图层：`Barnes_PIXC.gpkg`（12 个图层）
  - 属性表：`Barnes_PIXC.xlsx`（12 个标签页）
  - 统计表：`Statistics_10m_1day.xlsx`
  - 图片：`Bias_Boxplot_12Q_violin.png`、`Count_Bar_12Q.png`
  - 代码：`filter_10m_1day.py`、`merge_plot_10m_1day.py`
  - 本文档：`README.md`

## 3. 运行方法

Python 环境：`D:\software\Anaconda\envs\PixcDust\python.exe`

```powershell
# 第一步：筛选 10 m / 1 天，并生成统计表
& "D:\software\Anaconda\envs\PixcDust\python.exe" "G:\20260710Test\Barnes\Extract_output\PIXC3\DEM_output\PIXC_analysis_v2\10m_±1day_PIXC\filter_10m_1day.py"

# 第二步：合并图层、导出属性表、绘图
& "D:\software\Anaconda\envs\PixcDust\python.exe" "G:\20260710Test\Barnes\Extract_output\PIXC3\DEM_output\PIXC_analysis_v2\10m_±1day_PIXC\merge_plot_10m_1day.py"
```

## 4. 可修改参数

- `filter_10m_1day.py`：`DISTANCE_MAX`（默认 10 m）、`TIME_DIFF_MAX`（默认 1 天）、
  `SRC_DIR` / `DST_DIR`。
- `merge_plot_10m_1day.py`：`EXCLUDE_QUARTERS`（默认排除稀疏季度 2023Q3）。

## 5. 注意事项

- 高程差用椭球高 `height - h_li`，不要用 `wse - h_orthmet`（大地水准面模型不同会引入偏差）。
- `time_diff` 是绝对天数，±1 天即 `time_diff <= 1`。
- S1/S2 与 sig0dB 相关图（Scatter/Hexbin）需要额外提取 Sentinel-1/2 数据，本流程未包含。
