# Barnes 三产品高程与二维变化细节对比图

## 主图

- `figures/Barnes_product_comparison.svg`：可编辑矢量主文件。
- `figures/Barnes_product_comparison.pdf`：投稿/审阅用的矢量 PDF。
- `figures/Barnes_product_comparison.png`：300 dpi 预览图。
- `figures/Barnes_product_comparison.tiff`：600 dpi LZW TIFF。

## 数据与复现

- `make_product_comparison.py`：完整绘图、统计与导出脚本。
- `data/product_comparison_metrics.csv`：三个产品的有效像元、覆盖率、变化量
  分位数和时间定义。
- `data/change_mean_statistics.csv`：全研究区和 20 × 20 km
  矩形框内的高程变化均值与中位数。
- `FIGURE_CONTRACT.md`：图件结论、证据链、完整性约束和审稿风险。
- `figure_caption.md`：可直接修改使用的英文图注草稿。
- `diagnose_change_signs.py`：三产品时间序列与变化符号诊断。
- `qa/change_sign_diagnostics.txt`：符号检查的完整输出。
- `qa/ATL_Q4_method.md`：ATL15 Q4 两端节点平均的公式与时间说明。
- `assets/north_arrow_ccby4.svg`：Font-GIS “North Arrow N” 原始矢量图，
  Jean-Marc Viglino，CC BY 4.0；图内已重着色。
- `exploration/`、`candidate_crops*.png` 与 `zoom_candidates.png`：候选窗口和
  设计阶段检查，不属于最终交付主图。

## 关键数值

- SPG DEM：2023Q4 至 2025Q4，原生分辨率 30 m，变化中位数 -1.47 m。
- ICESat-2 ATL14+ATL15：Q4 2023: 2023-10-02 + 2024-01-01 至 Q4 2025: 2025-10-01 + 2026-01-01，原生分辨率 1000 m，变化中位数 -1.59 m。
- CryoTEMPO-EOLIS：2023-11 至 2025-11，原生分辨率 2000 m，变化中位数 -1.89 m。

## 绘图口径

- 统一名义时间段：2023 年第四季度至 2025 年第四季度。
- 上排按 SPG DEM、ATL14+ATL15、CryoTEMPO-EOLIS 排列，三幅均为高程图。
- ATL14 和 ATL15 使用 006 版 NetCDF 重新解析的 TIFF；005 版 TIFF 已备份。
- ATL 高程按 `ATL14（100 m 参考 DEM 聚合到 1 km）+ ATL15 Δh` 计算。
- 上排 a–c 统一转换到 EPSG:3857；中间与下排使用 EPSG:3413 的局地细节窗口。
- 三幅高程图采用同一色带（250–1120 m）。
- 中间 d–f 为矩形示例框内的高程细节，下排 g–i 为同一窗口的高程变化。
- ATL15 的 Q4 值取相邻两个季度节点的等权平均：2023Q4 使用
  `2023-10-02` 与 `2024-01-01`，2025Q4 使用
  `2025-10-01` 与 `2026-01-01`。
- 006 版观测覆盖至 `2026-07-02`，上述四个节点均位于产品时间范围内。
- 三幅变化图采用同一地理位置、同一颜色范围 `-3` 到 `+3 m` 和最近邻显示。
- 2023Q4→2025Q4 的研究区共同有效像元中位变化为：
  SPG -1.47 m、ATL -1.59 m、
  CryoTEMPO -1.89 m。
- 全研究区共同有效像元的算术平均变化为：
  SPG -1.42 m、ATL -1.71 m、CryoTEMPO -1.84 m。
- 20 × 20 km 矩形框内的算术平均变化为：
  SPG -0.81 m、ATL -0.85 m、
  CryoTEMPO -0.93 m。
- SPG 空洞不插值、不填补；它们在覆盖图和细节图中均保留。
- 不做产品间偏差校正，图件用于比较覆盖与空间结构，而不是直接质量平衡核算。
- 全部文字使用 Times New Roman；所有地图均含比例尺，指北针仅绘于 (a)、(d)、(g)。
- 指北针采用 Font-GIS “North Arrow N” SVG 路径，Jean-Marc Viglino，
  CC BY 4.0；具体署名见 `assets/north_arrow_ATTRIBUTION.md`。
