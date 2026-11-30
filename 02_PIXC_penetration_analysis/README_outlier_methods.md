# DiffATL06 异常值剔除方法说明

对 10 m / ±1 天穿透性点云，按季度独立对 `DiffATL06` 做异常值剔除。
代码：`outlier_methods.py`；结果存放在同名的 5 个子文件夹内，
根目录 `Outlier_Methods_Comparison.xlsx` 为全方法对比表。

## 方法

| 子文件夹 | 方法 | 说明 |
|---|---|---|
| `Median_MAD3` | 中位数 ± 3×1.4826×MAD | 稳健，对异常值不敏感（推荐） |
| `IQR_3` | Tukey 围栏 `[Q1-3IQR, Q3+3IQR]` | 稳健四分位法 |
| `Percentile_1_99` | 截断 `[P1, P99]` | 固定比例截尾 |
| `Absolute_2m` | `|DiffATL06| <= 2 m` | 物理绝对阈值 |
| `Sigma3` | `|x-mean| <= 3σ` | 经典标准差法（对照，易受异常值影响） |
| `Sigma1` | `|x-mean| <= 1σ` | 经典 1 倍标准差（对照，较激进） |

## 每个子文件夹内容

- 12 个季度剔除后点云 `Barnes_PIXC_YYYYQX.gpkg`
- `Statistics_<method>.xlsx`（分季度统计表）
- `Bias_Boxplot_12Q_violin.png`、`Count_Bar_12Q.png`

## 运行

```powershell
& "D:\software\Anaconda\envs\PixcDust\python.exe" "G:\20260710Test\Barnes\Extract_output\PIXC3\DEM_output\PIXC_analysis_v2\10m_±1day_PIXC\outlier_methods.py"
```

## 结论（本数据）

对比 5 种方法，`Median_MAD3` 的 RMSE / MAE 最低且最稳定（例如 2023Q4 的
RMSE 由未剔除时的 0.96 m 降到 0.57 m，2025Q2 由 1.22 m 降到 0.50 m），
而 Bias 在各方法间基本稳定在 -0.35 m 左右，说明负偏差是系统性的穿透信号，
不是异常值造成的。建议采用 `Median_MAD3` 作为穿透性分析的默认剔除方法。
