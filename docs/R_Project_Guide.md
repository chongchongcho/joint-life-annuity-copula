# 联合生存年金风险量化：最终 R 工程

**题目：** 基于 Lee–Carter 模型与 Copula 相依结构的联合生存年金风险量化  
**合同：** 两名均为 45 岁的被保险人，50 年期、每年期初给付 1 元、固定贴现率 3%  
**数据：** 澳大利亚 Human Mortality Database（HMD）`Mx_1x1`，1921—2021 年

本工程从原始 HMD 文本文件出发，一键完成数据清洗、分性别 Lee–Carter 拟合与预测、队列边际生存概率、四族生存 Copula、年金定价、年度与年龄组分解、14 张英文图件以及自动核查。最终版本在原有 Clayton、Frank 基础上新增 **Gumbel、Gaussian**，共 **17 个情景**：

\[
1\ \text{个独立基准}+4\ \text{个 Copula 族}\times4\ \text{个 Kendall's }\tau=17.
\]

## 1. 环境与运行

### 1.1 最终实际运行环境

- R 4.3.3，Ubuntu 24.04 x86_64；
- `copula 1.1-7`、`ggplot2 4.0.5`、`dplyr 1.2.1`、`tidyr 1.3.2`、`readr 2.2.0`；
- `patchwork 1.3.2`、`scales 1.4.0`、`mvtnorm 1.5-0`、`ragg 1.6.0`。

完整版本与 `sessionInfo()` 见 `output/logs/run_log.txt`。程序使用确定性解析计算，不依赖随机模拟；仍固定 `SEED <- 20261214L` 作为复现保险。

### 1.2 安装依赖

在 R 中执行：

```r
install.packages(c(
  "copula", "ggplot2", "dplyr", "tidyr", "readr",
  "patchwork", "scales", "mvtnorm", "ragg"
))
```

`copula` 的依赖会自动安装。Linux 若从源码安装相关包，可能需要系统提供 GSL、Cairo 和字体开发库；Windows/macOS 通常可直接使用 CRAN 二进制包。

### 1.3 一键运行与独立复核

在系统终端中执行：

```bash
Rscript main.R
Rscript tests/independent_verification.R
```

`main.R` 会自动切换到脚本所在目录，因此也可以从其他工作目录使用脚本路径调用。默认 `RUN_REPRODUCTION <- TRUE`，主流程会在临时干净副本中启动第二个 R 进程，重跑全部分析并比对核心数值输出。

主要步骤：

1. 数据清洗与 A1—A12 数据质量检查，不通过即停止；
2. 男女分别拟合 Lee–Carter 模型并计算诊断量；
3. 预测 2022—2071 年死亡率，构造 45 岁队列边际生存概率；
4. 计算四族参数、尾部相依系数及联合生存概率；
5. 计算 17 个情景的精算现值及相对独立基准的调整；
6. 完成逐年和五个年龄组的贴现贡献分解；
7. 生成 15 个矢量 PDF 与 15 个 320 dpi PNG；
8. 执行 C01—C46 全部核查并写入日志。

## 2. 目录结构

```text
project/
├── main.R                         一键运行入口
├── R/
│   ├── 00_config.R                全局参数与依赖
│   ├── 01_data_import.R           HMD 读取、清洗与数据质量检查
│   ├── 02_lc_fit.R                Lee–Carter 拟合与年龄段 RMSE
│   ├── 03_lc_forecast.R           随机游走外推与死亡率预测
│   ├── 04_survival.R              队列对角线边际生存概率
│   ├── 05_copula.R                四族参数映射、生存 Copula 与尾部相依
│   ├── 06_annuity.R               年金现值及独立基准偏差
│   ├── 07_decomposition.R         年度、累计与年龄组分解
│   ├── 08_tables.R                结果表格式化与输出
│   ├── 09_plots.R                 14 张全英文出版级图件
│   ├── 10_checks.R                C01—C46 自动核查
│   └── 11_reproduction.R          第二进程复现与 MD5 比对
├── data/
│   ├── raw/Mx_1x1 Australia.txt   原始 HMD 数据
│   └── processed/mx_aus_1x1.csv   0—100 岁拟合面板
├── output/
│   ├── fit_lc_female.rds
│   ├── fit_lc_male.rds
│   ├── tables/                    9 张核心结果表
│   ├── figures/                   15 PDF + 15 PNG
│   └── logs/                      数据、核查、复现和独立验证日志
├── tests/independent_verification.R
├── docs/阶段三_核查与复现结论.md
└── README.md
```

## 3. 固定模型口径

### 3.1 数据与边际死亡率

- 原始文件有 11,211 个“年龄—年份”行；剔除 `110+` 后为 11,110 行。
- 拟合年龄为 0—100 岁，年份为 1921—2021 年，每性别形成 $101\times101=10{,}201$ 个观测。
- 不使用 Total 列；拟合面板内无缺失、零值或负死亡率。
- 男女分别拟合
  \[
  \log m_{x,t}=a_x+b_xk_t+\varepsilon_{x,t},\qquad
  \sum_xb_x=1,\quad\sum_tk_t=0.
  \]
- $k_t$ 使用带漂移随机游走的中心外推，漂移由首末期估计。
- 中心死亡率转换为 $q_{x,t}=1-e^{-m_{x,t}}$。
- 队列生存概率沿对角线计算：
  \[
  S_g(k)=\prod_{j=0}^{k-1}\left(1-\widehat q_{45+j,2021+j}^{(g)}\right).
  \]
- 预测表覆盖 2022—2071 共 50 个未来年份；定价实际使用 2021 年观测及 2022—2070 年预测，2071 年预测不进入价格。

### 3.2 Copula 与产品

生存 Copula 统一采用

\[
\widehat C(u,v)=u+v-1+C(1-u,1-v),\qquad
p_k^C=\widehat C(S_m(k),S_f(k)).
\]

| 族 | 共同 $\tau$ 参数化 | 生存 Copula 尾部特征 |
|---|---|---|
| Clayton | $\theta=2\tau/(1-\tau)$ | 上尾相依 $\lambda_U^S=2^{-1/\theta}$ |
| Gumbel | $\theta=1/(1-\tau)$ | 下尾相依 $\lambda_L^S=2-2^{1/\theta}$ |
| Frank | 由 Debye 函数数值反求 | 无渐近尾部相依 |
| Gaussian | $\rho=\sin(\pi\tau/2)$ | 无渐近尾部相依、径向对称 |

$\tau$ 网格为 $0.2,0.4,0.6,0.8$；$\tau=0.8$ 为压力情景，不是置信上界。Gaussian 手写路径使用 `mvtnorm::pmvnorm`，并与 `copula::normalCopula()` 交叉验证。

年金精算现值与分解为

\[
A=\sum_{k=0}^{49}v^kp_k,\quad v=1/1.03,
\]
\[
\delta_k=p_k^C-p_k^{\mathrm{ind}},\quad
d_k=v^k\delta_k,\quad
\Delta A=\sum_{k=0}^{49}d_k.
\]

年龄组为 45—54、55—64、65—74、75—84、85—94 岁。分解表保留独立情景行，其增量为 0，占比因分母为 0 而记为 `NA`。

## 4. 输出文件

### 4.1 数值表

| 文件 | 内容与规模 |
|---|---|
| `tab_lc_params.csv` | 男女 $a_x,b_x,k_t$ 长表，606 行 |
| `tab_lc_diag.csv` | 方差解释比例、RMSE、漂移、五年龄组 RMSE，2 行 |
| `tab_mx_forecast.csv` | 2021 观测与 2022—2071 预测，5,100 行 |
| `tab_S_marginal.csv` | $k=0,\ldots,50$ 的男女边际生存概率，51 行 |
| `tab_copula_params.csv` | 17 情景参数、$\tau$ 回算与尾部系数 |
| `tab_joint_surv.csv` | 17 情景 × 51 个期限，867 行 |
| `tab_price_main.csv` | 17 情景精算现值、$\Delta A$ 与偏差百分比 |
| `tab_decomp_yearly.csv` | 17 情景 × 50 个给付年度，含独立/Copula 年度贴现给付价值与增量，850 行 |
| `tab_stage_contrib.csv` | 17 情景 × 5 年龄组，含独立价值、Copula 价值及增量占比，85 行 |

结果表概率、现值和参数保留 6 位小数，百分比保留 4 位小数。下游 Copula 与估值从已落盘的 `tab_S_marginal.csv` 读回，确保边际来源唯一；因此论文和报告统一引用交付表值。

### 4.2 图件

每图同时提供 PDF 与 PNG：

1. `fig_lc_ax`；2. `fig_lc_bx`；3. `fig_lc_kt`；
4. `fig_mx_forecast`；5. `fig_surv_marginal`；
6. `fig_joint_surv_indep`；7. `fig_tau_price`；8. `fig_deltaA_tau`；
9. `fig_joint_surv_family`；10. `fig_delta_k`；11. `fig_dk_year`；
12. `fig_Dk_cum`；13. `fig_stage_contrib`；14. `fig_tail_dependence`；
15. `fig_annual_decomp`（$\tau=0.4$ 时独立与四族年度贴现给付价值及增量）。

所有标题、坐标轴、图例均为英文，采用色盲友好配色并辅以线型区分。每次运行先清理旧图，避免更名前的图件残留。

## 5. 核查与复现结论

- 数据质量：**A1—A12，12/12 通过**。
- 主核查：**C01—C46，46/46 通过**。
- 手写 Copula 与 R `copula` 包最大绝对差：$4.441\times10^{-16}$。
- 四族参数反算最大 $\tau$ 误差：$1.188\times10^{-14}$。
- 两条分解恒等式全精度最大误差：约 $2.442\times10^{-15}$。
- 独立复核价格与六位小数交付表最大差：$4.72\times10^{-7}$。
- 两次干净运行：**12 个核心数值 CSV/RDS 文件逐字节一致，差异 0 个**。
- 图件：**15 个 PDF + 15 个 PNG 均存在且非空**，并完成视觉渲染复核。

复现比对不含运行日志、PDF 和 PNG：日志含时间，图形文件可能含设备、字体或时间元数据。图件由 C46 完整性检查和人工渲染检查覆盖，不把字节不同误判为数值不可复现。

相关证据：

- `output/logs/data_quality_check.csv`
- `output/logs/check_results.csv`
- `output/logs/reproducibility_check.csv`
- `output/logs/independent_verification.txt`
- `output/logs/run_log.txt`

## 6. 核心结果

独立基准精算现值为 **21.527020**。四族主要价格如下：

| $\tau$ | Clayton | Frank | Gumbel | Gaussian |
|---:|---:|---:|---:|---:|
| 0.2 | 21.970306 | 21.795648 | 21.772157 | 21.817060 |
| 0.4 | 22.407573 | 22.085775 | 22.062447 | 22.150422 |
| 0.6 | 22.735173 | 22.387092 | 22.397344 | 22.506090 |
| 0.8 | 22.901288 | 22.682517 | 22.747990 | 22.826870 |

所有正相依情景均提高联合生存年金价值，但相同 $\tau$ 不代表相同价格，族间价差对 $\tau$ 也非单调。HMD 汇总数据只能识别边际死亡率，不能估计夫妻 $\tau$ 或统计选择 Copula 族；族与 $\tau$ 均为显式情景假设。不同人口、投保年龄、期限和贴现率下的族排序应重新计算，不应直接外推。
