# TopoBPA

从原始表达计数推断细胞的相对通路转录活性。带网络的通路使用 PageRank 加权模型，基因集合使用普通模型，程序自动选择。

> GitHub 仓库名为 **TopoBRA**；安装后的 R 包名和主函数名均为 **TopoBPA**。

## 1. 安装（首次使用）

需要 R >= 4.1 和 C++ 编译工具链（Windows 使用与 R 版本匹配的 Rtools）。在 R 中运行：

```r
install.packages(c("remotes", "BiocManager", "posterior"))
BiocManager::install("KEGGREST", ask = FALSE, update = FALSE)
install.packages("cmdstanr", repos = c(
  "https://mc-stan.org/r-packages/", getOption("repos")
))
remotes::install_github("Sean-Guo-Xu/TopoBRA", upgrade = "never")

# 已安装 CmdStan 的用户可跳过这两行。
cmdstanr::check_cmdstan_toolchain()
cmdstanr::install_cmdstan()
```

## 2. 准备表达矩阵

`counts` 必须是 **基因 × 细胞** 的非负整数原始计数矩阵，支持普通矩阵和 Matrix 稀疏矩阵。行名为基因 ID，列名为细胞 ID；不要使用 log-normalized 表达。

```r
library(TopoBPA)
counts <- readRDS("counts.rds")  # 换成自己的原始计数矩阵文件
```

保留完整表达矩阵，程序会用它计算测序深度，再筛选通路基因。以下人类示例默认使用 gene SYMBOL，因此矩阵行名也应使用 SYMBOL。

## 3. 下载 KEGG 通路

```r
pathways <- download_kegg(
  organism = "hsa",
  pathway_ids = c("hsa04630", "hsa04010", "hsa03020"),
  source = "keggrest",
  cache_file = "kegg_hsa.rds"
)
```

这里直接访问 KEGG，分别获取 JAK-STAT、MAPK 和 RNA polymerase。已有匹配缓存会复用；需要重新下载时加 `refresh = TRUE`。也可直接用 `readRDS("kegg_hsa.rds")` 离线读取。

可选：安装 `graphite`、`AnnotationDbi`、`org.Hs.eg.db` 后，使用默认的 `source = "auto"` 优先读取 graphite 集合和缓存，缺少的指定通路再由 KEGG REST 补充。

## 4. 推断活性

```r
result <- TopoBPA(
  counts = counts,
  pathways = pathways,
  chains = 4,
  parallel_chains = 4,
  iter_warmup = 1000,
  iter_sampling = 1000,
  output_dir = "topobpa_results",
  seed = 20261204
)
```

首次拟合需要编译 Stan 模型。预热和正式采样次数均按每条链计算；可降低 `parallel_chains` 以减少同时运行的链数。

- 有技术批次时传入 `batch`，按表达矩阵列顺序排列；不要把处理组别当成技术批次。
- 默认自动选择正载荷锚定基因；也可用 `anchor_gene` 指定。它用于固定活性方向，不代表功能激活方向已经验证。
- 自定义通路也可直接传入 `igraph` 网络，或 `c("STAT1", "STAT2", "IRF9")` 这样的基因向量。

## 5. 查看和保存结果

```r
result$activity                  # 通路 × 细胞；正值活性 Z 的后验中位数
result$activity_summary          # 每个细胞的活性与后验区间
fit_diagnostics(result)          # 收敛与采样诊断
activity_scores(result, scale = "u")  # log 活性及区间

# 拟合结束后可直接读取，无需重新采样。
result <- readRDS("topobpa_results/result.rds")
```

输出目录自动保存 `result.rds`、`activity.csv`、`activity_summary.csv` 和 `diagnostics.csv`；各通路子目录保存基因权重、参数和后验抽样。

先查看 `strict_diagnostic_pass`：未通过时应增加采样并复查 R-hat、ESS、发散等指标。活性是相对转录潜变量，不能直接等同于功能活性或因果效应。

## 测试

在下载的仓库根目录运行 `testthat::test_local()`。本次版本验证：272 项断言通过，`R CMD check --no-manual` 为 `Status: OK`。三通路真实数据流程的 11 项功能检查通过；每链 500 次预热和 500 次正式采样的短链测试未全部满足严格收敛阈值。

更多参数见 `?TopoBPA` 和 `?download_kegg`；命令行入口位于 `inst/examples/run_topobpa.R`。
