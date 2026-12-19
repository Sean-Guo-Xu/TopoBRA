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
  iter_warmup = 1000,
  iter_sampling = 1000,
  refresh = 50,
  output_file = "results/GSE132465.rds",
  seed = 20261204
)
```

默认使用 4 核，每条通路跑 4 条链。预热和采样次数按每条链计算。需要单核运行时设置 `cores = 1`。

多进程运行时，链按通路顺序排队。设置 `cores = 8` 时，前两条通路先各跑 4 条链，最先空闲的进程接着跑第 3 条通路的第 1 条链。结果仍按输入顺序排列。首次运行会先编译所需的 Stan 模型。

R 控制台会显示拟合进度。`refresh = 50` 表示每条链约每 50 次迭代报告一次，默认间隔为 100，设为 0 关闭迭代提示。百分比按单条链的预热和采样总次数计算。

```text
[hsa04630] Chain 1/4 Iteration:  500 / 2000 [ 25%]  (Warmup)
[hsa04010] Chain 2/4 Iteration: 1500 / 2000 [ 75%]  (Sampling)
```

单条通路可显式设 `parallel_chains = 4` 并行跑链。每个进程都会占用内存，大数据可先从较小的 `cores` 开始。

- 有技术批次时传入 `batch`，按表达矩阵列顺序排列；不要把处理组别当成技术批次。
- 默认自动选择正载荷锚定基因；也可用 `anchor_gene` 指定。它用于固定活性方向，不代表功能激活方向已经验证。
- 自定义通路也可直接传入 `igraph` 网络，或 `c("STAT1", "STAT2", "IRF9")` 这样的基因向量。

## 5. 查看和保存结果

```r
result$activity                  # 通路 × 细胞；正值活性 Z 的后验中位数
result$activity_summary          # 每个细胞的活性与后验区间
result$output_file               # 本次保存的文件路径
result$diagnostics_file          # 同目录下的收敛诊断 CSV
fit_diagnostics(result)          # 收敛与采样诊断
activity_scores(result, scale = "u")  # log 活性及区间

# 以后可直接读取每条通路的打分和参数汇总
results <- readRDS("results/GSE132465.rds")
names(results)
head(results[["hsa04630"]]$scores)
head(results[["hsa04630"]]$summary)

# 运行中也可以查看已完成的通路
report <- read.csv("results/GSE132465_diagnostics.csv")
report[!report$strict_diagnostic_pass %in% TRUE, ]
```

每条通路的全部链完成并汇总成功后，主进程会更新两个文件。

- `GSE132465.rds` 按通路保存 `scores`（带细胞名的 Z 后验中位数）和 `summary`（参数汇总表），不保留原始抽样、模型对象和工作日志。
- `GSE132465_diagnostics.csv` 每条已完成的通路占一行，按输入顺序排列。包括通路名、模型、最大 R-hat、最小 bulk ESS、发散次数、达到最大树深的次数、最低 E-BFMI 和 `strict_diagnostic_pass`。未通过诊断的通路也会保存。

续跑会从已保存的结果重建诊断表。已有结果缺少 CSV 时，重新运行相同调用即可补齐，无需重新采样。旧文件里无法恢复的诊断值显示为 `NA`。

**中断后直接重跑原来的调用。** 默认 `rerun = FALSE`，已保存的通路按 ID 跳过，只计算尚未保存的通路。每个数据集使用自己的 `output_file = file.path("results", paste0(id, ".rds"))`。请去掉 `if (file.exists(outfile)) next`，因为第一条通路完成后文件就已存在。

**选择通路重跑时，在包外筛选，再用 `rerun = TRUE`。** 保持数据集和输出路径不变。下面的例子根据 CSV 选择未通过诊断的通路，并增加采样次数。请用单方括号保留通路 ID。

```r
report <- read.csv("results/GSE132465_diagnostics.csv")
ids <- report$pathway_id[report$strict_diagnostic_pass %in% FALSE]
if (length(ids)) {
  fit <- TopoBPA(
    counts = counts, pathways = pathways[ids],
    iter_warmup = 1500, iter_sampling = 1500,
    output_file = "results/GSE132465.rds", rerun = TRUE
  )
}
```

两种模式都会计算新通路。设置 `rerun = TRUE` 后，本次传入的每条通路都会重新拟合全部链，汇总成功后覆盖对应分数、参数汇总和诊断行。中断时尚未更新的通路保留旧结果。返回值只含本次传入的通路，磁盘上的文件保留全部通路。包不读取 CSV 决定重跑范围，也不自动调整迭代次数或随机种子。

原有 `resume = FALSE` 仅在省略 `rerun` 时从头创建整份结果。显式提供 `rerun` 时按通路 ID 合并。旧版文件缺少独立的数据校验信息，复用前请确认来源。

文件后缀不区分大小写。`.rds` 用 `readRDS()` 读取，`.RData` 用 `load()` 恢复名为 `results` 的列表。省略 `output_file` 时，默认在 `topobpa_results/` 下保存 `results.RData` 和 `results_diagnostics.csv`。显式设置 `output_file = NULL` 可恢复旧版的详细目录输出，诊断表名为 `diagnostics.csv`。

先查看 `strict_diagnostic_pass`：未通过时应增加采样并复查 R-hat、ESS、发散等指标。活性是相对转录潜变量，不能直接等同于功能活性或因果效应。

## 6. 可选：KNN 平滑

`R/knn.R` 中的 `smooth_pathway_scores_knn()` 沿用 ProbScorer 的 UMI 加权近邻算法，在拟合后单独调用。输入是通路 × 细胞的活性矩阵、已有的 UMAP 或 Harmony 坐标，以及从完整原始计数计算的每个细胞总 UMI。依赖 `RANN` 随包安装。

```r
# 坐标矩阵：细胞为行、降维维度为列，行名应与活性矩阵的细胞名一致。
umap <- readRDS("umap_embeddings.rds")  # 换成自己的 UMAP 坐标
umi <- Matrix::colSums(counts)

smoothed <- smooth_pathway_scores_knn(
  score_matrix = result$activity,
  umap_embeddings = umap,
  umi = umi,
  k = 15
)

# 使用已有 Harmony 坐标时，改用 harmony_embeddings 参数：
# harmony <- readRDS("harmony_embeddings.rds")
# smoothed <- smooth_pathway_scores_knn(
#   result$activity, harmony_embeddings = harmony, umi = umi, k = 15
# )
```

函数按细胞名对齐输入，输出维度与顺序不变；`k` 必须小于细胞数。每个细胞保留自身分数的比例为 `自身 UMI / (自身 UMI + 邻居平均 UMI)`，剩余部分来自反距离加权的邻居分数，自身不算邻居。

示例平滑正值活性 Z。若想平滑 log 活性 u，可将 `score_matrix` 换成 `activity_scores(result, scale = "u", format = "matrix")`。平滑结果是后处理点估计，不会更新原始后验区间或收敛诊断，也不能修复采样不收敛。

## 测试

在下载的仓库根目录运行 `testthat::test_local()`（需安装 `testthat`）。测试包括通路调度、模型选型、活性恢复和 KNN 平滑。功能测试通过不能替代对实际数据的收敛检查。

更多参数见 `?TopoBPA`、`?download_kegg` 和 `?smooth_pathway_scores_knn`；命令行入口位于 `inst/examples/run_topobpa.R`。
