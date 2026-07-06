# myCCCode

我的代码基地 — R 语言数据分析项目。

## 项目结构

```
myCCCode/
├── data/
│   ├── raw/          # 原始数据（只读，不要修改）
│   └── processed/    # 清洗/处理后的数据
├── R/                # 可复用的函数（source 到脚本中）
├── scripts/          # 分析脚本（按流程编号：01-, 02- ...）
├── output/
│   ├── figures/      # 生成的图表
│   └── tables/       # 生成的表格
├── reports/          # R Markdown / Quarto 报告
├── docs/             # 文档、笔记
├── myCCCode.Rproj    # RStudio 项目文件
└── README.md
```

## 工作流约定

1. 原始数据放入 `data/raw/`，视为只读。
2. 在 `scripts/` 中按顺序编写分析脚本（如 `01-clean.R`、`02-analyze.R`）。
3. 通用函数抽取到 `R/` 下，用 `source()` 引入。
4. 所有图表、表格输出到 `output/`。
5. 报告写在 `reports/`。

## 开始

在 RStudio 中打开 `myCCCode.Rproj`，或运行：

```r
source("scripts/01-load-data.R")
```
