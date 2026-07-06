# =============================================================
# 01-load-data.R
# 目的：读取原始数据，做初步检查
# =============================================================

# ---- 路径设置 ----
# 在 RStudio 项目中，工作目录即项目根目录
raw_dir       <- file.path("data", "raw")
processed_dir <- file.path("data", "processed")
fig_dir       <- file.path("output", "figures")
tbl_dir       <- file.path("output", "tables")

# ---- 加载常用包 ----
# install.packages(c("tidyverse", "here"))  # 首次运行请取消注释
suppressPackageStartupMessages({
  library(tidyverse)
})

# ---- 读取数据（示例）----
# df <- read_csv(file.path(raw_dir, "your-data.csv"))

# ---- 初步检查 ----
# glimpse(df)
# summary(df)

message("环境就绪。把原始数据放入 data/raw/ 后开始分析。")
