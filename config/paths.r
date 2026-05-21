# 1. 本地新建项目文件夹
# 2. 大数据移到外接硬盘
# 3. 新建config/paths.R

data_drive <- "/Volumes/LaCieKeyong/projects/03_mr_approach"
if (!dir.exists(data_drive)) stop("No connection！")

path_raw <- file.path(data_drive, "raw")
path_proc <- file.path(data_drive, "processed")

