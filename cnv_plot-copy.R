library(data.table)
library(R.utils)   
library(ggplot2)
library(ggrepel)
library(dplyr)

setwd("/home/data/jjchen/analysis/test_cfDNA/shell_test6_agent_reanalysis_HD753/work/cnvkit/cnv_plot")

#
# 设置路径
base_path <- "/home/data/jjchen/analysis/test_cfDNA/shell_test6_agent_reanalysis_HD753/work/cnvkit/cnv_plot"  # 替换为你的实际路径

# 获取所有样本目录下的 region.tsv.gz 文件
files <- list.files(path = base_path, pattern = "region.tsv.gz$", recursive = TRUE, full.names = TRUE)

# 定义读取并提取关键列的函数
read_depth_column <- function(file) {
  sample_name <- basename(dirname(file))
  dt <- fread(file, select = c(1, 2, 3, 4))  # 读取前4列：Region, Start, End, Average_depth
  setnames(dt, "Avg depth", sample_name)  # 把“Average_depth”列重命名为样本名
  return(dt)
}

# 读取所有样本数据
depth_list <- lapply(files, read_depth_column)

# 使用 reduce 合并所有数据（按 Region, Start, End）
merged_data <- Reduce(function(x, y) merge(x, y, by = c("#Chr", "Start", "Stop"), all = TRUE), depth_list)

merged_data$length<-merged_data$Stop-merged_data$Start
# 查看结果
head(merged_data)
merged_data_nor<-merged_data
merged_data_nor$S1<-merged_data$S1/(sum(merged_data$length*merged_data$S1)/sum(merged_data$length))
merged_data_nor$S2<-merged_data$S2/(sum(merged_data$length*merged_data$S2)/sum(merged_data$length))
merged_data_nor$S3<-merged_data$S3/(sum(merged_data$length*merged_data$S3)/sum(merged_data$length))
merged_data_nor$S4<-merged_data$S4/(sum(merged_data$length*merged_data$S4)/sum(merged_data$length))
merged_data_nor$S5<-merged_data$S5/(sum(merged_data$length*merged_data$S5)/sum(merged_data$length))
merged_data_nor$S6<-merged_data$S6/(sum(merged_data$length*merged_data$S6)/sum(merged_data$length))
merged_data_nor$S7<-merged_data$S7/(sum(merged_data$length*merged_data$S7)/sum(merged_data$length))
merged_data_nor$S8<-merged_data$S8/(sum(merged_data$length*merged_data$S8)/sum(merged_data$length))
merged_data_nor$mean<-sapply(1:nrow(merged_data_nor), function(x) mean(t(merged_data_nor[x,4:11])))
baseline_nor <- merged_data_nor[,c(1,2,3,13)]

file_x <- "/home/data/jjchen/analysis/test_cfDNA/shell_test6_agent_reanalysis_HD753/work/cnvkit/cnv_plot/HD753/region.tsv.gz"
sample_nameT <- basename(dirname(file_x))
sample_x <- fread(file_x, select = c(1, 2, 3, 4))  # 读取前4列：Region, Start, End, Average_depth
setnames(sample_x, "Avg depth", sample_name)
sample_x$length<-sample_x$Stop-sample_x$Start
sample_x_nor<-sample_x
sample_x_nor[,4]<-sample_x[,4]/(sum(sample_x$length*sample_x[,4])/sum(sample_x$length))

sample_merge<-merge(sample_x_nor,baseline_nor,by=c("#Chr","Start","Stop"))
sample_merge$copy<-log2(sample_merge[,4]/sample_merge$mean)
target_bed<-read.table("/home/data/jjchen/analysis/test_cfDNA/shell_test6_agent_reanalysis_HD753/work/cnvkit/cnv_plot/cgp_hg38.bed")
colnames(target_bed)<-c("#Chr","Start","Stop","Gene")
sample_merge<-sample_merge<-merge(sample_merge,target_bed,by=c("#Chr","Start","Stop"))
chr_order<-c("chr1","chr2","chr3","chr4","chr5","chr6","chr7","chr8","chr9","chr10","chr11",
             "chr12","chr13","chr14","chr15","chr16","chr17","chr18","chr19","chr20",
             "chr21","chr22","chrX","chrY")
sample_merge$`#Chr` <- factor(sample_merge$`#Chr`, levels = chr_order)
sample_merge <- sample_merge[order(sample_merge$`#Chr`, sample_merge$Start), ]
sample_merge$Region <- as.numeric(row.names(sample_merge))
sample_merge <- sample_merge[!grepl("^HLA", sample_merge$Gene), ]

#sample_merge1<-sample_merge
# 新增：只保留 copy > 2 的点用于打标签
label_df <- subset(sample_merge, copy > 3)
label_df_max <- label_df %>%
  group_by(Gene) %>%
  slice_max(copy, n = 1, with_ties = FALSE) %>%
  ungroup()


chr_labels <- aggregate(Region ~ `#Chr`, data = sample_merge, FUN = median)
chr_labels <- chr_labels[chr_labels$`#Chr` %in% chr_order, ]


#sample_merge1<-subset(sample_merge, `#Chr` == "chr21")

ggplot(data=sample_merge,aes(x=Region,y=copy))+ 
  geom_point(size=1,alpha=0.8)+
  geom_text_repel(data=label_df_max,
                  aes(label = Gene),
                  size = 3,
                  family = "Times",
                  fontface = "italic",
                  max.overlaps = 20)+
  scale_y_continuous(limits = c(-5, 5))+
  scale_x_continuous(breaks = chr_labels$Region,labels = chr_labels$`#Chr`) +
  theme_bw() +
  theme(strip.text=element_text(face="bold",family="Times",size=rel(1.5)),
        strip.background=element_rect(fill="grey",colour="black",size=4,linetype = 0),
        axis.title.x = element_blank(), # 修改x轴标签文本的属性
        axis.title.y = element_blank(),# 修改y轴标签文本的属性
        axis.text.y=element_text(size=8,family="Sophia"),
        axis.text.x=element_text(angle = 90, hjust = 1, size = 6, family = "Times"),
        panel.grid.major = element_blank(), # 移除绘图区域的主要网格线
        panel.grid.minor = element_blank(), # 移除绘图区域的次要网格线
        legend.title = element_blank(),
        legend.text = element_text(size=12,family="Times",face="italic"),
        legend.key = element_blank(),
        legend.key.size = unit(1.5, "lines")
  )

#ggplot()+geom_text_repel(data=label_df,aes(x=Region,y=copy,label = Gene),size = 3,family = "Times",
#fontface = "italic",max.overlaps = 20)+ theme(axis.text.x=element_text(size=8,family="Sophia",angle = 90))
##
