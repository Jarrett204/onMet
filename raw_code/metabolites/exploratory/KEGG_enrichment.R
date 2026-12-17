# 安装必要的包
if (!requireNamespace("clusterProfiler", quietly = TRUE)) {
  install.packages("clusterProfiler")
}

if (!requireNamespace("KEGGREST", quietly = TRUE)) {
  install.packages("KEGGREST")
}

# 加载包
library(ggplot2)
library(clusterProfiler)
library(KEGGREST)
# 简化后的代谢物列表
metabolites <- c("Phosphatidylcholine", "Erucic acid", "Arachidonyl carnitine",
                 "Nervonic acid", "Adrenic acid", "Eicosapentaenoic acid",
                 "Docosahexaenoic acid", "Arachidonic acid", "Phytanic acid")

# 获取 KEGG ID 的函数
get_kegg_id <- function(compound) {
  result <- keggFind("compound", compound)
  if (length(result) > 0) {
    return(names(result)[1])
  } else {
    return(NA)
  }
}

# 转换代谢物名称为 KEGG ID
kegg_ids <- sapply(metabolites, get_kegg_id, USE.NAMES = FALSE)
kegg_ids <- na.omit(kegg_ids) # 移除 NA

# 移除 "cpd:" 前缀
kegg_ids <- sub("cpd:", "", kegg_ids)


# 获取所有人类代谢物的 KEGG IDs
all_kegg_compounds <- keggList("compound")
all_kegg_ids <- sub("cpd:", "", names(all_kegg_compounds))

# 获取 KEGG 代谢通路注释数据
# 获取 KEGG 代谢通路注释数据
kegg_pathways <- keggLink("pathway", "compound")

# 移除 "cpd:" 和 "path:" 前缀，并转换为数据框
kegg_pathways_df <- data.frame(
  compound = sub("cpd:", "", names(kegg_pathways)),
  pathway = sub("path:", "", kegg_pathways)
)

# 检查数据框
head(kegg_pathways_df)

# 进行富集分析
enrich_result <- enricher(gene = kegg_ids, TERM2GENE = kegg_pathways_df, universe = all_kegg_ids)

# 查看富集结果
print(enrich_result)

# 可视化富集结果
dotplot(enrich_result)


# 读取文件
# 安装并加载必要的包
if (!requireNamespace("ggplot2", quietly = TRUE)) {
  install.packages("ggplot2")
}

library(ggplot2)
library(dplyr)

# 读取数据
result <- read.table("./mbrole3-HomoSapiens-direct_24060222.tsv", header = TRUE, sep = "\t")

# 按 p.value 排序
result <- result %>% arrange(p.value)

# 将 Annotation 列设置为因子，并按照 p.value 排序
result$Annotation <- factor(result$Annotation, levels = result$Annotation)

result <- read.table("./mbrole3-HomoSapiens-direct_24060222.tsv", header = TRUE, sep = "\t")

# 按 p.value 排序
result <- result %>% arrange(p.value)

# 将 Annotation 列设置为因子，并按照 p.value 反转排序
result$Annotation <- factor(result$Annotation, levels = rev(result$Annotation))

# 绘制点图
plot <- ggplot(result, aes(x = -log10(p.value), y = Annotation, size = In.set, color = -log10(p.value))) +
  geom_point(alpha = 0.6, show.legend = TRUE) +
  scale_color_gradient(low = "#FBA82E", high = "#E14937") +
  labs(title = "KEGG Enrichment Analysis", x = "-log10(P-value)", y = "KEGG Pathway") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        legend.position = "right") +
  guides(color = guide_colorbar(title = "-log10(P-value)"), size = guide_legend(title = "Gene Count"))

print(plot)
pdf('./dot_metab.pdf',width=6,height=4)
plot
dev.off()
