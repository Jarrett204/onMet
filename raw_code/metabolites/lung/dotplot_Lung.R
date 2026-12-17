data <- read.table("./mbrole3-direct_24032211.tsv", sep="\t", header=TRUE)
head(data,c(4,10))
library(tibble)
library(ggplot2)
library(dplyr)


plot <- filtered_data %>%
  mutate(Size = sqrt(In.set)) %>%
  ggplot(aes(x = reorder(Annotation, -p.value), y = -log10(p.value), size = Size, color = FDR)) + 
  geom_point(alpha = 0.6) +
  scale_size_continuous(range = c(3, 12)) +
  scale_color_gradient(low = "red", high = "blue") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1), # 调整标签旋转角度和对齐方式
        plot.margin = margin(t = 10, r = 10, b = 10, l = 40, unit = "mm")) + # 增加图表的边缘空间
  labs(x = "Annotation", y = "-log10(p-value)", title = "Metabolic pathway enrichment", size = "In Set", color = "FDR")

# 使用ggsave保存调整后的图表为PDF
ggsave("./lung_plot.pdf", plot, width = 50, height = 15,unit="cm")
