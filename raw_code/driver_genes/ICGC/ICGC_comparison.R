mydata1 <- read.csv(file = "./icgc/整合后/总/BLCA.csv",header = T)
mydata2 <- read.csv(file = "./icgc/整合后/总/BPLL.csv",header = T)
mydata3 <- read.csv(file = "./icgc/整合后/总/BRCA.csv",header = T)
mydata4 <- read.csv(file = "./icgc/整合后/总/CHOL(总).csv",header = T)
colnames(mydata4)[1] <- "gene_symbol"
mydata5 <- read.csv(file = "./icgc/整合后/总/CLLE.csv",header = T)
mydata7 <- read.csv(file = "./icgc/整合后/总/COCA.csv",header = T)
mydata7[,2] <- "COAD"
mydata8 <- read.csv(file = "./icgc/整合后/总/DLBC(总).csv",header = T)
colnames(mydata8)[1] <- "gene_symbol"
mydata9 <- read.csv(file = "./icgc/整合后/总/ESCA(总).csv",header = T)
colnames(mydata9)[1] <- "gene_symbol"
mydata10 <- read.csv(file = "./icgc/整合后/总/HNSC(总).csv",header = T)
colnames(mydata10)[1] <- "gene_symbol"
mydata11 <- read.csv(file = "./icgc/整合后/总/LAML(总).csv",header = T)
colnames(mydata11)[1] <- "gene_symbol"
mydata12 <- read.csv(file = "./icgc/整合后/总/LIHC(总).csv",header = T)
colnames(mydata12)[1] <- "gene_symbol"
mydata13<- read.csv(file = "./icgc/整合后/总/LUSC.csv",header = T)
mydata14 <- read.csv(file = "./icgc/整合后/总/NBL.csv",header = T)
mydata15 <- read.csv(file = "./icgc/整合后/总/NKTL.csv",header = T)
mydata16 <- read.csv(file = "./icgc/整合后/总/OV.csv",header = T)
mydata17 <- read.csv(file = "./icgc/整合后/总/PAAD(总).csv",header = T)
colnames(mydata17)[1] <- "gene_symbol"
mydata18 <- read.csv(file = "./icgc/整合后/总/PAEN.csv",header = T)
mydata19 <- read.csv(file = "./icgc/整合后/总/PBCA.csv",header = T)
mydata20 <- read.csv(file = "./icgc/整合后/总/PEME.csv",header = T)
mydata21 <- read.csv(file = "./icgc/整合后/总/PRAD(总).csv",header = T)
colnames(mydata21)[1] <- "gene_symbol"                    
mydata22 <- read.csv(file = "./icgc/整合后/总/RECA.csv",header = T)
mydata23 <- read.csv(file = "./icgc/整合后/总/RT.csv",header = T)
mydata24 <- read.csv(file = "./icgc/整合后/总/SARC(总).csv",header = T)
colnames(mydata24)[1] <- "gene_symbol"
mydata25 <- read.csv(file = "./icgc/整合后/总/SKCM(总).csv",header = T)
colnames(mydata25)[1] <- "gene_symbol"
mydata26 <- read.csv(file = "./icgc/整合后/总/STAD(总).csv",header = T)
colnames(mydata26)[1] <- "gene_symbol"
mydata27 <- read.csv(file = "./icgc/整合后/总/THCA.csv",header = T)
mydata28 <- read.csv(file = "./icgc/整合后/总/UCEC(总).csv",header = T)
colnames(mydata28)[1] <- "gene_symbol"
mydata29 <- read.csv(file = "./icgc/整合后/总/WT.csv",header = T)

data <- rbind(mydata1,mydata2,mydata3,mydata4,mydata5,mydata7,mydata8,mydata9,mydata10,mydata11,mydata12,mydata13,mydata14,mydata15,mydata16,mydata17,mydata18,mydata19,mydata20,mydata21,mydata22,mydata23,mydata24,mydata25,mydata26,mydata27,mydata28,mydata29)

unique_gene <- unique(data$gene_symbol)
unique_gene <- as.data.frame(unique_gene)
unique_gene <- unique_gene[complete.cases(unique_gene),]
unique_gene <- as.data.frame(unique_gene)
write.csv(unique_gene, file ="./icgc/整合后/总/unique_gene.csv",  row.names =F, quote =TRUE)



unique_combined_data <- read.csv(file = "./work/不算driverDB 的unique.csv",header = T)
unique_combined_data <- unique(unique_combined_data$driver_gene)
unique_combined_data <- as.data.frame(unique_combined_data)
unique_combined_data <- unique_combined_data[complete.cases(unique_combined_data),]
unique_combined_data <- as.data.frame(unique_combined_data)


########################批量读取
library(xlsx)
library(splatter)

setwd("./icgc\\整合后\\总")

all_file <- list.files()
all_file
n <- length(all_file)

fp <- paste("./icgc\\整合后\\总", all_file, sep = "\\")

for (i in 1:n){
  name_each_cell <- read.csv(file = fp[i],header = TRUE)
  name_each_cell <- merge(name_each_cell, gtf_gene, by.x = "X", by.y = "gene_id")
  name_each_cell <- name_each_cell[,c(18,1,2,3,4,5,6,7)]
  write.xlsx(name_each_cell, sheetName = all_file[i], append = TRUE, file = "./work\\files.xlsx")
}







#################
install.packages("VennDiagram")
library(VennDiagram)
set1 <- unique_gene[,1]
set2 <- unique_combined_data[,1]
set1 <- unique(set1)
set2 <- unique(set2)
set1 <- as.data.frame(set1)
set2 <- as.data.frame(set2)
venn.diagram(x = list(set1$set1,set2$set2),
             category.names = c("ICGC","MAIN"),
             fill = c("#EF7A6D","#63E398"),
             filename = 'icgc.png',
             output=TRUE)

########################################
KEGG <- read.csv(file = "./work/长格式.csv",header = T)
KEGG <- unique(KEGG$Genes)
KEGG <- as.data.frame(KEGG)
KEGG <- KEGG[complete.cases(KEGG),]
KEGG <- as.data.frame(KEGG)

library(VennDiagram)
set1 <- unique_gene[,1]
set2 <- KEGG[,1]
set1 <- unique(set1)
set2 <- unique(set2)
set1 <- as.data.frame(set1)
set2 <- as.data.frame(set2)
venn.diagram(x = list(set1$set1,set2$set2),
             category.names = c("ICGC","KEGG"),
             fill = c("#EF7A6D","#63E398"),
             filename = 'icgc_KEGG.png',
             cat.dist = 0.05,
             output=TRUE)

######按照癌种做overlap
cancer_type <- unique(data[,2]) 
tex2 <- read.csv(file = "./work/不算driverDB 的unique.csv",header = T)
library(ggplot2)
library(magrittr)
library(ggpubr)
for (n in cancer_type) {
  tex1 <- subset(data,data$cancer_type == n)%>%.[,1]%>%as.data.frame()
  colnames(tex1)[1] = "gene"
  tex3 <- subset(tex2,tex2$Cancer_type == n)%>%.[,2]%>%as.data.frame()
  colnames(tex3)[1] = "gene"
  venn.diagram(x = list(tex1$gene,tex3$gene),
               category.names = c("ICGC","TARGET"),
               fill = c("#EF7A6D","#63E398"),
               filename = paste0(n,".png"),
               cat.dist = 0.05,
               output = F,
               na = "none")
}
set1 <- mydata4[,1]
set2 <- tex2[,2]
set1 <- unique(set1)
set2 <- unique(set2)
set1 <- as.data.frame(set1)
set2 <- as.data.frame(set2)
venn.diagram(x = list(set1$set1,set2$set2),
             category.names = c("ICGC","MAIN"),
             fill = c("#EF7A6D","#63E398"),
             filename = 'CHOL.png',
             output=TRUE)


library(VennDiagram)
set1 <- mydata7[,1]
tex2 <- subset(tex2,tex2$Cancer_type == "COAD")
set2 <- tex2[,2]
set1 <- unique(set1)
set2 <- unique(set2)
set1 <- as.data.frame(set1)
set2 <- as.data.frame(set2)

venn.diagram(x = list(set1$set1,set2$set2),
             category.names = c("ICGC","MAIN"),
             fill = c("#EF7A6D","#63E398"),
             filename = 'COAD.png',
             output=TRUE)


tex2<- tex2[,2]
tex2 <- unique(tex2)

library(ggplot2)
ggarrange(p1, p2, ncol = 2, nrow = 1)



##########################得出数字百分比OVERLAP
library(dplyr)
library(tidyr)
tex2 <- read.csv("./work/不算driverDB 的unique.csv",header = T)
results_list <- list()
cancer_type <- unique(data[,2]) 
for (n in cancer_type) {
  tex1 <- subset(data,data$cancer_type == n)%>%.[,1]
  tex3 <- subset(tex2,tex2$Cancer_type == n)%>%.[,2]
  overlap <- length(intersect(tex1,tex3))
  num1 <- length(tex1)
  num2 <- length(tex3)
  percentage <- overlap/num1
  percentage2 <- overlap/num2
  results_list[[length(results_list) + 1]] <- list(cancertype = n,
                                                   mydata = num1, 
                                                   icgc = num2, 
                                                   Overlap = overlap, 
                                                   percentage_mydata = percentage, 
                                                   percentage_icgc = percentage2)
}

results3 <- do.call(rbind, lapply(results_list, data.frame, stringsAsFactors = FALSE))

write.csv(results3,file = "./icgc/整合后/总/表格形式overlap.csv",row.names = F,quote = T)






