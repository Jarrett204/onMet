Input <- c("BAX", "COX6C", "FH", "IDH1", "IDH2", "SDHA", "SHB", "SDHC", "DHD")
#install.packages('dplyr')
#install.packages('stats')
  library(dplyr)
  library(stats)

  # 读取数据
  background <- read.csv(file = "./demo/Background_genes.csv", header = TRUE)
  background <- as.matrix(background)
  Metabolism <- read.csv(file = "./demo/Metabolism.csv", header = TRUE)
  cancertype001 <- Metabolism[3] %>% unique()
  database001 <- c("KEGG", "Hallmark", "HMDB", "Reactome", "GO") %>% as.data.frame()

  # 将输入基因转换为适当的格式
  Input <- as.data.frame(Input) %>% summarise(Input = paste(Input, collapse = ","))
  results_list <- list()

  # 主循环
  for (n in 1:nrow(cancertype001)) {
    cancer_type <- as.character(cancertype001[n,])
    ccc1 <- subset(Metabolism, Metabolism$Cancer_type == cancertype001[n,]) %>% .[c(1, 2, 4)]
    for (m in 1:nrow(database001)) {
      category = as.character(database001[m,])
      ccc2 <- subset(ccc1, ccc1$Category == database001[m,]) %>% .[c(1, 2)]
      ccc3 <- ccc2 %>% group_by(Pathway) %>%
        summarise(Gene = paste(driver_gene, collapse = ","))
      for (i in 1:nrow(ccc3)) {
        pathway_genes = strsplit(as.character(ccc3[i, 2]), ",")[[1]]
        pathway <- strsplit(as.character(ccc3[i, 1]), ",")[[1]]
        target_genes = strsplit(as.character(Input$Input), ",")[[1]]
        pathway_length = length(pathway_genes)
        overlap = length(intersect(target_genes, pathway_genes))
        overlap1 <- paste0("'", overlap, "/", pathway_length, "'")
        if (overlap > 1) {
          p_value = phyper(overlap,
                           length(pathway_genes),
                           length(background) - length(pathway_genes),
                           length(target_genes),
                           lower.tail = FALSE)
        } else {
          p_value = 1
        }
        # 将每次迭代的结果作为一个列表元素添加到 results_list
        results_list[[length(results_list) + 1]] <- list(Cancer = cancer_type,
                                                         Category = category,
                                                         Pathway = pathway,
                                                         'Set/In Set' = overlap1,
                                                         pValue = p_value)
      }
    }
  }

  # 将结果整理为数据框
  results3 <- do.call(rbind, lapply(results_list, data.frame, stringsAsFactors = FALSE))
  results3 <- results3 %>%
    filter(!is.na(Pathway) & Pathway != "character(0)")
  results3 <- results3[order(results3$pValue),]
  results3$FDR <- p.adjust(results3$pValue, method = "BH")
  rownames(results3) <- 1:nrow(results3)

  result <- results3