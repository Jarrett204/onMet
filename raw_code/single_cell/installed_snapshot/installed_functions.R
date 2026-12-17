sc.metabolism.Seurat.pathway <- function (obj, method = "AUCell", imputation = F, Cancer, metabolism.type = "KEGG", ncores = 20) 
{
    library(GSEABase)
    countexp <- obj@assays$RNA@counts
    countexp <- data.frame(as.matrix(countexp))
    signatures_KEGG_metab <- system.file("extdata/KEGG_path", paste0(Cancer, ".gmt"), package = "scMetabolismplus")
    signatures_REACTOME_metab <- system.file("extdata/Reactome_path", paste0(Cancer, ".gmt"), 
        package = "scMetabolismplus")
    signatures_GO_metab <- system.file("extdata/GO_path", paste0(Cancer, ".gmt"), package = "scMetabolismplus")
    signatures_HMDB_metab <- system.file("extdata/HMDB_path", paste0(Cancer, ".gmt"), package = "scMetabolismplus")
    signatures_Hallmark_metab <- system.file("extdata/Hallmark_path", paste0(Cancer, ".gmt"), 
        package = "scMetabolismplus")
    gmtFile <- switch(metabolism.type, KEGG = signatures_KEGG_metab, Reactome = signatures_REACTOME_metab, 
        GO = signatures_GO_metab, HMDB = signatures_HMDB_metab, Hallmark = signatures_Hallmark_metab, 
        stop("Invalid metabolism type"))
    cat("Your choice is:", metabolism.type, "\n")
    file.exists(gmtFile)
    if (imputation) {
        cat("Start imputation...\n")
        result.completed <- alra(as.matrix(countexp))
        countexp2 <- result.completed[[3]]
        row.names(countexp2) <- row.names(countexp)
    }
    else {
        countexp2 <- countexp
    }
    cat("Start quantify the path activity...\n")
    if (method == "VISION") {
        library(VISION)
        n.umi <- colSums(countexp2)
        scaled_counts <- t(t(countexp2)/n.umi) * median(n.umi)
        vis <- Vision(scaled_counts, signatures = gmtFile)
        options(mc.cores = ncores)
        vis <- analyze(vis)
        signature_exp <- data.frame(t(vis@SigScores))
    }
    if (method == "AUCell") {
        library(AUCell)
        library(GSEABase)
        cells_rankings <- AUCell_buildRankings(as.matrix(countexp2), plotStats = F)
        geneSets <- getGmt(gmtFile)
        cells_AUC <- AUCell_calcAUC(geneSets, cells_rankings)
        signature_exp <- data.frame(getAUC(cells_AUC))
    }
    if (method == "ssGSEA") {
        library(GSVA)
        library(GSEABase)
        bpparam <- MulticoreParam(workers = ncores)
        geneSets <- getGmt(gmtFile)
        ssgsea_param <- ssgseaParam(expr = as.matrix(countexp2), geneSets = geneSets)
        gsva_es <- gsva(ssgsea_param, BPPARAM = bpparam)
        signature_exp <- data.frame(gsva_es)
    }
    cat(" Prceeding!\n      \n\n")
    obj@meta.data$Cancer <- Cancer
    obj@meta.data$dataset <- metabolism.type
    obj@assays$METABOLISM$score <- signature_exp
    obj
}

DotPlot.metabolism <- function (obj, pathway, phenotype, norm = "y", Width = 6, Height = 4, dynamic = F) 
{
    library(viridis)
    library(progress)
    library(dplyr)
    library(ggplot2)
    input.norm = norm
    input.pathway <- pathway
    input.parameter <- phenotype
    pal <- viridis::viridis(100)
    metadata <- obj@meta.data
    metabolism.matrix <- obj@assays$METABOLISM$score
    cat("Starting Dotplots\n\n")
    metadata[, input.parameter] <- as.character(metadata[, input.parameter])
    metabolism.matrix_sub <- t(metabolism.matrix[input.pathway, ])
    gg_table <- c()
    total_steps_pathway <- length(input.pathway)
    input.group.x <- unique(as.character(metadata[, input.parameter]))
    input.group.y <- unique(as.character(input.pathway))
    total_steps_median <- length(input.group.x) * length(input.group.y)
    if (input.norm == "y") {
        total_steps_norm <- length(input.group.y)
    }
    else if (input.norm == "x") {
        total_steps_norm <- length(input.group.x)
    }
    else {
        total_steps_norm <- 0
    }
    total_steps <- total_steps_pathway + total_steps_median + total_steps_norm
    pb <- progress_bar$new(format = "  Processing [:bar] :percent eta: :eta", total = total_steps, 
        clear = FALSE, width = 60)
    for (i in 1:length(input.pathway)) {
        gg_table <- rbind(gg_table, cbind(metadata[, input.parameter], input.pathway[i], metabolism.matrix_sub[, 
            i]))
        pb$tick()
    }
    gg_table <- data.frame(gg_table)
    gg_table_median <- c()
    for (x in 1:length(input.group.x)) {
        for (y in 1:length(input.group.y)) {
            gg_table_sub <- subset(gg_table, gg_table[, 1] == input.group.x[x] & gg_table[, 2] == 
                input.group.y[y])
            gg_table_median <- rbind(gg_table_median, cbind(input.group.x[x], input.group.y[y], 
                median(as.numeric(as.character(gg_table_sub[, 3])))))
            pb$tick()
        }
    }
    gg_table_median <- data.frame(gg_table_median)
    gg_table_median[, 3] <- as.numeric(as.character(gg_table_median[, 3]))
    gg_table_median_norm <- c()
    range01 <- function(x) {
        (x - min(x))/(max(x) - min(x))
    }
    if (input.norm == "y") {
        for (y in 1:length(input.group.y)) {
            gg_table_median_sub <- subset(gg_table_median, gg_table_median[, 2] == input.group.y[y])
            norm_value <- range01(as.numeric(as.character(gg_table_median_sub[, 3])))
            gg_table_median_sub[, 3] <- norm_value
            gg_table_median_norm <- rbind(gg_table_median_norm, gg_table_median_sub)
            pb$tick()
        }
    }
    if (input.norm == "x") {
        for (x in 1:length(input.group.x)) {
            gg_table_median_sub <- subset(gg_table_median, gg_table_median[, 1] == input.group.x[x])
            norm_value <- range01(as.numeric(as.character(gg_table_median_sub[, 3])))
            gg_table_median_sub[, 3] <- norm_value
            gg_table_median_norm <- rbind(gg_table_median_norm, gg_table_median_sub)
            pb$tick()
        }
    }
    if (input.norm == "na") 
        gg_table_median_norm <- gg_table_median
    gg_table_median_norm <- data.frame(gg_table_median_norm)
    gg_table_median_norm[, 3] <- as.numeric(as.character(gg_table_median_norm[, 3]))
    gg_table_median_norm <- dplyr::filter(gg_table_median_norm, !is.na(X3))
    library(pheatmap)
    if (!dynamic) {
        output_dir <- paste0("./", unique(obj@meta.data$Cancer), "_", unique(obj@meta.data$dataset), 
            "Dotplot")
        if (!dir.exists(output_dir)) {
            dir.create(output_dir)
        }
    }
    wide_df <- gg_table_median_norm %>% ungroup() %>% dplyr::select(X1, X2, X3) %>% tidyr::pivot_wider(names_from = X1, 
        values_from = X3) %>% as.data.frame()
    row_names_vec <- as.character(wide_df$X2)
    wide_matirx <- wide_df[, -1, drop = FALSE]
    wide_matirx <- as.data.frame(lapply(wide_matirx, as.numeric))
    rownames(wide_matirx) <- row_names_vec
    if (nrow(wide_matirx) > 1) {
        clustering <- pheatmap(as.matrix(wide_matirx), silent = TRUE)
        row_order <- rownames(wide_matirx)[clustering$tree_row$order]
    }
    else {
        row_order <- row_names_vec
        cat("Only one pathway detected, skip clustering.\n")
    }
    gg_table_median_norm$X2 <- factor(gg_table_median_norm$X2, levels = row_order)
    gg_table_median_norm$X1 <- as.factor(gg_table_median_norm$X1)
    if (length(gg_table_median_norm$X1) == 0) {
        cat("No pathway qualified\n\n")
    }
    else {
        plot_dot <- ggplot(data = gg_table_median_norm, aes(x = gg_table_median_norm[, 1], y = gg_table_median_norm[, 
            2], color = gg_table_median_norm[, 3])) + geom_point(data = gg_table_median_norm, 
            aes(size = gg_table_median_norm[, 3])) + ylab("Metabolic Pathway") + xlab(input.parameter) + 
            theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid.minor = element_line(color = "gray", 
            size = 0.2), panel.grid.major = element_line(color = "gray", size = 0.2)) + scale_color_gradientn(colours = pal) + 
            labs(color = "Value", size = "Value") + NULL
        cat("You can paste pathways here for boxplot and so on\n\n")
        print(gg_table_median_norm$X2 %>% unique())
        print(plot_dot)
        if (!dynamic) {
            ggsave(filename = paste0(output_dir, "/", "plot_Dot", ".png"), plot = plot_dot, width = Width, 
                height = Height, limitsize = FALSE)
            write.csv(wide_matirx, paste0(output_dir, "/", "wide_matrix", ".csv"), row.names = T)
        }
        result <- list(plot = plot_dot, pathway = row_order, level = levels(gg_table_median_norm[, 
            1]))
        return(result)
    }
}

DimPlot.metabolism <- function (obj, pathway, dimention.reduction.type = "umap", dimention.reduction.run = T, size = 0.01, 
    Width = 6, Height = 5, dynamic = F) 
{
    cat("Establishing connection\n\n")
    library(wesanderson)
    library(ggplot2)
    library(progress)
    base_colors <- c("#4D457E", "#CD506B", "#E9DF45")
    pal <- colorRampPalette(base_colors)(100)
    total_steps <- length(pathway) * 2
    pb <- progress_bar$new(format = "  Processing [:bar] :percent eta: :eta", total = total_steps, 
        clear = FALSE, width = 60)
    if (dimention.reduction.type == "umap") {
        if (dimention.reduction.run == T) 
            obj <- Seurat::RunUMAP(obj, reduction = "pca", dims = 1:40)
        umap.loc <- obj@reductions$umap@cell.embeddings
        row.names(umap.loc) <- colnames(obj)
        signature_exp <- obj@assays$METABOLISM$score
        signature_ggplot2 <- data.frame()
        for (input.pathway in pathway) {
            signature_ggplot <- data.frame(umap.loc, Pathway = input.pathway, Score = unlist(signature_exp[input.pathway, 
                , drop = T]))
            if (input.pathway == pathway[1]) {
                signature_ggplot2 <- signature_ggplot
            }
            else {
                signature_ggplot2 <- rbind(signature_ggplot2, signature_ggplot)
            }
            pb$tick()
        }
        if (!dynamic) {
            output_dir <- paste0("./", unique(obj@meta.data$Cancer), "_", unique(obj@meta.data$dataset), 
                "Dimplot")
            if (!dir.exists(output_dir)) {
                dir.create(output_dir)
            }
        }
        Dimplot_all <- list()
        for (input.pathway in pathway) {
            pathway_data <- subset(signature_ggplot2, Pathway == input.pathway)
            plot <- ggplot(data = pathway_data, aes(x = UMAP_1, y = UMAP_2, color = Score)) + 
                geom_point(size = size) + scale_color_gradientn(colours = pal) + xlab("UMAP 1") + 
                ylab("UMAP 2") + ggtitle(input.pathway) + theme_bw()
            if (!dynamic) {
                ggsave(filename = paste0(output_dir, "/", input.pathway, ".png"), plot = plot, 
                  width = Width, height = Height)
            }
            pb$tick()
            Dimplot_all[[input.pathway]] = plot
        }
    }
    if (dimention.reduction.type == "tsne") {
        if (dimention.reduction.run == T) 
            obj <- Seurat::RunTSNE(obj, reduction = "pca", dims = 1:40)
        tsne.loc <- obj@reductions$tsne@cell.embeddings
        row.names(tsne.loc) <- colnames(obj)
        signature_exp <- obj@assays$METABOLISM$score
        signature_ggplot2 <- data.frame()
        for (input.pathway in pathway) {
            signature_ggplot <- data.frame(tsne.loc, Pathway = input.pathway, Score = unlist(signature_exp[input.pathway, 
                , drop = T]))
            if (input.pathway == pathway[1]) {
                signature_ggplot2 <- signature_ggplot
            }
            else {
                signature_ggplot2 <- rbind(signature_ggplot2, signature_ggplot)
            }
            pb$tick()
        }
        if (!dynamic) {
            output_dir <- paste0("./", unique(obj@meta.data$Cancer), "_", unique(obj@meta.data$dataset), 
                "Dimplot")
            if (!dir.exists(output_dir)) {
                dir.create(output_dir)
            }
        }
        for (input.pathway in pathway) {
            pathway_data <- subset(signature_ggplot2, Pathway == input.pathway)
            plot <- ggplot(data = pathway_data, aes(x = UMAP_1, y = UMAP_2, color = Score)) + 
                geom_point(size = size) + scale_color_gradientn(colours = pal) + xlab("UMAP 1") + 
                ylab("UMAP 2") + ggtitle(paste("Pathway:", input.pathway)) + theme_bw()
            ggsave(filename = paste0(output_dir, "/", "plot_", input.pathway, ".png"), plot = plot, 
                width = Width, height = Height)
            pb$tick()
        }
    }
    plot
    return(Dimplot_all)
}

PathPCA.metabolism <- function (obj, pathway, phenotype, top_n = 5, Width = 6, Height = 5, dynamic = F) 
{
    library(ggplot2)
    library(ggrepel)
    library(dplyr)
    library(tidyr)
    library(progress)
    library(viridis)
    cat("=== Start Pathway PCA Analysis (Version 10 - No Size Legend) ===\n")
    if (!phenotype %in% colnames(obj@meta.data)) {
        stop(paste0("错误: metadata 中找不到列名 '", phenotype, "'"))
    }
    metadata <- obj@meta.data
    metabolism.matrix <- as.matrix(obj@assays$METABOLISM$score)
    metadata[, phenotype] <- as.character(metadata[, phenotype])
    pathway_unique <- unique(pathway)
    valid_pathways <- pathway_unique[pathway_unique %in% rownames(metabolism.matrix)]
    if (length(valid_pathways) == 0) 
        stop("错误: 输入的通路都不在代谢矩阵中！")
    metabolism.matrix_sub <- metabolism.matrix[valid_pathways, , drop = FALSE]
    row_vars <- apply(metabolism.matrix_sub, 1, var)
    metabolism.matrix_sub <- metabolism.matrix_sub[row_vars > 0, , drop = FALSE]
    n_pathways <- nrow(metabolism.matrix_sub)
    cat(sprintf("Valid Analysis Matrix: %d pathways x %d cells\n", n_pathways, ncol(metabolism.matrix_sub)))
    if (n_pathways == 0) 
        stop("错误: 没有有效通路可供分析。")
    original_top_n <- top_n
    if (n_pathways <= 3) {
        top_n <- 1
        if (original_top_n != 1) 
            cat(sprintf("Note: Pathways <= 3, top_n force adjusted from %d to 1.\n", original_top_n))
    }
    else if (n_pathways < 10) {
        if (top_n > 3) {
            top_n <- 3
            cat(sprintf("Note: Pathways < 10, top_n force adjusted from %d to 3.\n", original_top_n))
        }
    }
    pca_success <- FALSE
    pca_coords <- NULL
    pc1_var <- "NA"
    pc2_var <- "NA"
    if (n_pathways >= 3) {
        tryCatch({
            mat_scaled <- t(scale(t(metabolism.matrix_sub)))
            mat_scaled[is.na(mat_scaled)] <- 0
            pca_result <- prcomp(mat_scaled, scale. = FALSE, center = FALSE)
            pca_coords <- as.data.frame(pca_result$x)
            pca_coords$pathway <- rownames(pca_coords)
            pc1_var <- round(summary(pca_result)$importance[2, 1] * 100, 1)
            pc2_var <- round(summary(pca_result)$importance[2, 2] * 100, 1)
            pca_success <- TRUE
        }, error = function(e) {
            cat("PCA Calculation Failed. Switching to manual layout.\n")
        })
    }
    if (!pca_success) {
        cat("Using manual coordinates layout.\n")
        pca_coords <- data.frame(pathway = rownames(metabolism.matrix_sub))
        if (n_pathways == 2) {
            pca_coords$PC1 <- c(-2, 2)
            pca_coords$PC2 <- c(0, 0)
        }
        else if (n_pathways == 1) {
            pca_coords$PC1 <- c(0)
            pca_coords$PC2 <- c(0)
        }
        else {
            pca_coords$PC1 <- runif(n_pathways, -2, 2)
            pca_coords$PC2 <- runif(n_pathways, -2, 2)
        }
        pc1_var <- "NA"
        pc2_var <- "NA"
    }
    if (!dynamic) {
        output_dir <- paste0("./", unique(obj@meta.data$Cancer), "_", unique(obj@meta.data$dataset), 
            "Path_PCA")
        if (!dir.exists(output_dir)) 
            dir.create(output_dir)
    }
    result <- list()
    total_plot <- ggplot(pca_coords, aes(x = PC1, y = PC2, label = pathway)) + geom_point(aes(color = PC1), 
        size = 3, alpha = 0.8) + geom_text_repel(size = 3, max.overlaps = 50) + scale_color_viridis(option = "D") + 
        theme_bw() + labs(title = "Metabolic Pathway Co-regulation Map", x = paste0("PC1 (", 
        pc1_var, "%)"), y = paste0("PC2 (", pc2_var, "%)")) + theme(legend.position = "none")
    if (n_pathways < 3) 
        total_plot <- total_plot + expand_limits(x = c(-3, 3), y = c(-1, 1))
    result[["Total_PCA"]] <- total_plot
    if (!dynamic) 
        ggsave(file.path(output_dir, "Total_PCA.png"), total_plot, width = Width, height = Height)
    cat("Calculating cluster-specific activities...\n")
    df_long <- as.data.frame(t(metabolism.matrix_sub), check.names = FALSE)
    df_long$CellType_For_Group <- metadata[, phenotype]
    cluster_means <- df_long %>% dplyr::group_by(CellType_For_Group) %>% dplyr::summarise(dplyr::across(where(is.numeric), 
        median)) %>% as.data.frame()
    saved_group_names <- as.character(cluster_means$CellType_For_Group)
    cluster_means_numeric <- cluster_means[, colnames(cluster_means) != "CellType_For_Group", 
        drop = FALSE]
    heatmap_matrix <- t(cluster_means_numeric)
    if (ncol(heatmap_matrix) == length(saved_group_names)) {
        colnames(heatmap_matrix) <- saved_group_names
    }
    if (any(!rownames(heatmap_matrix) %in% rownames(pca_coords))) {
        if (nrow(heatmap_matrix) == nrow(pca_coords)) 
            rownames(heatmap_matrix) <- rownames(pca_coords)
    }
    range01 <- function(x) {
        if (max(x) == min(x)) 
            return(rep(0.5, length(x)))
        (x - min(x))/(max(x) - min(x))
    }
    if (ncol(heatmap_matrix) > 1) {
        heatmap_matrix_norm <- t(apply(heatmap_matrix, 1, range01))
    }
    else {
        heatmap_matrix_norm <- heatmap_matrix
    }
    heatmap_matrix_norm[is.na(heatmap_matrix_norm)] <- 0
    colnames(heatmap_matrix_norm) <- saved_group_names
    clusters <- saved_group_names
    cat(paste("Generating plots for:", paste(clusters, collapse = ", "), "\n"))
    pal <- viridis::viridis(100)
    pb <- progress_bar$new(total = length(clusters), format = "Plotting [:bar] :percent :eta")
    for (ctype in clusters) {
        plot_df <- pca_coords
        plot_df$val <- heatmap_matrix_norm[match(plot_df$pathway, rownames(heatmap_matrix_norm)), 
            ctype]
        plot_df$val[is.na(plot_df$val)] <- 0
        top_genes_df <- plot_df %>% arrange(desc(val)) %>% slice_head(n = top_n)
        top_genes_list <- top_genes_df$pathway
        p <- ggplot(plot_df, aes(x = PC1, y = PC2, label = pathway)) + geom_point(data = plot_df %>% 
            arrange(val), aes(fill = val, size = val), shape = 21, color = "black", stroke = 0.2, 
            alpha = 0.8) + geom_point(data = top_genes_df, aes(fill = val, size = val), shape = 21, 
            color = "#D62728", stroke = 1.5, alpha = 1) + scale_fill_gradientn(colours = pal, 
            limits = c(0, 1)) + scale_size_continuous(range = c(1.5, 6)) + geom_text_repel(data = subset(plot_df, 
            pathway %in% top_genes_list), size = 3.5, max.overlaps = Inf, box.padding = 0.6, 
            color = "black", segment.color = "#D62728", segment.size = 0.5, fontface = "bold", 
            min.segment.length = 0) + theme_bw() + labs(title = ctype, x = paste0("PC1 (", pc1_var, 
            "%)"), y = paste0("PC2 (", pc2_var, "%)"), fill = "Value") + guides(size = "none") + 
            theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14), legend.position = "right")
        if (n_pathways < 3) 
            p <- p + expand_limits(x = c(-3, 3), y = c(-1, 1))
        result[[ctype]] <- p
        if (!dynamic) {
            safe_name <- gsub("[/ :]", "_", ctype)
            ggsave(file.path(output_dir, paste0(safe_name, ".png")), p, width = Width, height = Height)
        }
        pb$tick()
    }
    cat("\n=== Finished Successfully ===\n")
    return(result)
}

VlnPlot.metabolism <- function (obj, pathway, phenotype, levels = NULL, Width = 6, Height = 4, dynamic = F) 
{
    library(wesanderson)
    library(RColorBrewer)
    library(ggsci)
    library(progress)
    library(ggplot2)
    library(dplyr)
    input.pathway <- pathway
    input.parameter <- phenotype
    cat("Start VlnPlot\n\n")
    metadata <- obj@meta.data
    metabolism.matrix <- obj@assays$METABOLISM$score
    metadata[, input.parameter] <- as.character(metadata[, input.parameter])
    metabolism.matrix_sub <- t(metabolism.matrix[input.pathway, , drop = FALSE])
    total_steps <- length(input.pathway) * 2
    pb <- progress_bar$new(format = "  Processing [:bar] :percent eta: :eta", total = total_steps, 
        clear = FALSE, width = 60)
    gg_table <- c()
    input.pathway <- as.character(input.pathway)
    for (i in 1:length(input.pathway)) {
        gg_table <- rbind(gg_table, cbind(metadata[, input.parameter], input.pathway[i], metabolism.matrix_sub[, 
            i]))
        pb$tick()
    }
    gg_table <- data.frame(gg_table)
    colnames(gg_table) <- c("cluster", "Pathway", "Score")
    gg_table$Score <- as.numeric(as.character(gg_table$Score))
    if (!is.null(levels)) {
        gg_table$cluster <- factor(gg_table$cluster, levels = levels)
    }
    my_super_palette <- c("#E64B35", "#4DBBD5", "#00A087", "#3C5488", "#F39B7F", "#8491B4", "#91D1C2", 
        "#DC0000", "#7E6148", "#B09C85", "#BC3C29", "#0072B5", "#E18727", "#20854E", "#7876B1", 
        "#6F99AD", "#FFDC91", "#EE4C97", "#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", 
        "#8c564b", "#e377c2", "#7f7f7f", "#bcbd22", "#17becf", "#374E55", "#DF8F44", "#00A1D5", 
        "#B24745", "#79AF97", "#6A6599", "#80796B", "#f0b98d", "#ef9708", "#0fcfc0", "#9cded6", 
        "#d5eae7", "#f3e1eb", "#f6c4e1")
    n_groups <- length(unique(gg_table$cluster))
    if (n_groups > length(my_super_palette)) {
        colors <- colorRampPalette(my_super_palette)(n_groups)
    }
    else {
        colors <- my_super_palette
    }
    if (!dynamic) {
        output_dir <- paste0("./", unique(obj@meta.data$Cancer), "_", unique(obj@meta.data$dataset), 
            "VlnPlot")
        if (!dir.exists(output_dir)) {
            dir.create(output_dir)
        }
    }
    result <- list()
    for (select.pathway in input.pathway) {
        pathway_data <- subset(gg_table, Pathway == select.pathway)
        plot_box <- ggplot(data = pathway_data, aes(x = cluster, y = Score, fill = cluster)) + 
            geom_violin(scale = "width", trim = FALSE, alpha = 0.6, color = NA) + geom_jitter(width = 0.25, 
            alpha = 0.2, size = 0.05, color = "black") + theme_bw() + ylab("Metabolism Score") + 
            ggtitle(select.pathway) + theme(legend.position = "none", axis.title.x = element_blank(), 
            axis.text.x = element_text(angle = 45, hjust = 1), plot.title = element_text(size = 10, 
                face = "bold", hjust = 0.5), panel.grid.minor = element_blank(), panel.grid.major = element_line(size = 0.2, 
                color = "gray90")) + scale_fill_manual(values = colors)
        result[[select.pathway]] = plot_box
        if (!dynamic) {
            safe_name <- gsub("/", "_", select.pathway)
            safe_name <- gsub(" ", "_", safe_name)
            ggsave(filename = paste0(output_dir, "/", safe_name, ".png"), plot = plot_box, width = Width, 
                height = Height)
        }
        pb$tick()
    }
    return(result)
}

