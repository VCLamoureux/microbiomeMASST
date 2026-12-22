# Figure 4b, Supplementary Figure 7 and Table S21 | File-level co-occurrence.
# Adapted from VCLamoureux/microbiomeMASST c5a3325e2f36, MIT license.
# In 04_ACE run Rscript Cooccurrence_ACE_drugs.R.
# Calculations use base R. For plots install networkD3, htmlwidgets, ComplexUpset and ggplot2.
out <- "cooccurrence_results"
dir.create(out, showWarnings = FALSE)
save_table <- function(x, file) write.csv(x, file.path(out, file), row.names = FALSE)
matches <- read.csv("Fig_4b_spectral_matches.csv", check.names = FALSE, fileEncoding = "UTF-8")
excluded <- read.csv("Dataset_exclusions.csv")[[1L]]
labels <- c(enalapril = "Enalapril", Enalaprilat = "Enalaprilat",
            enalapril_proline = "Desprolyl-enalapril",
            enalaprilat_proline = "Desprolyl-enalaprilat", moexipril = "Moexipril",
            quinapril = "Quinapril", ramipril = "Ramipril", trandolapril = "Trandolapril")
stopifnot(setequal(names(labels), unique(matches$compound_name)))
dataset <- sub("^[^:]+:([^:]+):.*$", "\\1", matches$USI)
selected <- matches$Cosine >= 0.70 & matches[["Matching Peaks"]] >= 4 & !dataset %in% excluded
hits <- matches[selected, ]
ids <- sub(":scan:.*$", "", hits$USI)
files <- sort(unique(ids))
by_study <- sub("^[^:]+:([^:]+):.*$", "\\1", files)
counts <- table(factor(ids, levels = files),
                factor(hits$compound_name, levels = names(labels), labels = labels))
mat <- as.data.frame.matrix(counts > 0) * 1L
names(mat) <- unname(labels)
stopifnot(nrow(matches) == 4515, nrow(hits) == 3979, length(files) == 684,
          length(unique(by_study)) == 67, all(rowSums(mat) >= 1))
E <- rowSums(mat[,1:2]) > 0
M <- rowSums(mat[,3:4]) > 0
A <- rowSums(mat[,5:8]) > 0
group <- ifelse(E & A, "Both groups", ifelse(E, "Enalapril and/or enalaprilat only",
                 ifelse(A, "Other ACE inhibitors only", "Metabolite only")))
eligible <- xor(E, A)
save_table(data.frame(Dataset = by_study, "File identifier" = files, mat,
  "Retained spectral matches" = rowSums(counts), "Drug group" = group,
  "Metabolite match" = as.integer(M), "Included in Fisher test" = as.integer(eligible),
  check.names = FALSE), "presence.csv")

# Only this comparison requires mutually exclusive drug groups.
stopifnot(sum(E & A) == 4, sum(!E & !A) == 5, sum(eligible) == 675)
tab <- table(factor(E[eligible], levels = c(TRUE, FALSE),
                    labels = c("Enalapril and/or enalaprilat", "Other ACE inhibitors")),
             factor(M[eligible], levels = c(TRUE, FALSE), labels = c("Present", "Absent")))
stopifnot(all(tab == matrix(c(168, 329, 1, 177), nrow = 2, byrow = TRUE)))
test <- fisher.test(tab, alternative = "two.sided", conf.level = 0.95)
result <- data.frame(conditional_OR = unname(test$estimate), lower_95 = test$conf.int[1],
                     upper_95 = test$conf.int[2], p = test$p.value)
save_table(data.frame(Group = rownames(tab), as.data.frame.matrix(tab), Total = rowSums(tab)),
           "S21_contingency_table.csv")
save_table(result, "S21_exact_test.csv")
print(tab)
print(result)

# Pairwise proportions and intersections use all retained files.
pairs <- do.call(rbind, combn(names(mat), 2, simplify = FALSE, FUN = function(n) {
  a <- mat[[n[1]]] == 1
  b <- mat[[n[2]]] == 1
  both <- sum(a & b)
  either <- sum(a | b)
  data.frame(A = n[1], B = n[2], A_count = sum(a), B_count = sum(b),
             both, either, both_per_A = both/sum(a), both_per_B = both/sum(b),
             both_per_union = both/either)
}))
save_table(pairs, "Pairwise_counts.csv")
intersections <- aggregate(list(Files = rep(1L, nrow(mat))), by = mat, FUN = sum)
intersections <- intersections[order(-intersections$Files), ]
stopifnot(nrow(intersections) == 18, sum(intersections$Files) == 684)
save_table(intersections, "intersections.csv")

# Each positive link is a file count. Links can overlap.
drugs <- names(mat)[c(1,5:8)]
per_drug <- do.call(rbind, lapply(drugs, function(n) {
  freq <- table(by_study[mat[[n]] == 1])
  data.frame(Source = names(freq), Target = n, Files = as.integer(freq))
}))
other <- rbind(data.frame(Source = drugs, Target = "Enalaprilat"),
               data.frame(Source = names(mat)[1:2], Target = names(mat)[3:4]))
other$Files <- mapply(function(a, b) sum(mat[[a]] & mat[[b]]), other$Source, other$Target)
links <- rbind(per_drug, other[other$Files > 0, ])
stopifnot(nrow(links) == 106)
save_table(links, "links.csv")
if (requireNamespace("networkD3", quietly = TRUE) && requireNamespace("htmlwidgets", quietly = TRUE)) {
  nodes <- data.frame(name = unique(c(sort(unique(per_drug$Source)), drugs, names(mat)[2:4])))
  links$IDsource <- match(links$Source, nodes$name) - 1L
  links$IDtarget <- match(links$Target, nodes$name) - 1L
  sn <- networkD3::sankeyNetwork(Links = links, Nodes = nodes, Source = "IDsource",
    Target = "IDtarget", Value = "Files", NodeID = "name", sinksRight = FALSE,
    iterations = 0, nodeWidth = 35, nodePadding = 10, fontSize = 14, width = 700, height = 1200)
  htmlwidgets::saveWidget(sn, file.path(out, "Figure_4b.html"), selfcontained = FALSE)
} else message("Sankey plot requires networkD3 and htmlwidgets.")
if (requireNamespace("ComplexUpset", quietly = TRUE) && requireNamespace("ggplot2", quietly = TRUE)) {
  plot_data <- as.data.frame(lapply(mat, as.logical), check.names = FALSE)
  p <- ComplexUpset::upset(plot_data, names(mat)[c(1,2,7,6,8,5,3,4)],
     base_annotations = list("Intersection size" = ComplexUpset::intersection_size()),
     width_ratio = 0.3)
  ggplot2::ggsave(file.path(out, "Supplementary_Figure_7.pdf"), p, width = 9, height = 5)
} else message("UpSet plot requires ComplexUpset and ggplot2.")
