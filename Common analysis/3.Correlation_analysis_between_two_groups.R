library(ggplot2)
library(ggpubr)
data <- read.csv("data2.csv")

cor_test <- cor.test(data$AMP, data$PRPP, method = "pearson")
r_value <- round(cor_test$estimate, 3)
p_value <- cor_test$p.value
p_label <- ifelse(p_value < 0.001, "p < 0.001", paste("p =", round(p_value, 3)))

# 创建发表级散点图
p <- ggplot(data, aes(x = AMP, y = PRPP)) +
  geom_point(size = 1.5, alpha = 0.6, color = "#2E86AB") +
  geom_smooth(method = "lm", se = TRUE, color = "#A23B72", fill = "#A23B72", alpha = 0.2) +
  stat_cor(method = "pearson", 
           label.x = min(data$AMP), 
           label.y = max(data$PRPP),
           size = 4.5) +
  labs(
    title = "AMP vs PRPP Correlation",
    x = "AMP (scFEA score)",
    y = "PRPP (scFEA score)"
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10),
    panel.grid.major = element_line(color = "gray90", size = 0.5),
    panel.grid.minor = element_blank()
  )

ggsave("AMP_PRP_correlation_ISC.pdf", plot = p, width = 6, height = 5, dpi = 300)

cat("Correlation Analysis Results:\n")
cat(paste("Pearson's r =", r_value, "\n"))
cat(paste("P-value =", p_value, "\n"))
cat(paste("Number of cells =", nrow(data), "\n"))