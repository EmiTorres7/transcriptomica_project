# =========================
# Libraries
# =========================
library(ggplot2)
library(dplyr)

# =========================
# Data
# =========================
View(data)
data <- data.frame(
  Gene = rep(c("TSHR", "B2M", "HPRT1"), times = 14),
  
  Dataset = rep(c("GSE136200", "GSE110159", "GSE227743",
                  "GSE51984", "GSE221091", "GSE60424",
                  "GSE107011"), each = 6),
  
  Group = rep(rep(c("T-cells", "B-cells"), each = 3), times = 7),
  
  log2FC = c(
    # GSE136200
    -0.519, -0.504, -0.743,
    -1.760, -0.942, -0.700,
    
    # GSE110159
    0.330, -0.584, -0.250,
    0.524, -0.313, -0.554,
    
    # GSE227743
    2.066, 0.030, -0.340,
    0.255, -0.934, -0.704,
    
    # GSE51984
    2.155, -0.327, -0.630,
    4.418, -0.999, -0.741,
    
    # GSE221091
    -0.141, -0.591, -0.725,
    2.756, -0.835, -0.859,
    
    # GSE60424
    3.943, -0.488, -0.589,
    0.593, -1.083, -0.871,
    
    # GSE107011
    1.709, 0.374, -0.333,
    0.847, -0.190, -0.419
  )
)

# =========================
# Add metadata
# =========================
data <- data %>%
  mutate(
    Direction = ifelse(log2FC > 0, "Upregulated", "Downregulated"),
    Significant = abs(log2FC) >= 1
  )

# =========================
# Barplot
# =========================
barplot_paper <- ggplot(
  data,
  aes(x = Gene,
      y = log2FC,
      fill = Direction)
) +
  
  geom_col(
    color = "black",
    linewidth = 0.2,
    width = 0.75
  ) +
  
  facet_grid(
    Dataset ~ Group,
    scales = "free_y"
  ) +
  
  scale_fill_manual(
    values = c(
      "Upregulated" = "#1a9850",
      "Downregulated" = "#d73027"
    )
  ) +
  
  geom_hline(
    yintercept = 0,
    color = "black",
    linewidth = 0.4
  ) +
  
  geom_hline(
    yintercept = c(-1, 1),
    linetype = "dashed",
    color = "grey40",
    linewidth = 0.3
  ) +
  
  labs(
    title = "",
    subtitle = "Gene expression in T-cells and B-cells (Baseline: Monocytes)",
    y = expression(log[2]*" Fold Change"),
    x = NULL,
    fill = NULL
  ) +
  
  theme_bw(base_size = 11) +
  
  theme(
    # X labels
    axis.text.x = element_text(
      face = "italic",
      size = 9,
      angle = 45,
      hjust = 1
    ),
    
    # Y labels
    axis.text.y = element_text(size = 8),
    
    # Facet labels
    strip.background = element_rect(
      fill = "grey90",
      color = "grey70"
    ),
    
    strip.text = element_text(
      face = "bold",
      size = 8
    ),
    
    # Remove extra grid
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    
    # Spacing
    panel.spacing.y = unit(0.3, "lines"),
    
    # Legend
    legend.position = "top",
    
    # Titles
    plot.title = element_text(
      face = "bold",
      size = 14
    ),
    
    plot.subtitle = element_text(
      size = 10
    )
  )

# =========================
# Show plot
# =========================
barplot_paper

# =========================
# Save plot
# =========================
ggsave(
  filename = "Barplot_CrossDataset_GeneExpression.png",
  plot = barplot_paper,
  width = 11,
  height = 14,
  dpi = 600,
  bg = "white"
)

ggsave(
  filename = "Barplot_CrossDataset_GeneExpression.pdf",
  plot = barplot_paper,
  width = 11,
  height = 14,
  device = cairo_pdf,
  bg = "white"
)
