# =========================
# Libraries
# =========================
library(ggplot2)
library(dplyr)

# =========================
# Data
# =========================
data <- data.frame(
  
  Gene = c(
    "TSHR","B2M","HPRT1","TSHR","B2M","HPRT1",
    "TSHR","B2M","HPRT1","TSHR","B2M","HPRT1",
    "TSHR","B2M","HPRT1","TSHR","B2M","HPRT1",
    "TSHR","B2M","HPRT1","TSHR","B2M","HPRT1",
    "TSHR","B2M","HPRT1","TSHR","B2M","HPRT1",
    "TSHR","B2M","HPRT1","TSHR","B2M","HPRT1",
    "TSHR","B2M","HPRT1","TSHR","B2M","HPRT1"
  ),
  
  Dataset = c(
    rep("GSE136200",6),
    rep("GSE110159",6),
    rep("GSE227743",6),
    rep("GSE51984",6),
    rep("GSE221091",6),
    rep("GSE60424",6),
    rep("GSE107011",6)
  ),
  
  Group = rep(
    rep(c("T-cells","B-cells"), each = 3),
    times = 7
  ),
  
  log2FC = c(
    -0.519,-0.504,-0.743,
    -1.760,-0.942,-0.700,
    
    0.330,-0.584,-0.250,
    0.524,-0.313,-0.554,
    
    2.066,0.030,-0.340,
    0.255,-0.934,-0.704,
    
    2.155,-0.327,-0.630,
    4.418,-0.999,-0.741,
    
    -0.141,-0.591,-0.725,
    2.756,-0.835,-0.859,
    
    3.943,-0.488,-0.589,
    0.593,-1.083,-0.871,
    
    1.709,0.374,-0.333,
    0.847,-0.190,-0.419
  ),
  
  padj = c(
    0.20,0.30,0.40,
    0.001,0.06,0.07,
    
    0.50,0.10,0.90,
    0.03,0.20,0.08,
    
    0.0001,0.90,0.60,
    0.70,0.02,0.05,
    
    0.00001,0.50,0.30,
    0.000001,0.049,0.07,
    
    0.80,0.30,0.50,
    0.0005,0.04,0.03,
    
    0.00001,0.20,0.40,
    0.10,0.009,0.02,
    
    0.0003,0.70,0.50,
    0.04,0.60,0.80
  )
)

# =========================
# Metadata
# =========================
data <- data %>%
  
  mutate(
    
    Direction = ifelse(
      log2FC > 0,
      "Up",
      "Down"
    ),
    
    # ONLY TSHR gets significance stars
    Signif = case_when(
      
      Gene == "TSHR" & padj < 0.001 ~ "***",
      
      Gene == "TSHR" & padj < 0.01 ~ "**",
      
      Gene == "TSHR" & padj < 0.05 ~ "*",
      
      TRUE ~ ""
    ),
    
    # Position for significance labels
    label_y = ifelse(
      log2FC > 0,
      log2FC + 0.35,
      log2FC - 0.35
    )
  )

# =========================
# Plot
# =========================
barplot_paper <- ggplot(
  data,
  aes(
    x = Gene,
    y = log2FC,
    fill = Direction
  )
) +
  
  # Bars
  geom_col(
    color = "black",
    linewidth = 0.2,
    width = 0.75
  ) +
  
  # Significance stars
  geom_text(
    aes(
      y = label_y,
      label = Signif
    ),
    size = 4,
    fontface = "bold"
  ) +
  
  # Panels
  facet_grid(
    Dataset ~ Group,
    scales = "free_y"
  ) +
  
  # Colors
  scale_fill_manual(
    values = c(
      "Up" = "#1a9850",
      "Down" = "#d73027"
    )
  ) +
  
  # Reference lines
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
  
  # Labels
  labs(
    title = "",
    subtitle = "Relative to monocyte baseline",
    y = expression(log[2]*" Fold Change"),
    x = NULL
  ) +
  
  # Theme
  theme_bw(base_size = 11) +
  
  theme(
    
    axis.text.x = element_text(
      face = "italic",
      size = 9,
      angle = 45,
      hjust = 1
    ),
    
    axis.text.y = element_text(
      size = 8
    ),
    
    strip.background = element_rect(
      fill = "grey90",
      color = "grey70"
    ),
    
    strip.text = element_text(
      face = "bold",
      size = 8
    ),
    
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    
    panel.spacing.y = unit(0.3, "lines"),
    
    # REMOVE legend
    legend.position = "none",
    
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
# Save PNG
# =========================
ggsave(
  filename = "Barplot_TSHR_significance.png",
  plot = barplot_paper,
  width = 11,
  height = 14,
  dpi = 600,
  bg = "white"
)

# =========================
# Save PDF
# =========================
ggsave(
  filename = "Barplot_TSHR_significance.pdf",
  plot = barplot_paper,
  width = 11,
  height = 14,
  device = cairo_pdf,
  bg = "white"
)

save.image(file = ".RData", compress = "xz")
