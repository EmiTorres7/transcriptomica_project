# =========================
# Libraries
# =========================
library(ggplot2)
library(dplyr)

# =========================
# Data
# =========================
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
  ),
  
  # =========================
  # NOMINAL p-values
  # =========================
  
  pvalue = c(
    
    # GSE136200
    3.102175e-01,
    1.913115e-02,
    4.807805e-03,
    
    4.864406e-03,
    1.493817e-04,
    2.173589e-02,
    
    
    # T-cell
    4.277402e-01,   # TSHR   0.524
    3.166153e-01,   # B2M   -0.313
    8.446731e-02,   # HPRT1 -0.554
    
    # B-cell
    6.223999e-01,   # TSHR   0.330
    6.221248e-02,   # B2M   -0.584
    4.373054e-01,   # HPRT1 -0.250      
    
    # GSE227743
    8.379650e-02,
    9.293255e-01,
    2.386037e-01,
    
    8.488144e-01,
    1.147079e-02,
    2.893162e-02,
    
    
    # GSE51984
    6.051633e-03,
    5.211870e-03,
    1.144977e-06,
    
    1.190536e-08,
    1.502346e-17,
    1.323303e-08,
    
    
    # GSE221091
    8.691722e-01,
    7.691739e-05,
    8.520300e-07,
    
    4.505429e-03,
    2.012359e-06,
    1.062636e-06,
    
    
    # GSE60424
    2.447860e-03,
    1.018776e-03,
    4.855327e-06,
    
    7.113704e-01,
    2.641111e-10,
    5.789363e-09,
    
    
    # GSE107011
    2.766758e-02,
    2.781511e-02,
    1.911501e-02,
    
    3.631777e-01,
    3.527149e-01,
    1.430020e-02
  ),
  
  # =========================
  # ADJUSTED p-values
  # =========================
  
  padj = c(
    
    # GSE136200
    4.233823e-01,
    4.125392e-02,
    1.225832e-02,
    
    1.389310e-02,
    6.158967e-04,
    5.062305e-02,
    
    
    # GSE110159
    7.288687e-01,
    1.177778e-01,
    5.626833e-01,
    
    5.430652e-01,
    4.322788e-01,
    1.488321e-01,
    
    
    # GSE227743
    2.481695e-01,
    9.880346e-01,
    5.249866e-01,
    
    9.352619e-01,
    4.899188e-02,
    9.899752e-02,
    
    
    # GSE51984
    1.097491e-02,
    9.543317e-03,
    3.201143e-06,
    
    3.998273e-08,
    8.850909e-17,
    4.427170e-08,
    
    
    # GSE221091
    9.044381e-01,
    2.265462e-04,
    3.343998e-06,
    
    1.175348e-02,
    1.060122e-05,
    5.865495e-06,
    
    
    # GSE60424
    4.578805e-03,
    2.001702e-03,
    1.229364e-05,
    
    7.815454e-01,
    1.097289e-09,
    2.162570e-08,
    
    
    # GSE107011
    5.286870e-02,
    5.312145e-02,
    3.778217e-02,
    
    5.370094e-01,
    5.239537e-01,
    3.404380e-02
  )
)

# =========================
# Add metadata
# =========================
data <- data %>%
  mutate(
    
    Direction = ifelse(
      log2FC > 0,
      "Upregulated",
      "Downregulated"
    ),
    
    # Asterisks ONLY for TSHR using pvalue
    Signif = case_when(
      Gene == "TSHR" & pvalue < 0.001 ~ "***",
      Gene == "TSHR" & pvalue < 0.01  ~ "**",
      Gene == "TSHR" & pvalue < 0.05  ~ "*",
      TRUE ~ ""
    ),
    
    # Position of asterisks
    label_y = ifelse(
      log2FC > 0,
      log2FC + 0.35,
      log2FC - 0.35
    )
  )

View(data)

data <- data %>%
  mutate(
    xpos = case_when(
      Gene == "B2M"   ~ 1.0,
      Gene == "HPRT1" ~ 1.3,
      Gene == "TSHR"  ~ 1.6
    )
  )


# =========================
# Plot
# =========================
barplot_paper <- ggplot(
  data,
  aes(
    x = xpos,
    y = log2FC,
    fill = Direction
  )
) +
  
  # Bars
  geom_col(
    color = "black",
    linewidth = 0.2,
    width = 0.2
  ) +
  
  # Significance asterisks
  geom_text(
    aes(
      y = label_y,
      label = Signif
    ),
    size = 2,
    fontface = "bold"
  ) +
  
  # Panels
  facet_grid(
    Dataset ~ Group,
    scales = "free_y"
  ) +
  
  # Colors WITHOUT legend labels
  scale_fill_manual(
    values = c(
      "Upregulated" = "#1a9850",
      "Downregulated" = "#d73027"
    ),
    guide = "none"
  ) +
  
  scale_x_continuous(
    breaks = c(1.0, 1.3, 1.6),
    labels = c("B2M", "HPRT1", "TSHR")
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
    
    panel.spacing.x = unit(0.15, "lines"), 
    panel.spacing.y = unit(0.3, "lines"),
    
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
  filename = "Barplot_TSHR_significance_only_C.png",
  plot = barplot_paper,
  width = 8,
  height = 9,
  dpi = 600,
  bg = "white"
)

# =========================
# Save PDF
# =========================
ggsave(
  filename = "Barplot_TSHR_significance_only_C.pdf",
  plot = barplot_paper,
  width = 8,
  height = 9,
  device = cairo_pdf,
  bg = "white"
)

# =========================
# Save JPG
# =========================
ggsave(
  filename = "Barplot_TSHR_significance_only_C.jpg",
  plot = barplot_paper,
  width = 8,
  height = 9,
  dpi = 400,
  bg = "white"
)

# =========================
# Save TIFF
# =========================
ggsave(
  filename = "Barplot_TSHR_significance_only_C.tiff",
  plot = barplot_paper,
  width = 8,
  height = 9,
  dpi = 400,
  compression = "lzw",
  bg = "white"
)
