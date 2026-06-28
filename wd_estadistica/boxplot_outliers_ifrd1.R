# plot ----
#Boxplot para identificar visualmente los outliers en IFRD1
library(ggplot2)
library(dplyr)


p_outlier_ifrd <- ggplot(
  datos_limpios %>% filter(Gene == "IFRD1"),
  aes(x = Grupo, y = Ratio, fill = Grupo)
) +
  geom_boxplot(
    width = 0.65,
    linewidth = 0.8,
    outlier.color = "red",
    outlier.shape = 16,
    outlier.size = 3
  ) +
  geom_jitter(
    width = 0.12,
    size = 2.5,
    alpha = 0.7,
    color = "black"
  ) +
  labs(
    title = "IFRD1 Expression",
    x = "Experimental Group",
    y = "Expression Ratio"
  ) +
  theme_classic(base_size = 14) +
  theme(
    legend.position = "none",
    
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      size = 12,
      color = "black"
    ),
    
    axis.text.y = element_text(
      size = 12,
      color = "black"
    ),
    
    axis.title = element_text(
      size = 14,
      face = "bold"
    ),
    
    plot.title = element_text(
      size = 16,
      face = "bold",
      hjust = 0.5
    ),
    
    axis.line = element_line(
      linewidth = 0.8,
      color = "black"
    )
  )

p_outlier_ifrd



ggsave(
  "IFRD1_boxplot.tiff",
  p_outlier_ifrd,
  width = 8,
  height = 6,
  units = "in",
  dpi = 600,
  compression = "lzw"
)

ggsave(
  "IFRD1_boxplot.png",
  p_outlier_ifrd,
  width = 8,
  height = 6,
  units = "in",
  dpi = 600
)
