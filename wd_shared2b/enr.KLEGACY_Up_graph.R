## enr.KLEGACY_Up - GO Biological Process Enrichment ##

library(clusterProfiler)
library(ggplot2)

p_klegacy <- clusterProfiler::dotplot(
  enr.KLEGACY_Up,
  x = "GeneRatio",
  color = "p.adjust",
  title = "",
  label_format = 60,      # evita cortar nombres largos
  decreasing = TRUE,
  font.size = 10,
  showCategory = 20
) +
  
  # aumentar tamaño de puntos
  scale_size(range = c(4, 10)) +
  
  # paleta más limpia para papers
  scale_color_gradient(
    low = "red",
    high = "blue",
    trans = "reverse"
  ) +
  
  # tema publication-ready
  theme_bw(base_size = 12) +
  
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 16
    ),
    
    axis.text.y = element_text(
      size = 10,
      face = "bold"
    ),
    
    axis.text.x = element_text(
      size = 10
    ),
    
    axis.title = element_text(
      size = 12,
      face = "bold"
    ),
    
    legend.title = element_text(
      size = 11,
      face = "bold"
    ),
    
    legend.text = element_text(
      size = 10
    ),
    
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    
    plot.margin = margin(10, 15, 10, 10)
  )

p_klegacy

ggsave(
  "dotplotenr_KLEGACY_Up.png",
  plot = p,
  width = 11,
  height = 8,
  dpi = 600
)

ggsave(
  "dotplot_KLEGACY_Up.pdf",
  plot = p,
  width = 11,
  height = 8
)

