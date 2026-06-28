library(ggplot2)

p <- clusterProfiler::dotplot(
  enrKEGG_Up,
  x = "GeneRatio",
  color = "p.adjust",
  title = "",
  label_format = 60,
  decreasing = TRUE,
  font.size = 10,
  showCategory = 20
) +
  theme_bw(base_size = 12) +
  
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 14
    ),
    
    axis.text.y = element_text(
      size = 9,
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
      size = 9
    )
  )

p

ggsave(
  "KEGG_Up.png",
  plot = p,
  width = 10,
  height = 8,
  dpi = 600
)
