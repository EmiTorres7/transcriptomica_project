### enr.BP_Up  GO Biological Process Enrichment ###

library(clusterProfiler)
library(ggplot2)


p <- clusterProfiler::dotplot(
  enr.BP_Up_df,
  x = "GeneRatio",
  color = "p.adjust",
  title = "",
  label_format = 60,      # más espacio para nombres largos
  decreasing = TRUE,
  font.size = 10,         # aumenta tamaño general
  showCategory = 20
) +
  
  # mejorar apariencia general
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
  ) +
  
  # mejorar escala de colores
  scale_color_continuous(
    low = "red",
    high = "blue",
    guide = guide_colorbar(reverse = TRUE)
  )

p

ggsave(
  "dotplot_enr_BP_Up.png",
  plot = p,
  width = 10,
  height = 8,
  dpi = 600
)


ggsave(
  "dotplot_enr_BP_Up.pdf",
  plot = p,
  width = 10,
  height = 8
)


#Opción 2: si SOLO tenés el data.frame
#Entonces no uses clusterProfiler::dotplot().
#Usá ggplot2 manualmente.
library(ggplot2)
library(dplyr)

df <- enr.BP_Up_df_mt

df$Description <- factor(
  df$Description,
  levels = rev(df$Description)
)

ggplot(df[1:20, ],
       aes(x = GeneRatio,
           y = Description,
           size = Count,
           color = p.adjust)) +
  
  geom_point() +
  
  scale_color_gradient(
    low = "red",
    high = "blue",
    trans = "reverse"
  ) +
  
  theme_bw(base_size = 12) +
  
  labs(
    title = "GO Biological Process Enrichment",
    x = "Gene Ratio",
    y = NULL
  ) +
  
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 16
    ),
    
    axis.text.y = element_text(
      size = 10,
      face = "bold"
    )
  )

ggsave(
  "dotplot_enr_BP_Up_mt.png",
  plot = p,
  width = 10,
  height = 8,
  dpi = 600
)

ggsave(
  "dotplot_enrBP_Up_mt.pdf",
  width = 10,
  height = 8
)
