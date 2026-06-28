library(ggplot2)
library(dplyr)

datos_limpios$Grupo <- factor(
  datos_limpios$Grupo,
  levels = c(
    "Control 1",
    "Control 2",
    "Treated 1",
    "Treated 2",
    "Treated 3",
    "Treated 4"
  )
)

resumen_grafico$Grupo <- factor(
  resumen_grafico$Grupo,
  levels = c(
    "Control 1",
    "Control 2",
    "Treated 1",
    "Treated 2",
    "Treated 3",
    "Treated 4"
  )
)


sig_labels <- data.frame(
  Gene = "IFRD1",
  Grupo = "Treated 3",
  label = "*",
  y = 24.5
)

## recomedado este
sig_labels <- resumen_grafico %>%
  filter(Gene == "IFRD1",
         Grupo == "Treated 2") %>%
  mutate(
    label = "*",
    y = Media + SE + 2
  )

# 2. Crear el gráfico de barras con dos paneles (facets)
p_paneles <- ggplot(resumen_grafico,
            aes(x = Grupo, y = Media, fill = Grupo)) +
  
  geom_bar(
    stat = "identity",
    color = "black",
    linewidth = 0.6,
    width = 0.65
  ) +
  
  geom_errorbar(
    aes(ymin = Media - SE,
        ymax = Media + SE),
    width = 0.15,
    linewidth = 0.7
  ) +
  
  geom_text(
    data = sig_labels,
    aes(x = Grupo, y = y, label = label),
    inherit.aes = FALSE,
    size = 8
  ) +
  
  facet_wrap(
    ~ Gene,
    scales = "free_y"
  ) +
  
  labs(
    x = "",
    y = "Relative Expression Ratio"
  ) +
  
  scale_fill_manual(
    values = c(
      "Control 1" = "#F7F7F7",
      "Control 2" = "#5C5C5C",
      "Treated 1" = "#AFCBEA", #4F9D9D
      "Treated 2" = "#4A90C2", 
      "Treated 3" = "#F6B26B",  
      "Treated 4" = "#D96B27" #0F4C5C
    )
  )  +

  scale_x_discrete(
    labels = c(
      "Control 1" = "Vehicle\n control",
      "Control 2" = "LPS",
      "Treated 1" = "TSH 1",
      "Treated 2" = "TSH 1 + LPS",
      "Treated 3" = "TSH 10",
      "Treated 4" = "TSH 10 + LPS"
    )
  ) +
  
  theme_bw(base_size = 14) +
  
  theme(
    legend.position = "none",
    
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    
    strip.background = element_rect(
      linewidth = 0.8,
      color = "black"
    ),
    
    strip.text = element_text(
      face = "bold.italic",
      size = 12
    ),
    
    axis.text.x = element_text(
      face = "bold",
      angle = 48,
      hjust = 1,
      vjust = 0.9,
      size = 10.5,
      color = "black",
      lineheight = 0.85,
    ),
    
    axis.text.y = element_text(
      size = 11,
      color = "black"
    ),
    
    axis.title = element_text(
      face = "bold",
      size = 14
    ),
    
    panel.border = element_rect(
      linewidth = 0.8,
      color = "black"
    )
  )

p_paneles


ggsave(
  "qPCR_barplot_6.3.tiff",
  plot = p_paneles,
  width = 8,
  height = 5,
  units = "in",
  dpi = 600,
  compression = "lzw"
)
