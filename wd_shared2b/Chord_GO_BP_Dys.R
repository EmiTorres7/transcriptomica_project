library(circlize)
library(dplyr)
library(tidyr)
library(RColorBrewer)

# =========================
# DATOS
# =========================

df_individual <- enrGO_BP_Dys_df %>% 
  separate_rows(geneID, sep = "/") %>%
  select(Description, geneID)

# OPCIONAL:
# Filtrar top términos para evitar saturación
<<<<<<< HEAD
#top_terms <- unique(df_individual$Description)[1:5]
#df_individual <- df_individual %>%
#  filter(Description %in% top_terms)
=======
top_terms <- unique(df_individual$Description)[1:20]
df_individual <- df_individual %>%
  filter(Description %in% top_terms)
>>>>>>> 84fbb6e (agrego modificaciones código R shared_mechs_6)


library(stringr)

df_individual$Description <- str_wrap(
  df_individual$Description,
  width = 25
)

# =========================
# COLORES
# =========================
procesos <- unique(df_individual$Description)
genes <- unique(df_individual$geneID)

library(circlize)
library(dplyr)
library(tidyr)
library(RColorBrewer)

# Generar suficientes colores automáticamente
colores_procesos <- colorRampPalette(
  brewer.pal(8, "Set2")
)(length(procesos))

grid.col <- c(
  setNames(colores_procesos, procesos),
  setNames(rep("grey70", length(genes)), genes)
)

# =========================
# CONFIGURAR ESPACIADO
# =========================
circos.clear()

# Captura de sectores
chordDiagram(df_individual, annotationTrack = NULL)
real_sectors <- get.all.sector.index()
circos.clear()

es_proceso <- real_sectors %in% procesos

#gaps <- rep(1, length(real_sectors))
gaps <- ifelse(
  real_sectors %in% procesos,
  6,
  1
)

# espacio grande entre procesos y genes
gaps[max(which(es_proceso))] <- 10
gaps[length(real_sectors)] <- 10

# =========================
# EXPORTAR EN ALTA CALIDAD
# =========================

tiff(
  filename = "Chord_GO_BP_Dys_HQ.tiff",
  width = 4000,
  height = 4000,
  res = 600,
  compression = "lzw"
)

# =========================
# PARÁMETROS GLOBALES
# =========================

circos.par(
  start.degree = 90,
  gap.after = gaps,
  track.margin = c(0.01, 0.01),
  cell.padding = c(0, 0, 0, 0)
)

# =========================
# CHORD DIAGRAM
# =========================
chordDiagram(
  df_individual,
  grid.col = grid.col,
  transparency = 0.35,
  directional = 0,
  annotationTrack = "grid",
  preAllocateTracks = list(track.height = 0.30),
  link.border = NA,
  link.lwd = 1.5
)

# =========================
# ETIQUETAS
# =========================
circos.track(
  track.index = 1,
  bg.border = NA,
  panel.fun = function(x, y) {
    
    sector.name <- get.cell.meta.data("sector.index")
    xlim <- get.cell.meta.data("xlim")
    ylim <- get.cell.meta.data("ylim")
    
    # tamaño diferente para procesos y genes
    cex_size <- 0.45
    
    circos.text(
      x = mean(xlim),
      y = ylim[1] + 0.18,
      labels = sector.name,
      facing = "clockwise",
      niceFacing = TRUE,
      adj = c(0, 0.5),
      cex = 0.38,
      font = ifelse(sector.name %in% procesos, 2, 1)
    )
  }
)

title(
  "",
  cex.main = 1.8,
  font.main = 2
)

dev.off()

circos.clear()
