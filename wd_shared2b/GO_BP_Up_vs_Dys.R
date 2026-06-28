# Extraer términos
up_terms  <- enrGO_BP_Up_df$Description
dys_terms <- enrGO_BP_Dys_df$Description

# Calcular longitud máxima
max_len <- max(length(up_terms), length(dys_terms))

# Completar con NA hasta igualar tamaños
length(up_terms)  <- max_len
length(dys_terms) <- max_len

# Crear tabla
GO_terms_table <- data.frame(
  Up  = up_terms,
  Dys = dys_terms
)

# Ver tabla
View(GO_terms_table)

# Guardar en Excel
library(openxlsx)

write.xlsx(
  GO_terms_table,
  file = "GO_BP_Up_vs_Dys.xlsx",
  rowNames = FALSE
)
