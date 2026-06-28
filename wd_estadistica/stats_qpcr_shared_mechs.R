setwd("/Users/mtellechea/Library/CloudStorage/OneDrive-CEDIE-CentrodeInvestigacionesEndocrinológicas/LABORATORIO4 - Documentos/proyecto TRANSCRIPTOMICA/wd_estadistica")

install.packages(c("tidyverse", "readxl", "multcompView", "multcomp"))
library(readxl)
library(tidyverse)
library(multcompView)
library(multcomp)

# load data ----
datos_raw <- read_excel("stats_qpcr_shared_mechs.xlsx")
View(datos_raw)

datos_limpios_1 <- datos_raw %>%
  # Convertimos la tabla a formato largo (columnas: Grupo, Gene, Ratio)
  pivot_longer(cols = c(MEF2A, IFRD1), 
               names_to = "Gene", 
               values_to = "Ratio") %>%
  # Eliminamos filas con valores faltantes (NA) en la columna Ratio
  # drop_na(Ratio) %>%
  # Convertimos a factores para el análisis estadístico
  mutate(Grupo = as.factor(Grupo),
         Gene = as.factor(Gene))


# ANÁLISIS 1: GEN MEF2A ----
df_mef2a <- datos_limpios %>% filter(Gene == "MEF2A")
View(df_mef2a)
write_xlsx(df_mef2a, "df_mef2a.xlsx")

# 1. Ajustar Modelo Lineal (ANOVA)
modelo_mef2a <- aov(Ratio ~ Grupo, data = df_mef2a)

# 2. Test de Normalidad de Shapiro-Wilk (sobre residuos)
shapiro_mef2a <- shapiro.test(residuals(modelo_mef2a))
print(shapiro_mef2a) # no significativo = distribucion normal p-value = 0.4878

# 3. Resultado del ANOVA Global
print(summary(modelo_mef2a))
modelo_mef2a_aov <- summary(modelo_mef2a)
library(writexl)
modelo_mef2a_aov <- write_xlsx(modelo_mef2a_aov, "modelo_mef2a_aov.xlsx")

# 4. Post-Hoc de Tukey (Comparaciones múltiples)
tukey_mef2a <- TukeyHSD(modelo_mef2a)
print(tukey_mef2a)
class(tukey_mef2a)

# 1. Forzar a R a que 'vehicle' sea el grupo de referencia (Control)
df_mef2a <- datos_limpios_1 %>% 
  filter(Gene == "MEF2A") %>% 
  mutate(Grupo = relevel(Grupo, ref = "vehicle"))

write_xlsx(df_mef2a, "df_mef2a_c.xlsx")

# 2. Ajustar el ANOVA con la referencia corregida
modelo_mef2a <- aov(Ratio ~ Grupo, data = df_mef2a)

# 3. Correr el test de Dunnett
dunnett_mef2a <- glht(modelo_mef2a, linfct = mcp(Grupo = "Dunnett"))

# 4. Ver los resultados limpios
summary(dunnett_mef2a)
class(dunnett_mef2a)

# Dunnett lo usan en este paper por ejemplo: PMID: 42199088

# ANÁLISIS 2: GEN IFRD1 ----
df_ifrd1 <- datos_limpios %>% filter(Gene == "IFRD1")

# 1. Ajustar Modelo Lineal (ANOVA)
modelo_ifrd1 <- aov(Ratio ~ Grupo, data = df_ifrd1)

# 2. Test de Normalidad de Shapiro-Wilk (sobre residuos)
shapiro_ifrd1 <- shapiro.test(residuals(modelo_ifrd1))
print(shapiro_ifrd1) # significativo p-value = 0.002323

# NOTA IMPORTANTE: Si el p-valor de arriba es menor a 0.05, los datos no son normales.
# usar logaritmo base 2:
modelo_ifrd1 <- aov(log2(Ratio) ~ Grupo, data = df_ifrd1)
# sigue dando significativo

# Ajustar el modelo con la transformación inversa
modelo_inverso <- aov((1 / Ratio) ~ Grupo, data = df_ifrd1)

# Evaluar normalidad de los residuos
shapiro.test(residuals(modelo_inverso))
# sigue dando significativo (peor)

# Ajustar el modelo con raíz cuadrada
modelo_raiz <- aov(sqrt(Ratio) ~ Grupo, data = df_ifrd1)

# Evaluar normalidad
shapiro.test(residuals(modelo_raiz))
# sigue dando significativo (peor)

library(MASS)

# 1. El modelo lineal original necesita un ajuste (sumamos un valor mínimo si hubiera ceros, pero tus ratios son > 0)
modelo_original <- lm(Ratio ~ Grupo, data = df_ifrd1)

# 2. Correr Box-Cox para encontrar el mejor lambda
bc <- boxcox(modelo_original, plotit = TRUE)
mejor_lambda <- bc$x[which.max(bc$y)]

# Imprimir el lambda sugerido
print(paste("El mejor lambda es:", mejor_lambda))

# 3. Aplicar la transformación óptima según el lambda obtenido
# Si lambda es cercano a 0, equivale a log(X). Si es 0.5, a raíz cuadrada. Si es -1, a inversa.
df_ifrd1 <- df_ifrd1 %>%
  mutate(Ratio_Transformado = (Ratio^mejor_lambda - 1) / mejor_lambda)

# 4. Ajustar el ANOVA final y probar normalidad
modelo_boxcox <- aov(Ratio_Transformado ~ Grupo, data = df_ifrd1)
shapiro.test(residuals(modelo_boxcox))
# sigue dando significativo

# NO PUEDO HACER ANOVA
# 3. Resultado del ANOVA Global
print(summary(modelo_ifrd1))

# 4. Post-Hoc de Tukey (Comparaciones múltiples)
tukey_ifrd1 <- TukeyHSD(modelo_ifrd1)
print(tukey_ifrd1)

# no parametricos ----
install.packages("FSA")
library(FSA)

# A) Test Global de Kruskal-Wallis
kruskal_ifrd1 <- kruskal.test(Ratio ~ Grupo, data = df_ifrd1)
kruskal_ifrd1

# B) Test Post-Hoc de Dunn
dunn_ifrd1 <- dunnTest(Ratio ~ Grupo, data = df_ifrd1, method = "holm")
dunn_ifrd1

# Test de Wilcoxon (Mann-Whitney) ejecutado de forma individual para las 5 comparaciones
# aplicando luego la corrección de Holm basada en 5 comparaciones
# lo usan en PMID: 28281692

library(readxl)
library(tidyverse)

# 1. Ejecutar los tests de Wilcoxon uno a uno para los pares de interés (p-valores brutos)
p_c1_vs_c2 <- wilcox.test(Ratio ~ Grupo, data = df_ifrd1 %>% filter(Grupo %in% c("vehicle", "LPS")))$p.value
p_c1_vs_t1 <- wilcox.test(Ratio ~ Grupo, data = df_ifrd1 %>% filter(Grupo %in% c("vehicle", "TSH 1")))$p.value
p_c1_vs_t2 <- wilcox.test(Ratio ~ Grupo, data = df_ifrd1 %>% filter(Grupo %in% c("vehicle", "TSH 1 + LPS")))$p.value
p_c1_vs_t3 <- wilcox.test(Ratio ~ Grupo, data = df_ifrd1 %>% filter(Grupo %in% c("vehicle", "TSH 10")))$p.value
p_c1_vs_t4 <- wilcox.test(Ratio ~ Grupo, data = df_ifrd1 %>% filter(Grupo %in% c("vehicle", "TSH 10 + LPS")))$p.value

# Vector con los p-valores brutos
p_valores_brutos <- c(p_c1_vs_c2, p_c1_vs_t1, p_c1_vs_t2, p_c1_vs_t3, p_c1_vs_t4)

# 2. APLICAR CORRECCIÓN DE HOLM BASADA SOLO EN ESTAS 5 COMPARACIONES
p_valores_ajustados <- p.adjust(p_valores_brutos, method = "holm")

# 3. Armar la tabla final de resultados
tabla_resultados <- data.frame(
  Comparison = c(
    "vehicle vs LPS",
    "vehicle 1 vs TSH 1",
    "vehicle 1 vs TSH 1 + LPS",
    "vehicle 1 vs TSH 10",
    "vehicle 1 vs TSH 10 + LPS"
  ),
  P_Value_Raw = p_valores_brutos,
  P_Value_Adjusted = p_valores_ajustados
)

tabla_resultados
class(tabla_resultados)
library(writexl)
write_xlsx(tabla_resultados, "tabla_resultados.xlsx")

# outliers ----
install.packages("outliers")

library(tidyverse)
library(outliers)

write_xlsx(datos_limpios, "datos_limpios.xlsx")

# 1. Filtramos solo los datos del Control 1 para IFRD1
unique(datos_limpios$Grupo)
#renombrar los grupos 
datos_limpios$Grupo <- recode(datos_limpios$Grupo,
                              "vehicle" = "Control 1",
                              "LPS" = "Control 2",
                              "TSH 1" = "Treated 1",
                              "TSH 1 + LPS" = "Treated 2",
                              "TSH 10" = "Treated 3",
                              "TSH 10 + LPS" = "Treated 4")
unique(datos_limpios$Grupo)
table(datos_limpios$Grupo)

# Grupo Control 1
control1_ifrd1 <- datos_limpios %>% 
  filter(Gene == "IFRD1" & Grupo == "Control 1") %>% 
  pull(Ratio)

class(control1_ifrd1)

# Grupo Control 2
control2_ifrd1 <- datos_limpios %>% 
  filter(Gene == "IFRD1" & Grupo == "Control 2") %>% 
  pull(Ratio)

# Grupo Treated 1
treated1_ifrd1 <- datos_limpios %>% 
  filter(Gene == "IFRD1" & Grupo == "Treated 1") %>% 
  pull(Ratio)

# Grupo Treated 2
treated2_ifrd1 <- datos_limpios %>% 
  filter(Gene == "IFRD1" & Grupo == "Treated 2") %>% 
  pull(Ratio)

# Grupo Treated 3
treated3_ifrd1 <- datos_limpios %>% 
  filter(Gene == "IFRD1" & Grupo == "Treated 3") %>% 
  pull(Ratio)

# Grupo Treated 4
treated4_ifrd1 <- datos_limpios %>% 
  filter(Gene == "IFRD1" & Grupo == "Treated 4") %>% 
  pull(Ratio)

# 2. Correr el test de Grubbs
grubbs.test(control1_ifrd1) #p-value = 0.4999   highest value 24.2888763584798 is an outlier

# 3. El Test de Dixon (Ideal para muestras muy pequeñas)
dixon.test(control1_ifrd1) # p-value = 0.8677

grubbs.test(control2_ifrd1) # p-value = 0.453 17.4159120154054 is an outlier
dixon.test(control2_ifrd1)
 
grubbs.test(treated1_ifrd1) #p-value = 0.05702  8.42826225239923 is an outlier
dixon.test(treated1_ifrd1)

grubbs.test(treated2_ifrd1) #p-value = 0.004262  6.21931499328803 is an outlier
dixon.test(treated2_ifrd1)

grubbs.test(treated3_ifrd1) #p-value = 0.6814  lowest value 20.0893934422139 is an outlier
dixon.test(treated3_ifrd1)

grubbs.test(treated4_ifrd1) #p-value = 0.2361 lowest value 9.92 outlier
dixon.test(treated4_ifrd1)

# 4. El criterio del Rango Intercuartílico (IQR) — El método del Boxplot
# Identificar outliers por grupo de forma automática
# R considera automáticamente que un dato es un outlier si está más allá de 1.5 veces el rango intercuartílico por encima del percentil 75

install.packages("rstatix")
library(rstatix)

df_ifrd1 <- datos_limpios %>% filter(Gene == "IFRD1")

outliers_detectados <- df_ifrd1 %>%
  group_by(Grupo) %>%
  identify_outliers(Ratio) # Requiere la librería 'rstatix'

outliers_detectados

library(tidyverse)

# Graficar boxplot para identificar visualmente los outliers en IFRD1
ggplot(datos_limpios %>% filter(Gene == "IFRD1"), aes(x = Grupo, y = Ratio, fill = Grupo)) +
  geom_boxplot(outlier.color = "red", outlier.shape = 16, outlier.size = 3) +
  geom_jitter(width = 0.1, alpha = 0.5, color = "black") + # Muestra los puntos reales encima
  theme_minimal() +
  labs(title = "Detección Visual de Outliers - IFRD1",
       x = "Grupo Experimental",
       y = "Expression Ratio") +
  theme(legend.position = "none")

# plot ----
library(ggplot2)

# 1. Calcular el resumen estadístico (Media y Error Estándar) para cada Grupo y cada Gen
resumen_grafico <- datos_limpios %>%
  group_by(Gene, Grupo) %>%
  summarise(
    Media = mean(Ratio, na.rm = TRUE),
    SD = sd(Ratio, na.rm = TRUE),
    N = n(),
    SE = SD / sqrt(N),
    .groups = 'drop'
  )

class(resumen_grafico)
write_xlsx(resumen_grafico, "resumen_grafico.xlsx")


# 2. Crear el gráfico de barras con dos paneles (facets)
ggplot(resumen_grafico, aes(x = Grupo, y = Media, fill = Grupo)) +
  # Barras con borde negro
  geom_bar(stat = "identity", color = "black", width = 0.7, position = position_dodge(0.7)) +
  # Barras de error (Media + SE y Media - SE)
  geom_errorbar(aes(ymin = Media - SE, ymax = Media + SE), width = 0.2, position = position_dodge(0.7)) +
  # SEPARAR EN DOS PANELES (Uno por Gen)
  # scales = "free_y" permite que cada gen tenga su propia escala en el eje Y (muy útil porque IFRD1 tiene valores más altos)
  facet_wrap(~ Gene, scales = "free_y") + 
  # Personalización de etiquetas
  labs(
    # title = "Expresión Relativa de Genes por qPCR",
    x = "",
    y = "Ratio"
  ) +
  # Tema limpio estilo publicación científica
  theme_bw() + 
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 14),
    strip.text = element_text(face = "bold", size = 12), # Texto de los títulos de cada panel (MEF2A / IFRD1)
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10), # Rota los nombres de los grupos para que no se encimen
    axis.title = element_text(face = "bold", size = 11),
    legend.position = "none" # Oculta la leyenda porque los nombres ya están en el eje X
  ) +
  # Paleta de colores linda y sobria
  scale_fill_brewer(palette = "Set2")

save.image(file = ".RData", compress = "xz")
savehistory(file = ".Rhistory")

