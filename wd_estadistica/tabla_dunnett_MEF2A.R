# dunnett_mef2a


# Extraer resumen
res <- summary(dunnett_mef2a)

# Crear data frame
tabla_dunnett <- data.frame(
  Comparison = names(res$test$coefficients),
  Estimate = res$test$coefficients,
  Std_Error = res$test$sigma,
  t_value = res$test$tstat,
  P_Value_Adjusted = res$test$pvalues
)

tabla_dunnett

library(writexl)
write_xlsx(tabla_dunnett, "tabla_dunnett_MEF2A.xlsx")

#Sin embargo, en algunos objetos glht, sigma es único para todo el modelo y no el error estándar de cada contraste. Una forma más robusta es usar:
res <- summary(dunnett_mef2a)

tabla_dunnett_2 <- data.frame(
  Comparison = rownames(res$test$coefficients),
  Estimate = as.numeric(res$test$coefficients),
  t_value = as.numeric(res$test$tstat),
  P_Value_Adjusted = as.numeric(res$test$pvalues)
)

tabla_dunnett_2

#o
tabla_dunnett_3 <- data.frame(
  Comparison = names(summary(dunnett_mef2a)$test$coefficients),
  Estimate = summary(dunnett_mef2a)$test$coefficients,
  t_value = summary(dunnett_mef2a)$test$tstat,
  P_Value_Adjusted = summary(dunnett_mef2a)$test$pvalues
)

tabla_dunnett_3

write_xlsx(tabla_dunnett_3, "tabla_dunnett_MEF2A_2.xlsx")

