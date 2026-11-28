# ==============================================================================
# CORRIDA K = 50 PARA MEDIR EL SESGO DE X* (complemento de 3.2.R)
# ------------------------------------------------------------------------------
# 3.2.R usa K = 25 barridos de Gibbs para la imagen auxiliar X* en el paso de
# Metropolis-Hastings de (beta, rho) y advierte: "la media de beta baja al
# subir K (sesgo)". Este script repite el escenario rho_0 = 0.10 con K = 50
# (2 cadenas de 5,000 iteraciones) y guarda un CSV que compara las dos corridas.
#
# Correr desde Code/:
#   Rscript 3.2_k50.R
# Salida: resultados/3.2_k50/ (config completa de 3.2.R con CDE_K=50) y
#         resultados/sensibilidad/k50_comparacion.csv
# ==============================================================================

dir_script <- {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
  if (length(f) == 1L && !is.na(f)) dirname(gsub("~+~", " ", f, fixed = TRUE)) else "."
}

# Overrides de la configuracion de 3.2.R (los lee su bloque de config)
Sys.setenv(
  CDE_K        = "50",
  CDE_CADENAS  = "2",
  CDE_NIVELES  = "0.10",
  CDE_SUFIXO   = "_k50"
)

source(file.path(dir_script, "3.2.R"))   # ejecuta 3.2.R completo con los overrides

# ------------------------------------------------------------------------------
# Comparacion K = 25 (corrida principal) vs K = 50 (esta corrida)
# ------------------------------------------------------------------------------
dir_sens <- file.path(dirname(dir_out), "sensibilidad")   # dir_out apunta a 3.2_k50
dir.create(dir_sens, showWarnings = FALSE, recursive = TRUE)

ruta_base <- file.path(dirname(dir_out), "3.2", "3.2_resultados.rds")
if (!file.exists(ruta_base)) stop("No existe la corrida base (K=25): ", ruta_base)
base <- readRDS(ruta_base)
if (is.null(base$resultados[[1]]$cad_beta))
  stop("La corrida base en ", ruta_base, " es la antigua (cadena unica): ",
       "correr primero Rscript 3.2.R (corrida multicaseno) antes que este script.")

cols <- c("nivel_ruido", "beta_media", "beta_DE", "rho_media",
          "mse", "snr", "precision_MAP", "tasa_acept_beta", "tiempo_s")
base25 <- cbind(K = 25, as.data.frame(base$resumen)[, intersect(cols, names(base$resumen))])
k50    <- cbind(K = 50, as.data.frame(resumen)[,     intersect(cols, names(resumen))])
cmp <- rbind(base25, k50)
cmp <- cmp[order(cmp$nivel_ruido, cmp$K), ]

# Diferencia relativa de la media de beta (el sesgo que queremos documentar)
dbeta <- merge(base25, k50, by = "nivel_ruido", suffixes = c("_K25", "_K50"))
dbeta$delta_beta_pct <- 100 * (dbeta$beta_media_K50 - dbeta$beta_media_K25) / dbeta$beta_media_K25
dbeta$delta_mse_pct  <- 100 * (dbeta$mse_K50 - dbeta$mse_K25) / dbeta$mse_K25

csv <- file.path(dir_sens, "k50_comparacion.csv")
write.csv(cmp, csv, row.names = FALSE)

cat("\n================ K = 25 vs K = 50 (rho_0 = 0.10) ================\n")
print(cmp, row.names = FALSE, digits = 4)
cat(sprintf("\nCambio de la media de beta: %+.2f%%  (K25 = %.4f -> K50 = %.4f)\n",
            dbeta$delta_beta_pct, dbeta$beta_media_K25, dbeta$beta_media_K50))
cat(sprintf("Cambio del MSE:             %+.2f%%\n", dbeta$delta_mse_pct))
cat("\nComparacion guardada en:", csv, "\n")
