# ==============================================================================
# SENSIBILIDAD DE LAS PREVIAS EN EL MODELO DE ISING (complemento de 3.2.R)
# ------------------------------------------------------------------------------
# 3.2.R usa beta ~ Gamma(2, 4) y rho ~ Beta(1, 1) truncada en (0, 1/2).
# Aqui se repite el escenario rho_0 = 0.10 con 5 variantes de previa
# (1 cadena de 4,000 iteraciones cada una, MISMA semilla -> mismo ruido ENTRE
# variantes; la corrida principal usa semilla 2027 para rho_0 = 0.10 y su ruido
# difiere levemente, 1,674 vs 1,689 pixeles invertidos) y se
# guardan CSV, figura de densidades posteriores y RDS con las cadenas.
#
# Variantes:
#   base        Gamma(2, 4)    Beta(1, 1)   media beta = 0.50
#   debil       Gamma(1, 2)    Beta(1, 1)   media beta = 0.50, varianza x4
#   informativa Gamma(4, 8)    Beta(2, 4)   media beta = 0.50, varianza /4
#   jeffreys    Gamma(0.5, 1)  Beta(0.5, 0.5) imprimitiva
#   unit_info   Gamma(1.5, 3)  Beta(1.5, 1.5)
#
# Correr desde Code/ (despues de la corrida principal, para no competir por CPU):
#   Rscript sensibilidad_ising.R
# Salida: resultados/sensibilidad/{sensibilidad_ising.csv,
#         sensibilidad_ising_previas.png, sensibilidad_ising.rds}
# ==============================================================================
suppressPackageStartupMessages({
  library(png)
})

dir_script <- {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
  if (length(f) == 1L && !is.na(f)) dirname(gsub("~+~", " ", f, fixed = TRUE)) else "."
}

# Carga config + funciones de 3.2.R sin ejecutar la seccion 8
Sys.setenv(CDE_SOLO_FUNCIONES = "TRUE")
source(file.path(dir_script, "3.2.R"))
Sys.unsetenv("CDE_SOLO_FUNCIONES")

dibujar <- function(...) invisible(NULL)   # sin figuras auxiliares por corrida

# Datos (mismo codigo de la seccion 8 de 3.2.R)
A   <- construir_adyacencia(M, N)
tab <- preparar_tablero(A, M, N)
stopifnot(class(A) == "dgCMatrix")
img_h <- readPNG(file.path(dir_img, "horse_binaria.png"))
if (length(dim(img_h)) == 3) img_h <- img_h[, , 1]
x0 <- ifelse(as.vector(img_h) < 0.5, 1, -1)

dir_sens <- file.path(dirname(dir_out), "sensibilidad")   # dir_out = resultados/3.2
dir.create(dir_sens, showWarnings = FALSE, recursive = TRUE)

variantes <- data.frame(
  prior  = c("base", "debil", "informativa", "jeffreys", "unit_info"),
  a_beta = c(2,      1,       4,            0.5,        1.5),
  b_beta = c(4,      2,       8,            1,          3),
  a_rho  = c(1,      1,       2,            0.5,        1.5),
  b_rho  = c(1,      1,       4,            0.5,        1.5),
  stringsAsFactors = FALSE
)
rho0 <- 0.10
semilla <- 2026   # misma para las 5 variantes -> contaminacion identica entre ellas

csv <- file.path(dir_sens, "sensibilidad_ising.csv")
rds <- file.path(dir_sens, "sensibilidad_ising.rds")

# Reanudacion: si un intento previo murio a mitad de corrida, se conservan las
# variantes ya completadas (CSV/RDS incrementales) y solo se re-ejecutan las
# que faltan.
filas <- list(); cadenas <- list()
if (file.exists(csv) && file.exists(rds)) {
  prev <- read.csv(csv, stringsAsFactors = FALSE)
  old  <- readRDS(rds)
  if (nrow(prev) > 0) {
    filas <- lapply(seq_len(nrow(prev)), function(k) prev[k, , drop = FALSE])
    cat(sprintf("Reanudacion: %d variante(s) ya completada(s): %s\n",
                nrow(prev), paste(prev$prior, collapse = ", ")))
  }
  for (nm in names(old$cadenas)) cadenas[[nm]] <- old$cadenas[[nm]]
}

for (i in seq_len(nrow(variantes))) {
  v <- variantes[i, ]
  if (v$prior %in% names(cadenas)) {
    cat(sprintf("\n===== variante %d/%d: %s (ya completada, se omite) =====\n",
                i, nrow(variantes), v$prior))
    next
  }
  cat(sprintf("\n===== variante %d/%d: %s (Gamma(%.1f, %.1f), Beta(%.1f, %.1f)) =====\n",
              i, nrow(variantes), v$prior, v$a_beta, v$b_beta, v$a_rho, v$b_rho))
  cfg <- config
  cfg$a_beta <- v$a_beta; cfg$b_beta <- v$b_beta
  cfg$a_rho  <- v$a_rho;  cfg$b_rho  <- v$b_rho
  cfg$n_cadenas <- 1                      # cadenas independientes por variante
  cfg$B    <- 4000; cfg$burn <- 1000      # igual que la corrida base documentada

  r <- correr_escenario(x0, rho0, A, tab, cfg, semilla)

  filas[[length(filas) + 1]] <- data.frame(
    prior = v$prior, a_beta = v$a_beta, b_beta = v$b_beta,
    a_rho = v$a_rho, b_rho = v$b_rho,
    beta_media = r$tab["beta", "Media"], beta_DE = r$tab["beta", "DE"],
    beta_ICinf = r$tab["beta", "IC95_inf"], beta_ICsup = r$tab["beta", "IC95_sup"],
    rho_media = r$tab["rho", "Media"], rho_ICinf = r$tab["rho", "IC95_inf"],
    rho_ICsup = r$tab["rho", "IC95_sup"],
    tasa_acept_beta = 100 * r$tasa, mse = r$metricas$mse,
    precision_MAP = r$metricas$precision_MAP, tiempo_s = r$metricas$tiempo_s,
    stringsAsFactors = FALSE)
  cadenas[[v$prior]] <- list(beta = r$beta, rho = r$rho, pi = r$pi, y = r$y)

  tabla <- do.call(rbind, filas)
  write.csv(tabla, csv, row.names = FALSE)
  saveRDS(list(tabla = tabla, cadenas = cadenas, variantes = variantes, rho0 = rho0),
          rds)
}

tabla <- do.call(rbind, filas)
write.csv(tabla, csv, row.names = FALSE)

# ------------------------------------------------------------------------------
# Figura: densidades posteriores beta y rho + medias con IC95% por variante
# ------------------------------------------------------------------------------
png(file.path(dir_sens, "sensibilidad_ising_previas.png"),
    width = 1700, height = 700, res = 120)
op <- par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3, 1))
cols <- c("#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e")

db <- lapply(cadenas, function(z) density(z$beta))
plot(NULL, xlim = range(unlist(lapply(db, `[`, "x"))), ylim = range(unlist(lapply(db, `[`, "y"))),
     xlab = expression(beta), ylab = "densidad posterior",
     main = expression("Posterior de " * beta * " por previa"))
for (i in seq_along(db)) lines(db[[i]], col = cols[i], lwd = 2)
legend("topright", names(db), col = cols, lwd = 2, bty = "n", cex = 0.9)

dr <- lapply(cadenas, function(z) density(z$rho))
plot(NULL, xlim = range(unlist(lapply(dr, `[`, "x"))), ylim = range(unlist(lapply(dr, `[`, "y"))),
     xlab = expression(rho), ylab = "densidad posterior",
     main = expression("Posterior de " * rho * " por previa"))
for (i in seq_along(dr)) lines(dr[[i]], col = cols[i], lwd = 2)
legend("topright", names(dr), col = cols, lwd = 2, bty = "n", cex = 0.9)

xb <- seq_len(nrow(tabla))
plot(xb, tabla$beta_media, ylim = range(tabla$beta_ICinf, tabla$beta_ICsup),
     xaxt = "n", pch = 19, col = cols,
     xlab = "", ylab = expression(beta), main = expression(beta * " media y IC95%"))
arrows(xb, tabla$beta_ICinf, xb, tabla$beta_ICsup, angle = 90, code = 3, length = 0.06, col = cols)
axis(1, at = xb, labels = tabla$prior, las = 2, cex.axis = 0.9)
abline(h = config$a_beta / config$b_beta, lty = 2, col = "grey40")
par(op); dev.off()

# ------------------------------------------------------------------------------
# Guardar tabla + cadenas (para reproducir la figura desde el qmd)
# ------------------------------------------------------------------------------
saveRDS(list(tabla = tabla, cadenas = cadenas, variantes = variantes, rho0 = rho0),
        file.path(dir_sens, "sensibilidad_ising.rds"))

cat("\n================ SENSIBILIDAD DE PREVIAS (Ising, rho_0 = 0.10) ================\n")
print(tabla[, c("prior", "beta_media", "beta_ICinf", "beta_ICsup", "rho_media",
                "mse", "precision_MAP")], row.names = FALSE, digits = 4)
cat("\nCSV:", csv, "\nRDS y figura en la misma carpeta\n")
