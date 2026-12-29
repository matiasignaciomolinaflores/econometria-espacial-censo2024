# =============================================================================
# 02. ANÁLISIS ESPACIAL Y ECONOMÉTRICO
# Concentración y dependencia espacial del empleo en la Región Metropolitana
# Matías Ignacio Molina Flores - Econometría Espacial, 2026
#
# Entrada: 3_Datos/base_comunal.rds (creada por 01_construir_base.R)
# Salida:  tablas y figuras en 4_Resultados
# =============================================================================

# 0. PREPARACIÓN --------------------------------------------------------------

paquetes <- c("sf", "spdep", "spatialreg", "lmtest", "sandwich", "car", "GWmodel")
faltan   <- setdiff(paquetes, rownames(installed.packages()))
if (length(faltan) > 0) install.packages(faltan)
invisible(lapply(paquetes, library, character.only = TRUE))

stopifnot(file.exists("3_Datos/base_comunal.rds"))
dir.create("4_Resultados/tablas",  recursive = TRUE, showWarnings = FALSE)
dir.create("4_Resultados/figuras", recursive = TRUE, showWarnings = FALSE)

semilla <- 123
base    <- readRDS("3_Datos/base_comunal.rds")
datos   <- as.data.frame(st_drop_geometry(base))
rownames(datos) <- as.character(datos$comuna)
n <- nrow(datos)

x_vars <- c("escolaridad_promedio", "porcentaje_pob_activa", "distancia_centro_km")
f      <- reformulate(x_vars, response = "ln_intensidad_empleo")

etiquetas <- c(
  "(intercept)"               = "Constante",
  "escolaridad_promedio"      = "Escolaridad promedio",
  "porcentaje_pob_activa"     = "Población de 15 a 64 años (%)",
  "distancia_centro_km"       = "Distancia al centro (km)",
  "lag.escolaridad_promedio"  = "W x Escolaridad",
  "lag.porcentaje_pob_activa" = "W x Población de 15 a 64 años",
  "lag.distancia_centro_km"   = "W x Distancia",
  "rho"                       = "Rho",
  "lambda"                    = "Lambda")

# Funciones de apoyo
num <- function(x, d = 4) formatC(x, format = "f", digits = d, decimal.mark = ",")

estrellas <- function(p) ifelse(p < 0.01, "***", ifelse(p < 0.05, "**",
                                                        ifelse(p < 0.10, "*", "")))

guardar <- function(tabla, archivo) {
  print(tabla, row.names = FALSE)
  write.csv2(tabla, file.path("4_Resultados/tablas", archivo),
             row.names = FALSE, fileEncoding = "UTF-8")
}


# 1. ESTADÍSTICA DESCRIPTIVA --------------------------------------------------

desc <- datos[, c("intensidad_empleo", "ln_intensidad_empleo", x_vars)]
tabla_1 <- data.frame(
  Variable = c("Intensidad del empleo", "Logaritmo de la intensidad",
               unname(etiquetas[x_vars])),
  N      = n,
  Media  = round(sapply(desc, mean), 2),
  DE     = round(sapply(desc, sd), 2),
  Minimo = round(sapply(desc, min), 2),
  Maximo = round(sapply(desc, max), 2))
guardar(tabla_1, "Tabla_1_descriptiva.csv")


# 2. MATRICES DE PESOS ESPACIALES ---------------------------------------------
# Filas que suman 1. Principal: Queen. Robustez: Rook y Queen hasta 2.º orden.

id       <- as.character(base$comuna)
nb_queen <- poly2nb(base, row.names = id, queen = TRUE)
nb_rook  <- poly2nb(base, row.names = id, queen = FALSE)
nb_q2    <- nblag_cumul(nblag(nb_queen, maxlag = 2))

lw_queen <- nb2listw(nb_queen, style = "W")
lw_rook  <- nb2listw(nb_rook,  style = "W")
lw_q2    <- nb2listw(nb_q2,    style = "W")
W        <- listw2mat(lw_queen)

stopifnot(identical(rownames(W), rownames(datos)),
          all(diag(W) == 0),
          all(abs(rowSums(W) - 1) < 1e-10))
print(summary(nb_queen))
cat("Componentes conexos:", n.comp.nb(nb_queen)$nc, "\n")


# 3. ANÁLISIS EXPLORATORIO ESPACIAL -------------------------------------------

y <- setNames(datos$ln_intensidad_empleo, id)

# 3.1 Moran global: 999 permutaciones, valor p bilateral
moran_global <- function(lw) {
  set.seed(semilla)
  mc  <- moran.mc(y, lw, nsim = 999)
  I   <- as.numeric(mc$statistic)
  sim <- head(mc$res, -1)
  p   <- min(1, 2 * min(sum(sim >= I) + 1, sum(sim <= I) + 1) / (length(sim) + 1))
  data.frame(I = I, p_permutaciones = p,
             p_analitico = moran.test(y, lw, alternative = "two.sided")$p.value)
}
tabla_moran <- cbind(Matriz = c("Queen", "Rook"),
                     rbind(moran_global(lw_queen), moran_global(lw_rook)))
guardar(tabla_moran, "A2_moran_global.csv")

# 3.2 Moran local (LISA): 9.999 permutaciones y ajuste de Holm
lisa <- localmoran_perm(y, lw_queen, nsim = 9999, alternative = "two.sided",
                        iseed = semilla, no_repeat_in_row = TRUE)
z  <- as.numeric(scale(y))
Wz <- lag.listw(lw_queen, z)

cuadrante <- ifelse(z > 0, ifelse(Wz > 0, "Alto-Alto", "Alto-Bajo"),
                    ifelse(Wz > 0, "Bajo-Alto", "Bajo-Bajo"))
base$p_lisa      <- pmin(1, pmax(0.0002, 2 * lisa[, "Pr(folded) Sim"]))
base$p_lisa_holm <- p.adjust(base$p_lisa, "holm")
base$lisa        <- ifelse(base$p_lisa      < 0.05, cuadrante, "No significativo")
base$lisa_holm   <- ifelse(base$p_lisa_holm < 0.05, cuadrante, "No significativo")

# 3.3 Getis-Ord G*, sobre la intensidad en niveles
gstar <- localG_perm(setNames(datos$intensidad_empleo, id),
                     nb2listw(include.self(nb_queen), style = "W"),
                     nsim = 9999, alternative = "two.sided", iseed = semilla,
                     fix_i_in_Gstar_permutations = TRUE, no_repeat_in_row = TRUE)
g    <- attr(gstar, "internals")
tipo <- ifelse(g[, "StdDev.Gi"] > 0, "Concentración alta", "Concentración baja")
base$p_gstar      <- pmin(1, 2 * g[, "Pr(folded) Sim"])
base$p_gstar_holm <- p.adjust(base$p_gstar, "holm")
base$gstar        <- ifelse(base$p_gstar      < 0.05, tipo, "No significativo")
base$gstar_holm   <- ifelse(base$p_gstar_holm < 0.05, tipo, "No significativo")

locales <- st_drop_geometry(base)[, c("nombre_comuna", "lisa", "p_lisa",
                                      "lisa_holm", "p_lisa_holm", "gstar", "p_gstar", "gstar_holm", "p_gstar_holm")]
guardar(locales[order(locales$p_lisa), ], "A3_lisa_getis_ord.csv")


# 4. MODELO MCO Y DIAGNÓSTICO -------------------------------------------------

# 4.1 Seis especificaciones: ajuste y multicolinealidad
especificaciones <- list(
  "M1 Completo"      = c(x_vars, "porcentaje_urbano", "ln_densidad_poblacional"),
  "M2 Sin distancia" = c(x_vars[1:2], "porcentaje_urbano", "ln_densidad_poblacional"),
  "M3 Sin densidad"  = c(x_vars, "porcentaje_urbano"),
  "M4 Densidad"      = c(x_vars[1:2], "ln_densidad_poblacional"),
  "M5 Distancia"     = x_vars,
  "M6 Urbanización"  = c(x_vars[1:2], "porcentaje_urbano"))

tabla_esp <- do.call(rbind, lapply(names(especificaciones), function(e) {
  m <- lm(reformulate(especificaciones[[e]], "ln_intensidad_empleo"), data = datos)
  data.frame(Modelo = e, R2_ajustado = summary(m)$adj.r.squared,
             AIC = AIC(m), BIC = BIC(m), VIF_maximo = max(car::vif(m)))
}))
guardar(tabla_esp, "A4_especificaciones_mco.csv")

# 4.2 Modelo base (M5), con errores estándar robustos HC3
mco     <- lm(f, data = datos)
mco_hc3 <- coeftest(mco, vcov. = vcovHC(mco, type = "HC3"))
print(mco_hc3)
print(car::vif(mco))
print(bptest(mco))

# 4.3 Dependencia espacial en los residuos: Moran y pruebas LM
moran_res <- lm.morantest(mco, lw_queen, alternative = "two.sided")
print(moran_res)

pruebas_lm <- function(lw, matriz) {
  t <- lm.RStests(mco, lw, test = "all")
  data.frame(Matriz = matriz, Prueba = names(t),
             Estadistico = sapply(t, function(x) as.numeric(x$statistic)),
             p = sapply(t, function(x) as.numeric(x$p.value)))
}
tabla_lm <- rbind(pruebas_lm(lw_queen, "Queen"), pruebas_lm(lw_rook, "Rook"))
guardar(tabla_lm, "A5_pruebas_lm.csv")


# 5. MODELOS ESPACIALES POR MÁXIMA VEROSIMILITUD ------------------------------

sar <- lagsarlm(f,   data = datos, listw = lw_queen)
sem <- errorsarlm(f, data = datos, listw = lw_queen)
sdm <- lagsarlm(f,   data = datos, listw = lw_queen, Durbin = TRUE)
modelos <- list(MCO = mco, SAR = sar, SEM = sem, SDM = sdm)

# Coeficiente, error estándar, estadístico y valor p de cualquier modelo
coeficientes <- function(m) {
  tab <- if (inherits(m, "lm")) mco_hc3[, 1:4] else coef(summary(m))
  if (inherits(m, "Sarlm")) for (par in c("rho", "lambda")) {
    est <- m[[par]]
    ee  <- m[[paste0(par, ".se")]]
    if (length(est) == 1 && length(ee) == 1) {
      tab <- rbind(tab, c(est, ee, est / ee, 2 * pnorm(-abs(est / ee))))
      rownames(tab)[nrow(tab)] <- par
    }
  }
  rownames(tab) <- tolower(rownames(tab))
  tab
}

celda <- function(tab, v) {
  if (!v %in% rownames(tab)) return("-")
  paste0(num(tab[v, 1]), estrellas(tab[v, 4]), " (", num(tab[v, 2]), ")")
}

# 5.1 Tabla 2. Comparación de modelos
ll_nulo <- as.numeric(logLik(lm(ln_intensidad_empleo ~ 1, data = datos)))
ajuste  <- function(m) {
  ll <- as.numeric(logLik(m))
  cs <- 1 - exp(2 / n * (ll_nulo - ll))                  # Cox-Snell
  nk <- cs / (1 - exp(2 / n * ll_nulo))                  # Nagelkerke
  c(n, num(c(ll, AIC(m), BIC(m), cs, nk), 3))
}

tabla_2 <- data.frame(Variable = c(unname(etiquetas), "Observaciones",
                                   "Log-verosimilitud", "AIC", "BIC", "Pseudo-R2 Cox-Snell", "Pseudo-R2 Nagelkerke"))
for (m in names(modelos)) {
  tab <- coeficientes(modelos[[m]])
  tabla_2[[m]] <- c(vapply(names(etiquetas), function(v) celda(tab, v), character(1)),
                    ajuste(modelos[[m]]))
}
guardar(tabla_2, "Tabla_2_modelos.csv")

# 5.2 Razón de verosimilitud entre modelos anidados
prueba_lr <- function(grande, chico) {
  a <- logLik(modelos[[grande]])
  b <- logLik(modelos[[chico]])
  LR <- 2 * (as.numeric(a) - as.numeric(b))
  q  <- attr(a, "df") - attr(b, "df")
  data.frame(Contraste = paste(chico, "->", grande), LR = LR, q = q,
             p = pchisq(LR, q, lower.tail = FALSE))
}
tabla_lr <- rbind(prueba_lr("SAR", "MCO"), prueba_lr("SEM", "MCO"),
                  prueba_lr("SDM", "SAR"), prueba_lr("SDM", "SEM"))
guardar(tabla_lr, "A6_razon_verosimilitud.csv")


# 6. IMPACTOS DIRECTOS, INDIRECTOS Y TOTALES ----------------------------------

# 6.1 Tabla 3. Impactos del SAR, con intervalos de simulación del 95 %
impactos <- impacts(sar, listw = lw_queen)
set.seed(semilla)
impactos_sim <- impacts(sar, listw = lw_queen, R = 9999)
print(summary(impactos_sim, zstats = TRUE, short = TRUE))

tipos   <- c(Directo = "direct", Indirecto = "indirect", Total = "total")
tabla_3 <- data.frame(Variable = unname(etiquetas[x_vars]))
for (t in names(tipos)) {
  s <- as.matrix(impactos_sim$sres[[tipos[[t]]]])
  colnames(s) <- sub("\\s+dy/dx$", "", trimws(colnames(s)))
  ic <- apply(s[, x_vars], 2, quantile, probs = c(0.025, 0.975))
  tabla_3[[t]] <- paste0(num(as.numeric(impactos[[tipos[[t]]]])),
                         " [", num(ic[1, ]), "; ", num(ic[2, ]), "]")
}
guardar(tabla_3, "Tabla_3_impactos.csv")

# 6.2 Impactos de la escolaridad por comuna: S = (I - rho W)^-1 * beta
S <- solve(diag(n) - sar$rho * W) * as.numeric(coef(sar)["escolaridad_promedio"])
base$impacto_directo <- diag(S)
base$impacto_emitido <- colSums(S) - diag(S)
locales_imp <- st_drop_geometry(base)[, c("nombre_comuna", "impacto_directo",
                                          "impacto_emitido")]
guardar(locales_imp[order(-locales_imp$impacto_emitido), ], "A7_impactos_locales.csv")


# 7. ROBUSTEZ -----------------------------------------------------------------

# 7.1 Tabla 4. Otras matrices W y estimación por S2SLS
s2sls <- function(lw, W2X) {
  stsls(f, data = datos, listw = lw, robust = TRUE, HC = "HC1",
        legacy = FALSE, W2X = W2X)
}
robustez <- list(
  "SAR Queen"              = sar,
  "SAR Rook"               = lagsarlm(f, data = datos, listw = lw_rook),
  "SAR Queen 2.º orden"    = lagsarlm(f, data = datos, listw = lw_q2),
  "S2SLS Queen (WX, W2X)"  = s2sls(lw_queen, TRUE),
  "S2SLS Rook (WX, W2X)"   = s2sls(lw_rook,  TRUE),
  "S2SLS Queen (solo WX)"  = s2sls(lw_queen, FALSE),
  "S2SLS Rook (solo WX)"   = s2sls(lw_rook,  FALSE))

tabla_4 <- do.call(rbind, lapply(names(robustez), function(nombre) {
  m      <- robustez[[nombre]]
  tab    <- coeficientes(m)
  es_sar <- inherits(m, "Sarlm")
  # Autocorrelación residual: LM en SAR, Anselin-Kelejian en S2SLS
  est_res <- as.numeric(if (es_sar) m$LMtest else m$AK)
  LR      <- if (es_sar) 2 * (as.numeric(logLik(m)) - as.numeric(logLik(mco))) else NA
  data.frame(Modelo       = nombre,
             Escolaridad  = celda(tab, x_vars[1]),
             Poblacion    = celda(tab, x_vars[2]),
             Distancia    = celda(tab, x_vars[3]),
             Rho          = celda(tab, "rho"),
             p_Wald_rho   = num(tab["rho", 4]),
             p_LR_rho     = if (es_sar) num(pchisq(LR, 1, lower.tail = FALSE)) else "-",
             p_residual   = num(pchisq(est_res, 1, lower.tail = FALSE)))
}))
guardar(tabla_4, "Tabla_4_robustez.csv")

# 7.2 Instrumentos: primera etapa, J de Hansen y Anderson-Rubin
diagnostico_iv <- function(lw, matriz, segundo_orden) {
  Wm <- listw2mat(lw)
  X  <- as.matrix(datos[, x_vars])
  yv <- datos$ln_intensidad_empleo
  Z  <- Wm %*% X
  colnames(Z) <- paste0("W_", x_vars)
  if (segundo_orden) {
    Z2 <- Wm %*% Z
    colnames(Z2) <- paste0("W2_", x_vars)
    Z  <- cbind(Z, Z2)
  }
  d <- data.frame(yv = yv, Wy = as.numeric(Wm %*% yv), X, Z)
  
  # F robusto (HC1) de que los instrumentos excluidos son conjuntamente cero
  f_robusto <- function(dependiente) {
    m <- lm(reformulate(c(x_vars, colnames(Z)), dependiente), data = d)
    h <- car::linearHypothesis(m, paste(colnames(Z), "= 0"),
                               vcov. = vcovHC(m, type = "HC1"), test = "F")
    c(h$F[2], h$`Pr(>F)`[2])
  }
  primera <- f_robusto("Wy")          # relevancia de los instrumentos
  ar      <- f_robusto("yv")          # Anderson-Rubin, H0: rho = 0
  
  # J de Hansen, GMM en dos etapas
  D  <- cbind(d$Wy, 1, X)
  Q  <- sqrt(n) * qr.Q(qr(cbind(1, X, Z)))
  A  <- crossprod(Q, D) / n
  b  <- crossprod(Q, yv) / n
  u  <- as.numeric(yv - D %*% qr.solve(A, b))
  P  <- solve(crossprod(Q * u) / n)
  bg <- solve(crossprod(A, P %*% A), crossprod(A, P %*% b))
  g  <- crossprod(Q, yv - D %*% bg) / n
  J  <- as.numeric(n * crossprod(g, P %*% g))
  
  data.frame(Matriz = matriz,
             Instrumentos = if (segundo_orden) "WX + W2X" else "WX",
             F_primera_etapa = primera[1], p_primera_etapa = primera[2],
             J_Hansen = J,
             p_Hansen = pchisq(J, ncol(Q) - ncol(D), lower.tail = FALSE),
             F_Anderson_Rubin = ar[1], p_Anderson_Rubin = ar[2])
}
tabla_iv <- rbind(diagnostico_iv(lw_queen, "Queen", TRUE),
                  diagnostico_iv(lw_rook,  "Rook",  TRUE),
                  diagnostico_iv(lw_queen, "Queen", FALSE),
                  diagnostico_iv(lw_rook,  "Rook",  FALSE))
guardar(tabla_iv, "A8_instrumentos.csv")

# 7.3 ¿Se mantiene rho al agregar urbanización y densidad?
f_completa <- reformulate(especificaciones[["M1 Completo"]], "ln_intensidad_empleo")
print(summary(lagsarlm(f_completa, data = datos, listw = lw_queen)))


# 8. HETEROGENEIDAD ESPACIAL: GWR ---------------------------------------------

base_gwr <- st_transform(base, 32719)
st_geometry(base_gwr) <- st_centroid(st_geometry(base_gwr))
base_sp  <- as(base_gwr, "Spatial")

bw  <- bw.gwr(f, data = base_sp, approach = "AICc",
              kernel = "bisquare", adaptive = TRUE)
gwr <- gwr.basic(f, data = base_sp, bw = bw, kernel = "bisquare", adaptive = TRUE)
base$beta_distancia_gwr <- as.data.frame(gwr$SDF)$distancia_centro_km

set.seed(semilla)
mc_gwr <- gwr.montecarlo(f, data = base_sp, nsims = 999, bw = bw,
                         kernel = "bisquare", adaptive = TRUE)
tabla_gwr <- data.frame(Variable = rownames(mc_gwr),
                        p_montecarlo = pmin(as.numeric(mc_gwr) + 1 / 1000, 1))
guardar(tabla_gwr, "A9_gwr_montecarlo.csv")

k        <- attr(logLik(mco), "df")
AICc_mco <- AIC(mco) + 2 * k * (k + 1) / (n - k - 1)
AICc_gwr <- gwr$GW.diagnostic$AICc
cat("Ancho de banda:", bw, " AICc MCO:", round(AICc_mco, 4),
    " AICc GWR:", round(AICc_gwr, 4), "\n")


# 9. FIGURAS ------------------------------------------------------------------

mapa   <- st_geometry(st_transform(base, 32719))
fuente <- "Fuente: elaboración propia, Censo 2024 - INE."

abrir_png <- function(archivo) {
  png(file.path("4_Resultados/figuras", archivo),
      width = 3000, height = 1800, res = 300, bg = "white")
}

dibujar_mapa <- function(p) {
  par(mar = c(1, 1, 3, 1))
  plot(mapa, col = p$colores[p$clases], border = "gray70", lwd = 0.5, main = p$titulo)
  u  <- par("usr")
  dx <- u[2] - u[1]
  dy <- u[4] - u[3]
  xn <- u[1] + 0.90 * dx
  yn <- u[3] + 0.80 * dy
  arrows(xn, yn, xn, yn + 0.10 * dy, length = 0.10, lwd = 1.5)
  text(xn, yn + 0.13 * dy, "N", font = 2)
  xe <- u[1] + 0.06 * dx
  ye <- u[3] + 0.06 * dy
  segments(xe, ye, xe + 20000, ye, lwd = 2)
  text(xe + 10000, ye + 0.04 * dy, "20 km", cex = 0.8)
}

dibujar_leyenda <- function(p) {
  par(mar = c(0, 0, 0, 0))
  plot.new()
  legend("center", legend = p$etiquetas, fill = p$colores, border = "gray70",
         title = p$leyenda, ncol = 3, bty = "n", cex = 0.85)
}

# Mapas arriba y leyendas abajo; comun = TRUE usa una sola leyenda
guardar_mapas <- function(archivo, titulo, paneles, comun = FALSE) {
  abrir_png(archivo)
  on.exit(dev.off())
  np <- length(paneles)
  layout(if (comun) rbind(1:np, np + 1) else rbind(1:np, np + 1:np), heights = c(5, 1.3))
  par(oma = c(2, 0, 2, 0))
  lapply(paneles, dibujar_mapa)
  lapply(if (comun) paneles[1] else paneles, dibujar_leyenda)
  mtext(titulo, side = 3, outer = TRUE, font = 2, cex = 1.1)
  mtext(fuente, side = 1, outer = TRUE, cex = 0.8)
}

panel <- function(clases, colores, etiquetas = names(colores), titulo = "", leyenda = NULL) {
  list(clases = clases, colores = colores, etiquetas = etiquetas,
       titulo = titulo, leyenda = leyenda)
}

panel_intervalos <- function(x, d, colores, titulo, leyenda) {
  cortes <- seq(min(x), max(x), length.out = 6)
  panel(cut(x, cortes, include.lowest = TRUE, labels = FALSE), colores,
        paste(num(cortes[-6], d), num(cortes[-1], d), sep = " - "), titulo, leyenda)
}

# Figura 1. Intensidad del empleo
guardar_mapas("Figura_1_intensidad.png", "Distribución espacial de la intensidad del empleo",
              list(panel(cut(base$intensidad_empleo, c(0, 250, 500, 750, 1000, 1500, Inf),
                             right = FALSE, labels = FALSE),
                         hcl.colors(6, "YlGnBu", rev = TRUE),
                         c("Menos de 250", "250 - 499", "500 - 749", "750 - 999",
                           "1.000 - 1.499", "1.500 o más"),
                         leyenda = "Ocupados por 1.000 habitantes")))

# Figura 2. Diagrama de dispersión de Moran
abrir_png("Figura_2_moran.png")
par(mar = c(6, 5, 3, 1))
plot(z, Wz, pch = 19, col = "steelblue", main = "Diagrama de dispersión de Moran",
     xlab = "Logaritmo de la intensidad (estandarizado)", ylab = "Rezago espacial")
abline(h = 0, v = 0, col = "gray60", lty = 2)
abline(lm(Wz ~ z), col = "firebrick", lwd = 2)
legend("topleft", paste("I de Moran =", num(tabla_moran$I[1])), bty = "n")
mtext(fuente, side = 1, line = 4.5, cex = 0.75)
dev.off()

# Figura 3. Conglomerados LISA
col_lisa <- c("Alto-Alto" = "#D73027", "Bajo-Bajo" = "#4575B4", "Alto-Bajo" = "#FDAE61",
              "Bajo-Alto" = "#91BFDB", "No significativo" = "#D9D9D9")
guardar_mapas("Figura_3_lisa.png", "Conglomerados espaciales LISA", comun = TRUE,
              list(panel(base$lisa,      col_lisa, titulo = "(a) Significancia individual al 5%"),
                   panel(base$lisa_holm, col_lisa, titulo = "(b) Ajuste de Holm al 5%")))

# Figura 4. Getis-Ord G*
col_g <- c("Concentración alta" = "#D73027", "Concentración baja" = "#4575B4",
           "No significativo" = "#D9D9D9")
guardar_mapas("Figura_4_getis_ord.png", "Concentraciones espaciales Getis-Ord G*", comun = TRUE,
              list(panel(base$gstar,      col_g, titulo = "(a) Significancia individual al 5%"),
                   panel(base$gstar_holm, col_g, titulo = "(b) Ajuste de Holm al 5%")))

# Figura 5. Residuos estandarizados de MCO y SAR
panel_residuos <- function(m, titulo) {
  panel(cut(as.numeric(scale(residuals(m))), c(-Inf, -1.5, -0.5, 0.5, 1.5, Inf),
            labels = FALSE),
        c("#2166AC", "#92C5DE", "#F7F7F7", "#F4A582", "#B2182B"),
        c("-1,5 o menos", "-1,5 a -0,5", "-0,5 a 0,5", "0,5 a 1,5", "Más de 1,5"),
        titulo, "Residuos estandarizados")
}
guardar_mapas("Figura_5_residuos.png", "Distribución espacial de los residuos", comun = TRUE,
              list(panel_residuos(mco, "(a) Modelo MCO"), panel_residuos(sar, "(b) Modelo SAR-Queen")))

# Figura 6. Impactos de la escolaridad
col_imp <- hcl.colors(5, "YlOrRd", rev = TRUE)
guardar_mapas("Figura_6_impactos.png", "Impactos espaciales de la escolaridad promedio",
              list(panel_intervalos(base$impacto_directo, 4, col_imp,
                                    "(a) Impacto directo local", "Impacto estimado"),
                   panel_intervalos(base$impacto_emitido, 3, col_imp,
                                    "(b) Impacto indirecto emitido", "Impacto estimado")))

# Figura 7. Coeficientes locales del GWR
guardar_mapas("Figura_7_gwr.png", "Coeficientes locales de la distancia al centro (GWR)",
              list(panel_intervalos(base$beta_distancia_gwr, 4,
                                    c("#FFFFB2", "#FED976", "#FD8D3C", "#E31A1C", "#800026"),
                                    "", "Coeficiente local")))


# 10. VERIFICACIÓN CONTRA LAS CIFRAS DEL INFORME ------------------------------

control <- data.frame(
  Resultado = c("Media de la intensidad", "Moran Queen", "Moran Rook",
                "p LISA Holm, Providencia", "p G* Holm, Providencia", "Moran residuos MCO",
                "Escolaridad SAR", "Rho SAR", "AIC SAR", "BIC SAR", "Impacto directo escolaridad",
                "Impacto indirecto escolaridad", "p residual SAR", "F primera etapa Queen",
                "F primera etapa Rook", "Ancho de banda GWR", "AICc GWR"),
  Informe = c(420.08, 0.3689, 0.3662, 0.0208, 0.0104, 0.1326, 0.1593, 0.3933, 33.350,
              45.058, 0.1648, 0.0978, 0.9676, 10.4570, 9.2403, 51, 37.7663),
  Obtenido = c(mean(datos$intensidad_empleo), tabla_moran$I,
               base$p_lisa_holm[base$comuna == 13123], base$p_gstar_holm[base$comuna == 13123],
               as.numeric(moran_res$estimate[1]), as.numeric(coef(sar)["escolaridad_promedio"]),
               as.numeric(sar$rho), AIC(sar), BIC(sar), as.numeric(impactos$direct)[1],
               as.numeric(impactos$indirect)[1],
               pchisq(as.numeric(sar$LMtest), 1, lower.tail = FALSE),
               tabla_iv$F_primera_etapa[1:2], bw, AICc_gwr),
  Decimales = c(2, 4, 4, 4, 4, 4, 4, 4, 3, 3, 4, 4, 4, 4, 4, 0, 4))
control$Coincide <- abs(control$Obtenido - control$Informe) <= 0.51 * 10^(-control$Decimales)
guardar(control, "A10_verificacion.csv")

writeLines(capture.output(sessionInfo()), "4_Resultados/sesion_R.txt")