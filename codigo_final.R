# Investigación de Econometría Espacial | Censo 2024
# Concentración y dependencia espacial del empleo en la Región Metropolitana.
# Código final de reproducción, diciembre de 2026.
# Ejecutar desde la carpeta del proyecto, en una sesión nueva de R.
# Los resultados se guardan en Resultados_Reproducidos; no se modifica el respaldo original.
# R utilizado en la investigación: 4.5.2. Las versiones efectivas se registran al final.

# 0. Configuración del proyecto ----
paquetes <- c("arrow", "dplyr", "sf", "spdep", "spatialreg", "car",
              "lmtest", "sandwich", "tibble", "sp", "GWmodel")
faltantes <- paquetes[!vapply(paquetes, requireNamespace, logical(1), quietly = TRUE)]
if (length(faltantes)) {
  stop("Instale los paquetes faltantes: ", paste(faltantes, collapse = ", "),
       ". Use install.packages() antes de ejecutar el script.", call. = FALSE)
}
suppressPackageStartupMessages({
  library(arrow)
  library(sf)
  library(spdep)
  library(spatialreg)
  library(car)
  library(lmtest)
  library(sandwich)
  library(GWmodel)
  library(dplyr)
})
# Prioridad: ruta indicada mediante variable de entorno, luego Datos/,
# finalmente la ubicación original del investigador en el Escritorio.
resolver_ruta <- function(variable, candidatos) {
  manual <- Sys.getenv(variable, unset = "")
  if (nzchar(manual)) candidatos <- manual
  candidatos <- path.expand(candidatos)
  disponibles <- candidatos[file.exists(candidatos)]
  if (!length(disponibles)) stop("No se encontró el insumo ", variable,
    ". Rutas revisadas: ", paste(candidatos, collapse = "; "), call. = FALSE)
  normalizePath(disponibles[1], mustWork = TRUE)
}
ruta <- resolver_ruta("CENSO_PERSONAS", c(
  "Datos/personas_censo2024.parquet",
  "Datos/viv_hog_per_censo2024/personas_censo2024.parquet",
  "~/Desktop/viv_hog_per_censo2024/personas_censo2024.parquet"))
ruta_cartografia <- resolver_ruta("CENSO_CARTOGRAFIA", c(
  "Datos/Cartografia_censo2024_R13.gpkg",
  "Datos/Cartografia_censo2024_R13/Cartografia_censo2024_R13.gpkg",
  "~/Desktop/Cartografia_censo2024_R13/Cartografia_censo2024_R13.gpkg"))
for (carpeta in c("Tablas", "Mapas", "Graficos", "Modelos")) {
  dir.create(file.path("Resultados_Reproducidos", carpeta), recursive = TRUE,
             showWarnings = FALSE)
}
# Registrar las versiones sin instalar ni actualizar paquetes automáticamente.
writeLines(capture.output(sessionInfo()), "Resultados_Reproducidos/Informacion_Sesion_R.txt")
write.csv(data.frame(Paquete = paquetes, Version = vapply(paquetes,
  function(p) as.character(packageVersion(p)), character(1))),
  "Resultados_Reproducidos/Versiones_Paquetes.csv", row.names = FALSE)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

# 1. Microdatos y construcción de la base comunal ----

personas <- arrow::open_dataset(ruta)

base_empleo <- personas %>%
  dplyr::select(
    region,
    provincia,
    comuna,
    area,
    sexo,
    edad,
    edad_quinquenal,
    escolaridad,
    cine11,
    sit_fuerza_trabajo,
    p40_cise_rec,
    cod_ciuo,
    cod_caenes,
    p44_lug_trab,
    p44_lug_trab_esp,
    p45_medio_transporte,
    comuna_bajo_umbral
  )

poblacion_comunal <- base_empleo %>%
  dplyr::filter(region == 13) %>%
  count(comuna, name = "poblacion") %>%
  collect() %>%
  mutate(
    porcentaje = round(poblacion / sum(poblacion) * 100, 2)
  ) %>%
  arrange(desc(poblacion))

# Seleccionar población ocupada
base_ocupados <- base_empleo %>%
  dplyr::filter(sit_fuerza_trabajo == 1)

# Obtener códigos comunales válidos desde la base censal
codigos_comunas <- base_empleo %>%
  distinct(comuna) %>%
  collect() %>%
  pull(comuna)

length(codigos_comunas)

# Agrupar trabajadores según origen y destino laboral

destinos_laborales <- base_ocupados %>%
  count(
    region,
    comuna,
    p44_lug_trab,
    p44_lug_trab_esp,
    name = "ocupados"
  ) %>%
  collect()
# Clasificación de los destinos laborales

destinos_laborales <- destinos_laborales %>%
  mutate(
    calidad_destino = case_when(
      p44_lug_trab == 4 ~ "Otro país",

      p44_lug_trab == 5 ~ "Varias comunas o países",

      p44_lug_trab == -99 ~ "No responde",

      p44_lug_trab_esp == -99 |
        is.na(p44_lug_trab_esp) ~ "Destino faltante",

      p44_lug_trab %in% c(1, 2) &
        p44_lug_trab_esp %in% codigos_comunas &
        p44_lug_trab_esp != comuna ~ "Inconsistencia",

      p44_lug_trab == 3 &
        p44_lug_trab_esp == comuna ~ "Inconsistencia",

      p44_lug_trab %in% c(1, 2, 3) &
        p44_lug_trab_esp %in% codigos_comunas ~ "Comuna válida",

      p44_lug_trab %in% c(1, 2, 3) &
        p44_lug_trab_esp %in% 1:16 ~ "Solo región",

      TRUE ~ "Otro código"
    )
  )

# CORRECCIÓN DE CÓDIGOS REGIONALES
# Definir códigos regionales de destino laboral

codigos_regionales <- (1:16) * 1000

# Corregir clasificación a nivel nacional

destinos_laborales <- destinos_laborales %>%
  mutate(
    calidad_destino = case_when(
      p44_lug_trab %in% c(1, 2, 3) &
        p44_lug_trab_esp %in% codigos_regionales ~ "Solo región",

      TRUE ~ calidad_destino
    )
  )

calidad_destinos_rm <- destinos_laborales %>%
  dplyr::filter(region == 13) %>%
  group_by(calidad_destino) %>%
  summarise(
    personas = sum(ocupados),
    .groups = "drop"
  ) %>%
  mutate(
    porcentaje = round(
      personas / sum(personas) * 100, 2
    )
  ) %>%
  arrange(desc(personas))

# MATRIZ DE ORIGEN Y DESTINO LABORAL

# Seleccionar destinos comunales válidos

flujos_laborales <- destinos_laborales %>%
  dplyr::filter(calidad_destino == "Comuna válida") %>%
  group_by(
    origen = comuna,
    destino = p44_lug_trab_esp
  ) %>%
  summarise(
    trabajadores = sum(ocupados),
    .groups = "drop"
  )

# Definir todas las comunas como niveles

flujos_laborales <- flujos_laborales %>%
  mutate(
    origen = factor(
      origen, levels = sort(codigos_comunas)
    ),
    destino = factor(
      destino, levels = sort(codigos_comunas)
    )
  )

# Construir matriz nacional

matriz_od_nacional <- xtabs(
  trabajadores ~ origen + destino,
  data = flujos_laborales
)

# Verificar dimensiones

dim(matriz_od_nacional)

# Total de trabajadores con destino comunal válido

sum(matriz_od_nacional)

# Visualizar las primeras filas y columnas

matriz_od_nacional[1:5, 1:5]

# Identificar códigos comunales de la RM

codigos_rm <- as.character(
  sort(poblacion_comunal$comuna)
)

# Extraer matriz de flujos internos de la RM

matriz_od_rm <- matriz_od_nacional[
  codigos_rm,
  codigos_rm
]

# CONSTRUCCIÓN DE LA VARIABLE DEPENDIENTE
# Calcular empleo localizado en las comunas de la RM
# considerando trabajadores provenientes de todo Chile

empleo_localizado <- colSums(
  matriz_od_nacional[, codigos_rm, drop = FALSE]
)

# Transformar resultados en una tabla

empleo_comunal <- tibble::tibble(
  comuna = as.integer(names(empleo_localizado)),
  empleo_localizado = as.numeric(empleo_localizado)
)

# Unir empleo localizado con población comunal

base_comunal <- poblacion_comunal %>%
  dplyr::select(comuna, poblacion) %>%
  left_join(empleo_comunal, by = "comuna") %>%
  mutate(
    intensidad_empleo = empleo_localizado / poblacion * 1000
  ) %>%
  arrange(desc(intensidad_empleo))

stopifnot(nrow(base_comunal) == 52, !anyNA(base_comunal$intensidad_empleo), all(base_comunal$intensidad_empleo > 0))

# TRANSFORMACIÓN LOGARÍTMICA
# Comprobar que todos los valores sean positivos

all(base_comunal$intensidad_empleo > 0)

# Construir variable transformada

base_comunal <- base_comunal %>%
  mutate(
    ln_intensidad_empleo = log(intensidad_empleo)
  )

# CONSTRUCCIÓN DE VARIABLES EXPLICATIVAS

# CAPITAL HUMANO COMUNAL

escolaridad_comunal <- base_empleo %>%
  dplyr::filter(
    region == 13,
    edad_quinquenal >= 25,
    escolaridad %in% 0:24
  ) %>%
  group_by(comuna) %>%
  summarise(
    escolaridad_promedio = mean(escolaridad),
    personas_validas = n()
  ) %>%
  collect() %>%
  arrange(desc(escolaridad_promedio))

print(escolaridad_comunal, n = Inf, width = Inf)

# Incorporar capital humano a la base comunal

base_comunal <- base_comunal %>%
  left_join(
    escolaridad_comunal %>%
      dplyr::select(comuna, escolaridad_promedio),
    by = "comuna"
  )

# GRADO DE URBANIZACIÓN COMUNAL

urbanizacion_comunal <- base_empleo %>%
  dplyr::filter(
    region == 13,
    area %in% c(1, 2)
  ) %>%
  group_by(comuna) %>%
  summarise(
    poblacion_urbana = sum(area == 1),
    poblacion_rural = sum(area == 2),
    poblacion_valida = n()
  ) %>%
  collect() %>%
  mutate(
    porcentaje_urbano =
      poblacion_urbana / poblacion_valida * 100
  ) %>%
  arrange(desc(porcentaje_urbano))

print(urbanizacion_comunal, n = Inf, width = Inf)

# Incorporar urbanización a la base comunal

base_comunal <- base_comunal %>%
  left_join(
    urbanizacion_comunal %>%
      dplyr::select(comuna, porcentaje_urbano),
    by = "comuna"
  )

# ESTRUCTURA DEMOGRÁFICA COMUNAL

demografia_comunal <- base_empleo %>%
  dplyr::filter(
    region == 13,
    edad_quinquenal %in% seq(0, 85, 5)
  ) %>%
  group_by(comuna) %>%
  summarise(
    poblacion_0_14 = sum(edad_quinquenal < 15),

    poblacion_15_64 = sum(
      edad_quinquenal >= 15 &
        edad_quinquenal < 65
    ),

    poblacion_65_mas = sum(edad_quinquenal >= 65),

    poblacion_valida = n()
  ) %>%
  collect() %>%
  mutate(
    porcentaje_pob_activa =
      poblacion_15_64 / poblacion_valida * 100
  ) %>%
  arrange(desc(porcentaje_pob_activa))

print(demografia_comunal, n = Inf, width = Inf)

# Incorporar estructura demográfica

base_comunal <- base_comunal %>%
  left_join(
    demografia_comunal %>%
      dplyr::select(comuna, porcentaje_pob_activa),
    by = "comuna"
  )

# 2. Cartografía y variables territoriales ----

# Importar cartografía comunal

cartografia_rm <- st_read(
  ruta_cartografia,
  layer = "Comunal_CPV24"
)

# VALIDACIÓN Y UNIÓN DE BASES

# Preparar cartografía comunal

cartografia_comunal <- cartografia_rm %>%
  transmute(
    comuna = as.integer(CUT),
    nombre_comuna = COMUNA
  ) %>%
  arrange(comuna)

stopifnot(all(st_is_valid(cartografia_comunal)), !any(st_is_empty(cartografia_comunal)),
          !anyDuplicated(cartografia_comunal$comuna), !anyDuplicated(base_comunal$comuna),
          setequal(cartografia_comunal$comuna, base_comunal$comuna))

base_espacial <- cartografia_comunal %>%
  left_join(
    base_comunal,
    by = "comuna"
  ) %>%
  arrange(comuna)

# DENSIDAD POBLACIONAL COMUNAL

# Reproyectar la base espacial a UTM zona 19 Sur

base_espacial <- st_transform(
  base_espacial,
  crs = 31979
)

# Verificar sistema de coordenadas

st_crs(base_espacial)

# Comprobar validez de las geometrías reproyectadas

table(st_is_valid(base_espacial), useNA = "ifany")

# Confirmar que todas sean válidas y no estén vacías

stopifnot(
  all(st_is_valid(base_espacial)),
  !any(st_is_empty(base_espacial))
)

# Superficie y densidad (misma proyección y unidades del código original).
base_espacial$superficie_km2 <- as.numeric(st_area(st_geometry(base_espacial))) / 1e6
base_espacial$densidad_poblacional <- base_espacial$poblacion / base_espacial$superficie_km2
stopifnot(all(base_espacial$densidad_poblacional > 0))
base_espacial$ln_densidad_poblacional <- log(base_espacial$densidad_poblacional)

# DISTANCIA AL CENTRO HISTÓRICO DE SANTIAGO

# Calcular centroides geométricos comunales

centroides_comunales <- st_centroid(
  st_geometry(base_espacial)
)

# Identificar el centroide de Santiago

centro_santiago <- centroides_comunales[
  base_espacial$comuna == 13101
]

# Calcular distancias euclidianas en kilómetros

base_espacial$distancia_centro_km <- as.numeric(
  st_distance(
    centroides_comunales,
    centro_santiago
  )
) / 1000

stopifnot(nrow(base_espacial) == 52, !anyDuplicated(base_espacial$comuna),
          all(complete.cases(st_drop_geometry(base_espacial))),
          base_espacial$distancia_centro_km[base_espacial$comuna == 13101] == 0)

# 3. Matrices espaciales y análisis exploratorio (ESDA) ----

# MATRIZ DE PESOS ESPACIALES

# Comprobar el orden de las comunas

stopifnot(
  !anyDuplicated(base_espacial$comuna),
  !is.unsorted(base_espacial$comuna)
)

# Construir lista de vecinos: criterio Queen

vecinos_queen <- poly2nb(
  base_espacial,
  row.names = as.character(base_espacial$comuna),
  queen = TRUE
)

# Resumen de la estructura de vecindad

summary(vecinos_queen)

# Número de vecinos por comuna

tabla_vecinos <- tibble::tibble(
  comuna = base_espacial$comuna,
  nombre_comuna = base_espacial$nombre_comuna,
  numero_vecinos = card(vecinos_queen)
) %>%
  arrange(desc(numero_vecinos))

print(tabla_vecinos, n = Inf, width = Inf)

# Comunas sin vecinos

tabla_vecinos %>%
  dplyr::filter(numero_vecinos == 0)

# Número de componentes conexos

n.comp.nb(vecinos_queen)$nc

# Construir pesos espaciales estandarizados por filas

pesos_queen <- nb2listw(
  vecinos_queen,
  style = "W",
  zero.policy = FALSE
)

# Convertir a formato matricial

matriz_W <- listw2mat(pesos_queen)

# Comprobar dimensiones

dim(matriz_W)

# Visualizar primeras filas y columnas

round(matriz_W[1:6, 1:6], 3)

# Verificar diagonal principal

all(diag(matriz_W) == 0)

# Verificar suma de las filas

summary(rowSums(matriz_W))

# Comprobar correspondencia territorial

identical(
  rownames(matriz_W),
  as.character(base_espacial$comuna)
)

# ÍNDICE DE MORAN GLOBAL

# Seleccionar nuestra variable dependiente

y <- base_espacial$ln_intensidad_empleo

# Identificar territorialmente las observaciones

names(y) <- as.character(base_espacial$comuna)

# Contraste de Moran global

moran_global <- moran.test(
  y,
  listw = pesos_queen,
  randomisation = TRUE,
  alternative = "two.sided",
  zero.policy = FALSE,
  spChk = TRUE
)

print(moran_global)

# Estandarizar la variable dependiente

z <- as.numeric(scale(y))

names(z) <- as.character(base_espacial$comuna)

# Calcular rezago espacial

Wz <- lag.listw(
  pesos_queen,
  z,
  zero.policy = FALSE
)

# ÍNDICE DE MORAN LOCAL (LISA)

# Calcular Moran local mediante permutaciones

lisa_resultados <- localmoran_perm(
  y,
  listw = pesos_queen,
  nsim = 9999,
  alternative = "two.sided",
  zero.policy = FALSE,
  spChk = TRUE,
  iseed = 123,
  no_repeat_in_row = TRUE
)

# Visualizar estructura de resultados

colnames(lisa_resultados)

head(lisa_resultados)

dim(lisa_resultados)

# Verificar correspondencia territorial

stopifnot(
  identical(
    rownames(lisa_resultados),
    as.character(base_espacial$comuna)
  )
)

# Incorporar resultados LISA a nuestra base espacial

base_espacial <- base_espacial %>%
  mutate(
    z_empleo = as.numeric(z),

    rezago_espacial = as.numeric(Wz),

    moran_local = lisa_resultados[, "Ii"],

    p_lisa = pmin(
      1,
      pmax(
        0.0002,
        2 * lisa_resultados[, "Pr(folded) Sim"]
      )
    ),

    cuadrante_lisa = case_when(
      z_empleo > 0 & rezago_espacial > 0 ~ "HH",
      z_empleo < 0 & rezago_espacial < 0 ~ "LL",
      z_empleo > 0 & rezago_espacial < 0 ~ "HL",
      z_empleo < 0 & rezago_espacial > 0 ~ "LH",
      TRUE ~ "Sin cuadrante"
    ),

    cluster_lisa = case_when(
      p_lisa >= 0.05 ~ "No significativo",
      TRUE ~ cuadrante_lisa
    )
  )

# Tabla de resultados LISA

tabla_lisa <- base_espacial %>%
  st_drop_geometry() %>%
  dplyr::select(
    comuna,
    nombre_comuna,
    intensidad_empleo,
    moran_local,
    p_lisa,
    cuadrante_lisa,
    cluster_lisa
  ) %>%
  arrange(p_lisa) %>%
  as_tibble()

print(tabla_lisa, n = Inf, width = Inf)

# Número de comunas por conglomerado

table(base_espacial$cluster_lisa)

# Ajustar p-values por contrastes múltiples

base_espacial <- base_espacial %>%
  mutate(
    p_lisa_holm = p.adjust(
      p_lisa,
      method = "holm"
    ),

    cluster_lisa_holm = case_when(
      p_lisa_holm >= 0.05 ~ "No significativo",
      TRUE ~ cuadrante_lisa
    )
  )

# Comparar resultados con y sin ajuste

table(
  Sin_ajuste = base_espacial$cluster_lisa,
  Con_ajuste_Holm = base_espacial$cluster_lisa_holm
)

# ANÁLISIS DE ROBUSTEZ ESPACIAL

# Construir lista de vecinos Rook

vecinos_rook <- poly2nb(
  base_espacial,
  row.names = as.character(base_espacial$comuna),
  queen = FALSE
)

# Resumen de vecinos

summary(vecinos_rook)

# Comunas sin vecinos

sum(card(vecinos_rook) == 0)

# Componentes conexos

n.comp.nb(vecinos_rook)$nc

# Comparar cantidad de vínculos de vecindad

sum(card(vecinos_queen))

sum(card(vecinos_rook))

# Comprobar si ambas estructuras son iguales

all(
  vapply(
    seq_along(vecinos_queen),
    function(i) {
      setequal(vecinos_queen[[i]], vecinos_rook[[i]])
    },
    logical(1)
  )
)

# Construir pesos espaciales Rook

pesos_rook <- nb2listw(
  vecinos_rook,
  style = "W",
  zero.policy = FALSE
)

# Construir matriz

matriz_W_rook <- listw2mat(pesos_rook)

# Validaciones

dim(matriz_W_rook)

summary(rowSums(matriz_W_rook))

identical(
  rownames(matriz_W_rook),
  as.character(base_espacial$comuna)
)

# Contraste de Moran global con matriz Rook

moran_rook <- moran.test(
  y,
  listw = pesos_rook,
  randomisation = TRUE,
  alternative = "two.sided",
  zero.policy = FALSE,
  spChk = TRUE
)

print(moran_rook)

# Comparación Queen y Rook

tabla_robustez <- tibble::tibble(
  criterio = c("Queen", "Rook"),

  vecinos_promedio = c(
    mean(card(vecinos_queen)),
    mean(card(vecinos_rook))
  ),

  moran_I = c(
    moran_global$estimate[1],
    moran_rook$estimate[1]
  ),

  estadistico_z = c(
    moran_global$statistic,
    moran_rook$statistic
  ),

  p_value = c(
    moran_global$p.value,
    moran_rook$p.value
  )
)

print(tabla_robustez, n = Inf, width = Inf)

# MORAN GLOBAL - PERMUTACIONES MONTE CARLO

set.seed(123)

moran_mc_queen <- moran.mc(
  y,
  listw = pesos_queen,
  nsim = 999,
  alternative = "two.sided",
  zero.policy = FALSE,
  spChk = TRUE
)

print(moran_mc_queen)

set.seed(123)

moran_mc_rook <- moran.mc(
  y,
  listw = pesos_rook,
  nsim = 999,
  alternative = "two.sided",
  zero.policy = FALSE,
  spChk = TRUE
)

print(moran_mc_rook)

tabla_moran_permutaciones <- tibble::tibble(

  criterio = c("Queen", "Rook"),

  permutaciones = c(999, 999),

  moran_I = c(
    as.numeric(moran_mc_queen$statistic),
    as.numeric(moran_mc_rook$statistic)
  ),

  p_analitico = c(
    moran_global$p.value,
    moran_rook$p.value
  ),

  p_permutaciones = c(
    moran_mc_queen$p.value,
    moran_mc_rook$p.value
  )

) %>%
  mutate(
    decision = if_else(
      p_permutaciones < 0.05,
      "Rechazar H0",
      "No rechazar H0"
    )
  )

print(
  tabla_moran_permutaciones,
  n = Inf,
  width = Inf
)

# Corrección del p-valor bilateral de Monte Carlo

p_moran_mc <- function(modelo) {

  observado <- as.numeric(modelo$statistic)
  simulados <- head(modelo$res, -1)

  p_superior <- (sum(simulados >= observado) + 1) /
    (length(simulados) + 1)

  p_inferior <- (sum(simulados <= observado) + 1) /
    (length(simulados) + 1)

  min(1, 2 * min(p_superior, p_inferior))
}

tabla_moran_permutaciones$p_permutaciones <- c(
  p_moran_mc(moran_mc_queen),
  p_moran_mc(moran_mc_rook)
)

print(
  tabla_moran_permutaciones,
  n = Inf,
  width = Inf
)

tabla_moran_permutaciones$decision <- ifelse(tabla_moran_permutaciones$p_permutaciones < 0.05, "Rechazar H0", "No rechazar H0")

# GETIS-ORD G*: ANÁLISIS ESPACIAL EXPLORATORIO

# Variable de interés en niveles

y_gstar <- base_espacial$intensidad_empleo

names(y_gstar) <- as.character(base_espacial$comuna)

# Incorporación de la propia comuna

vecinos_gstar <- include.self(vecinos_queen)

# Matriz de pesos espaciales estandarizada

pesos_gstar <- nb2listw(
  vecinos_gstar,
  style = "W",
  zero.policy = FALSE
)

# Verificaciones

stopifnot(
  length(y_gstar) == 52,
  all(is.finite(y_gstar)),
  identical(
    names(y_gstar),
    attr(vecinos_gstar, "region.id")
  )
)

summary(vecinos_gstar)

# Getis-Ord G* mediante permutaciones

gstar_queen <- localG_perm(
  y_gstar,
  listw = pesos_gstar,
  nsim = 9999,
  alternative = "two.sided",
  zero.policy = FALSE,
  spChk = TRUE,
  iseed = 123,
  fix_i_in_Gstar_permutations = TRUE,
  no_repeat_in_row = TRUE
)

# Verificar que corresponde a G*

attr(gstar_queen, "gstari")

# Extraer resultados internos

resultados_gstar <- attr(
  gstar_queen,
  "internals"
)

colnames(resultados_gstar)

head(resultados_gstar)

# Incorporar resultados a la base espacial

base_espacial <- base_espacial %>%
  mutate(
    gstar_z = as.numeric(gstar_queen),

    gstar_z_perm = resultados_gstar[, "StdDev.Gi"],

    p_gstar = pmin(
      1,
      2 * resultados_gstar[, "Pr(folded) Sim"]
    ),

    p_gstar_holm = p.adjust(
      p_gstar,
      method = "holm"
    ),

    cluster_gstar = case_when(
      p_gstar < 0.05 & gstar_z_perm > 0 ~ "Hot spot",
      p_gstar < 0.05 & gstar_z_perm < 0 ~ "Cold spot",
      TRUE ~ "No significativo"
    ),

    cluster_gstar_holm = case_when(
      p_gstar_holm < 0.05 & gstar_z_perm > 0 ~ "Hot spot",
      p_gstar_holm < 0.05 & gstar_z_perm < 0 ~ "Cold spot",
      TRUE ~ "No significativo"
    )
  )

# Tabla de resultados Getis-Ord G*

tabla_gstar <- base_espacial %>%
  st_drop_geometry() %>%
  dplyr::select(
    comuna,
    nombre_comuna,
    intensidad_empleo,
    gstar_z,
    gstar_z_perm,
    p_gstar,
    p_gstar_holm,
    cluster_gstar,
    cluster_gstar_holm
  ) %>%
  arrange(p_gstar) %>%
  as_tibble()

print(
  tabla_gstar,
  n = Inf,
  width = Inf
)

# Resumen de conglomerados

table(base_espacial$cluster_gstar)

table(base_espacial$cluster_gstar_holm)

# Comparación antes y después del ajuste

table(
  Sin_ajuste = base_espacial$cluster_gstar,
  Con_ajuste_Holm = base_espacial$cluster_gstar_holm
)

# 4. Modelos MCO y diagnóstico espacial ----

# MODELIZACIÓN ECONOMÉTRICA
# MODELO DE MÍNIMOS CUADRADOS ORDINARIOS

# Construir base econométrica sin geometrías

base_econometrica <- base_espacial %>%
  st_drop_geometry() %>%
  as.data.frame()

# Identificar las observaciones mediante el código comunal

rownames(base_econometrica) <- as.character(
  base_econometrica$comuna
)

# Verificar correspondencia con la matriz espacial

identical(
  rownames(base_econometrica),
  rownames(matriz_W)
)

# Verificar número de observaciones

nrow(base_econometrica)

# Estimar modelo MCO inicial

modelo_mco <- lm(
  ln_intensidad_empleo ~
    escolaridad_promedio +
    porcentaje_urbano +
    porcentaje_pob_activa +
    ln_densidad_poblacional +
    distancia_centro_km,
  data = base_econometrica,
  na.action = na.fail
)

# Calcular factores de inflación de la varianza

vif_modelo <- car::vif(modelo_mco)

print(vif_modelo)

# Construir tabla de diagnóstico VIF

tabla_vif <- tibble::tibble(
  variable = names(vif_modelo),

  VIF = as.numeric(vif_modelo),

  tolerancia = 1 / VIF,

  diagnostico = case_when(
    VIF >= 10 ~ "Elevada",
    VIF >= 5 ~ "Requiere atención",
    TRUE ~ "Aceptable"
  )
) %>%
  arrange(desc(VIF))

print(tabla_vif, n = Inf, width = Inf)

# ESPECIFICACIONES ECONOMÉTRICAS ALTERNATIVAS

# M1: Modelo completo

modelo_m1 <- modelo_mco

# M2: Excluir distancia al centro

modelo_m2 <- update(
  modelo_m1,
  . ~ . - distancia_centro_km
)

# M3: Excluir densidad poblacional

modelo_m3 <- update(
  modelo_m1,
  . ~ . - ln_densidad_poblacional
)

# M4: Mantener únicamente densidad
# como variable territorial

modelo_m4 <- update(
  modelo_m1,
  . ~ . - distancia_centro_km -
    porcentaje_urbano
)

# M5: Mantener únicamente distancia
# como variable territorial

modelo_m5 <- update(
  modelo_m1,
  . ~ . - ln_densidad_poblacional -
    porcentaje_urbano
)

# M6: Mantener únicamente urbanización
# como variable territorial

modelo_m6 <- update(
  modelo_m1,
  . ~ . - ln_densidad_poblacional -
    distancia_centro_km
)

summary(modelo_m2)

summary(modelo_m3)

summary(modelo_m4)

summary(modelo_m5)

summary(modelo_m6)

# Función para comparar modelos econométricos

comparar_modelo <- function(ajuste, nombre) {

  resumen <- summary(ajuste)

  tibble::tibble(
    modelo = nombre,

    observaciones = nobs(ajuste),

    regresores = length(coef(ajuste)) - 1,

    r2 = resumen$r.squared,

    r2_ajustado = resumen$adj.r.squared,

    AIC = AIC(ajuste),

    BIC = BIC(ajuste),

    error_residual = resumen$sigma,

    VIF_maximo = max(car::vif(ajuste))
  )
}

# Tabla comparativa de especificaciones

tabla_modelos <- bind_rows(
  comparar_modelo(modelo_m1, "M1 - Completo"),
  comparar_modelo(modelo_m2, "M2 - Sin distancia"),
  comparar_modelo(modelo_m3, "M3 - Sin densidad"),
  comparar_modelo(modelo_m4, "M4 - Densidad"),
  comparar_modelo(modelo_m5, "M5 - Distancia"),
  comparar_modelo(modelo_m6, "M6 - Urbanización")
)

print(
  tabla_modelos,
  n = Inf,
  width = Inf
)

# DIAGNÓSTICO DE HETEROCEDASTICIDAD

# Selección preliminar del modelo MCO

modelo_mco_base <- modelo_m5

summary(modelo_mco_base)

car::vif(modelo_mco_base)

# Contraste de Breusch-Pagan
# Versión studentizada de Koenker

test_bp <- bptest(
  modelo_mco_base,
  studentize = TRUE
)

# ERRORES ESTÁNDAR ROBUSTOS HC3

# Matriz de varianzas y covarianzas robusta

vcov_hc3 <- sandwich::vcovHC(
  modelo_mco_base,
  type = "HC3"
)

# Inferencia con errores estándar robustos

modelo_mco_hc3 <- lmtest::coeftest(
  modelo_mco_base,
  vcov. = vcov_hc3
)

# AUTOCORRELACIÓN ESPACIAL DE LOS RESIDUOS MCO

# Extraer residuos del modelo MCO de referencia

residuos_mco <- residuals(modelo_mco_base)

# Verificar número de observaciones

length(residuos_mco)

# Estadística descriptiva de los residuos

summary(residuos_mco)

# Verificar ausencia de valores faltantes

sum(is.na(residuos_mco))

# Verificar correspondencia con la matriz espacial

identical(
  names(residuos_mco),
  rownames(matriz_W)
)

# Contraste de Moran sobre residuos del modelo MCO

moran_residuos_queen <- spdep::lm.morantest(
  modelo_mco_base,
  listw = pesos_queen,
  alternative = "two.sided",
  zero.policy = FALSE,
  spChk = TRUE
)

print(moran_residuos_queen)

# CONTRASTES LM DE DEPENDENCIA ESPACIAL

# Contrastes LM / Rao's Score

test_lm_queen <- spdep::lm.RStests(
  modelo_mco_base,
  listw = pesos_queen,
  test = "all",
  zero.policy = FALSE,
  spChk = TRUE
)

summary(test_lm_queen)

# Tabla de contrastes LM

tabla_lm_queen <- tibble::tibble(
  contraste = names(test_lm_queen),

  estadistico = sapply(
    test_lm_queen,
    function(x) as.numeric(x$statistic)
  ),

  grados_libertad = sapply(
    test_lm_queen,
    function(x) as.numeric(x$parameter)
  ),

  p_value = sapply(
    test_lm_queen,
    function(x) x$p.value
  )
) %>%
  mutate(
    decision = if_else(
      p_value < 0.05,
      "Rechazar H0",
      "No rechazar H0"
    )
  )

print(tabla_lm_queen, n = Inf, width = Inf)

# Contrastes LM con matriz Rook

test_lm_rook <- spdep::lm.RStests(
  modelo_mco_base,
  listw = pesos_rook,
  test = "all",
  zero.policy = FALSE,
  spChk = TRUE
)

summary(test_lm_rook)

# Tabla comparativa Queen y Rook

tabla_lm_robustez <- tibble::tibble(
  contraste = names(test_lm_queen),

  estadistico_queen = sapply(
    test_lm_queen,
    function(x) as.numeric(x$statistic)
  ),

  p_queen = sapply(
    test_lm_queen,
    function(x) x$p.value
  ),

  estadistico_rook = sapply(
    test_lm_rook[names(test_lm_queen)],
    function(x) as.numeric(x$statistic)
  ),

  p_rook = sapply(
    test_lm_rook[names(test_lm_queen)],
    function(x) x$p.value
  )
) %>%
  mutate(
    decision_queen = if_else(
      p_queen < 0.05,
      "Rechazar H0",
      "No rechazar H0"
    ),

    decision_rook = if_else(
      p_rook < 0.05,
      "Rechazar H0",
      "No rechazar H0"
    )
  )

print(
  tabla_lm_robustez,
  n = Inf,
  width = Inf
)

# 5. Modelos espaciales por máxima verosimilitud ----

# Validar correspondencia espacial

stopifnot(
  nrow(base_econometrica) == 52,

  identical(
    rownames(base_econometrica),
    rownames(matriz_W)
  ),

  identical(
    rownames(matriz_W),
    colnames(matriz_W)
  )
)

# Estimación del modelo SAR

modelo_sar_queen <- spatialreg::lagsarlm(
  formula = formula(modelo_mco_base),
  data = base_econometrica,
  listw = pesos_queen,
  method = "eigen",
  zero.policy = FALSE,
  na.action = na.fail
)

# Resultados de la estimación SAR

summary(
  modelo_sar_queen,
  Nagelkerke = TRUE
)

# Estimación del modelo SEM - Queen

modelo_sem_queen <- spatialreg::errorsarlm(
  formula = formula(modelo_mco_base),
  data = base_econometrica,
  listw = pesos_queen,
  method = "eigen",
  zero.policy = FALSE,
  na.action = na.fail
)

# Resultados del modelo SEM

summary(
  modelo_sem_queen,
  Nagelkerke = TRUE
)

# MODELO DURBIN ESPACIAL (SDM)

# Estimación del modelo SDM con matriz Queen

modelo_sdm_queen <- spatialreg::lagsarlm(
  formula = formula(modelo_mco_base),
  data = base_econometrica,
  listw = pesos_queen,
  Durbin = TRUE,
  method = "eigen",
  na.action = na.fail,
  zero.policy = FALSE
)

# Resultados del modelo

summary(
  modelo_sdm_queen,
  Nagelkerke = TRUE
)

# CONTRASTE LR: SAR VS SDM

test_lr_sar_sdm <- spatialreg::LR.Sarlm(
  modelo_sdm_queen,
  modelo_sar_queen
)

print(test_lr_sar_sdm)

# COMPARACIÓN DE MODELOS ESPACIALES

tabla_comparacion_espacial <- tibble::tibble(
  modelo = c("MCO", "SAR", "SEM", "SDM"),

  log_verosimilitud = c(
    as.numeric(logLik(modelo_mco_base)),
    as.numeric(logLik(modelo_sar_queen)),
    as.numeric(logLik(modelo_sem_queen)),
    as.numeric(logLik(modelo_sdm_queen))
  ),

  AIC = c(
    AIC(modelo_mco_base),
    AIC(modelo_sar_queen),
    AIC(modelo_sem_queen),
    AIC(modelo_sdm_queen)
  ),

  BIC = c(
    BIC(modelo_mco_base),
    BIC(modelo_sar_queen),
    BIC(modelo_sem_queen),
    BIC(modelo_sdm_queen)
  )
) %>%
  mutate(
    delta_AIC = AIC - min(AIC),
    delta_BIC = BIC - min(BIC)
  ) %>%
  arrange(AIC)

print(
  tabla_comparacion_espacial,
  n = Inf,
  width = Inf
)

# MODELO SAR CON MATRIZ ROOK

modelo_sar_rook <- spatialreg::lagsarlm(
  formula(modelo_mco_base),
  data = base_econometrica,
  listw = pesos_rook,
  na.action = na.fail,
  method = "eigen",
  zero.policy = FALSE
)

summary(
  modelo_sar_rook,
  Nagelkerke = TRUE
)

# ROBUSTEZ POR ORDEN DE CONTIGÜIDAD ESPACIAL
# =====================================================

# Construcción de vecinos de primer y segundo orden

vecinos_ordenes <- spdep::nblag(
  pesos_queen$neighbours,
  maxlag = 2
)

# Vecinos acumulados hasta segundo orden

vecinos_queen_2 <- spdep::nblag_cumul(
  vecinos_ordenes
)

# Matriz de pesos espaciales estandarizada por filas

pesos_queen_2 <- spdep::nb2listw(
  vecinos_queen_2,
  style = "W",
  zero.policy = FALSE
)

# Resumen de la nueva estructura de vecindad

summary(vecinos_queen_2)

# Comparación de las estructuras espaciales

tabla_orden_contiguidad <- tibble::tibble(
  criterio = c(
    "Queen - Primer orden",
    "Queen - Hasta segundo orden"
  ),
  observaciones = c(
    length(pesos_queen$neighbours),
    length(vecinos_queen_2)
  ),
  conexiones = c(
    sum(spdep::card(pesos_queen$neighbours)),
    sum(spdep::card(vecinos_queen_2))
  ),
  promedio_vecinos = c(
    mean(spdep::card(pesos_queen$neighbours)),
    mean(spdep::card(vecinos_queen_2))
  ),
  minimo_vecinos = c(
    min(spdep::card(pesos_queen$neighbours)),
    min(spdep::card(vecinos_queen_2))
  ),
  maximo_vecinos = c(
    max(spdep::card(pesos_queen$neighbours)),
    max(spdep::card(vecinos_queen_2))
  )
)

print(
  tabla_orden_contiguidad,
  n = Inf,
  width = Inf
)

# =====================================================
# MODELO SAR - QUEEN HASTA SEGUNDO ORDEN
# =====================================================

# Verificar consistencia de la matriz espacial

matriz_W_queen_2 <- spdep::listw2mat(
  pesos_queen_2
)

stopifnot(
  nrow(matriz_W_queen_2) == 52,
  ncol(matriz_W_queen_2) == 52,
  all(diag(matriz_W_queen_2) == 0),
  all(abs(rowSums(matriz_W_queen_2) - 1) < 1e-10),
  identical(
    attr(vecinos_queen_2, "region.id"),
    rownames(base_econometrica)
  )
)

# Estimación del modelo SAR

modelo_sar_queen_2 <- spatialreg::lagsarlm(
  formula = formula(modelo_mco_base),
  data = base_econometrica,
  listw = pesos_queen_2,
  na.action = na.fail,
  method = "eigen",
  zero.policy = FALSE
)

# Resultados econométricos

summary(
  modelo_sar_queen_2,
  Nagelkerke = TRUE
)

# =====================================================
# ROBUSTEZ SEGÚN EL ORDEN DE CONTIGÜIDAD
# =====================================================

modelos_contiguidad <- list(
  "Queen - Primer orden" = modelo_sar_queen,
  "Rook - Primer orden" = modelo_sar_rook,
  "Queen - Hasta segundo orden" = modelo_sar_queen_2
)

tabla_robustez_contiguidad <- do.call(
  rbind,
  lapply(names(modelos_contiguidad), function(nombre) {

    modelo <- modelos_contiguidad[[nombre]]

    LR <- 2 * (
      as.numeric(logLik(modelo)) -
        as.numeric(logLik(modelo_mco_base))
    )

    data.frame(
      criterio = nombre,
      observaciones = nobs(modelo_mco_base),
      escolaridad = unname(
        coef(modelo)["escolaridad_promedio"]
      ),
      poblacion_15_64 = unname(
        coef(modelo)["porcentaje_pob_activa"]
      ),
      distancia = unname(
        coef(modelo)["distancia_centro_km"]
      ),
      rho = modelo$rho,
      p_LR_rho = pchisq(
        LR, df = 1, lower.tail = FALSE
      ),
      AIC = AIC(modelo),
      BIC = BIC(modelo)
    )
  })
)

tabla_robustez_contiguidad <-
  tibble::as_tibble(tabla_robustez_contiguidad)

print(
  tabla_robustez_contiguidad,
  n = Inf,
  width = Inf
)

# 6. Impactos espaciales y simulación ----

# IMPACTOS ESPACIALES DEL MODELO SAR
impactos_sar_queen <- spatialreg::impacts(
  modelo_sar_queen,
  listw = pesos_queen
)

print(impactos_sar_queen)

# SIGNIFICANCIA DE IMPACTOS ESPACIALES
set.seed(123)

impactos_sar_sim <- spatialreg::impacts(
  modelo_sar_queen,
  listw = pesos_queen,
  R = 9999
)

summary(
  impactos_sar_sim,
  zstats = TRUE,
  short = TRUE
)

# ROBUSTEZ DE LOS IMPACTOS ESPACIALES

impactos_sar_rook <- spatialreg::impacts(
  modelo_sar_rook,
  listw = pesos_rook
)

print(impactos_sar_rook)

set.seed(123)

impactos_sar_rook_sim <- spatialreg::impacts(
  modelo_sar_rook,
  listw = pesos_rook,
  R = 9999
)

summary(
  impactos_sar_rook_sim,
  zstats = TRUE,
  short = TRUE
)

tabla_robustez_impactos <- tibble::tibble(

  variable = rep(
    c(
      "Escolaridad promedio",
      "Población de 15 a 64 años (%)",
      "Distancia al centro (km)"
    ),
    times = 3
  ),

  impacto = rep(
    c("Directo", "Indirecto", "Total"),
    each = 3
  ),

  Queen = c(
    impactos_sar_queen$direct,
    impactos_sar_queen$indirect,
    impactos_sar_queen$total
  ),

  Rook = c(
    impactos_sar_rook$direct,
    impactos_sar_rook$indirect,
    impactos_sar_rook$total
  )

) %>%
  mutate(
    diferencia = Rook - Queen,
    variacion_porcentual =
      (Rook - Queen) / abs(Queen) * 100
  )

print(
  tabla_robustez_impactos,
  n = Inf,
  width = Inf
)

# Unificar la orientación: filas = percentiles, columnas = variables.
# Se evita el error de transposición de los intervalos del borrador original.
intervalos_impactos <- lapply(impactos_sar_sim$sres, function(x)
  apply(as.matrix(x), 2, quantile, probs = c(.025, .50, .975)))
intervalos_impactos_rook <- lapply(impactos_sar_rook_sim$sres, function(x)
  apply(as.matrix(x), 2, quantile, probs = c(.025, .50, .975)))
for (tipo in c("direct", "indirect", "total")) {
  stopifnot(all(dim(intervalos_impactos[[tipo]]) == c(3, 3)),
            all(dim(intervalos_impactos_rook[[tipo]]) == c(3, 3)))
}
tabla_impactos_final <- tabla_robustez_impactos
extraer_intervalos <- function(intervalos) {
  do.call(rbind, lapply(c("direct", "indirect", "total"), function(tipo) {
    m <- intervalos[[tipo]]
    nombres <- sub("\\s+dy/dx$", "", trimws(colnames(m)))
    posiciones <- match(c("escolaridad_promedio", "porcentaje_pob_activa", "distancia_centro_km"), nombres)
    stopifnot(!anyNA(posiciones))
    data.frame(LI = m[1, posiciones], LS = m[3, posiciones])
  }))
}
ic_q <- extraer_intervalos(intervalos_impactos)
ic_r <- extraer_intervalos(intervalos_impactos_rook)
tabla_impactos_final$LI_Queen <- ic_q$LI
tabla_impactos_final$LS_Queen <- ic_q$LS
tabla_impactos_final$LI_Rook <- ic_r$LI
tabla_impactos_final$LS_Rook <- ic_r$LS
stopifnot(!anyNA(tabla_impactos_final))

# DIAGNÓSTICO DE IMPACTOS SIMULADOS
diagnostico_simulaciones <- lapply(
  impactos_sar_sim$sres,
  function(x) {
    apply(
      as.matrix(x),
      2,
      function(v) {
        c(
          simulaciones = length(v),
          minimo = min(v),
          p_01 = quantile(v, 0.01),
          media = mean(v),
          mediana = median(v),
          desviacion = sd(v),
          p_99 = quantile(v, 0.99),
          maximo = max(v),
          proporcion_negativa = mean(v <= 0)
        )
      }
    )
  }
)

print(diagnostico_simulaciones)

# 7. Robustez S2SLS e instrumentos ----

# ESTIMACION ESPACIAL ROBUSTA

# S2SLS robusto - Queen
modelo_s2sls_queen <- spatialreg::stsls(
  formula = formula(modelo_mco_base),
  data = base_econometrica,
  listw = pesos_queen,
  na.action = na.fail,
  zero.policy = FALSE,
  robust = TRUE,
  HC = "HC1",
  legacy = FALSE,
  W2X = TRUE
)

summary(modelo_s2sls_queen)

# S2SLS robusto - Rook

modelo_s2sls_rook <- spatialreg::stsls(
  formula = formula(modelo_mco_base),
  data = base_econometrica,
  listw = pesos_rook,
  na.action = na.fail,
  zero.policy = FALSE,
  robust = TRUE,
  HC = "HC1",
  legacy = FALSE,
  W2X = TRUE
)

summary(modelo_s2sls_rook)

# DIAGNOSTICO DE INSTRUMENTOS ESPACIALES

# Construccion de la primera etapa
diagnosticar_instrumentos <- function(pesos) {

  W <- spdep::listw2mat(pesos)

  datos <- model.frame(modelo_mco_base)

  stopifnot(
    identical(
      rownames(datos),
      rownames(W)
    )
  )

  X <- model.matrix(modelo_mco_base)

  X <- X[, colnames(X) != "(Intercept)",
         drop = FALSE]

  y <- model.response(datos)

  # Rezago espacial de la variable dependiente

  Wy <- as.numeric(W %*% y)

  # Instrumentos de primer orden

  WX <- W %*% X

  colnames(WX) <- paste0(
    "W_", colnames(X)
  )

  # Instrumentos de segundo orden

  W2X <- W %*% WX

  colnames(W2X) <- paste0(
    "W2_", colnames(X)
  )

  # Base para la primera etapa

  datos_iv <- data.frame(
    Wy = Wy,
    X,
    WX,
    W2X
  )

  # Primera etapa restringida

  restringido <- lm(
    Wy ~ escolaridad_promedio +
      porcentaje_pob_activa +
      distancia_centro_km,
    data = datos_iv
  )

  # Primera etapa completa

  completo <- lm(
    Wy ~ .,
    data = datos_iv
  )

  list(
    datos = datos_iv,
    restringido = restringido,
    completo = completo,
    instrumentos = c(
      colnames(WX),
      colnames(W2X)
    )
  )
}

# Primera etapa Queen

primera_etapa_queen <- diagnosticar_instrumentos(
  pesos_queen
)

summary(primera_etapa_queen$completo)

# Primera etapa Rook

primera_etapa_rook <- diagnosticar_instrumentos(
  pesos_rook
)

summary(primera_etapa_rook$completo)

# Contraste F convencional - Queen

test_f_queen <- anova(
  primera_etapa_queen$restringido,
  primera_etapa_queen$completo
)

print(test_f_queen)

# Contraste F convencional - Rook

test_f_rook <- anova(
  primera_etapa_rook$restringido,
  primera_etapa_rook$completo
)

print(test_f_rook)

# Contraste robusto - Queen

test_f_robusto_queen <- car::linearHypothesis(
  primera_etapa_queen$completo,
  paste0(
    primera_etapa_queen$instrumentos,
    " = 0"
  ),
  vcov. = sandwich::vcovHC(
    primera_etapa_queen$completo,
    type = "HC1"
  ),
  test = "F"
)

print(test_f_robusto_queen)

# Contraste robusto - Rook

test_f_robusto_rook <- car::linearHypothesis(
  primera_etapa_rook$completo,
  paste0(
    primera_etapa_rook$instrumentos,
    " = 0"
  ),
  vcov. = sandwich::vcovHC(
    primera_etapa_rook$completo,
    type = "HC1"
  ),
  test = "F"
)

print(test_f_robusto_rook)

# Funcion para calcular R2 parcial

calcular_r2_parcial <- function(resultado) {

  scr_restringido <- sum(
    residuals(resultado$restringido)^2
  )

  scr_completo <- sum(
    residuals(resultado$completo)^2
  )

  1 - scr_completo / scr_restringido
}

r2_parcial_queen <- calcular_r2_parcial(
  primera_etapa_queen
)

r2_parcial_rook <- calcular_r2_parcial(
  primera_etapa_rook
)

print(r2_parcial_queen)
print(r2_parcial_rook)

# CONTRASTE DE SOBREIDENTIFICACION

#Funcion para el test J de Hansen
# GMM en dos etapas

test_hansen <- function(primera_etapa, criterio) {

  datos <- primera_etapa$datos

  y <- as.numeric(
    model.response(model.frame(modelo_mco_base))
  )

  X <- model.matrix(modelo_mco_base)

  n <- length(y)

  # Matriz de regresores estructurales

  D <- cbind(
    Rho = datos$Wy,
    X
  )

  # Matriz de instrumentos

  Z <- cbind(
    X,
    as.matrix(
      datos[, primera_etapa$instrumentos,
            drop = FALSE]
    )
  )

  # Verificacion del rango

  stopifnot(
    nrow(D) == n,
    nrow(Z) == n,
    qr(Z)$rank == ncol(Z),
    qr(D)$rank == ncol(D)
  )

  # Ortogonalizacion para estabilidad numerica

  Z <- sqrt(n) * qr.Q(qr(Z))

  # Momentos muestrales

  A <- crossprod(Z, D) / n

  b <- crossprod(Z, y) / n

  # Estimacion inicial S2SLS

  beta_2sls <- qr.solve(A, b)

  # Residuos estructurales

  u_2sls <- as.numeric(
    y - D %*% beta_2sls
  )

  # Covarianza robusta de los momentos

  S <- crossprod(
    Z * u_2sls
  ) / n

  # Matriz de ponderacion GMM

  P <- solve(S)

  # Estimacion GMM en dos etapas

  beta_gmm <- solve(
    crossprod(A, P %*% A),
    crossprod(A, P %*% b)
  )

  # Residuos GMM

  u_gmm <- as.numeric(
    y - D %*% beta_gmm
  )

  # Momentos estimados

  g <- crossprod(Z, u_gmm) / n

  # Estadistico J de Hansen

  J <- as.numeric(
    n * crossprod(g, P %*% g)
  )

  gl <- ncol(Z) - ncol(D)

  p_value <- pchisq(
    J,
    df = gl,
    lower.tail = FALSE
  )

  tibble::tibble(
    criterio = criterio,
    observaciones = n,
    instrumentos = ncol(Z),
    parametros = ncol(D),
    rho_2sls = as.numeric(beta_2sls[1]),
    rho_gmm = as.numeric(beta_gmm[1]),
    Hansen_J = J,
    grados_libertad = gl,
    p_value = p_value,
    decision = ifelse(
      p_value < 0.05,
      "Rechazar H0",
      "No rechazar H0"
    )
  )
}

hansen_queen <- test_hansen(
  primera_etapa_queen,
  "Queen"
)

hansen_rook <- test_hansen(
  primera_etapa_rook,
  "Rook"
)

tabla_hansen <- bind_rows(
  hansen_queen,
  hansen_rook
)

print(
  tabla_hansen,
  n = Inf,
  width = Inf
)

# ROBUSTEZ A LA SELECCION DE INSTRUMENTOS

#S2SLS Queen utilizando solamente WX

modelo_s2sls_queen_wx <- spatialreg::stsls(
  formula = formula(modelo_mco_base),
  data = base_econometrica,
  listw = pesos_queen,
  zero.policy = FALSE,
  na.action = na.fail,
  robust = TRUE,
  HC = "HC1",
  legacy = FALSE,
  W2X = FALSE
)

summary(modelo_s2sls_queen_wx)

#S2SLS Rook utilizando solamente WX

modelo_s2sls_rook_wx <- spatialreg::stsls(
  formula = formula(modelo_mco_base),
  data = base_econometrica,
  listw = pesos_rook,
  zero.policy = FALSE,
  na.action = na.fail,
  robust = TRUE,
  HC = "HC1",
  legacy = FALSE,
  W2X = FALSE
)

summary(modelo_s2sls_rook_wx)

evaluar_primera_etapa_wx <- function(
    primera_etapa, criterio) {

  datos <- primera_etapa$datos

  instrumentos_wx <- grep(
    "^W_",
    primera_etapa$instrumentos,
    value = TRUE
  )

  variables_x <- c(
    "escolaridad_promedio",
    "porcentaje_pob_activa",
    "distancia_centro_km"
  )

  restringido <- lm(
    reformulate(variables_x, response = "Wy"),
    data = datos
  )

  completo <- lm(
    reformulate(
      c(variables_x, instrumentos_wx),
      response = "Wy"
    ),
    data = datos
  )

  test_f <- anova(
    restringido,
    completo
  )

  test_f_robusto <- car::linearHypothesis(
    completo,
    paste0(instrumentos_wx, " = 0"),
    vcov. = sandwich::vcovHC(
      completo,
      type = "HC1"
    ),
    test = "F"
  )

  r2_parcial <- 1 -
    sum(residuals(completo)^2) /
    sum(residuals(restringido)^2)

  tibble::tibble(
    criterio = criterio,
    instrumentos_excluidos = length(instrumentos_wx),
    F_convencional = test_f$F[2],
    p_convencional = test_f$`Pr(>F)`[2],
    F_robusto = test_f_robusto$F[2],
    p_robusto = test_f_robusto$`Pr(>F)`[2],
    r2_parcial = r2_parcial
  )
}

tabla_primera_etapa_wx <- bind_rows(
  evaluar_primera_etapa_wx(
    primera_etapa_queen,
    "Queen"
  ),
  evaluar_primera_etapa_wx(
    primera_etapa_rook,
    "Rook"
  )
)

print(
  tabla_primera_etapa_wx,
  n = Inf,
  width = Inf
)

primera_etapa_queen_wx <- primera_etapa_queen

primera_etapa_queen_wx$instrumentos <- grep(
  "^W_",
  primera_etapa_queen$instrumentos,
  value = TRUE
)

primera_etapa_rook_wx <- primera_etapa_rook

primera_etapa_rook_wx$instrumentos <- grep(
  "^W_",
  primera_etapa_rook$instrumentos,
  value = TRUE
)

tabla_hansen_wx <- bind_rows(
  test_hansen(
    primera_etapa_queen_wx,
    "Queen - WX"
  ),
  test_hansen(
    primera_etapa_rook_wx,
    "Rook - WX"
  )
)

print(
  tabla_hansen_wx,
  n = Inf,
  width = Inf
)

# TEST DE ANDERSON-RUBIN

test_anderson_rubin <- function(
    W,
    criterio,
    segundo_orden = TRUE,
    rho0 = 0) {

  datos <- model.frame(modelo_mco_base)

  stopifnot(
    identical(rownames(datos), rownames(W)),
    identical(rownames(W), colnames(W))
  )

  variables_x <- c(
    "escolaridad_promedio",
    "porcentaje_pob_activa",
    "distancia_centro_km"
  )

  y_ar <- model.response(datos)

  X <- as.matrix(datos[, variables_x])

  Wy <- as.numeric(W %*% y_ar)

  WX <- W %*% X

  colnames(WX) <- paste0("W_", variables_x)

  Z <- WX

  if (segundo_orden) {

    W2X <- W %*% WX

    colnames(W2X) <- paste0(
      "W2_", variables_x
    )

    Z <- cbind(WX, W2X)
  }

  datos_ar <- data.frame(
    y_ajustada = y_ar - rho0 * Wy,
    X,
    Z
  )

  modelo_ar <- lm(
    y_ajustada ~ .,
    data = datos_ar
  )

  contraste_ar <- car::linearHypothesis(
    modelo_ar,
    paste0(colnames(Z), " = 0"),
    vcov. = sandwich::vcovHC(
      modelo_ar,
      type = "HC1"
    ),
    test = "F"
  )

  tibble::tibble(
    criterio = criterio,
    instrumentos = ifelse(
      segundo_orden,
      "WX + W2X",
      "WX"
    ),
    rho_hipotesis = rho0,
    F_AR = contraste_ar$F[2],
    p_value = contraste_ar$`Pr(>F)`[2],
    decision = ifelse(
      p_value < 0.05,
      "Rechazar H0",
      "No rechazar H0"
    )
  )
}

tabla_anderson_rubin <- bind_rows(

  test_anderson_rubin(
    matriz_W,
    "Queen",
    segundo_orden = TRUE
  ),

  test_anderson_rubin(
    matriz_W,
    "Queen",
    segundo_orden = FALSE
  ),

  test_anderson_rubin(
    matriz_W_rook,
    "Rook",
    segundo_orden = TRUE
  ),

  test_anderson_rubin(
    matriz_W_rook,
    "Rook",
    segundo_orden = FALSE
  )
)

print(
  tabla_anderson_rubin,
  n = Inf,
  width = Inf
)

# 8. Heterogeneidad espacial mediante GWR ----

# Proyección métrica UTM 19 Sur

base_gwr <- st_transform(base_espacial, 32719)

# Obtener centroides comunales

st_geometry(base_gwr) <- st_centroid(
  st_geometry(base_gwr)
)

# Convertir a formato compatible con GWmodel

base_gwr_sp <- as(base_gwr, "Spatial")

# Utilizar la misma especificación del modelo base

formula_gwr <- formula(modelo_mco_base)

# Verificaciones

print(formula_gwr)

print(nrow(base_gwr))

print(st_crs(base_gwr))

print(class(base_gwr_sp))

# =====================================================
# 8.1. Selección del ancho de banda óptimo para GWR
# =====================================================

bw_gwr <- GWmodel::bw.gwr(
  formula = formula_gwr,
  data = base_gwr_sp,
  approach = "AICc",
  kernel = "bisquare",
  adaptive = TRUE,
  longlat = FALSE
)

# Ancho de banda óptimo

print(bw_gwr)

# Proporción de observaciones consideradas

print(bw_gwr / nrow(base_gwr) * 100)

  # =====================================================
# 8.2. Estimación del modelo GWR
# =====================================================

modelo_gwr <- GWmodel::gwr.basic(
  formula = formula_gwr,
  data = base_gwr_sp,
  bw = bw_gwr,
  kernel = "bisquare",
  adaptive = TRUE,
  longlat = FALSE
)

# Resultados generales del modelo

print(modelo_gwr)

# Indicadores de ajuste

print(modelo_gwr$GW.diagnostic)

# Extracción de resultados locales

resultados_gwr <- as.data.frame(
  modelo_gwr$SDF
)

# Verificación de variables disponibles

print(colnames(resultados_gwr))

# Primeras observaciones

head(resultados_gwr)

# =====================================================
# 8.3. Contraste de heterogeneidad espacial
# =====================================================

set.seed(123)

test_montecarlo_gwr <- GWmodel::gwr.montecarlo(
  formula = formula_gwr,
  data = base_gwr_sp,
  nsims = 999,
  kernel = "bisquare",
  adaptive = TRUE,
  bw = bw_gwr,
  longlat = FALSE
)

# Resultados del contraste

print(test_montecarlo_gwr)

# =====================================================
# 8.4. Tabla de heterogeneidad espacial
# =====================================================

tabla_montecarlo_gwr <- tibble::tibble(
  variable = rownames(test_montecarlo_gwr),
  p_original = as.numeric(test_montecarlo_gwr),
  p_montecarlo = pmin(
    as.numeric(test_montecarlo_gwr) + 1 / (999 + 1),
    1
  )
)

tabla_montecarlo_gwr$decision <- ifelse(
  tabla_montecarlo_gwr$p_montecarlo < 0.05,
  "Rechazar H0",
  "No rechazar H0"
)

print(
  tabla_montecarlo_gwr,
  n = Inf,
  width = Inf
)

# Se conserva el ajuste Monte Carlo empleado en el informe original
# (sumar 1/1000, acotado a 1); p_original queda disponible para revisión.
stopifnot(isTRUE(all.equal(unname(sp::coordinates(modelo_gwr$SDF)),
                            unname(sp::coordinates(base_gwr_sp)))))

# 9. Indicadores de ajuste comparables ----

modelos_finales <- list(
  MCO = modelo_mco_base,
  SAR = modelo_sar_queen,
  SEM = modelo_sem_queen,
  SDM = modelo_sdm_queen
)

# Modelo nulo de referencia

y_final <- model.response(
  model.frame(modelo_mco_base)
)

modelo_nulo <- lm(y_final ~ 1)

ll_nulo <- as.numeric(logLik(modelo_nulo))

n <- length(y_final)

# Construcción de tabla comparativa

tabla_ajuste_final <- do.call(
  rbind,
  lapply(names(modelos_finales), function(nombre) {

    modelo <- modelos_finales[[nombre]]

    ll <- as.numeric(logLik(modelo))

    pseudo_r2 <- (
      1 - exp((2 / n) * (ll_nulo - ll))
    ) / (
      1 - exp((2 / n) * ll_nulo)
    )

    data.frame(
      Modelo = nombre,
      Observaciones = nobs(modelo),
      Log_verosimilitud = ll,
      AIC = AIC(modelo),
      BIC = BIC(modelo),
      Pseudo_R2_Nagelkerke = pseudo_r2
    )
  })
)

tabla_ajuste_final <-
  tibble::as_tibble(tabla_ajuste_final)

print(
  tabla_ajuste_final,
  n = Inf,
  width = Inf
)

# Incorporar pseudo-R2 de Cox-Snell

tabla_ajuste_final$Pseudo_R2_Cox_Snell <-
  1 - exp(
    (2 / n) *
      (ll_nulo - tabla_ajuste_final$Log_verosimilitud)
  )

print(
  tabla_ajuste_final,
  n = Inf,
  width = Inf
)

# MAPAS DE RESIDUOS ESTANDARIZADOS

residuos_mco <- residuals(modelo_mco_base)

residuos_sar <- residuals(modelo_sar_queen)

# Verificar correspondencia espacial

stopifnot(
  length(residuos_mco) == nrow(base_espacial),
  length(residuos_sar) == nrow(base_espacial),
  identical(
    names(residuos_mco),
    as.character(base_espacial$comuna)
  ),
  identical(
    rownames(base_econometrica),
    as.character(base_espacial$comuna)
  ),
  !anyNA(residuos_mco),
  !anyNA(residuos_sar)
)

# Estandarización descriptiva de los residuos

base_espacial$residuo_mco_std <- as.numeric(
  scale(residuos_mco)
)

base_espacial$residuo_sar_std <- as.numeric(
  scale(residuos_sar)
)

# Verificar resultados

summary(base_espacial$residuo_mco_std)

summary(base_espacial$residuo_sar_std)

sd(base_espacial$residuo_mco_std)

sd(base_espacial$residuo_sar_std)

# 10. Tablas y figuras del informe ----

# Tabla 1. Estadística descriptiva de las variables ----

# Seleccionar las variables del modelo

variables_descriptivas <- base_econometrica %>%
  dplyr::select(
    intensidad_empleo,
    ln_intensidad_empleo,
    escolaridad_promedio,
    porcentaje_pob_activa,
    distancia_centro_km
  )

# Comprobar que no existan valores faltantes

stopifnot(!anyNA(variables_descriptivas))

# Calcular los principales estadísticos descriptivos

tabla_descriptiva <- data.frame(
  Variable = c(
    "Intensidad del empleo",
    "Logaritmo de la intensidad",
    "Escolaridad promedio",
    "Población de 15 a 64 años (%)",
    "Distancia al centro (km)"
  ),
  N = sapply(variables_descriptivas, length),
  Media = sapply(variables_descriptivas, mean),
  DE = sapply(variables_descriptivas, sd),
  Minimo = sapply(variables_descriptivas, min),
  Maximo = sapply(variables_descriptivas, max),
  row.names = NULL
)

# Redondear los resultados a dos decimales

tabla_descriptiva[, 3:6] <- round(
  tabla_descriptiva[, 3:6], 2
)

# Mostrar la tabla final

print(tabla_descriptiva, row.names = FALSE)

write.csv2(tabla_descriptiva, "Resultados_Reproducidos/Tablas/Tabla_01_Descriptiva.csv", row.names = FALSE, fileEncoding = "UTF-8")

# Figura 1. Distribución espacial de la intensidad del empleo ----

# Preparar la cartografía en coordenadas métricas

base_mapa <- st_transform(base_espacial, 32719)

# Definir intervalos de intensidad del empleo

intervalos <- c(0, 250, 500, 750, 1000, 1500, Inf)

categorias <- cut(
  base_mapa$intensidad_empleo,
  breaks = intervalos,
  include.lowest = TRUE,
  right = FALSE
)

colores <- hcl.colors(6, "YlGnBu")

etiquetas <- c(
  "Menos de 250",
  "250 - 499",
  "500 - 749",
  "750 - 999",
  "1.000 - 1.499",
  "1.500 o más"
)

# Función para elaborar el mapa

dibujar_figura_01 <- function() {

  configuracion <- par(no.readonly = TRUE)
  on.exit({
    layout(matrix(1))
    par(configuracion)
  })

  layout(matrix(c(1, 2), nrow = 1),
         widths = c(3.5, 1.5))

  par(
    mar = c(1, 1, 1, 0),
    oma = c(2, 0, 2, 0)
  )

  # Dibujar las comunas

  plot(
    st_geometry(base_mapa),
    col = colores[as.integer(categorias)],
    border = "white",
    lwd = 0.5,
    axes = FALSE,
    asp = 1,
    reset = FALSE
  )

  limites <- par("usr")

  ancho <- limites[2] - limites[1]
  alto <- limites[4] - limites[3]

  # Incorporar el norte de cuadrícula UTM

  x_norte <- limites[1] + ancho * 0.90
  y_norte <- limites[3] + alto * 0.80

  arrows(
    x_norte, y_norte,
    x_norte, y_norte + alto * 0.10,
    length = 0.12,
    lwd = 2
  )

  text(
    x_norte,
    y_norte + alto * 0.13,
    "N",
    font = 2
  )

  # Incorporar una escala gráfica de 20 km

  x_escala <- limites[1] + ancho * 0.06
  y_escala <- limites[3] + alto * 0.06

  segments(
    x_escala, y_escala,
    x_escala + 20000, y_escala,
    lwd = 3
  )

  text(
    x_escala + 10000,
    y_escala + alto * 0.03,
    "20 km",
    cex = 0.8
  )

  # Incorporar la leyenda

  par(mar = c(1, 0, 1, 1))

  plot.new()

  legend(
    "center",
    legend = etiquetas,
    fill = colores,
    title = "Ocupados por\n1.000 habitantes",
    border = NA,
    bty = "n",
    cex = 0.8
  )

  # Título y fuente cartográfica

  mtext(
    "Región Metropolitana de Santiago, 2024",
    side = 3,
    outer = TRUE,
    font = 2,
    cex = 0.95
  )

  mtext(
    "Fuente: elaboración propia, Censo 2024 - INE.",
    side = 1,
    outer = TRUE,
    cex = 0.75
  )
}

png(
  "Resultados_Reproducidos/Mapas/Figura_01_Intensidad_Empleo.png",
  width = 2400,
  height = 1800,
  res = 300,
  bg = "white"
)

dibujar_figura_01()

dev.off()

# Figura 2. Diagrama de dispersión de Moran ----

# Estandarizar el logaritmo de la intensidad del empleo

z_moran <- as.numeric(
  scale(base_espacial$ln_intensidad_empleo)
)

names(z_moran) <- as.character(base_espacial$comuna)

# Calcular el rezago espacial

Wz_moran <- lag.listw(
  pesos_queen,
  z_moran,
  zero.policy = FALSE
)

# Elaborar el diagrama de Moran

dibujar_figura_02 <- function() {

  par(mar = c(5, 5, 3, 1))

  plot(
    z_moran,
    Wz_moran,
    pch = 19,
    col = "steelblue",
    xlab = "Logaritmo de la intensidad (estandarizado)",
    ylab = "Rezago espacial",
    main = "Diagrama de dispersión de Moran"
  )

  # Identificar los cuatro cuadrantes

  abline(h = 0, v = 0,
         col = "gray60",
         lty = 2)

  # Incorporar la recta de regresión

  abline(
    lm(Wz_moran ~ z_moran),
    col = "firebrick",
    lwd = 2
  )

  # Incorporar el índice de Moran

  legend(
    "topleft",
    legend = paste(
      "I de Moran =",
      round(moran_global$estimate[1], 4)
    ),
    bty = "n",
    cex = 0.9
  )

  mtext(
    "Fuente: elaboración propia, Censo 2024 - INE.",
    side = 1,
    line = 4,
    cex = 0.75
  )
}

png(
  "Resultados_Reproducidos/Graficos/Figura_02_Moran.png",
  width = 2400,
  height = 1800,
  res = 300,
  bg = "white"
)

dibujar_figura_02()

dev.off()

# Revisar los resultados de Moran global

print(tabla_moran_permutaciones)

# Figura 3. Conglomerados espaciales LISA ----

# Preparar la cartografía comunal

base_lisa_mapa <- st_transform(base_espacial, 32719)

# Definir los colores de los conglomerados

colores_lisa <- c(
  "HH" = "#D73027",
  "LL" = "#4575B4",
  "HL" = "#FDAE61",
  "LH" = "#91BFDB",
  "No significativo" = "#D9D9D9"
)

etiquetas_lisa <- c(
  "Alto-Alto",
  "Bajo-Bajo",
  "Alto-Bajo",
  "Bajo-Alto",
  "No significativo"
)

# Función para dibujar cada mapa

dibujar_lisa <- function(variable, titulo) {

  plot(
    st_geometry(base_lisa_mapa),
    col = colores_lisa[
      as.character(base_lisa_mapa[[variable]])
    ],
    border = "gray70",
    lwd = 0.5,
    axes = FALSE,
    asp = 1,
    main = titulo
  )

  limites <- par("usr")

  ancho <- limites[2] - limites[1]
  alto <- limites[4] - limites[3]

  # Incorporar el norte de cuadrícula

  x_norte <- limites[1] + ancho * 0.90
  y_norte <- limites[3] + alto * 0.80

  arrows(
    x_norte, y_norte,
    x_norte, y_norte + alto * 0.10,
    length = 0.10,
    lwd = 1.5
  )

  text(
    x_norte,
    y_norte + alto * 0.13,
    "N",
    font = 2
  )

  # Incorporar la escala gráfica

  x_escala <- limites[1] + ancho * 0.06
  y_escala <- limites[3] + alto * 0.06

  segments(
    x_escala, y_escala,
    x_escala + 20000, y_escala,
    lwd = 2
  )

  text(
    x_escala + 10000,
    y_escala + alto * 0.04,
    "20 km",
    cex = 0.8
  )
}

# Construir la figura comparativa

dibujar_figura_03 <- function() {

  configuracion <- par(no.readonly = TRUE)

  on.exit({
    layout(matrix(1))
    par(configuracion)
  })

  layout(
    matrix(c(1, 2, 3, 3), nrow = 2,
           byrow = TRUE),
    heights = c(5, 1)
  )

  par(
    mar = c(1, 1, 3, 1),
    oma = c(2, 0, 2, 0)
  )

  # Panel A: resultados sin ajuste

  dibujar_lisa(
    "cluster_lisa",
    "(a) Significancia individual al 5%"
  )

  # Panel B: resultados con ajuste de Holm

  dibujar_lisa(
    "cluster_lisa_holm",
    "(b) Ajuste de Holm al 5%"
  )

  # Leyenda común para ambos mapas

  par(mar = c(0, 0, 0, 0))

  plot.new()

  legend(
    "center",
    legend = etiquetas_lisa,
    fill = colores_lisa,
    border = NA,
    ncol = 3,
    bty = "n",
    cex = 0.9
  )

  # Título general y fuente

  mtext(
    "Conglomerados espaciales LISA",
    side = 3,
    outer = TRUE,
    font = 2,
    cex = 1.1
  )

  mtext(
    "Fuente: elaboración propia, Censo 2024 - INE.",
    side = 1,
    outer = TRUE,
    cex = 0.8
  )
}

# Guardar la figura a 300 DPI

png(
  "Resultados_Reproducidos/Mapas/Figura_03_LISA.png",
  width = 3000,
  height = 1800,
  res = 300,
  bg = "white"
)

dibujar_figura_03()

dev.off()

# Revisar los conglomerados identificados

table(base_espacial$cluster_lisa)

table(base_espacial$cluster_lisa_holm)

# Identificar las comunas significativas tras el ajuste

base_espacial %>%
  st_drop_geometry() %>%
  dplyr::filter(cluster_lisa_holm != "No significativo") %>%
  dplyr::select(
    nombre_comuna,
    cluster_lisa_holm,
    p_lisa_holm
  )

# Figura 4. Concentraciones espaciales Getis-Ord G* ----

# Preparar la cartografía comunal

base_gstar_figura <- st_transform(base_espacial, 32719)

# Definir los colores de las concentraciones

colores_gstar <- c(
  "Hot spot" = "#D73027",
  "Cold spot" = "#4575B4",
  "No significativo" = "#D9D9D9"
)

# Función para dibujar cada mapa

dibujar_gstar <- function(variable, titulo) {

  plot(
    st_geometry(base_gstar_figura),
    col = colores_gstar[
      as.character(base_gstar_figura[[variable]])
    ],
    border = "gray70",
    lwd = 0.5,
    axes = FALSE,
    asp = 1,
    main = titulo
  )

  limites <- par("usr")

  ancho <- limites[2] - limites[1]
  alto <- limites[4] - limites[3]

  # Incorporar el norte de cuadrícula

  x_norte <- limites[1] + ancho * 0.90
  y_norte <- limites[3] + alto * 0.80

  arrows(
    x_norte, y_norte,
    x_norte, y_norte + alto * 0.10,
    length = 0.10,
    lwd = 1.5
  )

  text(
    x_norte,
    y_norte + alto * 0.13,
    "N",
    font = 2
  )

  # Incorporar la escala gráfica de 20 km

  x_escala <- limites[1] + ancho * 0.06
  y_escala <- limites[3] + alto * 0.06

  segments(
    x_escala, y_escala,
    x_escala + 20000, y_escala,
    lwd = 2
  )

  text(
    x_escala + 10000,
    y_escala + alto * 0.04,
    "20 km",
    cex = 0.8
  )
}

# Construir la figura comparativa

dibujar_figura_04 <- function() {

  configuracion <- par(no.readonly = TRUE)

  on.exit({
    layout(matrix(1))
    par(configuracion)
  })

  layout(
    matrix(c(1, 2, 3, 3),
           nrow = 2, byrow = TRUE),
    heights = c(5, 1)
  )

  par(
    mar = c(1, 1, 3, 1),
    oma = c(2, 0, 2, 0)
  )

  # Panel A: resultados sin ajuste

  dibujar_gstar(
    "cluster_gstar",
    "(a) Significancia individual al 5%"
  )

  # Panel B: resultados con ajuste de Holm

  dibujar_gstar(
    "cluster_gstar_holm",
    "(b) Ajuste de Holm al 5%"
  )

  # Leyenda común

  par(mar = c(0, 0, 0, 0))

  plot.new()

  legend(
    "center",
    legend = names(colores_gstar),
    fill = colores_gstar,
    border = NA,
    ncol = 3,
    bty = "n",
    cex = 0.9
  )

  # Título general y fuente

  mtext(
    "Concentraciones espaciales Getis-Ord G*",
    side = 3,
    outer = TRUE,
    font = 2,
    cex = 1.1
  )

  mtext(
    "Fuente: elaboración propia, Censo 2024 - INE.",
    side = 1,
    outer = TRUE,
    cex = 0.8
  )
}

# Guardar la figura a 300 DPI

png(
  "Resultados_Reproducidos/Mapas/Figura_04_Getis_Ord.png",
  width = 3000,
  height = 1800,
  res = 300,
  bg = "white"
)

dibujar_figura_04()

dev.off()

# Revisar los resultados sin ajuste

table(base_espacial$cluster_gstar)

# Revisar los resultados con ajuste de Holm

table(base_espacial$cluster_gstar_holm)

# Identificar las comunas significativas

base_espacial %>%
  st_drop_geometry() %>%
  dplyr::filter(cluster_gstar != "No significativo") %>%
  dplyr::select(
    nombre_comuna,
    cluster_gstar,
    p_gstar,
    p_gstar_holm,
    cluster_gstar_holm
  )

# Tabla 2. Comparación de modelos econométricos ----

# Recuperar los coeficientes de los modelos estimados

coeficientes <- list(
  MCO = modelo_mco_hc3,
  SAR = coef(summary(modelo_sar_queen)),
  SEM = coef(summary(modelo_sem_queen)),
  SDM = coef(summary(modelo_sdm_queen))
)

# Incorporar los parámetros espaciales

agregar_parametro <- function(tabla, nombre, valor, error) {

  z <- valor / error
  p <- 2 * pnorm(-abs(z))

  fila <- matrix(
    c(valor, error, z, p),
    nrow = 1
  )

  rownames(fila) <- nombre
  colnames(fila) <- colnames(tabla)

  rbind(tabla, fila)
}

coeficientes$SAR <- agregar_parametro(
  coeficientes$SAR,
  "rho",
  modelo_sar_queen$rho,
  modelo_sar_queen$rho.se
)

coeficientes$SEM <- agregar_parametro(
  coeficientes$SEM,
  "lambda",
  modelo_sem_queen$lambda,
  modelo_sem_queen$lambda.se
)

coeficientes$SDM <- agregar_parametro(
  coeficientes$SDM,
  "rho",
  modelo_sdm_queen$rho,
  modelo_sdm_queen$rho.se
)

# Identificar las variables de los modelos

variables <- unique(
  unlist(lapply(coeficientes, rownames))
)

# Formato de los coeficientes y significancia

formato_coef <- function(tabla, variable) {

  if (!variable %in% rownames(tabla)) {
    return("-")
  }

  valor <- tabla[variable, 1]
  error <- tabla[variable, 2]
  p <- tabla[variable, 4]

  estrellas <- ifelse(
    p < 0.01, "***",
    ifelse(p < 0.05, "**",
           ifelse(p < 0.10, "*", ""))
  )

  paste0(
    sprintf("%.4f", valor),
    estrellas,
    " (",
    sprintf("%.4f", error),
    ")"
  )
}

# Construir la tabla de resultados

tabla_02 <- data.frame(
  Variable = variables
)

for (modelo in names(coeficientes)) {

  tabla_02[[modelo]] <- vapply(
    variables,
    function(v) {
      formato_coef(coeficientes[[modelo]], v)
    },
    character(1)
  )
}

# Incorporar los indicadores de ajuste

ajuste <- tabla_ajuste_final[
  match(names(coeficientes),
        tabla_ajuste_final$Modelo),
]

filas_ajuste <- data.frame(
  Variable = c(
    "Observaciones",
    "Log-verosimilitud",
    "AIC",
    "BIC",
    "Pseudo-R2 Nagelkerke"
  )
)

for (j in seq_along(coeficientes)) {

  filas_ajuste[[names(coeficientes)[j]]] <- c(
    ajuste$Observaciones[j],
    sprintf("%.3f", ajuste$Log_verosimilitud[j]),
    sprintf("%.3f", ajuste$AIC[j]),
    sprintf("%.3f", ajuste$BIC[j]),
    sprintf("%.3f", ajuste$Pseudo_R2_Nagelkerke[j])
  )
}

# Unir los coeficientes e indicadores de ajuste

tabla_02 <- rbind(
  tabla_02,
  filas_ajuste
)

# Etiquetas por nombre, no por posición: evita asignar nombres incorrectos.
etiquetas_tabla02 <- c("(Intercept)" = "Constante", escolaridad_promedio = "Escolaridad promedio",
  porcentaje_pob_activa = "Población de 15 a 64 años (%)", distancia_centro_km = "Distancia al centro (km)",
  rho = "Rho (ρ)", lambda = "Lambda (λ)", lag.escolaridad_promedio = "Rezago de escolaridad",
  lag.porcentaje_pob_activa = "Rezago de población de 15 a 64 años", lag.distancia_centro_km = "Rezago de distancia")
tabla_02_word <- tabla_02
idx <- match(tabla_02_word$Variable, names(etiquetas_tabla02))
tabla_02_word$Variable[!is.na(idx)] <- unname(etiquetas_tabla02[idx[!is.na(idx)]])
write.csv2(tabla_02_word, "Resultados_Reproducidos/Tablas/Tabla_02_Modelos.csv", row.names = FALSE, fileEncoding = "UTF-8")

# Figura 5. Residuos estandarizados MCO y SAR ----

# Preparar la cartografía comunal

base_residuos_figura <- sf::st_transform(
  base_espacial,
  32719
)

# Definir intervalos comunes para ambos modelos

cortes_residuos <- c(
  -Inf, -1.5, -0.5, 0.5, 1.5, Inf
)

colores_residuos <- c(
  "#2166AC",
  "#92C5DE",
  "#F7F7F7",
  "#F4A582",
  "#B2182B"
)

etiquetas_residuos <- c(
  "≤ -1,5",
  "-1,5 a -0,5",
  "-0,5 a 0,5",
  "0,5 a 1,5",
  "> 1,5"
)

# Función para representar los residuos

dibujar_residuos_figura <- function(variable, titulo) {

  categorias <- cut(
    base_residuos_figura[[variable]],
    breaks = cortes_residuos,
    labels = FALSE
  )

  plot(
    sf::st_geometry(base_residuos_figura),
    col = colores_residuos[categorias],
    border = "gray70",
    lwd = 0.5,
    axes = FALSE,
    asp = 1,
    main = titulo
  )

  limites <- par("usr")

  ancho <- limites[2] - limites[1]
  alto <- limites[4] - limites[3]

  # Norte de cuadrícula

  x_norte <- limites[1] + ancho * 0.90
  y_norte <- limites[3] + alto * 0.80

  arrows(
    x_norte, y_norte,
    x_norte, y_norte + alto * 0.10,
    length = 0.10,
    lwd = 1.5
  )

  text(
    x_norte,
    y_norte + alto * 0.13,
    "N",
    font = 2
  )

  # Escala gráfica de 20 km

  x_escala <- limites[1] + ancho * 0.06
  y_escala <- limites[3] + alto * 0.06

  segments(
    x_escala, y_escala,
    x_escala + 20000, y_escala,
    lwd = 2
  )

  text(
    x_escala + 10000,
    y_escala + alto * 0.04,
    "20 km",
    cex = 0.8
  )
}

# Guardar la figura a 300 DPI

png(
  "Resultados_Reproducidos/Mapas/Figura_05_Residuos.png",
  width = 3000,
  height = 1800,
  res = 300,
  bg = "white"
)

# Configuración de los dos mapas

layout(
  matrix(c(1, 2, 3, 3),
         nrow = 2, byrow = TRUE),
  heights = c(5, 1)
)

par(
  mar = c(1, 1, 3, 1),
  oma = c(2, 0, 2, 0)
)

# Panel A: residuos del modelo MCO

dibujar_residuos_figura(
  "residuo_mco_std",
  "(a) Modelo MCO"
)

# Panel B: residuos del modelo SAR

dibujar_residuos_figura(
  "residuo_sar_std",
  "(b) Modelo SAR-Queen"
)

# Incorporar la leyenda común

par(mar = c(0, 0, 0, 0))

plot.new()

legend(
  "center",
  legend = etiquetas_residuos,
  fill = colores_residuos,
  border = "gray75",
  title = "Residuos estandarizados",
  ncol = 5,
  bty = "n",
  cex = 0.85
)

# Incorporar título y fuente

mtext(
  "Distribución espacial de los residuos",
  side = 3,
  outer = TRUE,
  font = 2,
  cex = 1.1
)

mtext(
  "Fuente: elaboración propia, Censo 2024 - INE.",
  side = 1,
  outer = TRUE,
  cex = 0.8
)

dev.off()

# Verificar la creación del archivo

file.exists(
  "Resultados_Reproducidos/Mapas/Figura_05_Residuos.png"
)

# Tabla 3. Impactos espaciales del modelo SAR ----

# Identificar las variables explicativas

variables_tabla03 <- c(
  "escolaridad_promedio",
  "porcentaje_pob_activa",
  "distancia_centro_km"
)

# Nombres para la presentación en Word

tabla_03 <- data.frame(
  Variable = c(
    "Escolaridad promedio",
    "Población de 15 a 64 años (%)",
    "Distancia al centro (km)"
  )
)

# Identificar los tipos de impactos

tipos_tabla03 <- c(
  "Directo" = "direct",
  "Indirecto" = "indirect",
  "Total" = "total"
)

# Función para presentar los valores decimales

formato_impacto <- function(x) {
  formatC(
    x,
    format = "f",
    digits = 4,
    decimal.mark = ","
  )
}

# Recuperar impactos e intervalos de simulación

for (nombre in names(tipos_tabla03)) {

  tipo <- unname(tipos_tabla03[nombre])

  estimaciones <- as.numeric(
    impactos_sar_queen[[tipo]]
  )

  simulaciones <- as.matrix(
    impactos_sar_sim$sres[[tipo]]
  )

  # Identificar las columnas de las simulaciones

  nombres_sim <- sub(
    "\\s+dy/dx$",
    "",
    trimws(colnames(simulaciones))
  )

  posiciones <- match(
    variables_tabla03,
    nombres_sim
  )

  stopifnot(
    !anyNA(posiciones),
    length(estimaciones) == 3
  )

  # Obtener los intervalos del 95%

  intervalos <- apply(
    simulaciones[, posiciones, drop = FALSE],
    2,
    quantile,
    probs = c(0.025, 0.975)
  )

  # Presentar estimación e intervalo

  tabla_03[[nombre]] <- paste0(
    formato_impacto(estimaciones),
    " [",
    formato_impacto(intervalos[1, ]),
    "; ",
    formato_impacto(intervalos[2, ]),
    "]"
  )
}

# Verificar la tabla

stopifnot(!anyNA(tabla_03))

print(tabla_03, row.names = FALSE)

# Guardar la tabla de resultados

write.csv2(
  tabla_03,
  "Resultados_Reproducidos/Tablas/Tabla_03_Impactos.csv",
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

# Figura 6. Impactos espaciales de la escolaridad ----

# Recuperar el multiplicador espacial

W_queen <- spdep::listw2mat(pesos_queen)

n <- nrow(base_espacial)

stopifnot(
  nrow(W_queen) == n,
  identical(
    rownames(W_queen),
    as.character(base_espacial$comuna)
  )
)

multiplicador_escolaridad <- solve(
  diag(n) - modelo_sar_queen$rho * W_queen
)

# Recuperar el coeficiente de escolaridad

beta_escolaridad <- coef(
  modelo_sar_queen
)["escolaridad_promedio"]

S_escolaridad <- multiplicador_escolaridad *
  as.numeric(beta_escolaridad)

# Obtener los impactos espaciales locales

base_espacial$efecto_directo_escolaridad <-
  diag(S_escolaridad)

base_espacial$efecto_indirecto_escolaridad <-
  rowSums(S_escolaridad) - diag(S_escolaridad)

base_espacial$efecto_emitido_escolaridad <-
  colSums(S_escolaridad) - diag(S_escolaridad)

# Preparar la cartografía

base_escolaridad_figura <- sf::st_transform(
  base_espacial,
  32719
)

# Preparar las categorías de cada mapa

preparar_escolaridad <- function(variable, decimales) {

  valores <- base_escolaridad_figura[[variable]]

  cortes <- seq(
    min(valores),
    max(valores),
    length.out = 6
  )

  list(
    colores = hcl.colors(
      5, "YlOrRd", rev = TRUE
    ),
    categorias = cut(
      valores,
      breaks = cortes,
      include.lowest = TRUE,
      labels = FALSE
    ),
    etiquetas = paste(
      formatC(
        cortes[-6],
        format = "f",
        digits = decimales,
        decimal.mark = ","
      ),
      formatC(
        cortes[-1],
        format = "f",
        digits = decimales,
        decimal.mark = ","
      ),
      sep = " - "
    )
  )
}

directo_figura <- preparar_escolaridad(
  "efecto_directo_escolaridad", 4
)

emitido_figura <- preparar_escolaridad(
  "efecto_emitido_escolaridad", 3
)

# Función para dibujar los mapas

dibujar_escolaridad <- function(efecto, titulo) {

  par(mar = c(1, 1, 3, 1))

  plot(
    sf::st_geometry(base_escolaridad_figura),
    col = efecto$colores[efecto$categorias],
    border = "gray70",
    lwd = 0.5,
    axes = FALSE,
    asp = 1,
    main = titulo
  )

  limites <- par("usr")

  ancho <- limites[2] - limites[1]
  alto <- limites[4] - limites[3]

  # Norte de cuadrícula

  xn <- limites[1] + ancho * 0.90
  yn <- limites[3] + alto * 0.80

  arrows(
    xn, yn,
    xn, yn + alto * 0.10,
    length = 0.10,
    lwd = 1.5
  )

  text(
    xn, yn + alto * 0.13,
    "N", font = 2
  )

  # Escala gráfica de 20 km

  xe <- limites[1] + ancho * 0.06
  ye <- limites[3] + alto * 0.06

  segments(
    xe, ye,
    xe + 20000, ye,
    lwd = 2
  )

  text(
    xe + 10000,
    ye + alto * 0.04,
    "20 km",
    cex = 0.8
  )
}

# Función para las leyendas independientes

leyenda_escolaridad <- function(efecto) {

  par(mar = c(0, 0, 0, 0))

  plot.new()

  legend(
    "center",
    legend = efecto$etiquetas,
    fill = efecto$colores,
    border = "gray70",
    title = "Impacto estimado (dy/dx)",
    ncol = 2,
    bty = "n",
    cex = 0.85
  )
}

# Guardar la figura a 300 DPI

png(
  "Resultados_Reproducidos/Mapas/Figura_06_Impactos_Escolaridad.png",
  width = 3000,
  height = 1800,
  res = 300,
  bg = "white"
)

layout(
  matrix(c(1, 2, 3, 4),
         nrow = 2, byrow = TRUE),
  heights = c(5, 1.5)
)

par(oma = c(2, 0, 2, 0))

# Panel A: impacto directo

dibujar_escolaridad(
  directo_figura,
  "(a) Impacto directo local"
)

# Panel B: impacto indirecto emitido

dibujar_escolaridad(
  emitido_figura,
  "(b) Impacto indirecto emitido"
)

# Leyendas de ambos mapas

leyenda_escolaridad(directo_figura)

leyenda_escolaridad(emitido_figura)

# Título general y fuente

mtext(
  "Impactos espaciales de la escolaridad promedio",
  side = 3,
  outer = TRUE,
  font = 2,
  cex = 1.1
)

mtext(
  "Fuente: elaboración propia, Censo 2024 - INE.",
  side = 1,
  outer = TRUE,
  cex = 0.8
)

dev.off()

# Verificar los resultados

summary(base_espacial$efecto_directo_escolaridad)

summary(base_espacial$efecto_emitido_escolaridad)

# Identificar las cinco comunas con mayor impacto emitido

base_espacial %>%
  sf::st_drop_geometry() %>%
  dplyr::select(
    nombre_comuna,
    efecto_directo_escolaridad,
    efecto_emitido_escolaridad
  ) %>%
  arrange(desc(efecto_emitido_escolaridad)) %>%
  head(5)

# Tabla 4. Robustez de las estimaciones econométricas ----

# Recuperar los cinco modelos estimados

modelos_tabla04 <- list(
  "SAR Queen" = modelo_sar_queen,
  "SAR Rook" = modelo_sar_rook,
  "SAR Queen hasta 2° orden" = modelo_sar_queen_2,
  "S2SLS Queen" = modelo_s2sls_queen,
  "S2SLS Rook" = modelo_s2sls_rook
)

# Función para presentar coeficientes

formato_robustez <- function(valor, p) {

  estrellas <- ifelse(
    p < 0.01, "***",
    ifelse(
      p < 0.05, "**",
      ifelse(p < 0.10, "*", "")
    )
  )

  paste0(
    formatC(
      valor,
      digits = 4,
      format = "f",
      decimal.mark = ","
    ),
    estrellas
  )
}

# Función para extraer los resultados

extraer_robustez04 <- function(modelo, nombre) {

  resultados <- coef(summary(modelo))

  if (inherits(modelo, "Sarlm")) {

    rho <- modelo$rho

    p_rho <- 2 * pnorm(
      -abs(rho / modelo$rho.se)
    )

    p_residual <- pchisq(
      modelo$LMtest,
      df = 1,
      lower.tail = FALSE
    )

  } else {

    fila_rho <- match(
      "rho",
      tolower(rownames(resultados))
    )

    rho <- resultados[fila_rho, 1]
    p_rho <- resultados[fila_rho, 4]

    p_residual <- pchisq(
      modelo$AK,
      df = 1,
      lower.tail = FALSE
    )
  }

  data.frame(
    Modelo = nombre,

    Escolaridad = formato_robustez(
      resultados["escolaridad_promedio", 1],
      resultados["escolaridad_promedio", 4]
    ),

    "Población 15-64" = formato_robustez(
      resultados["porcentaje_pob_activa", 1],
      resultados["porcentaje_pob_activa", 4]
    ),

    Distancia = formato_robustez(
      resultados["distancia_centro_km", 1],
      resultados["distancia_centro_km", 4]
    ),

    Rho = formato_robustez(rho, p_rho),

    "p residual" = formatC(
      p_residual,
      digits = 4,
      format = "f",
      decimal.mark = ","
    ),

    check.names = FALSE
  )
}

# Construir la tabla comparativa

tabla_04 <- do.call(
  rbind,
  lapply(
    names(modelos_tabla04),
    function(nombre) {

      extraer_robustez04(
        modelos_tabla04[[nombre]],
        nombre
      )
    }
  )
)

rownames(tabla_04) <- NULL

# Verificar los resultados

stopifnot(
  nrow(tabla_04) == 5,
  !anyNA(tabla_04)
)

print(tabla_04, row.names = FALSE)

# Guardar la tabla

write.csv2(
  tabla_04,
  "Resultados_Reproducidos/Tablas/Tabla_04_Robustez.csv",
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

# Figura 7. Coeficientes locales del modelo GWR ----

# Verificar la correspondencia entre comunas

indice_gwr <- match(
  base_espacial$comuna,
  base_gwr$comuna
)

stopifnot(
  !anyNA(indice_gwr),
  !anyDuplicated(indice_gwr),
  nrow(resultados_gwr) == nrow(base_gwr)
)

# Incorporar los coeficientes locales

base_espacial$beta_distancia_gwr <-
  resultados_gwr$distancia_centro_km[indice_gwr]

# Preparar la cartografía

base_gwr_figura <- sf::st_transform(
  base_espacial,
  32719
)

# Construir cinco intervalos de igual amplitud

cortes_gwr_figura <- seq(
  min(base_gwr_figura$beta_distancia_gwr),
  max(base_gwr_figura$beta_distancia_gwr),
  length.out = 6
)

clases_gwr_figura <- cut(
  base_gwr_figura$beta_distancia_gwr,
  breaks = cortes_gwr_figura,
  include.lowest = TRUE,
  labels = FALSE
)

# Definir la paleta de colores

colores_gwr_figura <- c(
  "#FFFFB2",
  "#FED976",
  "#FD8D3C",
  "#E31A1C",
  "#800026"
)

# Preparar las etiquetas de la leyenda

etiquetas_gwr_figura <- paste(
  formatC(
    head(cortes_gwr_figura, -1),
    digits = 4,
    format = "f",
    decimal.mark = ","
  ),
  formatC(
    tail(cortes_gwr_figura, -1),
    digits = 4,
    format = "f",
    decimal.mark = ","
  ),
  sep = " - "
)

# Guardar la figura a 300 DPI

png(
  "Resultados_Reproducidos/Mapas/Figura_07_GWR.png",
  width = 3000,
  height = 1800,
  res = 300,
  bg = "white"
)

layout(
  matrix(c(1, 2), nrow = 1),
  widths = c(3, 1.5)
)

par(
  mar = c(1, 1, 1, 1),
  oma = c(2, 0, 3, 0)
)

# Dibujar el mapa regional

plot(
  sf::st_geometry(base_gwr_figura),
  col = colores_gwr_figura[clases_gwr_figura],
  border = "gray70",
  lwd = 0.5,
  axes = FALSE,
  asp = 1,
  reset = FALSE
)

# Obtener los límites cartográficos

limites <- par("usr")

ancho <- limites[2] - limites[1]
alto <- limites[4] - limites[3]

# Norte de cuadrícula

xn <- limites[1] + ancho * 0.90
yn <- limites[3] + alto * 0.80

arrows(
  xn, yn,
  xn, yn + alto * 0.10,
  length = 0.10,
  lwd = 1.5
)

text(
  xn, yn + alto * 0.13,
  "N", font = 2
)

# Escala gráfica de 20 km

xe <- limites[1] + ancho * 0.06
ye <- limites[3] + alto * 0.06

segments(
  xe, ye,
  xe + 20000, ye,
  lwd = 2
)

text(
  xe + 10000,
  ye + alto * 0.04,
  "20 km",
  cex = 0.8
)

# Incorporar la leyenda

par(mar = c(0, 0, 0, 0))

plot.new()

legend(
  "center",
  legend = etiquetas_gwr_figura,
  fill = colores_gwr_figura,
  border = "gray70",
  title = "Coeficiente local",
  bty = "n",
  cex = 0.95
)

# Título general

mtext(
  "Coeficientes locales de la distancia al centro",
  side = 3,
  outer = TRUE,
  font = 2,
  line = 1,
  cex = 1.2
)

# Fuente de información

mtext(
  "Fuente: elaboración propia, Censo 2024 - INE.",
  side = 1,
  outer = TRUE,
  cex = 0.8
)

dev.off()

# Verificar la creación de la figura

file.exists(
  "Resultados_Reproducidos/Mapas/Figura_07_GWR.png"
)

# Ancho de banda seleccionado

print(bw_gwr)

# Ancho de banda respecto del total de observaciones

print(
  bw_gwr / nrow(base_gwr) * 100
)

# Indicadores de ajuste GWR

print(modelo_gwr$GW.diagnostic)

# AICc del modelo MCO

mco_gwr <- modelo_mco_base

k_mco <- attr(logLik(mco_gwr), "df")
n_mco <- nobs(mco_gwr)

AICc_mco <- AIC(mco_gwr) +
  2 * k_mco * (k_mco + 1) /
  (n_mco - k_mco - 1)

print(AICc_mco)

# Contraste de heterogeneidad espacial

print(
  as.data.frame(tabla_montecarlo_gwr)
)

# Resumen de los coeficientes locales

summary(
  resultados_gwr[, c(
    "escolaridad_promedio",
    "porcentaje_pob_activa",
    "distancia_centro_km"
  )]
)

# 11. Exportación y comprobación de resultados ----
# Exportar todas las tablas auxiliares para la revisión académica.
for (nombre_tabla in ls(pattern = "^tabla_")) {
  objeto_tabla <- get(nombre_tabla)
  if (is.data.frame(objeto_tabla)) {
    write.csv(objeto_tabla, file.path("Resultados_Reproducidos/Tablas", paste0(nombre_tabla, ".csv")),
              row.names = FALSE, fileEncoding = "UTF-8")
  }
}
# Diagnósticos instrumentales de primera etapa y ajuste GWR.
tabla_diagnostico_iv <- data.frame(
  Matriz = c("Queen", "Rook"),
  F_robusto = c(test_f_robusto_queen$F[2], test_f_robusto_rook$F[2]),
  R2_parcial = c(r2_parcial_queen, r2_parcial_rook))
write.csv(tabla_diagnostico_iv, "Resultados_Reproducidos/Tablas/Diagnostico_Instrumentos.csv", row.names = FALSE)
tabla_ajuste_gwr <- data.frame(Ancho_banda = bw_gwr, N = nrow(base_gwr),
  AICc_MCO = AICc_mco, AICc_GWR = modelo_gwr$GW.diagnostic$AICc,
  R2_GWR = modelo_gwr$GW.diagnostic$gw.R2, R2_ajustado_GWR = modelo_gwr$GW.diagnostic$gwR2.adj)
write.csv(tabla_ajuste_gwr, "Resultados_Reproducidos/Tablas/Ajuste_GWR.csv", row.names = FALSE)
# Exportar coeficientes completos (incluyendo errores estándar y valores p).
for (nombre_modelo in names(modelos_tabla04)) {
  m <- modelos_tabla04[[nombre_modelo]]
  co <- coef(summary(m))
  if (inherits(m, "Sarlm")) co <- agregar_parametro(co, "rho", m$rho, m$rho.se)
  write.csv(co, file.path("Resultados_Reproducidos/Tablas", paste0("Coef_", gsub("[^a-zA-Z0-9]+", "_", nombre_modelo), ".csv")))
}
# Guardar bases y modelos, sin incluir los microdatos Arrow en el respaldo.
saveRDS(base_espacial, "Resultados_Reproducidos/Base_Espacial_Definitiva.rds")
saveRDS(base_econometrica, "Resultados_Reproducidos/Base_Econometrica_Definitiva.rds")
saveRDS(list(modelos = modelos_finales, robustez = modelos_tabla04,
             S2SLS_Queen_WX = modelo_s2sls_queen_wx, S2SLS_Rook_WX = modelo_s2sls_rook_wx,
             GWR = modelo_gwr, impactos_queen = impactos_sar_queen,
             impactos_sim_queen = impactos_sar_sim, impactos_rook = impactos_sar_rook,
             impactos_sim_rook = impactos_sar_rook_sim,
             pesos_queen = pesos_queen, pesos_rook = pesos_rook, pesos_queen_2 = pesos_queen_2),
        "Resultados_Reproducidos/Modelos/Modelos_Investigacion.rds")
# Comparar con cifras publicadas en el borrador (tolerancias por redondeo).
# Son referencias de control, no valores usados para estimar los modelos.
control <- data.frame(
  Indicador = c("Comunas", "Media intensidad", "Moran Queen", "Moran Rook", "Rho SAR Queen", "AIC SAR Queen", "Impacto directo escolaridad", "Ancho de banda GWR", "AICc GWR"),
  Original = c(52, 420.08, .3689, .3662, .3933, 33.3505, .1648, 51, 37.7663),
  Reproducido = c(nrow(base_espacial), mean(base_espacial$intensidad_empleo),
    as.numeric(moran_global$estimate[1]), as.numeric(moran_rook$estimate[1]),
    modelo_sar_queen$rho, AIC(modelo_sar_queen), as.numeric(impactos_sar_queen$direct[1]),
    bw_gwr, modelo_gwr$GW.diagnostic$AICc),
  Tolerancia = c(0, .01, .0001, .0001, .0001, .002, .0001, 0, .002))
# Comprobar también los resultados de robustez y los contrastes locales.
control_adicional <- data.frame(
  Indicador = c("Moran Queen p permutaciones", "Moran Rook p permutaciones",
    "LISA significativos Holm", "G* significativos Holm", "G* Providencia p Holm",
    "Rho SAR Rook", "Rho SAR Queen hasta 2 orden", "Rho S2SLS Queen", "Rho S2SLS Rook",
    "AICc MCO", "GWR Monte Carlo distancia p"),
  Original = c(.002, .002, 2, 1, .0104, .3869, .1745, .5646, .5457, 37.7598, .001),
  Reproducido = c(tabla_moran_permutaciones$p_permutaciones,
    sum(base_espacial$cluster_lisa_holm != "No significativo"),
    sum(base_espacial$cluster_gstar_holm != "No significativo"),
    base_espacial$p_gstar_holm[toupper(trimws(base_espacial$nombre_comuna)) == "PROVIDENCIA"],
    modelo_sar_rook$rho, modelo_sar_queen_2$rho,
    coef(summary(modelo_s2sls_queen))[match("rho", tolower(rownames(coef(summary(modelo_s2sls_queen))))), 1],
    coef(summary(modelo_s2sls_rook))[match("rho", tolower(rownames(coef(summary(modelo_s2sls_rook))))), 1],
    AICc_mco, tabla_montecarlo_gwr$p_montecarlo[tabla_montecarlo_gwr$variable == "distancia_centro_km"]),
  Tolerancia = c(.000001, .000001, 0, 0, .0001, .0001, .0001, .0001, .0001, .002, .000001))
control <- rbind(control, control_adicional)
control$Coincide <- is.finite(control$Reproducido) &
  abs(control$Original - control$Reproducido) <= control$Tolerancia
write.csv(control, "Resultados_Reproducidos/Control_Reproducibilidad.csv", row.names = FALSE)
print(control, row.names = FALSE)
if (!all(control$Coincide)) warning("Algunas cifras difieren del informe; revisar insumos y versiones.")
# Confirmar que los archivos principales fueron generados.
archivos_finales <- c(
  "Tablas/Tabla_01_Descriptiva.csv", "Tablas/Tabla_02_Modelos.csv",
  "Tablas/Tabla_03_Impactos.csv", "Tablas/Tabla_04_Robustez.csv",
  "Mapas/Figura_01_Intensidad_Empleo.png", "Graficos/Figura_02_Moran.png",
  "Mapas/Figura_03_LISA.png", "Mapas/Figura_04_Getis_Ord.png",
  "Mapas/Figura_05_Residuos.png", "Mapas/Figura_06_Impactos_Escolaridad.png",
  "Mapas/Figura_07_GWR.png")
stopifnot(all(file.exists(file.path("Resultados_Reproducidos", archivos_finales))))
writeLines(capture.output(sessionInfo()), "Resultados_Reproducidos/Informacion_Sesion_R.txt")
message("Proceso finalizado. Revise Resultados_Reproducidos y Control_Reproducibilidad.csv.")
