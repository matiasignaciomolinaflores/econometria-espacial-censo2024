# =============================================================================
# 01. CONSTRUCCIÓN DE LA BASE COMUNAL
# Concentración y dependencia espacial del empleo en la Región Metropolitana
# Matías Ignacio Molina Flores - Econometría Espacial, 2026
#
# Entrada: microdatos y cartografía del Censo 2024 (INE)
# Salida:  3_Datos/base_comunal (.rds, .csv y .gpkg), 52 comunas
# =============================================================================

# 0. PAQUETES Y RUTAS ---------------------------------------------------------

paquetes <- c("arrow", "dplyr", "sf")
faltan   <- setdiff(paquetes, rownames(installed.packages()))
if (length(faltan) > 0) install.packages(faltan)

library(arrow)
library(dplyr)
library(sf)

ruta_personas    <- "3_Datos/originales/personas_censo2024.parquet"
ruta_cartografia <- "3_Datos/originales/Cartografia_censo2024_R13.gpkg"
stopifnot(file.exists(ruta_personas), file.exists(ruta_cartografia))

dir.create("4_Resultados/tablas", recursive = TRUE, showWarnings = FALSE)

personas    <- open_dataset(ruta_personas)
personas_rm <- personas %>% filter(region == 13)


# 1. POBLACIÓN COMUNAL --------------------------------------------------------

poblacion <- personas_rm %>%
  count(comuna, name = "poblacion") %>%
  collect()


# 2. EMPLEO LOCALIZADO EN CADA COMUNA -----------------------------------------
# Ocupados de todo Chile, según la comuna donde trabajan.

codigos_comunas <- personas %>% distinct(comuna) %>% collect() %>% pull(comuna)
codigos_region  <- c(1:16, (1:16) * 1000)

destinos <- personas %>%
  filter(sit_fuerza_trabajo == 1) %>%
  count(region, comuna, p44_lug_trab, p44_lug_trab_esp, name = "ocupados") %>%
  collect() %>%
  mutate(calidad = case_when(
    p44_lug_trab == 4   ~ "Otro país",
    p44_lug_trab == 5   ~ "Varias comunas o países",
    p44_lug_trab == -99 ~ "No responde",
    p44_lug_trab_esp == -99 | is.na(p44_lug_trab_esp) ~ "Destino faltante",
    p44_lug_trab %in% 1:3 & p44_lug_trab_esp %in% codigos_region ~ "Solo región",
    p44_lug_trab %in% 1:2 & p44_lug_trab_esp %in% codigos_comunas &
      p44_lug_trab_esp != comuna ~ "Inconsistencia",
    p44_lug_trab == 3 & p44_lug_trab_esp == comuna ~ "Inconsistencia",
    p44_lug_trab %in% 1:3 & p44_lug_trab_esp %in% codigos_comunas ~ "Comuna válida",
    TRUE ~ "Otro código"
  ))

# Calidad del destino declarado por los ocupados residentes en la RM
calidad_destinos <- destinos %>%
  filter(region == 13) %>%
  count(p44_lug_trab, calidad, wt = ocupados, name = "personas") %>%
  mutate(porcentaje = round(personas / sum(personas) * 100, 2))
print(calidad_destinos, n = Inf)
write.csv2(calidad_destinos, "4_Resultados/tablas/A1_calidad_destinos.csv",
           row.names = FALSE, fileEncoding = "UTF-8")

empleo <- destinos %>%
  filter(calidad == "Comuna válida") %>%
  group_by(comuna = p44_lug_trab_esp) %>%
  summarise(empleo_localizado = sum(ocupados), .groups = "drop")


# 3. VARIABLES EXPLICATIVAS ---------------------------------------------------

# Escolaridad promedio, población de 25 años o más
escolaridad <- personas_rm %>%
  filter(edad_quinquenal >= 25, escolaridad %in% 0:24) %>%
  group_by(comuna) %>%
  summarise(escolaridad_promedio = mean(escolaridad)) %>%
  collect()

# Porcentaje de población de 15 a 64 años
demografia <- personas_rm %>%
  filter(edad_quinquenal %in% seq(0, 85, 5)) %>%
  group_by(comuna) %>%
  summarise(activa = sum(edad_quinquenal >= 15 & edad_quinquenal < 65),
            valida = n()) %>%
  collect() %>%
  transmute(comuna, porcentaje_pob_activa = activa / valida * 100)

# Porcentaje de población urbana
urbanizacion <- personas_rm %>%
  filter(area %in% c(1, 2)) %>%
  group_by(comuna) %>%
  summarise(urbana = sum(area == 1), valida = n()) %>%
  collect() %>%
  transmute(comuna, porcentaje_urbano = urbana / valida * 100)


# 4. UNIÓN CON LA CARTOGRAFÍA -------------------------------------------------

cartografia <- st_read(ruta_cartografia, layer = "Comunal_CPV24", quiet = TRUE) %>%
  transmute(comuna = as.integer(CUT), nombre_comuna = COMUNA) %>%
  arrange(comuna)
stopifnot(setequal(cartografia$comuna, poblacion$comuna),
          !anyDuplicated(cartografia$comuna))

base <- cartografia %>%
  left_join(poblacion,    by = "comuna") %>%
  left_join(empleo,       by = "comuna") %>%
  left_join(escolaridad,  by = "comuna") %>%
  left_join(demografia,   by = "comuna") %>%
  left_join(urbanizacion, by = "comuna") %>%
  st_transform(31979)                       # SIRGAS 2000 / UTM 19 Sur, en metros

# Variable dependiente: ocupados por cada 1.000 residentes, y su logaritmo
base$intensidad_empleo    <- base$empleo_localizado / base$poblacion * 1000
base$ln_intensidad_empleo <- log(base$intensidad_empleo)

# Densidad poblacional (habitantes por km2)
base$superficie_km2          <- as.numeric(st_area(base)) / 1e6
base$ln_densidad_poblacional <- log(base$poblacion / base$superficie_km2)

# Distancia entre centroides, a la comuna de Santiago (km)
centroides <- st_centroid(st_geometry(base))
base$distancia_centro_km <- as.numeric(
  st_distance(centroides, centroides[base$comuna == 13101])) / 1000


# 5. VERIFICACIÓN Y GUARDADO --------------------------------------------------

stopifnot(nrow(base) == 52,
          !is.unsorted(base$comuna),
          all(st_is_valid(base)),
          !anyNA(st_drop_geometry(base)),
          all(is.finite(base$ln_intensidad_empleo)))
cat("Población RM:", sum(base$poblacion), "\n")

saveRDS(base, "3_Datos/base_comunal.rds")
write.csv2(st_drop_geometry(base), "3_Datos/base_comunal.csv",
           row.names = FALSE, fileEncoding = "UTF-8")
st_write(base, "3_Datos/base_comunal.gpkg", delete_dsn = TRUE, quiet = TRUE)