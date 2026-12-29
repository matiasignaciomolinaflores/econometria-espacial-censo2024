# Concentración y dependencia espacial del empleo en la Región Metropolitana

Matías Ignacio Molina Flores. Econometría Espacial, 2026.

## Contenido
- `1_Trabajo/`: paper y presentación.
- `2_Codigo/`: scripts de R.
- `3_Datos/`: base de las 52 comunas (.rds, .csv y .gpkg).
- `4_Resultados/`: tablas, figuras y versiones de los paquetes.

## Cómo reproducir los resultados
1. Descargar el repositorio y abrir R (4.5.2) en su carpeta principal.
2. Ejecutar `source("2_Codigo/02_analisis.R", encoding = "UTF-8")`.

La base comunal ya está incluida. Los paquetes que falten se instalan solos.

## Cómo reconstruir la base (opcional)
1. Descargar los microdatos de personas y la cartografía de la Región
   Metropolitana del Censo 2024: https://censo2024.ine.gob.cl/
2. Guardar en `3_Datos/originales/` los archivos
   `personas_censo2024.parquet` y `Cartografia_censo2024_R13.gpkg`.
3. Ejecutar `source("2_Codigo/01_construir_base.R", encoding = "UTF-8")`.

## Variables principales
| Variable | Descripción |
|---|---|
| intensidad_empleo | Ocupados que trabajan en la comuna por cada 1.000 residentes |
| ln_intensidad_empleo | Logaritmo de la intensidad (variable dependiente) |
| escolaridad_promedio | Años de escolaridad, población de 25 años o más |
| porcentaje_pob_activa | Población de 15 a 64 años (%) |
| distancia_centro_km | Distancia al centroide de Santiago (km) |
| porcentaje_urbano | Población urbana (%) |
| ln_densidad_poblacional | Logaritmo de habitantes por km² |

## Fuente
Instituto Nacional de Estadísticas (2025). Censo de Población y Vivienda 2024.
