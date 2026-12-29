# Concentración y dependencia espacial del empleo en la Región Metropolitana

Matías Ignacio Molina Flores. Econometría Espacial, 2026.

Análisis de la intensidad del empleo en las 52 comunas de la Región
Metropolitana de Santiago, con microdatos del Censo 2024 y modelos de
econometría espacial en R.

## Contenido
- `01_construir_base.R`: construye la base comunal desde el Censo 2024.
- `02_analisis.R`: genera las tablas, figuras y modelos.
- Trabajo de investigación.

Los datos y resultados se entregan por separado, en la carpeta del curso.

## Cómo reproducir los resultados
1. Crear una carpeta de proyecto con las subcarpetas `2_Codigo/` y
   `3_Datos/originales/`.
2. Guardar los dos scripts en `2_Codigo/`.
3. Descargar del Censo 2024 (https://censo2024.ine.gob.cl/) los microdatos de
   personas y la cartografía de la Región Metropolitana, y guardar en
   `3_Datos/originales/` los archivos `personas_censo2024.parquet` y
   `Cartografia_censo2024_R13.gpkg`.
4. Abrir R (4.5.2) en la carpeta del proyecto y ejecutar, en este orden:
   - `source("2_Codigo/01_construir_base.R", encoding = "UTF-8")`
   - `source("2_Codigo/02_analisis.R", encoding = "UTF-8")`

Los resultados se guardan en `4_Resultados/`, que se crea sola. Los paquetes
que falten se instalan automáticamente.

Si ya se cuenta con `3_Datos/base_comunal.rds`, basta con ejecutar el segundo
script.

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
