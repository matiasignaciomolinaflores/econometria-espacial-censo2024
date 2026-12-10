# Concentración y dependencia espacial del empleo en la Región Metropolitana de Santiago

## Descripción de la investigación

Investigación académica desarrollada en el curso de Econometría Espacial, 2026.

**Autor:** Matías Ignacio Molina Flores.

**Profesores:** Cristián Escobedo Catalán y Christian Belmar Castro.

El objetivo es analizar la concentración territorial y la dependencia espacial de la intensidad del empleo en las 52 comunas de la Región Metropolitana de Santiago, utilizando información del Censo de Población y Vivienda 2024.

## Fuente de datos

Instituto Nacional de Estadísticas de Chile (INE).

https://censo2024.ine.gob.cl/

Archivos necesarios:

- personas_censo2024.parquet
- Cartografia_censo2024_R13.gpkg

Los microdatos originales no se incluyen en este repositorio y deben obtenerse desde la fuente oficial.

## Metodología

- Construcción de indicadores comunales.
- Matrices de contigüidad Queen y Rook.
- Índice de Moran global y local (LISA).
- Estadístico Getis-Ord G*.
- Modelos MCO, SAR, SEM y SDM.
- Estimación de impactos directos, indirectos y totales.
- Análisis de robustez mediante S2SLS.
- Contrastes de Hansen y Anderson-Rubin.
- Regresión geográficamente ponderada (GWR).
- Contrastes de heterogeneidad espacial.

## Software

R versión 4.5.2.

Paquetes utilizados:

- arrow
- dplyr
- sf
- spdep
- spatialreg
- car
- lmtest
- sandwich
- tibble
- sp
- GWmodel

## Instrucciones de reproducción

1. Descargar el archivo codigo_final.R.
2. Descargar los microdatos y la cartografía del Censo 2024.
3. Crear una carpeta denominada Datos dentro del directorio del proyecto.
4. Colocar ambos archivos de datos en dicha carpeta.
5. Instalar los paquetes necesarios.
6. Ejecutar el script desde una sesión nueva de R.

```r
install.packages(c(
  "arrow", "dplyr", "sf", "spdep",
  "spatialreg", "car", "lmtest",
  "sandwich", "tibble", "sp", "GWmodel"
))

source("codigo_final.R", encoding = "UTF-8")
```

## Resultados

El código genera automáticamente la carpeta Resultados_Reproducidos, que contiene:

- Tablas estadísticas y econométricas.
- Mapas cartográficos a 300 DPI.
- Gráficos de análisis espacial.
- Bases de datos comunales procesadas.
- Modelos econométricos estimados.
- Información de la sesión de R.
- Versiones de los paquetes utilizados.
- Control de reproducibilidad de los resultados.

El archivo Control_Reproducibilidad.csv permite comparar los principales resultados obtenidos con las cifras del informe académico.

## Alcance

Los resultados corresponden a un análisis transversal y deben interpretarse como asociaciones estadísticas, no como relaciones causales.

Repositorio elaborado con fines académicos.

Diciembre de 2026.
