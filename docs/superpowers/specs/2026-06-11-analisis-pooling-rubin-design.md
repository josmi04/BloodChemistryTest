# Diseño: análisis con imputación múltiple aprovechada (pooling de Rubin)

Fecha: 2026-06-11 · Branch: `analisis-pooling-rubin`

## Problema

El pipeline genera 100 imputaciones MICE pero solo exporta y analiza una. Además: outliers por
error de captura (ID 31, 32) contaminan imputación y tests; no se verifican supuestos del ANOVA;
no hay corrección por comparaciones múltiples (16 variables); no hay post-hoc tras Kruskal-Wallis
significativo.

## Flujo de datos

```
Quimica_Sanguinea.xlsx
  └─ limpieza.ipynb (edición mínima)
       1. Verificar ID 31/32 vs crudo → corregir error de dígito o NA
       2. MICE m=100 (ya existe) → persistir las 100
       ├─ Quimica_Imputado.csv        (imputación #1, se conserva igual)
       └─ Quimica_Imputado_long.csv   (NUEVO: 100×47 filas, con .imp/.id)
            └─ analisis_pooled.ipynb (NUEVO, autoritativo)

anova.ipynb / kruskal.ipynb / kruskal_abs.ipynb → SIN cambios (baseline didáctico de 1 imputación)
```

## Secciones

### 1. Arquitectura
- `Quimica_Imputado.csv` se conserva (imputación #1) para no romper los notebooks didácticos.
- Análisis riguroso vive solo en `analisis_pooled.ipynb`, que lee el CSV largo.
- `limpieza.ipynb` ya calcula `datos_imputados_long`; solo se añade persistirlo.

### 2. Outliers (limpieza.ipynb)
Antes de imputar: leer crudos de ID 31 y 32, contrastar con rangos del panel. Error de dígito
claro → corregir; ambiguo/no defendible → `NA` (lo imputa MICE). Registrar cambios en celda
markdown. Ocurre antes del bloque MICE.

### 3. Pooling de Rubin (analisis_pooled.ipynb)
- **ANOVA:** `aov(var ~ TX)` sobre las 100 imputaciones, combinar con `miceadds::mi.anova`.
  Se corre para 12 grupos y para 3 grupos (Control/AC/BC).
- **Kruskal-Wallis:** estadístico H por imputación (reusar `calculate_kw_stat()`), combinar con
  D2 (`mice::D2`/`pool.scalar`). Respaldo: distribución de los 100 p-valores por permutación,
  reportar % que cruza 0.05.

### 4. Supuestos, corrección múltiple, post-hoc
- **Supuestos:** Shapiro-Wilk (residuos) y Levene por variable, resumidos por % de rechazo.
- **Corrección múltiple:** Benjamini-Hochberg (FDR) sobre la familia de 16 p-valores pooled,
  por separado para ANOVA-12, ANOVA-3 y KW. Reportar p crudo y ajustado.
- **Post-hoc Dunn:** solo donde KW-3grupos sea significativo tras FDR. `FSA::dunnTest` con BH,
  por imputación, combinando por mediana de p por par.

### 5. Gráficas
16 gráficas de barras (una por variable): 12 barras (T1–T12), altura = media de repeticiones
(sobre dataset imputado), barra de error (SE), n por tratamiento anotado. Objetivo:
confirmar/descartar que el tamaño de muestra pequeño infla la variabilidad.

## Fuera de alcance
Tamaños de efecto / IC. Reescritura de los notebooks didácticos. Refactors no relacionados.

## Disciplina de implementación
Código bajo `/karpathy-guidelines`: cambios quirúrgicos, reusar funciones existentes
(`calculate_kw_stat`, `kw_simulado`, `reconstruir_derivadas`), sin sobreingeniería.
