# BloodChemistryTest — Análisis de química sanguínea en pollos

Experimento que mide 15 parámetros sanguíneos en 47 pollos distribuidos en 12 tratamientos (T1–T12, ~4 rep/trat). Análisis en R.

---

## Archivos

| Archivo | Rol |
|---|---|
| `Quimica_Sanguinea.xlsx` | Datos crudos |
| `limpieza.ipynb` | Limpieza, corrección de outliers, imputación MICE ×100 |
| `Quimica_Imputado.csv` | Dataset completo (imputación #1, para notebooks didácticos) |
| `Quimica_Imputado_long.csv` | 100 imputaciones en formato largo (4 700 filas) |
| `anova.ipynb` | ANOVA paramétrico (1 imputación — baseline didáctico) |
| `kruskal.ipynb` | Kruskal-Wallis por permutación, 12 grupos (1 imputación) |
| `kruskal_abs.ipynb` | Kruskal-Wallis, 3 grupos Control/AC/BC (1 imputación) |
| `analisis_pooled.ipynb` | **Análisis autoritativo** con pooling de Rubin |
| `Diseños en R.ipynb` | Material de referencia sobre `agricolae` — no toca estos datos |

---

## Branch de trabajo: `analisis-pooling-rubin`

### Cambios realizados

**`limpieza.ipynb`** (2 celdas añadidas):

1. **Corrección de errores de captura** (antes del bloque MICE):
   - ID 31 (T12): `GLU=485` y `K+=17.33` son imposibles fisiológicamente → marcados `NA`, imputados por MICE.
   - ID 32 (T12): `P=20.1` es error de punto decimal → corregido a `2.01`.
2. **Exportación del CSV largo**: persiste las 100 imputaciones en `Quimica_Imputado_long.csv`.

**`analisis_pooled.ipynb`** (notebook nuevo):

- Pooling D2 de Rubin sobre ANOVA y Kruskal-Wallis para las 100 imputaciones.
- Análisis para 12 grupos (T1–T12) y 3 grupos (Control/AC/BC).
- Corrección FDR (Benjamini-Hochberg) sobre las 15 variables.
- Verificación de supuestos: Shapiro-Wilk y Levene-Brown-Forsythe.
- Post-hoc Dunn condicional (solo si KW-BH < 0.05).
- 15 gráficas de barras por tratamiento.

---

## Por qué se usa el pooling de Rubin

La imputación múltiple (MICE, `m=100`) genera 100 datasets completos para reflejar la **incertidumbre** sobre los valores faltantes. Analizar solo uno de ellos (como hacían los notebooks originales) subestima esa incertidumbre y produce intervalos y p-valores demasiado optimistas.

Las **reglas de combinación de Rubin (1987)** resuelven esto: estiman el parámetro de interés en cada uno de los `m` datasets y combinan los resultados ponderando la varianza *dentro* de las imputaciones (variabilidad muestral) y la varianza *entre* imputaciones (incertidumbre por los datos faltantes). Para estadísticos tipo χ² (como F de ANOVA y H de Kruskal-Wallis), el método equivalente es **D2** (`miceadds::micombine.chisquare`), que combina los estadísticos de las `m` réplicas y produce un único p-valor que refleja ambas fuentes de variabilidad. El resultado es más conservador y estadísticamente honesto que cualquier imputación individual.

---

## Resultados

### Hallazgo principal

> **Ninguna variable muestra diferencias significativas entre tratamientos tras corrección FDR**, ni en los 12 grupos ni en los 3 grupos (Control/AC/BC).

La "significancia" observada en el análisis original (GLO p=0.013, A/G p=0.043 en `kruskal_abs.ipynb`) era artefacto de:
1. Outliers sin corregir (GLU=485, K+=17.33) que inflaban la varianza de T12.
2. Una sola imputación, sin aprovechar la incertidumbre de las 100.
3. Ausencia de corrección por comparaciones múltiples (15 pruebas simultáneas).

### Tabla resumen — 3 grupos (Control / AC / BC), pooled D2 + FDR

| Variable | KW p crudo | KW p (BH) | ANOVA p crudo | ANOVA p (BH) |
|---|---|---|---|---|
| GLO | 0.031 | 0.433 | 0.024 | 0.357 |
| A/G | 0.090 | 0.433 | 0.235 | 0.705 |
| TP  | 0.111 | 0.433 | 0.095 | 0.512 |
| AST | 0.115 | 0.433 | 0.103 | 0.512 |
| Ca  | 0.177 | 0.531 | 0.168 | 0.631 |
| Resto (10 vars) | >0.28 | >0.70 | >0.32 | >0.73 |

### Supuestos del ANOVA

Shapiro-Wilk rechaza normalidad en 100% de las imputaciones para TP, ALB, A/G, GLU, AST, CK → **el ANOVA es inválido para esas variables**; Kruskal-Wallis es la prueba apropiada. Levene no rechaza homocedasticidad en ninguna variable.

### Implicación experimental

El experimento **no tiene potencia suficiente** para detectar diferencias entre los 12 tratamientos con ~4 repeticiones por grupo. La agrupación en 3 categorías tampoco alcanza significancia tras corrección múltiple. Las gráficas confirman que la variabilidad dentro de cada tratamiento es grande relativa a las diferencias entre medias — visible en las barras de error que se solapan entre tratamientos.

---

## Gráficas: media ±SE por tratamiento (T1–T12)

> Altura = media de cada tratamiento promediada sobre las 100 imputaciones. Barra de error = error estándar. `n` indica repeticiones por tratamiento.

### Proteínas

| TP (Proteína total) | ALB (Albúmina) |
|---|---|
| ![TP](docs/graficas/TP.png) | ![ALB](docs/graficas/ALB.png) |

| GLO (Globulina) | A/G (Cociente Albúmina/Globulina) |
|---|---|
| ![GLO](docs/graficas/GLO.png) | ![A/G](docs/graficas/A_G.png) |

### Metabolismo

| GLU (Glucosa) | UA (Ácido úrico) | TBA (Ácidos biliares) |
|---|---|---|
| ![GLU](docs/graficas/GLU.png) | ![UA](docs/graficas/UA.png) | ![TBA](docs/graficas/TBA.png) |

### Enzimas

| AST | CK |
|---|---|
| ![AST](docs/graficas/AST.png) | ![CK](docs/graficas/CK.png) |

### Electrolitos

| K+ | NA+ | NA+/K+ |
|---|---|---|
| ![K+](docs/graficas/K_.png) | ![NA+](docs/graficas/NA_.png) | ![NA+/K+](docs/graficas/NA__K_.png) |

| CL- | Ca | P |
|---|---|---|
| ![CL-](docs/graficas/CL_.png) | ![Ca](docs/graficas/Ca.png) | ![P](docs/graficas/P.png) |

---

## Cómo reproducir

```r
# Paquetes requeridos
install.packages(c("readxl","dplyr","tidyr","ggplot2","mice","miceadds","dunn.test"))

# 1. Ejecutar limpieza.ipynb  → genera Quimica_Imputado.csv y Quimica_Imputado_long.csv
# 2. Ejecutar analisis_pooled.ipynb
```
