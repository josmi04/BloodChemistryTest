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
| `analisis_pooled.ipynb` | **Análisis autoritativo** con pooling de Rubin (ver abajo) |
| `Diseños en R.ipynb` | Material de referencia sobre `agricolae` — no toca estos datos |

---

## Branch de trabajo: `analisis-pooling-rubin`

### Cambios realizados

**`limpieza.ipynb`** (edición quirúrgica, 2 celdas añadidas):

1. **Corrección de errores de captura** (antes del bloque MICE):
   - ID 31 (T12): `GLU=485` y `K+=17.33` son imposibles fisiológicamente → marcados `NA`, imputados por MICE.
   - ID 32 (T12): `P=20.1` es error de punto decimal → corregido a `2.01`.
   - *Verificado contra Excel crudo y rangos del panel.*

2. **Exportación del CSV largo**: `write.csv(datos_imputados_long, "Quimica_Imputado_long.csv")` — persiste las 100 imputaciones que ya se calculaban pero no se guardaban.

**`analisis_pooled.ipynb`** (notebook nuevo):

- Pooling D2 de Rubin (`miceadds::micombine.chisquare`) sobre ANOVA y Kruskal-Wallis para las 100 imputaciones.
- Análisis para 12 grupos (T1–T12) y 3 grupos (Control/AC/BC).
- Corrección por comparaciones múltiples: Benjamini-Hochberg (FDR) sobre las 15 variables.
- Verificación de supuestos: Shapiro-Wilk (residuos) y Levene-Brown-Forsythe, resumidos como % de las 100 imputaciones que rechazan.
- Post-hoc Dunn condicional (solo si KW-BH < 0.05).
- 15 gráficas de barras (T1–T12): media ± SE promediada sobre las 100 imputaciones, `n` anotado.

---

## Resultados

### Hallazgo principal

> **Ninguna variable muestra diferencias significativas entre tratamientos tras corrección FDR**, ni en los 12 grupos ni en los 3 grupos (Control/AC/BC).

La "significancia" observada en el análisis original (GLO p=0.013, A/G p=0.043 en `kruskal_abs.ipynb`) era artefacto de:
1. Uso de una sola imputación con outliers sin corregir (GLU=485, K+=17.33 inflaban varianza).
2. Sin corrección por comparaciones múltiples (16 pruebas simultáneas).

### Tabla resumen (3 grupos, pooled D2 + FDR)

| Variable | KW_p crudo | KW_p_BH |
|---|---|---|
| GLO | 0.031 | 0.433 |
| A/G | 0.090 | 0.433 |
| TP | 0.111 | 0.433 |
| AST | 0.115 | 0.433 |
| … resto | >0.17 | >0.53 |

### Supuestos del ANOVA

Shapiro-Wilk rechaza normalidad en 100% de las imputaciones para TP, ALB, A/G, GLU, AST, CK → **el ANOVA es inválido para esas variables**; Kruskal-Wallis es la prueba correcta. Levene no rechaza homocedasticidad en ninguna variable.

### Implicación experimental

El experimento **no tiene potencia suficiente** para detectar diferencias entre los 12 tratamientos con ~4 repeticiones por grupo. La agrupación en 3 categorías tampoco alcanza significancia tras corrección múltiple. Las gráficas de barras (ver `analisis_pooled.ipynb`) confirman que la variabilidad dentro de cada tratamiento es grande relativa a las diferencias entre medias.

---

## Cómo reproducir

```r
# 1. Ejecutar limpieza.ipynb (genera Quimica_Imputado.csv y Quimica_Imputado_long.csv)
# 2. Ejecutar analisis_pooled.ipynb
# Paquetes requeridos:
install.packages(c("readxl","dplyr","tidyr","ggplot2","mice","miceadds","dunn.test"))
```
