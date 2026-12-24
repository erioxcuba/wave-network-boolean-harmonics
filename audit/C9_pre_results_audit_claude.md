# C9 — Parte 1 (antes de ver resultados): auditoría de G8 y predicciones registradas

Protocolo congelado `5edcdd8` (rama `experiment/g8-direction-size`). Aún no existen resultados de G8 ni los he visto. Esta parte se publica **antes** de ellos para que las predicciones tengan fecha. El script es `c9_pre_check.py` (salida en `c9_pre_check_output.txt`). Solo usa estados guardados de G7 y no entrena nada.

## 1. Definiciones de las cuatro celdas

Sea d_L = 1,5·tanh(10 g_L) y d_F = 1,5·tanh(10 g_F), calculadas sobre el mismo estado actual de cada red.

| Celda | Paso | Comentario |
|---|---|---|
| LL | d_L | regla L de G7 |
| LF | sign(d_L)·\|d_F\| | signo de L, tamaño de F |
| FL | sign(d_F)·\|d_L\| | signo de F, tamaño de L |
| FF | d_F | regla F de G7 |

Comprobado en `g8_run.py` y con un test numérico independiente (10⁶ pares, con ceros inyectados a propósito):
- **Signo y tamaño exactos.** Si ambos donantes son no nulos, el signo del híbrido coincide con el del donante de signo y su módulo es exactamente el del donante de tamaño (error 0,0).
- **Ceros.** Un donante de signo nulo da paso 0. Un donante de tamaño nulo también da paso 0. Es así en el código y en mi test. En G7 los pasos de estados con g=0 exacto (ejemplos inactivos en todos los ejemplos de la cuerda) serían el único origen práctico. En los 7800 enlaces del paso 0 de G7 no hay ningún cero en d_L ni en d_F.
- **Cota.** |paso| ≤ 1,5 en las cuatro celdas. Con tanh no se puede superar, así que la cota no es una verificación independiente.
- **Recorte.** El recorte a [14,178] se aplica después de formar el paso, como en G7. La fracción de pasos saturados (≥1,425) en el paso 0 de G7 es 0,000 para L y 0,002 para F. El recorte afecta al paso real solo en los topes.
- **Identidad.** En las entradas con ambos no nulos, LF+FL = LL+FF cuando los signos coinciden y −(LL+FF) cuando discrepan (error máx. 0,0). Los híbridos no son, por tanto, "mitades independientes" de las reglas puras.
- **Observación sobre `g8_run.py`.** Las aserciones `mag_err==0` y `sign_err==0` se construyen a partir del mismo `step`, así que son casi tautológicas. Las repetiré desde los NPZ guardados (`step`, `dL`, `dF`), que es lo que cuenta.

## 2. Estado de los donantes en G7 (referencia del paso 0, 7800 enlaces)

| Magnitud | Valor |
|---|---|
| Desacuerdo de signo (ambos no nulos) | 19,4 % |
| Media \|d_L\| | 0,226 |
| Media \|d_F\| | 0,407 (≈1,8×) |
| Correlación \|d_L\|–\|d_F\| | 0,61 |

El 19 % de enlaces con signo distinto significa que FL y LF difieren de LL y FF en esos enlaces. Que d_F sea de media 1,8 veces mayor significa que cualquier ventaja de LF puede deberse a un paso medio mayor y no a una forma más informativa.

## 3. Limitaciones de interpretar dirección y tamaño como contribuciones independientes

1. **El tamaño contiene información de estado.** |d_F| depende de δ, D y D_t. Su tamaño es grande donde el contraste es fiable y el denominador pequeño, y pequeño en caso contrario. Esto no es una ganancia que se pueda intercambiar sin consecuencias.
2. **El signo y el tamaño están correlacionados.** Los pasos grandes de una regla suelen coincidir con enlaces donde la otra regla también da paso grande (corr. 0,61). Cambiar el tamaño sin cambiar el signo es una intervención que el sistema físico nunca produciría.
3. **El experimento es de intercambio, no de ganancia.** LF no es "L con ganancia mayor": cada enlace recibe un tamaño distinto en cada estado. Tampoco hay forma de leerlo como tasa de aprendizaje.
4. **Estados divergentes.** Entre brazos, los estados divergen tras la primera actualización. Las comparaciones exactas solo valen en estados idénticos. Los efectos medidos después incluyen trayectoria, actividad del maestro y cruces de cuenca, que son consecuencias y no intervenciones.
5. **Interacción.** Un diseño 2×2 con dos celdas híbridas no separa aditividad de interacción si la ganancia de cada factor depende del otro. Un efecto principal es un promedio sobre el otro factor, no una propiedad de "la dirección" por sí sola.
6. **Sin atribución causal a la alineación con el gradiente de la tarea.** La energía continua con extremos congelados no garantiza que d_L o d_F sigan la dirección correcta de la tarea.
7. **Dependencia estadística.** Las redes de una semilla comparten asentamiento por lotes y la parada por tolerancia, con 5 semillas como bloques. El p exacto bilateral mínimo a nivel de bloque es 0,0625.

## 4. Predicciones registradas (confianza baja)

Base teórica débil. Me apoyo en C8: en G7, el desacuerdo de signo lineal frente a ponderado **no** explicó qué redes fallan en L (AUC 0,53–0,64), y F da pasos de media 1,8× mayores. Esto sugiere, sin probarlo, que el tamaño pesa más que el signo.

| # | Predicción | Prob. subjetiva |
|---|---|---|
| P1 | FF ≥ 100/120 perfectas | 0,85 |
| P2 | LL entre 25 y 70/120 (replicación de G7: 45/120) | 0,80 |
| P3 | Efecto de tamaño (LF−LL) > 0 | 0,65 |
| P4 | Efecto de dirección (FL−LL) > 0 | 0,55 |
| P5 | LF−LL > FL−LL (tamaño más consecuente que dirección) | 0,55 |
| P6 | Holm sobre los 4 contrastes primarios: FF−FL y FF−LF significativos | 0,60 |

**Me abstengo** de predecir la interacción: no tengo justificación teórica para su signo, y cualquier predicción sería una suposición. También me abstengo sobre el rango exacto de FL y LF.

Se considerarán falsadas P3–P5 si el resultado va en sentido contrario al anunciado, con independencia de la significación.

## 5. Después de los resultados

Haré lo pedido en las tareas 4–7 (protocolo, pareado, ramas inactivas, identidades híbridas, cruces de cuenca, reevaluación independiente de la semilla 73129 en las 4 celdas, contrastes con Holm, interacción y veredicto) en una segunda parte.
