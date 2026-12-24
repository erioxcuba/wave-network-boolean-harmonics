# C9 — Auditoría independiente final de G8 (dirección frente a tamaño)

Escrito para: Erasmo y CG (cierre del mecanismo y retoma del manuscrito).
Alcance: rama `experiment/g8-direction-size`, commit final `a51e9ad`, protocolo congelado `5edcdd8`. Leída sin modificar. Sin entrenamientos nuevos. Todo es **continuo, extremos congelados, misma duración en ambas ramas, solo XOR**.
Archivos: `c9_g8_audit.py`, `c9_g8_audit_output.txt` (parte 2); `C9_pre_results_audit_claude.md`, `c9_pre_check.py` (parte 1, publicada antes de ver resultados, commit `8a8d4f0`).

## 0. Veredicto: CIERRE CONDICIONAL

- Se verifican de forma independiente la ejecución, el emparejamiento, la reconstrucción de los pasos híbridos, las cuencas y la reevaluación de la semilla 73129.
- **Establecido:** el tamaño por enlace de F, que depende del estado, aporta mucho más que su signo en este protocolo (+55 y +35 puntos frente a +22 y +2).
- **No establecido:** que LF y FF sean equivalentes, qué parte del tamaño es información de la tarea y cuál es ganancia genérica, y que esto valga fuera del protocolo.
- Condición del cierre: redactar el manuscrito con las afirmaciones de §6 y sin lenguaje de "dos contribuciones independientes". No propongo experimentos nuevos, porque no encuentro ninguna contradicción sustantiva.

## 1. Auditoría matemática

**Separación exacta (y ceros).** Con d_X = 1,5·tanh(10 g_X), se define LF = sign(d_L)·|d_F| y FL = sign(d_F)·|d_L|. En 100 instantáneas (156 000 enlaces) guardadas:
- El paso guardado coincide con el reconstruido desde d_L y d_F con error 0,0.
- d coincide con 1,5·tanh(10 g) con error 0,0.
- No hay ningún signo ni módulo que no coincida con el donante correspondiente.
- No hay pasos distintos de 0 con un donante nulo.
- Mis g_L y g_F, calculados con mis tablas continuas sin tocar el código de Gemini, tienen correlación ≥0,999999 con los guardados. La coincidencia de signo baja a 0,66 como mínimo en alguna instantánea, y la causa son enlaces con |g|≈0 donde la tabla numérica dP decide el signo (el mismo efecto que en C8).
- Caso especial: LF+FL = LL+FF cuando los signos coinciden y −(LL+FF) cuando discrepan (comprobado en la parte 1).
- Recorte: en las 100 instantáneas no hay recortes. El recorte a [14,178] va después del paso, y los bordes se alcanzan 0 veces según G8.
- La aserción `mag_err==0` de `g8_run.py` es casi tautológica, pero la repetí desde los NPZ con el resultado anterior.

**Por qué prestarse el tamaño de F no es multiplicar L por una tasa constante.**
- g_L = −r′·⟨δ⟩ y g_F = −r′·⟨δ/(D·D_t)⟩. El factor r′ es el mismo, y lo que cambia es el peso por ejemplo 1/(D·D_t).
- El cociente |g_F|/|g_L| = |⟨δ/(D D_t)⟩|/|⟨δ⟩| varía con el enlace y el estado, y puede ser <1 o ≫1 si ejemplos con signos opuestos se cancelan de forma distinta.
- Después hay un `tanh(10 g)`, que no es lineal.
- Medido en el paso 0 (estado común a las cuatro celdas, 7800 enlaces): el mejor factor constante es c=1,24, con R² = 0,205 de |d_F| ≈ c·|d_L|. El cociente |d_F|/|d_L| tiene percentiles 5/25/50/75/95 de 0,42 / 1,01 / 1,72 / 5,26 / 36,6. El 43 % de los enlaces está en el régimen casi lineal de tanh (|d_L|<0,1), con cociente mediano 5,9 frente a 1,2 en el resto.
- Por tanto el tamaño de F reordena qué enlaces se mueven mucho y cuáles poco. Contiene información sobre el estado y sobre el maestro. **No es una ganancia.** Que el cociente medio sea ≈1,8 en el paso 0 es una media de una distribución muy ancha.
- Un análisis de ganancia real (multiplicar L por un factor constante) sería un experimento distinto, y no lo propongo porque no hay contradicción que lo exija.

**¿Revisar la interpretación de la normalización no lineal y de la rectificación?**
- Sí, de forma acotada. La normalización 1/(D·D_t) actúa más a través de **cuánto** se mueve cada enlace que a través de **hacia dónde**: F−L en G7 mezclaba ambas, y G8 las separa parcialmente.
- La rectificación (A₂) ya estaba descartada como mecanismo separado en C7/C8, y G8 no la reabre.
- La explicación "los signos de L se equivocan en los enlaces donde los ejemplos discrepan" queda debilitada, no refutada. El desacuerdo de signo es el 18 % del paso 0, y con tamaño F el efecto de la dirección es +1,7 puntos (no significativo).

## 2. Auditoría numérica

| Comprobación | Resultado |
|---|---|
| Hashes previos (10 archivos, tras CRLF→LF) | todos coinciden |
| Código fuente congelado y final | sin diferencias en `g8_run.py`, `g6_reference.py`, `isonet/` ni el protocolo entre `5edcdd8` y `a51e9ad` |
| L0 y digesto del RNG por semilla | idénticos entre las 4 celdas |
| Estados del paso 0 (L, base, libre, enseñado, activo, gL, gF, dL, dF) | idénticos entre celdas |
| Ejemplos inactivos | \|libre−enseñado\| = 0,0 |
| Fronteras de cuenca y extremos | 1,8e-5 y 5,3e-5 frente a mis ceros y mπ/k_r |
| Cambios de cuenca con mis fronteras | LL 2196, LF 1836, FL 1848, FF 1603: **coincide exactamente con G8** |
| Cruces | 0 violaciones de paridad, 0 casos de cruces < \|Δcuenca\| |
| Distancia armónica con λ=2π/k_r | LL 0,02324, LF 0,00290, FL 0,00761, FF 0,00150 (G8: 0,02323, 0,00290, 0,00761, 0,00150) |

**Reevaluación independiente de la semilla 73129**, con mi integrador (`u += 0,5·dt·d`, dt=0,18, 1333 pasos, impedancias en L exacto, sin interpolación, mismo orden de sorteo):

| Celda | Perfectas (mías / G8) | Ensayos distintos |
|---|---|---|
| LL | 13/24 / 13/24 | 0/1536 |
| LF | 22/24 / 22/24 | 0/1536 |
| FL | 11/24 / 11/24 | 0/1536 |
| FF | 20/24 / 20/24 | 0/1536 |

Son 6144/6144 ensayos idénticos. Esto prueba que las longitudes guardadas dan esas puntuaciones con una implementación independiente (CG indica que su propia reevaluación usaba el evaluador heredado). No prueba que las longitudes las haya generado la regla declarada: eso lo apoyan los hashes, la reconstrucción exacta del paso, el error nativo de F y la coherencia de cruces.

## 3. Estadística (recomputada; red = unidad, semilla = bloque)

Perfectas: LL 41, LF 107, FL 67, FF 109 (de 120). Precisión media: 0,786, 0,976, 0,885, 0,979.

| Contraste primario | Solo-1º / solo-2º | p exacto | Holm (4) | Dif. (IC95 Newcombe) | Por semilla (pts) |
|---|---|---|---|---|---|
| FL−LL (dirección, tamaño L) | 45 / 19 | 1,6e-3 | 3,1e-3 | +21,7 (+8,9, +33,5) | −8,3; 41,7; 25,0; 16,7; 33,3 |
| FF−LF (dirección, tamaño F) | 12 / 10 | 0,83 | 0,83 | +1,7 (−6,2, +9,6) | −8,3; −4,2; 8,3; 0,0; 12,5 |
| LF−LL (tamaño, dirección L) | 73 / 7 | 5,8e-15 | 2,3e-14 | +55,0 (+43,1, +64,6) | 37,5; 75,0; 58,3; 45,8; 58,3 |
| FF−FL (tamaño, dirección F) | 47 / 5 | 1,3e-9 | 3,9e-9 | +35,0 (+24,6, +44,5) | 37,5; 29,2; 41,7; 29,2; 37,5 |

Coinciden con los de CG. Secundarios: FF−LL 70/2 (+56,7), LF−FL 48/8 (+33,3).

- **Consistencia:** el efecto de tamaño es positivo en 5/5 semillas, con ambos contrastes. El efecto de dirección con tamaño L es positivo en 4/5 (la semilla 73129 da −8,3), y con tamaño F es mixto.
- **Nivel de bloque:** con 5 semillas el p bilateral mínimo es 0,0625 (hace falta tenerlo en cuenta). Los McNemar tratan las redes como independientes, aunque comparten semilla y asentamiento por lotes.
- **Efectos principales (promedios sobre el otro factor):** dirección +11,7 puntos (IC t(4) −3,7 a +27,0, descriptivo), tamaño +45,0 (+36,3 a +53,7).
- **Interacción** FF−LF−FL+LL = −20,0 puntos (por semilla 0; −45,8; −16,7; −16,7; −20,8; IC t(4) −40,5 a +0,5). A nivel de red, 24 redes con Y>0, 48 con Y<0 y 48 con Y=0; p exacto de signos 6,3e-3 (exploratorio, fuera de las 4 comparaciones corregidas).
  - Interpretación honesta: la dirección ayuda mucho con tamaño L (+22) y casi nada con tamaño F (+2). Parte de eso es **techo**: LF ya está en 107/120, y en puntos porcentuales cualquier ventaja se comprime. Con cuatro celdas y dos factores no puedo separar interacción real de techo sin supuestos adicionales.
- **LF frente a FF:** diferencia +1,7 puntos, IC95 (−6,2, +9,6). Es compatible con 0, pero también con una ventaja de FF de ~10 puntos o de LF de ~6. **No hay equivalencia**, porque no hay margen prefijado.

## 4. Mis predicciones de la parte 1 (registradas antes de ver nada)

| # | Predicción | Resultado |
|---|---|---|
| P1 | FF ≥ 100/120 | **Acertada** (109) |
| P2 | LL entre 25 y 70/120 | **Acertada** (41) |
| P3 | LF−LL > 0 | **Acertada** (+55) |
| P4 | FL−LL > 0 | **Acertada** (+22) |
| P5 | LF−LL > FL−LL | **Acertada** (+55 frente a +22) |
| P6 | FF−FL y FF−LF significativos con Holm | **Fallida a medias:** FF−FL sí (3,9e-9), FF−LF no (0,83) |

Mi confianza en P3–P5 era baja (0,55–0,65) y descansaba solo en la ausencia de efecto del desacuerdo de signo en C8. Acertar no valida un mecanismo. P6 falló justo en la comparación que habría hecho de la dirección un efecto fuera de lo común.

## 5. Preguntas de CG

**1. ¿Qué hemos descubierto sobre por qué funciona la regla logarítmica?**
Que, con el protocolo probado, la mayor parte de la ventaja viaja con el tamaño por enlace y no con el signo. Poner el tamaño de F con el signo de L da 107/120, casi igual a FF (109/120). Poner el signo de F con el tamaño de L da 67/120, mejor que LL (41/120) pero lejos de FF. El tamaño no es un escalar: reparte el movimiento entre enlaces según el estado (§1).

**2. Qué conservar, corregir o abandonar.**
- *Conservar:* la geometría exacta (armónicos como mínimos, ceros de r como fronteras, identidad A = A₁+A₂, cancelación del término geométrico en F), que G8 no toca. La conclusión de C8 de que el logaritmo no es necesario (S funciona) también se mantiene.
- *Corregir:* el reparto A₁/A₂ como "dos mecanismos" ya estaba retirado. Decir "F gana porque corrige los signos de L" hay que sustituirlo por "F gana sobre todo por cómo reparte el tamaño de los pasos entre enlaces, con un pequeño aporte del signo cuando el tamaño es el de L".
- *Abandonar:* leer dirección y tamaño como aportaciones independientes y aditivas (hay interacción, aunque parte sea techo), y llamarlo "tasa de aprendizaje".

**3. ¿Se puede cerrar la investigación del mecanismo y retomar el manuscrito?**
Sí, de forma condicional (§6).

## 6. Qué establece G8, qué queda abierto y qué redactar

**Establece (dentro de este protocolo):**
- El tamaño de F aporta un efecto grande, en todas las semillas, tanto con signo L (+55) como con signo F (+35).
- El signo de F aporta un efecto moderado con tamaño L (+22, 4/5 semillas) y no detectable con tamaño F (+1,7, IC −6 a +10).
- Los resultados se reproducen con un integrador independiente en la semilla 73129 (6144/6144) y las cuencas coinciden exactamente.

**No establece:**
- Que LF y FF sean equivalentes.
- Que el tamaño sea información de la tarea. Podría ser, en parte, una redistribución genérica del movimiento que otra regla con perfil de tamaño parecido también daría.
- Que valga con otras ganancias, otras tareas, o con extremos vivos.
- Que sea implementable de forma autónoma y local: el experimento es una intervención analítica del paso numérico.

**Declaraciones para el manuscrito (límites):** modelo continuo con extremos congelados, misma duración en ambas ramas, 5 semillas × 24 redes, XOR, ganancia natural fija, tamaño posterior a tanh y previo al recorte, donantes calculados en el mismo estado dentro de cada celda (los estados divergen entre celdas, de modo que las comparaciones por celda incluyen la trayectoria). La actividad del maestro (LL 64 %, LF 40 %, FL 53 %, FF 34 %) es consecuencia y no intervención.

**No he recalculado** las cifras de movimiento medio realizado ni de fracción saturada de G8 (solo las instantáneas), ni los intervalos bootstrap de CG.
