# C13 — Auditoría independiente de G12a y evaluación del cierre científico

**Estado a 24 dic 2026: completa.**

| Punto pedido | Resultado |
|---|---|
| 1. Derivación, con la diferencia entre promediar todos los ejemplos o solo los activos | **Correcta.** Promediar solo los activos es la convención natural. El tamaño de A y de B depende de la convención; F no (§1) |
| 2. Reproducir las correcciones de G11 y los resultados de G12a sobre los estados guardados | **Reproducidas** con código propio (§2) |
| 3. Comparación geométrica con igual movimiento total por red | **Bien hecha y robusta.** Mide cuánto se afina cada cuerda dentro de su cuenca, no cuánto avanza XOR (§3) |
| 4. ¿Explican estos resultados la ventaja de F? Afinación frente a XOR | **Explican la afinación, no la capacidad de aprender XOR.** En 30 de las 35 redes de G11 que F resuelve y H no, la estructura final de H ya resolvería XOR con solo afinar (§4) |
| 5. ¿Hace falta una última comparación causal entre A y F? | **No es indispensable. Recomiendo cerrar y reformular**, sin afirmar que el término de covarianza causa la ventaja (§5) |

**Marcas:** [D] demostrado (álgebra exacta) · [N] comprobado sobre datos guardados · [PH] análisis post hoc · [H] hipótesis.

**Reglas de esta auditoría.**
- No he tocado el modelo, el manuscrito, `main` ni las ramas de experimentos.
- No he entrenado nada ni he integrado trayectorias de aprendizaje nuevas.
- No he ejecutado el código de G12a ni el de G11: lo he leído. Escribí mi propio código a partir de las fórmulas: tablas de la cuerda, correlaciones, las cuatro reglas, pasos, descomposición, igualación del movimiento y geometría.
- Sí he calculado la respuesta de redes congeladas, sin regla de aprendizaje. Lo uso para dos cosas: reproducir las evaluaciones de G11 y la proyección a los armónicos de §4. Es la misma evaluación que hace G11 (16 arranques × 4 patrones, criterio de 45°), con mi propio integrador.

**Datos e integridad.**
- Rama `audit/g12a-covariance`, commit `0435439`, que es un único commit sobre `main` (`adedb2c`). Carpeta `audit/g12a`.
- `SHA256SUMS`: 37 de 37 correctos. `SHA256_before`: 2 de 2.
  - Aviso práctico: en Windows con `core.autocrlf=true`, git cambia los finales de línea de los 17 archivos de texto al extraerlos, y sus hashes fallan. Extraídos sin conversión (`git -c core.autocrlf=false archive`), coinciden todos. Un `.gitattributes` con `-text` en la carpeta lo evitaría.
- Las copias de `g6_reference.py` e `isonet/` tienen los hashes que G11 registró en `calibration.json`.
- Los 5 archivos de G7-L de los que parte G11 tienen los mismos hashes que mi copia de G7 (`4c43f6d`). Las longitudes iniciales de G11 son idénticas a las finales de G7-L (diferencia 0).
- El protocolo y los resultados llegan en el mismo commit (24 dic 2026, 14:08, −0600). El repositorio no permite comprobar que el protocolo se fijó antes que los resultados. G12a no entrena y es determinista, así que esto solo afecta a la elección de las medidas geométricas.

## 0. Resumen y decisión

1. **Derivación correcta [D, N].**
   - La identidad F = A + B es exacta. La compruebo con otra fórmula de la covarianza (por pares de ejemplos): error 2·10⁻¹⁶.
   - La identidad necesita que el cambio de correlación sea exactamente 0 en los ejemplos sin maestro. Lo es, bit a bit.
   - Sus consecuencias sobre el signo necesitan además que todos los pesos sean positivos. Lo son en toda la tabla, no solo en los estados guardados.
   - Promediar solo los activos es la convención natural: F no usa los ejemplos inactivos, y la otra convención mete en A sus pesos para que B los cancele.
   - Es la identidad estadística elemental media(xy) = media(x)·media(y) + cov(x, y), la misma álgebra que la ecuación de Price. Es una descripción exacta, no dos fuerzas.
2. **Reproducción [N].**
   - Señales y pasos de G11 en las 16 instantáneas guardadas (4 reglas × 4 momentos): error ≤ 9·10⁻¹⁴ en la señal y ≤ 1,2·10⁻¹² en el paso.
   - Evaluaciones de G11 recalculadas: 45 redes perfectas al inicio y 59, 68, 80 y 110 al final, sin una sola decisión distinta en 5 × 7680 ensayos.
   - Todas las cifras de `G12a_RESULTADOS.md` y de `results.json` salen igual. Solo 7 recuentos difieren en una unidad. Corresponden a muy pocos enlaces (bastan 4) cuya señal está justo en la tolerancia de 10⁻¹².
3. **Comparación geométrica [N].**
   - Sale igual, es factible en las 1560 redes y no depende de cómo se mida el movimiento (suma de |paso|, suma de cuadrados o paso máximo: 13 de 13 colecciones en los tres casos).
   - Pero sus tres medidas (distancia al armónico, |r| y Q) son en la práctica una sola: cuánto se afina cada cuerda dentro de su cuenca actual. Las reparaciones y roturas de motivos son raras: entre 0 y 7 de 1920 motivos por colección.
   - [PH] A igual movimiento, la mayor parte de la ventaja de un paso de F viene de su **dirección**, en las cuerdas donde invierte la de L:
     - la dirección de F con los tamaños de A da entre el 65 % y el 76 % de la ventaja;
     - los tamaños de F con la dirección de L (la rama LF de G8 y G9) dan entre el 19 % y el 33 %;
     - en el estado común y en las colecciones de L, C y H.
   - En entrenamiento el reparto es el contrario. En G8, desde longitudes al azar:
     - LF (dirección de L, tamaños de F) afina casi como FF y acaba con 107 redes perfectas frente a 109;
     - FL (dirección de F, tamaños de L) se queda en 67.
   - Lo que pasa en un paso no dice qué importa a lo largo de la trayectoria.
4. **Afinación frente a XOR [N, PH].**
   - Si cada cuerda se lleva exactamente al armónico de su cuenca, 99 de las 120 redes iniciales de G11 resuelven XOR. Es la proyección de C10, red por red.
   - Al final de G11, las estructuras de cuencas resuelven XOR una vez afinadas en 106 (L), 110 (C), 104 (H) y 116 (F) redes. Redes perfectas reales: 59, 68, 80 y 110.
   - De las 35 redes que F resuelve y H no, 30 tienen una estructura final de H que ya resolvería XOR con solo afinar. Frente a C, 40 de 45; frente a L, 47 de 55.
   - **La ventaja de F en G11 es sobre todo terminar de afinar, no encontrar estructuras nuevas.** G11 no podía medir otra cosa: 99 de sus 120 redes de partida solo necesitaban afinarse.
5. **No hace falta otra prueba para cerrar.** Una comparación A frente a F desde G11-L mediría de nuevo afinación, y lo más probable es que A quedara cerca de H. Recomiendo cerrar y reformular con afirmaciones estrechas (§5). Si se quiere afirmar en el manuscrito que el término de covarianza es la causa, entonces sí haría falta una prueba causal, pero no esa.

## 1. Derivación: promediar todos los ejemplos o solo los activos

### 1.1 La identidad [D, N]
- Notación de G12a:
  - S = |a|² + |b|²;
  - c = 2 Re(a b̄)/S, la correlación normalizada de los extremos;
  - V = S·P(ℓ)·(1 + r(ℓ) c), con r = R/P real;
  - D = 1 + r c (estado libre D_s, estado con maestro D_t), δ = c_t − c_s y w = 1/(D_s D_t).
- Señales con los extremos congelados, como medias sobre los 4 ejemplos:
  - g_L = −r′·media₄(δ);
  - g_F = −r′·media₄(w δ).
- Con n ejemplos activos y p = n/4, si δ = 0 en los inactivos:
  - media₄(x δ) = p · media_act(x δ);
  - por tanto, F = −r′ p [media_act(w) · media_act(δ) + Cov_act(w, δ)] = A + B;
  - A = g_L · media_act(w) y B = −r′ p Cov_act(w, δ), con covarianza poblacional (divisor n).
- Es la identidad media(xy) = media(x)·media(y) + cov(x, y). Es la misma álgebra que la ecuación de Price (Price 1970). G12a no reclama novedad para ella y no la tiene. Su valor es descriptivo.

**Condiciones que hacen falta y su comprobación:**

| Condición | Por qué hace falta | Comprobación |
|---|---|---|
| δ = 0 exactamente en los ejemplos inactivos | Para que media₄ = p·media_act. El script de G12a divide la suma de los 4 δ entre n, así que lo da por hecho | **0 bit a bit** en las 16 instantáneas [N]. Lo garantiza el protocolo: con el maestro apagado, las dos ramas son idénticas bit a bit |
| w > 0 | Para que la inversión de signo exija conflicto y para que A conserve el signo de L | \|c\| ≤ 1 siempre, porque 2\|Re(a b̄)\| ≤ \|a\|² + \|b\|² [D]. \|r\| ≤ 0,98815 en los 6000 puntos de la tabla [N]; entre puntos también, porque P > 0 y el cociente interpolado queda entre los de los dos puntos [D]. Por tanto D ≥ 0,0118 en cualquier estado; en los estados guardados, D ≥ 0,0158 |
| Covarianza poblacional | Para que F = A + B sin un término de corrección | Recalculo B con la forma por pares, Cov = (1/2n²) Σᵢⱼ (wᵢ − wⱼ)(δᵢ − δⱼ): \|F − A − B\| ≤ 2,2·10⁻¹⁶ [N] |

**Consecuencias exactas [D, comprobadas N]:**
- Con un solo ejemplo activo, B = 0 y F = g_L·w₁: F es L con una ganancia propia en cada cuerda. Medido: \|B\| = 0 exacto.
- Si todos los δ activos de una cuerda tienen el mismo signo, Σ wᵢ δᵢ y Σ δᵢ también lo tienen, porque w > 0. Por tanto, **toda inversión de signo entre F y L exige conflicto**. Medido: 0 inversiones sin conflicto en las 13 colecciones.
- H = g_L/(1 − r²) coincide con F cuando cada ejemplo activo pasa de c = −1 a c = +1 o al revés. Entonces D_s D_t = 1 − r². Fuera de ese caso binario no coincide.

### 1.2 Qué cambia al promediar sobre los cuatro ejemplos [D, N]
- Con los cuatro: Aall = g_L·media₄(w) y Ball = F − Aall = −r′·Cov₄(w, δ).
- media₄(w) incluye los pesos de los ejemplos inactivos, w = 1/D², **que F nunca usa**. A y Aall son múltiplos positivos de g_L, así que solo cambia el tamaño de la parte media, no su dirección.

| Medida | ¿Depende de la convención? | Estado común: solo activos / los cuatro |
|---|---|---|
| F, g_L | no | — |
| Inversiones de signo de F respecto de L | no (salvo la tolerancia de 10⁻¹²) | 24,43 % / 24,44 % |
| Parte de \|F\| en cuerdas invertidas | no | 28,16 % / 28,16 % |
| Cuerdas con conflicto | no | 4823 de 7800 |
| Σ\|B\|/Σ\|F\| | **sí** | 1,316 / 1,494 (y 1,083 / 2,081 en F_199, con más inactivos) |
| cos(A, F) | **sí** | 0,311 / 0,266 |
| Geometría de A igualada (cambio medio de distancia, λ_d) | **sí** | −1,6·10⁻⁶ / +2,0·10⁻⁴ (F: −2,0·10⁻³) |

- **Conclusión.** La convención de solo activos es la correcta para describir F: sus dos partes usan solo lo que usa F. Con los cuatro ejemplos, B tiene que cancelar unos pesos que F ignora, y crece por ese motivo (hasta 2,08 veces Σ\|F\| en F_199).
- Aun así, ningún cociente ni coseno entre A y B mide la "importancia causal" de B. G12a ya lo dice.
- La descomposición tampoco es única por otro motivo: cualquier ganancia positiva sobre L define su propio resto, sea común (C, LM) o propia de cada cuerda (H, A, Aall). A es la que sale de sustituir el peso de cada ejemplo por el peso medio de la cuerda.

### 1.3 Una forma exacta más directa del cambio de dirección (mía) [D, N]
- Como 1/D_s − 1/D_t = r δ/(D_s D_t), se cumple w δ = (1/D_s − 1/D_t)/r. Por tanto:
  - g_F = −(r′/r)·media₄(1/D_s − 1/D_t);
  - g_L = −(r′/r)·media₄(D_t − D_s).
  - Comprobado: error relativo ≤ 8·10⁻¹² en el estado común.
- A primer orden, el cambio de \|r\| en un paso tiene el signo de −media₄(1/D_s − 1/D_t) con F y de −media₄(D_t − D_s) con L, porque r′²/\|r\| y la ganancia del paso son positivos. Por tanto:
  - **F sube \|r\|** (acerca la cuerda a su armónico) si media(1/D_t) > media(1/D_s);
  - **L, A y H suben \|r\|** si media(D_t) < media(D_s).
  - Comprobado sobre pasos pequeños (< 0,05) en cuerdas a más de 0,005 λ_d de su armónico: el criterio acierta el signo del cambio real de \|r\| en el 99,7–100 % de los casos.
- **Lectura.** D pequeño significa que la cuerda guarda poca energía para esos extremos. Las medias de 1/D las dominan los estados más cercanos a ese mínimo. Por eso, en una cuerda con conflicto:
  - F afina si el estado más cercano al mínimo de energía es uno con maestro, y desafina si es uno libre;
  - L compara medias aritméticas.
- Medido en el estado común: la dirección de F sube \|r\| en el **78 %** de las cuerdas con señal, y la de L (y A y H) en el **60 %**. En las 13 colecciones: 59–78 % frente a 50–60 %.
- Es la versión exacta de lo que describió C10 (el peso del estado con maestro favorece los empujones que afinan la cuerda) y del «ganador se lo lleva» que C7 propuso como hipótesis. Es una propiedad local de un paso, no un mecanismo demostrado de la trayectoria.

## 2. Reproducción de G11 y de G12a

### 2.1 Correcciones de G11 (señales y pasos) [N]
- Recalculé con mi código las señales g y los pasos realizados d = clip(ℓ + 1,5·tanh(10 g), 14, 178) − ℓ. Cubre las 16 instantáneas guardadas: las 4 reglas (L, C, H, F) en los pasos 0, 49, 99 y 199.
- G12a solo repite 13. El paso 0 de los archivos de C, H y F guarda la primera señal de cada regla, y también la compruebo.

| Comprobación | Resultado |
|---|---|
| Señal propia de cada regla frente a la guardada | error máximo 8,8·10⁻¹⁴. El error relativo llega a 3·10⁻⁶ solo porque hay señales de apenas 10⁻⁸ |
| Paso realizado frente al guardado | error máximo 1,2·10⁻¹² |
| Estado del paso 0 (longitudes, estados libre y con maestro, ejemplos activos) en los 4 archivos | idéntico bit a bit |
| α de C | 3,1526585310609425, el de `calibration.json` |

- La regla está definida con las pendientes de la tabla (`np.gradient` sobre 6000 puntos) y así la reproduzco.
- Frente a la pendiente exacta de la cuerda continua, la diferencia relativa mediana es del 0,5 %. Cerca de los armónicos, donde la pendiente tiende a 0, el percentil 99 llega al 340 %.

### 2.2 Resultados de G11 [N]
- **Evaluaciones recalculadas.** Integré las redes congeladas con mi código: Euler, dt = 0,18, 240 s, 16 arranques de la semilla 99 por lote, sin desafinado.
  - Inicio: 45 redes perfectas. Paso 200: 59 (L), 68 (C), 80 (H) y 110 (F).
  - **0 decisiones distintas** de las guardadas en cada uno de los 5 conjuntos de 7680 ensayos. Ángulos a ≤ 2,4·10⁻¹²°.
- **Resúmenes desde los arrays guardados:**
  - todos los campos enteros de `G11_results.json` coinciden: curvas 0/50/100/200, por semilla, arranques nuevos, rescates y pérdidas, cruces, cuencas cambiadas;
  - los campos reales coinciden a ≤ 1,1·10⁻¹⁶: exactitud media, distancia media, banda de 0,01, motivos favorables, movimiento acumulado, mediana del peor ángulo;
  - las discordancias y los p de McNemar exactos con Holm también coinciden: H−C 26/14 (p de Holm 0,081), H−F 5/35 (2,8·10⁻⁶), F−L 55/4 (5,1·10⁻¹²).
- **Un matiz sobre las distancias muy pequeñas.** El punto fijo de la regla tabulada no está exactamente en el armónico m·λ_d/2:
  - para m = 3 está a 6,28·10⁻⁷ λ_d, y para m = 2 a 8,84·10⁻⁷ λ_d;
  - el paso de la tabla es 7,6·10⁻⁴ λ_d;
  - la mediana final de F (6,28·10⁻⁷) y la de H (9,48·10⁻⁷) solo dicen que esas cuerdas están en el punto fijo de la regla tabulada;
  - por debajo de unos 10⁻⁵ λ_d, las diferencias reflejan las tablas, no la cuerda.

### 2.3 Resultados de G12a [N]

| Cifra de G12a | Mía |
|---|---|
| Redes con 0–4 ejemplos activos en el estado común | 7, 17, 40, 35, 21 |
| Inversiones entre A y F con las dos señales no nulas | 1761 de 7209 = 24,43 % |
| Parte de Σ\|F\| en esas cuerdas | 28,16 % |
| Cuerdas con δ activos de signos opuestos | 4823 de 7800 |
| Σ\|B\|/Σ\|F\| y cos(A, F) | 1,316 y 0,311 |
| Inversiones por n = 1/2/3/4 | 0 / 25,70 / 31,65 / 29,90 % |
| Con los cuatro ejemplos | 24,44 % y 1,494 |
| Movimiento medio igualado | 0,111376 por cuerda |
| Cambio medio de distancia: A / H / F | −1,565·10⁻⁶ / −1,147·10⁻⁴ / −1,989·10⁻³ λ_d |
| Cambio medio de \|r\|: A / H / F | −0,000773 / −0,000498 / +0,002514 |
| Q > 0: A / H / F | −0,002080 / −0,001272 / +0,005146 |
| Q < 0: A / H / F | +0,001481 / +0,003233 / −0,003521 |
| Reparaciones / roturas: A, H, F | 3/4, 5/7, 3/7 |
| F reduce más la distancia que A y que H | en 13 de 13 colecciones y en 64 de 65 comparaciones por colección y semilla, frente a cada una |

- Todo coincide.
  - Las medias de la geometría igualada coinciden a 7·10⁻¹⁵.
  - Los cocientes y cosenos de las 13 colecciones coinciden a 7·10⁻¹².
  - La igualación es factible en las 1560 redes, con error ≤ 2,1·10⁻¹⁴. La hago con otro método (Brent por red, no bisección).
- **Siete recuentos difieren en una unidad**, en L_199, C_199, H_99 y H_199. Corresponden a muy pocos enlaces, y bastan 4 para explicarlos:
  - los dos recuentos del desglose por número de activos repiten las diferencias de H_99 y H_199;
  - en C_199, un solo enlace puede cambiar a la vez las inversiones y los enlaces con señal.
  - Sin los valores por enlace de G12a no puedo decir si son 4 o 5.
- Son enlaces con \|F\| o \|A\| justo en la tolerancia de 10⁻¹²: en esas colecciones hay entre 189 y 495 enlaces con señal entre 10⁻¹³ y 10⁻¹¹. Son cuerdas paradas en el punto fijo de la tabla.
- La mayor diferencia en una proporción es de 0,012 puntos porcentuales, en C_199 con los cuatro ejemplos: 1356 de 6544 inversiones frente a 1355 de 6543.
- Para \|r\|, G12a solo afirma las 13 colecciones agregadas. Por colección y semilla, F sube más \|r\| que A en 63 de 65 casos y que H en 61 de 65.

## 3. La comparación geométrica con igual movimiento

### 3.1 Está bien hecha y es robusta [N]
- **Igualación.**
  - G12a escala A y H con un número positivo por red para que su movimiento total realizado (Σ\|paso\| tras tanh y límites) sea igual al de F.
  - Es un control matemático global, no una regla local, y G12a lo declara.
  - Cada paso realizado crece con la escala, así que la solución es única.
- **Sensibilidad a la medida del movimiento** [PH]. Igualando la suma de cuadrados o el paso máximo, F reduce más la distancia que A y que H en 13 de 13 colecciones en los dos casos. Estado común: A −2,4·10⁻⁶, H −1,1·10⁻⁴ y F −2,0·10⁻³ λ_d con la suma de cuadrados.
- **Sensibilidad a la convención** [PH]. Con Aall en lugar de A, la versión igualada aleja algo las cuerdas (+2,0·10⁻⁴ λ_d en el estado común), y F sigue muy por delante.

### 3.2 Qué miden en realidad las medidas geométricas [N, PH]
- **Distancia y \|r\| son casi la misma medida.** Entre dos ceros de r, \|r\| crece al acercarse al armónico. En las cuerdas a más de 0,005 λ_d de su armónico, "baja la distancia" equivale a "sube \|r\|" en el 98,5–100 % de los casos, en los 39 conjuntos de pasos.
  - Contando todas las cuerdas, el acuerdo baja al 55–84 % de las cuerdas, pero sigue en el 97,2–99,9 % del movimiento.
  - Los desacuerdos están casi encima del armónico. Ahí el máximo de \|r\| interpolado cae en un nodo de la tabla y se separa hasta 3,3·10⁻⁴ λ_d del armónico exacto.
  - En el estado común, con F: 1194 desacuerdos de 6990 cuerdas que se mueven, a una distancia mediana de 2,7·10⁻⁶ λ_d, y con solo el 0,9 % de la suma de \|cambio de distancia\|.
- **Q casi solo mide el cambio de módulo.**
  - En los motivos con Q > 0, el cambio de Q de F (+0,00515) es igual al que sale cambiando solo los módulos de r con los signos congelados (+0,00516).
  - En un paso, solo cambian de signo 12 cuerdas de 7800 con F, 9 con A y 16 con H.
  - Hay 77 motivos con Q < 0 de 1920. Las reparaciones y roturas (3/7, 3/4, 5/7) son demasiado pocas para comparar reglas.
- **El resultado negativo de Q no es general.** El cambio de los motivos Q < 0 con F es negativo en 9 de las 13 colecciones y positivo en 4: H_49, H_99, F_49 y F_199. En los dos casos refleja sobre todo que F sube \|r\|, sea correcto el motivo o no.
- **Conclusión.** Las tres medidas de G12a miden lo mismo: **cuánto se acerca cada cuerda al armónico de su cuenca actual**. No miden si esa cuenca es la buena para XOR.
  - C10 ya mostró que una medida de afinación de un paso no predice el aprendizaje: la regla R, solo rectificación, afina en un paso más que F (2,41° frente a 1,86°) y saca 0 de 120 en entrenamiento.

### 3.3 Dirección frente a tamaño dentro de la comparación [PH]
- Construí pasos híbridos con **el mismo movimiento total por red que F**, combinando la dirección de una regla con los tamaños de otra:
  - LM: L con una ganancia común, la rama LM de G9;
  - LF: dirección de L con los tamaños realizados de F, la rama LF de G8 y G9;
  - F_LM y F_A: dirección de F con los tamaños de LM o de A igualada.
- Parte de la reducción de distancia de F que consigue cada paso:

| Colecciones | LM | A | LF (dirección de L, tamaños de F) | F_LM (dirección de F, tamaños de L) | F_A |
|---|---|---|---|---|---|
| Estado común | 0,12 | 0,00 | 0,24 | 0,66 | 0,72 |
| Trayectorias L, C, H (9) | −0,03 a 0,14 | −0,06 a 0,01 | 0,19 a 0,33 | 0,55 a 0,65 | 0,65 a 0,76 |
| Trayectoria F (3) | 0,12 a 0,58 | −0,27 a 0,36 | 0,26 a 0,62 | 0,36 a 0,78 | 0,57 a 0,76 |

- **En un paso, la ventaja de F a igual movimiento es sobre todo de dirección.** Por clase de cuerda en el estado común (suma del cambio de distancia, en λ_d):

| Clase de cuerda | n | F | A igualada | H igualada |
|---|---|---|---|---|
| Sin conflicto | 2977 | −2,71 | −1,79 | −0,69 |
| Con conflicto, mismo signo que L | 3062 | −7,10 | −4,06 | −5,11 |
| Con conflicto, F invierte a L | 1761 | **−5,71** | **+5,84** | **+4,91** |

- A y H **alejan** de su armónico las cuerdas donde F invierte a L; F las acerca.
- F no reparte el movimiento de otra forma por distancias: en el estado común, el 41 % de su movimiento va a cuerdas a 0,02–0,05 λ_d, frente al 46 % de A. Lo que cambia es la dirección: F acerca al armónico el 73 % de las cuerdas que mueve (84 % del movimiento); A, el 58 % (50 %), y H, el 58 % (52 %).
- **Pero en entrenamiento el reparto es el contrario.** En G8, desde longitudes al azar y durante 500 pasos:
  - LF (dirección de L, tamaños de F) acaba con el 96,2 % de las cuerdas a menos de 0,01 λ_d, casi como FF (98,4 %). FL se queda en el 83,2 % y LL en el 63,6 %.
  - En redes perfectas, LF 107 y FF 109 (McNemar 12/10, p = 0,83). En G9, LF 211 de 240 y FF 231.
  - Lo que domina en un paso (la dirección) no es lo que domina a lo largo del entrenamiento (los tamaños). **La comparación de un paso no se puede leer como el mecanismo de la trayectoria.**

### 3.4 Limitaciones de la comparación
1. Es un solo paso desde estados congelados: no se recalcula el estado de la red ni cambia la compuerta del maestro.
2. La igualación usa un escalar global por red, no local. G12a lo declara.
3. Mide afinación dentro de la cuenca, no avance en la tarea (§3.2).
4. Q es un indicador geométrico. Las reparaciones y roturas son muy pocas para sacar conclusiones.
5. Los 1560 estados no son independientes: son 120 redes en 13 momentos, y las trayectorias comparten el estado inicial. Las 65 comparaciones por semilla tampoco son 65 réplicas. G12a lo dice.
6. Las distancias por debajo de unos 10⁻⁵ λ_d reflejan el punto fijo de la tabla (§2.2).
7. No separa dirección de tamaño. Mi §3.3 lo hace, pero es post hoc y de un solo paso.

## 4. ¿Explican estos resultados la ventaja de F? Afinación frente a XOR

### 4.1 Lo que sí explica G12a [N, PH]
- Por unidad de movimiento, F acerca las cuerdas al armónico de su cuenca mucho más que cualquier regla con la dirección de L (A, H, LM).
- La razón local tiene una forma exacta (§1.3): F sube \|r\| cuando la media de 1/D con maestro supera la de los estados libres; L, cuando la media de D con maestro es menor. En las cuerdas con conflicto los dos criterios pueden discrepar.
- En estos estados, la dirección de F sube \|r\| en el 78 % de las cuerdas con señal y la de L en el 60 %. En las cuerdas donde F invierte a L, F acerca las cuerdas a su armónico y A y H las alejan (§3.3).
- Eso explica bien por qué F **afina** mejor.

### 4.2 Lo que no explica [N]
- **Qué cuenca elige cada cuerda.** En un paso, F refuerza el signo que cada cuerda ya tiene, sea bueno o malo para XOR (§3.2).
- **La trayectoria.** En un paso manda la dirección, y en G8 mandan los tamaños (§3.3).
- **El aprendizaje desde cero.** Afinar sin elegir la estructura no aprende: R afina más que F en un paso y saca 0 de 120 (C10). Proyectar las longitudes iniciales al azar a sus armónicos da 0 redes perfectas (C10).

### 4.3 Separar afinación y estructura con una proyección congelada [N, PH]
- **Definiciones.**
  - La *estructura* de una red es en qué cuenca está cada cuerda, es decir, el signo de r y el armónico m.
  - *Afinar* es moverse dentro de la cuenca.
  - Si se lleva cada cuerda exactamente al armónico de su cuenca y la red resuelve XOR, su estructura **basta con afinar**.
  - Es un contrafactual congelado, no una regla: dice qué permite la estructura, no qué alcanzaría una regla.
- **Comprobación previa.** Para las 120 redes iniciales de G11, mi proyección coincide red por red con la del paquete de C10: 99 de 120 perfectas, +60 y −6 respecto a las 45 iniciales.

| Regla (G11, paso 200) | Redes perfectas | Estructura final que basta con afinar | Fallos con estructura suficiente | Fallos con estructura insuficiente | Perfectas cuya estructura no basta |
|---|---|---|---|---|---|
| L | 59 | 106 | 51 | 10 | 4 |
| C | 68 | 110 | 45 | 7 | 3 |
| H | 80 | 104 | 34 | 6 | 10 |
| F | 110 | 116 | 6 | 4 | 0 |

- **Por estructura inicial.** T son las 99 redes cuya estructura inicial basta con afinar; N, las 21 restantes:

| Regla | Perfectas en T (de 99) | Perfectas en N (de 21) | En N, perfectas que cambiaron alguna cuenca |
|---|---|---|---|
| L | 47 | 12 | 11 de 12 |
| C | 52 | 16 | 13 de 16 |
| H | 69 | 11 | 9 de 11 |
| F | 93 | 17 | 17 de 17 |

- **Diferencias emparejadas.** F gana a H en 35 redes y pierde en 5.
  - De esas 35, 30 tienen una estructura final de H que ya resolvería XOR con solo afinar.
  - Frente a C, 40 de 45; frente a L, 47 de 55.
  - Por tanto, de las redes que F resuelve y la otra regla no, entre el **85 % y el 89 %** acaban con la otra regla en una estructura que bastaba con afinar. La ventaja de F en G11 está sobre todo en terminar de afinar, no en la estructura.
- **Matices.**
  - H tiene 10 redes perfectas cuya estructura no basta. Funcionan gracias a cuerdas desafinadas que se compensan, como el estado "compensado" de L que describió C10. F no tiene ninguna.
  - En L, C y H, las redes perfectas y las fallidas cuya estructura basta están a distancias parecidas de los armónicos. Mediana por red de la distancia media: 1,1–1,5·10⁻² λ_d frente a 1,3–1,7·10⁻² λ_d. Lo que decide son unas pocas cuerdas, no la media. En F, las perfectas están a 4·10⁻⁴ λ_d.
  - Las cuerdas que L, C y H dejan lejos (> 0,01 λ_d) al final están algo enriquecidas en las cuerdas donde F invertía a L en el paso 0: 29–31 % frente al 22,6 % de base. El enriquecimiento es modesto, y la mayoría de las cuerdas lejanas son de otras clases.
- **Estructura nueva.** Las cuatro reglas mejoran algo la estructura (de 99 a 104–116). F es la que más, con +17 redes.
  - Entre las 21 redes que necesitaban cambiar de estructura, F resuelve 17, C 16, L 12 y H 11.
  - Son diferencias pequeñas sobre muy pocas redes, y no permiten afirmar que F aprenda mejor la estructura.

### 4.4 Lo mismo desde cero (G7 y G8) [N, PH]
Mismo análisis con las longitudes finales de G7 (L, F) y G8 (LL, FL, LF, FF), entrenadas desde longitudes al azar durante 500 pasos:

| Rama | Redes perfectas | Estructura que basta con afinar | Fallos con estructura suficiente | Cuerdas a menos de 0,01 λ_d |
|---|---|---|---|---|
| LL (G8) | 41 | 99 | 66 | 63,6 % |
| FL (G8) | 67 | 115 | 51 | 83,2 % |
| LF (G8) | 107 | 118 | 12 | 96,2 % |
| FF (G8) | 109 | 111 | 4 | 98,4 % |
| L (G7) | 45 | 99 | 60 | 64,6 % |
| F (G7) | 119 | 120 | 1 | 98,6 % |

- Mis recuentos coinciden con los que C10 imprimió para las mismas redes.
- **Desde cero sí hay una ventaja de estructura.** En G7, la estructura final de F basta en 120 redes y la de L en 99.
- **Pero la mayor parte de la diferencia sigue siendo afinación.**
  - F y L se separan en 74 redes perfectas (119 frente a 45).
  - Si se afinaran exactamente las redes finales de L, la diferencia bajaría a 20 (99 frente a 119).
  - En G8, LL y FF se separan en 68 redes, y las estructuras solo en 12 (99 frente a 111).
- Es la misma conclusión de C10: casi todas las redes de L y de F aciertan el signo de la salida, y la diferencia está en la precisión. Con la misma reserva: el estado final de L está compensado, y por eso no se puede decir que "a L solo le falta precisión".

### 4.5 Respuesta
- **Afinación.** G12a explica de forma razonable, y con álgebra exacta, por qué F afina mejor en un paso. Junto con la proyección, muestra que en G11 casi toda la ventaja de F en XOR estricto es afinación terminada.
- **Capacidad de aprender XOR.** Ni G11 ni G12a la miden: 99 de 120 redes de partida ya tenían una estructura suficiente, y solo 21 podían medir estructura.
- **Causalidad.** Ninguno de los dos demuestra que B (la covarianza) cause la ventaja. Lo que muestran es:
  - un reparto exacto;
  - una propiedad de un paso, cuyo reparto entre dirección y tamaño no coincide con el del entrenamiento;
  - una asociación entre afinar y acertar.

## 5. ¿Hace falta una última comparación causal entre A y F?

**Recomendación: no es indispensable. Cerrar la investigación y reformular el manuscrito.**

1. **Desde G11-L mediría afinación, no XOR.** 99 de las 120 redes de partida solo necesitan afinarse. Solo 21 redes dirían algo de estructura, demasiado pocas: en G11, F 17 y H 11 de 21.
2. **El resultado es bastante previsible.** A es L con una ganancia positiva por cuerda, como C, H y LM.
   - En el paso único de C10, el peso medio de F por cuerda daba lo mismo que 1/(1 − r²) (0,567° frente a 0,572°).
   - En G12a, A y H igualadas tampoco afinan (−1,6·10⁻⁶ y −1,1·10⁻⁴ λ_d).
   - Lo más probable es que A quedara cerca de H (80 de 120 en G11): una ganancia fallida más, sin mecanismo físico nuevo.
3. **A no es un mecanismo físico.** Es un componente estadístico de F. La versión igualada usa además un escalar global por red, que no es local. Que A falle diría "quitar la asociación entre pesos y ejemplos empeora", y eso ya lo indican:
   - G9: LF 211 de 240 frente a LM 143, LS 42 y LT 159;
   - C10: LF frente a la ganancia media por cuerda;
   - G11: H y C frente a F.
4. **La parte del entrenamiento que importa ya está probada.** G8 y G9 (este con protocolo congelado) compararon dirección y tamaño en entrenamiento. Los tamaños de F con la dirección de L dan casi todo el resultado de F: LF 107 frente a FF 109 en G8, y 211 frente a 231 en G9.

**Si aun así queréis afirmar algo causal sobre B**, la prueba útil sería otra:
- desde longitudes al azar, donde hay que aprender la estructura;
- con F, A sin igualar, A igualada (declarando que no es local) y LF como control positivo;
- con protocolo y análisis congelados como en G9;
- y, si se parte de estados entrenados, con el análisis por estratos T y N fijado de antemano.

No la recomiendo: abriría otra línea por una afirmación que el manuscrito no necesita.

**Propuesta para el manuscrito.**
- *Se puede afirmar:*
  - la identidad F = A + B, con solo los ejemplos activos, y que toda inversión de signo respecto de L exige conflicto entre ejemplos [D];
  - que en estos estados F invierte la dirección de L en el 24 % de las cuerdas con señal, que llevan el 28 % de la señal de F [N];
  - que, a igual movimiento, F afina las cuerdas hacia el armónico de su cuenca mucho más que L con cualquier ganancia por cuerda probada (común, 1/(1 − r²), peso medio), y que esto no depende de la medida del movimiento [N];
  - que ninguna ganancia simple sobre L probada en entrenamiento reproduce F, ni común (C, LM) ni de 1/(1 − r²) (H): G11 C 68, H 80 y F 110; G9 LM 143 y FF 231 [N];
  - que L con los tamaños de F (LF) se acerca mucho más: 107 frente a 109 en G8, y 211 frente a 231 en G9 [N; G9 con protocolo congelado];
  - que en la continuación G11 la ventaja de F es sobre todo terminar de afinar redes cuya estructura ya bastaba [N, PH].
- *No afirmar:*
  - que el término de covarianza causa la ventaja de F, ni que sea una fuerza física;
  - que F aprende XOR mejor en el sentido de elegir la estructura, a partir de G11 o G12a;
  - que la comparación de un paso explica la trayectoria;
  - equivalencias (F ≈ LF, H ≈ C) sin un margen fijado de antemano;
  - nada fuera de XOR, de estos parámetros y de derivadas con extremos congelados.

## 6. Qué está demostrado y qué no

| Afirmación | Estado |
|---|---|
| F = A + B con solo los activos; B = 0 con un activo; toda inversión exige conflicto | [D], comprobada [N] |
| Las dos condiciones se cumplen: δ = 0 en los inactivos y w > 0 | δ = 0 bit a bit [N]; w > 0 en cualquier estado [D, N] |
| Los tamaños de A y B dependen de la convención; F, las inversiones y la masa invertida no | [D, N] |
| F sube \|r\| si media(1/D_t) > media(1/D_s); L si media(D_t) < media(D_s) | [D] a primer orden; [N] 99,7–100 % en cuerdas a más de 0,005 λ_d del armónico |
| Señales, pasos y evaluaciones de G11 reproducidos | [N] |
| Cifras de G12a reproducidas | [N], salvo 7 recuentos en la tolerancia |
| F afina más que A y H a igual movimiento, con cualquier medida del movimiento | [N] 13/13 colecciones |
| En un paso, esa ventaja es sobre todo de dirección | [N, PH] |
| En G11, entre el 85 % y el 89 % de las redes que F gana a cada regla ya tenían una estructura que bastaba con afinar | [N, PH], contrafactual congelado |
| F elige mejores estructuras para XOR | **No demostrado** en G11 (21 redes) ni en G12a. Desde cero, en G7, sí llega a mejores estructuras (120 frente a 99 tras proyectar), pero es un contrafactual post hoc y no aísla qué parte de F lo produce (§4.4) |
| El término de covarianza causa la ventaja de F | **No demostrado** |
| La afinación causa el éxito en XOR estricto | **No demostrado.** Asociación fuerte en G11. Y afinar no basta para aprender desde cero: R afina más que F en un paso y saca 0 de 120 (C10) |
| Lo que domina en un paso domina en la trayectoria | **Contradicho** por G8: LF 107, FF 109, FL 67 |
| F sigue el gradiente medio sobre muestras | **Abierto** (C12) |

## 7. Observaciones sobre `G12a_RESULTADOS.md`
1. **Reproducción.** "Reproducción máxima ... 7.11e-15" se obtiene con el mismo código de G11 (`compute_g6_components`), así que es una repetición, no una comprobación independiente. La mía, con código propio, da 8,8·10⁻¹⁴ en la señal y 1,2·10⁻¹² en el paso.
2. **"su asociación diferencial con cada patrón se relaciona con un acercamiento mucho mayor a armónicos aún a igual movimiento".** Es correcto como descripción. Convendría añadir dos cosas:
   - en un paso, la mayor parte viene de la dirección, en las cuerdas donde F invierte a L;
   - en entrenamiento, G8 muestra lo contrario: LF afina casi como FF (96,2 % frente a 98,4 % de cuerdas a menos de 0,01 λ_d) y acaba con 107 redes perfectas frente a 109.
3. **Q.** "los motivos con Q<0 disminuyen en promedio" vale para el estado común, las seis colecciones de L y C, H_199 y F_99. No vale para H_49, H_99, F_49 ni F_199. Además, el cambio de Q es sobre todo el cambio de \|r\| (§3.2). Mejor decir: "F amplifica \|Q\| de los motivos que ya existen, sean favorables o no".
4. **Distancias.** Conviene decir que las medianas de 10⁻⁶ λ_d (H 9,48·10⁻⁷, F 6,28·10⁻⁷ en G11) son el punto fijo de la regla tabulada, no una precisión física.
5. **Protocolo.** El protocolo y los resultados llegan en el mismo commit. `SHA256_before` no prueba el orden temporal. Conviene decirlo, como en G11 ("sin certificación externa de tiempo").
6. **Propuesta final.** "único ensayo causal adicional: continuación emparejada A vs F ... desde G11-L inicial": desde ese punto de partida mediría afinación, porque 99 de 120 redes ya tienen una estructura suficiente (§5).
7. **Integridad en Windows.** Añadir un `.gitattributes` con `-text` en la carpeta, para que `sha256sum -c` funcione tras un checkout con `autocrlf`.
8. **Lo que está muy bien.**
   - El texto separa la identidad de la causa.
   - Declara el escalar global.
   - Informa del resultado negativo de Q.
   - Dice que 64/65 no son pruebas independientes.
   - No reclama nada sobre el gradiente.

## 8. Límites de esta auditoría
- Todo es sobre estados guardados de G11 y, en §4.4, de G7 y G8. No hay trayectorias nuevas.
- La proyección es un contrafactual congelado. "Basta con afinar" significa que llevar cada cuerda a su armónico, sin cambiar de cuenca, da una red perfecta. No significa que una regla llegaría allí, ni que el fallo sea solo de precisión: los estados están compensados (C10).
- §1.3, §3.2–3.3, §4.3–4.4 y la sensibilidad de §3.1 son análisis post hoc míos. Son descriptivos, sin inferencia.
- Con 5 lotes de 24 redes no hay generalización fuerte. Los recuentos por red no son muestras independientes.
- Solo XOR, el modelo continuo lineal, las tablas de 6000 puntos y derivadas con extremos congelados.
- **Errores míos corregidos durante la auditoría:**
  - La primera extracción de la rama convirtió los finales de línea y dio 17 hashes falsos. Lo resolví extrayendo sin conversión.
  - Al principio supuse que el paso 0 de cada archivo guardaba la señal de L. En realidad guarda la de cada regla, y ahora compruebo las 16 instantáneas.
  - Mi primera medida del acuerdo entre distancia y \|r\| y del criterio de primer orden incluía las cuerdas casi encima del armónico, donde dominan la curvatura y la tabla. Daba un 55–84 % y un 74–81 %. Ahora informo de las dos versiones y explico por qué difieren.

## 9. Archivos y reproducción

| Archivo | Qué hace | Tiempo |
|---|---|---|
| `c13_verify.py` → `c13_verify_output.txt` | Integridad, reglas y pasos de G11, descomposición, cifras de G12a, igualación y geometría, sensibilidad, análisis post hoc de §1.3 y §3, resúmenes de G11 y McNemar | ~3 s |
| `c13_eval.py` → `c13_eval_output.txt`, `c13_eval_summary.json` | Evaluación congelada: reproduce las evaluaciones de G11 y hace la proyección a armónicos de §4.3 y §4.4 | ~4 min |

- **Uso:**
  - `python -I -X utf8 c13_verify.py <audit/g12a> <carpeta con los 6xxxx_L.npz de G7>`;
  - `python -I -X utf8 c13_eval.py <audit/g12a> <compact.npz de audit/astra-g5-g8>`.
- **Entorno:** Python 3.12.4, NumPy 2.0.0rc2, SciPy 1.13.1.
- **Entradas:**
  - rama `audit/g12a-covariance` (`0435439`);
  - G7 `4c43f6d`, para comprobar el punto de partida de G11;
  - paquete de C10 (`audit/astra-g5-g8`, `compact.npz`), para comparar la proyección y para §4.4.

## Referencias
- C10 (rama `audit/claude-c10`): proyección a armónicos, medida de afinación de un paso, G8.
- C11 (rama `audit/claude-c11`): G9.
- C12 (rama `audit/claude-c12`): G10.
- G. R. Price (1970), *Selection and covariance*, Nature 227, 520–521, doi:10.1038/227520a0.
