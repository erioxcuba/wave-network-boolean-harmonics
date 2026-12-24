# C11 — Auditoría independiente de G9 (informe final)

**Estado a 24 dic 2026: completa.**

| Parte | Estado |
|---|---|
| C11.1 Auditoría matemática | Hecha (§1) |
| C11.2 Protocolo y código | Hecha (§2). Una discrepancia documental, sin efecto en los resultados |
| C11.3 Verificación numérica | Hecha (§3). Todo se reproduce |
| C11.4 Estadística | Hecha con código propio (§4). Todo se reproduce |
| C11.5 Veredicto | **CIERRE CONDICIONADO** (§5) |

**Marcas:** [D] demostrado (álgebra exacta o prueba asistida por ordenador) · [N] comprobado sobre datos guardados · [PH] análisis post hoc · [H] hipótesis causal.

**Reglas de esta auditoría.**
- No he tocado el modelo, el manuscrito, `main` ni las ramas de experimentos.
- No he entrenado nada ni he introducido variantes.
- No he ejecutado el código de CG: lo he leído. Las verificaciones usan mi integrador, mis tablas, mis fórmulas y mi estadística.
- Los datos de G9 vienen de la rama `experiment/g9-c11-audit` (commit `b980786`), carpeta `audit/g9-c11`. Comprobé los hashes de las partes y extraje los archivos en carpetas aparte.

## 0. Resumen y veredicto

**Veredicto: CIERRE CONDICIONADO.**
- G9 es válido y reproducible, y sus contrastes prefijados responden la pregunta.
- Con las reglas de interpretación congeladas, la respuesta es **apoyo parcial**. El peso por el estado con maestro solo ayuda junto con el peso por el estado libre.
- Las condiciones son documentales (§5.3). No hace falta ningún experimento nuevo.

**Validez (§2–§4).**
- El protocolo y el código se congelaron antes de los resultados: 15 de 15 hashes correctos, marcas de tiempo en orden y una sola pasada, sin repeticiones.
- El código hace lo que dice el protocolo.
- Reevalué las 2400 redes finales con mi integrador. Salen los mismos conteos de redes perfectas en las 10 condiciones, y con mis tablas cambian 0 de 153 600 decisiones.
- Reconstruí los pasos de la semilla 91009 (10 condiciones × 5 instantáneas) con un error de 1·10⁻¹¹ o menos. Regeneré los barajados de LSH y salen las mismas permutaciones.
- Recalculé la estadística con mi código: mismas celdas y mismos p. Los intervalos difieren en 2·10⁻¹² como mucho.
- **Discrepancia.** `G9_REPORT.md` dice que los archivos reducidos de las otras 90 ejecuciones guardan el historial de movimiento y los estados del paso 0. No los guardan; el README lo dice bien. No afecta a los resultados, pero la igualación paso a paso solo se puede comprobar directamente en la semilla 91009.

**Las cuatro preguntas (§5.2).** Diferencias en puntos porcentuales de redes perfectas, con 10 semillas × 24 redes.

1. **¿Explica el peso por el estado con maestro parte de la ventaja de F?** Solo en combinación con el peso por el estado libre.
   - Solo, 1/D_t apenas ayuda: LT − LM = +6,7 puntos, IC 95 % t [−1,8, +15,1], p de Holm 0,13.
   - Junto a 1/D_s es imprescindible: LF − LS = +70,4, en las 10 semillas, p de Holm 0,008.
   - La interacción es de +63,8 puntos.
2. **¿Importa la asociación entre cada peso y su ejemplo?** No hay evidencia de que importe, y la estimación apunta en contra.
   - Con los pesos barajados (LSH) salen 174 redes perfectas, frente a 159 con LT: LT − LSH = −6,3, IC t [−12,7, +0,2], p de Holm 0,086.
   - LSH baraja solo en parte (cambia el 74 % de los pesos activos) y solo prueba el peso 1/D_t, no el de F.
3. **¿Una regla más simple conserva los resultados de F?** No con las probadas.
   - T1 es local y usa 1/D_t con su propia dirección y tamaño. Mejora a L (+30,4), pero queda 28,8 puntos por debajo de FF.
   - LT queda 21,7 puntos por debajo de LF, y LM 28,3.
   - Ninguna supera el margen de no inferioridad de −10.
4. **¿Qué puede ir al artículo?** Que la ventaja de F no se explica por pesar con el estado con maestro. Requiere la normalización conjunta 1/(D_sD_t), que es la que sale de derivar el contraste de ln V. El mecanismo sigue abierto. Propongo un texto en §5.4, con sus limitaciones.

**Cómo leer G9.** En las ramas igualadas y en LF, la dirección de cada cuerda es siempre la de L. Los pesos solo deciden cómo se reparte el tamaño del paso entre cuerdas, con el mismo movimiento total por paso que F. Por tanto, G9 mide qué reparto de tamaños reproduce el de F, no qué dirección.

**Resumen de C11.1, la parte matemática (§1).**
1. **Las identidades de C10b son correctas [D].** Las 26 comprobaciones simbólicas (sympy) salen exactas.
2. **Qué significa exactamente ρ > 1 [D].**
   - **Álgebra pura.** Para cualquier peso positivo, la contribución de un ejemplo a la regla sube \|r\| si y solo si ρ > 1, es decir, D_t < D_s.
   - **Prueba asistida por ordenador.** En [14, 178], \|r\| tiene un solo máximo por cuenca, exactamente en ℓ_m = mπ/k. Lo certifiqué con aritmética de intervalos. Por tanto, "sube \|r\|" equivale a "acerca la longitud a ℓ_m".
3. **D no es la energía [D].** V = S·P·D, así que V_t/V_s = (S_t/S_s)/ρ.
   - D_t < D_s significa que el maestro pasa una **fracción** mayor de la intensidad al modo blando de la cuerda.
   - Eso no implica que baje V ni que el ángulo se acerque al preferido. Hay contraejemplos exactos.
4. **En los datos suelen ir juntas, pero no siempre [N, PH].** En los estados de LL de G8, entre los ejemplos en que el maestro baja D, V sube en el 14,5 % y el ángulo se aleja en el 9,9 %.
5. **Fe de erratas de C10b (§1.5).** La lectura "el maestro relaja la cuerda y la lleva a la relación de fase de su armónico" es imprecisa. La sustituyo por la formulación exacta.
6. **Conflictos (§1.8) [D].** Con pesos positivos, una regla ponderada solo cambia la dirección de L en una cuerda si al menos dos ejemplos activos la empujan en sentidos opuestos.

## 1. C11.1 — Auditoría matemática

Script: `c11_math_check.py` → `c11_math_check_output.txt`, `c11_math_summary.json`. Tarda unos 5 s. No importa nada del modelo ni de CG.

### 1.1 Comprobaciones

| | Qué | Cómo | Resultado |
|---|---|---|---|
| A1–A7 | Identidades de C10b: c_tD_s − c_sD_t = δ, ∂C_α/∂r, límite α → 0, Itakura–Saito y sus derivadas, intercambio, w_α = D_s⁻²ρ^(1−α), términos extra, A2 de G6, punto medio | sympy, exacto | 15/15 exactas |
| A8–A9 | D = 1 − \|r\| + 2\|r\|z; V = P(1+r)\|s\|² + P(1−r)\|d\|², con s = (a+b)/√2 y d = (a−b)/√2 | sympy | exactas |
| A10–A12 | g_L = −∂_ℓ⟨D_t − D_s⟩; g_F = −∂_ℓ⟨ln V_t − ln V_s⟩ con los extremos congelados; la regla de energía directa conserva el término de intensidad −P′⟨S_t − S_s⟩ | sympy, con P(ℓ) y r(ℓ) simbólicas | exactas |
| A13 | Efecto de una contribución sobre \|r\|: (d\|r\|/dℓ)·(−r′wδ) = −w r′² signo(r) δ | sympy | exacta |
| A14–A16 | Pesos de LT, LF y LR en función de ρ; T1 − F y T1 − L | sympy | exactas |
| B1 | I > 0 y \|r\| < 1 en [14, 178] | intervalos; Cauchy–Schwarz | sí |
| B2 | Ceros de r′: exactamente 9 en [14, 178], simples, cada uno en ℓ_m = mπ/k | aritmética de intervalos (mpmath, 30 dígitos), monotonía certificada; N(kℓ = mπ) = 0 simbólicamente | sí |
| B3 | Ceros de r (fronteras de cuenca): exactamente 9, simples | ídem | sí; coinciden con los de doble precisión a 4·10⁻¹⁰ |
| B4 | Armónicos y fronteras alternan; en los 19 tramos abiertos, signo(r r′) = −signo(ℓ − ℓ_m) y signo r = −(−1)^m | intervalos | sí |

**Qué añade B al C10b.** En C10b, signo(r r′) = −signo(ε) estaba comprobado en 400 000 puntos de una rejilla, lo que deja abierta la posibilidad de un cero entre dos puntos. Ahora está certificado: la aritmética de intervalos excluye ceros en todo el intervalo, no solo en los puntos.

**Límite.** El modelo usa tablas de 6000 puntos para r y r′, y su extremo se desplaza unos 10⁻⁶ λ0 respecto de ℓ_m (C10 §1.4). La equivalencia vale para las tablas salvo dentro de esa distancia de ℓ_m.

### 1.2 Lo que es exacto sobre ρ y el armónico [D]

1. **L es descenso sobre r·δ.** Por cada ejemplo, g_L contiene −∂_ℓ(rδ) = −r′δ (A10). Si el maestro bajó D (rδ < 0), bajarlo más exige subir \|r\|. Si lo subió (rδ > 0), exige bajar \|r\|.
2. **Lo mismo para cualquier peso positivo** (A13). Cada contribución −r′wδ sube \|r\| si y solo si rδ < 0, es decir, D_t < D_s o ρ > 1. Es álgebra y vale en cualquier longitud con r′ ≠ 0.
3. **"Sube \|r\|" equivale a "acerca ℓ a ℓ_m"** (B2–B4). Dentro de cada cuenca, \|r\| crece estrictamente hasta ℓ_m y decrece después.
4. **Por tanto:** ρ > 1 ⟺ la contribución de ese ejemplo acerca la longitud a ℓ_m. Las reglas con pesos positivos solo difieren en cuánto cuentan las contribuciones hacia dentro frente a las de fuera:
   - LS (1/D_s) no depende de δ dado el estado libre, así que no cambia esa proporción dentro de un mismo estado libre;
   - LT, LF y T1 (∝ ρ) favorecen las de dentro;
   - LR (∝ 1/ρ) favorece las de fuera;
   - LI se queda solo con las de dentro. Por eso **g_LI, cuando no es 0, apunta siempre hacia ℓ_m**.
5. **"Hacia el armónico" se refiere a la longitud.** No se refiere a lo que hace el maestro con los osciladores (§1.3). La caída de fase del Control A de C10 (arg B(ℓ)/B(ℓ_m)) es una propiedad de la longitud, no del estado de los osciladores.

### 1.3 V frente a D, y D frente al ángulo [D]

- **Energía.** V = S·P·D (C10 §1.1), con S = \|a\|² + \|b\|² la intensidad de los extremos. P solo depende de ℓ, así que es igual en las dos fases. Por tanto V_t/V_s = (S_t/S_s)/ρ:
  - D baja y V sube ⟺ 1 < ρ < S_t/S_s;
  - D sube y V baja ⟺ S_t/S_s < ρ < 1.
- **Lectura modal (A9).** La matriz de energía [[P, R], [R, P]] tiene dos modos propios: (a+b)/√2, con rigidez P(1+r), y (a−b)/√2, con rigidez P(1−r).
  - En la cuenca m, el modo blando, de rigidez P(1−\|r\|), es el de fase igual si m es par y el de fase opuesta si m es impar.
  - D = (1−\|r\|)(1−z) + (1+\|r\|)z, con z la fracción de intensidad en el modo rígido. Es exactamente la "fracción en el modo tenso" de C10 §1.3.
  - D_t < D_s ⟺ z_t < z_s: el maestro pasa una **fracción** mayor de la intensidad al modo blando.
- **Ángulo.** c = A·cos Δφ, con A = 2\|a\|\|b\|/S ∈ (0, 1] y A = 1 solo si \|a\| = \|b\|.
  - El cambio de νc se separa exactamente en una parte de ángulo, Ā·ν Δcos Δφ, y una de equilibrio de amplitudes, ν(cos Δφ)‾·ΔA.
  - νc puede subir, y D bajar, aunque el ángulo se aleje de la relación preferida, si las amplitudes se igualan. Y al revés.
- **Contraejemplos exactos** (cuerda en ℓ_2 − 0,3, r = −0,953, ν = +1, relación preferida 0°):

| Caso | D_s → D_t | ρ | V_t/V_s | Desviación angular | A_s → A_t |
|---|---|---|---|---|---|
| D baja, V sube | 0,175 → 0,137 | 1,28 | 1,12 | 30° → 25° | 1 → 1 |
| D sube, V baja | 0,137 → 0,175 | 0,78 | 0,82 | 25° → 30° | 1 → 1 |
| D baja, el ángulo se aleja | 0,249 → 0,220 | 1,14 | 1,41 | 10° → 35° | 0,80 → 1 |
| D sube, el ángulo se acerca | 0,175 → 0,353 | 0,50 | 1,17 | 30° → 10° | 1 → 0,69 |

- **Ninguna condición de G9 usa S ni V.** Todas usan solo c, r y r′. Cuando se habla de "energía" en estas reglas, se habla de D.
- **F sí es exactamente el gradiente del contraste ⟨ln V_t − ln V_s⟩** con los extremos congelados (A11), porque S y P se cancelan al derivar respecto de ℓ. Pero el **valor** de ese contraste incluye ⟨ln S_t/S_s⟩, y el signo de D_t − D_s dice algo sobre D, no sobre V.

### 1.4 Qué pasa en los datos guardados [N, PH]

Ejemplos con maestro activo (δ ≠ 0) en los estados guardados en las it 49, 99, 199 y 499 de las 120 redes de cada rama. Las de G7 dan casi lo mismo (salida del script).

| Estados | Cuerdas | D_t < D_s | V sube aunque D baja | Ángulo se aleja aunque D baja | Ángulo se acerca aunque D sube | Domina el equilibrio de amplitudes (pesado por \|Δ(νc)\|) | S_t/S_s (p10/p50/p90) |
|---|---|---|---|---|---|---|---|
| G8 LL | todas | 55,2 % | 14,5 % | 9,9 % | 8,7 % | 8,9 % | 0,96 / 1,05 / 1,65 |
| G8 LL | entrada m = 2 | 52,1 % | 7,6 % | 6,9 % | 9,2 % | 1,8 % | 0,95 / 1,03 / 1,10 |
| G8 LL | oculta → salida | 63,3 % | 26,2 % | 20,9 % | 4,6 % | 18,3 % | 1,31 / 1,59 / 2,07 |
| G8 FF | todas | 56,3 % | 11,8 % | 15,4 % | 19,7 % | 20,0 % | 0,96 / 1,06 / 1,74 |
| G8 FF | entrada m = 2 | 51,9 % | 6,3 % | 15,5 % | 24,0 % | 6,4 % | 0,95 / 1,04 / 1,09 |
| G8 FF | oculta → salida | 67,7 % | 19,8 % | 23,3 % | 4,2 % | 33,8 % | 1,38 / 1,67 / 2,15 |

**Lectura.**
- En las cuerdas de entrada m = 2 de LL, que es donde C10 situó la ventaja de F, entre los ejemplos en que D baja, V también baja en el 92 % y el ángulo se acerca en el 93 %. El cambio lo lleva sobre todo el ángulo.
- Es una regularidad de estos estados, no una identidad. Falla bastante más en las cuerdas de salida, donde el maestro actúa directamente y S crece entre un 30 % y un 110 % (p10–p90), y en los estados de FF.
- Por tanto, la frase "el maestro acerca los extremos a la relación de fase del armónico" se puede usar como **descripción aproximada de las cuerdas de entrada**, con cifras, pero no como equivalencia.

### 1.5 Fe de erratas de C10b

| Dónde | Decía | Debe decir |
|---|---|---|
| §0.6 y §5.2 | "ρ > 1 significa que el maestro relaja la cuerda. Lleva sus extremos hacia la relación de fase de su armónico" | "ρ > 1 significa que, con maestro, una fracción mayor de la intensidad de los extremos está en el modo blando de la cuerda (rigidez P(1−\|r\|)), y que la contribución de ese ejemplo sube \|r\|, es decir, acerca la longitud a ℓ_m [D]. No implica que baje la energía total V, que depende también de S_t/S_s, ni que la diferencia de fase de los osciladores se acerque a 0° o 180°, porque c mezcla ángulo y equilibrio de amplitudes [D]. En las cuerdas de entrada de LL, entre los ejemplos en que D baja, V baja en el 92 % y el ángulo se acerca en el 93 % [N]" |
| §5.3–5.4 | "F y T escuchan más al maestro cuando este relaja la cuerda"; "acerca la cuerda a su propia resonancia" | "F y T pesan más los ejemplos en que el maestro baja D, que son exactamente aquellos cuya contribución acerca la longitud al armónico" |
| §0.3 | "su empujón la lleva hacia su armónico" | precisar: "la contribución de ese ejemplo **a la longitud** apunta hacia ℓ_m" |
| §2.5 y §3.1 | signo(r r′) = −signo(ε) "comprobado en 400 000 puntos" | ahora certificado con aritmética de intervalos (§1.1, B2–B4) |
| G9_design_draft §1, H_T(3) | "los empujones que bajan la energía de la cuerda" | "los empujones que bajan D (cuya contribución sube \|r\|)" |

Las cifras de C10b no cambian. Solo cambia la interpretación física.

### 1.6 Fórmulas de las 10 condiciones y propiedades que importan para leerlas

Notación de C10b. **Contrastado con el protocolo congelado y con `g9_run.py` (§2):**
- Las ramas igualadas usan la dirección de L, signo(d_L), y el tamaño s_j = mín(tope_j, 1,5·tanh(K·10\|g_w,j\|)). El tope es mín(1,5, distancia al límite en ese sentido). K es común a toda la red.
- K iguala el movimiento **realizado**, después del recorte, al de LF: Σ_j \|clip(ℓ_j + s_j) − ℓ_j\| = Σ_j \|clip(ℓ_j + signo(d_L,j)·\|d_F,j\|) − ℓ_j\|.
- LS y LT usan 1/D_s y 1/D_t, no sus cuadrados.
- LSH baraja 1/D_t por cuerda, solo entre los ejemplos activos.

| Cond. | Dirección | Tamaño | Peso w por ejemplo | En función de ρ (dado el estado libre) | Propiedad exacta o estructural |
|---|---|---|---|---|---|
| LL | L | natural | 1 | — | ancla; reproduce G8 |
| FF | F | natural | 1/(D_sD_t) | ρ/D_s² | ancla |
| LM | L | igualado | 1 | — | es L con ganancia común; mismo orden de tamaños |
| LS | L | igualado | 1/D_s | — | no cambia, dentro de un estado libre, la proporción dentro/fuera |
| LT | L | igualado | 1/D_t | ρ/D_s | favorece las contribuciones hacia ℓ_m |
| LF | L | \|d_F\| | 1/(D_sD_t) | ρ/D_s² | es la rama igualada de w_F con K = 1 (\|K − 1\| ≤ 4·10⁻¹⁶ en G8, E1) |
| LR | L | igualado | D_t | D_s/ρ | favorece las de fuera |
| LSH | L | igualado | 1/D_t barajado entre activos | — | idéntica a LT si hay ≤ 1 ejemplo activo (E2) |
| LI | L | igualado | 1[D_t < D_s] | 1[ρ > 1] | g_LI ≠ 0 apunta siempre hacia ℓ_m; tamaño 0 en las cuerdas sin empujón hacia dentro (E3) |
| T1 | la suya | natural | 1/D_t | ρ/D_s | (a,b) = (0,1), fuera de la familia α; T1 − F = −r r′⟨c_sδ/(D_sD_t)⟩ y T1 − L = r r′⟨c_tδ/D_t⟩ no tienen signo fijo (A15–A16) |

**Propiedades estructurales medidas en los estados de G8** [N] (Parte E; sin métricas de rendimiento):

| | Estados de LL | Estados de FF |
|---|---|---|
| Pasos de red con 0/1/2/3/4 ejemplos activos | 12 / 61 / 142 / 181 / 84 | 74 / 175 / 142 / 78 / 11 |
| LSH idéntica a LT (1 activo), entre los pasos con algún activo | 13 % | 43 % |
| Ejemplos activos que conservan su propio peso con barajado uniforme por cuerda (esperado) | 38 % | 55 % |
| Cuerdas con d_L ≠ 0 que LI deja quietas | 12 % | 24 % |
| Redes con objetivo de igualación inalcanzable (LI, LT) | 0 % | 0 % |
| Distancia mínima de una longitud guardada a 14 o 178 | 8,0 | 3,8 |

**Consecuencias para interpretar G9:**
1. **LSH es un control parcial.** Si baraja por cuerda entre los activos, en estados como los de G8 deja entre el 38 % y el 55 % de los pesos en su sitio. Además, el número de activos baja durante el entrenamiento, así que el barajado pierde fuerza al final. El control es asimétrico:
   - LT > LSH sería evidencia de que la asociación importa;
   - LT ≈ LSH no probaría lo contrario.
   El protocolo baraja exactamente así. En las instantáneas de G9 de la semilla 91009 cambió el 74,4 % de los pesos activos y el 25,6 % conservó el suyo (§2).
2. **LI cambia dos cosas a la vez:** cuánto pesa cada empujón y qué cuerdas se mueven. Su umbral (ρ = 1) no está ajustado, pero es una selección no suave. Sirve como diagnóstico.
3. **T1 frente a FF compara pesos y movimiento total a la vez.** En los estados de LL, el paso natural medio es 0,152 para T1 y 0,219 para F (C10b §6.4). Si T1 no fuera no inferior a FF, no se sabría cuál de las dos cosas lo explica.
4. **Recorte.** Ninguna de las 10 condiciones da pasos mayores de 1,5. En las 20 ejecuciones de G8 no hubo recortes, y ninguna longitud guardada en las instantáneas de LL y FF estuvo a menos de 3,8 de los límites.
   - En G9, LF sí tocó los límites: 107 veces de 7,8 millones de pasos de cuerda, 106 de ellas en la semilla 91121. Ninguna otra condición los tocó.
   - Como la igualación usa desplazamientos realizados, las ramas igualadas reciben el movimiento que LF hizo de verdad. El recorte queda absorbido.

### 1.7 Qué es identidad y qué es hipótesis

| Afirmación | Estatus |
|---|---|
| V = S·P·D; \|r\| < 1; D > 0 | [D] |
| Familia α, Itakura–Saito, intercambio, términos extra, punto medio | [D] (sympy) |
| L desciende ⟨D_t − D_s⟩; F desciende ⟨ln V_t − ln V_s⟩ con los extremos congelados | [D] |
| ρ > 1 ⟺ la contribución del ejemplo sube \|r\| (cualquier peso positivo) | [D] (álgebra) |
| \|r\| tiene un único máximo por cuenca, en ℓ_m = mπ/k | [D] (asistida por ordenador, intervalos) |
| ρ > 1 ⟺ la contribución acerca la longitud a ℓ_m | [D] (combinación de las dos anteriores) |
| D_t < D_s no implica V_t < V_s ni un ángulo más cercano al preferido | [D] (contraejemplos) |
| D = media de las rigideces modales pesada por las fracciones de intensidad | [D] |
| Con qué frecuencia coinciden bajar D, bajar V y acercar el ángulo | [N, PH], descriptivo |
| Caídas de fase de un paso de C10 y C10b | [N, PH] |
| El peso por el estado con maestro **causa** parte de la ventaja de F en entrenamiento | [H] puesta a prueba en G9: **apoyo parcial**, solo junto con 1/D_s (§5.2) |
| Lo que importa es la asociación con los empujones hacia dentro, no la desigualdad de pesos | [H] **sin apoyo** en G9 para 1/D_t: LSH ≥ LT; LR 0/240; LI solo descriptiva (§5.2) |
| Una regla más simple conserva los resultados de F | **No demostrado** en G9: ni T1, ni LT, ni LM son no inferiores (§5.2) |
| Lecturas físicas (resonancia, relajación, KL entre gaussianas) | [H] o analogía, sin contenido físico demostrado |

### 1.8 Dónde puede una regla ponderada cambiar la dirección de L: conflictos entre patrones

**Hecho exacto [D].**
- Con pesos positivos, la contribución de cada ejemplo a una cuerda, −r′w_eδ_e, tiene el signo de −r′δ_e, el mismo que en L.
- Si todos los ejemplos activos empujan en el mismo sentido en esa cuerda, cualquier regla con pesos positivos va en la misma dirección que L. Eso incluye F, T1, LT, LS, LR y LI.
- Para que la dirección cambie hace falta un **conflicto**: al menos dos ejemplos activos que empujan esa cuerda en sentidos opuestos. Con un solo ejemplo activo no hay conflicto posible.

**En los estados guardados de G8** [N, PH] (`c11_conflict_check.py`):

| Estados | Cuerdas en conflicto (entre las que L mueve) | Diferencias de signo entre F y L que son conflictos | Con conflicto, la suma apunta hacia ℓ_m en L / F / peso 1/D_t | Sin conflicto, la suma apunta hacia ℓ_m (igual en todas) |
|---|---|---|---|---|
| LL | 68,5 % | 6460 de 6460 | 57 % / 75 % / 82 % | 59 % |
| FF | 49,4 % | 1981 de 1981 | 57 % / 70 % / 82 % | 51 % |

**Lectura.**
- F solo cambia la dirección de L cuando arbitra entre patrones que se contradicen en la misma cuerda. Ahí resuelve el conflicto a favor de las contribuciones que acercan la cuerda a su armónico, y el peso 1/D_t lo hace aún más.
- Sin conflicto, las reglas ponderadas solo cambian cómo se reparte el tamaño entre cuerdas.
- En G9, las ramas igualadas conservan la dirección de L, así que solo difieren en los tamaños, también en las cuerdas en conflicto. T1 y FF difieren de L en dirección solo en las cuerdas en conflicto.

## 2. C11.2 — Protocolo y código

**Paquete.** Rama `experiment/g9-c11-audit` (commit `b980786`), carpeta `audit/g9-c11`.
- Reconstruí `G9_all_final_states.zip` a partir de sus partes. Su SHA-256 (`03218c1a…`) coincide con el del README.
- Extraje los archivos en carpetas nuevas, con comprobación de nombres.
- No ejecuté ningún archivo de CG. Leí `g9_run.py` completo.

| # | Comprobación | Resultado |
|---|---|---|
| 1 | Congelación previa | **Sí.** `sha256sum -c G9_frozen_SHA256SUMS`: 15/15 correctos. Las copias de la rama son idénticas a las congeladas. `g8_run.py`, `g6_reference.py`, `isonet/*` y las referencias de la semilla 73129 son idénticos byte a byte a G8 (`a51e9ad`). Marcas de tiempo del zip: congelación 15:51:20 → comprobación previa 15:51:22 → repetición de G8 15:52:08 → ejecuciones hasta 16:44:58; commit a las 16:46Z. El registro tiene 100 líneas DONE y un AGGREGATED: una sola pasada, sin repeticiones |
| 2 | Emparejamiento | **Sí.** El generador de entrenamiento solo se usa para L0, el desafinado y los arranques; LSH usa otro, `SeedSequence([semilla, 932147])`. En cada semilla hay un único hash de L0 y uno del flujo de entrenamiento para las 10 condiciones. El hash de L0 recalculado desde los NPZ coincide en las 100 ejecuciones. En 91009, los estados del paso 0 (longitudes, estado asentado, libre y con maestro, g_L y g_F) son idénticos en las 10 condiciones |
| 3 | Duraciones | **Sí.** Asentamiento 140 y ramas de 55, iguales en todas las condiciones |
| 4 | Igualación sobre desplazamientos realizados | **Sí.** Objetivo = Σ\|clip(ℓ + signo(d_L)·\|d_F\|) − ℓ\|. Tamaños con tope mín(1,5, distancia al límite). Bisección de 64 pasos en [0, 10⁶]. El código comprueba que el error sea como mucho máx(10⁻¹⁰, 10⁻⁹·objetivo), salvo en los casos imposibles. En 91009, el error máximo registrado es 6·10⁻¹³ |
| 5 | Casos imposibles | **Registrados.** Solo en LI: 12 en total, uno de ellos en 91009 (déficit 0,11). Las demás condiciones tienen déficit 0, salvo redondeo (≤ 9·10⁻⁹ acumulado) |
| 6 | LSH | **Sí.** Baraja 1/D_t por cuerda, solo entre los ejemplos activos, y comprueba que se conserva el conjunto de valores. Genera claves nuevas en cada paso para todas las entradas. Con menos de 2 activos no hace nada. Regeneré sus pesos desde la semilla con mi código y coinciden a 3·10⁻¹³ (misma permutación). En las 5 instantáneas de 91009 cambió el 74,4 % de los pesos activos (13 292 de 17 875) |
| 7 | Reproducción de G8 | **Sí.** LL y LF de la semilla 73129 frente a mi copia del archivo de G8: L0, longitud final, aciertos y ángulos idénticos, y 50 de 50 arrays de instantáneas idénticos |
| 8 | Sin ajustes tras observar | **Sí.** El protocolo congelado fija las familias, el margen, las semillas y las reglas de interpretación. El código de análisis hace lo mismo: un único bootstrap con la semilla 920401, prueba de cambio de signo exacta y Holm por familia |

**Discrepancia documental.**
- La sección de archivos de `G9_REPORT.md` dice que los NPZ reducidos de las otras 90 ejecuciones guardan `motion_history` y los estados del paso 0.
- No es así: solo tienen L0, L_final, ángulos, cruces, cortes, extremos, aciertos y salidas. El README lo dice correctamente.
- **Consecuencia:** la igualación paso a paso y la identidad del paso 0 solo se pueden comprobar directamente en la semilla 91009. En las demás, solo a través de los resúmenes de los JSON (déficit total, casos imposibles, contactos con los límites).

**Rasgos del diseño que hay que tener presentes al leer los resultados.**
1. **Dirección.** Las ramas igualadas (LM, LS, LT, LR, LSH, LI) y LF usan **la dirección de L**, signo(d_L). Los pesos solo cambian cómo se reparte el tamaño entre cuerdas, con el mismo movimiento total por paso que F. Solo T1 y FF eligen su dirección.
2. **La igualación es por paso, no por trayectoria.** El movimiento acumulado es un resultado, no está controlado. Por ejemplo, el movimiento medio por cuerda y paso es 0,22 en LS, 0,059 en LF y 0,040 en LT.
3. **Recorte en LF.** LF tocó los límites 107 veces, 106 de ellas en la semilla 91121 (que acabó con 21/24 redes perfectas). Son 107 de 7,8 millones de pasos de cuerda. Ninguna otra condición los tocó.

## 3. C11.3 — Verificación numérica

Script: `c11_verify_g9.py` → `c11_verify_g9_output.txt`. Tarda unos 10 minutos.

| Qué | Resultado |
|---|---|
| Reevaluación de las 2400 redes finales con mi integrador y mis tablas de 6000 puntos (arranques de la semilla 99, 16 × 4 pruebas de 240 s, criterio estricto de 45°) | 0 de 153 600 decisiones distintas. Diferencia máxima de ángulo 6·10⁻¹¹°. Redes perfectas idénticas en las 10 condiciones |
| Lo mismo con impedancias exactas en lugar de tablas | 2 de 153 600 decisiones distintas (diferencia máxima de ángulo 4,2°). Redes perfectas idénticas. Esto mide la sensibilidad del modelo a su aproximación por tablas, no un error de reproducción |
| Pasos de la semilla 91009 (10 condiciones × 5 instantáneas) reconstruidos desde los estados guardados | Diferencia máxima 1,0·10⁻¹¹ en LI y 1,2·10⁻¹² o menos en las demás. Señales g_w a 6·10⁻¹⁴ o menos. Objetivos y desplazamientos realizados a 3·10⁻¹² o menos. Casos imposibles idénticos |
| K de la igualación | Igual a 1,4·10⁻¹¹ relativo o menos, salvo en LI en la iteración 499, donde difiere en 1·10⁻⁶ relativo. Aun así, los pasos coinciden a 1·10⁻¹¹. Lo más probable es que ahí la suma de tamaños sea casi plana en K, de modo que K queda mal determinada pero el paso no |
| Pesos de LSH | Regenerados con mi código desde `SeedSequence([91009, 932147])`; coinciden con los guardados a 3,3·10⁻¹³ o menos |
| Registros por paso de 91009 (500 pasos × 24 redes) | Error de igualación de 6,1·10⁻¹³ o menos. Movimiento realizado / presupuesto de F = 1,0000 en las igualadas. Un caso imposible (LI) |

**Pasos con al menos 2 ejemplos activos, semilla 91009** [N, descriptivo]:

| LL | LM | LS | LT | LF | LR | LSH | LI | T1 | FF |
|---|---|---|---|---|---|---|---|---|---|
| 86 % | 70 % | 81 % | 50 % | 53 % | 95 % | 58 % | 50 % | 47 % | 40 % |

Solo con 2 o más activos puede haber conflictos (§1.8) y solo entonces actúa LSH. Las condiciones que aprenden mejor acaban con menos ejemplos activos: esto es una consecuencia del aprendizaje, no una causa.

## 4. C11.4 — Estadística

Script: `c11_stats.py --g9` → `c11_stats_g9_output.txt` y `c11_stats_g9.json`. Es código propio y sigue el protocolo congelado:
- Unidad de inferencia: la semilla (10). Para cada contraste, diferencia de proporciones de redes perfectas por semilla.
- Prueba primaria: cambio de signo exacto bilateral sobre los 1024 vectores de signos, con Holm dentro de cada familia.
- Intervalos: t emparejado al 95 % (9 grados de libertad) y bootstrap de semillas por percentiles (100 000 remuestreos, generador 920401, la misma matriz para todos los contrastes).
- McNemar exacto y el intervalo de Newcombe (método 10), por red, solo como descripción: las 24 redes de una semilla comparten flujo de entrenamiento y criterio de asentamiento.
- No inferioridad con margen −10 puntos: las dos cotas inferiores, t y bootstrap, deben superar −10. Nunca se informa como equivalencia.

**Redes perfectas (64/64) de 240:**

| LL | LM | LS | LT | LF | LR | LSH | LI | T1 | FF |
|---|---|---|---|---|---|---|---|---|---|
| 89 | 143 | 42 | 159 | 211 | 0 | 174 | 191 | 162 | 231 |

**Familia primaria** (puntos porcentuales; Holm entre estos 4):

| Contraste | Diferencia | IC 95 % t | IC 95 % bootstrap | Semillas +/−/0 | p cambio de signo | p Holm |
|---|---|---|---|---|---|---|
| LT − LM | +6,67 | [−1,79, +15,12] | [+0,42, +14,17] | 6/3/1 | 0,129 | **0,129** |
| LF − LS | +70,42 | [+61,26, +79,57] | [+62,50, +77,50] | 10/0/0 | 0,002 | **0,008** |
| LS − LM | −42,08 | [−48,89, −35,28] | [−47,50, −36,67] | 0/10/0 | 0,002 | **0,008** |
| LF − LT | +21,67 | [+12,69, +30,64] | [+14,17, +29,17] | 10/0/0 | 0,002 | **0,008** |

**Familia secundaria** (Holm entre estos 5):

| Contraste | Diferencia | IC 95 % t | IC 95 % bootstrap | Semillas +/−/0 | p cambio de signo | p Holm |
|---|---|---|---|---|---|---|
| LT − LSH | −6,25 | [−12,73, +0,23] | [−11,67, −0,83] | 2/6/2 | 0,086 | **0,086** |
| LR − LM | −59,58 | [−65,55, −53,61] | [−64,17, −54,58] | 0/10/0 | 0,002 | **0,010** |
| LM − LL | +22,50 | [+12,95, +32,05] | [+14,58, +30,00] | 9/0/1 | 0,004 | **0,010** |
| T1 − LL | +30,42 | [+23,53, +37,31] | [+24,58, +35,83] | 10/0/0 | 0,002 | **0,010** |
| FF − T1 | +28,75 | [+21,00, +36,50] | [+22,50, +35,00] | 10/0/0 | 0,002 | **0,010** |

**No inferioridad** (margen −10; hacen falta las dos cotas inferiores por encima de −10):

| Contraste | Diferencia | IC 95 % t | IC 95 % bootstrap | Resultado |
|---|---|---|---|---|
| LT frente a LF | −21,67 | [−30,64, −12,69] | [−29,17, −14,17] | **No demostrada** |
| T1 frente a FF | −28,75 | [−36,50, −21,00] | [−35,00, −22,50] | **No demostrada** |
| LM frente a LF | −28,33 | [−37,42, −19,25] | [−35,42, −20,42] | **No demostrada** |

**Descriptivo** (fuera de las familias): LI − LT = +13,33, IC t [+4,14, +22,53], 8/1/1 semillas, p sin corregir 0,027.

**Factorial** sobre LM, LS, LT y LF (descriptivo):

| Efecto | Media | IC 95 % t | IC 95 % bootstrap | Semillas +/−/0 |
|---|---|---|---|---|
| Factor con maestro (1/D_t) | +38,54 | [+32,37, +44,72] | [+33,33, +43,54] | 10/0/0 |
| Factor libre (1/D_s) | −10,21 | [−15,10, −5,32] | [−14,17, −6,25] | 0/8/2 |
| Interacción | +63,75 | [+51,18, +76,32] | [+53,75, +74,17] | 10/0/0 |

**Comparación con `G9_results.json`.**
- Celdas por red: idénticas.
- p del cambio de signo y sus Holm: idénticos.
- p de McNemar: diferencia relativa de 3·10⁻¹⁵.
- Intervalos t: 2,4·10⁻¹² o menos. Intervalos bootstrap: 6·10⁻¹⁷ o menos.
- Marcas de no inferioridad: iguales. Factorial: 3·10⁻¹² o menos.

**Observaciones.**
- **LT − LM.** El bootstrap excluye el 0 por poco, pero el intervalo t no y el contraste primario no es significativo (Holm 0,129). El protocolo fija como primario el cambio de signo; el bootstrap es solo un análisis de sensibilidad, y con 10 semillas los intervalos bootstrap por percentiles tienden a ser demasiado estrechos. No debe citarse como evidencia.
- **Nivel de red.** Las conclusiones por red coinciden en signo con las de las semillas. LT − LM tampoco es significativo por red: McNemar p 0,14 y Newcombe [−1,7, +14,9].

## 5. C11.5 — Veredicto

### 5.1 Reglas de interpretación congeladas, aplicadas

| Regla del protocolo | ¿Se cumple? |
|---|---|
| Evidencia favorable si: (a) los dos contrastes del factor con maestro son positivos tras Holm, (b) LT es no inferior a LF, (c) LT supera a LSH y (d) la inversión (LR) no da un beneficio comparable | (a) **No:** LF − LS sí (p 0,008), pero LT − LM no (p 0,129). (b) **No** (−21,7). (c) **No** (−6,3). (d) Sí (LR: 0/240) |
| Apoyo parcial si solo un contraste con maestro es positivo, o si LT no es no inferior a LF | **Sí, por las dos vías** |
| Una regla local más simple queda apoyada si T1 supera a LL y es no inferior a FF | T1 supera a LL (+30,4), pero no es no inferior a FF (−28,8): **no queda apoyada** |
| LM no inferior a LF no basta por sí sola | No aplica: LM no es no inferior a LF |

### 5.2 Las cuatro preguntas

**1. ¿Hay evidencia de que pesar por el estado con maestro explique parte de la ventaja de F?**
**Solo en combinación con el peso por el estado libre.**
- Por sí solo, 1/D_t añade +6,7 puntos sobre el peso uniforme, sin significación. Eso es aproximadamente la cuarta parte de la distancia entre LM y LF (28,3 puntos), y el intervalo es compatible con 0 y con +15.
- Cuando ya está 1/D_s, añadir 1/D_t es decisivo: +70,4 puntos, en las 10 semillas.
- 1/D_s solo es dañino: −42,1 frente al peso uniforme.
- La interacción (+63,8) domina el factorial. El efecto principal del factor con maestro (+38,5) se debe sobre todo a esa interacción.
- **Lectura:** lo que funciona es el peso completo de F, 1/(D_sD_t), no ninguno de sus factores por separado. El protocolo llama a esto "apoyo parcial".

**2. ¿Importa la asociación entre los pesos y sus ejemplos?**
**No hay evidencia de que importe para 1/D_t, y la estimación apunta en contra.**
- LSH conserva los mismos valores de peso en cada cuerda, pero barajados entre ejemplos. Dio 174 redes perfectas, frente a 159 de LT.
- LT − LSH = −6,3, IC t [−12,7, +0,2], p de Holm 0,086.
- Según el IC t, un beneficio de la asociación mayor de +0,2 puntos no es compatible con los datos. Esto se basa en el intervalo; no es una prueba de equivalencia, que no estaba prefijada.
- **Límites:**
  - el barajado es parcial: en 91009 cambió el 74 % de los pesos activos, y con un solo activo no cambia nada;
  - solo se probó para 1/D_t. La asociación del peso completo de F no se probó.
- Por eso esto no dice nada sobre si importa en F.

**3. ¿Puede una regla más simple conservar los resultados de F?**
**No con las reglas probadas.**
- T1 es local, con 1/D_t y su propia dirección y tamaño. Mejora claramente a L (+30,4), pero queda 28,8 puntos por debajo de FF. La no inferioridad no está demostrada.
- Con la dirección de L y el movimiento igualado, LT queda 21,7 puntos por debajo de LF y LM 28,3. Ninguna llega al margen.
- LI, el selector 1[D_t < D_s], es la mejor de las igualadas no completas: 191 frente a 211 de LF. Es solo descriptiva, con 12 casos imposibles, y no es una regla suave.
- La pregunta de C10b ("¿basta 1/D_t?") queda respondida: **no basta**.

**4. ¿Qué explicación puede ir al artículo, y con qué limitaciones?**
Ver §5.4. En resumen: la ventaja de F no se explica por pesar con el estado con maestro. Necesita la normalización conjunta 1/(D_sD_t), y el mecanismo no está establecido.

### 5.3 Veredicto: CIERRE CONDICIONADO

- **Por qué no REABRIR.** No hay ninguna discrepancia sustantiva. Todo se reproduce con código independiente, el diseño estaba congelado y los contrastes prefijados deciden la pregunta.
- **Por qué no CERRAR sin condiciones.** Hay un error documental en `G9_REPORT.md`, y el artículo debe incorporar las precisiones de C11.1.
- **Condiciones.** Ninguna requiere experimentos:
  1. Corregir en `G9_REPORT.md` la frase sobre el contenido de los NPZ reducidos, o publicar los historiales de movimiento de las 90 ejecuciones.
  2. En el artículo, usar la redacción de §5.4. Para LT − LM, citar el contraste primario (cambio de signo, p de Holm 0,129), no el bootstrap.
  3. Aplicar la fe de erratas de C10b (§1.5) a cualquier texto derivado de C10b, en particular sustituir "el maestro relaja la cuerda".

### 5.4 Texto propuesto para el artículo

> Con la dirección de cada cuerda fijada a la de L y el movimiento por paso igualado al de F, repartir el tamaño como F (peso 1/(D_sD_t) por ejemplo) dio 211 de 240 redes perfectas. Con peso uniforme salieron 143, con 1/D_t 159, con 1/D_s 42 y con D_t 0 (10 semillas × 24 redes). El factor del estado con maestro, por sí solo, no mejoró de forma significativa al peso uniforme: +6,7 puntos, IC 95 % de −1,8 a +15,1. Con el factor del estado libre presente fue decisivo (+70,4 puntos), con una interacción de +63,8 puntos. Barajar los pesos 1/D_t entre los ejemplos activos no empeoró el resultado (174 frente a 159). Una regla local más simple (T1) mejoró a L, pero quedó 28,8 puntos por debajo de F. Concluimos que la ventaja de F no se explica por ponderar con el estado con maestro. Requiere la normalización conjunta que resulta de derivar el contraste de ln V, y el mecanismo por el que esa combinación ayuda no está establecido.

**Limitaciones que deben acompañar ese texto:**
- Un solo modelo: el continuo lineal con impedancias tabuladas. Una sola tarea: XOR. 10 semillas × 24 redes × 500 pasos.
- Las ramas igualadas fijan la dirección de L, así que miden el reparto de tamaños, no la dirección. La dirección de F añade algo más: FF 231 frente a LF 211, descriptivo y fuera de las familias.
- La igualación es por paso, no del movimiento acumulado.
- LSH es un barajado parcial y solo de 1/D_t.
- LI tuvo 12 casos imposibles y es un selector discontinuo; es descriptiva.
- LF tocó los límites 107 veces, casi todas en una semilla.
- Que la contribución de un ejemplo con ρ > 1 acerque la longitud a ℓ_m es exacto [D]. Que eso cause la ventaja no está demostrado. En los estados de G8, el peso 1/D_t resuelve los conflictos hacia ℓ_m aún más que F (82 % frente a 75 %, §1.8), y aun así LT < LF.
- Nada de esto muestra que una cuerda física pueda calcular D_s, D_t o su producto.

### 5.5 Contexto: los experimentos OCR del equipo (no auditados)

El equipo informa de dos resultados que no he auditado:
- **Un patrón fijo:** se aprende y se recupera en 96 de 96 configuraciones.
- **Cuatro patrones alternados:** ninguna red resuelve XOR completo, y se olvida casi todo lo anterior (100 % con estiramiento y 99,2 % con energía).

Esto es **compatible** con lo que muestran C11.1 y G9:
- Con pesos positivos, las reglas solo difieren de L en dirección cuando varios ejemplos chocan en la misma cuerda (§1.8) [D].
- En G9, las ramas que aprenden peor tienen más pasos con 2 o más ejemplos activos (§3) [N]. Esto es una consecuencia, no una causa.

Que la ventaja de F esté en cómo arbitra entre patrones en conflicto es una **hipótesis [H]** que ni G9 ni estos experimentos prueban. No propongo experimentos nuevos.

## 6. Errores propios y resultados negativos

1. **C10b §0.6 y §5.** Lectura física imprecisa, corregida en §1.5.
2. **`c8_stats.py` (C8).** Su función `newcombe_paired` dice ser el método 10 de Newcombe, pero calcula el **método 8** (sin la corrección del numerador de φ). Lo comprobé en el artículo original (método 10: numerador máx(eh − fg − n/2, 0) si eh > fg).
   - En las tablas de C8 (G7: F frente a L, P, R y S) los dos métodos coinciden, porque eh ≤ fg.
   - En C9 (G8), los intervalos cambian como mucho 0,2 puntos (por ejemplo, FF−FL: [+24,6, +44,5] con el método 8 frente a [+24,4, +44,6] con el 10).
   - Ninguna conclusión cambia. `c11_stats.py` usa el método 10, con el 8 como referencia.
3. **Signo por cuenca en C10b.** Era numérico; ahora está certificado.
4. **Previsiones del informe provisional que no se cumplieron.**
   - "El recorte no actúa": es cierto en G8, pero en G9 LF recortó 107 veces. Está absorbido por la igualación sobre desplazamientos realizados.
   - Las familias de mi borrador tomaban la red como unidad; el protocolo congelado toma la semilla. Uso las del protocolo.
5. **Resultado negativo para la hipótesis de C10b.** El peso por el estado con maestro, que C10b señalaba como candidato, no explica por sí solo la ventaja de F.

## 7. Limitaciones de esta auditoría

- **No reentrené nada.** La verificación numérica cubre:
  - la evaluación final de las 2400 redes;
  - los pasos de la semilla 91009, prefijada.
  Las trayectorias de las otras 90 ejecuciones no están publicadas.
- **No audité los experimentos OCR (§5.5).**
- **Parte matemática.**
  - La prueba asistida por ordenador vale con los parámetros fijos del modelo (ω = 3, T = 30,65, ρ = 0,1, η = 25/16, γ = 0,25) en [14, 178]. No es un teorema para parámetros cualesquiera.
  - Los análisis de §1.4, §1.6 y §1.8 son post hoc, sobre estados de G7 y G8.
- **Alcance.** Modelo continuo lineal, solo XOR.

## 8. Archivos

| Archivo | Qué hace | Tiempo |
|---|---|---|
| `c11_math_check.py` → `c11_math_check_output.txt`, `c11_math_summary.json` | Partes A–E de C11.1 | ~5 s |
| `c11_conflict_check.py` → `c11_conflict_check_output.txt` | Conflictos entre ejemplos en los estados de G8 (§1.8) | ~5 s |
| `c11_verify_runs.py` → `c11_verify_runs_g8_output.txt` | Reevaluación y reconstrucción de pasos, validadas en G8 | ~10 s por 4 condiciones |
| `c11_verify_g9.py` → `c11_verify_g9_output.txt` | C11.2–C11.3 sobre el paquete de G9 | ~10 min |
| `c11_stats.py` → `c11_stats_selftest_output.txt`, `c11_stats_g9_output.txt`, `c11_stats_g9.json` | Autoprueba (Newcombe y G8) y estadística de G9 con el protocolo congelado | < 5 s |

**Uso:**
```
python -X utf8 c11_math_check.py <G7 experiments/g7_confirmation> <G8 experiments/g8_direction_size> c11_math_summary.json
python -X utf8 c11_conflict_check.py <G8 experiments/g8_direction_size>
python -X utf8 c11_verify_runs.py <G8 experiments/g8_direction_size> 73129 LL,LF,FL,FF [--tables]
python -X utf8 c11_verify_g9.py <audit/g9-c11> <carpeta con G9_all_final_states extraído> <G8 experiments/g8_direction_size>
python -X utf8 c11_stats.py --selftest <G8 experiments/g8_direction_size>
python -X utf8 c11_stats.py --g9 <carpeta con G9_all_final_states extraído> c11_stats_g9.json
```

**Entorno:** Python 3.12.4, NumPy 2.0.0rc2, SciPy 1.13.1, mpmath 1.3.0, sympy 1.13.1.

**Datos:** G7 en `4c43f6d`, G8 en `a51e9ad` y G9 en `b980786` (rama `experiment/g9-c11-audit`).
