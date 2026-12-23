# C1 — Auditoría matemática independiente (Claude)

Script: `c1_audit_check.py` (numpy/scipy; solo lee `isonet/`, no modifica nada). No leí el código de la rama
`experiment/continuous-string-comparison`; todo se derivó desde cero y se comparó con el discreto de `isonet/theory.py`.
Las cifras de entrenamiento (91/120, 116/120, etc.) son las que reportó CG; no las reproduje.

## 1. Modelo continuo: derivación y signos

Ecuación (convención e^{+iωt}): ρ y_tt + ρ a y_t = T y_xx + ρη ∂_t y_xx  ⇒  y_xx = −k² y,
T_c = T + iωρη,  k² = (ω² − iωa)ρ / T_c,  con Im k < 0 (onda e^{−ikx} que decae). Aquí k = 0.171437 − 0.008444i.

- Perfil: y = [y_a sin k(L−x) + y_b sin kx] / sin kL.
- Fuerza que la cuerda ejerce sobre el extremo a: +T_c y'(0) ⇒ **self = −T_c k cot kL, cross = T_c k / sin kL**.
  Límite estático k→0: self → −T/L (restauradora). Correcto.
- Signos de amortiguamiento: aire entra como −iωa, Kelvin–Voigt como +iωρη en T_c; ambos disipan.
  **Verificado**: potencia entregada a la cuerda = ½ω²ρa∫|y|² + ½ω²ρη∫|y'|² con error relativo 2·10⁻¹⁵ (50 longitudes y fases aleatorias), y Im(Z) semidefinida negativa en todos los casos.
- Energía (T real, igual que el código discreto): V = ¼TA² ∫|y'|² dx = P(|y_a|²+|y_b|²) + 2Re(R y_a ȳ_b), con κ = −Im k:

  P = ¼TA² |k|²/|sin kL|² · ½[ sinh(2κL)/(2κ) + sin(2k_r L)/(2k_r) ]

  R = −¼TA² |k|²/|sin kL|² · ½[ cos(k_r L) sinh(κL)/κ + sin(k_r L) cosh(κL)/k_r ]

  Ambas son **reales por construcción** (las combinaciones (s−s̄)/(k−k̄) y (s+s̄)/(k+k̄) son reales). Esto da una prueba analítica de lo que antes solo medí numéricamente (Im R ~ 10⁻¹⁷).
  Verificado contra cuadratura de 300 nodos: error < 4.1·10⁻¹⁵.
- **|R| < P estricto** (Cauchy–Schwarz, igualdad solo si a' ∝ b'). Máximo observado en [14,178]: 0.987. Luego 1 + rc > 0 siempre y 𝒜 no tiene singularidades (aunque se acerca a ellas cerca de los armónicos con |c|≈1).

**Observación a declarar:** la energía usa T real, no T_c. Es la energía elástica almacenada, no incluye el trabajo viscoso. Es una decisión de modelado (heredada del discreto); debe decirse porque V no es entonces un potencial cuyo gradiente da la fuerza sobre los extremos.

## 2. Límite discreto → continuo

Con z = arccos(1 − k²dx²/2) = k dx(1 + ε/24 + …), ε = (k dx)², κ_d = T_c/dx. El discreto es exactamente

  self_d = κ_d(cos z − 1) − κ_d sin z cot(Nz),   cross_d = κ_d sin z / sin Nz

(identidad exacta, residuo numérico 10⁻¹²). Como κ_d(1 − cos z) = (ω² − iωa)ρ dx/2:

  **self_d = −(ω² − iωa) ρ dx/2  −  T_c k cot kL (1 + O(dx²)) ,   cross_d = T_c k / sin kL (1 + O(dx²)).**

- El término O(1/N) es **exacto y solo está en la impedancia propia**; la impedancia cruzada y la energía tienen error O(1/N²).
- Verificado (medianas sobre L∈[14,178]):

| N | error self | self sin término de extremo | cross | energía P |
|---:|---:|---:|---:|---:|
| 50 | 17.96 % | 5.19 % | 7.71 % | 2.71 % |
| 100 | 9.06 % | 1.35 % | 1.92 % | 0.68 % |
| 200 | 4.68 % | 0.34 % | 0.48 % | 0.17 % |
| 400 | 2.33 % | 0.085 % | 0.12 % | 0.043 % |
| 800 | 1.15 % | 0.021 % | 0.030 % | 0.011 % |

  El error de self se divide por 2 al duplicar N (orden 1); todo lo demás por 4 (orden 2).

- **Interpretación como masa de extremo, con signo.** Una masa puntual m en el extremo suma +mω² a la fuerza efectiva sobre el oscilador (F_masa→osc = mω²y + F_cuerda) y un roce c suma −iωc. Por tanto
  self_d ≈ self_c con m_e = **−ρdx/2** y c_e = −ρa dx/2 por extremo.
  Es un **déficit**, no un exceso: el discreto solo tiene N−1 masas interiores (masa total ρ(L−dx)) frente a ρL del continuo, medio segmento menos en cada extremo. Es coherente con la masa total y es físicamente correcta como interpretación. Al restar el término, el error cae de 9.06 % a 1.35 % en N=100.
- En el acoplamiento M = (−i/ω)h_th·Z, el término real −ω²ρdx/2 se vuelve imaginario puro: un **corrimiento reactivo (de frecuencia) del oscilador proporcional a L/N**, más una pequeña corrección de amortiguamiento. Es un mecanismo candidato para la diferencia de aprendizaje, **no probado**. Test decisivo: continuo + masa de extremo −ρdx/2 (o discreto sin ese término) y N = 400/800. Declararlo como ablación.

**Corrección a mi mensaje anterior.** Dije que la dispersión explicaba solo 1/8 del corrimiento medido. Estaba comparando magnitudes distintas: medí mínimos de V a c=±1 fijo (sensibles a 1+r→0) y los contrasté con una estimación para extremos de r(L). Para los puntos fijos reales de la regla (extremos de r), el corrimiento discreto es

  ΔL/λ ≈ −π² m³ / (48 N²) ≈ −0.206 m³/N²

y coincide con lo medido (m=4, N=100: −0.00131 predicho/medido; m=5: −0.00255 medido, −0.00257 predicho; escala 1/N² confirmada de N=50 a 400). Es pequeño (≤0.0026λ hasta m=5), pero crece como m³ y es un sesgo sistemático si la distancia a armónicos se mide con múltiplos exactos de λ/2.

## 3. Puntos fijos con pérdidas (resultado exacto)

Con φ = k_r L y u = κL: r = −N/D, N = cosφ sinh u/κ + sinφ cosh u/k_r, D = sinh u cosh u/κ + sinφ cosφ/k_r. Derivando en φ = mπ:

- **r'(L*) = 0 exactamente en L*_m = mπ/k_r = m λ_eff/2** (λ_eff = 2π/Re k = 36.650 frente a λ = 36.667), para cualquier nivel de pérdidas.
- **r*_m = −(−1)^m / cosh(κ L*_m)**,  **r''_m = (−1)^m |k|² / cosh(κ L*_m)**.
- Por tanto **r*·r'' = −|k|² / cosh²(κL*) < 0 para todo m**: el extremo es siempre del tipo "máximo si r*>0, mínimo si r*<0". Sin pérdidas se recupera r* = −(−1)^m, r'' = (−1)^m q².

Verificado numéricamente para m=1…10: |r'| ≤ 1.1·10⁻¹¹, error de la fórmula de r* ≤ 3·10⁻¹⁶, de r'' ≤ 8·10⁻¹⁰. En [14,178] hay 9 ceros de r' (m=1…9), todos de esta familia. Valores: r* = +0.988, −0.954, +0.901, −0.835, +0.761… (m=1…5) y |r*| = 0.41 en m=10.

Contraste exacto (con extremos congelados): g = ∂_L ln V_m − ∂_L ln V_s = r'(L)·(c_m − c_s)/[(1+rc_m)(1+rc_s)] (ln S no depende de L, P'/P se cancela). La contrapartida con signo de la regla es L̇ ∝ −g.

**Estabilidad.** Alrededor de un punto con r'_k = 0 para todos los enlaces, el Jacobiano de la regla es **diagonal**: ∂g_k/∂L_j = −r'_k ∂𝒜_k/∂L_j − δ_kj r''_k 𝒜_k, y el primer término se anula. Las dependencias de c respecto a L (el acoplamiento por la red) **no entran**. Autovalores: λ_k = −r''_k ⟨𝒜_k⟩.

- ~~L*_m atrae si y solo si (−1)^m ⟨c_m − c_s⟩ > 0.~~ **CORREGIDO en §8:** esa condición solo recoge el término de primer momento; el criterio completo incluye el denominador no lineal (rectificación de fluctuaciones), la compuerta de 35° y el paso discreto.
- **Con pérdidas, la fuerza restauradora decae como 1/cosh(κL*)**: r''·(…) cae a 0.17|k|² en m=10. Los armónicos altos son atractores cada vez más débiles.
- **Cuando el error es cero (c_m = c_s), 𝒜 = 0 y todos los autovalores son 0:** la solución perfecta es neutra, no estable. No hay fuerza restauradora una vez resuelta la tarea. La cuantización debe producirse durante el aprendizaje con error. Conviene que la nota lo diga con esta claridad.
- Limitaciones de este análisis: (i) campo medio con muestreo exacto de c_m, c_s; con fases iniciales aleatorias y mistune hay deriva de Jensen (§3.3 de la nota); (ii) cuasi-estático, sin dinámica temporal de la regla.

## 4. Estadística

Diseño: 120 redes = 5 semillas × 24; emparejadas por condición inicial entre modelos.

- **Fisher agregado (p = 2.5·10⁻⁶) ignora el emparejamiento y la estratificación.** El resultado es robusto de todos modos:
  - **Cota inferior sin datos por red**: el continuo solo falla 4 redes, luego los discordantes cumplen b ≤ 4 (solo discreto perfecto) y c ≥ 25. En el peor caso (b=4, c=29), **McNemar exacto bilateral: p = 1.1·10⁻⁵**; en el mejor, p = 6·10⁻⁸.
  - Eso vale solo si el emparejamiento es genuino (mismas L₀ y mismo flujo aleatorio por red). Comprobarlo y declararlo.
- **Prueba primaria recomendada:** McNemar exacto estratificado por semilla (equivalente a regresión logística condicional con semilla como estrato), con razón de odds condicional + IC y la diferencia de riesgos pareada con IC bootstrap estratificado.
- **No usar un test de signos sobre 5 semillas como prueba principal:** con 5/5 en la misma dirección, p bilateral = 0.0625 (no puede bajar de eso). Servir como consistencia, no como inferencia.
- **Heterogeneidad entre semillas:** informar las 5 diferencias de riesgo y una prueba de Breslow–Day (o logística mixta con intercepto por semilla).
- **IC 95 % (Clopper–Pearson):** 116/120 → [91.7 %, 99.1 %]; 91/120 → [67.2 %, 83.2 %].
- Resultados continuos (exactitud, distancia): Wilcoxon de rangos con signo sobre diferencias pareadas por red.
- **Multiplicidad y selección post hoc.** Se probaron muchas variantes y se eligió el continuo después de ver que rinde más. Fijar un contraste primario (XOR desde cero, 91/120 frente a continuo) y tratar el resto como secundarios con corrección de Holm. Para afirmar la superioridad, repetir con **semillas nuevas no vistas** (confirmatorio).
- Hiperparámetros ajustados al discreto: eso juega contra el continuo, no a favor. Aun así, declararlo.
- V frente a ln V (0/24 frente a 23/24, p ≈ 10⁻¹²): estadísticamente trivial; lo informativo es que 0/24 con distancia 0.124λ coincide con el nivel uniforme 0.125λ.

## 5. Novedad y alcance

**Lo que el continuo sí añade**
1. Forma cerrada de P, R, r, con pérdidas, y **prueba** (no numérica) de que R y P son reales y |r| < 1.
2. Resultado exacto: ceros de r' en kr L = mπ, valores r*, r'' en forma cerrada, y Jacobiano diagonal. Es una afirmación más fuerte que "el discreto cuantiza": **la ubicación y estabilidad de los atractores son propiedades de la ecuación de ondas, no de la rejilla**.
3. Elimina N como parámetro oculto y cuantifica el error del discreto (O(1/N) en self, O(1/N²) en el resto, sesgo de armónicos −0.206 m³/N² λ).

**Lo que NO añade**
- No es una contribución nueva sobre el mecanismo; es robustez del mismo (la regla ln V y el factor r' son idénticos).
- No elimina: la aproximación lineal y de pequeña amplitud, el régimen de envolvente (frecuencia fija, sin dinámica rápida), el sondeo con extremos congelados, ni la ausencia de aprendizaje físico en vivo.
- La tabla de 6000 longitudes con interpolación sigue siendo una discretización en L.

## 6. Afirmaciones permitidas y a evitar

**Permitidas**
- "La selección armónica persiste en una formulación continua de la cuerda (0 discretización espacial); ln V cuantiza y V no."
- "En el continuo amortiguado, los puntos fijos de la regla están exactamente en k_r L = mπ, con r'' = (−1)^m|k|²/cosh(κL*)."
- "El discreto converge al continuo con error O(1/N²) salvo un término O(1/N) en la impedancia propia, equivalente a un déficit de masa de extremo de ρdx/2."
- "En 120 redes emparejadas, el continuo resolvió 116 frente a 91 (McNemar estratificado p < 10⁻⁴)" una vez comprobado el emparejamiento y con las discordancias publicadas.

**Evitar**
- "El continuo aprende mejor" como propiedad del método, o como si el mecanismo fuera conocido. Hoy es solo una diferencia empírica; la hipótesis del extremo reactivo no está probada.
- "El discreto era incorrecto o aproximado de forma defectuosa": es una aproximación O(1/N) válida de la cuerda.
- "La solución cuantizada es un atractor estable": es neutra cuando el error es cero (Jacobiano 0).
- ~~"Aparece sin información de la tarea" para el maestro aleatorio~~ (objeción retirada en parte, ver §8.4: el control desde longitudes no entrenadas da 82.95 % a <0.01λ con ln V; sigue valiendo que la calidad es peor y que no hay adquisición de la tarea).
- Presentar el continuo como principal *por rendimiento*. Justificarlo por parsimonia (sin N, forma cerrada, la cuerda real) y mostrar ambos modelos, incluidas las 4 redes que fallan.
- Cualquier tabla de distancias entre modelos sin medir contra los extremos de r de cada uno (los discretos están corridos −0.206 m³/N² λ).

## 7. Lista de errores / puntos a corregir

1. (Mío, ya corregido arriba) El diagnóstico previo de "1/8" de la dispersión era incorrecto; la fórmula −π²m³/(48N²) explica el corrimiento de los extremos de r.
2. La nota/mensaje de CG habla de "impedancia propia 9 %": es 1/N, no un error de dispersión; declararlo con su causa (déficit de masa de extremo).
3. El estadístico agregado de Fisher debe sustituirse por McNemar estratificado (ver §4).
4. Falta decir que 𝒜 → 0 al resolver la tarea (neutralidad).
5. Falta declarar que V usa T real (no T_c).

## 8. Adenda C1b (respuesta a las tres aclaraciones de CG)

### 8.1 Condición de estabilidad completa (denominador no lineal incluido)
Mi §3 simplificó mal: el autovalor es λ_k = −r''_k Ā_k con Ā_k = E[𝒜] y 𝒜 = Δc / [(1+rc_s)(1+rc_m)], **con el denominador completo**; el criterio "(−1)^m⟨Δc⟩>0" solo es el primer momento. Con a = 1+rc_s, Δc = c_m − c_s, ν = (−1)^m, u = κL*, y r* = −ν/cosh u, r'' = ν|k|²/cosh u:

  Ā ≈ M₁ − r* S,  M₁ = E[Δc/a²],  S = E[Δc²/a³] > 0   ⇒   **λ = −(|k|²/cosh u) · ( ν M₁ + S/cosh u )**.

Estable ⇔ ν M₁ > −S/cosh u. El segundo sumando (rectificación) es **siempre positivo y no depende de la paridad**: si Δc es simétrica, M₁ = 0 y λ = −|k|² S/cosh²u < 0 en todos los armónicos. Forma exacta para ±δ a c_s fijo: ⟨𝒜⟩ = −rδ²/[a(a² − r²δ²)], con signo −sign(r*) (válida si a > |r|δ). Esto reproduce que en B1 la media de r''Δc ≈ 0 pero la de r''𝒜 es positiva (+0.0238 y +0.0105 en la nota). Detalles:
- El margen que da la rectificación decae como 1/cosh(κL*) (pérdidas), así que compensa menos un primer momento de signo contrario en armónicos altos.
- La expansión de segundo orden falla cuando a → 0 (cola pesada): ahí hay que usar la forma exacta o la mediana.
- Δc no es independiente de c_s ni simétrica; esto es una expresión de la contribución, no una predicción de su tamaño. La dominancia en la red solo está respaldada por las medidas empíricas de la nota.

### 8.2 Autovalores continuos frente a multiplicadores del mapa
La regla real es L ← clip(L − η tanh(10 ḡ)) con ḡ = **media sobre el lote** (los ejemplos con error < 35° aportan exactamente 0, porque taught ≡ alone). Cerca de L*: ε_{t+1} = (1 − h r'' Ā_t) ε_t, con h = 10η y Ā_t la media del lote en el paso t.
- **Continuo (η→0):** ε̇ = λε, λ = −r''Ā con Ā = f_act·E[𝒜 | activo]; estable si λ < 0.
- **Mapa, tres criterios distintos:** (i) media: |E m| < 1 ⇔ 0 < h r'' Ā < 2 (aquí |𝒜*| < 4.54 a ω=3, como en la nota); (ii) casi seguro: E ln|m| < 0; (iii) cuadrático medio: h r'' E[Ā²] < 2 E[Ā]. (iii) ⇒ (ii); (i) no implica ninguno de los dos con colas pesadas (1.5–5.3 % con m < −1).
- Con r' = 0 el origen ε = 0 es absorbente (ruido puramente multiplicativo). Hay **dos rectificaciones distintas:** la del denominador (orden δ², independiente del paso, entra en λ) y la de Itô del mapa (orden h², estabiliza casi seguro y desestabiliza en media cuadrática).
- Si m < −1, tanh acota el salto a ≤ η = 1.5 (≈0.04λ): no hay divergencia, sino una oscilación acotada (0.02λ en la nota). La "estabilidad" del mapa es práctica: una distribución estacionaria alrededor de L*, no convergencia exacta.

### 8.3 Umbral 35° frente a criterio 45°
- **Compuerta 35°:** las muestras con error < 35° no producen actualización. Una red con todos los arranques < 35° está en un **conjunto neutro de medida positiva** (todos los λ = 0), no en puntos fijos aislados. La cuantización solo se genera mientras la compuerta está abierta, y se congela donde esta se cierra.
- **Criterio 45°:** "perfecta" (todos los arranques < 45°) **no implica** que la red haya dejado de aprender: si algún arranque está entre 35° y 45°, la regla sigue actuando sobre esa muestra y puede desplazar L.
- Consecuencias comprobables: (a) una red cuyos errores bajan de 35° antes de que termine la cuantización queda congelada a distancia > 0 de los armónicos; (b) la distancia media de las "perfectas" es una instantánea al cierre de la compuerta. **Prueba sugerida, sin reentrenar:** para cada red, máximo error final sobre los 16 arranques y fracción de ejemplos activos, frente a su distancia a los extremos de r.
- Con maestro aleatorio el objetivo nunca se satisface: la compuerta se mantiene abierta (≈33 % de intervención), Ā no se anula y la rectificación sigue actuando. Es coherente con que ln V cuantice con objetivos sin sentido.

### 8.4 Maestro aleatorio desde longitudes no entrenadas (resultado de CG)
Cifras de CG (no reproducidas por mí): ln V 82.95 %, V 19.62 % de cuerdas a < 0.01λ; 0/24 perfectas; 1 semilla.
- Retiro mi objeción de que dependiera de una configuración previamente cuantizada: este control la descarta en las condiciones probadas.
- Para interpretar: el azar es ≈4 % (franja ±0.01λ sobre espaciado 0.5λ), así que V (19.6 %) también concentra algo por encima del azar; ln V (82.95 %) mucho más. La distancia media (0.0245λ) sigue siendo 10 veces peor que con maestro correcto (0.0023λ). El porcentaje cuenta cuerdas, no redes; las cuerdas de una misma red no son independientes. Una sola semilla.
- Afirmación permitida: "con objetivos aleatorios, ln V concentra ≈83 % de las longitudes cerca de armónicos desde longitudes iniciales no entrenadas (1 semilla, 24 redes), sin adquirir la tarea". Evitar: "sin información" como sinónimo de "equivalente al maestro correcto" o de "autoorganización pura".
- La distancia a los extremos amortiguados de r (0.00141λ) frente a los múltiplos nominales (0.00208λ) es coherente con mi resultado exacto L*_m = mλ_eff/2, con un desplazamiento de −0.00023·m·λ respecto al nominal.
