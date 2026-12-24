# C15 — Auditoría adversarial del planteamiento del primer artículo

Para el autor, CG y Gemini, antes de redactar el artículo 1.

**Material revisado.**
- La propuesta de título, objetivo, hipótesis y esquema.
- El manuscrito v1.1.0 y el código original (`isonet/theory.py`, `params.py`).
- Los informes G1, G3, G4, G5, los controles del continuo, G7, G8 y G10.
- Mis auditorías C1–C13.

**Comprobaciones nuevas.** Están en `c15_math_check.py` (salida en `c15_math_check_output.txt`).
- No he entrenado nada.
- La sección I del script solo lee estados guardados de G7.
- La sección H es un mapa de juguete de una sola cuerda, sin red.

**Etiquetas.**
- [D]: identidad o teorema exacto en el modelo lineal continuo con extremos congelados.
- [N]: comprobación numérica mía.
- [PH]: análisis hecho después de ver los datos.
- [I]: interpretación.
- [R]: cifra de otro informe que no he recalculado.

## 0. Veredicto: CORREGIR ANTES DE REDACTAR

1. **Sí hay una aportación defendible, pero el título y la hipótesis no dicen lo que está demostrado.**
   - Las longitudes con k_r L = mπ son puntos fijos exactos de *todas* las reglas construidas con derivadas a extremos congelados: relajación, contraste de V, contraste de ln V y contraste lineal, para cualquier estado de la red [D].
   - La existencia no distingue V de ln V. Lo que los distingue es la estabilidad.
2. **La diferencia de estabilidad se puede escribir de forma exacta, y la comprobé en estados reales.**
   - El coeficiente de V contiene un término de energía, (P″/P)·⟨ΔV⟩ con P″ < 0, que aleja la cuerda del armónico cuando el maestro sube en promedio la energía de la cuerda [D].
   - El de ln V no contiene ni energías ni intensidades [D].
   - En estados guardados de redes que ya están en los armónicos, el multiplicador local de V es repulsivo en promedio (15κ = −0,068) y el de ln V es restaurador (+0,315) [N, PH].
3. **La parte de fluctuaciones hay que rehacerla.**
   - El signo del efecto lo decide qué estado tiene las correlaciones más dispersas, no el segundo momento de Δc. Hay contraejemplos exactos con el mismo E[Δc²] y signo opuesto [D].
   - Además, la concentración en armónicos puede aparecer con ruido de media cero y sin ninguna rectificación [N, juguete].
4. **Hay resultados posteriores que el artículo 1 debe declarar (§4).**
   - El logaritmo no es necesario: la regla S y la variante con P constante también concentran.
   - La ventaja de aprendizaje de ln V sobre la regla lineal está sobre todo en el tamaño de los pasos y en terminar la afinación (G8, C13).
   - La regla no aproxima el gradiente (G10).
   - Según lo reportado en el encargo C14, en la red con 2 osciladores intermedios ninguna regla aprendió XOR. No lo he auditado.
5. **No encuentro una contradicción crítica que exija experimentos nuevos.** Hay un hueco de evidencia: todas las corridas de V en el continuo son de una sola semilla (42) [R]. Con un efecto tan grande (0/24 frente a 22–23/24, y 20–34 % frente a 98–99 % de cuerdas a < 0,01 λ) basta con declararlo.

## 1. Correcciones imprescindibles al título, objetivo e hipótesis

### 1.1 Título

**Problemas.**
- "*Selection by Contrastive Adaptation*" atribuye la selección al contraste, y eso no es así:
  - la relajación sin contraste con un solo patrón también concentra las longitudes (v1: 58,6 % con V y 86,3 % con ln V a < 0,05 λ, cadena discreta [R]);
  - los objetivos aleatorios también (ln V: 83–89 % a < 0,01 λ en el continuo [R]);
  - el contraste de V, que también es contrastivo, no concentra (20–34 % a < 0,01 λ) [R].
- No nombra el objeto real del artículo, que es V frente a ln V.
- "Selection" sugiere un mecanismo único, y hay varios: deriva media, ruido multiplicativo y la compuerta del maestro (§3, M2 y M7).

**Propuestas.**
- *Energy versus Log-Energy Contrast: Stability of Harmonic String Lengths in Adaptive Wave-Coupled Oscillator Networks*.
- *Observable-Dependent Stability of Harmonic String Lengths under Contrastive Adaptation in Wave-Coupled Oscillator Networks*. Esta conserva la línea de la v1 ("Observable-Dependent").

### 1.2 Objetivo

Dos ajustes:
- "Funciones booleanas" debe ser "XOR", y NAND solo en los saltos de frecuencia.
- Hay que separar la teoría exacta de la simulación.

**Propuesta.** "Caracterizar, en el modelo lineal continuo con extremos congelados, los puntos fijos y la estabilidad local de las longitudes de cuerda bajo reglas contrastivas construidas con V y con ln V. Comprobar en simulación cómo se relacionan con la concentración de longitudes en los armónicos y con el aprendizaje de XOR en una red con 16 osciladores intermedios."

### 1.3 Hipótesis

**Problemas.**
1. **Es trivial tal como está escrita.** Cambiar el observable cambia las segundas derivadas siempre; eso no se puede refutar.
2. **Mezcla dos cosas.** Un teorema (las condiciones cambian) y una afirmación empírica vaga ("favoreciendo").
3. **No dice qué término cambia ni en qué condiciones.**
4. **"Media longitud de onda" debe ser la del número de onda amortiguado:** λ_d = 2π/Re k = 36,650. En la nominal (36,667), r′ vale 4,7·10⁻⁴ y no se anula [N].
5. **Es retrospectiva.**
6. **Falta el aprendizaje.** El objetivo habla de aprendizaje y la hipótesis no. Hay que decir que la estabilidad de los armónicos no explica por sí sola el aprendizaje (§4, filas 6–8).

**Propuesta de texto.**

> **Pregunta (formulada a posteriori).** Las longitudes con k_r L = mπ son puntos fijos exactos de las reglas basadas en V y en ln V para cualquier estado de la red. ¿Por qué solo la regla de ln V concentra las cuerdas en ellas?
>
> **Resultado analítico.** En el armónico, el coeficiente de estabilidad de la regla de V es
> κ_V = (P″/P)·⟨ΔV⟩ + P·r″·⟨Δ(S c)⟩, con P″/P = −2|k|²/sinh²u < 0.
> Si el maestro sube en promedio la energía de la cuerda, el primer término la aleja del armónico. Además, ese término es Γ_m veces más sensible que el de correlación: Γ = 84; 21; 9,6; 5,5; 3,6 para m = 1…5.
> El coeficiente de ln V es κ_lnV = |k|²·⟨h(x_t) − h(x_s)⟩ y no depende ni de energías ni de intensidades.
>
> **Predicciones comprobables con los datos existentes.**
> (i) En estados de redes que ya están en los armónicos, el multiplicador local medio es repulsivo para V y restaurador para ln V.
> (ii) Eliminar el término de energía sin usar logaritmo (P constante) recupera la concentración en los armónicos, pero no todo el aprendizaje.

**Las dos predicciones se cumplen.**
- (i) se cumple en la §6 de este informe [N, PH].
- (ii) se cumple en los controles del continuo con semilla 42 [R]:

| Regla | Distancia media a armónicos | Redes perfectas |
|---|---|---|
| P constante | 0,014 λ | 7/24 |
| V | 0,124 λ | 0/24 |
| ln V | 0,0023 λ | 23/24 |

**Hay que decirlo en el texto:** esta formulación se estableció después de los experimentos originales y de las auditorías posteriores. No es un registro previo.

**Notación.**
- x = (−1)^m·c es la correlación de los extremos orientada al armónico m.
- u = Im(k)·L_m.
- h(x) = 1/(1 − x/cosh u), función creciente y convexa.
- Λ_m = 1 + 2/sinh²u.
- c_crit = 2·cosh u/(1 + cosh²u).

## 2. Cambios necesarios en el esquema

- **Abstract.**
  - Quitar "fluctuation-induced" y "two mechanisms".
  - Dar las cifras del continuo, con el número de semillas de cada regla.
  - Distinguir lo exacto de lo simulado y declarar los límites.
- **1. Introduction.**
  - Incluir los antecedentes más cercanos de C2:
    - retardos adaptativos y plasticidad de retardos en redes de osciladores;
    - enganche a resonancia tipo PDH;
    - transiciones inducidas por ruido multiplicativo.
  - Formular la pregunta como retrospectiva (§1.3).
  - Presentar la aportación como un caso de estudio exacto, no como un algoritmo de aprendizaje.
- **2.1 Modelo.**
  - El modelo principal es el continuo.
  - Declarar: extremos congelados, régimen lineal de pequeña amplitud y derivadas tomadas de tablas.
- **2.2 Protocolo.** Declarar en Métodos, y no solo al final:
  - la compuerta del maestro de 35°;
  - que las dos ramas de igual duración parten del mismo estado. Eso es una réplica que un sistema físico no tiene (Reglas de Oro, regla 1).
- **3.1 Energía.**
  - V es la energía potencial elástica media con la tensión de almacenamiento T. No incluye la energía cinética ni la parte viscosa.
  - Enumerar las hipótesis de M1.
- **3.2 → "Existencia".**
  - Los armónicos son puntos fijos de todas las reglas.
  - P′ también se anula en las antirresonancias.
  - Si la red no activa al maestro en ningún ejemplo, toda configuración es punto fijo.
  - Los armónicos son los de λ_d.
- **3.3 → "Estabilidad local: un coeficiente por regla".**
  - Fórmulas de M3, que incluyen la relajación con c_crit.
  - En el armónico, la derivada total coincide con la de extremos congelados, y el Jacobiano es diagonal cuando todas las cuerdas están en armónicos.
  - Umbrales del mapa discreto, que dependen de m.
  - Criterio estocástico: E ln|1 − 15κ| < 0.
- **3.4 → "Fluctuaciones".**
  - Condición exacta de deriva media.
  - Contraejemplos.
  - Ruido multiplicativo.
  - Qué pueden separar los datos y qué no (M6, M7).
- **3.5 (nueva) → "Qué no es la regla".**
  - No es un gradiente.
  - Fuera de los armónicos, la derivada total y la congelada difieren.
  - Su medida física no está demostrada (M8).
- **4.1 Validación.**
  - Continuo frente a discreto.
  - El término de extremo de la cadena discreta explica el paso de 91 a 116 de 120 redes (G1) [R].
  - Todos los resultados principales deben venir del continuo.
- **4.2 V frente a ln V.**
  - Concentración y XOR, con las semillas de cada regla.
  - Robustez de V: falla igual con tanh, lineal y recorte duro (G3), y con la ganancia calibrada de G5, fase C [R].
  - Ablación con P constante.
  - Multiplicadores locales en el mismo estado [PH].
- **4.3 Controles.**
  - Objetivos aleatorios, proyección a armónicos, BPTT.
  - Relajación con uno y con varios patrones, explicada con c_crit.
  - La relajación de V y la de ln V tienen el mismo signo local (M4). Por tanto, la diferencia 58,6 % frente a 86,3 % no puede venir de la condición de estabilidad.
- **4.4 Saltos de frecuencia.**
  - La Tabla III de la v1 es de la cadena discreta con el término de extremo.
  - En el continuo solo existe el salto ascendente, con una semilla.
  - El salto descendente hay que etiquetarlo como discreto o retirarlo.
- **5. Discusión.**
  - Separar lo demostrado [D], lo observado [N] y lo interpretado [I].
  - Remitir al artículo 2 con las evidencias contrarias o limitantes de §4.

## 3. Afirmaciones matemáticas que requieren especial vigilancia (registro)

Cada entrada parte de la ecuación original de la cuerda:
- (T + iωρη_in)·y″ + ρ(ω² − iω·γ_air)·y = 0, con y(0) = a e y(L) = b.
- V = (T/4)·A²·∫|y′|² dx.

### M1. Energía: V = P(L)·S·(1 + r(L)·c), con R real, P > |R| y |r| < 1 [D, N]

- **Condiciones.** Régimen lineal, cuerda uniforme y simétrica, fasores de los extremos fijos. V es la energía potencial elástica media, sin la energía cinética.
- **Comprobación.**
  - Cuadratura directa en 200 casos al azar: error relativo ≤ 2,6·10⁻¹⁴.
  - Parte imaginaria de la integral cruzada ≤ 10⁻¹².
  - |r| máximo = 0,988.
- **Contraejemplos.**
  - La cadena discreta N = 100 añade un término de extremo (G1) [R].
  - En la cuerda no lineal 2D con A = 0,1, el signo de ∂_L ln V coincide con el lineal solo en el 66,7 % cerca de las resonancias (v1) [R].
- **Formulación permitida.** "En el modelo lineal continuo de pequeña amplitud…". No extender a la cuerda no lineal.

### M2. Puntos fijos armónicos: P′ = R′ = r′ = 0 en k_r L = mπ, con cualquier amortiguamiento [D, N]

- **Comprobación.**
  - Con 50 dígitos, max|P′|/P = 4,7·10⁻⁵⁰ y max|r′| = 2,5·10⁻⁵¹ (m = 1…9).
  - En [14, 178], r′ y R′ solo se anulan en los armónicos.
  - P′ se anula también en k_r L = (m + ½)π. Allí R′ y r′ valen ≥ 0,086, así que no son puntos fijos de los contrastes.
- **Consecuencia [D].** Todas las reglas hechas con derivadas a extremos congelados tienen los armónicos como puntos fijos, para cualquier estado. **La existencia no distingue reglas.**
- **Vigilar.**
  - Son armónicos de λ_d, no de la λ nominal.
  - En la simulación, las tablas desplazan los ceros ≤ 5·10⁻⁵ unidades de longitud (≈ 1,5·10⁻⁶ λ). La cadena discreta N = 100 los desplaza mucho más: hasta ~10⁻² λ en m = 8 (G4) [R].
  - Con el maestro inactivo en todos los ejemplos, g = 0 para toda L. Las redes ya correctas quedan congeladas donde estén.
  - Los ceros de r delimitan celdas geométricas, no cuencas dinámicas de una regla.
- **Antecedente del error.** El "P′ ≠ 0 en L\*" de la v1 (§3.4) es falso. Ese texto lo redacté yo (Claude) y lo repetí en C4 §4.

### M3. Coeficientes de estabilidad local en el armónico [D, N]

Con g ≈ −κ·ε cerca de L\*, el mapa es ε ← (1 − 15κ)·ε, donde 15 = 1,5·10 es la pendiente de 1,5·tanh(10g) en el origen.

| Regla | κ (restaura si κ > 0) |
|---|---|
| Relajación de V (un estado) | P·(\|k\|²/cosh u)·Λ_m·S·(x_s − c_crit) |
| Relajación de ln V (un estado) | \|k\|²·(h(x_s) − Λ_m), del mismo signo que la de V |
| Contraste de V | (P″/P)·⟨ΔV⟩ + P·r″·⟨Δ(Sc)⟩ = P·(\|k\|²/cosh u)·Λ_m·⟨Δ[S(x − c_crit)]⟩ |
| Contraste de ln V | \|k\|²·⟨h(x_t) − h(x_s)⟩ |
| Contraste lineal (referencia) | (\|k\|²/cosh u)·⟨x_t − x_s⟩ |

- **Comprobación.** 60 estados al azar (1–4 ejemplos, m = 1…9): −dg/dL numérico frente a la fórmula, error ≤ 4·10⁻¹⁷. La forma de energía de κ_V: ≤ 2·10⁻⁵⁰.
- **Derivada congelada frente a derivada total.**
  - En el armónico son idénticas, aunque los estados dependan de L (error 7·10⁻⁵⁰). Como P′, R′ y r′ se anulan allí, el término de respuesta del estado desaparece [D].
  - Por la misma razón, el Jacobiano es diagonal cuando todas las cuerdas están en armónicos [D].
  - Fuera del armónico difieren. A 3 unidades, la de ln V cambia incluso de signo: +0,0058 la total frente a −0,0054 la congelada [N].
- **Vigilar.**
  - Umbrales del mapa: 0 < 15κ < 2, y monótono si 15κ < 1.
  - r″ = |k|²/cosh u_m depende de m; la v1 usó q² para todos.
  - Con κ aleatorio, la condición correcta es la estocástica: E ln|1 − 15κ_n| < 0 (M7).

### M4. Relajación sin contraste [D, N]

- **Restaura si y solo si x_s > c_crit.** Valores de c_crit:

| m | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|
| c_crit | 0,99993 | 0,99889 | 0,99461 | 0,98394 | 0,96373 |

  Es decir, solo con enganche casi perfecto: amplitudes iguales y fase 0 para m par, o π para m impar.
- **Para un estado, V y ln V tienen siempre el mismo signo local:** 200 000 de 200 000 casos [D, N], porque (ln V)″ = V″/V en un punto estacionario.
- **Con varios patrones, las condiciones de V y de ln V ya no coinciden.**
  - V: E[S·(x − c_crit)] > 0.
  - ln V: E[h(x)] > Λ_m.
- **En estados XOR situados en armónicos, el 0,0 % cumple la condición** [N]. La relajación aleja las cuerdas hacia las antirresonancias, donde P′ = 0 y hay punto fijo si ⟨S·c⟩ = 0. Eso es coherente con el Grupo D de la v1.
- **Formulación.** La organización armónica con un solo patrón exige enganche casi perfecto. La diferencia V frente a ln V con un patrón no puede atribuirse a la condición de estabilidad.

### M5. Contraste de V frente a contraste de ln V [D, N, PH]

- **Lo exacto.**
  - Con extremos congelados, el contraste de ln V no depende de S ni de P(L) [D].
  - |P″/P| / |r″| = Γ_m = 2·cosh u/sinh²u [D].
- **Signo de V frente a ln V.**
  - Con un solo ejemplo y ΔS = 0, coinciden siempre [D].
  - Con ΔS ≠ 0 pueden discrepar. Contraejemplo con m = 2, S_s = 1, x_s = 0, S_t = 1,2, x_t = 0,1: κ_V = −2,1·10⁻² (repele) y κ_lnV = +3,1·10⁻³ (atrae).
  - Con cuatro ejemplos discrepan en el 18–23 % de estados al azar.
- **En estados guardados de G7.** Son 10 583 cuerdas en armónico con señal, de la trayectoria F en los pasos 99 y 199 [N, PH]:

| Regla | Cuerdas en las que restaura | 15κ medio |
|---|---|---|
| V | 51 % | −0,068 (término de energía −0,073; término de correlación +0,005) |
| V sin el término de amplitud | 60 % | — |
| ln V | 73 % | +0,315 |

  - Además, ΔS > 0 en el 82 % de los ejemplos activos.
  - ΔV > 0 solo en el 43 %, pero las subidas pesan más que las bajadas.
  - Las trayectorias S y L dan el mismo patrón (§6).
- **Formulación permitida.** "La regla de V incluye un término proporcional al cambio medio de energía que, en el pico de resonancia, aleja la cuerda del armónico. El logaritmo elimina ese término". No escribir que "el logaritmo es necesario": S y P constante también lo eliminan.

### M6. Fluctuaciones: condición exacta de deriva media [D, N]

- **Condición.** ln V restaura en media si y solo si E[h(x_t)] > E[h(x_s)], donde h es creciente y convexa.
- **Con E[Δx] = 0, decide la dispersión, no E[Δc²]:**
  - restaura si las correlaciones con maestro están más dispersas (orden convexo);
  - aleja si lo están las libres;
  - es nula si son intercambiables.
- **Contraejemplos exactos** (m = 2):

| Caso | E[Δc²] | E[h(x_t) − h(x_s)] |
|---|---|---|
| (a) libre fijo, con maestro = libre ± 0,4 | 0,16 | +0,56: restaura |
| (b) con maestro fijo, libre = con maestro ± 0,4 | 0,16 | −0,56: aleja |
| (c) intercambiables | 0,64 | 0 |

- **La fórmula de segundo orden de la v1 (§3.3) solo vale si E[Δc | c_s] = 0** y |Δc| ≪ 1 + r·c_s, que es el caso (a).
- **La "clase atractora" de G5 se calculó en un único escenario de tipo (a)** [R]: c libre = 0 y c con maestro = ±0,7.
- **El reparto A₁ + A₂ depende de la referencia y no son dos mecanismos** (C7, C8). En G7, P (solo A₁) dio 0/120, y R (solo A₂) cuantizó el 95 % y dio 0/120.

### M7. Ruido multiplicativo [D, N]

- **Por qué importa.** Como r′(L\*) = 0 en cualquier estado, el armónico es punto fijo en cada realización. Por eso, fluctuaciones de κ con media cero ya dan convergencia casi segura, con exponente ≈ −Var(15κ)/2.
  - Por ejemplo, con 1 ± 0,1 el exponente es −0,005 por paso, y queda un factor 0,08 tras 500 pasos.
- **Juguete:** una cuerda con g = −r′(L)·ξ, sin red [N].
  - Con ξ de media cero, quedan a < 0,01 λ el 11 % (σ = 0,1) y el 64 % (σ = 0,3) de las cuerdas. Al azar sería el 4 %.
  - Un sesgo de signo fijo selecciona una paridad: 100 % impares.
  - Una deriva media repulsiva de 0,05 lo suprime (0,4 %). Una de 0,01 no lo suprime (39 %).
- **En los estados reales de ln V domina la deriva media.** E ln|1 − 15κ| = −0,33, frente a −0,010 de la parte de ruido. Es una aproximación con la distribución entre cuerdas [N, PH].
- **Consecuencia.** La fracción de cuerdas a < 0,01 λ no distingue entre rectificación, deriva debida a la tarea y ruido multiplicativo. La cuantización con objetivos aleatorios no es, por sí sola, prueba de rectificación.

### M8. Lo que la regla no es [D, R]

- **No es la derivada de una energía de la red ni un gradiente.**
  - La dinámica no es un flujo gradiente: M es simétrica compleja, con parte reactiva, y los osciladores tienen ciclo límite.
  - Por eso no vale el teorema de equilibrium propagation.
- **G10/C12** [R]:
  - coseno con el gradiente exacto ≤ 0,04;
  - acuerdo de signo del 49–54 %;
  - F sube la pérdida en el 30–54 % de las redes con señal.
- **Simulación frente a sistema físico.**
  - La derivada a extremos congelados se calcula con tablas del modelo. Su medida física no está demostrada: en la v1, las sondas con extremos libres dieron 9/24 y 0/24 (exploratorio) [R].
  - Las dos ramas desde el mismo estado son una réplica que un sistema físico no tiene.

## 4. Contradicciones con resultados posteriores

| # | Afirmación (v1 o propuesta) | Resultado posterior | Qué hacer |
|---|---|---|---|
| 1 | "∂_L V no conserva los puntos fijos armónicos; P′ ≠ 0 en L\*" (v1 §3.4) | Falso: P′ = R′ = 0 exactos (M2). V falla por estabilidad (M5) | Corregir y publicar una fe de erratas de la v1 |
| 2 | "Dos mecanismos: cancelación y rectificación" (v1, resumen y §5) | El reparto depende de la referencia. P: 0/120. R: 95 % cuantizado y 0/120 (G7) | Eliminar; usar κ_lnV exacto (M3, M6) |
| 3 | "El segundo momento estabiliza en todo m" (v1 §3.3) | Condicional; contraejemplo (b) de M6 | Reescribir como condición de dispersión |
| 4 | "La organización armónica es propiedad de la regla ln V" (v1 §4.1) | También concentran L (64,6 %), S (99,3 %), R (95 %), P constante y la relajación con un patrón | "Propiedad de las reglas sin término de energía; la más fuerte en ln V" |
| 5 | "El logaritmo" como causa | S, sin logaritmo: 116/120 (G7). Con P constante se recupera la concentración | Decir que el logaritmo es suficiente, no necesario |
| 6 | Explicar el XOR por la estabilidad de los armónicos | G8: el tamaño del paso pesa más que la dirección (LF 107, FL 67, FF 109). C13: la mayor parte de F−L es terminar de afinar. En los armónicos, el 15κ medio de ln V es 26–46 veces el de L, según la trayectoria [N] | No atribuir el aprendizaje a la condición de estabilidad; remitir al artículo 2 |
| 7 | La cuantización como indicio de aprendizaje | Objetivos aleatorios, proyección a armónicos, R, y salto descendente (3/24 pese a la concentración) | Mantener los controles y decirlo de forma explícita |
| 8 | "ln V permite resolver XOR" | BPTT resuelve sin cuantizar. Con 2 osciladores intermedios, todas las reglas 0/120 y hay soluciones no armónicas (encargo C14, **no auditado**) | Restringir a H = 16; declararlo cuando esté auditado |
| 9 | Alineación con el gradiente | G10: casi ortogonal | Nada de "aproximación del gradiente" |
| 10 | 91/120 (v1) | Cadena discreta con término de extremo; el continuo da 116/120 (G1) y 119/120 (G7) | Usar el continuo y explicar la diferencia |
| 11 | Saltos de frecuencia (Tabla III) | Cadena discreta. En el continuo solo hay salto ascendente, 1 semilla | Etiquetar o retirar el salto descendente |

## 5. Separación de los dos artículos

**Es legítima si se cumplen cinco condiciones.**
1. **Cada artículo con su propia pregunta.**
   - Artículo 1: por qué V no mantiene los armónicos y ln V sí. Se responde con M3 y M5.
   - Artículo 2: qué parte de la normalización explica el aprendizaje.
2. **El artículo 1 no explica la diferencia de aprendizaje entre V y ln V** (0/24 frente a 116/120), y debe decirlo. Esa diferencia tiene al menos dos componentes:
   - quitar el término de energía;
   - el reparto por ejemplo 1/(D_s·D_t), con sus tamaños de paso (artículo 2).
3. **Declarar en el artículo 1, con una frase y una cifra cada uno, los resultados de §4, filas 4–9.** La separación editorial no permite omitirlos.
4. **No contar dos veces las mismas simulaciones.** Si G7 aparece en los dos artículos, se cita como el mismo conjunto de datos.
5. **Mismo modelo y misma versión del código en ambos.** Referencias cruzadas, y una fe de erratas o nota de versión en la v1 de Zenodo.

**Aportación diferenciada del artículo 1.** Es un caso de estudio exacto:
- puntos fijos comunes;
- coeficientes de estabilidad en forma cerrada, con c_crit y el término de energía;
- la disociación entre cuantización y aprendizaje.

La novedad es modesta (C2, veredicto PIVOT), y para una nota técnica es suficiente. El artículo 2 conserva la aportación sobre el mecanismo del aprendizaje.

## 6. Resumen de las comprobaciones de esta auditoría

| Comprobación | Resultado |
|---|---|
| Energía cerrada frente a cuadratura | error ≤ 2,6·10⁻¹⁴ |
| P′, R′, r′ en k_r L = mπ (50 dígitos) | ≤ 5·10⁻⁵⁰; en la λ nominal, r′ = 4,7·10⁻⁴ |
| Fórmulas de r\*, r″, P″/P, R″, c_crit, Λ, Γ | error ≤ 4·10⁻¹⁷ |
| Fórmulas de κ de las 5 reglas (60 estados al azar) | error ≤ 4·10⁻¹⁷ |
| Derivada total = congelada en el armónico | error 7·10⁻⁵⁰; fuera, distintas e incluso de signo opuesto |
| Relajación: mismo signo con V y ln V | 200 000 de 200 000 |
| Contraste con un ejemplo y ΔS = 0: mismo signo | 100 %; con ΔS ≠ 0, 94,5 % |
| Rectificación: (a), (b), (c) | +0,56; −0,56; 0 |
| Ruido multiplicativo, juguete | 11–64 % a < 0,01 λ sin deriva media (al azar, 4 %) |
| Mismo estado en armónicos (G7): restauran V / ln V / L | 51 % / 73 % / 60 % (trayectoria F); 48 % / 83 % / 68 % (trayectoria L) |
| 15κ medio de V / ln V / L | −0,068 / +0,315 / +0,007 (trayectoria F) |

## 7. Errores propios y límites de esta auditoría

**Errores propios.**
- El error "P′ ≠ 0" de la v1 estaba en la sección 3, que redacté yo, y lo repetí en C4 §4.
- La frase "el segundo momento estabiliza en todo m" también es mía. Es condicional (M6).

**Límites.**
- Las cifras marcadas [R] no las he recalculado: G1, G3, G4, G5, los controles del continuo, la v1 y lo que el encargo C14 reporta sobre la red de 2 osciladores intermedios.
- El análisis en el mismo estado (§6) es post hoc. Usa la distribución entre cuerdas en un instante como aproximación de la distribución a lo largo del entrenamiento. "Restaura en este paso" no es lo mismo que "es estable".
- El juguete es de una cuerda, con ruido independiente de L. Sirve como contraejemplo, no como modelo de la red.
- No he comprobado las afirmaciones del modelo discreto (G4) ni las de la cuerda no lineal 2D.
