# C12 — Auditoría independiente de G10: gradiente exacto frente a F, L y S

**Estado a 24 dic 2026: completa.**

| Punto pedido | Resultado |
|---|---|
| 1. Derivación del gradiente y su implementación, con las derivadas de las impedancias interpoladas | **Correctas** (§1) |
| 2. Reproducir la semilla 60413 | **Reproducida** (§2) |
| 3. Comparación de mejoras con desplazamientos de igual norma | **Bien hecha**, con dos matices de lectura (§3) |
| 4. Asimetría del Jacobiano frente a la alineación baja | **La asimetría no explica la alineación baja** (§4) |
| 5. ¿Leer F como aproximación útil del gradiente, quizá precondicionada? | **Abandonar esa lectura** (§5) |
| 6. Demostrado frente a abierto | Tabla en §6 |

**Marcas:** [D] demostrado (álgebra exacta) · [N] comprobado sobre datos guardados · [PH] análisis post hoc · [H] hipótesis.

**Reglas de esta auditoría.**
- No he tocado el modelo, el manuscrito, `main` ni las ramas de experimentos.
- No he entrenado nada ni he diseñado experimentos nuevos.
- No he ejecutado el código de CG: lo he leído. Reimplementé la red continua de G7 a partir de sus ecuaciones, sin importar nada del modelo ni de CG.
- Mis cálculos son de cuatro tipos: repeticiones de las instantáneas guardadas, derivadas, diferencias finitas y álgebra lineal sobre estados guardados.

**Datos e integridad.**
- Rama `experiment/g10-exact-gradient` (commit `794a907`), carpeta `audit/g10-exact-gradient`.
- `sha256sum -c G10_frozen_SHA256SUMS`: 11 de 11 correctos (protocolo, `g10_check.py` y el código de G7).
- El zip reconstruido con sus 16 partes coincide con el hash del README. Tiene 45 archivos y ninguna ruta insegura.
- Los 15 archivos de ejecuciones de G7 y los 9 archivos de código de G7 que trae el paquete son idénticos byte a byte a los de G7 (`4c43f6d`).

## 0. Resumen y decisión

**Decisión: abandonar la lectura "F es una aproximación útil del gradiente de la tarea, quizá precondicionada".**
- En este modelo y con este protocolo, F no sigue el gradiente muestra a muestra. Una muestra es una red con las fases iniciales y el desafinado de una lección.
- Lo único que queda es un sesgo medio débil hacia la bajada en los pasos intermedios del entrenamiento, y L lo tiene igual.
- Por tanto, la ventaja de F en G7 (119 de 120 redes perfectas, frente a 45 de 120 con L) no viene de seguir mejor ese gradiente.

1. **Derivación e implementación correctas [D, N].**
   - Calculé el gradiente con un método distinto del de CG: modo directo (tangentes) frente a su modo inverso (adjunto). Coinciden con un error relativo de 9·10⁻¹³ como mucho.
   - Frente a diferencias finitas dentro de las celdas de la tabla, el error relativo mediano es del orden de 10⁻⁹.
   - La derivada de las impedancias es la pendiente exacta de la interpolación lineal. Difiere de la derivada analítica de la cuerda continua en un 0,3 % en mediana y un 2,3 % como máximo. Es el gradiente del modelo tabulado, como dice el protocolo.
2. **Semilla 60413 reproducida [N].** Estados, reglas, gradientes, métricas, prueba de un paso y Jacobiano coinciden con un error de 4·10⁻¹¹ o menos. La tabla principal del informe de CG sale igual, con su precisión impresa, desde los arrays de las 5 semillas.
3. **Comparación a igual norma [N].** Está bien implementada. Dos matices de lectura:
   - Con pasos tan pequeños (RMS 0,01), si la pérdida baja o sube coincide con el signo del producto escalar entre el paso y el gradiente en el 96–99 % de los casos. Repite esa medida; no aporta una prueba independiente.
   - Los porcentajes bajos de F en los pasos 199 y 499 (46,7 % y 38,3 %) vienen sobre todo de redes sin señal: 36 y 47 de 120, que ya no activan el maestro en ningún ejemplo. Entre las redes con señal, F hace bajar la pérdida en el 67 % y el 63 %.
   - En mediana, F consigue entre el −2 % y el +4 % de lo que baja la pérdida con el gradiente exacto, igual que L y S.
4. **Asimetría [D, N, PH].**
   - J − Jᵀ viene entero de la parte imaginaria de M: la impedancia reactiva de las cuerdas más el desafinado.
   - La parte de las cuerdas cae porque el entrenamiento lleva las longitudes a los armónicos. Allí la entrada de una cuerda en M es casi real: su parte imaginaria es el 3,4 % de su módulo.
   - Al final, la asimetría la pone sobre todo el desafinado aleatorio que el protocolo introduce en cada lección: sin él, baja de 0,181 a 0,062.
   - La asimetría no se asocia con la alineación entre redes (\|ρ\| ≤ 0,19).
   - En los estados estacionarios y estables, un estimador que ignora la asimetría (J⁻¹ en lugar de J⁻ᵀ) sigue alineado con el gradiente. Su coseno mediano es 0,99 en las trayectorias F y S, y 0,89–0,96 en L. La asimetría no basta para explicar cosenos de 0,03.
5. **Precondicionado [D, N].**
   - Ningún precondicionador definido positivo puede convertir en bajada una dirección que sube, y uno diagonal positivo conserva los signos.
   - F apunta cuesta arriba en el 30–54 % de las redes con señal, y coincide en signo con el gradiente en el 49–54 % de las cuerdas, como una dirección al azar.

## 1. Punto 1 — Derivación e implementación

### 1.1 Qué se deriva

- **Estado.** Por ejemplo, u ∈ ℂ²⁰:
  - nodos 0–2 forzados (las dos entradas y la referencia);
  - nodos 3–18 ocultos;
  - nodo 19, la salida.

  Hay 65 cuerdas.
- **Paso de Euler.** u_{n+1} = u_n + h·f(u_n; ℓ), con h = 0,09 (= 0,5 × 0,18).
  - En los nodos libres, f(u) = u·M(ℓ) + (μ(1 − \|u\|²) − γ)·u, con μ = 0,5 y γ = 0,05. En los forzados, f = 0.
- **Matriz de acoplamiento.** M(ℓ) = −(i/ω)·Σ_k [s(ℓ_k)(e_a e_aᵀ + e_b e_bᵀ) + x(ℓ_k)(e_a e_bᵀ + e_b e_aᵀ)] + i·diag(desafinado), donde a y b son los extremos de la cuerda k.
  - s y x son la interpolación lineal (`np.interp`, parte real e imaginaria por separado) de tablas de 6000 puntos en [12, 180].
  - Las tablas son las de la impedancia de la cuerda continua, −Cq·cot(qℓ) y Cq/sin(qℓ), multiplicadas por el grosor.
- **Duración.** Asentamiento de hasta 778 pasos con parada temprana, y luego 306 pasos libres. En los 75 lotes la parada temprana no se activó nunca: siempre fueron 778 pasos. Por eso, fijar el número de pasos al derivar no cambia nada.
- **Pérdidas.** La de fase, ℓ = 1 − Re(z·y)/√(\|z\|² + 10⁻²⁴), y el error cuadrático ½\|z − y\|². Se miden en la salida al final, con y = ±1. No hay maestro.

### 1.2 Comprobación de la derivación [D]

Comparé término a término el adjunto de `g10_check.py` (líneas 39–53) con mi propia derivación:

| Término | CG | Comprobación |
|---|---|---|
| Convención | g = ∂ℓ/∂Re u + i·∂ℓ/∂Im u | igual |
| Pérdida de fase | −y/r + y·Re(z)·z/r³ | igual. Usa Re(z·y) y no Re(z·ȳ); es equivalente porque y es real |
| Error cuadrático | z − y | igual |
| Acoplamiento lineal | g·M^H | igual: el adjunto de u ↦ u·M es g ↦ g·M^H |
| Regulación de amplitud | s·g − 2μ·u·Re(ḡ·u), con s = μ(1 − \|u\|²) − γ | igual |
| Nodos forzados | la cotangente del incremento se anula | igual |
| Longitudes, por cuerda k con extremos a, b | Re[ḡ_a(u_a s′ + u_b x′) + ḡ_b(u_b s′ + u_a x′)] | igual |
| s′, x′ | pendiente del tramo de la tabla × (−i/ω) | igual |

### 1.3 Derivadas de las impedancias interpoladas [N]

- **Qué pendiente usa.** La pendiente exacta del tramo lineal; en un nodo de la tabla, la del tramo de la derecha. Ninguna de las 23 400 longitudes de las instantáneas cae en un nodo. Las diferencias finitas dentro del tramo coinciden con esa pendiente a 5·10⁻⁹.
- **Qué gradiente es.** Es la derivada del mapa numérico, como dice el protocolo.
  - En esas longitudes, la pendiente de la tabla difiere de la derivada analítica de la cuerda continua un 0,3 % en mediana, un 1,2 % en el percentil 99 y un 2,3 % como máximo.
  - Hay que decirlo así: es el gradiente del modelo tabulado, no el del modelo continuo exacto. La diferencia es pequeña frente a lo que se discute aquí.
- **Cambios de pendiente.** La interpolación hace que el mapa sea lineal a trozos en cada longitud, y la pendiente cambia cada 0,028. La prueba de un paso cruza a veces esas fronteras, pero evalúa el mapa real, así que es correcta.
- **Las reglas usan otra derivada.** F, L y S derivan las tablas P y R con `np.gradient`. Eso no afecta al gradiente.

### 1.4 Verificación numérica independiente [N]

Script: `c12_gradient_check.py`. Usa el modo directo: propaga las tangentes du/dℓ_k de las 65 cuerdas a la vez durante los 1084 pasos. Cubre 15 lotes (3 trayectorias × 5 instantáneas), cada uno de 24 redes × 4 ejemplos.

| Medida | Peor caso |
|---|---|
| Gradiente de fase: mi modo directo frente al modo inverso de CG (error relativo por ejemplo, en norma) | 8,8·10⁻¹³ |
| Ídem, error cuadrático | 3,2·10⁻¹³ |
| Mi gradiente frente a diferencias finitas centradas dentro del tramo (una dirección al azar por red, dos tamaños de paso): mediana del error relativo | 3,7·10⁻⁹ |
| Ídem, percentil 95 | 2,2·10⁻⁷ |

- **Un caso aislado.** En el peor caso (trayectoria F, paso 99), el error absoluto de las diferencias finitas es 1·10⁻³ con el paso ε y 1·10⁻⁵ con ε/10.
  - El error baja como ε²: es el truncamiento de una pérdida muy curvada, no un fallo del gradiente.
- **Validación de CG.** Sus registros (9 lotes) dan lo que dice su informe: mediana de medianas 1,48·10⁻⁹, mayor percentil 95 de 1,44·10⁻⁷ y error absoluto máximo de 5,99·10⁻⁶.

**Conclusión.** La derivación y la implementación son correctas, como gradiente exacto del mapa de Euler con las tablas interpoladas, el número de pasos fijo y sin maestro.

## 2. Punto 2 — Reproducción de la semilla 60413

| Qué | Resultado |
|---|---|
| Desafinado y longitudes de las 15 instantáneas | idénticos bit a bit |
| Fases iniciales u0 | iguales a 1,6·10⁻¹⁶. Solo cambia el último bit de la exponencial compleja, que depende de la versión de NumPy |
| Estados asentado y libre frente a las instantáneas de G7 | ≤ 1,4·10⁻¹³. 778 pasos de asentamiento en los 15 lotes; máscara del maestro idéntica |
| Reglas F, L y S desde los estados guardados | ≤ 4,5·10⁻¹⁴ frente a CG y ≤ 2,9·10⁻¹⁴ frente a la señal guardada en G7. Identidad F = media(d ln V libre − d ln V con maestro) a 6·10⁻¹⁶ |
| Gradientes por ejemplo, de fase y cuadrático | ≤ 8,8·10⁻¹³ relativo |
| Coseno, acuerdo de signos y producto positivo, por paso y regla | iguales a la entrada `per_seed` de `G10_results.json` en los 4 decimales |
| Prueba de un paso: pérdidas antes y después, y movimientos | ≤ 6,6·10⁻¹⁴ |
| Asimetría del Jacobiano y residuo | ≤ 3,9·10⁻¹¹ y ≤ 1,3·10⁻¹² relativo |

- **Las 5 semillas.** Recalculé desde los arrays de CG la tabla principal de su informe: coinciden todas las entradas, con su precisión impresa. Las otras 4 semillas no las recalculé desde cero; uso sus arrays en §3–§5.
- **Congelación.**
  - Los hashes de `G10_PROTOCOL.md` y `g10_check.py` coinciden.
  - El registro muestra una sola pasada: los 75 lotes con `replay=0` y 778 pasos, y las 15 ejecuciones terminadas.
  - A diferencia de G9, no hay forma de comprobar por fechas que el protocolo se congeló antes de los resultados.
    - Protocolo, código y resultados entraron en el único commit de la rama (24 dic, 16:51 UTC).
    - El protocolo no está en el zip. Los resultados del zip llevan marcas internas de 16:48 a 16:50, sin zona horaria.

## 3. Punto 3 — Comparación con desplazamientos de igual norma

### 3.1 Qué hace

- Hay cuatro candidatos:
  - el gradiente exacto cambiado de signo, de la pérdida de fase media;
  - los pasos tanh de F, L y S.
- Cada uno se escala a norma 0,01·√65, es decir, RMS 0,01 por cuerda. Se recorta a [14, 178]; no se recortó ninguna cuerda.
- Después se reevalúa la pérdida con las mismas fases iniciales, el mismo desafinado y el mismo número de pasos.
- No hay búsqueda del tamaño de paso ni ganancia adaptativa, como pide el protocolo.

### 3.2 Qué mide en realidad

- Con un movimiento pequeño m, el cambio de la pérdida es aproximadamente ∇ℓ·m.
- En la trayectoria F, el signo del cambio medido coincide con esa predicción en el 97,5 %, 95,8 %, 96,3 %, 98,8 % y 97,3 % de las redes con señal (pasos 0, 49, 99, 199 y 499).
  - El tamaño del cambio se predice peor: la correlación entre el cambio predicho y el medido va de 0,35 (paso 99) a 0,98.
- Por tanto, "la pérdida baja" equivale casi siempre a "producto escalar positivo". La prueba de un paso no es independiente del coseno: es su versión con un paso finito pequeño.
- **Escala.** Los pasos reales de F durante el entrenamiento tienen RMS 0,53, 0,19, 0,088, 0,044 y 0,002 en esos pasos (mediana de las redes con señal). La prueba es local: no dice qué pasa con pasos del tamaño de los de entrenamiento al principio.

### 3.3 Las redes sin señal

Trayectoria F, 120 redes por fila:

| Paso | Sin señal | F mejora, sobre 120 (informe) | F mejora, entre las que tienen señal | F apunta cuesta abajo (producto positivo) |
|---|---|---|---|---|
| 0 | 0 | 45,8 % | 45,8 % | 45,8 % |
| 49 | 2 | 66,7 % | 67,8 % | 65,3 % |
| 99 | 11 | 61,7 % | 67,9 % | 69,7 % |
| 199 | 36 | 46,7 % | 66,7 % | 67,9 % |
| 499 | 47 | 38,3 % | 63,0 % | 63,0 % |

- **Quiénes son.** Las redes sin señal son exactamente las que no activan el maestro en ninguno de sus 4 ejemplos: todas sus salidas están a menos de 35° de la respuesta. F se para ahí, pero la pérdida de fase sigue teniendo gradiente.
- **Cómo las cuenta el informe.** Como "no mejora", y lo declara. Es una elección legítima, pero el 46,7 % y el 38,3 % no significan que F apunte mal en la mayoría de las redes.

### 3.4 Cuánto mejora

Mediana, por red, de la fracción de la bajada del gradiente exacto que consigue cada regla con la misma norma (entre las redes en que la regla se mueve):

| Paso | F | L | S |
|---|---|---|---|
| 0 | −1,8 % | +1,6 % | −1,4 % |
| 49 | +3,2 % | +3,3 % | +3,5 % |
| 99 | +4,4 % | +2,6 % | +4,1 % |
| 199 | +1,7 % | +1,5 % | +1,6 % |
| 499 | +1,3 % | +0,5 % | +1,6 % |

En primer orden, esa fracción es el coseno. Cuadra con cosenos de 0,01 a 0,04.

### 3.5 Lectura

- **Lo que se sostiene.** La conclusión de CG: ninguna de las tres reglas sigue el gradiente. Las tres tienen un sesgo débil hacia la bajada en los pasos intermedios, y F no es mejor que L.
- **Dos matices para el informe de G10:**
  1. "Fracción que mejora" y "producto positivo" son casi la misma medida.
  2. Hay que separar las redes sin señal de las que apuntan mal.

## 4. Punto 4 — Asimetría del Jacobiano y alineación baja

### 4.1 De dónde sale la asimetría [D]

- **Jacobiano complejo.** Con f = u·M + …, es Mᵀ. M es simétrica compleja, porque cada cuerda actúa igual sobre sus dos extremos, así que Mᵀ = M.
- **En coordenadas reales** (parte real e imaginaria de cada nodo libre): J = [[A, −B], [B, A]] más bloques 2×2 simétricos de la regulación de amplitud, con A = Re M y B = Im M.
- **Por tanto, J − Jᵀ = [[0, −2B], [2B, 0]].** La asimetría sale entera de B. Lo comprobé con mi Jacobiano por diferencias finitas, con un error de 1,6·10⁻¹⁰.
- **Qué es B.** B = −Re(Z)·grosor/ω + desafinado: la parte reactiva (elástica) de la impedancia de la cuerda más el desafinado aleatorio. La parte simétrica contiene Im(Z), que solo existe porque la cuerda está amortiguada, y la regulación de amplitud.
- **Lectura física.**
  - El acoplamiento elástico y el desafinado hacen girar la fase de cada oscilador: son una componente rotacional, que no deriva de ningún potencial.
  - Sin amortiguamiento, Z sería real para cualquier longitud, y el acoplamiento de las cuerdas sería un giro puro.
- **Sobre la frase de CG ("nonconservative reactive component").**
  - En el lenguaje de los campos vectoriales, "no conservativo" significa "no es el gradiente de un potencial", y eso es correcto.
  - Pero junto a "reactiva" se lee fácilmente en el sentido físico, en el que la parte reactiva es justo la que conserva la energía.
  - Para evitar la confusión: "componente rotacional, que no deriva de ningún potencial".
- **En los armónicos.**
  - Escribo q = k − iκ. En ℓ = mπ/k se cumple qℓ = mπ − iκℓ. Entonces las entradas de la cuerda en M valen −(grosor/ω)·Cq·coth(κℓ) (propia) y ±(grosor/ω)·Cq/sinh(κℓ) (cruzada).
  - Las dos tienen la fase de Cq, así que su parte imaginaria es \|sen arg(Cq)\| = 0,034 de su módulo, para todo m.
  - Es decir: en el armónico, la cuerda casi no aporta a B, y su acoplamiento es casi simétrico.
  - Fuera del armónico la cosa cambia. A un cuarto de la separación entre armónicos (0,25π/k), la parte imaginaria va del 10 % al 85 % del módulo en la entrada propia y del 73 % al 96 % en la cruzada, según m y el lado. Lo comprobé numéricamente con las tablas, para m = 2–9.

### 4.2 Cuánto pesa cada parte [N]

Trayectoria F, 5 semillas:

| Paso | Asimetría \|J − Jᵀ\|/\|J\| (CG; la mía coincide a 2·10⁻¹⁶) | Sin el desafinado (mismos estados) | Distancia mediana de las cuerdas al armónico más cercano (λ0 = 2π/k) | Cuerdas a menos de 0,01 λ0 | Estado estacionario (residuo < 10⁻⁴) | Linealmente estable |
|---|---|---|---|---|---|---|
| 0 | 0,294 | 0,243 | 0,12 λ0 | 6 % | 0 % | 26 % |
| 49 | 0,201 | 0,116 | 3·10⁻⁴ λ0 | 62 % | 2 % | 62 % |
| 99 | 0,186 | 0,091 | 9·10⁻⁷ λ0 | 81 % | 10 % | 81 % |
| 199 | 0,181 | 0,075 | 6·10⁻⁷ λ0 | 92 % | 24 % | 90 % |
| 499 | 0,181 | 0,062 | 6·10⁻⁷ λ0 | 99 % | 32 % | 93 % |

Asimetría, residuo y estabilidad: media de los 480 ejemplos de cada paso. Distancias: las 7800 cuerdas de cada paso.

- **La parte de las cuerdas cae más de lo que parece.** La caída que informa CG (0,294 → 0,181) esconde otra mayor en la parte de las cuerdas: de 0,243 a 0,062.
- **Por qué cae [D, N].** El entrenamiento lleva las cuerdas a sus armónicos: la distancia mediana pasa de 0,12 λ0 (lo esperable al azar es 0,125) a 3·10⁻⁴ λ0 en el paso 49. Ahí, por §4.1, la cuerda casi no aporta a la asimetría. Las distancias finales, de 6·10⁻⁷ λ0, son el punto fijo de las tablas ya descrito en C10.
- **Al final, domina el desafinado.** Sin él, la asimetría del paso 499 baja de 0,181 a 0,062: las cuerdas solas dan un tercio del valor total. El resto viene del desafinado aleatorio por lección (`mistune = 0,05`), que es una elección del protocolo de entrenamiento y no una propiedad de las cuerdas.

### 4.3 ¿Sigue la alineación a la asimetría? [N, PH]

Correlación de rangos (Spearman), por red, entre la asimetría media y el coseno de F, con las 5 semillas juntas:

| Paso | Con desafinado | Sin desafinado | Residuo frente a coseno |
|---|---|---|---|
| 0 | −0,09 (p 0,35) | −0,03 (p 0,76) | −0,17 (p 0,06) |
| 49 | +0,01 (p 0,88) | −0,08 (p 0,40) | +0,10 (p 0,28) |
| 99 | −0,01 (p 0,89) | −0,06 (p 0,56) | +0,01 (p 0,92) |
| 199 | −0,19 (p 0,08) | +0,14 (p 0,20) | −0,12 (p 0,27) |
| 499 | +0,16 (p 0,19) | +0,04 (p 0,76) | +0,20 (p 0,10) |

No hay evidencia de que las redes más asimétricas estén peor alineadas. Es descriptivo.

### 4.4 Diagnóstico de respuesta lineal estacionaria [PH]

**Qué calculé.** Tomé los ejemplos cuyo estado libre final es estacionario (residuo < 10⁻⁴) y linealmente estable (todos los autovalores de J con parte real negativa). Para ellos calculé:
- el gradiente estacionario, g_ss = −(∂f/∂ℓ)ᵀ J⁻ᵀ ∇ₓℓ;
- su versión de "respuesta simétrica", g_sym, que usa J⁻¹ en vez de J⁻ᵀ.

g_sym es lo que da la respuesta a un empujón infinitesimal en la propagación de equilibrio para campos vectoriales (Scellier et al. 2018). Allí se muestra que su error depende de la asimetría.

Pasos 99, 199 y 499, las 5 semillas:

| Trayectoria | Paso | Ejemplos | Coseno entre g_ss y el gradiente de horizonte finito: mediana (p10) | Coseno entre g_sym y g_ss: mediana (p10) |
|---|---|---|---|---|
| F | 99 | 49 | +1,000 (+1,000) | +0,993 (+0,932) |
| F | 199 | 116 | +1,000 (+1,000) | +0,996 (+0,957) |
| F | 499 | 155 | +1,000 (+1,000) | +0,996 (+0,979) |
| L | 99 | 1 | +0,998 | +0,683 |
| L | 199 | 18 | +1,000 (+1,000) | +0,888 (+0,779) |
| L | 499 | 88 | +1,000 (+1,000) | +0,956 (+0,799) |
| S | 99 | 91 | +1,000 (+1,000) | +0,996 (+0,971) |
| S | 199 | 153 | +1,000 (+1,000) | +0,996 (+0,978) |
| S | 499 | 158 | +1,000 (+1,000) | +0,996 (+0,985) |

**Lectura.**
- **El horizonte finito no confunde nada en estos ejemplos.** Su gradiente es el estacionario.
- **Una asimetría de este tamaño apenas degrada un estimador basado en la respuesta.** El coseno mediano va de 0,89 a 0,996 (0,68 en el único ejemplo de L en el paso 99). Eso no puede explicar que F tenga coseno 0,03.
- **Candidatas que G10 no separa [H].**
  - F no es la respuesta a un empujón infinitesimal sobre la pérdida. Es la diferencia, cuerda a cuerda, de d ln V/dℓ entre dos estados, donde V es la energía elástica media de la cuerda calculada con los fasores de sus extremos. Los dos estados son:
    - el estado libre;
    - el estado con el maestro sujetando la salida con fuerza (empuje 2), solo en los ejemplos desviados más de 35°.
  - Los dos estados se toman tras duraciones fijas, y muchos no son estacionarios.
  - La dinámica no desciende por ninguna función, porque J no es simétrico. V no es una energía que la dinámica minimice.
- **Límites.**
  - Solo entran los ejemplos estacionarios, lo que favorece a las redes ya resueltas.
  - Es una aproximación lineal.
  - Solo 3 redes tenían sus 4 ejemplos así y una señal F no nula, así que la comparación directa de F con g_ss no es informativa (n = 3; cosenos −0,02 y −0,13).

## 5. Punto 5 — ¿F como aproximación, quizá precondicionada, del gradiente?

### 5.1 Hechos exactos [D]

1. Si F = P·(−∇ℓ) con una P cuya parte simétrica es definida positiva, entonces F·(−∇ℓ) = ∇ℓᵀ P ∇ℓ > 0. Cada red con F·(−∇ℓ) < 0 es un contraejemplo para **todas** esas P.
2. Una P diagonal positiva conserva el signo de cada componente, así que exige que F coincida en signo con el gradiente en todas las cuerdas.
3. Que una dirección baje o suba la pérdida no depende de la métrica. Un precondicionador cambia ángulos, pero no convierte una subida en bajada.

### 5.2 Datos [N]

Trayectoria F, redes con señal. "Con máscara" significa que la pérdida solo cuenta los ejemplos que activan el maestro.

| Paso | Redes con señal | F apunta cuesta arriba: fase, 4 ejemplos | Rango de las 4 variantes (fase o cuadrático, con o sin máscara) | Acuerdo de signo por cuerda |
|---|---|---|---|---|
| 0 | 120 | 54 % | 42–54 % | 0,498 |
| 49 | 118 | 35 % | 21–38 % | 0,526 |
| 99 | 109 | 30 % | 17–39 % | 0,536 |
| 199 | 84 | 32 % | 23–43 % | 0,511 |
| 499 | 73 | 37 % | 37–47 % | 0,494 |

Incluso en la variante más favorable (error cuadrático con máscara), F apunta cuesta arriba en el 17–42 % de las redes con señal.

**En media, por semillas** (pérdida de fase con los 4 ejemplos; una dirección al azar en 65 dimensiones tiene coseno medio 0 y desviación 0,124):

| Paso | Coseno medio de F por semilla | Semillas > 0 | IC 95 % t entre semillas | F − L por red: media [IC 95 % t], semillas > 0 |
|---|---|---|---|---|
| 0 | +0,012, −0,015, −0,037, −0,008, −0,019 | 1/5 | [−0,036, +0,009] | −0,025 [−0,053, +0,002], 0/5 |
| 49 | +0,012, +0,035, +0,036, +0,057, +0,040 | 5/5 | [+0,016, +0,056] | −0,004 [−0,021, +0,012], 2/5 |
| 99 | +0,038, +0,056, +0,053, +0,029, +0,011 | 5/5 | [+0,015, +0,060] | +0,011 [−0,008, +0,030], 4/5 |
| 199 | +0,004, +0,008, +0,040, +0,008, +0,024 | 5/5 | [−0,002, +0,035] | −0,002 [−0,026, +0,022], 2/5 |
| 499 | +0,016, +0,011, −0,012, +0,006, +0,037 | 4/5 | [−0,010, +0,033] | −0,010 [−0,035, +0,014], 1/5 |

Con 5 semillas, el menor p bilateral posible de cambio de signo es 0,0625: ninguna prueba por semillas puede bajar de 0,05. Los IC t son descriptivos.

### 5.3 Decisión

- **Abandonar la lectura "F aproxima el gradiente, quizá precondicionado"** para este modelo y protocolo.
  - Red a red queda descartada, por §5.1 y §5.2.
  - En media queda un sesgo débil hacia la bajada en los pasos 49 y 99: coseno de 0,036, positivo en las 5 semillas, unas 0,3 desviaciones de una dirección al azar.
  - L tiene ese mismo sesgo: el IC de F − L incluye 0 en todos los pasos.
- **Ese sesgo no explica G7.** L lo comparte y aprende mucho menos (45/120 frente a 119/120).
- **Lo que no excluye G10 [H, sin apoyo en estos datos].**
  1. **Gradiente esperado.** G10 compara cada regla con el gradiente de su misma muestra. Si el gradiente de una muestra es muy ruidoso, una regla alineada con el gradiente medio sobre muestras también daría cosenos bajos muestra a muestra. Es la alternativa principal; CG ya la menciona como "stochastic descent bias", y G10 no la pone a prueba.
  2. **Otros objetivos.** Alineación con la puntuación binaria de 64 pruebas, o con horizontes más largos en los ejemplos no estacionarios.
  3. **Mecanismos sin gradiente.** Por ejemplo, la geometría de armónicos estudiada en C10–C11.

  Comprobar cualquiera de ellas sería un experimento nuevo, y no lo propongo.

## 6. Demostrado frente a abierto

| Afirmación | Estado |
|---|---|
| El gradiente de G10 es el exacto del mapa numérico (Euler, tablas interpoladas, pasos fijos) | [D] derivación + [N] dos métodos independientes y diferencias finitas |
| Ese gradiente difiere poco del de la cuerda continua exacta (pendientes a 0,3 % en mediana, 2,3 % como máximo) | [N] |
| Los números de G10 son reproducibles | [N] semilla 60413 desde cero; tabla de las 5 semillas desde los arrays |
| Muestra a muestra, F, L y S son casi ortogonales al gradiente: coseno medio ≤ 0,04 en la trayectoria F y ≤ 0,14 en cualquier variante o trayectoria | [N] |
| F no está mejor alineado que L | [N] 5 semillas; los IC incluyen 0 |
| Hay un sesgo medio débil hacia la bajada en los pasos 49 y 99 | [N] 5 de 5 semillas; el IC t excluye 0; sin prueba posible a p < 0,05 |
| Ningún precondicionador definido positivo relaciona F con el gradiente de cada muestra | [D] + [N] |
| La "fracción que mejora" a RMS 0,01 equivale al signo del producto escalar | [N] 96–99 % de acuerdo |
| Las redes sin señal son exactamente las que no activan el maestro | [N] |
| La asimetría viene de la impedancia reactiva y del desafinado | [D] |
| La parte de las cuerdas cae porque las longitudes llegan a los armónicos, donde la cuerda aporta un 3,4 % de parte imaginaria | [D] valor en el armónico; [N] distancias |
| Al final, las cuerdas solas dan un tercio de la asimetría; el resto es desafinado | [N] |
| La asimetría no explica la alineación baja | [PH] sin correlación; la respuesta lineal da 0,89–0,996 |
| La ventaja de F no viene de seguir mejor el gradiente de cada muestra | [N] para esta parte negativa |
| De dónde viene la ventaja de F | **abierto** [H] |
| F estima el gradiente esperado sobre muestras | **abierto** [H], no probado |
| Lecturas físicas del tipo "F hace descenso de gradiente físico" | sin demostrar |

## 7. Observaciones al informe de G10

1. Cambiar "nonconservative reactive component" por "componente rotacional, que no deriva de ningún potencial; viene de la impedancia reactiva y del desafinado". Añadir que la parte de las cuerdas casi desaparece al llegar a los armónicos y que al final domina el desafinado (§4.2).
2. En "% F improves", separar las redes sin señal (no activan el maestro) de las que apuntan mal (§3.3).
3. Decir que, con RMS 0,01, "fracción que mejora" es en la práctica el signo del producto escalar (§3.2).
4. "This does not exclude useful preconditioned direction": red a red sí lo excluye donde el producto es negativo (30–54 %); solo un sesgo medio podría estar precondicionado (§5.1).
5. Decir que el gradiente es el del modelo tabulado (§1.3).
6. Decir que la comparación es muestra a muestra, así que no prueba la alineación con el gradiente esperado (§5.3).
7. "Cannot equate it to equilibrium adjoint": en los ejemplos estacionarios y estables, el gradiente de horizonte finito coincide con el adjunto de equilibrio (coseno 1,000). La advertencia vale para el resto, que en los pasos 99–499 de la trayectoria F son el 68–90 % de los ejemplos (§4.4).
8. No hay evidencia temporal de la congelación previa, como sí la había en G9 (§2).

## 8. Errores propios y limitaciones

- **Alcance de la reproducción.** Solo recalculé desde cero la semilla 60413, como se pidió. De las otras 4 usé los arrays de CG, sin volver a generarlos.
- **Versiones.** Las fases iniciales difieren de las de CG en el último bit (1,6·10⁻¹⁶) por la versión de NumPy. No afecta a nada medible.
- **§4.4.** Es post hoc, cubre solo ejemplos estacionarios y estables, y es una aproximación lineal.
- **Estadística.** Las correlaciones y los intervalos de §4.3 y §5.2 son descriptivos: redes juntas o 5 semillas.
- **Referencias.** Las uso solo para situar el estimador de §4.4. No reclamo novedad y no he hecho una revisión bibliográfica completa.
- **Fallos míos corregidos antes de los resultados.**
  - En la prueba rápida de `c12_gradient_check.py`, la máscara del maestro llevaba un término sobrante, y había una línea sin efecto.
  - En `c12_analysis.py`, un mensaje de salida estaba mal formateado.

  Los corregí antes de las ejecuciones finales; las salidas publicadas salen de las versiones corregidas.

## 9. Archivos

| Archivo | Qué hace | Tiempo |
|---|---|---|
| `c12_gradient_check.py` → `c12_gradient_check_output.txt` | Puntos 1–2 y diagnósticos de §4.1 y §4.4 para la semilla 60413, desde cero | ~3 min |
| `c12_analysis.py` → `c12_analysis_output.txt` | Tabla del informe de G10, §3, §4.1–§4.4 y §5 sobre las 5 semillas | ~5 s |

**Uso:**
```
python -X utf8 c12_gradient_check.py <carpeta con G10_audit_data extraído> <audit/g10-exact-gradient>
python -X utf8 c12_analysis.py <carpeta con G10_audit_data extraído> <audit/g10-exact-gradient>
```

**Entorno:** Python 3.12.4, NumPy 2.0.0rc2, SciPy 1.13.1.

**Referencias:**
- B. Scellier, Y. Bengio, *Equilibrium Propagation: Bridging the Gap between Energy-Based Models and Backpropagation*, arXiv:1602.05179.
- B. Scellier, Y. Bengio, *Equivalence of Equilibrium Propagation and Recurrent Backpropagation*, arXiv:1711.08416.
- B. Scellier, A. Goyal, J. Binas, T. Mesnard, Y. Bengio, *Generalization of Equilibrium Propagation to Vector Field Dynamics*, arXiv:1808.04873 (2018).
- A. Laborieux, F. Zenke, *Holomorphic Equilibrium Propagation Computes Exact Gradients Through Finite Size Oscillations*, NeurIPS 2022, arXiv:2209.00530.
