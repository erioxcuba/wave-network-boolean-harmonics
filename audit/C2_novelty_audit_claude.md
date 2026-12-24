# C2 — Auditoría adversarial de novedad (Claude)

Alcance y límites de lectura (importante para no sobreafirmar):

| Fuente | Qué leí | Qué NO pude leer |
|---|---|---|
| Karimian et al. 2019 (arXiv:1902.06272, Chaos 29, 083122) | Texto completo extraído del PDF (secciones II.A, III.B…) | — |
| Erratum Karimian 2020 (10.1063/5.0013005) | Completo (vista del editor) | — |
| Park & Lefebvre 2020 (PMC7494726) | ~40k caracteres verbatim (modelo, regla, estabilidad, §5 inicio) | Final de §5, §6, §7, apéndices (solo resumen automático) |
| Ruschel et al. 2026 (arXiv:2605.23520 v2) | Carta principal hasta el anillo, verbatim | Suplemento y referencias |
| Jolly et al. 2026 (arXiv:2609.08619 v1) | Modelo y Sec. V (Eqs. 2–34) verbatim | Discusión/apéndices (resumen) |
| Coombes et al. 2026 (arXiv:2606.21508, "Haken Lighthouse") | Resumen, §1–5 hasta Eq. 31 verbatim | Eqs. 33–60 (regla de plasticidad, puntos fijos, clases conmensuradas) solo por resumen automático [S] |
| Pyragas & Pyragas 2011 | **El original NO se leyó** (muro de pago). Solo el Comentario de Novičenko (arXiv:2003.01596) | Ecuaciones originales |
| DOI 10.1007/s00422-026-01064-2 (Coombes, Biol. Cybern.) | **No se pudo abrir ni confirmar** (Springer exige login) | Todo. El único texto accesible es el preprint arXiv 2606.21508, que no indica revista/DOI. |

No leí la introducción actual del manuscrito ni busqué en esta sesión la literatura de Equilibrium Propagation / Coupled Learning (ya cubierta en mi auditoría de equivalencias anterior: la regla es CHL/CL con Φ = ln V).

## 0. Dato de partida: la estructura de nuestro mecanismo

Con extremos congelados: V = P(L)·S·(1 + r(L)c). Contraste ∂_L ln V_m − ∂_L ln V_s = r'(L)·𝒜, 𝒜 = (c_m−c_s)/[(1+rc_m)(1+rc_s)] (P'/P y S se cancelan). Con pérdidas, r' = 0 exactamente en k_r L = mπ, r* = −(−1)^m/cosh κL*, r'' = (−1)^m|k|²/cosh κL*, y por tanto r*·r'' = −|k|²/cosh² < 0. La rectificación: ⟨𝒜⟩ ≈ M₁ − r* S, S = E[Δc²/a³] > 0 (ver C1 §8).

Lectura de estructura que condiciona todo lo siguiente: para cuerdas largas r(φ) → −cos φ (lo comprobé en la forma sin pérdidas: r = −2(φ cos φ + sin φ)/(2φ + sin 2φ)). Es decir, V ≈ P(L)[1 − c·cos(qL)]: **una dependencia periódica en la fase de retardo qL tipo "coincidencia" cos(Δφ − Ωτ)**. Eso hace que los puntos fijos en múltiplos de media longitud de onda sean la consecuencia genérica de cualquier regla sensible a la coincidencia de fase tras un retardo, no una propiedad específica de nuestra regla.

## 1. Antecedente por antecedente

### 1.1 Karimian et al. 2019 (Chaos 29, 083122) — el más cercano en estructura
- **Modelo (Eq. 1):** φ̇_i = ω_i + (1/N) Σ_j K_ij(t) sin(φ_j(t−τ_ij) − φ_i(t)), τ_ij = d_ij/v.
- **Reglas hebbianas (Eq. 4 y la de velocidad):** K̇_ij = ε_s[α_s cos(φ_i(t) − φ_j(t−τ_ij)) − K_ij];  **v̇_ij = ε_v[α_v cos(φ_i(t) − φ_j(t−τ_ij)) − v_ij]**, con τ_ij = d_ij/v_ij.
- **Escenario II (pesos estáticos, velocidades dinámicas):** lo revisé entero. Reportan que la velocidad dinámica "empuja las fases a 0 o π" (state{2,d}), aparecen **cuatro** grupos en la matriz de velocidades, y la explican así: "la presión a sincronizar... se satisface con retardo instantáneo dentro de un pico o **con un retardo que coincide exactamente con un periodo** entre picos" (texto citado de §III.B, atribuido por ellos a las condiciones iniciales).
- **Qué NO hay:** no analizan ni cuantifican una concentración de retardos individuales sobre múltiplos del periodo; es una observación cualitativa en matrices y fases. No hay punto fijo analítico, ni estabilidad, ni ruido, ni logaritmo, ni maestro/contraste.
- **Equivalencia posible:** el punto fijo de su regla satisface v* = α_v cos(Δ − Ωτ(v*)) (autoconsistente); maximiza cos ⇒ retardos con fase ≡ Δ (mód 2π), es decir **múltiplos de periodo**. Mismo origen estructural que el nuestro (dependencia periódica en la fase de retardo), distinta regla (Hebbiana con relajación v→α cos, sin contraste ni normalización).
- **Erratum 2020 (10.1063/5.0013005):** corrige solo el número de la subvención de M.S. (737691 → 785907). No toca ecuaciones, figuras ni conclusiones. **No hay nada que ver ahí para nuestro caso.**
- **Concentración espontánea de retardos con pesos constantes:** sí hay un indicio cualitativo (cuatro grupos, retardo = un periodo entre picos), pasado por alto en nuestra revisión previa, pero sin análisis. Es un precedente del *fenómeno*, no del mecanismo. Deben citarlo.

### 1.2 Park & Lefebvre 2020 (J. Math. Neurosci. 10:16)
- **Modelo (Eq. 1):** θ̇_i = ω_i + (g/N) Σ_j a_ij sin(θ_j(t−τ_ij(t)) − θ_i).
- **Regla de retardo (Eq. 3):** α_τ⁻¹ τ̇_ij = H(τ_ij)·[−(τ_ij − τ_ij0) + κ sin(θ_j − θ_i)], H = Heaviside suave (retardo ≥ 0).
- **Puntos fijos:** τ^E_ij = max(τ_ij0 + κ sin Δ_ij, 0) (Eq. 6): **retardos continuos determinados por la diferencia de fase**, sin cuantización por múltiplos del periodo (confirmado en el texto leído; el resumen automático tampoco la menciona). Estabilidad: Re λ < 0 de det M_λ = 0 (Eqs. 11–14), con neutralidad de modo por simetría de fase.
- **Ruido, logaritmos, aprendizaje contrastivo:** ninguno (el "s.log" es una transformación de visualización).
- **Veredicto:** antecedente de **adaptación de retardo por fase** y de su estabilización de la sincronía; **no equivalente** a nuestra regla ni a la selección armónica. Cita adecuada: antecedente de plasticidad de retardos, no de cuantización.

### 1.3 Pyragas & Pyragas 2011 (Phys. Lett. A 375, 3866) — original **no leído**
- Solo conozco lo que reproduce el Comentario de Novičenko (arXiv:2003.01596): coste Δ(t) = ∫ e^{−ν(t−t')}[s(t') − s(t'−τ)]² dt'; gradiente G = dΔ/dτ; **τ̇ = −βG**; Ġ = 2[s(t) − s(t−τ)]ṡ(t−τ) − νG (original), corregido a Ġ = 2γα[s(t)−s(t−τ)][s(t)−u] − νG, u̇ = γ[s(t)−u].
- **Hecho matemático relevante:** minimizar [s(t) − s(t−τ)]² = 2(1−cos Ωτ)|s|² es un **descenso por gradiente sobre un coste periódico en el retardo**, con mínimos en Ωτ = 2πn. Nuestra V con c = +1 es la misma estructura (mínimos de V en múltiplos de λ). El Comentario demuestra que el original omitía d s(t)/dτ = α ṡ(t) con α = (1+KC)⁻¹; **si α < 0 el método sube el coste y se aleja del periodo T**. Es un antecedente directo de "el signo de un coeficiente de respuesta decide si el múltiplo de periodo es atractor o repulsor", paralelo a nuestro criterio de paridad (−1)^m, y de "omitir una derivada de la amplitud cambia el punto fijo", paralelo a ∂_L V frente a ∂_L ln V (aunque no idéntico: allí la derivada omitida es la respuesta de la señal a τ por el lazo de control; aquí es P'(L) del prefactor de energía).
- **No abordan** bloqueo en múltiplos nT (el Comentario lo dice expresamente fuera de alcance), ni contraste, ni ruido, ni logaritmo.
- **Cautela de cita:** no usar el original sin su Comentario (el gradiente original es incorrecto).

### 1.4 Ruschel et al. 2026 (arXiv:2605.23520 v2)
- **Modelo:** θ_i' = ω + σ Σ_j w_ij h(θ_j(t−τ_ij) − θ_i), τ_ij = d_ij/v_j, **v_j' = ε g(θ_j', v_j)**; reglas: sigmoide g = −v_j + v_min + (v_max − v_min) f(∫k(t+s)θ_j'(s)ds − ν) (Eq. 5) y polinómica g = (θ_j' − ν)(v_j − v_min)(v_max − v_j) (Eq. 6).
- **Puntos fijos:** Ω(V) = ν en ramas de estados fijados en fase; los equilibrios internos son **longitudinalmente inestables** (dΩ/d(1/v) < 0) y solo se seleccionan los extremos v_min, v_max (Eq. 7). Dinámica de conmutación explosiva (relajación), determinista, sin ruido.
- **Cuantización por periodo:** no la hay; cita Ω d/v ↦ Ω d/v + 2π solo como simetría. Sin logaritmos, sin contraste.
- **Veredicto:** antecedente de **selección de frecuencia colectiva** por plasticidad de retardos. No equivalente a la nuestra.
- **Cautela de cita:** el título cambió entre versiones (v1 "Network Attractors driven by Time-Delay Plasticity", v2 "Switching between Collective Network Dynamics driven by Time-Delay Plasticity"). Citar una versión de forma consistente.

### 1.5 Jolly et al. 2026 (arXiv:2609.08619)
- **Regla (Eq. 28–29):** (1/α) v̇_ij = v⁰_ij − v_ij + κ[θ_j(t) − θ_j(t − d_ij/v_ij)]; puntos fijos (Eq. 30): v̄ = v⁰ + κΩ d/v̄.
- **No hay** cuantización ("no claimed"), ni contraste, ni logaritmo; resultados cualitativos (ramas aplanadas, menos frecuencias colectivas). Es un marco de DDE con retardos de estado.
- **Veredicto:** antecedente de formulación matemática (DDE de retardo dependiente del estado), no de nuestro mecanismo.

### 1.6 Coombes et al. 2026 (arXiv:2606.21508; DOI Biol. Cybern. **sin verificar**) — el riesgo mayor
- **Modelo de faros de Haken** con kernel alfa retardado; regla (por resumen automático [S], no por texto verbatim): τ_w ċ_ij = c⁰_ij − c_ij + f_ij(a_ij), a_ij = ∫_{t−τ_ij}^{t} S(ψ_j) dt', f(a) = κ tanh(σ(a − h)), τ_ij = d_ij/c_ij.
- **Resultado (resumen y abstract, verbatim en el resumen):** la regla "**selecciona relaciones conmensuradas retardo–periodo**" y organiza retardos heterogéneos en "**clases discretas retardo–periodo**": τ_ij = p_ij T con p entero (Eq. 49: c* = c⁰ + κ tanh(σ(2π p − h)); la integral de actividad vale 2πp, que es entero por contar espigas en la ventana).
- **Qué comparte con nosotros:** el *fenómeno* "retardos que se concentran en múltiplos del periodo por plasticidad local" está **explícitamente en su título/abstract**. Mecanismo distinto: ellos cuentan espigas en la ventana de propagación (cuantización por conteo); nosotros, interferencia de ondas estacionarias en el medio (energía elástica).
- **Qué no tiene:** contraste/maestro, aprendizaje supervisado, logaritmo, ruido, medio con amplitud.
- **Aviso:** parte importante (Eqs. 33–60) la leí solo por resumen automático. Antes de afirmar nada fino sobre su cuantización, leer las Secciones 5.2–6 completas.

## 2. ¿Alguna regla se reduce a la nuestra? (intento de refutación)

| Ingrediente nuestro | ¿Hay reducción en la literatura revisada? | Veredicto |
|---|---|---|
| Puntos fijos en múltiplos de λ/2 (fase de retardo ≡ 0 mód π) | Sí en esencia: Karimian (cos(Δ−Ωτ) maximizado), Pyragas (coste 2(1−cos Ωτ)), Coombes (clases p·T) | **No es novedad** |
| Cancelación de P'/P (usar ln V) | No existe análogo en modelos de fase (no hay prefactor de amplitud). Pyragas muestra que omitir una derivada de la amplitud cambia el signo del punto fijo | **Conservar**, pero como propiedad de medios con amplitud |
| r'(L)=0 exactamente en k_r L = mπ con pérdidas, r*, r'' en forma cerrada | No encontrado; el análogo en modelos de fase es trivial (cos) | **Conservar** (resultado analítico específico del medio) |
| Rectificación por fluctuaciones (Jensen sobre 1/(1+rc)) | Mecanismo general de **deriva inducida por ruido / promedio vibracional** (Kapitza-tipo, Jensen). En nuestro caso es el término de curvatura de φ(c) = c/(1+rc): φ'' = −2r/(1+rc)³ | **Reformular**: no es nuevo como principio |
| Aprendizaje contrastivo local tipo CHL/EP con Φ = ln V en un medio ondulatorio | Reducible a Coupled Learning/CHL (auditoría de equivalencias previa); no encontré otro antecedente exacto con cuerdas | **Conservar solo como aplicación**, citando CL/EP/CHL |

Sobre la generalidad de la rectificación (Tarea 2): la expresión ⟨𝒜⟩ = −rδ²/[a(a²−r²δ²)] (para ±δ a c_s fijo) sale de que 𝒜 es una **función no lineal** (c/(1+rc)) de una correlación fluctuante. Es una propiedad general de **cualquier regla local cuya medida sea no lineal y estrictamente convexa/cóncava en una cantidad fluctuante**: el signo del sesgo lo da la curvatura. Lo específico de la ecuación de ondas es que en cada punto fijo r*·r'' = −|k|²/cosh² < 0, así que **el signo del sesgo siempre coincide con el estabilizador, independiente de la paridad**. Esto se debe a que r(L) es de tipo oscilatorio (r'' ≈ −|k|² r* en los extremos), propiedad que compartiría cualquier medio con dependencia cos(qL). En un modelo de fase puro con coste −c cos(Ωτ) y sin normalización 1/(1+rc), no hay término de rectificación análogo.

## 3. Afirmaciones: abandonar / conservar / reformular

**Abandonar**
- "Primera/novedosa cuantización armónica (o por múltiplos de periodo) de retardos o longitudes por plasticidad local." (Coombes et al. 2026: "clases discretas retardo–periodo"; Karimian 2019: retardos de un periodo, cualitativamente.)
- "La adaptación de retardos/longitudes para sincronizar o seleccionar estados colectivos es nueva."
- "La autoorganización armónica por sí sola es un hallazgo."
- Cualquier lenguaje de "descubrimos que los retardos se cuantizan".

**Reformular**
- Rectificación de fluctuaciones: "un caso del sesgo de deriva inducido por ruido (Jensen) aplicado a la medida contrastiva; su signo siempre estabilizador en cada armónico es consecuencia de la estructura oscilatoria de r(L) (r*·r'' = −|k|²/cosh²)".
- Selección de armónicos: "consistente con el bloqueo conmensurado reportado en redes con retardos adaptativos; aquí el mecanismo es interferencia en un medio con energía".
- ln V: "no una elección arbitraria sino la forma que cancela el prefactor de amplitud P'(L)/P(L), inexistente en modelos de fase".

**Conservar (con cautela de redacción)**
- La **comparación controlada V frente a ln V** (0/24 frente a 23/24, distancia 0.124λ frente a 0.0023λ), ya que aísla el papel de la normalización en un medio con amplitud.
- La **forma cerrada con pérdidas** de P, R, r y el resultado exacto sobre r'=0, r*, r'' (verificado independientemente, ver C1).
- El **desacople entre autoorganización armónica y función** (salto descendente 3.0→2.25 con 3–10/24 perfectas en los cinco modelos; maestro aleatorio concentra longitudes sin resolver XOR). Ningún antecedente leído lo contrasta de esta manera.
- La **separación entre artefacto de discretización y fenómeno** (término de masa de extremo −ρΔx/2, G1).

## 4. Veredicto adversarial

**PIVOT.**

- **No GO** con el planteamiento "mecanismo nuevo de cuantización de retardos": el fenómeno central está prefigurado (Karimian 2019 cualitativamente; Coombes et al. 2026 de forma explícita).
- **No STOP**: queda una aportación defendible, más estrecha: *un estudio analítico y numérico de por qué, en un medio ondulatorio con amplitud, una regla contrastiva local solo produce puntos fijos limpios y estables en múltiplos de λ/2 cuando el observable es ln V, con una demostración exacta del contraste, de los puntos fijos y de la estabilización por fluctuaciones, y con controles negativos honestos (la organización armónica no implica función).*
- **Reencuadre sugerido de la pregunta científica:** "¿Qué propiedades de la regla de adaptación (observable, normalización, contraste) determinan los atractores geométricos de un medio ondulatorio con pérdidas, y por qué ese resultado no basta para aprender la tarea?" Es compatible con conservar la pregunta central y con el tamaño de una Nota Técnica.

## 5. Cosas por verificar antes de redactar

1. Leer Coombes et al. 2026 §5.2–6 completos (regla de plasticidad y clases conmensuradas); confirmar la revista/DOI en Springer con acceso institucional.
2. Conseguir el texto original de Pyragas & Pyragas 2011 (solo leí el Comentario).
3. Leer el final de Park & Lefebvre (§5–7) y el suplemento de Ruschel.
4. Búsqueda bibliográfica adversarial específica de Equilibrium Propagation / Coupled Learning / Contrastive Hebbian en medios ondulatorios y osciladores (no repetida en esta sesión).
5. Confirmar con CG qué texto actual de la introducción afirma novedad, para marcar frases concretas.
