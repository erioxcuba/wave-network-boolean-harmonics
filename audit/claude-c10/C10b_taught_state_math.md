# C10b — Fundamento matemático de la ponderación por el estado con maestro

**Alcance.** Complemento de C10 (`C10_astra_audit_claude.md`). Responde a la pregunta 2 de la petición del 24 dic 2026: qué es exactamente la ponderación que dio 0,96°, cómo se relaciona con la regla logarítmica completa, por qué la del estado libre da solo 0,15°, qué aporta el estado con maestro y si admite una lectura física. No hay entrenamientos nuevos. Modelo continuo lineal, derivadas con los extremos congelados, solo XOR.

**Marcas:** [D] demostrado matemáticamente (y comprobado numéricamente) · [N] comprobado sobre los datos guardados · [PH] análisis post hoc · [H] hipótesis o interpretación.

**Script:** `c10_taught_state_check.py` → `c10_taught_state_check_output.txt` y `c10_taught_state_summary.json`. Las referencias [1a]…[1j] remiten a las líneas de su salida.

## 0. Resumen

1. **La ponderación de 0,96°** (LTs en C10) usa la dirección de L y toma los tamaños de la regla T, g_T = −r′⟨δ/D_t²⟩, reescalados en cada red para mover lo mismo que F. Es un control analítico de un solo paso, no una regla entrenada.
2. **Relación exacta con F [D].** P, F y T son los gradientes de una misma familia de contrastes, C_α = ⟨((D_t/D_s)^α − 1)/α⟩, con α = 1, 0 y −1. Difieren solo en una potencia de ρ = D_s/D_t: peso de P = D_s⁻², de F = D_s⁻²·ρ, de T = D_s⁻²·ρ². Además C_P − C_F y C_F − C_T son divergencias de Itakura–Saito, siempre ≥ 0.
3. **Qué aporta el estado con maestro [D].** Ninguna variable nueva: dado el estado libre y el empujón δ, D_t queda fijado. Lo que aporta es el **signo de D_t − D_s**. Dentro de cada cuenca, el maestro baja la energía normalizada de la cuerda (ρ > 1) **exactamente** cuando su empujón la lleva hacia su armónico. Un peso que crece con ρ distingue, ejemplo a ejemplo, los empujones que afinan de los que desafinan. Un peso que depende solo del estado libre no puede hacerlo.
4. **Por qué el estado libre da 0,15° [D + N].** El peso 1/D_s² es máximo en los ejemplos cuyo estado libre ya está en el modo poco tenso. Desde ahí, un empujón hacia el armónico es forzosamente pequeño [D], y uno hacia fuera no. En los datos, P pone el 71 % de su peso en esos ejemplos, donde el 70 % del empujón va hacia fuera [N].
5. **Lo decisivo es la asociación, no la magnitud [N, PH].** Contar solo los empujones que bajan D da 1,32° (ρ da 1,35°). El mismo factor invertido da −0,38°. Barajarlo entre los 4 ejemplos lo deja en 0,54°, al nivel de una ganancia común (0,48°).
6. **Lectura física [H].** F y T escuchan más al maestro cuando este relaja la cuerda, es decir, cuando lleva sus extremos hacia la relación de fase de su propio armónico. P escucha más los ejemplos que ya están relajados en el estado libre, que solo pueden tensarse.

Todo lo empírico es de un solo paso y post hoc. Si esto causa la ventaja **en entrenamiento** es justo lo que G9 debe decidir (`G9_design_draft.md`).

## 1. Qué es exactamente la ponderación de 0,96°

**Notación.**
- Para una cuerda y un ejemplo: c_s y c_t son las correlaciones normalizadas de sus extremos en el estado libre y con maestro, y δ = c_t − c_s.
- r = R/P es el cociente de acoplamiento de la cuerda y r′ = dr/dℓ.
- D_s = 1 + r c_s y D_t = 1 + r c_t. ⟨·⟩ es la media sobre los 4 ejemplos.
- Todas las reglas tienen la forma g = −r′⟨w·δ⟩, con un peso por ejemplo w, y el paso natural es d = 1,5·tanh(10 g).
- L usa w = 1. F usa w = 1/(D_s D_t).

**Construcción de LTs**, la misma que la celda (0,2) de la §6:
1. Para cada estado guardado se calcula g_T = −r′⟨δ/D_t²⟩ en cada una de sus 65 cuerdas. Los estados son 4 instantes (it 49, 99, 199, 499) × 120 redes, de la rama LL de G8 o de la rama L de G7.
2. **Tamaño:** s_j = 1,5·tanh(K·10·\|g_T,j\|). K es común a las 65 cuerdas de la red y se ajusta por bisección para que Σ_j s_j = Σ_j \|d_F,j\|, el movimiento total que daría F en esa red e instante.
3. **Dirección:** la de L. El paso es Δℓ_j = signo(d_L,j)·s_j.
4. **Métrica:** la reducción media de \|arg B(ℓ)/B(ℓ_m)\| en un paso, la misma del Control A de C10 (§2.4). Mide afinado hacia el armónico de la cuenca actual, no avance en la tarea.

**Resultado** [N, PH]:

| | G8 (rama LL) | G7 (rama L) |
|---|---|---|
| LTs: tamaños según 1/D_t² | 0,959° | 0,932° |
| LF: tamaños de F | 0,921° | 0,907° |
| LM: tamaños de L con ganancia común | 0,482° | 0,511° |
| LPs: tamaños según 1/D_s² | 0,146° | 0,183° |

LTs supera a LM en 109 de 120 redes (G8).

**Qué información usa** (detalle en G9, §6):
- la dirección de L;
- la suma de \|d_F\| de toda la red, que es información global;
- r y r′ de las tablas del modelo;
- la compuerta global del maestro.

Es un diagnóstico, no una regla local.

## 2. Relación con la regla logarítmica completa [D]

### 2.1 Una familia de pesos
Con w = D_s^−a · D_t^−b se obtienen:
- L = (0,0);
- F = (1,1);
- P = (2,0), que es la parte A1 de G6;
- T = (0,2).

**El peso de F es el producto de un factor del estado libre y otro del estado con maestro: 1/(D_s D_t) = (1/D_s)·(1/D_t).** Intercambiar los dos estados intercambia los factores.

### 2.2 La familia de contrastes relativos
Sea x = D_t/D_s el cociente entre la energía normalizada de la cuerda con maestro y la libre, y C_α = ⟨(x^α − 1)/α⟩ (transformación de Box–Cox del cociente). Entonces:

| α | C_α | Es el gradiente de | Peso por ejemplo |
|---|---|---|---|
| 1 | ⟨(D_t − D_s)/D_s⟩: cambio relativo al estado libre | P | 1/D_s² |
| 0 | ⟨ln(D_t/D_s)⟩: cambio logarítmico | F | 1/(D_s D_t) |
| −1 | ⟨(D_t − D_s)/D_t⟩: cambio relativo al estado con maestro | T | 1/D_t² |

- **Derivada general.** ∂C_α/∂r = ⟨δ · D_s^−(1+α) · D_t^−(1−α)⟩, así que g = −r′ ∂C_α/∂r da P, F y T exactamente. La identidad que lo hace posible es c_t D_s − c_s D_t = δ. Comprobado contra diferencias finitas: error relativo ≤ 1,4·10⁻⁷ [1a].
- **Las tres reglas miden lo mismo.** Todas miden cuánto cambió el maestro la energía normalizada de la cuerda: P lo mide respecto del estado libre, T respecto del estado con maestro y F en escala logarítmica.
- **Forma compacta.** w_α = D_s⁻² · ρ^(1−α), con ρ = D_s/D_t: P usa ρ⁰, F usa ρ¹ y T usa ρ² (error 5,5·10⁻¹⁶) [1e].

### 2.3 Orden y diferencias exactas
- **Orden.** Para x > 0 se cumple x − 1 ≥ ln x ≥ 1 − 1/x, con igualdad solo si x = 1. Por tanto C_P ≥ C_F ≥ C_T.
- **Diferencias.** Las diferencias son divergencias de Itakura–Saito, D_IS(a‖b) = a/b − ln(a/b) − 1 ≥ 0 [1b]:
  - C_P = C_F + ⟨D_IS(D_t‖D_s)⟩;
  - C_T = C_F − ⟨D_IS(D_s‖D_t)⟩.
- **Las dos divergencias crecen con \|r\|** [1c]:
  - ∂D_IS(D_t‖D_s)/∂r = rδ²/(D_s² D_t);
  - ∂D_IS(D_s‖D_t)/∂r = rδ²/(D_s D_t²).

### 2.4 Simetría de intercambio
- Cambiar el papel de los dos estados transforma C_α en −C_−α. P y T son la misma fórmula con los estados intercambiados, y solo F (α = 0) es antisimétrica (error ≤ 2,8·10⁻¹⁴) [1d].
- Esta es la "simetría entre estado libre y con maestro" de C10 §3.2. La fórmula es simétrica, pero los datos no lo son: el estado con maestro contiene el empujón.

### 2.5 Términos extra en la actualización y su signo
- **Fórmulas por ejemplo** [1f]:
  - g_T − g_F = r r′ ⟨δ²/(D_s D_t²)⟩;
  - g_P − g_F = −r r′ ⟨δ²/(D_s² D_t)⟩.
- **Signo dentro de cada cuenca.** \|r\| es máximo en el armónico, así que signo(r r′) = −signo(ε), con ε = ℓ − ℓ_m. Comprobado en 400 000 puntos de [14, 178] [1h]. Como δ² ≥ 0 y D > 0:
  - **el término extra de T apunta siempre hacia el armónico actual**, en cada ejemplo con δ ≠ 0 y sea cual sea la dirección del maestro;
  - **el de P apunta siempre hacia fuera**;
  - F queda en medio.

  Esto se refiere al término extra. El signo del paso completo es el de la suma entera.
- **Relación con G6.** F = A1 + A2, con A1 = δ/D_s² (P) y A2 = −rδ²/(D_s² D_t) = (δ/D_s²)(ρ − 1). La "parte R" de G6 es la corrección del estado con maestro vista desde el estado libre, y T añade la misma clase de corrección vista desde el estado con maestro. Por eso la partición P/R depende del estado de referencia, como señaló Astra.
- **Desarrollo en el punto medio.** Con D̄ = 1 + r(c_s + c_t)/2, w_α = D̄⁻² (1 + α rδ/D̄) + O(δ²) [1g]. A primer orden, F pesa según el punto medio y P y T se inclinan en sentidos opuestos.

## 3. Por qué el peso del estado libre da solo 0,15°

### 3.1 La posición entre los dos modos [D]
- **Variable de posición.** Dentro de la cuenca m, con ν = (−1)^m, sea z = (1 − νc)/2 ∈ [0, 1], la fracción en el modo tenso de C10 §1.3. Entonces D = 1 − \|r\| + 2\|r\| z:
  - z = 0 es el modo poco tenso, con D mínimo;
  - z = 1 es el modo tenso, con D máximo.
- **Qué hace un empujón.** Mueve z en Δz = −νδ/2, con Δz ∈ [−z_s, 1 − z_s].
- **Equivalencia exacta:** hacia el armónico ⟺ Δz < 0 ⟺ D_t < D_s ⟺ ρ > 1, porque dentro de la cuenca signo(r) = −ν [1i]. Comprobado en todos los estados guardados.

### 3.2 Dos consecuencias exactas [D]
1. **Dentro de un mismo estado libre, un peso que solo depende de él no distingue direcciones.** Da el mismo peso a todos los empujones posibles desde ese estado, así que no cambia la proporción de empujones hacia dentro y hacia fuera frente a L.
2. **El margen hacia el armónico desde z_s es z_s.** 1/D_s² es máximo cuando z_s ≈ 0, donde un empujón hacia dentro es forzosamente pequeño y uno hacia fuera no. Con D_t > 0, las cotas son [1j]:
   - P acota los empujones hacia dentro por 1/(\|r\|D_s), pero no los de fuera;
   - F, T y ρ acotan los de fuera (por 1/(\|r\|D_s), 1/(4\|r\|D_s) y D_s/\|r\|);
   - los de dentro de F, T y ρ crecen cuando D_t baja hacia su mínimo 1 − \|r\|.

### 3.3 Lo que pasa en los datos [N, PH]
Cuerdas de entrada m = 2 en los estados de la rama LL de G8, solo ejemplos con maestro activo. En "Peso de P / L" está la parte del empujón pesado de cada regla que cae en ese tramo.

| Tramo de z_s | Ejemplos | Hacia dentro (recuento) | Hacia dentro (por \|Δz\|) | \|Δz\| medio dentro / fuera | Peso de P | Peso de L |
|---|---|---|---|---|---|---|
| z_s < 0,1 | 41 % | 52 % | 30 % | 0,024 / 0,061 | **71 %** | 14 % |
| 0,1–0,5 | 30 % | 67 % | 54 % | 0,138 / 0,236 | 24 % | 43 % |
| ≥ 0,5 | 29 % | 37 % | 57 % | 0,272 / 0,116 | 5 % | 42 % |

Dentro de cada tramo, la parte del empujón pesado que va hacia el armónico es:

| Tramo | L | P | F | T |
|---|---|---|---|---|
| z_s < 0,1 | 30 % | 30 % | 55 % | 75 % |
| 0,1–0,5 | 54 % | 60 % | 86 % | 96 % |
| ≥ 0,5 | 57 % | 58 % | 78 % | 94 % |

- **P apunta casi como L dentro de cada tramo**, pero concentra su peso en el tramo donde el empujón va sobre todo hacia fuera (consecuencia 2). La consecuencia 1 es exacta para un mismo estado libre; dentro de un tramo, donde D_s varía algo, solo es aproximada.
- **En total, en m = 2**, la parte del empujón pesado que va hacia el armónico es: L 55 %, **P 43 %**, F 81 %, T 97 % y ρ 88 %. En los estados de FF: L 50 %, P 60 %, F 88 %, T 98 %.
- **Con la dirección de L y el movimiento igualado** (LPs), P da 0,146°, por debajo de LM (0,482°) en 102 de 120 redes.
- **Entrenado con su propio paso** (G7), P da 0/120. Su paso medio es 0,357 y cambia de cuenca en el 5,2 % de los pasos por cuerda (C10, D3).

![Figura. Dónde cae el empujón pesado de cada regla según la posición libre z_s, y qué parte va hacia el armónico dentro de cada tramo.](figures/fig6_reparto_por_z.png)

### 3.4 El factor libre, solo [N, PH]
- **1/D_s.** Da 0,337°, peor que la ganancia común.
- **Factor libre invertido (D_s).** Da 0,494°, igual que la ganancia común.

El factor del estado libre no lleva información útil sobre la dirección en ningún sentido. Su potencia solo traslada peso entre posiciones libres.

## 4. Qué aporta el estado con maestro

1. **No hay variable nueva [D].** D_t = D_s + rδ: dados el estado libre, el empujón y r, el estado con maestro queda determinado. Lo que cambia entre reglas es **cómo** usan el empujón: L lo usa de forma lineal, y F y T a través de un peso que depende de él.
2. **Entra solo a través de ρ = D_s/D_t [D].** Dado el estado libre, el factor del estado con maestro de F, 1/D_t, es proporcional a ρ (§2.2).
3. **ρ es un detector exacto y local de los empujones que afinan [D].** Dentro de cada cuenca, ρ > 1 ⟺ el empujón lleva la cuerda hacia su armónico (§3.1). Solo necesita las dos energías de la misma cuerda y r, que toda regla necesita. No necesita conocer λ0 ni la posición ℓ_m.
4. **Valores [N].**
   - Comprobado: ρ > 1 en todos los empujones hacia dentro y en ninguno hacia fuera (estados de LL y de FF).
   - En los estados de LL, ρ vale 1,03 / 1,50 / 3,76 en los empujones hacia dentro y 0,54 / 0,86 / 0,98 en los de fuera (percentiles 10/50/90).
5. **Lo que ayuda es la asociación con la dirección [N, PH]** (`figures/fig2_un_paso_pesos.png`):

| Peso por ejemplo (dirección de L, movimiento de F) | G8 | G7 | Redes > LM (G8) |
|---|---|---|---|
| ρ = D_s/D_t | 1,354° | 1,371° | 120/120 |
| 1[D_t < D_s]: solo empujones que bajan D, con peso 1 | 1,323° | 1,376° | 120/120 |
| 1/D_t: el factor con maestro de F | 1,284° | 1,293° | 120/120 |
| 1/D_t barajado entre los 4 ejemplos (5 barajados) | 0,537° ± 0,010 | 0,534° | — |
| D_t: factor invertido | −0,383° | −0,413° | 0/120 |
| D_t/D_s = 1/ρ | −0,539° | −0,535° | 0/120 |
| 1[D_t > D_s]: solo empujones que suben D | −0,633° | −0,655° | 0/120 |

![Figura. Caída de fase en un paso para cada peso, con la dirección de L y el movimiento total de F.](figures/fig2_un_paso_pesos.png)

El indicador binario reproduce casi todo el efecto de ρ. Lo decisivo es de qué lado de 1 cae ρ, es decir, si el maestro baja o sube la energía de la cuerda, no su magnitud. Que los pesos sean desiguales no basta: barajados entre ejemplos quedan al nivel de una ganancia común.

## 5. Interpretación física [H, sobre hechos [D]]

1. **D es una energía normalizada.** Es la energía almacenada en la cuerda dividida por la que tendría con extremos no correlacionados (V = S·P·D, C10 §1.1).
2. **ρ > 1 significa que el maestro relaja la cuerda.** Lleva sus extremos hacia la relación de fase de su armónico, que es el modo poco tenso: en fase para m par y en oposición para m impar.
3. **F y T escuchan más al maestro cuando este relaja la cuerda.** P escucha más los ejemplos que ya están relajados en el estado libre, y esos solo pueden tensarse.
4. **En palabras sencillas:** F cuenta más los ejemplos en los que el maestro acerca la cuerda a su propia resonancia.
5. **Lectura por la familia α.**
   - Minimizar C_P = C_F + IS(D_t‖D_s) añade un término que hace la cuerda **menos** sensible al maestro (baja \|r\|), y por eso desafina.
   - C_T = C_F − IS(D_s‖D_t) añade el opuesto, que sube \|r\| y afina.
   - F es el punto neutro y el único antisimétrico.
6. **Analogía matemática, no afirmación física.** D_IS(a‖b) = 2·KL(N(0,a)‖N(0,b)): la divergencia de Itakura–Saito es el doble de la de Kullback–Leibler entre dos gaussianas de media cero con varianzas a y b. Si D se leyera como una varianza de fluctuación, P y T añadirían términos de KL en sentidos opuestos. No hay ninguna prueba de que eso tenga contenido físico aquí.
7. **Qué no implica esta lectura.**
   - No implica que una cuerda física pueda calcular ρ por sí misma.
   - Las reglas usan r y r′ de las tablas del modelo, igual que todas las demás, un protocolo de dos fases (libre y con maestro) y una compuerta global del maestro.
8. **Literatura.** Las familias usadas (Box–Cox, Itakura–Saito, divergencias β y α) son matemática conocida. No hice búsqueda bibliográfica sobre su uso en reglas de aprendizaje contrastivas ni sobre la novedad de esta lectura.

## 6. Resultados empíricos de un paso [N, PH]

### 6.1 La rejilla de pesos D_s^−a · D_t^−b
- **A:** dirección de L con el tamaño de cada peso, igualado al movimiento total de F.
- **B:** dirección propia del peso, con el mismo movimiento.

Estados de la rama LL de G8; entre paréntesis, los de la rama L de G7.

| (a, b) | Peso | A | B | Redes > LM (A) |
|---|---|---|---|---|
| (0,0) | 1 (L, tamaños de LM) | 0,482 (0,511) | 0,482 | — |
| (0,1) | 1/D_t | **1,284** (1,293) | 2,033 | 120/120 |
| (0,2) | 1/D_t² (T) | 0,959 (0,932) | 2,271 | 109/120 |
| (1,0) | 1/D_s | 0,337 (0,396) | 0,357 | 29/120 |
| (1,1) | 1/(D_s D_t) (F) | 0,921 (0,907) | 1,860 | 114/120 |
| (1,2) | 1/(D_s D_t²) | 0,601 (0,554) | 2,000 | 76/120 |
| (2,0) | 1/D_s² (P) | 0,146 (0,183) | −0,030 | 18/120 |
| (2,1) | 1/(D_s² D_t) | 0,432 (0,397) | 0,950 | 58/120 |
| (2,2) | 1/(D_s² D_t²) | 0,125 (0,067) | 0,985 | 28/120 |
| (−1,1) | ρ | 1,354 (1,371) | 1,880 | 120/120 |
| (−2,2) | ρ² | 1,163 (1,161) | 1,979 | 118/120 |

- Subir el exponente con maestro b de 0 a 1 ayuda siempre.
- Subir el exponente libre a perjudica siempre.

![Figura. Rejilla de pesos D_s^−a · D_t^−b: subir el exponente con maestro ayuda y subir el libre perjudica.](figures/fig4_rejilla_ab.png)

### 6.2 El factorial sobre el peso de F
Con la dirección de L y el movimiento igualado, en G8 (G7):

| | sin factor con maestro | con 1/D_t |
|---|---|---|
| sin factor libre | L: 0,482 (0,511) | 1,284 (1,293) |
| con 1/D_s | 0,337 (0,396) | F: 0,921 (0,907) |

- Efecto principal del factor con maestro: +0,69°.
- Efecto principal del factor libre: −0,25°.
- Interacción: −0,22°.

### 6.3 La familia α
Igualada al movimiento de F, G8:

| α | 1 (P) | 0,5 | 0 (F) | −0,5 | −1 (T) | −1,5 | −2 |
|---|---|---|---|---|---|---|---|
| A: dirección de L | 0,146 | 0,558 | 0,921 | **1,024** | 0,959 | 0,824 | 0,661 |
| B: dirección propia | −0,030 | 0,966 | 1,860 | 2,245 | **2,271** | 2,141 | 1,946 |

![Figura. Familia de contrastes relativos C_α, con la dirección de L y con la dirección propia.](figures/fig5_familia_alfa.png)

### 6.4 Pasos naturales, sin igualar
Este es un factor de confusión para G9. Estados de LL (G8):

| Regla | \|paso\| medio | Saturados | Caída de fase en un paso | Con la dirección de L y ese tamaño |
|---|---|---|---|---|
| L | 0,082 | 0 % | 0,123 | 0,123 |
| P | 0,186 | 0,74 % | −0,212 | 0,016 |
| F | 0,219 | 0,07 % | 1,860 | 0,921 |
| T | 0,350 | 4,74 % | 3,222 | 1,189 |
| 1/D_t | 0,152 | 0,05 % | 1,421 | 0,940 |
| 1/D_s | 0,104 | 0 % | 0,003 | 0,024 |

La regla con peso 1/D_t da pasos más pequeños que F y una caída de fase comparable. T da pasos grandes, con un 4,7 % saturado.

## 7. Qué está demostrado y qué no

**Demostrado [D]**
- La familia C_α y sus pesos D_s^−(1+α) D_t^−(1−α).
- Las descomposiciones de Itakura–Saito y el orden C_P ≥ C_F ≥ C_T.
- La simetría de intercambio.
- El signo de los términos extra dentro de cada cuenca.
- La equivalencia exacta ρ > 1 ⟺ empujón hacia el armónico.
- La variable z y su margen [−z_s, 1 − z_s].
- Las cotas por ejemplo.
- Que un peso del estado libre no cambia la proporción de direcciones dentro de un mismo estado libre.

**Observado en un paso, post hoc [N, PH]**
- El factor con maestro mejora y el libre empeora.
- El indicador binario basta y el factor invertido o barajado no sirve.
- P concentra su peso en z_s ≈ 0.

**Sin demostrar [H]**
- Que esto cause la ventaja de F **durante el entrenamiento**.
- La lectura física de "relajar la cuerda" más allá de la equivalencia exacta.
- Cualquier generalidad fuera de este protocolo.

**Limitaciones**
- Un paso, sin realimentación, sobre 4 instantes × 120 redes de trayectorias de L.
- La métrica mide afinado, no tarea: la parte R afina el 100 % y saca 0/120.
- El hallazgo se buscó sobre las mismas semillas que lo evalúan.
- Modelo continuo con extremos congelados.
- No hice revisión bibliográfica.
