# C3 — Condiciones de q, tipo de disipación y maestro (Claude, auditoría matemática)

Alcance: solo ecuaciones y evaluación de formas cerradas (`c3_audit_check.py`). **Sin entrenamientos, sin tocar modelo ni manuscrito.**
Marcas: **[D]** derivado de ecuaciones · **[N]** comprobado numéricamente sobre forma cerrada · **[H]** hipótesis que exige simulación.

## 1. ¿Qué pide la selección armónica a q? 
- [D] Con q=k_r−iκ, la energía de una cuerda es P(L)·S·[1+r(L)c] y r=R/P depende de L **solo** por (k_r, κ) (|k|² es un factor global). r′(L*)=0 exactamente en k_r L*=mπ.
- [D] r*=−(−1)^m/cosh(κL*), r″=(−1)^m|k|²/cosh(κL*) ⇒ **r*·r″<0 para todo κ>0, k_r>0.**
- [N] Barrido κ/k_r ∈ {0.001…5}: ceros de r′ en k_rL=mπ (desv. ≤4·10⁻⁴, límite de la derivada numérica; a κ/k_r≥1 algunos ceros se pierden por r′~e^{-…}, no por la teoría).
- Condiciones suficientes: (i) onda propagante, k_r>0; (ii) κ>0 finito; (iii) un solo ω (aproximación de fasores); (iv) energía con T real. **No** hace falta ningún valor concreto de κ/k_r.
- Pero la *fuerza* sí depende de κ: [D] |r″|=|k|²/cosh(mπκ/k_r). Con Q=k_r/κ=20.3: m=1 → 0.99|k|², m=10 → 0.41|k|². Con κ/k_r=1: m=1 → 0.086; κ/k_r=2 → 0.004. Selectividad práctica: m ≲ Q/π.
- κ→0: |r*|→1, a=1+rc_s→0; el denominador de 𝒜 se vuelve singular (colas pesadas). [H] qué hace el aprendizaje ahí.
- Estabilidad [D, de C1 §8]: λ_m=−(|k|²/cosh u)(νM₁+S/cosh u), u=κL*. q entra solo por |k|², u; M₁ y S dependen además de las fases de extremo (impedancia, §3).

## 2. ¿Importa aire vs Kelvin–Voigt? 
- [D] k²=(ω²−iωa)ρ/(T+iωρη). Posiciones, r*, r″ dependen **solo del q complejo** a la ω de trabajo. Aire (a) y KV (η) son equivalentes para la selección si dan el mismo q.
- [D] **No** equivalentes en: (a) impedancia característica Z₀=T_c·k (fase y módulo) → fases de extremo → c, 𝒜, M₁, S; (b) V usa ¼T∫|y′|² con T real: la parte viscosa de KV no está en V (V no es el potencial de la dinámica disipativa; vale lo mismo para el aire); (c) dependencia en ω (a constante, KV ∝ω): irrelevante a ω fijo, relevante si hay salto de frecuencia o transitorios; (d) el error de extremo O(1/N) de la discretización (C1 §2).
- [N] (ω=3):

| caso | a | η | k_r | λ/2 | κ | arg Z₀ | \|Z₀\| |
|---|---|---|---|---|---|---|---|
| original | 0.25 | 1.5625 | 0.171437 | 18.325 | 0.008444 | −1.94° | 5.2615 |
| solo KV, κ igual | 0 | 10.13 | 0.170731 | 18.401 | 0.008444 | **+2.83°** | 5.2650 |
| solo aire, κ igual | 0.296 | 0 | 0.171567 | 18.311 | 0.008444 | −2.82° | 5.2649 |

## 3. ¿Igualar la atenuación espacial es un control adecuado? Parcialmente.
- [N] Iguala κ pero **no** k_r: KV-solo desplaza λ/2 +0.41 % (= +0.076 por armónico ≈ 0.0021λ por m); aire-solo −0.08 %. Esto es del orden de la distancia reportada (0.0023λ continuo): **se confunde con el efecto medido** a m≥2.
- [N] arg Z₀ cambia de signo con KV (+2.8°) frente a aire (−2.8°), con \|Z₀\| casi igual (0.07 %). Es una diferencia de fase de fuerza/impedancia que sobrevive al igualar κ. [D] No mueve los puntos fijos (dependen solo de q) pero sí M₁ y S, luego λ_m y el umbral de multiplicador.
- Control adecuado [D]: fijar el **q complejo** (k_r y κ) y variar a lo largo de la familia de 2 parámetros (ρ, a) con T_c=ρ(ω²−iωa)/q² (T=Re T_c, ωρη=Im T_c; exige T>0, η≥0). Así Z₀=T_c·q cambia (fase y módulo) a q constante.

## 4. Salida impuesta (clamp) vs empujón (β finito)
(Supuesto mío, a confirmar con el código: empujón = fuerza β·(objetivo−salida); imposición = fase/amplitud de salida fijas, β→∞.)
- [D] Δc(β)=βc₁+β²c₂+…: M₁=E[Δc/a²]=O(β), S=E[Δc²/a³]=O(β²). Con λ_m=−(|k|²/cosh u)(νM₁+S/cosh u):
  - β pequeño: manda νM₁ → el signo lo fija la **tarea y la paridad** (régimen tipo EP). Armónicos de paridad equivocada pueden ser inestables.
  - β grande/clamp: manda S/cosh u>0 → **todos los armónicos estables independientemente de la tarea** (rectificación). Cruce β_c≈cosh u·|M₁|/S (solo orden de magnitud).
- [D] Con clamp, |Δc|≤2 pero 𝒜 puede ser grande si a→0 (a_min=1−|r*|: 0.012 en m=1). El multiplicador discreto 1−h r″Ā puede salir de |·|<1 (umbral de la nota: |𝒜*|<2.27 monótono, <4.54 estable) ⇒ **posible inestabilidad por sobre-impulso (limitada por tanh) en bajos armónicos con clamp**. [H] magnitud real.
- [D] Con clamp, el extremo de salida tiene fasor fijo: la aproximación de fasores congelados es exacta en ese extremo; con empujón el fasor de salida responde a L y aparece un término extra en ∂_L ln V ≠ r′𝒜. [H] su tamaño (el teorema de la envolvente no está garantizado en un sistema disipativo no variacional).

## 5. Predicciones y falsadores
| # | Predicción | Falsada si… |
|---|---|---|
| P1 | A q complejo fijo y Z₀ variable (familia ρ,a), las posiciones de equilibrio no cambian más que el desplazamiento de discretización (−0.206 m³/N² λ) | se mueven más (>~0.005λ) ⇒ la selección depende de Z₀, no solo de q [D falsa] |
| P2 | Igualar solo κ desplaza los armónicos en ΔL≈(Δk_r/k_r)·L: +0.41 % (KV), −0.08 % (aire) | no hay tal corrimiento ⇒ error en la identificación k_r↔L* |
| P3 | Con β grande/clamp la fracción de armónicos estables **no depende de la paridad**; con β pequeño sí | la paridad sigue mandando a β grande ⇒ la rectificación S no domina |
| P4 | Pendiente de convergencia ∝ \|r″\|=|k|²/cosh(mπκ/k_r): κ×2 reduce m=10 por ≈0.22 | tasa independiente de κ |
| P5 | Variar arg Z₀ a q fijo cambia M₁, S (tasas y fracción de éxito) pero no L* | cambia L* |
| P6 | Con κ→0 el clamp produce colas pesadas y errores de convergencia más variables | lo contrario ⇒ la cola de 1/a no es relevante |
Orden por coste: P1, P2, P5 son evaluaciones de forma cerrada/respuesta lineal [N, ya posibles sin entrenar]; P3, P4, P6 requieren simulación [H].

## 6. Qué no queda demostrado
La dependencia de M₁, S con Z₀ y β es derivada solo en el modelo de fasores congelados; no he medido distribuciones de c ni verificado el esquema exacto de empujón del código. Las magnitudes de §4 son órdenes, no resultados.

## 7. Adenda tras D1/G2 (revisión de §4)
- **Esquema real del empujón** (`isonet/network.py` `settle`, `isonet/train.py`): `d[-1] += push·(answer − u[-1])`, push=2.0, solo en ejemplos con error >35°, 55 s con tol=0, integrador `u += 0.5·dt·d`, dt=0.18.
- **Corrección de §4 (CG tiene razón):** M₁∝β y S∝β² valen solo si β es pequeño frente a las tasas internas del nodo de salida (fricción 0.05 y acoplamientos, [H] ≲0.1–0.3). Con β=0.5–5 y 55 s (≫1/β) el nodo de salida llega a ≈ ±1 salvo una desviación ~ε/β: **los cuatro protocolos de G2 ya están en régimen saturado/casi-clamp**. G2 no prueba el régimen perturbativo: no refuta ni confirma mi predicción P3. Además, saturado, Δc deja de depender de β y la comparación νM₁ vs S/cosh u no se puede resolver con ecuaciones: es empírica. S>0 sigue siendo exacto; su dominio sobre νM₁ no.
- **Sobre el sobre-impulso en m=1 con clamp:** G2 (22/24, distancia 0.0024λ) no muestra señal; queda como hipótesis sin evidencia a favor.
- **Exacto vs aproximado:** exacto [D]: r′=0 en k_rL=mπ; r*, r″; |r|<P; Jacobiano λ=−r″Ā con Ā=E[𝒜] completa. Requiere (a) **derivada parcial a fasores congelados** (la regla usa ∂_L V|extremos; con la derivada total aparecen términos no ∝ r′_k: el Jacobiano deja de ser diagonal y los puntos fijos se desplazan); (b) estacionariedad estadística del promedio sobre ejemplos/mistune; (c) paso discreto y tanh: estabilidad "práctica". No exacto: signo de νM₁+S/cosh u (depende de distribuciones de c), tamaño del término de derivada total, régimen de β.
- **Aritmética de G2:** 22 vs 18 con p=0.289 es compatible con discordantes (6,2) [p=2·(1+8+28)/256=0.289], coherente con "2 redes pasan con las tres β y fallan con clamp".

## 8. Auditoría de G2 (`experiments_g2/run_g2_experiment.py`, rama `exp/g2-clamping-vs-nudge`, sin commit)
- **Modelo: discreto N=100.** El script usa `IsoNet(hidden=16, Params(omega=3, thickness=.02, motor=.5))` de `isonet/` con `units=100` por defecto; no hay modelo continuo. `isonet/` y `manuscript/` sin cambios (git status). La línea base β=2 → 18/24 coincide con el discreto (91/120 ≈ 76 %).
- **Clamp correcto:** fija `u_out=±1` antes del paso 0 y `d_out=0` solo donde la compuerta de 35° está activa; en el resto, mismas operaciones que `settle` (diferencia exactamente 0.0 en ~28 000 pares y en test unitario). Error de imposición 0.0. Misma compuerta, mismos 140/55 s, `tol=0`, mismo eta/tanh/límites.
- **Emparejamiento:** el RNG se reinicia con seed 42 y consume solo `mistune` y `u0` por paso, independientemente de L ⇒ pares exactos. Evaluación común con `score` (seed 99).
- **Diferencia clamp vs β:** el clamp salta a ±1 en el paso 0 y elimina la dinámica propia del nodo de salida; β relaja en 1/β (0.2–2 s ≪ 55 s). Con β≥0.5 el sistema ya está casi saturado: **G2 no explora el régimen perturbativo** (β ≲ fricción 0.05).
- **Estadística (recalculada de `g2_per_network.csv`/json):** McNemar exacto clamp vs β=2: (6,2) p=0.289 ✓; vs β=5: (4,2) p=0.69; vs β=0.5: (7,2) p=0.18; β=5 vs β=0.5: (6,3) p=0.51. Redes que pasan con las tres β y fallan con clamp: 14, 17. Una semilla, n=24: sin potencia para diferencias <~25 puntos.
- **Distancias respecto a armónicos propios** (extremos de r(L) del modelo discreto: 36.644, 54.959, 73.246, … frente a mλ/2 nominal): media 0.0014/0.0017/0.0010/0.0020 λ (β=.5/2/5/clamp), mediana 0.0001λ, 98.7–99.4 % a <0.01λ. La distancia nominal (0.0019–0.0024λ) sobreestima ligeramente por el desplazamiento de λ_eff y de la discretización; la conclusión (cuantización idéntica) no cambia.
- **Recomendación de CG:** correcta: no incorporar G2 al manuscrito sin reproducir las cuatro condiciones en el continuo (el modelo de referencia v2).
