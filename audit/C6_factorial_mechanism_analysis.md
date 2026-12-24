# C6 — ¿Por qué aprende el contraste logarítmico? Análisis factorial (Claude)

Sin entrenamientos, sin tocar modelo ni manuscrito, independiente del código de Gemini. Script: `c6_factorial_check.py` (Parte I: álgebra en el continuo; Parte II: **medida hacia adelante** en `isonet` discreto N=100, 24 redes en longitudes iniciales aleatorias, una evaluación de las ramas libre/maestra como en el primer paso de entrenamiento, **sin actualizar L**).
Marcas: **[E]** exacto (extremos congelados) · **[N]** comprobación numérica · **[A]** aproximación · **[H]** hipótesis.

## 0. Resultados principales
1. **A (cancelar P′/P) no es un interruptor independiente:** es consecuencia de quitar a la vez el peso de amplitud S y el de correlación a=1+rc. [E]
2. **B (quitar S) y C (denominador) sí se pueden aislar**, y hacen cosas distintas: B elimina la contaminación por cambios de amplitud (amplificada por Γ_m=2cosh u/sinh²u, hasta 84×); C no cambia el signo por ejemplo, pero decide **cómo pesan ejemplos contradictorios** y es la **única** fuente de rectificación de segundo orden. [E+N]
3. **Todas** las variantes comparten los puntos fijos armónicos y difieren en estabilidad y flujo. [E+N]
4. La **ganancia P^π** es positiva y conserva signo; reduce los pasos ≈7×, pero la medida no sugiere que baste para explicar 0/24. [N, A]
5. La separación "la rectificación organiza / el primer momento aprende" **no se deriva**: ambos salen del mismo desarrollo de Δ(c/a). Queda como hipótesis con test (§6). [H]

## 1. Familia de reglas
Con ∂_L ln V=P′/P+r′c/a, a=1+rc, y ∂_L V=S[P′a+Pr′c]=V∂_L ln V, toda regla **G=P^π·W·∂_L ln V**, **W=S^σ a^τ** (σ,τ,π∈{0,1}) es una división de ∂_L V por potencias de S, a, P. Dictionary: **V=(σ,τ,π)=(1,1,1)**, **ln V=(0,0,0)**; B=σ, C=τ, "ganancia"=π. Contraste: **ΔG=P^π[(P′/P)ΔW + r′Δ(Wc/a)]**, con Δ=maestro−libre.
- **A:** el término P′/P se cancela en ΔG ⇔ ΔW=0 ⇔ σ=τ=0 (o ΔS=Δc=0). Con solo S o solo a retirados queda (P′/P)ΔW≠0 lejos de L*. Aislarlo exige **modificar el modelo** (P=const, que además cambia P″ y P: es la ablación ya hecha, no una regla física); no lo propongo sin tu permiso.
- **C:** τ=1 (W contiene a) cancela exactamente el denominador: Δ(Wc/a)→Δ(Sc) o Δc, lineal en c.
- **π:** factor positivo dependiente de L, sin efecto en ceros ni signo (pero sí en pasos, saturación de tanh y multiplicadores).

## 2. Puntos estacionarios y estabilidad [E]
En k_rL=mπ: P′=R′=r′=0 ⇒ **ΔG=0 para las 8 variantes** (g_max ≤1.7·10⁻³ numérico, error de interpolación). Pendiente: **ΔG′(L*)=P^π[(P″/P)ΔW + r″Δ(Wc/a)]**, P″/P=−2|k|²/sinh²u, r″=ν|k|²/cosh u. Estable ⇔ **νΔ(Wc/a) > Γ_m ΔW** (Γ_m=2cosh u/sinh²u: 83.9, 21.2, 9.6, 5.5, 3.6 para m=1..5; 0.98 para m=10). [N] criterio frente a pendiente numérica: 96 000/96 000 signos.

| variante | criterio exacto (por ejemplo) | |
|---|---|---|
| ln V (σ=τ=0) | νΔc/(a_m a_s)>0 | no hay término Γ |
| W=a (σ=0,τ=1) | νΔc(1+Γ/cosh u)>0 ⇒ **νΔc>0** | mismo signo que ln V, sin denominador |
| W=S (σ=1,τ=0) | νΔ(Sc/a) > ΓΔS | contaminación por ΔS |
| V (1,1) | νΔ(Sc)(1+Γ/cosh u) > ΓΔS | ΔS=0 ⇒ **mismo signo que ln V** |
Entre armónicos (r′≠0, P′≠0) existen ceros de ΔG genéricos adicionales cuando (P′/P)ΔW=−r′Δ(Wc/a): solo ln V (ΔW=0) los reduce a r′=0 ∪ Δ(c/a)=0. [E] ⇒ posibles atractores/repulsores espurios en V.

## 3. Estructura frente a ganancia
- **Estructural:** el cociente Γ_m (curvatura relativa P″/P frente a r″), el peso 1/(a_ma_s), el término ΔW. No se corrigen con un factor.
- **Ganancia [N]:** mediana |15g| a L*+3 (cuerdas activas), m=2/3: ln V 0.437/0.351; P·ln V 0.062/0.055 (÷7); W=a 0.677/0.500; V 0.157/0.131 (÷2.8); S·a sin P 1.10/0.83. P(L*₂)/P(antirresonancia)=9.0 y P_max/P_min=12 en 30–80 ⇒ el flujo con π=1 es ~10× más débil entre armónicos. Con paso medio 0.157 para recorrer ≈9 se necesitan ≈60 de 500 pasos ⇒ **la ganancia por sí sola no explica 0/24** [N+A]; sí puede alargar la fase lenta.

## 4. Un ejemplo, amplitud, contradicción, simetría
- **Medida inicial (XOR, compuerta 35°):** maestro activo en 81 %; |ΔS/S| mediana 0.043, p90 0.46; |Δc| mediana 0.23, p90 1.09. Razón Γ_m|ΔS/S|/|Δc|: mediana 5.4/2.5/1.4 (m=2/3/4), >1 en 87/73/59 % ⇒ **la amplitud domina el signo de V a m≤3** [N, congelado].
- **Acuerdo de signo con ln V, por ejemplo:** W=a 100 %; W=S 72/76/80 %; V 93/93/93 % (m=2/3/4) [N]. Confirma [E]: el signo por ejemplo lo rompe σ, no τ.
- **Por cuerda (media sobre ejemplos contradictorios):** W=a baja a 82/76/71 % (n_act=2/3/4); V 75/71/64 %; ln V 100 %. **Con ejemplos contradictorios C decide quién gana**: el peso 1/(a_ma_s) favorece ejemplos con a pequeño (ya cerca del modo menos tensado). [N]. Fracción estable en armónico: ln V .54/.56/.53; W=a .48/.52/.48; W=S .37/.43/.40; V .40/.45/.40.
- **Alternancia de paridad:** con ejemplos conflictivos, la estabilidad de una cuerda en m y m+1 coincide en 44–47 % (no es anticorrelación pura) y en m, m+2 en 95 % [N]. Con ejemplos consistentes sí alterna (νΔc) [E].
- **Fluctuaciones simétricas:** intercambiables ⇒ ⟨Δ(c/a)⟩=0 [E]. Rectificación = covarianza Cov(Δc,c̄)>0 con el denominador: ln V: +0.198; **W=a: −0.0004 (lineal, sin rectificación)** [N]. V: lineal en (S,Sc); solo acopla momentos cruzados ΔS·Δc.
- **Cambios de amplitud:** solo σ=1; invisibles en ln V y W=a.

## 5. Falsación pedida
- **V puede funcionar:** si ΔS=0 (mismo signo que ln V, [E]) o a m alto (Γ→1 en m=10). Predice: V mejora con m creciente.
- **ln V puede repeler:** cuerdas con νE[Δ(c/a)]<0 (preferencia consistente de la paridad opuesta); en inicial ≈46 % de cuerdas inestables en cada armónico [N]. Sin rectificación habría cuantización de media red (una paridad).
- **Quitar un término favorece cuantización sin aprender:** maestro aleatorio (B1: 83 % a <0.01λ, 0/24 perfectas, ya medido); P=const (d=0.013λ, 7/24, ya medido) ⇒ **cuantizar no implica aprender**; ablaciones que quiten C dejan el primer momento intacto [E].
- **Contraejemplos a necesidad/suficiencia:** C no es necesario para el signo por ejemplo ([E,N]); S sí contamina (B necesario para signo limpio); A no es independiente; ninguno de los tres es *suficiente* para aprender XOR (B1 y P=const).

## 6. Función frente a organización [H]
Organización armónica = existencia de puntos fijos (común) + estabilidad en cada m: primer momento νE[Δ(c/a)] (alterna con paridad, depende de la tarea) + rectificación (Cov>0, no depende de la paridad). Esa separación funcional **no está demostrada**: la rectificación depende de la covarianza entre el cambio del maestro y el nivel de correlación, que a su vez depende de la tarea; y el denominador (C) interviene en ambos. Test sin entrenar nuevo: en redes ya entrenadas, medir por cuerda νE[Δc], Cov(Δc,c̄) y la paridad del armónico final, separando cuerdas con ejemplos consistentes y conflictivas.

## 7. Predicciones (registradas antes de conocer nuevos resultados de Gemini)
Variantes implementables (requieren tu permiso; ninguna se ha ejecutado): **R0** ln V; **R1** P·∂lnV; **R2** W=a (=∂V/(SP)); **R3** W=S (=∂V/(aP)); **R4** V.
| # | Predicción | Falsa si |
|---|---|---|
| Q1 | Las 5 conservan puntos fijos armónicos: distancia media ≤0.01λ para todas las cuerdas que se mueven | alguna con deriva sistemática >0.02λ |
| Q2 | Signo local: R0=R1=R2 por ejemplo (100 %); R3≈72–80 %; R4≈93 % | otro valor (±5 puntos) en repetición |
| Q3 | Orden de éxito XOR (perfectas): R0 ≥ R2 > R3, R4 (con ≥5 semillas×24) | R2 o R3 ≥ R0 con p<0.05 |
| Q4 | R1 (gana solo en paso, ÷7): no peor que R0 en más de 6/24 | R1 ≤12/24 con R0≥20 (entonces importa el presupuesto de pasos) |
| Q5 | R2 (sin rectificación): cuantiza (≥90 % a <0.01λ) pero con menos perfectas que R0 | R2 =R0 en ambas |
| Q6 | R4: fracción a <0.01λ crece con m (m≥4 > m=2) | no crece / decrece |
| Q7 | R4 con 'a' igualado: si ΔS fuera 0 (diagnóstico) cuantiza | sigue sin cuantizar ⇒ el fallo de V no es amplitud |
| Q8 | En R0, cuerdas con un único ejemplo consistente muestran paridad dominante; cuerdas conflictivas, ambas paridades | sin diferencia |
| Q9 | Barrido de ganancia c∈[0.3,10] en R4: **no** llega a 23/24 | llega ⇒ el fallo era de escala |

## 8. Qué requiere simulación y no se puede deducir
Por qué V obtiene 0/24 (la teoría local da 40–45 % de cuerdas estables y 93 % de acuerdo de signo por ejemplo, no cero); el papel dinámico del peso 1/(a_ma_s) en XOR; la separación función/organización; la validez fuera de extremos congelados; el efecto de la compuerta a lo largo del entrenamiento. Parte II es un solo instante (longitudes iniciales) en N=100, no la dinámica.
