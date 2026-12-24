# C7 — Ponderación y rectificación en el contraste logarítmico (Claude)

Sin entrenamientos ni actualización de longitudes; sin tocar modelo, manuscrito ni `main`. Scripts: `c7_ponderation_check.py` y `c7_continuum_net.py` (red continua construida con las mismas clases `isonet`, tablas sustituidas por formas cerradas; validada frente al discreto: error de self ∝1/N y de cross, P, R ∝1/N², N=100/400/2000). Medidas "hacia adelante": 48 redes continuas en longitudes aleatorias, una evaluación libre/enseñada con compuerta 35°.
Marcas: **[E]** exacto · **[A]** aproximación (extremos congelados) · **[N]** numérico · **[H]** hipótesis.

## 0. Erratas a mi C6 (importante)
1. C6 §0/§2 decían que la contaminación por amplitud se amplifica con Γ_m "hasta 84×" en V, y C6 §4 que "la amplitud domina el signo de V a m≤3". **Es incorrecto para V.** Con W=Sa la parte de correlación también se amplifica (factor Λ_m, §4 aquí) y el cociente intensidad/correlación es |(c̄−νc_crit)ΔS|/(S̄|δ|), de orden ΔS/(S|δ|): **mediana 0.15, 14–15 % >1** (continuo, N), coherente con 93–94 % de acuerdo de signo por ejemplo entre V y ln V. La amplificación por Γ_m sí es real para W=S (σ=1, τ=0), no para V.
2. Predicción C6-Q6 ("V mejora con m porque Γ→1") queda **retirada** (su motivo era ese error). El criterio numérico de C6 (96 000/96 000) es válido; su lectura verbal no.
Los demás resultados de C6 (todas las variantes comparten puntos fijos; A no aislable; acuerdos de signo medidos) se mantienen. No he modificado el archivo C6 publicado.

## 1. Identidad y signos [E]
Con D=1+rc_s, a_m=D+rδ>0 (|r|<1): **A=δ/(D a_m)=A₁+A₂**, A₁=δ/D² (tangente: derivada de c/(1+rc) en el estado libre), **A₂=−rδ²/(D²a_m)=−r·Q**, Q=δ²/(D²a_m)≥0 (secante menos tangente). Por tanto:
- sign A=sign δ (por ejemplo, siempre); sign A₁=sign δ; **sign A₂=sign(−r)=ν en armónico y sign(−r) en cualquier L**, independiente de la tarea. [N: 100 % en 500 000 muestras]
- En el armónico r*=−ν/cosh u, r″=ν|k|²/cosh u, y con ε̇=g=−r′⟨A⟩: **λ=λ₁+λ₂, λ₁=−ν(|k|²/cosh u)⟨A₁⟩, λ₂=−(|k|²/cosh²u)⟨Q⟩<0** (u=κL*). [E]

## 2. Puntos estacionarios y estabilidad
- **Completa:** g=r′H, H=−⟨A₁⟩+r⟨Q⟩. Ceros: r′=0 ∪ {H=0}; estos últimos exigen r=⟨A₁⟩/⟨Q⟩, |r|<1, es decir |⟨A₁⟩|<|⟨Q⟩|: aparecen puntos fijos fuera de armónico solo con primer momento débil. [E]
- **Solo A₁:** g₁=−r′⟨δ/D²⟩. Ceros: r′=0 ∪ ⟨δ/D²⟩=0. Estable en armónico ⇔ ν⟨A₁⟩>0.
- **Solo A₂:** g₂=r r′⟨Q⟩=⟨Q⟩·½(r²)′. Ceros: **r′=0 (armónicos, estables: máximos de r²) ∪ r=0 (inestables: mínimos de r²)**. Para cualquier L, estado y δ≠0, sign g₂=sign (r²)′ [E; N 200 000/200 000 puntos]. Los ceros de r (28.68, 46.58, 64.71, 82.94 …) son las fronteras de cuenca y casi coinciden con los puntos medios entre armónicos (solo 3.6 % de L aleatorias caen en un armónico distinto del más cercano).

## 3. ¿Cuándo A₂ restaura hacia los armónicos?
**Siempre que δ≠0** [E]: λ₂<0 en todos los armónicos, ambas paridades y cualquier tarea; desaparece solo con δ→0 (compuerta apagada) o con a_m→∞ (no ocurre). La regla "A₂ sola" es un ascenso ponderado de ½r² que asigna cada L al armónico de su cuenca **sin mirar la tarea**. [N] referencia nula sin entrenar (120 redes continuas): longitudes aleatorias 0/120 XOR perfecto (acc 0.237); ajustadas al armónico de su cuenca 0/120 (acc 0.404); al más cercano 0/120 (0.401). Es decir, **organizar sin función no resuelve XOR** (consistente con maestro aleatorio: 82.95 % cuantizado, 0/24).
Límite: por ejemplo suelto A₂ nunca invierte el signo de A (A=δ/(D a_m)); **solo rescata promedios con cancelación**: en cuerdas con A₁ inestable (paridad "equivocada"), A₂ las vuelve estables en 29 % (m=2), 30 % (m=3), 28 % (m=4); el rescate crece con el número de ejemplos activos (16→26→36 % para n_act=2,3,4). [N, estados iniciales, N.B.: la mediana |⟨A₂⟩|/|⟨A₁⟩| es 0.79–0.91]

## 4. Paridad par/impar [E+N]
λ₂ es igual en ambas paridades; λ₁ alterna con ν. Por m: λ₂∝1/cosh²u, λ₁∝1/cosh u ⇒ la rectificación pesa relativamente menos a m alto (a u=1.55 cosh=2.4). Con ejemplos conflictivos la estabilidad de una cuerda en m y m+1 coincide en 48 % (A₁ solo: 47.5 %) y en m, m+2 en 95 % (96.5 %) [N]. Solo **18 %** de las cuerdas con maestro tienen todos sus ejemplos activos con el mismo signo de δ en los estados iniciales [N]: la preferencia consistente es minoritaria.

## 5. ¿Contiene A₂ información de la tarea?
- **Signo: no** (sign A₂=−sign r) [E]. **Magnitud y pesos: sí**: Q=δ²/(D²a_m) crece con el error (δ²) y con el acercamiento al bloqueo (a_m pequeño), que depende de la tarea. [E] Un contraejemplo a "A₂ solo organiza": además de ordenar, A₂ pesa más a las cuerdas más enseñadas; pero la asignación de armónico que produce es independiente de la tarea (§3).
- **Contraejemplo a "A₁ aprende / A₂ organiza":** (i) A₁ también organiza (§6); (ii) A₁ ya incluye la normalización 1/D²; (iii) acuerdo del signo por cuerda con ln V: **solo A₁ 0.81, solo A₂ 0.53 (azar)** [N] ⇒ A₂ no aporta signo de tarea; pero ninguna de las dos reproduce ln V (el producto 1/(D a_m) importa).

## 6. ¿Puede A₁ organizar sola?
Si ⟨δ/D²⟩ mantiene un signo s₀ en todo L y tiempo, g₁=−s₀ r′·(positivo): flujo monótono, descenso sobre s₀r: **atractores = armónicos de paridad ν=s₀ (red de paso λ), repulsores = los de paridad opuesta** [E]. Organización "de media red". Con conflicto de signos, deriva débil/difusa. [N] estables: A₁ 0.35 vs completa 0.54 (m=2; 0.37/0.55, 0.35/0.53 en m=3,4).
Para ver el efecto del peso: ln V suma ejemplos con peso ∝1/(D a_m): **dominancia** (mayor|A_e|/Σ|A_e|) mediana 0.74 frente a 0.55 con pesos iguales (|δ|); el signo de la suma = signo del ejemplo dominante en 97.3 % de las cuerdas frente a 91.2 % (suma lineal). [N] Hipótesis [H]: la normalización no lineal funciona como "ganador-se-lo-lleva" que resuelve patrones contradictorios (ejemplos más cerca del bloqueo mandan).

## 7. Dependencia de la referencia [E+N]
Con estado libre como base A₂ tiene signo ν; con estado enseñado como base A₂′=+rδ²/(D_m²D_s) tiene signo −ν (desestabiliza); con **referencia simétrica** (c̄) A₂ es impar en δ y su mediana es ≈0 (±0.0004; fracción negativa 0.47–0.55). MC (δ⟂c_s simétrica, r=−0.9): ⟨A⟩=+0.195 en todos; ⟨A₂⟩=+0.205 (libre), −0.452 (enseñado), +0.042 (simétrica). Datos reales (mediana de ⟨A₂⟩): +1.60/−0.72/+0.45 (libre, m=2,3,4), −1.52/+0.75/−0.45 (enseñado), ≈0 (simétrica). **La separación A₁/A₂ es una descomposición de representación, no intrínseca**: lo invariante es ⟨A⟩ y Cov(δ,c̄) (C5). Predicción [H]: un contraste simétrico ±β alrededor del estado libre (cf. EP simétrica, Laborieux et al. 2021 — cita no releída en esta sesión) pierde la rectificación.

## 8. Mapa discreto con tanh
Continuo: λ=λ₁+λ₂. Mapa: ε_{t+1}=(1+15λ)ε, estable ⇔ −2<15λ<0; **15λ₂<−2 (sobre-impulso por A₂, aunque λ₂<0 sea estable en continuo)** en 24 %/10 %/5 % de las cuerdas (m=2,3,4) y 15|λ₁|>2 en 23/11/6 % a estados iniciales; |1+15λ|>1 (inestable o sobre-impulso) en 51/45/47 % [N]. Las colas vienen de 1/a_m y 1/D² (bloqueo). tanh acota el paso (±1.5=0.04λ): estabilidad "práctica" con ciclos de periodo 2, y además E[F(g)]≠F(E g): la suma A₁+A₂ **no es aditiva bajo F** [E]. A₂∝δ² decae más rápido que A₁∝δ al converger ⇒ predicción: |λ₂|/|λ₁| decrece durante el entrenamiento [H].

## 9. Contraste de energía: intensidad frente a correlación (tarea §4) [E, N]
Para W=Sa: ΔG′(L*)=P″Δ(Sa)+Pr″Δ(Sc), P″/P=−p, p=2|k|²/sinh²u. Identidades exactas (error 10⁻¹⁵): **Δ(Sa)=āΔS+rS̄δ**, Δ(Sc)=c̄ΔS+S̄δ (medias de las dos ramas). Resulta
**ΔG′=P·K·ν·[ S̄δ + (c̄−νc_crit)ΔS ]**, K=(|k|²/cosh u)Λ_m, **Λ_m=(cosh²u+1)/sinh²u=1+2/sinh²u** (83.9, 21.2, 9.6, 5.5, 3.8 para m=1,2,3,4,5), c_crit=2cosh u/(1+cosh²u).
- El "término geométrico" −Pp·Δ[S(1+rc)]=−Pp[āΔS + rS̄δ]: su parte de **correlación** −Pp r S̄δ=νP(p/cosh u)S̄δ **tiene el mismo signo y estructura que el término útil** νP(|k|²/cosh u)S̄δ; la suma multiplica la señal de correlación por Λ_m (una **ganancia dependiente de m**, no contaminación). Su parte de **intensidad** −Ppā ΔS se combina con r″c̄ΔS en (c̄−νc_crit)ΔS: se anula en c̄=νc_crit (bloqueo total) y es O(1)·ΔS, no Γ_mΔS.
- Intensidad/correlación (continuo, estados iniciales): mediana 0.148/0.158/0.142 (m=2,3,4), p90 ≈1.55, fracción >1 ≈0.14–0.15; la fórmula coincide con la pendiente numérica (mediana error 0.6–2.5 %, signos 100 %).

## 10. Relación con G5 [N, observacional]
Acuerdo de signo con ln V: por ejemplo: lineal 1.00, S-conserva-geom=0-norm 0.95, V 0.93–0.94; **por cuerda**: S-conserva 0.97–0.98, lineal 0.72–0.77, V 0.67–0.71. Los éxitos de G5 (24/24 con S-conserva; 10/24 lineal; 0/24 V; 22/24 ln V) siguen el mismo orden que el acuerdo por cuerda (n=4 variantes: correlación sugestiva, no causal). Que el signo **por ejemplo** coincida (lineal 100 %) pero no el **por cuerda** localiza la diferencia en la **ponderación entre ejemplos** (normalización), no en el signo local.

## 11. Predicciones (registradas antes de nuevos resultados de Gemini)
| # | Predicción | Falsa si |
|---|---|---|
| E1 | A₂-sola cuantiza (≥90 % de las cuerdas que se mueven a <0.01λ) y resuelve ≤1/24 XOR | ≥3/24 XOR |
| E2 | A₁-sola: menos cuantización que ln V y concentración de paridad en cuerdas consistentes (>80 % en una sola paridad) | cuantización ≥ ln V y sin concentración |
| E3 | Orden de éxito XOR: ln V ≈ S-conserva > A₁-sola ≥ lineal > V (≥5 semillas×24, McNemar estratificado) | A₁-sola ≥ ln V−2 (rectificación innecesaria) o A₁-sola < V |
| E4 | Contraste simétrico ±β: pérdida de cuantización con maestro aleatorio (≤50 % a <0.01λ frente a 83 %) | cuantización ≥75 % |
| E5 | A₂/A₁ decrece al avanzar el entrenamiento (mediana de |λ₂|/|λ₁| por época) | crece |
| E6 | Sin tanh (paso lineal 15g), 5–24 % de las cuerdas (m=2..4) oscilan con periodo 2 en las primeras iteraciones | ninguna oscila |
| E7 | Pesos iguales entre ejemplos (cambiar 1/(D a_m) por 1) reduce acuerdo por cuerda a ≈0.75 y el éxito a nivel lineal (≈10/24) | éxito ≈22/24 |
| E8 | En redes entrenadas, cuerdas con ejemplos de signo consistente muestran paridad dominante; las conflictivas, ambas | sin diferencia |
Nada de lo anterior se ha ejecutado como entrenamiento; las variantes nuevas (A₁-sola, A₂-sola, contraste simétrico, pesos iguales) requieren permiso antes de implementarse.

## 12. No demostrado
Efecto dinámico del peso 1/(D a_m) en XOR; si "ganador-se-lo-lleva" es la causa; validez fuera de extremos congelados; distribuciones de (δ,c_s) tras entrenamiento (solo medí estados iniciales); relación causal entre acuerdo de signo y éxito; todos los resultados de la Parte III son nulos de configuración, no dinámica.
