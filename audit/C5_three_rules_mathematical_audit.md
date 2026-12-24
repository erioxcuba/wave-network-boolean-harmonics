# C5 — Auditoría matemática comparativa de las reglas (Claude)

Solo evaluación de fórmulas cerradas (`c5_audit_check.py`): **sin entrenamientos, sin tocar modelo ni manuscrito.**
Marcas: **[E]** exacto (modelo continuo amortiguado, extremos congelados salvo que se diga) · **[N]** comprobado numéricamente · **[A]** aproximación · **[H]** hipótesis sin demostrar.
Notación: q=k_r−iκ, u=κL*, ν=(−1)^m, C0=¼TA²|k|², D=sin²k_rL+sinh²κL, V=S[P+Rc]=PSa, a=1+rc.

## 0. Veredicto sobre la corrección de CG
**CG tiene razón.** En k_rL=mπ se anulan P′ **y** R′ (no solo r′), para cualquier pérdida κ>0 [E], y también en el modelo discreto N=100 con error ≤1.2·10⁻⁴λ [N]. Por tanto **∂_L V=S(P′+R′c)=0 en los armónicos para todo S y c**: la regla basada en V **sí conserva los puntos fijos armónicos** (aprox. de extremos congelados). Esto invalida (i) la frase de la nota §3.4 "P′≠0 en L*, luego ∂_L V no preserva los puntos fijos" y (ii) mi propio C4 §4 ("los ceros de g_V quedan desplazados de r′=0"), que retiro.

## 1. Derivadas en los armónicos (pérdidas ≠ 0) [E]
Con N_P=½[sinh2κL/2κ+sin2k_rL/2k_r], N_R=½[cos k_rL sinhκL/κ+sin k_rL coshκL/k_r]: P=C0N_P/D, R=−C0N_R/D, y
N_P′=sinh²κL+cos²k_rL, N_R′=cos·cosh+½ sin·sinh(κ/k_r−k_r/κ), D′=k_r sin2k_rL+κ sinh2κL.
En k_rL=mπ: D=sinh²u, D′=2κ sinh u cosh u, N_P=sinh u cosh u/2κ, N_P′=cosh²u, N_R=ν sinh u/2κ, N_R′=ν cosh u ⇒ **P′=R′=0, r′=0**. Segundas derivadas:

| | valor en L* |
|---|---|
| P | C0 cosh u/(2κ sinh u) |
| R | −ν C0/(2κ sinh u) ; r=−ν/cosh u |
| P″ | −C0|k|² cosh u/(κ sinh³u) < 0 (máximo de resonancia) |
| R″ | ν C0|k|²(sinh²u+2)/(2κ sinh³u) |
| r″=(R″P−RP″)/P² | ν|k|²/cosh u |
| (P−|R|)″ | C0|k|²(cosh u−1)²/(2κ sinh³u) > 0 |
| (P+|R|)″ | −C0|k|²(cosh u+1)²/(2κ sinh³u) < 0 |

[N] coinciden con diferencias finitas (m=1..10) a 5–6 cifras. Además P−|R| (energía del modo menos tensado) tiene **mínimos exactamente en k_rL=mπ** y P+|R| máximos ahí [E por la tabla, N en m=1..6]. Límite sin pérdidas u→0: P″/P→−2|k|²/u², r″→ν|k|².

## 2. Estabilidad local de las cuatro reglas (extremos congelados)
Modos de extremo: e₋=½|a+νb|²=S(1+νc)/2 (menos tensado), e₊=½|a−νb|²=S(1−νc)/2 (más tensado). Entonces V=e₋(P−|R|)+e₊(P+|R|) y **V″=e₋κ₋+e₊κ₊** con κ₋=(P−|R|)″>0, κ₊=(P+|R|)″<0, |κ₊|/κ₋=coth⁴(u/2) (≈2.8·10⁴ en m=1).

**(a) Descenso de V** (ε̇=−V″ε): estable ⇔ νc > c_crit=2cosh u/(1+cosh²u): 0.99993 (m=1), 0.9989 (2), 0.9946 (3), 0.964 (5), 0.70 (10) [E]. Salvo alineamiento casi perfecto de los extremos con el modo e₋, **los armónicos son máximos de V (repulsores)**.

**(b) Descenso de ln V**: ln V″=V″/V (pues V′=0), **mismo criterio** de signo [E]; solo cambia la ganancia (normalizada por V): ln V″=|k|²[f₋/(cosh u+1) − f₊/(cosh u−1)], f±=fracción de V en cada modo.

**(c) Contraste de V:** ε̇=λ_Vε con λ_V=−⟨P″ΔS+R″Δ(Sc)⟩=−⟨Δe₋κ₋+Δe₊κ₊⟩ [E]. Con |P″|≈|R″| para u pequeño, ΔS y Δ(Sc) entran con **igual peso**; λ_V≈|κ₊|·⟨Δe₊⟩: estable ⇔ el maestro **reduce** la energía del modo más tensado |a−νb|² (m pequeño; exacto: Δe₋κ₋>|κ₊|Δe₊ ⇒ Δe₋/Δe₊ > coth⁴(u/2)). Depende de cambios de amplitud (ΔS), no solo de la correlación.

**(d) Contraste de ln V:** λ=−r″Ā con Ā=⟨Δc/(a_m a_s)⟩ [E]. Derivación: el término P″ **se cancela exactamente** (P″[(1+rc_m)/a_m−(1+rc_s)/a_s]=0), y queda r″(c_m/a_m−c_s/a_s)=r″Δc/(a_ma_s). Equivalente en modos: λ=+(2|k|²cosh u/sinh²u)Δf₊ ⇒ estable ⇔ el maestro reduce la **fracción** f₊ del modo tensado; S y ΔS no intervienen.

Ganancias (código N=100, unidades de `P_grid`, [N]): |κ₊| por unidad de Δe₊: 0.53 (m=2), 0.157 (3), 0.066 (4), 0.020 (6); multiplicador del mapa 1−15λ: 15|κ₊|=8.0, 2.4, 0.99, 0.29. Para ln V, 15|r″|=0.44 por unidad de Ā.

## 3. Amplitudes, correlaciones y patrones
| caso | V-contraste | ln V-contraste |
|---|---|---|
| ΔS=0, un patrón, c fija | λ_V=−R″SΔc: signo = −νΔc (igual que ln V) | λ=−r″Δc/(a_ma_s): signo −νΔc |
| ΔS≠0 (el maestro cambia amplitud) | domina Δe₊: puede desestabilizar cualquier armónico sea cual sea Δc | ΔS no interviene [E] |
| c fluctuante | lineal en (ΔS,Δ(Sc)): sin rectificación por denominadores; solo por covarianzas | rectificación de denominadores (§4) |
| varios patrones | promedio de contribuciones de signo mixto; solo cuenta su media ponderada por compuerta | idem con Ā=f_act·E[𝒜|activos] |
Con varios patrones de preferencia de paridad opuesta, el término de primer orden puede cancelarse y decide el segundo (§4). [A] todo bajo extremos congelados.

## 4. Fluctuaciones simétricas de la correlación [E + N]
𝒜 es **antisimétrica** bajo m↔s. Por tanto: si (c_m,c_s) son **intercambiables** (misma ley), ⟨𝒜⟩=0 exactamente, y si Δc es simétrico e independiente de c̄=(c_m+c_s)/2, también (MC: ±4·10⁻⁴, 7·10⁻⁵). **No hay rectificación estabilizadora por fluctuaciones simétricas puras**: queda neutro (λ=0) al orden considerado.
La rectificación depende de la covarianza: Ā≈E[Δc]/ā² − 2r Cov(Δc,c̄)/ā³ ⇒ contribución a λ: −2|k|²Cov(Δc,c̄)/(cosh²u·ā³) (usa r r″=−|k|²/cosh²u<0): **estabiliza ⇔ Cov(Δc,c̄)>0**, para todo m.
- Maestro = estado libre + perturbación independiente (Δc⟂c_s): Cov=Var(Δc)/2>0 ⇒ estabiliza; reproduce la nota (MC: +0.196 frente a la fórmula de 2.º orden +0.155, error de truncado ≈25 % con r=−0.9, σ=0.2).
- Base invertida (c_s=c_m+Δ): signo opuesto (MC −0.197).
- **Régimen clamp** (c_m fijado por el objetivo, c_s fluctúa): Cov=−Var(c_s)/2<0 ⇒ **la rectificación desestabiliza** [E en el modelo; H que ocurra en el sistema real]. Para V-contraste no hay este término.

## 5. Sistema continuo frente al mapa discreto
- Continuo: ε̇=λε con λ de §2. Mapa discreto (F con pendiente 15, C4): m=1−15λ, estable ⇔ 0<15λ_eff<2 con λ_eff=−λ (mi signo: λ<0 estable). Ln-contraste: umbrales 2.27/4.54 de la nota [E]. Con ganancia mayor (V a m bajos: 15|κ₊|Δe₊>2 si Δe₊>0.25 en m=2) → ciclo de periodo 2 acotado por tanh (±1.5) [A].
- Descenso de V/ln V con paso h: m=1−hV″: criterio igual al continuo en signo; rectificación de Itô O(h²) como en C1 §8 [A].
- La compuerta de 35° y los topes no cambian el criterio local; sí la variedad neutra.

## 6. Qué corregir
1. **Nota §3.4** (la frase con "P′(L)ΔS(1+rc)" / "P′≠0 en L*"; no he podido identificar la numeración (31)): el término es un desarrollo algebraico válido, pero su valor en L* es 0. Correcto: V-contraste **conserva** los armónicos y difiere en estabilidad/ganancia (peso de ΔS, P″ dominante) y en el flujo entre armónicos [H que explique 0/24, 0.124λ≈0.125λ uniforme].
2. **Nota §3.1/§3.3 y C1/C2:** "ln V cancela P′/P" sigue siendo identidad cierta, pero **no** es la causa de que V no cuantice; en ln V además se cancela P″ y S. Mi C2 ("conservar … ln V cancela P′/P") debe reformularse con este matiz.
3. **Nota §3.3 "segundo momento: estabilización simétrica":** válida solo si Δc⟂c_s con base libre (Cov(Δc,c̄)>0); con fluctuaciones intercambiables es neutra y con taught fijado es desestabilizadora. Mi C1 §8 ("estabiliza para todo armónico sin importar paridad") debe llevar esa condición.
4. **Nota §3.2 y C1:** r*, r″ amortiguados y su cota ya correctos; añadir P′=R′=0.
5. **C4 §4:** retirar el desplazamiento de ceros de g_V; la diferencia es de curvatura/signo (ΔS) y flujo, y c·g_V no cambia estabilidad (λ_V se escala por c>0 sin cambiar su signo) [E].
6. **Relajación 003:** `relax.py` no es descenso congelado: escala "on if less, back if more" sobre el estiramiento **vivo** (extremos libres), sin contraste, un patrón, sin normalizar. El análisis congelado dice que los armónicos son máximos de V salvo νc≈1, luego su cuantización necesita que los extremos adopten el modo e₋: entonces la energía mínima sobre estados es P−|R|, con **mínimos exactos en los armónicos** [E la función; **H** que la red 003 ocupe ese modo; verificable midiendo c sin entrenar].

## 7. Predicciones/falsadores (sin simulación nueva requerida para las dos primeras)
| # | Predicción | Falsa si |
|---|---|---|
| R1 | En 003 el nodo-extremo satisface νc≈1 en los armónicos (c medido en el estado vivo) | c≠ν en armónicos estables de 003 |
| R2 | En los logs existentes, signo(ΔS)·signo(Δe₊) predice los armónicos perdidos con V-contraste | no hay relación |
| R3 | V-contraste con ΔS forzado a 0 (diagnóstico, no regla) se comporta como ln V en signo | sigue sin cuantizar |
| R4 | Clamp fuerte: Cov(Δc,c̄)<0 en cuerdas conectadas a la salida ⇒ rectificación desestabiliza | Cov>0 y no hay efecto |
| R5 | V y ln V descenso (no contraste) repelen de armónicos salvo νc>c_crit | atraen con c medido <c_crit |

## 8. Resumen de lo no demostrado
Aproximación de extremos congelados (la regla real usa ∂_L parcial pero la dinámica es viva); distribución conjunta de (c_m,c_s) y de (ΔS,Δ(Sc)) no medidas; ninguna de R1–R5 comprobada; la explicación causal del fallo de V-contraste (0/24) es hipótesis.
