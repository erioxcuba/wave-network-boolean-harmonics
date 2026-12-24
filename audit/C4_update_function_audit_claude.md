# C4 — Función de ajuste F(g) y escala de la señal (Claude)

Solo análisis; **sin entrenamientos, sin tocar modelo ni manuscrito.** [D]=derivado de ecuaciones · [H]=exige simulación.
Variantes (supuesto: el límite rígido es ±η=±1.5; confirmar): F_tanh=1.5·tanh(10g)=15g−500g³+…; F_lin=15g; F_clip=clip(15g,±1.5) (lineal si |g|<0.1; tanh es lineal al ~10 % si |g|<0.03).
Mapa por cuerda: L←clip(L+F(g_k),16,176), con g_k=−⟨Δ ln V⟩=−r′(L)·𝒜̄_k(L) en la aproximación de extremos congelados.

## 1. Puntos fijos
- [D] F es impar y F(g)=0 ⇔ g=0 en las tres. Como g_k∝r′_k **sin excepción muestra a muestra**, en r′=0 se tiene g≡0 para cada lote y cada ruido: los puntos fijos armónicos k_rL=mπ son **idénticos** en las tres variantes (y también la variedad neutra de la compuerta 35°: si todos los ejemplos están "ok", g=0 y ΔL=0 exactamente).
- [D] Distinto en los ceros **no armónicos** (donde Ā_k(L)=0, dependientes de la tarea): la deriva media es E[F(g)]. Para F_lin es 15E[g] (mismos ceros); para tanh/clip aparece un sesgo por asimetría (tercer cumulante κ₃ de g): tanh → 15ḡ−500(ḡ³+3ḡσ²+κ₃), desplazamiento ≈ 33κ₃. [H] su tamaño.
- Los topes [16,176] son puntos fijos adicionales del mapa recortado si la deriva apunta hacia fuera; no dependen de F salvo por si F llega a ellos.

## 2. Estabilidad local y multiplicadores
- [D] F′(0)=15 en las tres ⇒ autovalor continuo λ=−r″Ā y multiplicador m=1−15·r″Ā **idénticos**; igual el umbral de la nota (|𝒜*|<2.27 monótono, <4.54 estable a ω=3, pues 15|k|²=0.441).
- Validez: solo para |g|=|r″Ā ε| dentro de la zona lineal (|g|<0.03 tanh; <0.1 clip; sin límite lin). Los multiplicadores en media cuadrática (Itô, orden h²) también coinciden **si E[g²] es finito y g queda en la zona lineal**.
- [D] Diferencia estructural: 𝒜 está acotado (|𝒜|≤2/(1−|r|)², hasta ~1.4·10⁴ en m=1) pero con colas muy pesadas. F_lin transmite esa cola sin límite (paso 15|g|, hasta cientos de unidades → rebota en los topes); tanh/clip acotan el paso a ±1.5 (≈0.04λ). Con F_lin la varianza práctica del paso puede dominar la estabilidad en media cuadrática; con tanh/clip no.

## 3. Cuencas, oscilaciones, atrapamiento ([D] salvo marcado)
- Si 15·r″Ā∈(1,2): convergencia alternante, igual en las tres en régimen lineal.
- Si 15·r″Ā>2: F_lin es **inestable de verdad** (solo los topes lo frenan). tanh/clip saturan: aparece un ciclo de periodo 2. tanh (bifurcación supercrítica, débilmente no lineal): ε²≈(15s−2)/(500 s³), s=r″Ā; clip: ciclo de amplitud ≈0.75 (=η/2) si s>0.13. Son oscilaciones acotadas ("estabilidad práctica"), amplitud distinta entre tanh y clip.
- Cuencas: con paso máximo 1.5 (≪ λ/2=18.3) tanh/clip no pueden saltar sobre un punto fijo inestable vecino: sus fronteras de cuenca = las del flujo continuo, a resolución ≤1.5. F_lin sí puede saltar (pasos grandes con g grande) ⇒ cuencas **difusas/más anchas** y probabilidad de cambiar de armónico mayor; y de quedar pegado a un tope (estado absorbente si la deriva sigue apuntando fuera). [H] frecuencia real: depende de la distribución de |g| lejos de los puntos fijos (máx |r′|≲0.17 ⇒ |g|>0.1 requiere |𝒜̄|≳0.6).
- Compuerta: en las tres variantes se congela L en cuanto todos los ejemplos están dentro de 35°. Una variante más rápida (lin/clip) puede congelarse **antes y más lejos** del armónico: la distancia final no solo mide el atractor sino cuándo se apaga la compuerta. [H]
- Si |g|≲0.03 durante casi todo el entrenamiento, las tres variantes serían indistinguibles; esto se puede medir **sin entrenar** (registrar |g| en trayectorias existentes) [H, bajo coste].

## 4. V frente a ln V: dimensión y escala
- [D] ln V es invariante ante V→cV (unidades de energía, amplitud, normalización); ∂_L ln V tiene unidades 1/longitud sin escala arbitraria. ∂_L V tiene unidades de energía/longitud y escala ∝c.
- [D, extremos congelados] g_V=−⟨P′[S_m(1+rc_m)−S_s(1+rc_s)]+P r′[S_m c_m−S_s c_s]⟩. El primer término **no se anula en r′=0** (P′≠0 y S_m≠S_s): los ceros de g_V quedan desplazados de r′=0, dependen de la tarea y del estado. En ln V, P′/P y S se cancelan y g es ∝ r′. Ese es el mecanismo exacto de la diferencia de puntos fijos, no la escala.
- [D] P(L)∝|k|²/|sin kL|²·[…] tiene picos de resonancia estrechos (ancho ~κ/k_r~0.9 unidades en m=1) alrededor de k_rL≈mπ; V=P·S·[…] es así un peso fuertemente dependiente de L (órdenes de magnitud) además de la ganancia: la "ganancia efectiva" 10·V(L,estado) no es constante. Cuantitativamente la distancia 0.124λ no la derivo; es del orden del ancho de resonancia (cualitativo).
- Con tanh, la unidad arbitraria de V decide si el sistema opera lineal (paso ∝cV) o en saturación (signo de g, 1.5·sgn); en ln V la unidad no interviene.

## 5. ¿Basta igualar la escala inicial con un factor c>0?
**No.** [D]
1. c·g_V tiene los **mismos ceros** que g_V: ningún c mueve los puntos fijos de V a r′=0; el término P′ persiste.
2. c iguala una cantidad en un punto del espacio de estados; la ganancia varía con L (picos de P), con S (maestro encendido/apagado) y durante el entrenamiento: no hay un único c válido.
3. Una normalización adaptativa (dividir por V̄ en ejecución) ya no es un factor constante: es otra regla, no local y con estado oculto (requiere permiso según las Reglas de Oro), y en el límite equivale a pasar a ln V.
- Lo que sí excluiría una explicación puramente de escala: **barrido de c en varias décadas** (p. ej. 10⁻³–10³) con V. Predicción [D+H]: los puntos fijos de V no se acercan a los armónicos para ningún c (solo cambian la velocidad, la saturación y el ruido); falsa si algún c lleva a V a <0.01λ de los armónicos con 23/24 perfectas. Cuidado con c muy pequeño: 500 pasos pueden no bastar (fallo trivial por presupuesto).

## 6. Predicciones para F (si algún día se simula)
| # | Predicción | Falsa si |
|---|---|---|
| F1 | Los tres F dan los mismos atractores armónicos (posición ≤ resolución) | alguno converge fuera de los armónicos con ln V |
| F2 | F_lin: más pegados a los topes y más cambios de armónico que tanh/clip | idénticos |
| F3 | tanh y clip casi iguales entre sí; diferencias solo si 15 r″Ā>2 | difieren con 15 r″Ā<1 |
| F4 | V con c barrido nunca se cuantiza | algún c cuantiza |
| F5 | |g| típico <0.03 ⇒ tres variantes indistinguibles | |g|>0.1 y aun así idénticas (sería evidencia de robustez más fuerte) |

## Erratum (tras C5)
§4 afirmaba que los ceros de g_V quedan desplazados de r′=0 porque P′≠0 en L*. **Es falso**: P′(L*)=R′(L*)=0 exactamente (C5 §1), luego g_V=0 en los armónicos. Se mantiene: c·g_V tiene los mismos ceros y el mismo signo de estabilidad que g_V (c>0), y un factor constante no corrige diferencias de ΔS/curvatura; lo que cambia es el origen de la diferencia (curvatura P″ y peso de ΔS, C5 §2).
