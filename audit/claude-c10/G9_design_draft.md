# G9 — Diseño propuesto (borrador para evaluación conjunta)

**Estado.**
- **Borrador.** No está congelado ni ejecutado. No se ha escrito `g9_run.py` ni se ha entrenado nada.
- **Permiso explícito.** Antes de ejecutarlo hace falta vuestro permiso: varias ramas usan información global y combinan dos reglas en la misma cuerda (§6), y una rama introduce una regla nueva (T1).
- **Sustituye la propuesta anterior.** Este diseño sustituye la prueba de §5 de C10 (LM\*/LE\*), que se conserva como rama opcional.

**Pregunta.** ¿Explica causalmente la información del estado con maestro la ventaja de la regla logarítmica (F) sobre la lineal (L) durante el entrenamiento?

**Base.**
- `C10b_taught_state_math.md`: álgebra exacta y mapa de un paso.
- G8: la mayor parte de la ventaja está en el tamaño por cuerda (LF 107/120 frente a LL 41/120).
- `g9_design_numbers.py` y su salida: semillas y potencia.

## 0. Resumen del diseño

- **Idea.** Mantener fija la dirección de L y el movimiento total de cada paso, y cambiar solo cómo se reparte ese movimiento entre cuerdas. El reparto se toma del peso por ejemplo de F, que se descompone en sus dos factores: 1/(D_sD_t) = (1/D_s)·(1/D_t).
- **Factorial 2×2 (principal).**
  - LM\*: peso 1.
  - LS\*: solo el factor libre, 1/D_s.
  - LT\*: solo el factor con maestro, 1/D_t.
  - LF: los dos, es decir F.
- **Controles.**
  - LL, para el efecto del movimiento total.
  - LR\*, el factor con maestro invertido (D_t), para la especificidad.
  - T1, la regla local −r′⟨δ/D_t⟩ con su propia dirección y su propio paso.
  - FF, la regla F, como ancla de T1.
  - Opcionales: LT2\* (1/D_t², la ponderación de 0,96°), LI\* (solo empujones que bajan D) y LE\* (la identidad de C10 §5).
- **Escala.** 10 semillas nuevas × 24 redes = 240 redes emparejadas por rama; 500 pasos; evaluación estricta de 45° como en G8.
- **Contraste principal.** LT\*−LM\* y LF−LS\* (el factor con maestro, sin y con el factor libre), con McNemar exacto y Holm, y márgenes de no inferioridad fijados aquí.

## 1. Hipótesis y alternativas

**Por qué la pregunta se reduce al factor 1/D_t [D].** Dado el estado libre y el empujón δ, el estado con maestro no aporta ninguna variable nueva (D_t = D_s + rδ). Entra en F solo a través del factor 1/D_t, que dado el estado libre es proporcional a ρ = D_s/D_t. Dentro de cada cuenca, ρ > 1 exactamente cuando el empujón lleva la cuerda hacia su armónico (C10b §3–4).

**H_T (hipótesis principal).** En el canal del tamaño, que es donde G8 sitúa la mayor parte de la ventaja de F:
1. el factor con maestro 1/D_t basta para reproducir la ventaja de F sobre L;
2. quitarlo de F, dejando solo el factor libre, la elimina;
3. la ventaja depende de su asociación con los empujones que bajan la energía de la cuerda.

**Alternativas que el diseño debe poder separar:**

| Código | Alternativa | Qué predice |
|---|---|---|
| A1 | Movimiento total: F simplemente mueve más (×2,7 en los estados de LL) | LM\* ≈ LF |
| A2 | Normalización libre: lo que importa es 1/D_s | LS\* ≈ LF y LT\* ≈ LM\* |
| A3 | Heterogeneidad: cualquier peso desigual ayuda | LR\* ≈ LT\* > LM\* |
| A4 | Interacción: hacen falta los dos factores juntos | LF > LT\*, LS\*, LM\*, con LT\* ≈ LS\* ≈ LM\* |
| A5 | El efecto de un paso no se traslada al entrenamiento | ramas igualadas ≈ LM\*, u orden distinto del de un paso |

## 2. Condiciones

Todas las ramas usan los mismos estados libre y con maestro de cada red y paso, calculados como en G8.

| Rama | Dirección | Tamaño | Peso por ejemplo w | ¿Igualada al movimiento de F? | Papel |
|---|---|---|---|---|---|
| LL | L | el propio de L | 1 | no | ancla (= LL de G8) |
| LM\* | L | de g_w | 1 | sí | factorial: sin factores |
| LS\* | L | de g_w | 1/D_s | sí | factorial: solo factor libre |
| LT\* | L | de g_w | 1/D_t | sí | factorial: solo factor con maestro |
| LF | L | el de F | 1/(D_s D_t) | sí, por construcción | factorial: los dos (= LF de G8) |
| LR\* | L | de g_w | D_t | sí | especificidad: factor con maestro invertido |
| T1 | la suya | el suyo | 1/D_t | no | regla local con solo el factor con maestro |
| FF | la suya | el suyo | 1/(D_s D_t) | no | ancla de T1 (= F de G7, FF de G8) |
| LT2\* (opc.) | L | de g_w | 1/D_t² | sí | la ponderación de 0,96° de C10 |
| LI\* (opc.) | L | de g_w | 1[D_t < D_s] | sí | ¿basta el signo de D_t − D_s? |
| LE\* (opc.) | L | \|g_L\|/(1−r²) | — | sí | la identidad (C10 §5) |

**Expectativas de un paso** (post hoc, C10b §6, estados de LL de G8). No son pruebas, solo lo que la intuición de un paso hace esperar:

| | LM\* | LS\* | LT\* | LF | LR\* | LT2\* | LI\* | LE\* |
|---|---|---|---|---|---|---|---|---|
| caída de fase en un paso (°) | 0,48 | 0,34 | 1,28 | 0,92 | −0,38 | 0,96 | 1,32 | 0,57 |

Para T1 con su paso natural: +1,42°, con un paso medio de 0,152 (F: 0,219).

## 3. Reglas de actualización exactas

**Notación.** Por cuerda j y ejemplo e: δ = c_t − c_s; D_s = 1 + r c_s; D_t = 1 + r c_t; r′ = dr/dℓ. ⟨·⟩ es la media sobre los 4 ejemplos. Para inactivos δ = 0 exactamente, como en G8.

**Señales comunes** (idénticas a G8):
- g_L = −r′⟨δ⟩ y g_F = −r′⟨δ/(D_s D_t)⟩;
- d_L = 1,5·tanh(10 g_L) y d_F = 1,5·tanh(10 g_F).

**Señal de cada peso:** g_w = −r′⟨w·δ⟩.

**Tamaño igualado.** En cada red n se busca la ganancia común K_n ≥ 0 tal que Σ_j 1,5·tanh(K_n·10·\|g_w,j\|) = Σ_j \|d_F,j\|. Se resuelve por bisección: 200 iteraciones en [0, 10⁶].
- Si Σ_j \|d_F,j\| = 0, el paso es 0.
- Si el objetivo no es alcanzable (pocas cuerdas con g_w ≠ 0), se usa K = 10⁶ y se registra el déficit.

**Paso de cada rama:**
- LL: Δℓ = d_L.
- LF: Δℓ = signo(d_L)·\|d_F\|.
- Ramas igualadas: Δℓ = signo(d_L)·1,5·tanh(K_n·10·\|g_w\|).
- T1: Δℓ = 1,5·tanh(10·(−r′⟨δ/D_t⟩)).
- FF: Δℓ = d_F.
- Después, para todas: ℓ ← recorte a [14, 178], como en G7 y G8.
- Si signo(d_L) = 0, el paso de las ramas con dirección de L es 0, como en G8.

**Código.** Sustituye las líneas 58–62 de `g8_run.py`; el resto queda idéntico:

```python
c = compute_g6_components(net, al, ta, L)
gL, gF = c['G6-L'], c['G6-F']
dL, dF = 1.5*np.tanh(10*gL), 1.5*np.tanh(10*gF)
dr2, dlt, Ds, Dt = c['dr'][:, 0, :], c['delta'], c['D'], c['D_ta']
W = {'LS*': 1/Ds, 'LT*': 1/Dt, 'LR*': Dt, 'LT2*': 1/Dt**2, 'LI*': (Dt < Ds).astype(float)}
if rule == 'LL':   step = dL
elif rule == 'FF': step = dF
elif rule == 'LF': step = np.sign(dL)*np.abs(dF)
elif rule == 'T1': step = 1.5*np.tanh(10*(-dr2*(dlt/Dt).mean(1)))
else:
    if rule == 'LM*':   A = 10*np.abs(gL)
    elif rule == 'LE*': A = 10*np.abs(gL)/(1 - c['r'][:, 0, :]**2)
    else:               A = 10*np.abs(-dr2*(dlt*W[rule]).mean(1))
    goal = np.abs(dF).sum(1); lo, hi = np.zeros(len(A)), np.full(len(A), 1e6)
    for _ in range(200):
        K = .5*(lo + hi); low = (1.5*np.tanh(K[:, None]*A)).sum(1) < goal
        lo[low] = K[low]; hi[~low] = K[~low]
    K = .5*(lo + hi); step = np.sign(dL)*1.5*np.tanh(K[:, None]*A)
```

**Qué se registra en cada paso:**
- Σ\|Δℓ\|, Σ\|d_F\|, K_n y el error de igualación;
- los déficits;
- la proporción saturada (\|Δℓ\| ≥ 1,425), los recortes y el acuerdo de signo con d_F;
- la proporción de pasos hacia el armónico. Se calcula con la tabla de raíces solo como diagnóstico y nunca entra en la actualización.

**Instantáneas.** En it 0, 49, 99, 199 y 499, las mismas de G8 más g_w y K.

**Comprobaciones antes de lanzar.**
1. Con el código de G9, LL y LF en la semilla 73129 de G8 deben reproducir el archivo de G8 bit a bit: longitudes finales y aciertos. Si no, se informa y no se lanza.
2. Las aserciones de G8: ramas inactivas idénticas, identidad nativa de F < 10⁻¹⁰, pasos finitos y ≤ 1,5.
3. En LM\*, LT\* y LS\*, el error de igualación debe ser < 10⁻⁹·Σ\|d_F\| salvo déficit registrado.

## 4. Protocolo

- **Igual que G8:**
  - el modelo continuo, el integrador, H = 16, 65 enlaces, ω = 3, grosor 0,020 y motor 0,5;
  - ℓ0 uniforme en [36, 74], η = 1,5 con tanh(10 g) y desafinado 0,05;
  - el maestro con β = 2 y compuerta de 35°, y las ramas libre y con maestro de igual duración (140, 55, 55);
  - 500 actualizaciones, sin ajuste ni parada por resultado.
- **Semillas.** Las diez primeras primas mayores que 91000, fijadas por regla antes de cualquier ejecución: 91009, 91019, 91033, 91079, 91081, 91097, 91099, 91121, 91127, 91129. No se reutilizan las de G7 ni las de G8, sobre las que se generó la hipótesis.
- **Tamaño de muestra.** 24 redes por semilla, es decir 240 redes por rama.
  - Están emparejadas entre ramas: misma semilla, mismo índice de red, mismo flujo aleatorio. El generador no depende de la regla, y se verifica con el resumen de G8.
  - Diez semillas en lugar de cinco, porque los contrastes principales pueden ser menores que el LF−LL de G8. Con 5 semillas, el p mínimo por bloques es 0,0625; con 10, 0,002.
- **Congelado.** Tras vuestra revisión:
  - este borrador pasa a `G9_PROTOCOL.md`;
  - se escribe `g9_run.py` (la modificación de §3 sobre `g8_run.py` y sus copias de `isonet`);
  - se calculan los SHA-256 de protocolo y código antes de entrenar.
- **Coste estimado.**
  - En G8, cada ejecución de 24 redes tardó 50–190 s con 5 procesos.
  - Con 8 ramas × 10 semillas = 80 ejecuciones, unos 30 min (15–50 min); con las 3 opcionales, unos 40 min.
  - Más las dos ejecuciones de comprobación.

## 5. Evaluación y estadística

**Variable principal.** Red perfecta en XOR: 64/64 con el criterio estricto de 45°, 16 arranques × 4 casos de la semilla 99, integración de 240. Es la evaluación de G8 sin cambios.

**Familia principal**, con McNemar exacto bilateral y Holm sobre los 4 contrastes:

| | Contraste | Qué mide | H_T predice |
|---|---|---|---|
| P1 | LT\* − LM\* | añadir el factor con maestro, sin factor libre | > 0 |
| P2 | LF − LS\* | añadir el factor con maestro al factor libre | > 0 |
| P3 | LS\* − LM\* | añadir el factor libre, sin factor con maestro | ≤ 0 |
| P4 | LF − LT\* | añadir el factor libre al factor con maestro | ≤ 0 |

Se informan además:
- los efectos principales y la interacción del factorial, solo como descripción;
- la diferencia de riesgos emparejada con su IC 95 % de Newcombe (método 10);
- las discordancias y el resultado por semilla.

**Familia secundaria**, con Holm aparte:

| | Contraste | Qué mide |
|---|---|---|
| S1 | LR\* − LM\* | especificidad: el factor invertido no debe ayudar |
| S2 | LM\* − LL | efecto del movimiento total |
| S3 | T1 − LL | ¿mejora la regla local con solo el factor con maestro sobre L? |
| S4 | FF − T1 | ¿le falta algo a T1 frente a F? |

Las ramas opcionales solo se describen: LT2\*−LT\*, LI\*−LT\* y LE\*−LM\*.

**No inferioridad**, con el margen fijado aquí: −10 puntos, cota inferior del IC 95 % de Newcombe por encima de −10. Solo con estos criterios se podrá decir "comparable":
- LT\* frente a LF (¿basta el factor con maestro?);
- T1 frente a FF (¿basta como regla local?);
- LM\* frente a LF (alternativa A1).

**Variables secundarias:**
- el criterio de 90° y la precisión media;
- la mediana de \|ε\| en las cuerdas de entrada m = 2 en it 499 y su evolución;
- la proporción de pasos hacia el armónico;
- la fracción de ejemplos con maestro activo;
- los cambios de cuenca, la saturación, los recortes y los déficits de igualación.

**Potencia** (`g9_design_numbers_output.txt`). Con McNemar exacto, la diferencia detectable depende de las discordancias:
- Con 120 redes, 20 discordancias permiten detectar 10 puntos al nivel 0,0125 de Holm.
- Con 240 redes y la misma tasa de discordancia (40 pares), se detectan 7,5 puntos.
- Para dos ramas fuertes iguales con 240 redes, el IC de la diferencia es de unos ±4–5 puntos. El margen de −10 es por tanto alcanzable.

**Dependencias.** Las 24 redes de una semilla comparten el criterio de asentamiento por lotes, y cada semilla es un bloque. Las cuerdas y los ensayos no son réplicas independientes. La inferencia es por red, y el análisis por bloques es solo descriptivo.

## 6. Qué información necesita cada rama y qué significa para la lectura local

| Rama | Estados libre y con maestro de su cuerda | r, r′ de las tablas del modelo | Compuerta global del maestro | Otra regla en la misma cuerda | Suma sobre toda la red | Estatus |
|---|---|---|---|---|---|---|
| LL | sí | r′ | sí | — | — | regla L (G7) |
| FF | sí | r, r′ | sí | — | — | regla F (G7) |
| T1 | sí | r, r′ | sí | — | — | regla local nueva, igual de local que F |
| LF | sí | r, r′ | sí | signo de L | — | híbrido artificial por cuerda (G8) |
| LM\*, LS\*, LT\*, LR\*, LT2\*, LI\*, LE\* | sí | r, r′ | sí | signo de L, y F para el presupuesto | sí: Σ_j\|d_F,j\| y K común | control analítico no local |

**Consecuencias para la interpretación:**
1. **Lo común a todas las ramas** limita a todas por igual, pero no discrimina entre ellas: r′ (cómo cambia el acoplamiento con la longitud, con los extremos congelados), el protocolo de dos fases y la compuerta global de 35°.
2. **Las ramas igualadas no son reglas.** Si LT\* reproduce a LF, eso muestra en qué parte de la fórmula de F está la información útil: un enunciado sobre la estructura de la regla obtenido con un control no local. No muestra que un sistema físico pueda hacer LT\*.
3. **La respuesta local la da T1**, la única rama nueva que es una regla autónoma con la misma localidad que F.
   - Si T1 es no inferior a FF y mejor que LL, una regla local con solo el factor con maestro basta en este protocolo.
   - Si T1 falla mientras LT\* funciona, el beneficio del factor con maestro necesita la dirección de L o la igualación.
4. **LI\* usa un umbral explícito** (D_t < D_s). No está ajustado, porque es el signo de ρ − 1, pero es una selección no suave. Es solo un diagnóstico, nunca una regla propuesta.
5. **LE\* usa 1/(1−r²)**, conocimiento del modelo.
6. **Ninguna rama usa λ0, ℓ_m ni la tabla de armónicos en la actualización.**

## 7. Resultados que confirmarían o refutarían H_T

Todo se decide con los contrastes de §5, sin reinterpretar después.

| Resultado | Condiciones | Lectura |
|---|---|---|
| **H_T apoyada** | P1 > 0 y P2 > 0 significativos (Holm); P3 y P4 no significativamente positivos; LT\* no inferior a LF; LR\* sin mejora sobre LM\* (cota superior de S1 < +10); y coherencia mecánica (\|ε\| de entrada m = 2 en it 499 menor en LT\* que en LM\*; más pasos hacia el armónico) | La información útil de los tamaños de F está en el factor con maestro y en su asociación con los empujones que afinan |
| **H_T parcial** | P1 o P2 significativos, pero LT\* inferior a LF (falla la no inferioridad) | El factor con maestro contribuye, pero no explica toda la ventaja |
| **H_T refutada** | Cotas superiores de P1 y de P2 < +10 puntos, o P1 o P2 significativamente negativos | En entrenamiento, el factor con maestro no aporta lo que sugería el paso único |
| **A1, movimiento total** | LM\* no inferior a LF | El efecto de tamaño de G8 era sobre todo de movimiento total |
| **A2, factor libre** | P3 y P4 positivos y significativos, P1 y P2 no | El factor libre es el que informa |
| **A3, heterogeneidad** | LR\* ≥ LT\* > LM\* | No importa la asociación, sino la desigualdad de pesos |
| **A4, interacción** | LF mejor que LT\*, LS\* y LM\*, con estos tres parecidos | Hacen falta los dos factores juntos |
| **Local** | T1 no inferior a FF y S3 > 0 | El factor con maestro basta también como regla local en este protocolo |

Cualquier otro patrón se informa tal cual, con las cifras.

## 8. Qué añade G9 a G8 y a los controles de C10

**Sobre G8.**
- **El tamaño de F en G8 mezclaba tres cosas.** G8 cambió el tamaño de F en bloque. Frente al de L, ese tamaño difiere en el movimiento total (×2,7 en los estados de LL: 0,219 frente a 0,082) y en sus dos factores de peso, así que G8 no podía decir cuál de los tres lleva la ventaja.
- **G9 los separa:**
  - el movimiento total, con LM\*−LL;
  - cada factor, con el 2×2;
  - la asociación, con LR\*.
- **G9 prueba reglas con solo el factor con maestro.** Lo hace igualada (LT\*) y local (T1). G8 no probó ninguna.

**Sobre C10.**
- **Paso único frente a entrenamiento.** Los controles de C10 son de un solo paso, post hoc y desde trayectorias de L, sin realimentación. Su métrica mide afinado, no tarea: la parte R afina el 100 % y saca 0/120.
- **G9 mide la tarea.** La variable es la red perfecta tras 500 pasos de entrenamiento completo, en el que estados, compuertas y trayectorias evolucionan bajo cada rama.
- **G9 está preregistrado,** con márgenes fijados.
- **Las semillas son nuevas.** La hipótesis se generó mirando las semillas de G7 y G8, y G9 la pone a prueba en otras.

**Lo que G9 no puede responder:**
- su generalidad: otras tareas, tamaños, compuertas, ganancias o el modelo no lineal con extremos móviles;
- si una cuerda física puede calcular ρ;
- por qué el maestro desafina precisamente las cuerdas de entrada m = 2;
- si el signo de ρ − 1 basta frente a su magnitud, salvo que se incluya LI\*.

## 9. Decisiones que os dejo antes de congelar

1. **Diez semillas** (recomendado) o cinco, como en G8.
2. **Ramas opcionales.** Propongo incluir LT2\* y LI\*; LE\* solo si queréis cerrar la propuesta de C10 §5.
3. **Margen de no inferioridad:** −10 puntos.
4. **Papel de T1:** si debe pasar de la familia secundaria a la principal. Lo dejo secundario porque la pregunta se formuló sobre la ventaja de F, cuyo grueso G8 localiza en el tamaño.
5. **Permiso explícito** para usar controles no locales (igualación global, signo de L prestado), añadir la regla T1 y, si se incluye, el umbral de LI\*. Todo quedará declarado como intervención analítica en el protocolo y en el README del experimento.
