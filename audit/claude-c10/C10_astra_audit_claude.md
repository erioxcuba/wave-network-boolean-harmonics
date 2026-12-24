# C10 — Auditoría adversarial independiente de G5–G8 (explicación de Astra)

**Alcance.** Rama `audit/astra-g5-g8`, commit `d1339aa`, carpeta `audit/astra-g5-g8`, leída sin modificar desde un clon aparte. Las ejecuciones originales se leyeron desde copias limpias: G7 `4c43f6d` y G8 `a51e9ad`. No hay entrenamientos nuevos. Todo se refiere al modelo continuo lineal, con derivadas tomadas con los extremos congelados, solo XOR, 500 pasos, compuerta del maestro a 35° y criterio estricto de 45°.

**Archivos nuevos.** Todos son independientes y ninguno modifica nada existente (§8).

**Adenda del 24 dic 2026, posterior a la entrega.**
- **Dónde está.** Este informe está publicado en la carpeta `audit/claude-c10/` de la rama `audit/claude-c10`.
- **Documentos nuevos.**
  - `C10b_taught_state_math.md`: fundamento matemático de la ponderación por el estado con maestro.
  - `G9_design_draft.md`: diseño de G9, no ejecutado. Sustituye la propuesta de §5.
- **Lo que no cambia.** Las cifras y el veredicto de este informe son los mismos. Solo se añadieron las figuras de `figures/` y se actualizó §8.

**Marcas:** [D] demostrado matemáticamente · [N] comprobado numéricamente sobre los datos guardados · [PH] análisis post hoc · [H] hipótesis.

## 0. Veredicto: REFORMULAR

1. **Las matemáticas de Astra son correctas.** Rederivé todo de forma independiente y lo verifiqué con 50 dígitos (§1). La identidad 1/(1−r_m²) = coth²u = [φ′(ℓ_m)/k]² es exacta. La representación en fracciones de modo y el mapa de primer orden son las piezas que más ayudan a entender el fenómeno.
2. **Los números se reproducen.** Usé un integrador propio con impedancias exactas y sin código de Astra. Obtengo los mismos recuentos en las 9 ramas, la recuperación 41→99 (LL) y 45→99 (L), las cinco intervenciones parciales y el Control A (0,482° frente a 0,921°) (§2).
3. **Lo que hay que reformular es el papel causal de la identidad.** La identidad iguala dos medidas de lo afilada que es la resonancia de una cuerda. Solo vale en el armónico, donde las dos reglas se anulan, y no depende del estado de la red. No dice cómo reparte F las correcciones entre cuerdas:
   - aplicada como ganancia por cuerda, 1/(1−r²) o (φ′/k)², o como el peso medio que F da a cada cuerda, no reproduce el efecto de los tamaños de F (0,51–0,57° frente a 0,92°; una ganancia común da 0,48°);
   - barajar los tamaños de F entre cuerdas a la misma distancia de su armónico elimina casi toda la ventaja (0,50°; 0,66° si además se respetan m y el lado).
4. **Lo que sí reproduce el efecto** [N, PH] es el peso de cada ejemplo según el estado de los extremos **en la fase con maestro**:
   - ponderar por el estado con maestro reproduce LF (0,96°);
   - ponderar por el estado libre no lo reproduce (0,15°), aunque sea la misma fórmula.

   Dado el estado libre, ese peso favorece los empujones que llevan los extremos hacia el modo poco tenso del armónico actual, es decir, los que afinan la cuerda.
5. **Dónde falla L.** Las ≈13 cuerdas de entrada por red que caen en el armónico 2 se afinan despacio y no terminan: su mediana baja de 0,125 a 0,035 λ0 en 500 pasos, con un error mediano de fase de transmisión de 26,6° en las cuerdas m = 2. La red se compensa a su alrededor. Llevar todas las cuerdas a mitad de camino empeora (41→31), y proyectar solo la fase del acoplamiento hunde la red (41→5).
6. **Prueba adicional.** No es indispensable para la versión reformulada. Solo si queréis afirmar en el manuscrito un mecanismo causal en entrenamiento, propongo una única prueba (§5), que necesita vuestro permiso explícito.

**Para el manuscrito (propuesta).**
- *Se puede afirmar:*
  - la ventaja de F en precisión bajo el criterio congelado;
  - que la mayor parte viene del tamaño por enlace (G8);
  - la identidad como propiedad exacta de la cuerda amortiguada en sus armónicos;
  - que la identidad toma su valor máximo en m = 2, que es donde el desafinado residual de L cuesta más fase.
- *No afirmar:*
  - que la identidad explica o causa la ventaja de F;
  - que F reparte las correcciones en proporción a la sensibilidad de fase;
  - equivalencias (F≈S, LF≈FF);
  - que la proyección muestra que a L "solo le falta precisión", porque el estado final de L está compensado (§2.3).

## 1. Auditoría matemática

### 1.1 Comprobaciones independientes [D, N]
Script `c10_math_check.py`: mpmath con 50 dígitos, sin importar nada del proyecto.

| Afirmación | Resultado |
|---|---|
| V = S[P + R c] = S·P·D, con P = KI/H, R = −KJ/H | exacta: cuadratura directa de la energía de la onda, error relativo ≤ 2,9·10⁻⁵⁰ |
| Cancelación de P′/P en F | exacta: ln V = ln S + ln P + ln D; con extremos fijos S no depende de ℓ y ln P es igual en las dos fases |
| P′ = R′ = r′ = 0 en ℓ_m = mπ/k | exacta (residuo ~10⁻⁵⁰, m = 1…6) |
| r_m = −ν sech u, r″_m = ν\|q\|² sech u; fase de B = −ihCq/(ω sin qℓ), φ′(ℓ_m) = −k coth u | exactas |
| 1/(1−r_m²) = coth²u = [φ′(ℓ_m)/k]² | exacta: 42,43 / 11,11 / 5,32 / 3,30 / 2,37 / 1,88 para m = 1…6 |
| Forma equivalente (mía): P_m = (K/2κ) coth u, \|R_m\| = (K/2κ) csch u, P_m² − R_m² = (K/2κ)² | exacta para todo m |
| Δf = −ν(1−r²)Δc/(2D_sD_t), g_L = 2νr′⟨Δz⟩, g_F = 2νr′⟨Δf⟩/(1−r²) | exactas para todo ℓ, no solo cerca del armónico, si se toma ν := −signo r; error 3·10⁻¹⁵ en 200 000 casos aleatorios |
| Pendiente del mapa de primer orden | coincide con diferencias finitas |

### 1.2 Qué demuestra la identidad y qué no

**Qué dice.** En el armónico, el peso medio que F da a un ejemplo es igual al cuadrado de la sensibilidad de fase del acoplamiento dividida por k. Ese peso medio es la media geométrica de los pesos extremos, que coincide con el promedio sobre c uniforme. Las dos cantidades valen coth²u, donde u = κℓ_m es la amortiguación acumulada a lo largo de la cuerda, porque las dos miden lo afilada que es la resonancia. Se ve mejor en la forma equivalente: la energía propia P_m crece como coth u, igual que la pendiente de fase.

**Qué no dice.**
1. **Solo vale en ℓ_m**, que es justo donde g_L = g_F = 0. Fuera del armónico, los dos lados se separan rápido. En el armónico 2, el cociente 1/(1−r²) ÷ (φ′/k)², por debajo y por encima del armónico, es:

   | desviación (λ0) | ±0,01 | ±0,05 | ±0,10 | ±0,24 |
   |---|---|---|---|---|
   | cociente | 1,00 / 1,08 | 1,7 / 2,2 | 3,9 / 5,0 | 18,6 / 7,8 |

   Las cuerdas que L deja mal afinadas están entre 0,024 y 0,035 λ0, en plena zona de transición.
2. **No depende del estado de los extremos.** El peso real de cada ejemplo, 1/[(1+rc_s)(1+rc_t)], va desde coth²(u/2) veces menos hasta coth²(u/2) veces más que el valor de la identidad. En m = 2 eso va de 0,26 a 471, un factor 1800; el factor es 28 127 en m = 1, 370 en m = 3 y 124 en m = 4.
3. **Por tanto no dice cómo se reparten las correcciones entre cuerdas.** Lo que mueve una cuerda es la suma ⟨Δc/(D_sD_t)⟩ sobre sus ejemplos, y esa suma depende de qué ejemplos empujan hacia dónde. Medido sobre los datos:
   - la envolvente 1/(1−r²) explica solo el 27 % (R²) del logaritmo del cociente \|d_F\|/\|d_L\| por enlace, y la sensibilidad de fase el 25 %;
   - en cuerdas m = 2 a menos de 0,02 λ0, la envolvente es casi constante (9,5–11,1), pero el cociente va de 2,5 a 132 (percentiles 10 y 90).
4. **Hipótesis adicionales** que necesita la lectura "F reparte según la sensibilidad de fase":
   - (a) cuerdas en el armónico, que es donde la identidad vale;
   - (b) pesos por ejemplo cercanos a su media, lo que es falso (factor 1800);
   - (c) que lo operativo sea la media por cuerda, lo que es falso en un paso (§3.1).
5. **Novedad.** La relación "energía almacenada ∝ derivada de la fase" recuerda relaciones conocidas en resonadores (teorema de reactancia de Foster, retardo de Wigner–Smith). No la presentaría como nueva sin una búsqueda bibliográfica, que no hice.

**Lectura que sí sostengo [D].** La identidad dice que las cuerdas donde los pesos de F discriminan más entre ejemplos son las mismas donde un error de longitud cuesta más fase. Las dos cosas crecen cuando baja u, es decir, en m bajo. Es una **coincidencia de lugar, no una cadena causal**.

### 1.3 Fracciones de modo y mapa de primer orden
- **El factor coth²u es un cambio de variable.** Sea z = (1−νc)/2 la fracción de intensidad en el modo tenso y f su fracción de energía.
  - En la variable de Astra, el mapa de F lleva coth²u delante de ⟨Δf⟩, pero ese factor se cancela con el (1−r²) que contiene Δf.
  - En la misma variable z, la pendiente de F es 30\|q\|² sech u ⟨Δz/(D_sD_t)⟩ y la de L es 30\|q\|² sech u ⟨Δz⟩. coth²u no es una ganancia extra.
  - El cociente real entre las dos pendientes depende de los estados: en m = 2 sale 12,7, 0,34 y 1,37 para tres pares de estados de prueba, frente a coth²u = 11,1.
- **tanh y estabilidad.** La derivada de 1,5·tanh(10g) en g = 0 es 15.
  - En m = 2, el corchete de L es 1 + 0,84⟨Δz⟩. Como \|⟨Δz⟩\| ≤ 1, nunca baja de 0,16. L no puede pasarse de largo: contrae (si ⟨Δz⟩ < 0) o se aleja.
  - El corchete de F es 1 + 9,37⟨Δf⟩. F contrae sin oscilar si −0,107 < ⟨Δf⟩ < 0, contrae oscilando hasta −0,213 y diverge por debajo.
  - Medido en los estados propios de G7, los pasos que cruzan el armónico y aumentan la desviación son el 0,4 % en F, el 0,01 % en L y el 4,4 % en R.
- **Compuerta de 35° y conjunto neutro.**
  - Un ejemplo con error menor de 35° no enseña (Δc = 0). El mapa lineal solo vale entre cambios de compuerta, porque cada cambio lo rompe en trozos.
  - Si los cuatro ejemplos están inactivos, el corchete vale 1: la desviación **se congela, no se corrige**. El conjunto neutro es un continuo de puntos fijos, así que una red puede pararse con cuerdas desafinadas.
  - Redes totalmente neutras en it 499: LL 3/120, LF 36, FL 16, FF 35, L 4, F 47, S 41. Ejemplos activos: LL 55 %, FF 23 %.
  - El recorte a [14, 178] no se alcanza.

### 1.4 Funciones exactas frente a tablas
- El modelo usa tablas interpoladas de 6000 puntos, y las identidades se refieren a la función analítica.
- Las cuerdas de F, FF, LF, S y R terminan a la misma distancia de mπ/k en todas esas ramas: 8,84·10⁻⁷ λ0 en m = 2, 6,28·10⁻⁷ en m = 3 y 3,13·10⁻⁷ en m = 4. Es el punto fijo de las tablas, no un desafinado residual. "En el armónico" significa "en el armónico de la tabla". Como comparación, mi reconstrucción de una tabla de 6000 puntos desplaza el cero de r′ en 1,6·10⁻⁶ λ0.
- Reevaluar las 1080 redes con impedancias exactas cambia 1 de 69 120 decisiones (diferencia máxima de ángulo 1,06°) y no cambia ningún recuento por red.
- En G7, d_F con funciones exactas difiere como mucho 5,7·10⁻⁴ del calculado con tablas.

## 2. Auditoría experimental

### 2.1 Reproducción [N]
- **Huellas SHA-256.** `sha256sum -c` falla en una copia de Windows con `autocrlf=true`, porque git convierte los finales de línea, también en SHA256SUMS. Sobre los blobs del commit coinciden las 36 huellas. OPUS_MAX_C10.md y SHA256SUMS quedan fuera del manifiesto, como indican las instrucciones.
- **Scripts de Astra.**
  - `verify.py` da una salida idéntica a `verify.log`, salvo las 5 líneas de `--integrate`. Esa opción necesita `forward.so`, que no compilé; mi integrador la sustituye.
  - `geometry_check.py` da una salida idéntica.
- **`compact.npz` frente a las ejecuciones originales.**
  - Longitudes finales e iniciales y ángulos archivados: idénticos en las 1080 redes.
  - Correlaciones guardadas: idénticas.
  - Pasos d_L y d_F: diferencias ≤ 1,4·10⁻¹² en G8. En G7 solo se guardó el paso de la propia regla, y el otro lo recalculé (§1.4).
- **Integrador propio** (NumPy, Euler explícito como el original, impedancias exactas, sin código de Astra). Los recuentos estrictos de las 9 ramas son idénticos y cambia 1 decisión de 69 120.

### 2.2 45° frente a 90° (los 90° y el barrido de umbrales son post hoc)

| Rama | Estricto 45° | Signo 90° | Peor ángulo mediano |
|---|---|---|---|
| LL | 41 | 120 | 50,1° |
| LF | 107 | 120 | 28,3° |
| FL | 67 | 120 | 43,0° |
| FF | 109 | 120 | 23,3° |
| L | 45 | 119 | 49,5° |
| F | 119 | 120 | 21,3° |
| S | 116 | 120 | 20,0° |
| P | 0 | 6 | 116,5° |
| R | 0 | 0 | 178,1° |

- En G7 y G8, casi todas las redes de L y de F aciertan el signo. La diferencia entre L y F está en la precisión.
- FF ≥ LL en todos los umbrales de 15° a 90° (a 60°, por ejemplo, 115 frente a 103).
- El 86 % de la mejora del margen medio viene de reducir \|y\| (86,1 % de LL a FF y 85,5 % de L a F).
- Esto no vale para V en G5, que también falla el signo (§2.5).
- El criterio primario sigue siendo el de 45°.

### 2.3 Proyección a los armónicos [N; la descomposición nueva es PH]

| | LL | L | LF | FF | F |
|---|---|---|---|---|---|
| final | 41 | 45 | 107 | 109 | 119 |
| proyectada (ganadas/perdidas) | 99 (+66/−8) | 99 (+60/−6) | 118 (+12/−1) | 111 (+4/−2) | 120 (+1/−0) |
| arranques nuevos: final → proyectada | 44 → 99 | 45 → 95 | 107 → 118 | 109 → 112 | 119 → 120 |
| longitudes iniciales proyectadas | 0 | 0 | 0 | 0 | 0 |

- **Pérdidas.** Proyectar hace perder 8 redes a LL y 6 a L. Con los arranques nuevos, L proyectada pasa de 120 a 116 redes con signo correcto (39 ensayos con el signo equivocado), y LL de 119 a 118 (21 ensayos). Estas cifras de signo son de `fresh.log` de Astra; mis recuentos estrictos coinciden con los suyos.
- **Longitudes iniciales.** Proyectadas, dan 0/120 en todas las ramas: el conjunto de armónicos hay que aprenderlo, y afinar no basta.
- **Intervenciones parciales de Astra**, reproducidas exactamente:

  | Intervención | LL | L |
  |---|---|---|
  | solo las 48 cuerdas de entrada | 85 | 90 |
  | solo las 17 de salida | 18 | 20 |
  | todas a mitad de camino | 31 | 34 |
  | project_im (parte imaginaria de s y B al armónico) | 40 | 50 |
  | project_re (parte real al armónico) | 15 | 12 |

  No son monótonas: ir a mitad de camino o tocar solo la salida **empeora** respecto del estado final (41).

**Descomposición nueva: qué parte de la impedancia lleva la recuperación.** Cada cuerda entra en la red con un término propio s (en la diagonal) y un acoplamiento B.

| Se proyecta solo… | LL | L | FF |
|---|---|---|---|
| todo (referencia) | 99 | 99 | 111 |
| la fase de s y de B | **85** | **92** | 111 |
| el módulo de s y de B | 12 | 11 | 105 |
| s (término propio) | 41 (+19/−19) | 36 | 110 |
| B (acoplamiento) | **2** | 7 | 109 |
| la fase de B | 5 | 6 | 115 |
| la fase de s | 24 | 22 | 109 |
| Im s | 22 | 22 | 109 |

| Se proyectan solo las cuerdas… | LL | L |
|---|---|---|
| del armónico 2 | 71 | 76 |
| de entrada del armónico 2 (≈13 por red) | **76** | **79** |
| de armónico ≥ 3 | 23 | 30 |
| de entrada de armónico ≥ 3 | 31 | 46 |
| oculta→salida | 26 | 25 |
| referencia→salida | 36 | 35 |
| todas menos referencia→salida | 90 | 100 |

**Lectura.**
- La recuperación la llevan **las fases**, del término propio y del acoplamiento **a la vez**, sobre todo en las cuerdas de entrada del armónico 2.
- Proyectar cualquier parte por separado empeora. Las redes de L están en un **estado compensado**: sus cuerdas desafinadas se equilibran con el resto de la red.
- La proyección no es un retoque de la solución de L. Es pasar a una solución afinada que conserva la elección de cuencas que hizo L. Esto confirma la advertencia de Astra de que la proyección cambia magnitudes, fases y autoimpedancias a la vez.

![Figura 1. Redes perfectas tras proyectar al armónico, total o parcialmente, las redes finales de L (LL de G8 y L de G7).](figures/fig1_proyeccion.png)

### 2.4 Control A y controles nuevos [N, PH]

**Qué mide la métrica.**
- Es la reducción, en un paso, de \|arg B(ℓ)/B(ℓ_m)\|, el error de fase de transmisión respecto del armónico de la cuenca actual. Se promedia sobre los 65 enlaces y 480 estados (4 instantes × 120 redes).
- Mide **cuánto se afina hacia los armónicos actuales, no cuánto avanza la tarea**. En los mismos estados, R da 2,41° y S 2,60° (FF 1,86°), y R saca 0/120 en entrenamiento. Estas tres cifras son del `phase.log` de Astra, con los tamaños propios de cada regla.
- Los enlaces y los instantes no son réplicas independientes. Con 5 semillas, el p bilateral mínimo por bloques es 0,0625.
- Es un solo paso desde estados de L, sin realimentación ni cambios de compuerta.

Todas las variantes de la tabla usan la dirección de L y el mismo movimiento total que F en cada red e instante.

| Tamaño usado | Caída de fase G8 (°) | G7 (°) | Redes > LM (G8) |
|---|---|---|---|
| LL: el de L, sin igualar | 0,123 | 0,134 | — |
| LM: ganancia común | 0,482 | 0,511 | — |
| LE: L × 1/(1−r²) (la identidad) | 0,572 | 0,595 | 91/120 (pero 37/120 en longitud) |
| LP: L × (φ′/k)² | 0,505 | 0,515 | 63/120 (p = 0,24) |
| LW: L × peso medio de F en la cuerda | 0,567 | 0,556 | 77/120 |
| LFperm: tamaños de F barajados a igual distancia | 0,497 | 0,486 | — |
| LFperm2: además con igual m y lado | 0,662 | 0,640 | — |
| LPs: suma pesada por 1/D_s² (estado libre; es la parte P) | **0,146** | 0,183 | 18/120 |
| LCfs: L solo en ejemplos con estado libre poco tenso | 0,363 | 0,428 | 35/120 |
| LF: el de F | 0,921 | 0,907 | 114/120 (5/5 semillas) |
| LTs: suma pesada por 1/D_t² (estado con maestro) | **0,959** | 0,932 | 109/120 |
| FF (referencia, con la dirección de F) | 1,860 | 1,944 | — |

- **En longitud** el resultado es el mismo: LF > LM en 99/120 redes y LF > LW en 119/120.

![Figura 2. Caída de fase en un paso con la dirección de L y el movimiento de F, para cada peso (incluye los pesos nuevos de C10b).](figures/fig2_un_paso_pesos.png)
- **Dónde pone LF su movimiento.**
  - El 24,4 % va a cuerdas cercanas (0,001–0,05 λ0) donde L apunta hacia el armónico; LM pone ahí el 10,1 %.
  - LF pone menos en cuerdas lejanas donde L apunta hacia fuera (24,0 % frente a 37,9 %).
  - En cada tramo de distancia, \|d_F\|/\|d_L\| es mayor donde L apunta hacia el armónico (10,6 frente a 6,3 en 0,02–0,05 λ0).

### 2.5 L frente a V; F frente a S
- **V no es L.**
  - La energía directa incluye el término de intensidad −(P′+R′c̄)ΔS, que empuja hacia fuera del armónico, mientras que el de correlación empuja hacia dentro. Es la descomposición de Astra en G5 (`energy.csv`).
  - En los estados de L, la suma de V apunta hacia el armónico solo en el 46 % de las cuerdas, y un paso de V empeora la fase (−0,27°, `phase.log` de Astra).
  - En G5, V da 0/24 estrictas y 4/24 con signo correcto, y F da 22/24 y 24/24. Son recuentos de Astra de un piloto de una semilla, que no reejecuté.
  - Por tanto, el fallo de V incluye elegir la respuesta, no solo la precisión. L ya quita el término de intensidad.
- **F frente a S.**
  - Discordancias 4/1 (p = 0,375), diferencia +2,5 puntos, semiamplitud del IC 95 % ≈ ±3,6 puntos. No se fijó margen, así que **no se puede afirmar equivalencia**.
  - S usa información del modelo.
  - En el análisis por ejemplo, S se comporta como F: su suma apunta hacia el armónico en el 72 % de las cuerdas (F 71 %, L 59 %).

### 2.6 Qué estaba planificado y qué es post hoc
- **Planificado** (protocolos congelados):
  - los recuentos estrictos de 45°;
  - en G8, los cuatro McNemar con Holm: FL−LL 45/19, LF−LL 73/7, FF−FL 47/5, FF−LF 12/10 (p = 0,832);
  - en G7, F−L 75/1 y F−S 4/1.
- **Post hoc**, de Astra y míos: los 90° y el barrido de umbrales, el margen, la proyección y las intervenciones, el Control A, todos mis controles, el análisis por ejemplo, el cambio de marco y los productos de paridad.

## 3. Intento de refutación y explicación alternativa

### 3.1 Si la identidad fuera el mecanismo…

| Predicción | Prueba | Resultado |
|---|---|---|
| Una ganancia por cuerda 1/(1−r²) o (φ′/k)² reproduciría LF | LE, LP | No: 0,57° y 0,51° frente a 0,92° (LM 0,48°) |
| Bastaría el peso medio de F en cada cuerda | LW | No: 0,57°; LF > LW en 117/120 redes |
| Los tamaños de F valdrían por la distancia al armónico | LFperm, LFperm2 | No: 0,50° y 0,66° |
| El cociente F/L seguiría a la envolvente | R² | 0,27; variación ≈×50 con la envolvente constante |

La lectura fuerte, "la identidad explica la ventaja de F", queda **refutada en un paso**. El texto de Astra es más prudente ("una razón local para que eso pueda ocurrir"). Esa versión no queda refutada, pero estos controles tampoco la apoyan.

### 3.2 Qué llevan realmente los tamaños de F [N, PH]
- **F solo cambia el peso de cada ejemplo.** Ese peso es Δf/Δz = (1−r²)/(D_sD_t): la pendiente media de la fracción de energía frente a la de intensidad entre los dos estados. En m = 2, f(z) tiene pendiente 42 en el modo poco tenso y 0,024 en el tenso.
- **El peso es simétrico entre el estado libre y el estado con maestro, pero los datos no lo son.**
  - Peso según el estado con maestro (1/D_t²): reproduce LF (0,96°) y hace que la suma apunte hacia el armónico en el 78 % de las cuerdas (F 71 %, L 59 %).
  - Peso según el estado libre (1/D_s², que es la parte P de G6): no lo reproduce (0,15°), y la dirección queda en el 59 %, igual que L.
  - Seleccionar ejemplos por el estado libre (LCfs) tampoco: 0,36°, peor que una ganancia común.
- **Relación con la "rectificación" de G6.** Dado el estado libre, F pesa entre 2 y 7 veces más los empujones que llevan los extremos hacia el modo poco tenso que los contrarios, en cuatro de los cinco tramos de estado libre (≈1 en el tramo más compatible). Visto desde el estado libre, eso es la "rectificación" (la parte R) de G6. Astra tiene razón en que la partición P/R depende del estado que se tome como referencia, así que no es un mecanismo aparte. Mis controles indican qué parte de la fórmula aporta información: la dependencia de D_t.
- **En palabras sencillas.** F confía en un ejemplo cuando el maestro deja los extremos de la cuerda cerca de la configuración para la que está afinado su armónico. La suma así pesada apunta hacia el armónico en la mayoría de las cuerdas. L cuenta todos los ejemplos igual, incluidos los que la desafinan.

### 3.3 Dónde falla L [N, PH]
- **Estructura de mayoría.** Es la hipótesis de Astra, ahora con una comprobación independiente. En it 499, el 88 % (LL) y el 94 % (FF) de las cuerdas de entrada están tensas en el estado libre en **exactamente uno** de los cuatro ejemplos, como predice la idealización de mayoría.
- **Evolución de las cuerdas de entrada m = 2 con L.**
  - Mediana de \|ε\|: 0,125 → 0,107 → 0,074 → 0,049 → 0,035 λ0 en it 0/49/99/199/499. En los últimos 300 pasos solo baja ×1,4.
  - En cada instante guardado, la suma de L apunta hacia el armónico solo en el 50–55 % de ellas.
  - Las cuerdas de salida (7,7·10⁻⁶ λ0) y las de entrada m ≥ 3 (1,7·10⁻³ λ0) sí se afinan.
  - Con F, las m = 2 llegan al armónico de la tabla antes de it 99, y el resto antes de it 199.
  - No puedo distinguir entre una convergencia muy lenta y un equilibrio desafinado.

![Figura 3. Mediana de la distancia al armónico de las cuerdas de entrada m = 2 durante el entrenamiento en las cuatro ramas de G8.](figures/fig3_desafinado_m2.png)
- **Coste.** En m = 2 la pendiente de fase es k·coth u = 3,3k. Ese desafinado da 26,6° de error mediano de fase de transmisión en las cuerdas m = 2 (L: 30,1°), frente a 0,08° en m = 4. Aquí es donde entra el lado derecho de la identidad: mide **cuánto cuesta** el desafinado que deja L. El lado izquierdo mide cuánto discrimina F. Los dos son grandes en m = 2 porque los dos miden lo afilada que es la resonancia.

### 3.4 Coherencia con el resto (organización post hoc, [H])
Propongo tres ingredientes:
1. un signo con información de la tarea;
2. un sesgo hacia los empujones que afinan, que viene del peso según el estado con maestro;
3. pasos pequeños o acotados.

| Regla o experimento | (1) | (2) | (3) | Resultado |
|---|---|---|---|---|
| V (G5) | contaminado por ΔS | no | sí | 0/24, signo 4/24 |
| L | sí | no (59 % hacia el armónico) | sí | 45 / 41 |
| F = ln V | sí | sí (71 %) | sí | 119 |
| S | sí | sí (72 %) | sí | 116 |
| parte P (G6/G7) | sí | no: el peso por estado libre no ayuda (0,15°) | no: cambia de cuenca en el 5,2 % de los pasos por cuerda | 0 |
| parte R (G6/G7) | no | solo esto (100 % hacia el armónico) | sí | 0: afina el conjunto equivocado |
| LF (G8) | de L | sí, en el tamaño | sí | 107 |
| FL (G8) | de F, que ya lleva parte de (2) | no en el tamaño | sí | 67 |
| relajación de 003 | no hay maestro | baja su propia tensión, como R | sí (paso de signo constante) | no aporta información de la tarea |

### 3.5 Lo que sigue abierto [H]
- Por qué el maestro desafina precisamente las cuerdas de entrada m = 2. La mayoría lo sugiere, pero no lo demuestra.
- Si L convergería con más pasos.
- Si el ingrediente (2) basta en entrenamiento: todo lo anterior es un solo paso.
- Una demostración de la dinámica conjunta, que Astra ya deja abierta.

## 4. Clasificación

**Demostrado matemáticamente [D]**
- Las expresiones de V, P, R y r, y la cancelación de P′/P.
- Los ceros comunes en ℓ_m.
- La fase de B, con φ′(ℓ_m) = −k coth u.
- La identidad, su forma P_m ∝ coth u y que solo vale en ℓ_m.
- La representación exacta en fracciones de modo.
- El mapa de primer orden con tanh, que L no puede pasarse de largo en m = 2 y que la desviación se congela en el conjunto neutro.
- Que la partición P/R depende del estado de referencia.

**Apoyado experimentalmente, en este protocolo**
- F > L en precisión bajo el criterio de 45° congelado.
- El tamaño por enlace lleva la mayor parte de la ventaja (G8).
- La recuperación por proyección (41→99 y 45→99). La llevan las fases del término propio y del acoplamiento a la vez, sobre todo en las cuerdas de entrada m = 2 [PH].
- La estructura de mayoría como descripción (88–94 % de las cuerdas de entrada) [PH].
- En un paso, los tamaños de F informan por la dependencia del estado con maestro, no por una ganancia por cuerda [PH].

**Hipótesis pendientes**
- Que el ingrediente (2) cause la ventaja en entrenamiento.
- El papel causal de la estructura de mayoría.
- Que la identidad explique el reparto de las correcciones (desfavorecida por los controles).
- Las equivalencias F≈S y LF≈FF, que no se pueden evaluar sin un margen fijado de antemano.

## 5. Prueba adicional

**Sustituida** por el diseño de `G9_design_draft.md`. Ese diseño conserva LM\* y, como rama opcional, LE\*, y añade el factorial sobre los dos factores del peso de F. La propuesta original se mantiene aquí sin cambios para que se pueda seguir su historia.

**No la considero indispensable** para la versión reformulada. Solo haría falta si queréis afirmar en el manuscrito que la envolvente de la identidad causa la ventaja en entrenamiento, o que no la causa.

Diseño de la prueba única, "G9":
- **Ramas.** Dos ramas diagnósticas desde los estados iniciales de G8: mismas 5 semillas × 24 redes, 500 pasos, compuerta de 35°, evaluación con los arranques de la semilla 99 y criterio de 45° congelado.
  - **LM\***: dirección de L con una ganancia común por red, igualada en cada paso al movimiento total de F.
  - **LE\***: igual, pero con los tamaños de L multiplicados por 1/(1−r²) en cada cuerda.
- **Anclas.** LL (41) y LF (107) de G8.
- **Contrastes.** LE\*−LM\* y LF−LE\*, con McNemar emparejado y corrección de Holm.
- **Predicción de C10**, registrada aquí: LE\*−LM\* < 10 puntos, LF−LE\* ≥ 15 puntos, y las cuerdas de entrada m = 2 de LE\* con mediana ≥ 0,01 λ0.
- **Predicción si la identidad fuera el mecanismo:** LE\*−LM\* ≥ 15 puntos, con LE\* cerca de LF.
- **Equivalencia.** Solo con un margen fijado antes de mirar (±10 puntos, IC de Newcombe).
- **Necesita vuestro permiso explícito.** La igualación usa información global de cada red y r(ℓ) del modelo. Es un diagnóstico, no una regla física. No la he ejecutado.

## 6. Resultados negativos y errores propios
- **Mi conjetura de C8 sobre P era falsa.** Sugerí que P fallaba por pasarse del armónico. En realidad falla por saltos de cuenca mal dirigidos: paso medio 0,357, cambio de cuenca en el 5,2 % de los pasos, y solo un 0,05 % de pasos que se pasan del armónico.
- **Mi primera versión de la explicación alternativa estaba sesgada.**
  - Clasificaba cada par por el punto medio entre el estado libre y el estado con maestro, que contiene en parte el propio empujón del maestro.
  - Con esa clasificación parecía que F "ignora los ejemplos en los que la cuerda está tensa (entrada en minoría)".
  - Clasificando por el estado libre, esa versión no se sostiene: seleccionar por el estado libre rinde menos que una ganancia común (0,36° y 0,15°, frente a 0,48°). Me quedo solo con la versión basada en el estado con maestro.
- **La proyección no es gratuita.** Con los arranques nuevos, L proyectada pasa de 120 a 116 redes con el signo correcto y LL de 119 a 118.
- **Mi integrador exacto** discrepa del archivo en 1 de 69 120 ensayos.
- **Controles que no mejoran a LM.** LP no mejora a LM en fase (63/120, p = 0,24), y LE y LW quedan por debajo de LM en longitud.

## 7. Limitaciones
- Todo lo mecánico es post hoc y en un solo paso desde estados guardados (4 instantes × 120 redes), sin realimentación.
- Los enlaces no son independientes, y con 5 semillas por experimento el p mínimo por bloques es 0,0625.
- Modelo continuo lineal, con derivadas tomadas con los extremos congelados, y diferencias entre tablas y funciones exactas (§1.4).
- Solo XOR, 500 pasos y una compuerta.
- Las cifras de G5 proceden del extracto de Astra (piloto de una semilla y 24 redes), no de una nueva ejecución.
- No compilé `forward.so`; mi integrador NumPy lo sustituye.
- No hice revisión bibliográfica sobre la novedad de la identidad.
- No modifiqué el modelo, el manuscrito, `main`, la rama publicada ni los experimentos anteriores.

## 8. Archivos
- **Dónde están.** En la carpeta `audit/claude-c10/` de la rama `audit/claude-c10`.
- **Cómo se ejecutan.** Cada script recibe las rutas como argumentos (ver su cabecera). Las instrucciones de reproducción están en `README.md`.
- `c10_data_check.py` importa `c8_stats.py`, copiado sin cambios de la auditoría C8.

| Script | Salida | Contenido |
|---|---|---|
| `c10_math_check.py` | `c10_math_check_output.txt` | identidades con 50 dígitos, pesos y mapa (§1) |
| `c10_data_check.py` | `c10_data_check_output.txt`, `c10_controlA_summary.json` | integridad, 45/90, McNemar, Control A con LE/LP/LW/LC/LFperm, análisis por ejemplo, pasos de G7, afinado por m, compuerta (§2, §3) |
| `c10_frame_check.py` | `c10_frame_check_output.txt` | clasificación por el estado libre, pesos según el marco, mayoría, evolución temporal, controles según el marco (§3) |
| `c10_eval_check.py` | `c10_eval_check_output.txt` | integrador propio, proyección, arranques nuevos, intervenciones de Astra y descomposiciones nuevas (§2.3) |
| `c10_taught_state_check.py` (adenda) | `c10_taught_state_check_output.txt`, `c10_taught_state_summary.json` | álgebra exacta de la familia de contrastes, rejilla de pesos, controles de especificidad y reparto por posición libre (C10b) |
| `c10_figures.py` (adenda) | `figures/*.png`, `*.svg`, `*.csv` | las seis figuras, cada una con la tabla de números que dibuja |
| `c10_build_html.py` (adenda) | `*.html` | versión HTML de los tres documentos |
| `g9_design_numbers.py` (adenda) | `g9_design_numbers_output.txt` | semillas y potencia para el diseño de G9 |
