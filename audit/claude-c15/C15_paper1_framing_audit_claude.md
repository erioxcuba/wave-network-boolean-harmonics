# C15 — Auditoría adversarial del planteamiento del primer artículo (versión 2.1)

Para el autor, CG y Gemini, antes de redactar el artículo 1.

La versión 2 corrigió la primera tras las observaciones de CG y su auditoría independiente (`audit/cg-stability`); el §9 registra esos cambios. La versión 2.1 es una fe de erratas de la 2: eliminar el término de energía no basta para que una regla concentre las longitudes, como afirmaba mi predicción P3 (§1.5). El §10 registra cada cambio. Las versiones anteriores quedan en el historial de la rama.

**Material revisado.**
- El planteamiento revisado de CG: título, pregunta, objetivo e hipótesis.
- El manuscrito v1.1.0 y el código original (`isonet/`).
- G1, incluida su parte B (salto descendente), commit `ea4fd69`.
- G3, G4 (incluida su §1 sobre la relajación de 003), G5, los controles del continuo, G7, G8 y G10.
- La auditoría de CG en `audit/cg-stability` (commit `a6c00f4`).
- Mis auditorías C1–C13.

**Comprobaciones.** Están en `c15_math_check.py`, con la salida en `c15_math_check_output.txt`. La versión 2.1 añade `c15b_own_rule_kappa.py`, con la salida en `c15b_own_rule_kappa_output.txt`.
- No he entrenado nada y ninguna longitud se actualiza.
- Las secciones I y J leen los estados guardados de G7. `c15b_own_rule_kappa.py` también.
- La sección J vuelve a integrar redes de G7 con mi copia de las ecuaciones del modelo y el sorteo aleatorio original de ese paso, regenerado desde la semilla. Antes comprueba que así se reproducen los estados guardados (error ≤ 5·10⁻¹⁴).
- La sección H es un mapa de juguete de una sola cuerda, sin red.

**Etiquetas.**
- [D]: identidad o teorema exacto en el modelo lineal continuo con extremos congelados.
- [N]: comprobación numérica mía.
- [PH]: análisis hecho después de ver los datos.
- [I]: interpretación.
- [R]: cifra de otro informe que no he recalculado (en esta versión he comprobado en su fuente todas las que cito).
- [C]: depende de una condición que no está verificada en todos los casos (§3).

## 0. Veredicto: CORREGIR ANTES DE REDACTAR (correcciones pocas y concretas)

1. **CG tiene razón en los cinco puntos.** Ninguno cambia el núcleo matemático, pero tres afirmaciones de la versión 1 eran falsas o ambiguas:
   - El salto descendente sí se estudió en el continuo (G1): grupo A 10/24, C2 10/24. Yo había escrito que no existía. Era un error de hecho.
   - "La derivada total coincide con la congelada en el armónico" era ambiguo. Es exacto para el coeficiente de estabilidad de la regla. Es falso para la energía: dV/dL total no se anula en el armónico.
   - "Relajación" mezclaba reglas distintas. La relajación de 003 no tiene los armónicos como puntos fijos.
2. **Lo que se mantiene, ahora comprobado de dos formas independientes.**
   - Los armónicos k_r L = mπ son puntos fijos de todas las reglas construidas con derivadas a extremos congelados del modelo continuo [D]. CG lo confirma con 65 cifras.
   - Con la selección de estados de CG reproduzco sus cifras al dígito en las cinco trayectorias de G7 (§1.3).
   - En las redes reales de G7, la derivada de la regla con la respuesta de la red coincide con la congelada: diferencia relativa ≤ 1,6·10⁻⁵ en 1 158 cuerdas (§1.2).
3. **Lo que no se puede afirmar.**
   - V no repele siempre ni ln V atrae siempre. El signo depende del estado:
     - En estados de las trayectorias F, S, L y R, el coeficiente medio de V es negativo.
     - En estados de la trayectoria P es positivo: V restaura en el 80 % de las cuerdas, más que ln V (70 %).
   - Cuerda a cuerda, el signo del coeficiente de V coincide con el contrario del cambio medio de energía en el 95–97 % de los casos (§1.3).
   - **(v2.1)** Que eliminar el término de energía baste para concentrar las longitudes. La regla P de G7 no lo tiene, su coeficiente medio en sus propios estados es negativo y concentra solo el 21 % (§1.5).
4. **El planteamiento revisado de CG es casi publicable.** El título, la pregunta y el objetivo sirven con ajustes pequeños. La hipótesis, tal como está escrita, no se puede refutar. Propongo una versión refutable con tres predicciones (§1.5).
   - La v2.1 corrige la tercera, que era falsa como afirmación general (§10).
   - Con la corrección, las tres se cumplen a grandes rasgos. Son retrodicciones.
5. **No hace falta ningún experimento nuevo.** Sigue habiendo huecos, y basta con declararlos:
   - V y P constante en el continuo solo tienen la semilla 42.
   - Los saltos de frecuencia, una tanda de 24 redes.
   - **(v2.1)** No hay estados guardados de la corrida de V, así que su coeficiente solo se conoce en estados de otras reglas.

## 1. Respuesta a las observaciones de CG

### 1.1 Relajación y puntos estacionarios

| Regla | Qué mide y cómo | Puntos fijos en el continuo | Armónico estable si… | Fuente |
|---|---|---|---|---|
| Relajación de V (sin contraste; v1, grupo D y `single_pattern_relax`, en la cadena discreta) | −⟨∂_L V⟩ con extremos congelados | k_r L = mπ para todo estado [D]; antirresonancias si ⟨S c⟩ = 0; otros, según el estado | ⟨S(x − c_crit)⟩ > 0: enganche casi perfecto (c_crit ≥ 0,96 para m ≤ 5) | M3, M4 |
| Relajación de ln V (sin contraste) | −⟨∂_L ln V⟩ con extremos congelados | k_r L = mπ para todo estado [D]; los demás ceros difieren de los de V con varios estados | ⟨h(x)⟩ > Λ_m. Con un estado, mismo signo que V | M4 |
| Estiramiento medio de 003 (modo longitud) | Exceso de longitud de arco medido en la red viva, que G4 aproxima por V/(TL); búsqueda por signo con pasos multiplicativos | **No** son los armónicos: d/dL[V/(TL)] = −V/(TL²) ≠ 0 en L\* | Con un estado enganchado fijo, el mínimo queda entre +0,0175 λ y +0,0758 λ por encima de k_r L = mπ (m = 9…1) [N] | G4 §1, D2 |
| Reglas contrastivas del continuo (V, ln V = F, S, P constante, L, y las partes P y R de F en G7) | ⟨∂_L f_t − ∂_L f_s⟩ con extremos congelados | k_r L = mπ para todo estado [D]; otros, según el estado | Coeficiente κ de cada regla (M3) | M2, M3 |

**Precisiones.**
- **Mínimos de 003.**
  - Lo que hice: mínimo de V/L para un estado enganchado con x = 1 y S = 1. Desplazamiento respecto a k_r L = mπ, en λ nominal: +0,0758; +0,0470; +0,0340; +0,0271; +0,0230; +0,0205; +0,0190; +0,0180; +0,0175 (m = 1…9).
  - Coincide con G4 (+0,0756 … +0,0162) si se tiene en cuenta que G4 mide desde mλ/2 nominal. La diferencia es el desplazamiento del amortiguamiento, −0,00023·m·λ.
  - En el mismo estado, el mínimo de V queda exactamente en el armónico (≤ 2·10⁻⁹ λ).
- **003 en la red viva.** Mide con los extremos libres, así que su señal incluye la respuesta de la red (§1.2): un desplazamiento añadido que no he calculado.
  - Su búsqueda por signo decide igual con V/L que con ln(V/L), porque la transformación es monótona. En 003, V frente a ln V no cambia nada.
  - 003 es además otro modelo: una cuerda elástica no lineal.
- **Relajación con varios estados.**
  - Ejemplo: (S, c) = (1; 0,9) y (2; −0,5).
  - Las dos relajaciones se anulan en los enteros (los armónicos).
  - Los demás ceros difieren: V en 1,495, 2,506, …; ln V en 1,522, 2,436, … (en unidades de π/k_r) [N].
- **Fuera del continuo exacto.**
  - En la cadena discreta N = 100 de la v1, los ceros de P′ y R′ no coinciden, y el punto fijo depende algo del estado. G4 mide desplazamientos medios de 4,6·10⁻³ λ para el contraste de ln V [R].
  - Con las tablas del continuo (6 000 nodos) el desplazamiento es ≤ 1,5·10⁻⁶ λ [R].
  - En el código de G7, las reglas L, P, R, F y S son de la forma −r′(L)·(algo del estado). El cero de r′ interpolado no depende del estado, así que el punto fijo es común también en la simulación.
  - En la regla de V, P′ y R′ se interpolan por separado, así que el cero depende algo del estado. No lo he cuantificado.

### 1.2 Derivada parcial frente a derivada total

**Qué afirmé y qué es cierto.**

1. **Existencia [D].** La señal de cada regla es g_j = G(L_j; s), donde s son los fasores de los extremos medidos en el paso. G(L_j\*; s) = 0 para **todo** s, porque solo usa P′, R′ y r′ a extremos congelados. No hace falta ninguna condición sobre los estados.
2. **Coeficiente de estabilidad [D, C].** Si los estados dependen de las longitudes, la pendiente de la señal es
   dg_j/dL_k = ∂G/∂L_j·δ_jk + (∂G/∂s)(∂s/∂L_k).
   Como G(L_j\*; s) = 0 para todo s, ∂G/∂s = 0 en L_j\*. En el armónico solo queda la derivada congelada.
   - Esto vale para cada fila j cuya cuerda esté en su armónico, estén donde estén las demás. Con todas en armónicos, el bloque es diagonal (CG llega a lo mismo).
   - Condiciones, que son las de la etiqueta [C]:
     - (a) los estados cambian de forma continua con L cerca de L\* (no hace falta que sean derivables);
     - (b) la compuerta de 35° no cambia justo en L\*; si cambia, hay que tomar las derivadas por un lado.
3. **La energía no [D].** dV/dL total = P(1 + r\*c)·dS/dL + P·S·r\*·dc/dL en L\*, que en general no es cero.
   - Solo se anularía si S(1 + r\*c) no cambiara con L, por ejemplo con extremos impuestos desde fuera.
   - El armónico es estacionario para la energía a extremos congelados, no para la energía de la red. Ejemplo de juguete: dV/dL total = 0,0869 frente a una parcial de −8·10⁻⁵¹. También reproduzco el ejemplo de CG: dV/dL = 0,044560895814 y d ln V/dL = 0,1.

**Comprobación en las redes de G7 [N, PH].** Usé la trayectoria F, 5 semillas, pasos 99 y 199.
- **Cómo es la simulación.** En cada paso, G7 sortea un ruido de frecuencias (`mist`) y un estado inicial. Integra 140 unidades de tiempo hasta la base y después 55 en cada rama.
  - Para cada sorteo, el estado es una función continua de L: integración de duración fija, y tablas interpoladas linealmente.
  - Las únicas discontinuidades posibles son la compuerta y la parada temprana de la base (tolerancia 10⁻⁴).
- **Reproducción.** Regenerando el sorteo de cada paso desde la semilla, mi copia del modelo reproduce los estados guardados con error ≤ 5,2·10⁻¹⁴, y la compuerta idéntica en 10 de 10 instantáneas. La base nunca se detuvo antes: 778 pasos en todos los casos.
- **Prueba.**
  - Llevé 1 158 cuerdas (hasta 6 por red) exactamente a k_r L = mπ.
  - Con el mismo sorteo, integré con la cuerda en L\* + {−2, −1, 0, 1, 2}·10⁻⁴.
  - Resultados:

| Medida | Resultado |
|---|---|
| Cambios de compuerta o de parada en la plantilla | 0 de 1 158 |
| κ con respuesta de la red frente a κ congelado (F / V / L) | diferencia relativa máx. 1,0·10⁻⁵ / 1,6·10⁻⁵ / 9,7·10⁻⁶; mediana ~10⁻⁹ |
| κ congelado de F frente a la fórmula cerrada | ≤ 3,5·10⁻⁶ |
| \|d ln V/dL\| total en L\*, estado libre / enseñado | mediana 0,061 / 0,051; p90 0,23 / 0,20 (por unidad de longitud) |
| \|d ln V/dL\| a extremos congelados | ≤ 1,2·10⁻⁹ (cero numérico) |
| Respuesta de los extremos: \|dS/dL\|/S y \|dc/dL\| | medianas 0,009 y 0,022; p90 0,045 y 0,19 |

**Consecuencias.**
- Las condiciones (a) y (b) se cumplen en todas las cuerdas probadas.
- La respuesta de la red no es pequeña. Lo que se anula es su efecto sobre la regla, no sobre la energía.
- Indicativo [I]: una regla que midiera derivadas totales, con los extremos vivos, no tendría el armónico como punto fijo. El desplazamiento equivalente, |g_vivo(L\*)|/κ_F, tiene mediana 0,038 λ y p90 0,69 λ, frente a la concentración observada de ~0,002 λ. Esto es coherente con el resultado exploratorio de la v1 (sonda mecánica con extremos libres: 9/24), pero no lo explica por sí solo.
- Como cada paso sortea un estado nuevo, el mapa es estocástico. El análisis vale para cada sorteo; la estabilidad a lo largo del tiempo es la del §1.3.

### 1.3 Estabilidad armónica: cuerda, paso y población

**Tres cosas distintas.**
1. **Coeficiente restaurador κ** de una cuerda en un paso: g ≈ −κ(L − L\*). κ > 0 empuja hacia el armónico.
2. **Multiplicador del mapa discreto** con el paso 1,5·tanh(10g), en régimen lineal: μ = 1 − 15κ.
   - Si |μ| < 1, contrae en ese paso.
   - Si 15κ > 2, κ es positivo pero el paso sobrepasa e inestabiliza.
3. **Estabilidad de una cuerda a lo largo del tiempo.** El estado cambia en cada paso, así que la desviación se multiplica por μ₁·μ₂·…
   - En un modelo escalar con μ independientes, el criterio habitual es E ln|μ| < 0. No está demostrado para nuestra red, que no es estacionaria (CG lo dice igual).

Las cifras de G7 son **transversales**: muchas cuerdas en uno o dos instantes. Describen la población, no la estabilidad de cada cuerda.

**Datos [N, PH], estados guardados de G7, contrafactual en el mismo estado:**

| Trayectoria y selección | N | 15κ medio V / ln V / L | % κ > 0 V / ln V / L | % 0 < 15κ < 2 (ln V) | % cuerdas con ⟨ΔV⟩ > 0 |
|---|---|---|---|---|---|
| F, pasos 99 y 199, < 0,005 λ (mía) | 10 583 | −0,068 / +0,315 / +0,007 | 51,1 / 72,7 / 60,3 | 71,0 | — |
| F, paso 499, < 0,01 λ (de CG) | 4 673 | −0,0638 / +0,2992 / +0,0063 | 51,3 / 72,5 / 60,2 | 70,9 | 49,0 |
| L, paso 499 (de CG) | 4 870 | −0,0458 / +0,3789 / +0,0130 | 49,1 / 80,9 / 67,3 | 77,8 | 52,7 |
| S, paso 499 (de CG) | 5 099 | −0,0603 / +0,2760 / +0,0061 | 52,4 / 70,5 / 59,7 | 69,2 | 48,3 |
| **P, paso 499 (de CG)** | 1 631 | **+0,1586** / +0,3966 / +0,0484 | **80,3** / 70,2 / 83,3 | 68,2 | **21,2** |
| R, paso 499 (de CG) | 7 444 | −0,0831 / +0,1711 / −0,0081 | 41,6 / 57,2 / 48,5 | 55,2 | 58,7 |

Notas sobre la tabla:
- La fila F de mi selección cuenta como "con señal" las cuerdas cuyos estados libre y enseñado difieren.
- Con la selección de CG obtengo exactamente sus cifras en las cinco trayectorias, incluidos los términos de V (−0,0686 y +0,0048) y la tabla de signos (22,68 % y 1,52 %).
- P y R son las reglas de G7 con solo la parte A₁ o solo la parte A₂ de F. No son la ablación "P constante".

**Lo que muestran.**
- **El signo de V lo marca el cambio de energía.**
  - Cuerda a cuerda, signo(κ_V) = −signo(⟨ΔV⟩) en el 95,5 % (F), 95,7 % (S) y 97,3 % (L) de mi selección. Con ln V la coincidencia es solo del 58–73 %.
  - En la trayectoria P, el maestro baja la energía en el 79 % de las cuerdas, y el término de energía pasa a restaurar (+0,133).
  - En F, solo el 49 % de las cuerdas tiene ⟨ΔV⟩ > 0. La media de V es negativa porque las subidas pesan más que las bajadas.
- **Signos en la misma cuerda** (F, mi selección): restauran las dos reglas en el 49,7 %; solo ln V en el 23,0 %; solo V en el 1,4 %; ninguna en el 25,9 %.
- **Multiplicadores** (F, mi selección):

| Regla | μ > 1: repele | 0 ≤ μ < 1 | −1 < μ < 0: sobrepasa y contrae | μ < −1: sobrepasa e inestable |
|---|---|---|---|---|
| ln V | 27,3 % | 65,2 % | 5,8 % | 1,7 % |
| V | 48,9 % | 51,0 % | 0,0 % | 0,0 % |

- **La misma cuerda en dos pasos** (3 953 cuerdas en el mismo armónico, con señal en los pasos 99 y 199 de F):

| Regla | Restaura en los dos | En uno | En ninguno | Media de ln\|μ\| < 0 en los dos pasos |
|---|---|---|---|---|
| ln V | 54,6 % | 36,1 % | 9,3 % | 85,3 % |
| V | 27,1 % | 48,4 % | 24,5 % | 44,9 % |

- **Por semilla** (F): 15κ medio entre −0,061 y −0,075 con V, y entre +0,29 y +0,34 con ln V, en las 5 semillas.
- **Razón entre términos.** La razón media|término de energía| / media|término de correlación| es 9,0–10,7. No es el Γ_m de la tabla de M3, que compara coeficientes por unidad de magnitudes distintas (CG lo señaló con razón).

**Lo que se puede escribir.** "En los estados visitados por las trayectorias F, S, L y R, el coeficiente medio de la regla de V es negativo y el de ln V positivo. El signo del de V sigue al cambio de energía impuesto por el maestro; en la trayectoria P, donde el maestro baja la energía, V restaura más que ln V. La concentración con objetivos aleatorios no demuestra por sí sola la rectificación (M7)."

**Contraejemplos que se conservan** [D, N]. Todos son de m = 2 y un ejemplo:
- S_s = 1, x_s = 0, S_t = 1,2, x_t = 0,1: κ_V < 0 < κ_lnV (mío).
- CG, c_s = −0,1, c_t = 0,5, S_s = S_t = 1: restauran las dos, pero 15κ_V = 2,39, así que el mapa de V es inestable por sobrepaso.
- CG, el mismo con S_t = 3: κ_V = −0,106 y κ_lnV = +0,029.
- CG, c_s = c_t = 0,2 y S_t = 2: κ_V = −0,212 y κ_lnV = 0.
- Al intercambiar estados se invierten los signos, así que también hay casos en que V restaura y ln V repele (1,4–2,4 % de las cuerdas de F, S y L).
- Fluctuaciones (M6): mismos momentos de Δc y signo opuesto.

### 1.4 Salto descendente de frecuencia: corrección

Lo verifiqué en el JSON de G1. Los recuentos los rehice desde las notas de cada red: commit `ea4fd69`, igual en la punta `7ec19a3`. El protocolo es el publicado: B = 24, 450 + 450 pasos, semillas 42 y 100, una sola tanda.

| Modelo | Subida 3,0 → 3,75: A / C2 | Bajada 3,0 → 2,25: A / C2 | Bajada, grupo A: cuerdas a < 0,01 λ₂ |
|---|---|---|---|
| Discreto N = 100 | 12/24 / 22/24 | 3/24 / 5/24 | 93 % |
| Discreto N = 400 | 24/24 / 24/24 | 5/24 / 12/24 | 94 % |
| Continuo | 24/24 / 24/24 | **10/24 / 10/24** | 94 % |

**Consecuencias.**
- La v1 da 3/24 y 5/24, que son de la cadena discreta. El artículo debe dar las cifras del continuo, con la advertencia de una sola tanda.
- La conclusión negativa se mantiene, con números del continuo. Tras bajar la frecuencia, la mayoría de las redes no recupera XOR (14 de 24 fallan) aunque el 94 % de las cuerdas está a < 0,01 λ₂.
- Conservar la paridad (C2) tampoco basta: 10/24.
- G1 deja sin explicar por qué el continuo da 10/24 frente a 5/24 de N = 400. Con una tanda no se puede separar de la variación entre semillas.

### 1.5 Crítica del planteamiento revisado de CG

**Título:** *Stability of Harmonic String Lengths under Energy and Log-Energy Contrast.*
- Es correcto y nombra el objeto real.
- Falta el sistema. Propongo añadir "… in Wave-Coupled Oscillator Networks".
- Advertencia (corregida en la v2.1): el título contrapone V y ln V. El texto debe decir que el logaritmo hace dos cosas:
  - elimina el término de energía;
  - hace que la correlación de los extremos entre a través de h, creciente y convexa, en lugar de linealmente.
- Lo primero explica el fallo de V, pero no basta para explicar el éxito de ln V. S, P constante y las reglas P y L de G7 también eliminan el término de energía.

**Pregunta:** "¿Por qué dos reglas de adaptación contrastiva que comparten los mismos puntos estacionarios armónicos producen diferentes patrones de organización de las longitudes?"
- Hay que acotar "comparten": en el continuo, con derivadas a extremos congelados (§1.1).
- Hay que definir "patrones de organización" con una medida: fracción a < 0,01 λ_d y distancia media.
- Hay que limitar la respuesta. La estabilidad local en el armónico explica por qué una cuerda que llega se queda o se va. No explica el reparto completo de longitudes, que depende de las cuencas, del transitorio y del tamaño de los pasos.
- Hay que decir que la pregunta es retrospectiva.

**Objetivo.** Sirve, con dos ajustes:
- Decir que la parte matemática es del modelo lineal continuo con extremos congelados.
- Decir que XOR es una prueba funcional, no una prueba del mecanismo:
  - la diferencia de aprendizaje tiene otros componentes (G8, C13);
  - P constante concentra y aprende 7/24;
  - el salto descendente concentra y aprende 10/24.

**Hipótesis:** "La normalización de la derivada de la energía por la energía de cada estado, antes de calcular el contraste, modifica las condiciones de estabilidad de las longitudes armónicas y puede favorecer su atracción bajo condiciones en las que el contraste de energía no lo hace."

No es suficientemente específica ni refutable:
1. **La primera mitad es una identidad.** Cualquier cambio de la regla cambia las segundas derivadas. No puede fallar.
2. **"Puede favorecer… bajo condiciones…" es una afirmación de existencia.** Basta un ejemplo para que sea verdadera, y ya lo hay (§1.3). Ningún dato la refuta. Además, también existen condiciones en que favorece a V.
3. **No dice qué término cambia** ni con qué signo.
4. **No separa el logaritmo de la eliminación del término de energía.** S y P constante también lo eliminan, y también las reglas P y L de G7, que concentran menos (v2.1).
5. **No dice qué es "estabilidad":** el signo de κ, |μ| < 1, o E ln|μ| < 0.

**Propuesta refutable (corregida en la v2.1; §10).**

> **Resultado exacto (no es hipótesis).** En el continuo con extremos congelados, en k_r L = mπ:
> κ_V = (P″/P)·⟨ΔV⟩ + P·r″·⟨Δ(S c)⟩, con P″/P = −2|k|²/sinh²u < 0, y κ_lnV = |k|²·⟨h(x_t) − h(x_s)⟩.
> El logaritmo hace dos cosas. Elimina el término proporcional al cambio medio de energía. Y hace que la correlación de los extremos entre a través de h, creciente y convexa, en lugar de linealmente.
>
> **Hipótesis (dos partes).**
> - (a) En los estados que visita el entrenamiento, el término de energía decide el signo del coeficiente de V. Por eso V no mantiene los armónicos donde el maestro sube la energía de las cuerdas.
> - (b) Eliminar ese término no basta. Una regla concentra las longitudes si su coeficiente, en los estados que ella misma visita, devuelve las cuerdas al armónico. En ln V lo hace en la mayoría.
>
> **Predicciones comprobables con los datos existentes, y qué las refutaría.**
> - (P1) Cuerda a cuerda, signo(κ_V) = −signo(⟨ΔV⟩) en la gran mayoría de los casos. La refutaría una coincidencia cercana al azar.
> - (P2) En las trayectorias donde las subidas de energía pesan más que las bajadas, E[κ_V] < 0 < E[κ_lnV]; donde el maestro baja la energía, V restaura. La refutaría E[κ_V] ≥ 0 con subidas dominantes.
> - (P3, v2.1) La concentración de cada regla sigue al signo de su coeficiente medio en sus propios estados, tenga o no término de energía. La refutaría una regla con coeficiente propio claramente positivo que no concentre, o una con coeficiente negativo que sí.
>
> La P3 de la v2 decía: "Las reglas sin término de energía (ln V, S, P constante) concentran las longitudes y V no". Como afirmación general es falsa: la regla P de G7 no tiene término de energía y concentra el 21 %.

**Estado.**
- (P1) se cumple: 95–97 % [N, PH]. Salvedad (v2.1): κ_V se calculó en estados de otras reglas. No hay estados guardados de la trayectoria de V.
- (P2) se cumple: F, S, L y R frente a P [N, PH].
- (P3, v2.1) se cumple a grandes rasgos en las cinco reglas de G7 [N, PH]. Ninguna de las cinco tiene término de energía. La tabla da el coeficiente de cada regla en los estados que ella misma visitó, con la selección de CG (paso 499, < 0,01 λ_d), calculado con `c15b_own_rule_kappa.py`:

| Regla de G7 | 15κ propio medio | % κ > 0 | XOR | % a < 0,01 λ | Distancia media / λ |
|---|---|---|---|---|---|
| S | +0,371 | 68,4 | 116/120 | 99,32 | 0,0006 |
| F (ln V) | +0,299 | 72,5 | 119/120 | 98,56 | 0,0013 |
| R (solo A₂) | +0,664 | 100 | 0/120 | 95,23 | 0,0012 |
| L | +0,013 | 67,3 | 45/120 | 64,62 | 0,0217 |
| **P (solo A₁)** | **−0,092** | **54,8** | **0/120** | **20,96** | **0,1455** |

  - Coeficiente positivo y grande: 95–99 % de las cuerdas concentradas. Casi nulo: 65 %. Negativo: 21 %.
  - Dentro del primer grupo el orden no coincide: R tiene el mayor coeficiente y concentra algo menos.
  - En los estados de P, todas las demás formas de regla restaurarían: V en el 80 % de las cuerdas, ln V en el 70 %, R en el 100 %. Solo P repele.
  - Con mi selección (pasos 99 y 199, < 0,005 λ) los signos son los mismos.
  - Para V no se puede comprobar: los controles del continuo no guardan estados.
- Los controles del continuo (semilla 42, desde cero) separan las dos partes [R]:

| Regla | Qué cambia respecto a V | XOR | Distancia media / λ |
|---|---|---|---|
| V | — | 0/24 | 0,124 |
| P constante, conservando S | sin el término de energía | 7/24 | 0,014 |
| P constante, S = 1 (la misma señal que L de G7) | además, sin la amplitud | 7/24 | 0,024 |
| ln V | sin el término de energía y con h | 23/24 | 0,0023 |

  - V concentra el 19,6–33,3 % de las cuerdas, según el control. La v2 decía 20–34 %.
  - Estas ablaciones cambian también el tamaño de los pasos y la tasa de intervención (lo advierte CG), así que no aíslan cada efecto.
- Las tres predicciones son retrodicciones, formuladas después de ver los datos. Hay que decirlo. Una prueba prospectiva necesitaría corridas nuevas, que no propongo.

## 2. Registro de afirmaciones matemáticas M1–M8 (actualizado)

Ecuación de partida:
- (T + iωρη_in)·y″ + ρ(ω² − iω·γ_air)·y = 0, con y(0) = a e y(L) = b.
- V = (T/4)·A²·∫|y′|² dx.

Notación:
- x = (−1)^m·c y u = Im(k)·L_m.
- h(x) = 1/(1 − x/cosh u).
- Λ_m = 1 + 2/sinh²u.
- c_crit = 2·cosh u/(1 + cosh²u).

### M1. Energía: V = P(L)·S·(1 + r(L)·c), con R real, P > |R| y |r| < 1 [D, N]

- **Condiciones.** Régimen lineal, cuerda uniforme, fasores de los extremos fijos. V es la energía potencial elástica media, sin la cinética.
- **Comprobación.** Cuadratura en 200 casos: error ≤ 2,6·10⁻¹⁴. Im de la integral cruzada ≤ 10⁻¹². |r| ≤ 0,988. CG lo confirma con 1 200 estados.
- **Contraejemplos.**
  - Cadena discreta N = 100: término de extremo (G1) [R].
  - Cuerda no lineal 2D con A = 0,1: el signo de ∂_L ln V coincide con el lineal en el 66,7 % en conjunto, y se invierte en los picos de resonancia (v1) [R].
- **Formulación.** "En el modelo lineal continuo de pequeña amplitud…".

### M2. Puntos fijos: P′ = R′ = r′ = 0 en k_r L = mπ, con cualquier amortiguamiento [D, N]

- **Comprobación.**
  - Con 50 dígitos: max|P′|/P = 4,7·10⁻⁵⁰ y max|r′| = 2,5·10⁻⁵¹. CG obtiene 1,2·10⁻⁶⁵ con 65 cifras.
  - P′ también se anula en (m + ½)π, donde |R′|/P y |r′| valen ≥ 0,086.
- **Consecuencia [D].** Toda regla hecha con derivadas a extremos congelados de V, ln V o sus normalizaciones tiene esos puntos fijos para cualquier estado. **No incluye la relajación de 003 (§1.1).** Las reglas tienen también otros puntos fijos que dependen del estado.
- **Vigilar.**
  - Son armónicos de λ_d = 36,650, no de la λ nominal: allí r′ = 4,7·10⁻⁴.
  - Tablas: ≤ 1,5·10⁻⁶ λ. Cadena discreta: hasta ~10⁻² λ (G4) [R].
  - Sin maestro activo, g = 0 para toda L.
  - Que la derivada congelada se anule no significa que se anule la de la energía de la red (M3, §1.2).
- **Antecedente.** El "P′ ≠ 0 en L\*" de la v1 (§3.4) es falso. Lo redacté yo y lo repetí en C4 §4.

### M3. Coeficientes de estabilidad local en el armónico [D, N]

Para el mapa: μ = 1 − 15κ, donde 15 = 1,5·10 es la pendiente de 1,5·tanh(10g) en el origen.

| Regla | κ (restaura si κ > 0) |
|---|---|
| Relajación de V (un estado) | P·(\|k\|²/cosh u)·Λ_m·S·(x_s − c_crit) |
| Relajación de ln V (un estado) | \|k\|²·(h(x_s) − Λ_m), del mismo signo que la de V |
| Contraste de V | (P″/P)·⟨ΔV⟩ + P·r″·⟨Δ(Sc)⟩ = P·(\|k\|²/cosh u)·Λ_m·⟨Δ[S(x − c_crit)]⟩ |
| Contraste de ln V (F) | \|k\|²·⟨h(x_t) − h(x_s)⟩ = r″·⟨(c_t − c_s)/[(1 + rc_s)(1 + rc_t)]⟩ |
| Contraste lineal L | (\|k\|²/cosh u)·⟨x_t − x_s⟩ |

- **Comprobación.**
  - 60 estados al azar: error ≤ 4·10⁻¹⁷. Forma de energía de κ_V: ≤ 2·10⁻⁵⁰.
  - CG llega a las mismas expresiones de forma independiente. Reproduzco al dígito sus contraejemplos.
- **Derivada de la regla frente a derivada de la energía** (reescrito; §1.2):
  - La pendiente de la señal de la regla en el armónico es la misma con o sin la respuesta de la red [D, C]. En el juguete: 7·10⁻⁵⁰. En G7: ≤ 1,6·10⁻⁵.
  - El Jacobiano tiene diagonal la fila de cada cuerda que está en su armónico.
  - **La derivada total de V no se anula en el armónico.**
  - Fuera del armónico, también difieren las pendientes de la regla. A 3 unidades, la de ln V cambia de signo: +0,0058 la total frente a −0,0054 la congelada.
- **Vigilar.**
  - κ > 0 no basta: hace falta 0 < 15κ < 2. Con varios pasos, el criterio es E ln|μ| < 0, demostrado solo para el caso escalar independiente.
  - r″ = |k|²/cosh u depende de m; la v1 usó q² para todos.
  - Γ_m = |P″/P|/|r″| compara coeficientes, no términos. La razón real entre términos depende del estado: 9–11 en G7.
  - La ganancia 15 es la de F. Para V, con otra ganancia (G5, fase C) cambia μ, pero no el signo de κ.

### M4. Relajación sin contraste [D, N]

- **Restaura si y solo si ⟨S(x − c_crit)⟩ > 0.**

| m | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|
| c_crit | 0,99993 | 0,99889 | 0,99461 | 0,98394 | 0,96373 |

Es decir, solo con enganche casi perfecto.

- **Un estado:** V y ln V tienen siempre el mismo signo: 200 000 de 200 000 casos por cada m = 1, 2, 5, porque (ln V)″ = V″/V en un punto estacionario.
- **Varios estados:** V restaura si E[S(x − c_crit)] > 0; ln V, si E[h(x)] > Λ_m. Los demás ceros difieren (§1.1).
- **En estados XOR de G7 en armónicos, el 0,0 % cumple la condición** (mío y de CG). Coherente con el grupo D de la v1.
- **No se aplica a 003** (§1.1).
- **Formulación.** La diferencia 58,6 % frente a 86,3 % con un patrón (v1: cadena discreta, a < 0,05 λ) no puede venir del signo de la condición. Viene del tamaño de los pasos o del transitorio [I].

### M5. Contraste de V frente a contraste de ln V [D, N, PH]

- **Lo exacto.**
  - Con extremos congelados, el contraste de ln V no depende ni de S ni de P(L). Sí depende de las amplitudes a través de c (CG).
  - κ_V tiene el término de energía (P″/P)⟨ΔV⟩ y κ_lnV no [D].
  - En κ_V la correlación entra linealmente, a través de ⟨Δ(S c)⟩. En κ_lnV entra a través de h, creciente y convexa [D] (v2.1).
- **Signo de V frente a ln V.**
  - Con un ejemplo y ΔS = 0 coinciden siempre.
  - Con ΔS ≠ 0, o con varios ejemplos, pueden discrepar en los dos sentidos: 18–23 % con 4 ejemplos al azar.
- **En G7:** ver la tabla del §1.3. Depende de la trayectoria: V restaura en promedio en los estados de P.
- **Formulación permitida.**
  - "La regla de V incluye un término proporcional al cambio medio de energía. En el armónico ese término repele cuando el maestro sube la energía y restaura cuando la baja. El logaritmo lo elimina. Eliminarlo no basta para concentrar: lo que queda debe restaurar en los estados que visita la regla."
  - No escribir que el logaritmo es necesario, ni que V siempre repele, ni que basta con quitar el término de energía (la regla P de G7 no lo tiene y concentra el 21 %; v2.1).

### M6. Fluctuaciones: condición exacta de deriva media [D, N]

- ln V restaura en media si y solo si E[h(x_t)] > E[h(x_s)], con h creciente y convexa.
- Con E[Δx] = 0, decide qué estado está más disperso (orden convexo), no E[Δc²]. Contraejemplos exactos (m = 2):
  - (a) +0,56 y (b) −0,56, con los mismos momentos de Δc;
  - (c) 0, con E[Δc²] cuatro veces mayor.
  - CG obtiene lo mismo con ±0,3: +0,0026, −0,0026 y 0.
- La fórmula de segundo orden de la v1 (§3.3) solo vale en el caso (a).
- La "clase atractora" de G5 se calculó en un solo escenario: c libre = 0, c con maestro = ±0,7, S_t = 1,5, S_s = 1 [R].
- El reparto A₁ + A₂ depende de la referencia.
  - En G7, P (solo A₁) dio 0/120 y concentró solo el 21 %, con coeficiente medio negativo en sus propios estados (v2.1, §1.5).
  - R (solo A₂) concentró el 95 % y dio 0/120.
  - Con la referencia del estado libre, el coeficiente de R es ≥ 0 en todo estado: κ_R = (|k|²/cosh²u)·⟨(c_t − c_s)²/[(1 + rc_s)²(1 + rc_t)]⟩ [D, N] (v2.1).

### M7. Ruido multiplicativo [D, N]

- Como r′(L\*) = 0 para todo estado, el armónico es punto fijo en cada sorteo. Multiplicadores con media cero ya concentran (exponente ≈ −Var(15κ)/2; con 1 ± 0,1, −0,005 por paso).
- **Juguete** (una cuerda, sin red):
  - 11–64 % a < 0,01 λ sin deriva media (al azar, 4 %);
  - una deriva repulsiva de 0,05 lo suprime (0,4 %);
  - una de 0,01 no (39 %).
- En los estados de ln V de F, E ln|μ| = −0,33 frente a −0,010 de la parte de ruido. Domina la deriva media [N, PH, C]: usa la distribución entre cuerdas como aproximación de la distribución en el tiempo.
- **Consecuencia.** La fracción a < 0,01 λ no distingue entre rectificación, deriva de la tarea y ruido multiplicativo. La concentración con objetivos aleatorios no demuestra por sí sola la rectificación.

### M8. Lo que la regla no es [D, R]

- **No es un gradiente** de la energía de la red ni de la pérdida.
  - La dinámica no es un flujo gradiente.
  - G10/C12: coseno con el gradiente exacto ≤ 0,04 y acuerdo de signo del 49–54 %.
  - En el armónico, la energía de la red ni siquiera es estacionaria respecto a L (§1.2).
- **Simulación frente a sistema físico.**
  - La derivada a extremos congelados se calcula con tablas del modelo. En la v1, el sondeo mecánico con extremos libres dio 9/24, y los observables alternativos (lagrangiano instantáneo, presión de radiación) 0/24. Son exploratorios [R].
  - Con extremos vivos, la señal en el armónico ya no se anula (§1.2, indicativo).
  - Las dos ramas desde el mismo estado son una réplica que un sistema físico no tiene.

## 3. Afirmaciones que siguen dependiendo de condiciones no verificadas

| Afirmación | Condición | Estado |
|---|---|---|
| κ con respuesta de la red = κ congelado | Estado continuo en L para cada sorteo; compuerta y parada sin cambio en L\* | Verificado en 1 158 cuerdas de F (pasos 99 y 199). No en otras trayectorias ni pasos |
| Estabilidad de cada cuerda a lo largo del entrenamiento | E ln\|μ\| < 0 a lo largo del tiempo | Solo demostrado para μ independientes; en G7 solo hay 2 instantes por cuerda (§1.3) |
| "Domina la deriva media" (M7) | La distribución entre cuerdas representa la distribución en el tiempo | No verificado |
| Diferencia de concentración V frente a ln V en el continuo | Más de una semilla | V y P constante: solo semilla 42 |
| Saltos de frecuencia en el continuo | Más de una tanda | Una tanda de 24 (G1) |
| Validez fuera del régimen lineal | Amplitud pequeña | A = 0,1 ya invierte signos en picos de resonancia (v1) |
| Medida física de la derivada congelada | Sonda realizable | No demostrada |
| Red con 2 osciladores intermedios (C14) | Auditoría | No auditada |
| Desplazamiento de los mínimos de 003 en la red viva | Respuesta de la red | No calculado |
| Coeficiente de V en sus propios estados (v2.1) | Estados guardados de la trayectoria de V | No existen: los controles del continuo solo guardan resúmenes. Toda la evidencia sobre V es contrafactual (estados de otras reglas) |
| La concentración sigue al coeficiente propio (P3, v2.1) | Muestra sin sesgo y un criterio de estabilidad en el tiempo | Post hoc y transversal. En P solo se miden las cuerdas que ya están en un armónico. La media de ln\|μ\| no ordena bien P y L (−0,117 frente a −0,014) |

## 4. Cambios necesarios en el esquema

- **Abstract.** Quitar "fluctuation-induced" y "two mechanisms". Dar cifras del continuo con el número de semillas. Separar lo exacto de lo simulado.
- **1. Introducción.**
  - Antecedentes de C2: retardos adaptativos, enganche tipo PDH, ruido multiplicativo.
  - Pregunta retrospectiva (§1.5).
  - Caso de estudio exacto, no algoritmo.
- **2. Modelo y protocolo.**
  - Modelo principal: el continuo, con extremos congelados, régimen lineal y tablas.
  - En Métodos: la compuerta de 35°, el sorteo nuevo de estado en cada paso, las dos ramas desde el mismo estado.
- **3.1 Energía.** M1 con sus hipótesis.
- **3.2 Existencia.** M2.
  - Qué reglas tienen los armónicos como puntos fijos y cuáles no: 003, discreto, tablas (tabla del §1.1).
- **3.3 Estabilidad.**
  - Coeficientes de M3.
  - Distinción entre κ, μ y la estabilidad en el tiempo.
  - Derivada de la regla frente a derivada de la energía (§1.2).
- **3.4 Fluctuaciones.** M6 y M7, con contraejemplos.
- **3.5 Qué no es la regla.** M8.
- **4.1 Validación.** Continuo frente a discreto (G1: 91 → 116/120).
- **4.2 V frente a ln V.**
  - Concentración y XOR con semillas.
  - Robustez de V (G3, G5).
  - P constante.
  - Tabla de coeficientes por trayectoria (§1.3), con el caso P.
  - Coeficiente propio de cada regla de G7 frente a su concentración, y la regla P como prueba de que eliminar el término de energía no basta (§1.5, v2.1).
- **4.3 Controles.**
  - Objetivos aleatorios, BPTT.
  - Relajación con uno y varios patrones, explicada con c_crit.
  - La relajación de V y la de ln V tienen el mismo signo local.
- **4.4 Saltos de frecuencia.**
  - Cifras del continuo de G1: subida 24/24; bajada 10/24 (C2 10/24), con el 94 % de las cuerdas concentradas.
  - Las de la cadena discreta, como comparación.
- **5. Discusión.** Separar [D], [N] e [I]. Remitir al artículo 2 lo que limita las conclusiones (§5).

## 5. Contradicciones con resultados posteriores

| # | Afirmación (v1 o propuesta) | Resultado posterior | Qué hacer |
|---|---|---|---|
| 1 | "P′ ≠ 0 en L\*" (v1 §3.4) | Falso: P′ = R′ = 0 exactos. V falla por estabilidad | Corregir y añadir una fe de erratas a la v1 |
| 2 | "Dos mecanismos" (v1) | El reparto depende de la referencia; P y R de G7: 0/120 | Eliminar; usar κ_lnV exacto |
| 3 | "El segundo momento estabiliza en todo m" (v1 §3.3) | Condicional: contraejemplo (b) de M6 | Condición de dispersión |
| 4 | "La organización armónica es propiedad de ln V" (v1 §4.1) | También concentran S (99,3 %), R (95,2 %), L (64,6 %) y P constante. La regla P de G7, también sin término de energía, solo el 21 % | "Aparece cuando el coeficiente de la regla restaura en los estados que visita; la más fuerte con S y ln V" (corregido en la v2.1) |
| 5 | "El logaritmo" como causa | S, sin logaritmo: 116/120 | "Suficiente, no necesario" |
| 6 | "V repele los armónicos" (versión 1 de C15, en promedio) | En los estados de P, V restaura (80 %) | Condicionar al signo de ⟨ΔV⟩ (§1.3) |
| 7 | Explicar XOR por la estabilidad | G8: el tamaño del paso pesa más que la dirección. C13: afinación. 15κ medio de ln V 26–46 veces el de L | No atribuir el aprendizaje a la estabilidad |
| 8 | Cuantización como indicio de aprendizaje | Objetivos aleatorios; R; salto descendente en el continuo (10/24 con el 94 % concentrado) | Mantener los controles |
| 9 | "ln V permite resolver XOR" | BPTT sin cuantizar; 2 osciladores intermedios: 0/120 (C14, no auditado) | Restringir a H = 16 |
| 10 | Alineación con el gradiente | G10: casi ortogonal | Nada de "aproximación del gradiente" |
| 11 | 91/120 (v1) | Cadena discreta; continuo 116/120 (G1) y 119/120 (G7) | Usar el continuo |
| 12 | Saltos de frecuencia (v1, Tabla III) | Discreto. Continuo (G1): subida A 24/24; bajada A 10/24, C2 10/24; una tanda | Dar las del continuo y su límite |

## 6. Separación de los dos artículos

Es legítima si se cumplen cinco condiciones:
1. **Preguntas distintas.** Artículo 1: estabilidad en el armónico (§1.5). Artículo 2: qué parte de la normalización explica el aprendizaje.
2. **El artículo 1 no explica la diferencia de aprendizaje** (0/24 frente a 116/120) y lo dice.
3. **Declarar en el artículo 1, con una frase y una cifra cada una, las filas 4–10 del §5.**
4. **No contar dos veces las mismas simulaciones.** G7 aparece como un único conjunto de datos.
5. **Mismo modelo y versión del código.** Referencias cruzadas y fe de erratas de la v1.

La aportación del artículo 1 es un caso de estudio exacto: puntos fijos comunes, coeficientes cerrados, el término de energía con su signo, por qué eliminarlo no basta, y la disociación entre cuantización y aprendizaje. La novedad es modesta (C2: PIVOT) y suficiente para una nota técnica.

## 7. Resumen de las comprobaciones

| Comprobación | Resultado |
|---|---|
| Energía cerrada frente a cuadratura | error ≤ 2,6·10⁻¹⁴ |
| P′, R′, r′ en k_r L = mπ (50 dígitos) | ≤ 5·10⁻⁵⁰; en la λ nominal, r′ = 4,7·10⁻⁴ |
| Fórmulas de r\*, r″, P″/P, R″, c_crit, Λ, Γ y de κ | error ≤ 4·10⁻¹⁷ |
| Derivada de la regla con y sin respuesta del estado, juguete / redes de G7 | 7·10⁻⁵⁰ / ≤ 1,6·10⁻⁵ |
| Derivada total de la energía en el armónico, juguete / G7 | 0,087 / mediana 0,05–0,06 por unidad de longitud (no se anula) |
| Reproducción de estados de G7 con el sorteo regenerado | ≤ 5,2·10⁻¹⁴; compuerta idéntica 10/10 |
| Relajación: mismo signo con V y ln V (un estado) | 200 000 de 200 000 por cada m |
| Mínimos de V/L (003) frente a G4 | coinciden tras pasar de mπ/k_r a mλ/2 nominal |
| Contraejemplos de CG | reproducidos al dígito |
| Selección de CG en G7 (5 trayectorias) | cifras idénticas a las suyas |
| signo(κ_V) = −signo(⟨ΔV⟩), cuerda a cuerda | 95,5–97,3 % |
| Saltos de G1 desde las notas por red | coinciden con el informe de G1 |
| Rectificación: (a), (b), (c) | +0,56; −0,56; 0 |
| Ruido multiplicativo, juguete | 11–64 % a < 0,01 λ sin deriva (al azar, 4 %) |
| (v2.1) Señal guardada de cada regla de G7 frente a su fórmula | signo correcto en el 100 % de las cuerdas a ≥ 10⁻⁵ λ del armónico; error relativo mediano 1·10⁻⁴–2·10⁻². Más cerca domina el desfase de las tablas |
| (v2.1) κ_P + κ_R = κ_F y κ_R ≥ 0, cuerda a cuerda | se cumplen en todas |
| (v2.1) Coeficiente propio medio frente a concentración, 5 reglas de G7 | orden compatible a grandes rasgos; P: 15κ = −0,092 y 21 % |
| (v2.1) Cifras de V y P constante en los controles del continuo | V: 19,6–33,3 % a < 0,01 λ (la v2 decía 20–34 %). "P constante, S = 1" es la misma señal que L de G7 |

## 8. Errores propios y límites

**Errores propios.**
- **Versión 2 de C15** (corregidos en la 2.1; §10).
  - Formulé P3 como "las reglas sin término de energía concentran". Lo comprobé con tres reglas que concentran (ln V, S, P constante) y no miré P ni L de G7, que tampoco tienen ese término. P concentra el 21 %.
  - Por lo mismo, escribí en el §1.5 que "lo decisivo es si queda o no el término de energía", y en la fila 4 del §5, "propia de las reglas sin término de energía".
  - Di "20–34 %" para V; las fuentes dan 19,6–33,3 %.
- **Versión 1 de C15.**
  - Afirmé que el salto descendente no se había estudiado en el continuo. No leí la parte B de G1.
  - Escribí "derivada total = derivada congelada" sin decir que se refería a la pendiente de la regla, no a la energía.
  - Llamé "multiplicador" a 15κ, que es el coeficiente; el multiplicador es 1 − 15κ.
  - Presenté Γ_m como una razón entre términos.
  - Usé "relajación" sin distinguir la de 003.
  - Generalicé "V repele en promedio" a partir de tres trayectorias, sin mirar P.
  - Dos citas imprecisas de la v1: el 66,7 % de la cuerda 2D es el acuerdo global; el 0/24 corresponde a observables alternativos, no a la sonda con extremos libres.
- **Anteriores.** El "P′ ≠ 0" de la v1 y "el segundo momento estabiliza en todo m" son míos.

**Límites.**
- Las cifras [R] las he comprobado en su fuente, pero no las he recalculado.
- El análisis en el mismo estado es post hoc y transversal (§1.3).
- La prueba de la sección J solo cubre la trayectoria F en los pasos 99 y 199.
- El coeficiente propio de cada regla (v2.1) se mide solo en las cuerdas que ya están en un armónico. Para P, que concentra poco, es una muestra sesgada.
- El juguete es de una cuerda, con ruido independiente de L.
- No he comprobado el modelo discreto, la cuerda no lineal 2D ni la red viva de 003.

## 9. Registro de cambios respecto a la versión 1

| Sección de la v1 | Qué decía | Qué dice ahora | Motivo |
|---|---|---|---|
| §0.1, M2 | Los armónicos son puntos fijos de "relajación, contraste de V, de ln V y lineal" | Tabla de cuatro familias; 003 excluida; discreto y tablas, aparte (§1.1) | CG, punto 1 |
| §2 (3.3), M3 | "En el armónico, la derivada total coincide con la congelada" | Exacto para la pendiente de la regla, con condiciones; falso para la energía; comprobado en G7 (§1.2) | CG, punto 2 |
| §0.2, §1.3, M5 | "Multiplicador local repulsivo para V y restaurador para ln V" | Coeficiente κ, multiplicador μ = 1 − 15κ y estabilidad en el tiempo, por separado; tabla por trayectoria con el caso P (§1.3) | CG, punto 3, y su auditoría |
| §1.3 | "El término de energía es Γ_m veces más sensible" | Γ_m compara coeficientes; la razón entre términos es 9–11 en G7 | Auditoría de CG |
| §2 (4.4), §4 fila 11 | "En el continuo solo existe el salto ascendente" | Bajada en el continuo: A 10/24, C2 10/24 (G1) | CG, punto 4 (error mío) |
| §1 | Crítica del título y la hipótesis de la propuesta original | Crítica del planteamiento revisado de CG e hipótesis refutable con tres predicciones (§1.5) | CG, punto 5 |
| §3 | Registro M1–M8 | Actualizado: M2 (003, discreto), M3 (κ, μ, Γ), M4 (003), M5 (trayectoria P), M8 (extremos vivos) | Puntos 1–3 |
| — | — | Nuevo §3: afirmaciones con condiciones no verificadas | Entregable de CG |
| M1, M8 | Cuerda 2D "66,7 % cerca de las resonancias"; "sondas con extremos libres 9/24 y 0/24" | 66,7 % en conjunto; 9/24 la sonda mecánica, 0/24 los observables alternativos | Revisión propia de las fuentes |
| Script | Secciones A–I | Añade D (energía), D2 (relajaciones y 003), E (contraejemplos de CG), I (tabla de signos, multiplicadores, dos pasos, por semilla, selección de CG), J (redes reales) y K (G1). Las 79 líneas de salida de la v1 se reproducen sin cambios | Puntos 1–4 |

## 10. Fe de erratas: cambios de la versión 2 a la 2.1

**Cómo se encontró.** Revisaba el planteamiento definitivo de CG, posterior a la v2. Su hipótesis atribuye la diferencia entre V y ln V a que el logaritmo elimina el término de energía. Para ponerla a prueba miré las cinco reglas de G7, ninguna de las cuales tiene ese término. El G7_REPORT ya daba la clave: la regla P concentra el 20,96 % de las cuerdas, con distancia media 0,145 λ, peor que V. Mi P3 de la v2 tenía el mismo fallo.

**Qué cambia.**

| Sección | Qué decía la v2 | Qué dice la v2.1 | Motivo |
|---|---|---|---|
| §1.5, P3 | "Las reglas sin término de energía (ln V, S, P constante) concentran las longitudes y V no" | La concentración de cada regla sigue al signo de su coeficiente medio en sus propios estados, tenga o no término de energía | La regla P de G7 no tiene término de energía y concentra el 21 % (error mío) |
| §1.5, hipótesis | Una parte: el término de energía decide el signo de κ_V | Dos partes: además, eliminarlo no basta | Lo mismo |
| §1.5, título | "Lo decisivo es si queda o no el término de energía" | El logaritmo hace dos cosas. La primera explica el fallo de V; no basta para explicar el éxito de ln V | Lo mismo |
| §1.5, estado de P3 | "V: 20–34 % según el control" | 19,6–33,3 % | Redondeo mal hecho. Comprobado en `CONTINUUM_CONTROLS.md` y `CONTINUUM_MECHANISM_CONTROLS.md` |
| §5, fila 4 | "Propia de las reglas sin término de energía; la más fuerte con ln V" | "Aparece cuando el coeficiente de la regla restaura en los estados que visita; la más fuerte con S y ln V" | La regla P de G7 |
| §0, §3, M5, M6, §4, §6, §7, §8 | — | Añadidos que reflejan lo anterior. Se añade también que no hay estados guardados de la trayectoria de V | — |
| Scripts | `c15_math_check.py` | Sin cambios; su salida es la misma. Nuevo `c15b_own_rule_kappa.py` con su salida | Comprobación de la P3 corregida |

**Qué no cambia.**
- Los resultados exactos (M1–M3).
- P1 y P2, y todas las cifras de los §1.1–1.4.
- El veredicto: CORREGIR ANTES DE REDACTAR.

**Comprobación nueva.** `c15b_own_rule_kappa.py` lee los estados guardados de G7 y `G7_results.json`, sin entrenar.
- Calcula el coeficiente de cada regla en los estados que ella misma visitó, con las dos selecciones (la de CG y la mía).
- Antes, comprueba que las fórmulas reproducen la señal guardada de cada regla.
- También he leído el código de la ablación "P constante" (`observable_ablation.py`, rama `experiment/continuous-string-comparison`):
  - "P constante, conservando S" es la regla de V sin el término de energía, dividida por P.
  - "P constante, S = 1" es la misma señal que L de G7.
