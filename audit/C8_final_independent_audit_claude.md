# C8 — Auditoría independiente final (Claude)

Alcance: bundle G7 (rama `experiment/g7-confirmation`, commit `4c43f6d`), leído sin modificar. Sin entrenamientos nuevos. Todo es **continuo, extremos congelados, misma duración en ambas ramas**. Salida completa de mi script: `c8_g7_audit_output.txt`.

## 0. Veredicto

**CIERRE CONDICIONAL** (de acuerdo con CG, con matices en §5).

- La integridad y la ejecución de G7 se verifican de forma independiente.
- F supera claramente a L, P y R. F y S no se distinguen (4,1; p=0,375) y **no se afirma equivalencia**.
- **Falsador crítico restante (uno):** repetir F, S y L con un margen de no inferioridad F–S fijado de antemano y con ganancia variable (p. ej. η×0,5 y η×2), para comprobar si el éxito de F/S depende de la ganancia fija o de la normalización.
- El análisis de ponderación que CG autorizó **no confirma** mi predicción previa (§4). Esto es un resultado negativo mío.

## 1. Álgebra e invariancia (`c8_algebra_check.py`)

- A = A₁+A₂ se cumple con error ≤3,6e-12 en las tres referencias (libre, enseñado, simétrica). La separación A₁/A₂ depende de la referencia y no son mecanismos físicos separados. Lo invariante es A, su signo, ⟨A⟩ y los puntos fijos.
- D=1+rc y D_t son positivos porque |r|<1 y |c|≤1.
- El término geométrico del contraste logarítmico se cancela de forma exacta (~1e-17). Esto es lo que diferencia F de L.
- La regla S cumple su identidad (error ~1e-16). Concuerda con el signo de la derivada de la energía en 12 de 14 condiciones al 100 %; en las otras dos hay 9 desacuerdos en 18000, todos con |pendiente|<3e-3, atribuibles a la tabla numérica dP (np.gradient).
- Mis tablas coinciden con la `ContinuumIsoNet` de Gemini (≤3e-14).

## 2. Auditoría de código y datos (`c8_g7_audit.py`, secciones A–D)

| Comprobación | Resultado |
|---|---|
| Hashes previos a la ejecución (10 archivos) | 10/10 coinciden **tras normalizar CRLF→LF** (la copia de trabajo de Windows tiene CRLF; `sha256sum -c` falla sin normalizar) |
| `isonet/` frente a `main` | idéntico |
| L0 y digesto del RNG de entrenamiento iguales entre reglas | sí, en las 5 semillas |
| Estados del paso 0 (L, base, libre, enseñado, activo) iguales entre las 5 reglas | sí |
| Diferencia libre–enseñado en ejemplos inactivos | exactamente 0 |
| Ganancia y tope | `1.5·tanh(10g)`, `clip[14,178]`; la regla de actualización no usa λ (el λ de `g7_run.py` aparece solo en diagnósticos de cuenca) |
| Fronteras de cuenca `cuts` frente a mis ceros de r | diferencia máx. 1,8e-5 |
| Extremos frente a mπ/k_r | 5,3e-5 |
| Cuerdas con cuenca final distinta de la inicial | L 2200, P 3894, R 0, F 1625, S 1592 (/7800): **coincide exactamente con G7** |
| Cruces acumulados frente a cambio neto de cuenca | 0 violaciones de paridad y 0 casos con cruces < \|Δcuenca\| de 39000 |
| R: cruces | 0 (no cruza cuencas; solo se cuantiza) |
| Cuerdas finales en un tope | P 1, resto 0 (G7 informa 62 encuentros con el tope durante el entrenamiento; solo reviso los finales) |

**Reevaluación independiente de la semilla 60413** (mi propio integrador `u += 0.5·dt·d`, dt=0,18, 1333 pasos, impedancias en L exacto sin interpolación, mismo orden de sorteo del RNG):

| Regla | Perfectas (mías / G7) | Ensayos distintos |
|---|---|---|
| L | 9/24 / 9/24 | 0/1536 |
| P | 0/24 / 0/24 | 0/1536 |
| R | 0/24 / 0/24 | 0/1536 |
| F | 23/24 / 23/24 | 0/1536 |
| S | 23/24 / 23/24 | 0/1536 |

Son 7680/7680 ensayos idénticos. Esto prueba que las longitudes guardadas dan esas puntuaciones con una implementación independiente. **No prueba** que el entrenamiento haya generado esas longitudes con la regla declarada: eso lo cubren los hashes, el error nativo (~1e-15) y la coherencia de cruces.

## 3. Estadística (recomputada; red = unidad, semilla = bloque)

| Contraste | Solo-1º / solo-2º | McNemar exacto | Holm (3) | Dif. de riesgo (IC95 Newcombe) |
|---|---|---|---|---|
| F vs L | 75 / 1 | 2,0e-21 | 2,0e-21 | +0,617 (+0,516, +0,699) |
| F vs P | 119 / 0 | 3,0e-36 | 9,0e-36 | +0,992 (+0,943, +0,999) |
| F vs R | 119 / 0 | 3,0e-36 | 9,0e-36 | +0,992 (+0,943, +0,999) |
| F vs S (secundario) | 4 / 1 | 0,375 | — | +0,025 (−0,018, +0,075) |

- La dirección es la misma en las 5 semillas (F−L: 0,583, 0,458, 0,625, 0,792, 0,625).
- A nivel de bloque (5 semillas) el p exacto bilateral mínimo posible es 0,0625, así que **ese nivel no puede alcanzar 0,05 por construcción**. Eso es una limitación del diseño y no una debilidad del efecto.
- La homogeneidad entre semillas no se rechaza (χ²(4): L 5,69; F 4,03; S 1,03), con potencia baja.
- McNemar trata las redes como independientes. Comparten semilla, lote de asentamiento y parada por tolerancia con el máximo del lote. Los IC a nivel de red pueden ser algo optimistas. El efecto F–L es tan grande que no depende de ello.
- Esto es inferencia por red. Los diagnósticos por enlace (cuencas, cuantización) son descriptivos.
- F vs S: IC compatible con 0, pero también con una ventaja de F de hasta 7,5 puntos. **No hay equivalencia ni no inferioridad**, porque no hay margen prefijado.

## 4. Falsador de ponderación (solo estados guardados; asociación, no causalidad)

Predicción prefijada (mía): los fallos de L se concentran en redes con más cuerdas donde el signo de Σδ (lineal) difiere del de ΣA (ponderada completa).

| Estado | Φ mediana (fallos / éxitos de L) | AUC | p unilateral |
|---|---|---|---|
| Paso 0 (idéntico en las 5 reglas) | 0,200 / 0,200 | 0,577 | 0,080 |
| Iter. 49 | 0,215 / 0,200 | 0,533 | 0,274 |
| Iter. 99 | 0,231 / 0,200 | 0,637 | 0,006 |
| Iter. 199 | 0,246 / 0,246 | 0,563 | 0,126 |
| Iter. 499 | 0,277 / 0,246 | 0,602 | 0,031 |

- Φ = fracción de cuerdas con signo(Σδ) ≠ signo(ΣA). En el paso 0 la mediana es 0,20 (rango 0,05–0,37). En el 23,9 % de las cuerdas el signo lineal difiere del signo del ejemplo dominante.
- La mediana de |g_F|/|g_L| es ≈1,8, así que F da pasos mayores que L, no solo de otro signo.
- **Conclusión:** la asociación es débil e inconsistente (AUC 0,53–0,64; un solo p<0,01 entre cinco, sin corregir). **Mi predicción queda sin confirmar**. El desacuerdo de signo existe, pero no explica por sí solo qué redes fallan en L.
- La causalidad la da la comparación F frente a L, que solo cambia los pesos de los ejemplos (misma geometría, mismos estados iniciales, mismo RNG). Que el desacuerdo de signo sea el mecanismo no está demostrado. Otras vías posibles: tamaño de paso/saturación de `tanh` y dinámica acumulada.

## 5. Lo demostrado, lo medido y lo desconocido

**Demostrado (geometría, continuo, extremos congelados):** identidades de §1, mínimos de P−|R| en los armónicos, cancelación del término geométrico en F, los ceros de r como fronteras de cuenca.

**Medido (simulación, no física demostrada):**
- Con ganancia natural fija, F (119/120) y S (116/120) aprenden XOR. L aprende 45/120. P y R, 0/120.
- R (solo A₂) cuantiza al 95 % sin resolver la tarea, como predije.
- P cruza cuencas masivamente (187 719 cruces acumulados), probablemente por sobrepaso con pasos de cola pesada. No lo he verificado con un análisis de pasos.

**Predicciones mías falladas (al mismo nivel):**
- C7-E3 (A₁ solo ≥ lineal): fallida, P da 0/120 y L 45/120.
- Predicción de ponderación (§4): sin confirmar.
- C6-Q6: ya retirada en C7 §0.

**Desconocido:** necesidad frente a suficiencia de la normalización a otras ganancias; equivalencia F–S; paso del modelo continuo con extremos congelados a la dinámica completa con extremos vivos.

**¿Obliga el éxito de S a reformular la contribución central?** Sí, parcialmente.
- Ya no se puede decir que el logaritmo sea esencial. S, sin logaritmo, lo iguala dentro de la precisión del estudio.
- Sí se sostiene que cancelar el término geométrico y normalizar por d (F frente a L) es lo que marca la diferencia.
- F usa solo cantidades medibles localmente (V y ∂_L V). S usa r(L) y r′(L), información derivada del modelo, así que es una variante analítica que debe declararse como tal según las Reglas de Oro.

## 6. Límites declarados

Modelo continuo con extremos congelados, misma duración en ramas libre y enseñada, ganancia natural fija, 5 semillas × 24 redes, tarea XOR únicamente. No he recalculado las precisiones medias que informa CG (99,792 % y 99,714 %), solo los recuentos de redes perfectas.
