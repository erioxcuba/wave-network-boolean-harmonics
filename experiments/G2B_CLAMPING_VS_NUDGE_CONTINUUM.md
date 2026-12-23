# Tarea G2b — Imposición directa (`clamp`) frente a empujón (`β`): comparación Discreto (`N = 100`) vs. Continuo

- **Rama experimental:** `experiment/g2-clamping-vs-nudge-continuum` (creada desde `origin/main` sin modificar `isonet/`, `manuscript/` ni `main`)
- **Script reproducible:** `experiments/g2_clamping_vs_nudge.py` (`python -m experiments.g2_clamping_vs_nudge`)
- **Datos completos e individuales (`192` redes):** `experiments/g2_clamping_vs_nudge_results.json` y `experiments/g2_clamping_vs_nudge_per_network.csv`
- **Entorno:** Python `3.12.4`, NumPy `2.0.0rc2`, `Windows-11-10.0.26300-SP0`; tiempo total `532.1 s`.

---

## 1. Protocolo y verificaciones previas

Se ejecutaron las **cuatro condiciones** (`β = 0.5`, `β = 2.0`, `β = 5.0` e imposición directa fija `u_out = ±1`) tanto en el modelo **continuo** validado (`ContinuumIsoNet`, forma cerrada idéntica a `origin/experiment/continuous-string-comparison:experiments/continuum_comparison.py`) como en el modelo **discreto** original (`IsoNet`, $N = 100$), conservando exactamente el protocolo:

- $B = 24$ redes emparejadas, semilla `42`, $L_0 \sim \mathcal{U}(36, 74)$ y el mismo estado de generador aleatorio post-$L_0$ (idénticas perturbaciones `mistune = 0.05` y fases iniciales `u0` en los `500` pasos).
- Grosor fijo `0.020`, `eta = 1.5`, límites `[14, 178]`, contraste de igual duración (`base = 140 s` con `tol = 1e-4`; ramas `alone` y `taught` = `55.0 s`, `306` pasos, `tol = 0.0`, `dt = 0.18`).
- Compuerta angular de `35°` en las 4 condiciones.
- Imposición directa (`clamp`) implementada como condición de contorno fija (`u[..., -1] = ±1 + 0j` y `du[..., -1]/dt = 0` durante toda la rama supervisada únicamente donde el error supera `35°`), **no** como un $\beta$ grande.
- Evaluación estricta: `16` arranques aleatorios × `4` patrones XOR (`64` ensayos/red, `seed = 99`, `240 s`, umbral `45°`).

### Comprobaciones de validez y reproducibilidad
- **Cuadratura de Gauss–Legendre (128 nodos) frente a la forma cerrada continua:** error relativo máximo `6.67e-15` en $P(L)$ y `7.71e-15` en $R(L)$.
- **Reproducibilidad exacta (`seed = 42`, `β = 2.0`):**
  - Continuo: **`22/24`** (`acc = 0.9922`, `< 0.01λ = 98.78%`) — reproduce exactamente los `22/24` previos de CG.
  - Discreto: **`18/24`** (`acc = 0.9518`, `< 0.01λ = 99.04%`) — reproduce exactamente los `18/24` previos de G2 y de CG.
- **Armónicos propios con pérdidas ($r'(L) = 0$):** $\lambda_{\text{nom}} = 36.6669$, $\lambda_{\text{eff}} = 2\pi/\operatorname{Re} q = 36.6500$. Corrimientos respecto a $m\lambda_{\text{nom}}/2$ ($m = 1\dots 5$):
  - Discreto ($N=100$): `−0.00025λ`, `−0.00062λ`, `−0.00124λ`, `−0.00223λ`, `−0.00370λ`.
  - Continuo: `−0.00023λ`, `−0.00046λ`, `−0.00069λ`, `−0.00092λ`, `−0.00115λ`.
- **Igualdad de ramas con maestro apagado (`ok == True`):** diferencia máxima exacta **`0.00e+00`** tanto en el estado `u` como en `∂(ln V)/∂L` en **las 8 ejecuciones** (2 modelos × 4 condiciones). Error de `clamp` respecto a `±1`: **`0.00e+00`**; pasos no finitos: **`0`**.

---

## 2. Comparación directa: Discreto (`N = 100`) vs. Continuo (4 condiciones emparejadas)

Línea base inicial $L_0$ antes de entrenar: distancia nominal `0.11939λ` (propia con pérdidas: `0.11900λ` discreto / `0.11927λ` continuo), cuerdas a `< 0.01λ`: **`5.58%`**.

| Modelo | Condición | XOR perfecto | Exactitud media ± DE | Dist. nominal ($\bar{d}_{\text{nom}}$) | Dist. propia con pérdidas ($\bar{d}_{\text{own}}$) | `< 0.01λ` (nom / propia) | Tasa interv. (media / últ. 100) | Dif. maestro OFF (`u` / `∂ ln V`) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| **Continuo** | `β = 0.5` | **22/24** (`91.7%`) | `0.9792 ± 0.0691` | `0.00280λ` | `0.00215λ` | `97.56%` / `97.56%` | `38.8%` / `26.0%` | `0.0` / `0.0` |
| **Continuo** | `β = 2.0` *(ref.)* | **22/24** (`91.7%`) | `0.9922 ± 0.0344` | `0.00166λ` | `0.00099λ` | `98.78%` / `98.72%` | `32.9%` / `22.5%` | `0.0` / `0.0` |
| **Continuo** | `β = 5.0` | **24/24** (`100.0%`) | `1.0000 ± 0.0000` | `0.00134λ` | `0.00066λ` | `98.85%` / `98.85%` | `32.7%` / `23.2%` | `0.0` / `0.0` |
| **Continuo** | `clamp` (`u_out = ±1`) | **24/24** (`100.0%`) | `1.0000 ± 0.0000` | `0.00163λ` | `0.00096λ` | `99.04%` / `99.10%` | `32.0%` / `23.4%` | `0.0` / `0.0` |
| **Discreto** | `β = 0.5` | **17/24** (`70.8%`) | `0.9590 ± 0.0787` | `0.00205λ` | `0.00076λ` | `99.17%` / `99.17%` | `44.7%` / `34.0%` | `0.0` / `0.0` |
| **Discreto** | `β = 2.0` *(ref.)* | **18/24** (`75.0%`) | `0.9518 ± 0.0873` | `0.00223λ` | `0.00093λ` | `99.04%` / `99.04%` | `40.8%` / `33.5%` | `0.0` / `0.0` |
| **Discreto** | `β = 5.0` | **20/24** (`83.3%`) | `0.9759 ± 0.0618` | `0.00190λ` | `0.00060λ` | `99.49%` / `99.49%` | `39.5%` / `33.1%` | `0.0` / `0.0` |
| **Discreto** | `clamp` (`u_out = ±1`) | **22/24** (`91.7%`) | `0.9837 ± 0.0562` | `0.00238λ` | `0.00108λ` | `98.72%` / `98.78%` | `39.8%` / `33.6%` | `0.0` / `0.0` |

*Nota sobre distancias:* al medir respecto a los armónicos propios con pérdidas ($r'(L) = 0$), $\bar{d}_{\text{own}}$ cae sistemáticamente frente a $\bar{d}_{\text{nom}}$ en las **8 condiciones** (por ejemplo, en `β = 2.0`: de `0.00166λ` a `0.00099λ` en el continuo, y de `0.00223λ` a `0.00093λ` en el discreto), coherente con el corrimiento exacto analizado en C1. En todas las condiciones la fracción de cuerdas en los límites `[14, 178]` fue `0.0%`.

---

## 3. Pruebas exactas de McNemar (bilaterales)

### Contraste principal: `β = 2.0` frente a imposición directa (`clamp`)

| Modelo | Ambas OK | Solo `β = 2.0` (redes) | Solo `clamp` (redes) | Ambas fallan | McNemar exacto $p$ (bilateral) |
|---|---:|---|---|---:|---:|
| **Continuo** | `22` | `0` (`[]`) | `2` (`#9, #14`) | `0` | **`0.5000`** |
| **Discreto (`N = 100`)** | `16` | `2` (`#14, #17`) | `6` (`#0, #1, #4, #5, #18, #20`) | `0` | **`0.2891`** |

### Contraste emparejado Discreto vs. Continuo por condición (informativo, 1 semilla)

| Condición | Ambas OK | Solo discreto (redes) | Solo continuo (redes) | Ambas fallan | McNemar exacto $p$ (bilateral) |
|---|---:|---|---|---:|---:|
| `β = 0.5` | `16` | `1` (`#14`) | `6` (`#1, #15, #18, #19, #20, #22`) | `1` | `0.1250` |
| `β = 2.0` | `16` | `2` (`#9, #14`) | `6` (`#0, #1, #4, #5, #18, #20`) | `0` | `0.2891` |
| `β = 5.0` | `20` | `0` (`[]`) | `4` (`#1, #8, #16, #21`) | `0` | `0.1250` |
| `clamp` | `22` | `0` (`[]`) | `2` (`#14, #17`) | `0` | `0.5000` |

---

## 4. Respuesta a la pregunta científica, resultados negativos y límites

### Respuesta a la pregunta científica
**Sí.** La cuantización armónica de las longitudes se conserva de forma robusta tanto al variar la intensidad del empujón ($\beta \in \{0.5, 2.0, 5.0\}$) como al sustituir el empujón por imposición directa rígida (`u_out = ±1`), **independientemente de la discretización espacial de la cuerda** (`N = 100` vs. continuo exacto). En las 8 ejecuciones, entre el **`97.56%` y el `99.49%`** de las cuerdas convergen a menos de `0.01λ` de un armónico (frente al `5.58%` inicial), con distancia media a los armónicos propios con pérdidas de **`0.00060λ–0.00215λ`**.

### Resultados negativos, cautelas y alcance
1. **Sin diferencia estadísticamente significativa entre `β = 2.0` y `clamp` en esta semilla:** ni en el modelo continuo (`22/24` vs. `24/24`, $p = 0.5000$) ni en el discreto (`18/24` vs. `22/24`, $p = 0.2891$) la diferencia en tasa de éxito XOR alcanza significación con $B = 24$ y una sola semilla (`42`). Por ello, no se justifica afirmar superioridad funcional de `clamp` ni sustituir el protocolo original.
2. **Empujón débil (`β = 0.5`) en el continuo:** aunque también logra `22/24` redes perfectas, produce la mayor distancia residual a los armónicos propios (`0.00215λ` frente a `0.00066λ–0.00099λ`), la menor fracción `< 0.01λ` (`97.56%`) y la mayor tasa de intervención del maestro (`38.8%`).
3. **Discordancias individuales en el discreto:** bajo el modelo discreto, `clamp` pierde dos redes (`#14`, `#17`) que `β = 2.0` resolvía al `100%`, confirmando que la imposición directa no domina uniformemente caso por caso.
4. **Tasa residual de intervención (`22.5%–26.0%` en el continuo, `33.1%–34.0%` en el discreto durante los últimos 100 pasos):** sigue presente incluso cuando las `24/24` redes resuelven XOR al `100%` en evaluación limpia, debido a `mistune = 0.05` y a la compuerta angular estricta de `35°` durante entrenamiento.
5. **Alcance deliberadamente acotado:** una sola semilla (`42`), una sola tarea (`XOR`), protocolo contrafactual de ramas de igual duración (`55 s`) y sin ampliación multi-semilla en esta fase.
