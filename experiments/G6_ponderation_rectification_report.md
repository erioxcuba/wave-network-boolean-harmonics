# Tarea G6 — Separación exacta de ponderación de primer orden ($A_1$) y rectificación no lineal ($A_2$)

- **Rama:** `experiment/g6-ponderation-rectification` (ramificada desde `main`; cero modificaciones en `isonet/`, `manuscript/` ni `main`).
- **Modelo:** `ContinuumIsoNet` ($\omega = 3.0$, $\lambda_{\text{nom}} = 36.6669$, $\lambda_{\text{damp}} = 36.6500$, grosor fijo $0.020$, $H = 16$, $65$ enlaces).
- **Entregables reproducibles:**
  - Script: `experiments/g6_ponderation_rectification_experiment.py`
  - Resultados completos (individuales y agregados): `experiments/g6_results.json`
  - Estados intermedios (`steps 0, 50, 100, 200, 500`, más máscara y objetivos aleatorios de Fase C): `experiments/g6_intermediate_states.npz`
  - Gráficas: `experiments/g6_figures/fig1_g6_summary_bars.png`, `fig2_g6_time_evolution.png`, `fig3_g6_conditional_delta.png`

---

## 1. Descomposición exacta y pregunta científica

Para cada cuerda con correlación libre $c_{\mathrm{alone}}$, correlación con maestro $c_{\mathrm{taught}}$, salto $\delta = c_{\mathrm{taught}} - c_{\mathrm{alone}}$ y denominador libre $D = 1 + r c_{\mathrm{alone}}$ (con $D_{\mathrm{taught}} = D + r\delta = 1 + r c_{\mathrm{taught}}$), la identidad algebraica exacta (sin truncamiento de Taylor) del contraste logarítmico es:

$$
\frac{c_{\mathrm{taught}}}{1 + r c_{\mathrm{taught}}} - \frac{c_{\mathrm{alone}}}{1 + r c_{\mathrm{alone}}}
= \underbrace{\frac{\delta}{D^2}}_{A_1}
+ \underbrace{\left(-\frac{r\,\delta^2}{D^2(D + r\delta)}\right)}_{A_2}
= \frac{\delta}{D(D + r\delta)}.
$$

Comparamos las cuatro reglas exactas:

- **G6-L (lineal):** $g = -r'\,\langle \delta \rangle$
- **G6-P (ponderación de 1er orden):** $g = -r'\,\langle A_1 \rangle$
- **G6-R (rectificación pura):** $g = -r'\,\langle A_2 \rangle$
- **G6-F (logarítmica completa = $\ln V$):** $g = -r'\,\langle A_1 + A_2 \rangle$

**Pregunta:** ¿existe una separación funcional limpia donde $A_1$ aporta el aprendizaje supervisado y $A_2$ aporta la organización armónica?

**Respuesta directa (piloto, semilla 42, $B=24$):** **No.** Los datos **refutan** una descomposición aditiva simple ("$A_1$ aprende, $A_2$ organiza"):

- **G6-P ($A_1$ sola) fracasa por completo** en aprendizaje **y** en organización (`0/24` XOR, exactitud `3.32 %`, distancia `0.14475 λ`, `20.76` cambios de paridad por enlace; con maestro aleatorio repele activamente hacia cuartos de onda: `0.17910 λ`, solo `0.4 %` bajo `0.01 λ`).
- **G6-R ($A_2$ sola) cuantiza ciegamente sin aprender nada** (`0/24` XOR, exactitud `34.11 %`, margen `-124.4°`, `0.03` cambios de paridad/enlace; bajo maestro aleatorio fija las cuerdas en su armónico inicial hasta `0.00008 λ`, `99.7 % < 0.01 λ`).
- **Solo su suma exacta G6-F ($A_1 + A_2$) resuelve XOR y organiza a la vez** (`22/24` con compuerta de `35°`, `99.22 %`, `0.00096 λ`; e incluso **`17/24` sin compuerta de error**, bajo máscara fija independiente $p = 0.35$, donde `G6-L` cae a `1/24`).

**Mecanismo encontrado:** $A_1$ y $A_2$ están **acoplados de forma fuertemente no aditiva (`0/24 + 0/24 = 22/24`)**. En los estados iniciales y bajo objetivos aleatorios, el maestro no produce $\mathbb{E}[\delta \mid c_{\mathrm{alone}}] = 0$, sino una **regresión a la media** clara ($\text{pendiente} \approx -0.19$ a $-0.38$). Al ponderar ese sesgo por $1/D^2$, $A_1$ convierte los armónicos ($D \to 0$) en **repulsores violentos** (`cos(G6-P, G6-R) = -0.9405` en $t=0$). El término $A_2$ **cancela exactamente la singularidad repulsiva $1/D^2$ de $A_1$** (reduciéndola a $1/[D(D+r\delta)]$) cuando una perturbación aleja el enlace del bloqueo armónico, mientras refuerza los movimientos que lo acercan. Esto permite que la parte sensible al signo de $A_1$ cambie paridades (`0.77–0.89` flips/enlace) y aprenda XOR sin expulsar las cuerdas de los armónicos.

---

## 2. Fase A — Verificación sin entrenamiento (sobre los estados guardados de G5)

Evaluamos las cuatro reglas y la descomposición del término geométrico de $V$ sobre las 10 instantáneas guardadas en G5 (`steps 0, 50, 100, 200, 500` de las trayectorias `lnV` y `V`, $B=24$, semilla 42).

### 2.1. Exactitud algebraica y control con maestro apagado
- `max |(G6-P + G6-R) - G6-F|` en los 10 estados de G5: **`1.39 × 10⁻¹⁶`** (precisión de máquina).
- `max |G6-F - isonet lnV|` en los 10 estados de G5: **`2.11 × 10⁻¹⁵`**.
- **Maestro apagado ($\beta = 0$):** diferencia máxima de estado `0.0`, `max |g| = 0.0` exacto en las cuatro reglas.
- Durante las 15 corridas de entrenamiento de Fases B y C: diferencia máxima en ejemplos silenciosos = **`0.0`**, cero valores no finitos (`nonfinite_detected = False`).

### 2.2. Magnitudes en $t = 0$ y ganancias constantes preregistradas (antes de entrenar)
Ninguna contribución tiene magnitud inicial despreciable, por lo que las ganancias constantes de calibración en $t=0$ (emparejando la mediana activa de `G6-F`) son moderadas (`0.86×` a `2.43×`):

| Regla | Mediana activa ($t=0$) | RMS activo ($t=0$) | Ganancia constante $\gamma_{\mathrm{med}}$ (empareja mediana a G6-F) | Ganancia $\gamma_{\mathrm{rms}}$ (referencia) |
|---|---:|---:|---:|---:|
| **G6-L** | `9.058e-3` | `2.771e-2` | **`2.428`** | `1.674` |
| **G6-P** | `2.548e-2` | `1.345e-1` | **`0.863`** | `0.345` |
| **G6-R** | `1.718e-2` | `1.187e-1` | **`1.280`** | `0.391` |
| **G6-F** | `2.199e-2` | `4.638e-2` | **`1.000`** | `1.000` |

### 2.3. Diagnóstico sobre la trayectoria `g5_lnV_traj`: antiparalelismo y cancelación $A_1 + A_2$

| Paso G5 | Mediana `G6-P` | Mediana `G6-R` | Ratio `R/P` (med / RMS) | `cos(P, R)` | Acuerdo signo `(P, R)` | Fuerza restauradora `G6-P` (`% rest.`) | Fuerza restauradora `G6-R` (`% rest.`) | Fuerza restauradora `G6-F` (`% rest.`) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `2.548e-2` | `1.718e-2` | `0.674 / 0.882` | **`-0.9405`** | `31.9 %` | **`-7.029e-2`** (`26.5 %`) | **`+7.067e-2`** (`100.0 %`) | `+3.752e-4` (`45.7 %`) |
| `50` | `8.255e-5` | `4.432e-5` | `0.537 / 0.746` | `-0.4710` | `59.1 %` | **`-2.208e-3`** (`60.9 %`) | **`+6.647e-3`** (`100.0 %`) | `+4.439e-3` (`73.3 %`) |
| `100` | `7.178e-9` | `2.361e-9` | `0.329 / 0.622` | `-0.3400` | `65.8 %` | **`-3.930e-4`** (`64.9 %`) | **`+2.776e-3`** (`100.0 %`) | `+2.383e-3` (`71.4 %`) |
| `200` | `3.383e-15` | `9.713e-16` | `0.287 / 0.471` | `-0.1193` | `55.1 %` | **`-1.879e-4`** (`44.7 %`) | **`+8.498e-4`** (`100.0 %`) | `+6.619e-4` (`46.7 %`) |
| `500` | `3.855e-17` | `3.763e-17` | `0.976 / 0.227` | `+0.5558` | `63.0 %` | `+2.780e-4` (`38.3 %`) | **`+3.516e-4`** (`100.0 %`) | `+6.296e-4` (`40.4 %`) |

> **Observación clave de Fase A:** En $t=0$, la norma RMS de `G6-P` (`0.1345`) y la de `G6-R` (`0.1187`) son casi **3 veces mayores** que la de su suma `G6-F` (`0.0464`), con `cos(G6-P, G6-R) = -0.9405`. Sus fuerzas medias cerca de los armónicos se cancelan casi exactamente en dos órdenes de magnitud (`-7.029e-2 + 7.067e-2 = +3.752e-4`). `G6-R` es `100.0 %` restauradora en todos los pasos, mientras que `G6-P` tiene fuerza media repulsiva hasta el paso `200` inclusive.

### 2.4. Descomposición exacta del término geométrico de $V$ en `g5_V_traj` ($\Delta S$ frente a $\Delta c$)

Siguiendo la indicación de CG, separamos el término geométrico completo $g_{\mathrm{geom}}^{(V)} = -P'\,C[S(1+rc)]$ en dos descomposiciones exactas (error máximo $\le 5.6 \times 10^{-17}$):
1. **Centrada (simétrica):** $-P'(1 + r\bar c)\,\Delta S$ (cambio de intensidad $\Delta S$) $+$ $-P'\,r\bar S\,\Delta c$ (cambio de correlación $\Delta c$).
2. **Aditiva:** $-P'\,C[S]$ (intensidad pura) $+$ $-P'\,r\,C[Sc]$ (producto intensidad-correlación).

| Paso G5 (`V`) | $V_{\mathrm{geom}}$ total (`% rest.`) | Centrada $\Delta S$ (`% rest.`, `|media|`) | Centrada $\Delta c$ (`% rest.`, `|media|`) | Aditiva $C[S]$ (`% rest.`) | Aditiva $r C[Sc]$ (`% rest.`) |
|---:|---:|---:|---:|---:|---:|
| `0` | `-4.579e-3` (`34.3 %`) | **`-3.005e-3`** (`31.7 %`, `2.50e-3`) | **`-1.574e-3`** (`45.3 %`, `5.78e-3`) | `-4.089e-3` (`28.8 %`) | `-4.897e-4` (`47.7 %`) |
| `50` | `-3.973e-4` (`48.2 %`) | **`-1.254e-3`** (`21.7 %`, `1.05e-3`) | **`+8.569e-4`** (`55.8 %`, `2.05e-3`) | `-1.492e-3` (`19.4 %`) | `+1.095e-3` (`56.0 %`) |
| `100` | `-5.923e-4` (`48.5 %`) | **`-1.767e-3`** (`14.2 %`, `1.02e-3`) | **`+1.174e-3`** (`59.9 %`, `1.72e-3`) | `-2.070e-3` (`14.1 %`) | `+1.477e-3` (`62.4 %`) |
| `200` | `-2.763e-4` (`50.5 %`) | **`-2.069e-3`** (`9.0 %`, `9.92e-4`) | **`+1.793e-3`** (`65.5 %`, `1.59e-3`) | `-2.476e-3` (`5.7 %`) | `+2.199e-3` (`66.8 %`) |
| `500` | `-1.294e-3` (`43.8 %`) | **`-3.619e-3`** (`8.4 %`, `1.40e-3`) | **`+2.325e-3`** (`65.1 %`, `1.95e-3`) | `-4.855e-3` (`7.5 %`) | `+3.561e-3` (`67.6 %`) |

**Conclusión sobre $V_{\mathrm{geom}}$:** CG tenía razón en pedir esta separación. En $t = 0$, **ambas** partes ($\Delta S$ y $\Delta c$) son repulsivas (`-3.01e-3` y `-1.57e-3`), y la parte $\Delta c$ tiene mayor magnitud media absoluta (`|media| = 5.78e-3` vs `2.50e-3`). En cambio, en `steps 50, 100, 200, 500`, la contribución de correlación $\Delta c$ se vuelve **restauradora** (`+8.57e-4` a `+2.33e-3`, `56–65 %` restauradora), mientras que la contribución de intensidad $\Delta S$ permanece **abrumadoramente repulsiva** (`91–92 %` repulsiva en los pasos `200–500`, `-2.07e-3` a `-3.62e-3`) y domina el signo neto de $V_{\mathrm{geom}}$ en todos los puntos de control.

---

## 3. Fase B — Entrenamiento XOR con maestro correcto (compuerta `35°`)

Protocolo exacto: modelo continuo, semilla `42`, $B=24$ redes emparejadas, `500` pasos, $H=16$, grosor `0.020`, $\beta=2.0$, ramas de igual duración, evaluación estricta con `16` arranques por patrón XOR (`seed=99`, umbral `45°`).

| Condición | Ganancia | Perfectas | Exactitud media | Error ang. mediano (margen a `45°`) | Tasa maestro | Dist. media a $r_{\mathrm{ext}}$ ($\lambda$) | `% < 0.01λ` | Paridad par | Flips/enlace | `sat ≥ 0.95` | `|A₂|/|A₁|` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **G6-L (nat)** | `1.000` | `6/24` | `77.08 %` | `48.8°` (`-3.8°`) | `64.8 %` | `0.02158` | `65.3 %` | `53.4 %` | `1.84` | `0.00 %` | `0.93` |
| **G6-P (nat)** | `1.000` | **`0/24`** | `3.32 %` | `106.0°` (`-61.0°`) | `92.5 %` | **`0.14475`** | `19.4 %` | `50.6 %` | **`20.76`** | `0.96 %` | `0.48` |
| **G6-R (nat)** | `1.000` | **`0/24`** | `34.11 %` | `169.4°` (`-124.4°`) | `73.7 %` | **`0.00121`** | `95.2 %` | `53.2 %` | **`0.03`** | `1.77 %` | `0.89` |
| **G6-F (nat)** | `1.000` | **`22/24`** | `99.22 %` | **`18.7°` (`+26.3°`)** | `32.9 %` | **`0.00096`** | **`98.7 %`** | `51.5 %` | `0.77` | `0.00 %` | `1.11` |
| **G6-L (cal)** | `2.428` | `9/24` | `81.32 %` | `46.3°` (`-1.3°`) | `56.9 %` | `0.01270` | `76.7 %` | `53.6 %` | `2.16` | `0.11 %` | `0.96` |
| **G6-P (cal)** | `0.863` | **`0/24`** | `1.95 %` | `115.9°` (`-70.9°`) | `93.1 %` | **`0.14627`** | `18.3 %` | `49.2 %` | **`18.79`** | `0.58 %` | `0.47` |
| **G6-R (cal)** | `1.280` | **`0/24`** | `34.38 %` | `173.0°` (`-128.0°`) | `73.8 %` | **`0.00170`** | `92.2 %` | `53.2 %` | **`0.03`** | `2.99 %` | `0.89` |
| **G6-F (cal)** | `1.000` | **`22/24`** | `99.22 %` | **`18.7°` (`+26.3°`)** | `32.9 %` | **`0.00096`** | **`98.7 %`** | `51.5 %` | `0.77` | `0.00 %` | `1.11` |

- Ninguna condición toca los límites físicos de longitud `[14, 178]` (`frac_hit_length_bounds = 0.00 %` y `frac_pinned_bounds = 0.0 %` en las 15 corridas).
- En `G6-F`, las 2 únicas redes no perfectas fueron la red `#9` (`98.44 %`) y la red `#14` (`82.81 %`).
- Calibrar las ganancias en $t=0$ mejora ligeramente a `G6-L` (`6/24 → 9/24`, `0.0216λ → 0.0127λ`), pero **no rescata ni a `G6-P` (`0/24`) ni a `G6-R` (`0/24`)**. El fracaso de ambas mitades no es un problema de escala.

---

## 4. Fase C — Separación entre objetivo y frecuencia de intervención (máscara fija independiente $p = 0.35$)

Para aislar el efecto del objetivo frente al efecto de la frecuencia de intervención (la compuerta de `35°` interviene en `32.9 %` de los pasos para `G6-F`, frente a `73.7–92.5 %` para `G6-R`/`G6-P`), aplicamos exactamente la **misma secuencia booleana prefijada de intervenciones** (`p = 0.35`, `seed = 777`, tasa realizada `35.1 %`, completamente independiente del error y del objetivo) tanto con **objetivos XOR correctos** como con **objetivos aleatorios** (`seed = 888`, uniformes en $\{\pm 1\}$ independientes de XOR).

| Régimen (máscara fija `35.1 %`) | Regla | Perfectas | Exactitud media | Error ang. mediano (margen) | Dist. media a $r_{\mathrm{ext}}$ ($\lambda$) | `% < 0.01λ` | Flips/enlace | $\mathbb{E}[\delta]$ | Pendiente $\delta$ vs $c_{\mathrm{al}}$ | Corr. $r(\delta, c_{\mathrm{al}})$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **XOR (máscara fija)** | **G6-L** | `1/24` | `45.51 %` | `68.8°` (`-23.8°`) | `0.04292` | `44.3 %` | `2.53` | `+0.0006` | `-0.056` | `-0.085` |
| **XOR (máscara fija)** | **G6-P** | **`0/24`** | `12.50 %` | `107.1°` (`-62.1°`) | **`0.15286`** | `9.8 %` | `14.34` | `+0.0012` | `-0.331` | `-0.385` |
| **XOR (máscara fija)** | **G6-R** | **`0/24`** | `34.57 %` | `173.9°` (`-128.9°`) | **`0.00041`** | `99.2 %` | `0.03` | `-0.0031` | `-0.235` | `-0.290` |
| **XOR (máscara fija)** | **G6-F** | **`17/24`** | **`94.53 %`** | **`29.3°` (`+15.7°`)** | **`0.00104`** | **`99.2 %`** | `0.89` | `-0.0074` | **`+0.041`** | **`+0.094`** |
| **Aleatorio (misma máscara)** | **G6-L** | `0/24` | `28.71 %` | `154.1°` (`-109.1°`) | `0.09685` | `24.9 %` | `5.55` | `-0.0013` | **`-0.326`** | **`-0.349`** |
| **Aleatorio (misma máscara)** | **G6-P** | `0/24` | `15.82 %` | `148.4°` (`-103.4°`) | **`0.17910`** | **`0.4 %`** | `17.48` | `+0.0015` | **`-0.376`** | **`-0.431`** |
| **Aleatorio (misma máscara)** | **G6-R** | `0/24` | `34.44 %` | `172.4°` (`-127.4°`) | **`0.00008`** | **`99.7 %`** | `0.03` | `+0.0024` | **`-0.213`** | **`-0.270`** |
| **Aleatorio (misma máscara)** | **G6-F** | `0/24` | `14.19 %` | `143.3°` (`-98.3°`) | **`0.02125`** | **`84.9 %`** | `2.40` | `+0.0025` | **`-0.191`** | **`-0.233`** |

### Hallazgos directos de Fase C

1. **La compuerta de `35°` NO es el origen del aprendizaje de `ln V`, aunque sí mejora su rendimiento:** sin ninguna compuerta de error (interviniendo ciegamente en `35.1 %` de los pasos incluso después de resolver la tarea), **`G6-F` sigue resolviendo `17/24` redes XOR (`94.53 %`, `99.2 % < 0.01λ`)**, mientras que **`G6-L` colapsa de `6/24` a `1/24` (`45.51 %`)**.
2. **Medición directa de $\mathbb{E}[\delta \mid c_{\mathrm{alone}}]$ (refuta la suposición de media condicional nula):** aunque la media *incondicional* $\mathbb{E}[\delta]$ es casi cero (`-0.0013` a `+0.0025`), la media *condicional* depende fuertemente de $c_{\mathrm{alone}}$:

| Régimen y regla | `[-1.0, -0.6)` | `[-0.6, -0.2)` | `[-0.2, +0.2]` | `(+0.2, +0.6]` | `(+0.6, +1.0]` |
|---|---:|---:|---:|---:|---:|
| **Aleatorio — G6-L** | `+0.277` | `+0.192` | `-0.006` | `-0.196` | `-0.255` |
| **Aleatorio — G6-P** | `+0.329` | `+0.107` | `+0.002` | `-0.108` | `-0.328` |
| **Aleatorio — G6-R** | `+0.193` | `+0.292` | `+0.002` | `-0.270` | `-0.165` |
| **Aleatorio — G6-F** | `+0.157` | `+0.236` | `+0.000` | `-0.224` | `-0.133` |
| **XOR (máscara fija) — G6-L** | `+0.058` | `-0.008` | `-0.004` | `+0.011` | `-0.050` |
| **XOR (máscara fija) — G6-P** | `+0.284` | `+0.118` | `+0.002` | `-0.118` | `-0.287` |
| **XOR (máscara fija) — G6-R** | `+0.211` | `+0.325` | `-0.025` | `-0.332` | `-0.182` |
| **XOR (máscara fija) — G6-F** | **`-0.029`** | **`-0.156`** | `-0.046` | **`+0.117`** | **`+0.024`** |
| **XOR (compuerta 35°) — G6-F** | **`-0.028`** | **`-0.219`** | `-0.043` | **`+0.184`** | **`+0.022`** |

> **Por qué la pendiente cambia de signo al aprender:** Bajo un maestro aleatorio (o un maestro que corrige una red que nunca aprende, como en `G6-P` y `G6-R`), el maestro desordena correlaciones ya extremas ($c_{\mathrm{alone}} \approx \pm 1$), produciendo regresión a la media ($\mathbb{E}[\delta \mid c_{\mathrm{alone}} > 0] < 0$ y $\mathbb{E}[\delta \mid c_{\mathrm{alone}} < 0] > 0$). Bajo objetivos XOR exitosos (`G6-F`), ocurre lo contrario en la zona intermedia (`|c_alone| ∈ [0.2, 0.6]`): el maestro **empuja las correlaciones hacia afuera** (hacia $\pm 1$, reforzando la polarización funcional) y la pendiente global pasa a ser positiva (`+0.041` a `+0.056`).

3. **Competencia directa entre $A_1$ y $A_2$ bajo objetivos aleatorios:** En `Phase C: Random`, `G6-R` ($A_2$ sola) alcanza `0.00008 λ` (`99.7 % < 0.01λ`), `G6-P` ($A_1$ sola) **huye** de los armónicos hacia cuartos de onda (`0.17910 λ`, `0.4 % < 0.01λ`, repulsión activa por la regresión a la media amplificada por $1/D^2$), y `G6-F` ($A_1 + A_2$) queda en un punto intermedio claramente cuantizado (`0.02125 λ`, `84.9 % < 0.01λ`), donde `A2` vence a la repulsión de `A1`, pero `A1` sigue generando agitación (`2.40` flips/enlace frente a `0.03` en `G6-R`).

---

## 5. Evolución temporal (`steps 0, 50, 100, 200, 500`)

| Régimen / Regla | $t = 0$ (`d`, `<0.01λ`, `F`) | $t = 50$ | $t = 100$ | $t = 200$ | $t = 500$ |
|---|---|---|---|---|---|
| **XOR 35° — G6-L** | `0.1193`, `5.6 %`, `-1.80e-3` | `0.0946`, `12.4 %`, `+1.06e-3` | `0.0682`, `24.2 %`, `+7.36e-4` | `0.0413`, `41.5 %`, `+8.01e-5` | `0.0216`, `65.2 %`, `+1.80e-4` |
| **XOR 35° — G6-P** | `0.1193`, `5.6 %`, `-7.03e-2` | `0.1830`, `1.5 %`, `-7.70e-3` | `0.1645`, `4.4 %`, `-1.07e-2` | `0.1526`, `11.6 %`, `-6.39e-3` | `0.1449`, `19.4 %`, `-1.50e-2` |
| **XOR 35° — G6-R** | `0.1193`, `5.6 %`, `+7.07e-2` | `0.0116`, `86.9 %`, `+3.52e-2` | `0.0043`, `92.4 %`, `+6.09e-2` | `0.0015`, `95.6 %`, `+9.03e-2` | `0.0013`, `95.0 %`, `+1.14e-1` |
| **XOR 35° — G6-F** | `0.1193`, `5.6 %`, `+3.75e-4` | `0.0491`, `61.7 %`, `+4.44e-3` | `0.0224`, `82.4 %`, `+2.38e-3` | `0.0075`, `92.8 %`, `+6.61e-4` | `0.0010`, `98.8 %`, `+4.15e-4` |
| **Rand fijo — G6-L** | `0.1193`, `5.6 %`, `-4.28e-4` | `0.1132`, `7.1 %`, `-8.21e-5` | `0.1074`, `10.3 %`, `-3.20e-4` | `0.1017`, `16.9 %`, `-9.55e-4` | `0.0969`, `25.0 %`, `-3.70e-4` |
| **Rand fijo — G6-P** | `0.1193`, `5.6 %`, `-3.89e-2` | `0.1911`, `0.3 %`, `-1.18e-2` | `0.1996`, `0.0 %`, `-5.45e-3` | `0.1901`, `0.0 %`, `-3.55e-3` | `0.1790`, `0.5 %`, `-1.98e-3` |
| **Rand fijo — G6-R** | `0.1193`, `5.6 %`, `+4.18e-2` | `0.0292`, `76.4 %`, `+5.01e-3` | `0.0136`, `89.0 %`, `+1.22e-2` | `0.0035`, `96.9 %`, `+2.68e-3` | `0.0001`, `99.7 %`, `+2.14e-3` |
| **Rand fijo — G6-F** | `0.1193`, `5.6 %`, `+2.92e-3` | `0.0878`, `36.7 %`, `+3.17e-4` | `0.0670`, `51.3 %`, `+2.12e-3` | `0.0460`, `66.5 %`, `+9.28e-4` | `0.0213`, `84.9 %`, `+1.46e-3` |

*(Nota: la última distancia en la tabla de checkpoints corresponde al paso `500` antes de la última actualización, mientras que la tabla de Fases B/C reporta `final_geometry` tras completar el paso `500`; difieren en $\le 10^{-4}\lambda$.)*

---

## 6. Síntesis mecanística y límites del piloto

1. **Qué queda demostrado (en esta semilla piloto):**
   - No existe una separación aditiva limpia donde $A_1$ aprenda y $A_2$ organice.
   - **$A_2$ sí organiza por sí sola**, pero al ser proporcional a $\delta^2$ es **ciega al signo del maestro**: congela cada enlace en su armónico más cercano inicial (`0.03` flips/enlace, `0/24` XOR).
   - **$A_1$ por sí sola es dinámicamente destructiva** (`0/24` XOR, `14–21` flips/enlace, repulsión activa hasta `0.179 λ`): al dividir $\delta$ por $D^2 = (1 + r c_{\mathrm{alone}})^2$ sin el contrapeso de $A_2$, amplifica la regresión a la media $\mathbb{E}[\delta \mid c_{\mathrm{alone}}]$ cada vez que un enlace se acerca al bloqueo armónico ($D \to 0$).
   - **La suma exacta $A_1 + A_2 = \delta / [D(D+r\delta)]$ es esencialmente no aditiva:** $A_2$ neutraliza la singularidad repulsiva $1/D^2$ de $A_1$ en perturbaciones desestabilizadoras (cuando $D_{\mathrm{taught}} > D$) y amplifica los pasos hacia el bloqueo (cuando $D_{\mathrm{taught}} < D$). Así, el sistema conserva el signo supervisado de $\delta$ para elegir paridades funcionales (`0.77–0.89` flips/enlace) **y** mantiene los armónicos como atractores incluso sin compuerta de error (`17/24` XOR bajo máscara fija $p = 0.35$).
   - **En el término geométrico de $V$** (`g5_V_traj`), la repulsión observada a partir del paso `50` se debe causalmente al término de intensidad $\Delta S$, mientras que el término de correlación $\Delta c$ dentro de $V_{\mathrm{geom}}$ pasa a ser restaurador (aunque menor en magnitud media). En $t = 0$, ambos contribuyen a la repulsión.

2. **Límites explícitos (antes de concluir de forma definitiva):**
   - Todos los resultados de Fases B y C corresponden a **una sola semilla exploratoria (`seed = 42`, $B = 24$)**.
   - No se ejecutó todavía la **confirmación multisemilla** (5 semillas nuevas prefijadas) ni el **barrido de ganancias constantes de $V$** ni presupuestos mayores de entrenamiento; quedan pendientes de la auditoría de este piloto por parte de CG y Claude, conforme a la Sección 7 del encargo G6.
   - Los resultados siguen perteneciendo al régimen lineal de pequeña amplitud del modelo continuo y al protocolo contrafactual de igual duración (no demuestran aprendizaje físico autónomo en vivo).
