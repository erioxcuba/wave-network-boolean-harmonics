# G11 — ¿basta la amplificación armónica para sustituir el contraste logarítmico?

24 de diciembre de 2026. Experimento exploratorio de continuación sobre las 120 redes G7-L previamente entrenadas. No se ha modificado el modelo original, el manuscrito, ni los datos de G7. El protocolo, código y calibración se sellaron por SHA256 antes del entrenamiento (sin certificación externa de tiempo).

## Pregunta y definiciones
En el modelo continuo V=S P(L)(1+r(L)c), donde S es la intensidad de los extremos, c su correlación normalizada, P es el prefactor de energía y r=R/P es el coeficiente relativo de interferencia entre los extremos. Con estados de los extremos congelados:
- L: g_L = -r' mean(c_t-c_s).
- F: g_F = -r' mean[(c_t-c_s)/((1+r c_s)(1+r c_t))].
En el límite ideal c_s,c_t en {-1,+1}, si cambia c, el producto del denominador es 1-r². Por tanto g_F=g_L/(1-r²) en ese límite. En el modelo continuo no es una identidad general.
- H: g_L/(1-r²), amplificación geométrica por cuerda.
- C: alpha*g_L con alpha constante, elegido mediante calibración previa a la continuación.
Todas las señales usan el mismo paso realizado ΔL=clip(L+1.5*tanh(10g),14,178)-L.

## Protocolo
Cinco lotes de 24 redes G7-L (60413,60427,60443,60457,60493), longitudes finales idénticas entre condiciones, 200 pasos adicionales, semillas nuevas de continuación seed+1000000, mismas secuencias de fases iniciales y desintonizaciones para los cuatro brazos. Mismos parámetros originales, compuerta 35°, beta=2, desintonización 0.05, dos ramas de igual duración. Evaluación sin maestro y sin desintonización, 16 arranques x 4 patrones (64/64), semilla99 por lote; evaluación final adicional con seed84577. Calibración fija sobre los 120 estados iniciales comunes: alpha=3.1526585310609425. Movimiento medio realizado inicial L 0.021526, C 0.060725, H 0.060725, F 0.111376 unidades físicas. C y H igualan su movimiento inicial medio, no el de F ni su trayectoria futura; comparación de F y H no permite aislar estrictamente ganancia de ponderación o dirección. Se comprobó igualdad de estados y señal en ejemplos inactivos, y la recuperación de las puntuaciones iniciales archivadas. Los hashes de datos y fuentes de referencia coinciden antes y después; los hashes del RNG y L0 coinciden entre condiciones dentro de cada lote.

## Resultados
Inicial: 45/120 (seed99); 46/120 arranques nuevos (seed84577). Exactitud media de 77.9557%; distancia media a armónico amortiguado 0.021756 lambda_d.

| Regla | 0,50,100,200 pasos perfectas /120 | Por semilla al final | Arranques nuevos final | Rescatadas/perdidas vs inicio | Exactitud media | Distancia media lambda_d | % cuerdas a <0.01 lambda_d |
|---|---|---|---:|---|---:|---:|---:|
| L |45,45,46,59|11,16,13,8,11|57|24/10|83.55%|0.017815|69.90%|
| C |45,48,57,68|11,17,13,12,15|70|34/11|87.01%|0.012528|76.41%|
| H |45,54,69,80|14,18,17,18,13|82|46/11|90.87%|0.015106|79.62%|
| F |45,94,105,110|22,22,22,20,24|109|68/3|98.37%|0.001807|97.97%|

H has a smaller median distance (9.48e-7 lambda_d) and more links in the 0.01 lambda_d band than C, but a larger mean distance, because of remaining large deviations (95th percentile H 0.09138 vs C 0.06204). Thus H is not uniformly closer to harmonics than C. F reduces the tail substantially (95th percentile 0.000184 lambda_d), but still has outliers.

## Paired comparison (prespecified; exact McNemar, Holm over 3)
- H vs C: 26 vs 14 discordant successes; +10 percentage points, p_Holm=0.0806905. Four out of five batches positive; not conclusive at 0.05.
- H vs F: 5 vs 35 discordant, -25 points, p_Holm=2.7652e-6. All five batches favor F.
- F vs L: 55 vs 4 discordant, +42.5 points, p_Holm=5.0939e-12. All five favor F.
Networks are matched inside five seed batches, not necessarily independent samples across arbitrary experimental settings. Treat network-level McNemar as conditional on these batches, including seed-wise differences in JSON; five batches cannot support strong generalization. No equivalence claim.

## Dinámica
Cumulative mean realized displacement per link (physical length units), summing absolute changes: L 3.8792; C 8.2129; H 8.3806; F 2.0141. F starts larger but falls rapidly: step0/49/99/199 mean absolute step 0.111376/0.010835/0.005896/0.002883, vs H 0.060725/0.046412/0.040316/0.037607. F has fewer interventions (28.72% vs H 49.85%, C 51.46%, L 54.55%); total motion not equalized, and may be a consequence of better results and closure of teacher gate. It is not a causal efficiency proof.
Basin crossings across all 7800 links (repeated crossings counted): L 1630, C 2856, H 1924, F 392. Fewer crossings with F. Final favorable motif fractions (sign of -r): baseline 95.99%, L 97.08%, C 98.70%, H 97.40%, F 99.58%. Changes in motifs and harmonic geometry both occur during continuation; this is not a pure refinement with sign fixed. At final, median worst output angular error L 45.41°, C 43.77°, H 41.52°, F 23.26°. H had three proposed bound overshoots, others zero; tanh saturation rare.

## Verdict
The binary-limit formula provides a useful alternative and H numerically improves on L and C under this protocol, but H does not reproduce F. We cannot conclude that H beats C statistically; the specific geometric factor also does not achieve F's within-basin tuning. F starts with larger steps but ultimately achieves better final margins and substantially less total movement. A mere constant learning-rate increase or this particular length-only gain does not explain all of the logarithmic advantage over this finite continuation. F depends on the changing endpoint correlations in both the free and taught states, whereas H cannot alter the direction of a given linear signal. It remains possible that another gain or longer continuation could narrow the gap; no gain sweep was performed. The initial matching is H vs C only, not F. G8/G9 provide separate evidence on redistribution and weighting, not a proof of universal necessity. The experiment is based on already-trained L networks and XOR only, not a new population or a demonstration of a general method.

## Reproducción
Descomprimir ZIP. Contiene G11_PROTOCOL.md, código, calibración fijada, resultados JSON, registros, 20 archivos NPZ con estados por semilla/regla, y copias de G7-L e isonet de referencia. Requiere numpy, scipy, matplotlib. Verificar sha256sum -c pre_run_SHA256SUMS; ejecutar python g11_run.py --workers 6. Opcionalmente, python g11_run.py --phase cal reproduce la calibración (sobrescribe solo calibration.json de la copia). El script verifica hashes de fuentes y archivos G7-L. No requiere modificar el repositorio.
