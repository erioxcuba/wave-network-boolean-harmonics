# G12a — Descomposición de la regla logarítmica sobre estados congelados de G11

24 diciembre 2026. Análisis retrospectivo; ningún entrenamiento ni integración de nuevas trayectorias. Modelo y manuscrito intactos. G11 utilizó 120 redes previamente entrenadas con L en G7, cinco lotes de 24. Las 13 colecciones de G12a (paso común 0 y preactualización 49,99,199 de L,C,H,F) corresponden a 1.560 estados de red, pero no a redes nuevas independientes.

## Identidad exacta

Sea V=S P(L)(1+r(L)c), D_s=1+rc_s, D_t=1+rc_t, delta=c_t-c_s, w=1/(D_s D_t). Con extremos congelados,
g_F=-r' mean_4(w delta), g_L=-r' mean_4(delta).
Sea n el número de ejemplos con maestro activo, p=n/4. Para n>0, la media y la covarianza siguientes son SOLO entre ejemplos activos (covarianza poblacional, divisor n):
- A=-r' p mean(w) mean(delta) = g_L mean(w).
- B=-r' p Cov(w,delta).
- F=A+B.
Si n=0, A=B=F=0. Si n=1, B=0. También Cov(w,delta)=(1/(2n²)) sum_ij (w_i-w_j)(delta_i-delta_j).
No son fuerzas físicas independientes: el reparto depende de la convención de promedio; F es invariante. La alternativa de usar los cuatro ejemplos cambia A y B, pero no F ni, salvo ceros/tolerancia, las direcciones de A. Tampoco se suman los pasos realizados tras tanh. A depende del estado de la cuerda y conserva el signo de L; B recoge el efecto de asociar los pesos a cada ejemplo particular. Toda inversión de signo respecto a A requiere conflicto entre los delta de ejemplos activos. H=g_L/(1-r²) es una ganancia que depende únicamente de L; es idéntica a F en el caso binario ideal c_s,c_t ∈{-1,+1}, no para correlaciones generales.

## Verificaciones y efectos observados

Reproducción máxima de señales y pasos G11: 7.11e-15. Identidad F=A+B y coincidencia con F de referencia: 1.67e-16. B=0 exactamente con un ejemplo activo, señal cero con ninguno. Datos G11 y fuentes no cambiaron (SHA256). El paso común se analizó una vez.

En el estado común, 1761/7209 (24.43%) enlaces con ambas señales no nulas cambian de signo entre A y F (tolerancia 1e-12). Ninguna inversión sin conflicto (umbral delta 1e-10). Estos enlaces acumulan 28.16% de la suma absoluta de F. 4823/7800 enlaces presentan deltas de signos opuestos. El cociente suma|B|/suma|F| es 1.316 y cos(A,F)=0.311. El cociente puede superar 1 por cancelación; no representa porcentaje causal. Inversiones por n=1/2/3/4: 0/25.70/31.65/29.90% entre señales no nulas. Con media sobre todos los ejemplos, inversión 24.44%, cociente 1.494; la magnitud de A/B depende de qué se considera activo.

## Comparación geométrica con igual movimiento

Para cada red y estado se multiplicó A y H por un escalar positivo, obtenido por bisección, para igualar suma_k |Delta L_k| de F tras tanh y límites; factible en las 1560 observaciones. Error máximo de presupuesto inferior a 1e-7. Es un control matemático deliberadamente global, no una regla local propuesta. No se midió nueva respuesta de la red ni nueva pérdida. Se evalúa distancia al armónico amortiguado más cercano y valor de |r| interpolado. No confundir distancia al armónico más cercano con cruce de frontera exacta r=0.

En estado común el movimiento medio fue 0.111376 unidades de longitud por cuerda en los tres casos. Cambio medio de distancia armónica (negativo mejora): A -0.000001565 lambda_d; H -0.000114700 lambda_d; F -0.001989034 lambda_d. Cambio medio |r|: A -0.000773, H -0.000498, F +0.002514. F reduce la distancia más que A y H en las 13 colecciones y 64/65 comparaciones por colección y semilla frente a cada uno. F también aumenta |r| más que ambos en las 13 colecciones agregadas. Esto no es una prueba de hipótesis, ni 65 muestras independientes. En la trayectoria F las mejoras marginales disminuyen a medida que las redes ya se acercan a armónicos y se cierra la compuerta.

En el estado común F refuerza en promedio el producto Q=product(-r) de los motivos de cuatro cuerdas que ya tienen Q>0 (+0.005146; A -0.002080, H -0.001272), pero los motivos con Q<0 disminuyen en promedio (-0.003521; A +0.001481, H +0.003233). F repara tres y rompe siete signos de Q; A repara tres y rompe cuatro; H repara cinco y rompe siete. No presentar F como seleccionador universal de las paridades correctas ni Q como exactitud: Q es un proxy geométrico local. Este resultado negativo importa.

## Interpretación y límites

G11 mostró L=59/120, C=68/120, H=80/120, F=110/120 perfectas tras continuación. G12a muestra que en esos estados la media de pesos por enlace no basta para reconstruir los pasos de F y que su asociación diferencial con cada patrón se relaciona con un acercamiento mucho mayor a armónicos aún a igual movimiento. No aísla el papel de los signos y tamaños dentro de B; G8 comparó esa separación por otra intervención. Tampoco prueba que B sea necesario para XOR en todas las tasas o que sea la causa de la ventaja durante el entrenamiento; las trayectorias empleadas son retrospectivas. No prueba que F siga el gradiente ni que no lo siga en esperanza. Se conserva la conclusión G10/C12: no es aproximación fiable del gradiente exacto por lección. G12a no cambia la física ni elimina los límites de extremos congelados.

Propuesta: solicitar a Claude verificación independiente, incluyendo signo, promediado condicionado, reproducción de pasos, comparación de presupuesto, resultados Q negativos y límites. No entrenar de nuevo por ahora. Si la auditoría lo justifica, único ensayo causal adicional: continuación emparejada A vs F (con ramas de presupuesto igualado para distinguir tamaño total) desde G11-L inicial, protocolos y criterios fijados a priori, evaluar XOR sin maestro y afinación, declarar carácter no local de igualación. Si no hace falta para la afirmación estrecha, cerrar y escribir la sección 3. No abrir un nuevo programa indefinido.

## Reproducción

Desde esta carpeta, `python analyze.py` (numpy, scipy). Se suministran los 20 NPZ originales de G11, calibración y resultados, además de la copia exacta de g6_reference.py e isonet, en reference/. No es necesario ejecutar G11 ni modificar el código de la red. El script solo vuelve a calcular resultados.json y components.npz. SHA256_before cubre protocolo y script originales. SHA256SUMS verifica la distribución.
