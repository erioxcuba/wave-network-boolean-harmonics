# C10 — Auditoría adversarial independiente de la explicación de Astra

## Objetivo y acceso

Investigamos una red de osciladores Stuart–Landau con cuerdas amortiguadas de longitud adaptable. Buscamos comprender por qué el contraste logarítmico de la energía logra una afinación armónica y una respuesta supervisada especialmente precisas. Astra propuso una explicación matemática y la contrastó con los datos de G5–G8. Sol revisó el informe y señaló límites en la atribución causal. Tu tarea es intentar refutar o restringir la explicación, con independencia del modelo que la formuló.

Todos los archivos necesarios para la auditoría principal se encuentran en:

- Repositorio: https://github.com/erioxcuba/wave-network-boolean-harmonics
- Rama: `audit/astra-g5-g8`
- Directorio: `audit/astra-g5-g8/`
- Punto de partida: `LEEME.md`
- Informe: `Astra_G5_G8.html`
- Datos reducidos: `compact.npz`
- Verificación: `verify.py`, `waves.py`, `forward.cpp`, `geometry_check.py`, `verify.log`
- Integridad: `SHA256SUMS` (compruébalo antes de regenerar los resultados). Este manifiesto procede del paquete original y cubre el material de Astra, no esta nota.

Puedes descargar o clonar la rama sin adjuntar carpetas a Claude:

```bash
git clone --single-branch --branch audit/astra-g5-g8 https://github.com/erioxcuba/wave-network-boolean-harmonics.git
cd wave-network-boolean-harmonics/audit/astra-g5-g8
sha256sum -c SHA256SUMS
python verify.py
python geometry_check.py
```

El verificador requiere NumPy; la comprobación geométrica requiere mpmath. Para volver a integrar los estados finales usa las instrucciones de LEEME.md. La verificación breve no requiere las ejecuciones originales de G5/G6 ni reentrenamiento. G7/G8 están representados por datos reducidos y estados guardados. Para contrastar el contexto, consulta `experiment/g5-factorial-mechanism`, `audit/claude-c6`, `audit/claude-c7`, `audit/claude-c8` y `audit/claude-c9`. Lee los protocolos originales de G7/G8 si necesitas los detalles de entrenamiento. No presupongas que las instantáneas prueban la trayectoria de entrenamiento completa.

## 1. Derivación matemática

Deriva de forma independiente las expresiones de V, P, R y r=R/P, con extremos congelados y q=k−iκ. Verifica la cancelación del término P′/P en el contraste logarítmico, la coincidencia exacta de los ceros de P′, R′ y r′ en L_m=mπ/k, y la expresión de la fase φ del coeficiente cruzado B.

Comprueba la identidad 1/(1−r_m²)=coth²(κL_m)=[φ′(L_m)/k]². Estudia particularmente qué significa ese cociente de intervalos de valores posibles y cuándo se relaciona con los pesos efectivos 1/[(1+r c_s)(1+r c_t)] de cada ejemplo. La identidad no demuestra automáticamente que se asignen correcciones a los enlaces más sensibles.

Verifica la representación del contraste como diferencia de fracciones de energía en los modos de los extremos, y el criterio de estabilidad de primer orden del mapa discreto, incluido tanh, la compuerta de 35 grados y el conjunto neutro. Considera la dependencia de los estados de la red y la distinción entre la función continua exacta y las tablas interpoladas.

## 2. Auditoría de datos

- G8 a 45 grados (criterio principal congelado), LL 41/120 y FF 109/120. A 90 grados, 120/120 ambas. Recalcula los errores y distingue la elección binaria de la fidelidad angular. La segunda medida es un diagnóstico posterior.
- Nuevos arranques emparejados de las mismas redes. No cuentan como nuevas muestras de entrenamiento.
- Proyección informada a armónicos de la cuenca original: G8 LL 41→99 y G7 L 45→99. Evalúa también las pérdidas, la proyección inicial sin entrenamiento y el cambio simultáneo de autoimpedancia, magnitud y fase.
- Comparación de pasos LM/LF con dirección lineal y movimiento absoluto total igualado en la misma red e instante: 0,482 frente a 0,921 grados de reducción media del desvío de fase del enlace en G8; 0,511 frente a 0,907 en G7. Reproduce los números y verifica el significado de la métrica, el agregado por semilla y los límites de una intervención de un solo paso.
- Distingue el contraste lineal de correlaciones L del contraste de energía directa V. Revisa qué dice cada experimento sobre su propia comparación.
- Verifica, si procede, los recuentos emparejados y el límite de inferencia de F frente a S. No declares equivalencia.

## 3. Intento de refutación y explicación alternativa

Determina si la identidad matemática explica causalmente la mejor afinación. Examina la interpretación en términos de ganancia dependiente del estado, la posibilidad de que importen la autoimpedancia y las magnitudes, la relación con la compuerta y los límites de los controles post hoc.

Un dato adverso de los resultados suplementarios: en G8 LL, sustituir únicamente las partes imaginarias de las autoimpedancias y los coeficientes cruzados por sus valores armónicos dio 40/120 frente a 41/120 originales. La proyección completa dio 99/120. Sustituir componentes imaginarias no equivale a cambiar únicamente la fase manteniendo el módulo fijo. Usa los resultados de `breakdown.json` y la definición en `forward_eval.py` para interpretar esta intervención.

Examina si una explicación unificada es compatible con la relajación de 003, el fracaso de V, el aprendizaje parcial de L, la cuantización sin XOR de R, el éxito de S sin eliminar la intensidad, G8 y los controles de Astra. Trata la aproximación de mayoría como una hipótesis que requiere supuestos, no como una equivalencia exacta de la dinámica.

## 4. Entrega y restricciones

- Informe independiente con las derivaciones, evidencia que las respalda y resultados negativos.
- Distingue lo demostrado, lo respaldado por los ensayos y lo aún desconocido.
- Veredicto ACEPTAR, REFORMULAR o RECHAZAR, con el alcance preciso.
- Identifica como máximo una comprobación adicional decisiva, si consideras que es imprescindible. Prioriza revisar los datos y las ecuaciones antes de repetir entrenamientos.
- No modifiques el modelo original, el manuscrito, main, esta rama publicada ni archivos de experimentos previos. Si generas nuevos scripts o informes, guárdalos de forma independiente.
