# Aprendizaje de XOR mediante la adaptación de la longitud de cuerdas elásticas en una red de osciladores: comparación de la energía y su logaritmo

*Erasmo Calzadilla — investigador independiente. Borrador para revisión del autor, 24 de diciembre de 2026.*

## Resumen

Una línea de investigación sobre el aprendizaje supervisado en sistemas dinámicos estudia cómo modificar sus conexiones a partir de las respuestas del propio sistema. En redes de osciladores se han explorado, entre otras estrategias, la adaptación de los coeficientes de acoplamiento y de los retardos de propagación. En este trabajo estudiamos si una red de osciladores conectados por cuerdas elásticas puede aprender la función lógica XOR modificando únicamente las longitudes de las cuerdas, y cómo influye en ese proceso la utilización de la energía potencial elástica o de su logaritmo en la regla de adaptación. Realizamos simulaciones numéricas de redes de 20 osciladores y 65 cuerdas, comparando ambas variantes desde las mismas 24 configuraciones iniciales. Después de 500 ajustes, el 95,8 % de las redes entrenadas con el logaritmo resolvió correctamente XOR en las 64 pruebas de evaluación por red, frente al 0 % con la energía sin normalizar. En otra serie de cinco tandas, la variante logarítmica resolvió la tarea en el 96,7 % de las redes (n = 120). Los resultados muestran que, en el modelo y las condiciones estudiados, la adaptación de las longitudes mediante el contraste logarítmico permite aprender XOR. El mecanismo responsable de la diferencia entre ambas variantes y su realización en un sistema físico quedan abiertos.

**Palabras clave:** redes de osciladores; aprendizaje contrastivo; acoplamiento por ondas; cuerdas elásticas; XOR.

## 1. Introducción

En el contexto de las redes neuronales, una línea de investigación alternativa estudia cómo los sistemas dinámicos pueden adaptar sus propias conexiones durante el aprendizaje supervisado. El aprendizaje acoplado (*coupled learning*) y la propagación de equilibrio (*equilibrium propagation*) aprovechan las respuestas del sistema ante distintas condiciones de excitación para obtener información sobre los ajustes de sus conexiones [1–3]. Estos enfoques han sido estudiados en modelos matemáticos y, en el caso del aprendizaje acoplado, también en redes elásticas experimentales [2].

En redes de osciladores se ha estudiado el entrenamiento mediante la modificación de los coeficientes de acoplamiento [4]. Otros trabajos han investigado la adaptación de retardos de propagación en función de la actividad de los osciladores [5,6]. Consideramos una estrategia relacionada: conectar los osciladores mediante cuerdas elásticas y utilizar exclusivamente la longitud de cada cuerda como parámetro adaptable. Al modificarla, cambia la respuesta ondulatoria de la conexión y, por tanto, la interacción entre los osciladores.

Para estudiar si una red de este tipo puede aprender una tarea no lineal utilizamos XOR, una función booleana de dos entradas. Comparamos dos variantes de una misma regla de adaptación: una utiliza la energía potencial elástica de cada cuerda y la otra su logaritmo. El objetivo es determinar, mediante simulaciones numéricas, si ambas variantes permiten resolver XOR en las condiciones seleccionadas. La comparación surgió de una exploración computacional; no se presenta como una hipótesis formulada antes de observar los primeros resultados ni como una demostración de un principio general de aprendizaje.

## 2. Materiales y métodos

### 2.1. Red de osciladores

La red principal contiene 20 osciladores: dos de entrada, uno de referencia, 16 intermedios y uno de salida. Cada entrada y la referencia se conectan con los 16 intermedios; estos se conectan a la salida, que también recibe una conexión desde la referencia. En total hay 65 cuerdas bidireccionales. No existen conexiones entre osciladores intermedios.

La fase de cada oscilador se mide respecto a una excitación de frecuencia angular común. Los valores binarios se representan mediante las fases 0° y 180°, correspondientes a +1 y −1. La referencia permanece forzada a +1 y las entradas permanecen forzadas a sus valores durante cada presentación. Los 17 osciladores restantes evolucionan conforme a las ecuaciones del modelo.

Los osciladores libres se representan mediante el modelo isócrono de Stuart–Landau, con amplitud y fase variables. Cada cuerda se describe mediante un modelo continuo y lineal de vibraciones transversales [7], con tensión constante, amortiguamiento por el aire y amortiguamiento interno de tipo Kelvin–Voigt. Se calcula analíticamente la respuesta de una cuerda a la excitación armónica de sus dos extremos y se integra numéricamente la evolución de los osciladores mediante sus amplitudes complejas. No se simula el movimiento transversal instantáneo de cada punto de la cuerda. Para acelerar el cálculo se utilizan tablas de la respuesta continua y de la energía en 6000 longitudes entre 12 y 180 unidades, con interpolación lineal y derivadas tabuladas por diferencias finitas.

Todas las cuerdas tienen el mismo grosor, mantenido fijo durante el entrenamiento. Los valores de los parámetros se expresan en las unidades del modelo numérico; no constituyen una calibración de un dispositivo físico.

**Tabla 1.** Parámetros de la red principal.

| Parámetro | Valor |
|---|---:|
| Osciladores intermedios / cuerdas | 16 / 65 |
| Frecuencia angular común | 3,0 |
| Amplitud de referencia del modelo | 0,1 |
| Ganancia interna del oscilador | 0,5 |
| Amortiguamiento lineal del oscilador | 0,05 |
| Tensión por unidad de grosor | 30,65 |
| Densidad lineal por unidad de grosor | 0,1 |
| Amortiguamiento por aire | 0,25 |
| Coeficiente interno Kelvin–Voigt | 25/16 |
| Grosor de las cuerdas | 0,020 |
| Longitudes iniciales (uniformes) | [36, 74] |
| Límites de longitud | [14, 178] |

### 2.2. Protocolo de adaptación

Cada ajuste comprende la presentación de los cuatro patrones de XOR. Las entradas (+1,+1), (+1,−1), (−1,+1) y (−1,−1) tienen como respuestas deseadas −1, +1, +1 y −1, respectivamente. Los osciladores libres parten de fases aleatorias y de una amplitud igual al 90 % de la amplitud de referencia. Durante cada ajuste se aplica una pequeña desintonización aleatoria de frecuencia, de desviación estándar 0,05, a los osciladores libres.

Tras una primera evolución de la red con las longitudes fijas, se obtienen dos estados a partir de una copia del mismo estado inicial: uno en ausencia de maestro y otro con intervención del maestro si el error de fase de la salida es de al menos 35°. El maestro añade a la ecuación de la salida una corrección proporcional a la diferencia entre su amplitud compleja y el valor objetivo, con coeficiente 2. Ambas evoluciones duran exactamente lo mismo; cuando el maestro no interviene, las dos ramas son idénticas. La intervención no fija directamente la salida.

Para cada cuerda se calcula V, la energía potencial elástica adicional media durante un ciclo, por unidad de grosor. No es la energía total de la red ni la energía que aporta el maestro. Se estima cuánto cambia V al variar ligeramente la longitud L, manteniendo constantes las amplitudes y fases de sus extremos en el estado considerado. Las variantes comparadas utilizan, respectivamente, la pendiente de V y la de ln V. Utilizar la pendiente de ln V equivale a dividir la pendiente de V por el valor de V en ese mismo estado, salvo una pequeña regularización numérica.

La señal de corrección g es el negativo de la diferencia entre las pendientes calculadas con y sin maestro, promediada sobre los cuatro ejemplos. En ambas variantes, el cambio de longitud es:

**ΔL = 1,5 tanh(10g).**

El promedio se realiza antes de aplicar la tangente hiperbólica, que limita cada ajuste de longitud. Se recorta la longitud resultante a los límites indicados en la Tabla 1. No se utiliza la longitud de onda ni se ordena a las cuerdas acercarse a múltiplos de esta. El cálculo constituye una regla contrastiva numérica; no presupone que sea el gradiente exacto del error de salida.

El paso efectivo de integración de Euler es 0,09. Los tiempos nominales de la implementación son 140 unidades para la primera evolución, 55 para cada rama y 240 para la evaluación, equivalentes aproximadamente a 70, 27,5 y 120 unidades de tiempo efectivo. Solo la primera evolución puede terminar antes si la tasa de cambio de todos los osciladores libres de la tanda es menor que 10⁻⁴ en las comprobaciones periódicas del integrador.

### 2.3. Diseño experimental y evaluación

La comparación principal utiliza 24 redes con las mismas longitudes iniciales para las dos variantes (semilla 42), el mismo flujo de fases iniciales y desintonizaciones durante los 500 ajustes de entrenamiento (generador reiniciado con semilla 42 para ambas variantes), y la misma dinámica de osciladores y cuerdas. El número de intervenciones del maestro puede diferir, pues depende de la respuesta de cada red. No se optimizaron por separado las ganancias de las dos variantes en esta comparación.

Al finalizar se mantienen las longitudes fijas, se elimina el maestro y la desintonización, y se evalúan los cuatro patrones desde 16 arranques de fases aleatorias (semilla de evaluación 99). Una respuesta se considera correcta cuando su error de fase es inferior a 45°; no se exige un umbral mínimo de amplitud de salida. Una red resuelve completamente XOR si acierta las 64 respuestas. Este es un criterio de éxito en una evaluación finita, no una prueba de estabilidad global.

Como medidas secundarias registramos la fracción media de respuestas correctas y la distancia de las longitudes a los múltiplos de media longitud de onda. En la comparación principal usamos como referencia la longitud de onda nominal sin pérdidas, aproximadamente 36,67 unidades. Los datos de proximidad se expresan como fracciones de esta longitud de onda. Los ensayos complementarios que utilizan la longitud de onda de fase amortiguada se identifican por separado.

## 3. Resultados

### 3.1. Comparación de las dos variantes

**Tabla 2.** Resultados de la comparación emparejada principal.

| Medida (24 redes por variante) | Energía V | Logaritmo ln V |
|---|---:|---:|
| Redes con 64/64 respuestas correctas | 0/24 (0 %) | 23/24 (95,8 %) |
| Media de respuestas correctas | 10,29 % | 99,54 % |
| Distancia media al múltiplo de media onda más cercano (en unidades de longitud de onda nominal) | 0,12388 | 0,00227 |
| Cuerdas a menos de 0,01 longitudes de onda de esos valores | 27,82 % | 98,40 % |

En las condiciones comparadas, el uso de ln V permitió resolver XOR en 23 de las 24 redes; ninguna de las redes entrenadas con V superó el mismo criterio. También se observó una diferencia en la distribución de longitudes: la variante logarítmica produjo una agrupación mucho más pronunciada en las proximidades de múltiplos de media longitud de onda. Ambas observaciones corresponden a las mismas simulaciones; su coincidencia no establece por sí sola una relación causal.

### 3.2. Repetición con diferentes inicializaciones

Se realizaron cinco tandas de 24 redes con la variante logarítmica, usando las semillas 10, 20, 30, 42 y 99. Se mantuvieron los 500 ajustes y el criterio de evaluación. En este protocolo se empleó un único flujo aleatorio por tanda para la inicialización y el entrenamiento, en vez de reiniciarlo. Los aciertos completos fueron 23, 23, 24, 22 y 24 redes de cada tanda, respectivamente: 116/120 (96,7 %). La exactitud media fue del 99,54 %. Este ensayo muestra la repetición del resultado de ln V dentro del mismo modelo, pero no es una comparación de V y ln V en cinco semillas, puesto que no se ejecutó la variante V en las cinco tandas.

### 3.3. Controles del ajuste numérico

En un ensayo adicional (24 redes por condición, semilla 42), se multiplicó la señal de V por una constante de 3,72, establecida antes del entrenamiento para igualar el percentil 90 de la magnitud inicial de la señal de ambas variantes. Se probaron además tres formas de aplicar la corrección: tangente hiperbólica, recorte rígido y ajuste lineal. Con ln V resolvieron XOR 22, 23 y 23 de las 24 redes, respectivamente. Con V no lo resolvió ninguna. Esta comparación indica que el resultado observado no depende exclusivamente de la tangente hiperbólica ni se elimina con esa calibración de la escala. No descarta que otras ganancias o protocolos puedan mejorar V.

### 3.4. Resultados complementarios y límites

En una serie posterior de cinco semillas nuevas, con 24 redes por semilla y un protocolo de comparación fijado localmente antes de ejecutar los entrenamientos, la regla logarítmica resolvió XOR en 119/120 redes. Una variante analítica sin logaritmo, construida a partir de la respuesta de la cuerda y con una ponderación diferente, resolvió la tarea en 116/120 redes. Por tanto, utilizar el logaritmo no es la única forma de obtener un resultado funcional en este modelo. En la misma serie, otra regla diagnóstica (la parte de la señal que favorece la afinación respecto al estado libre) situó el 95,2 % de las cuerdas a menos de 0,01 longitudes de onda nominales de los múltiplos de media longitud de onda de fase amortiguada, pero resolvió XOR en 0/120 redes. Esto muestra que un grado elevado de agrupación de las longitudes, considerado aisladamente, no garantiza una respuesta funcional. No demuestra que dicha agrupación sea innecesaria en la arquitectura de 65 cuerdas.

También se probó una arquitectura de solo dos osciladores intermedios y nueve cuerdas. En una repetición con 120 redes por regla (cuatro reglas, entre ellas V y ln V), ninguna resolvió XOR con la evaluación original de 64 pruebas. Al utilizar una evaluación considerablemente más larga, dos redes entrenadas con V superaron 256/256 pruebas; solo una cumplió todos los criterios de confirmación estacionaria fijados antes de ejecutar la repetición. La otra mostró respuestas correctas y equilibrios localmente estables en una comprobación posterior con mayor tiempo de evolución. En este último caso, ocho de las nueve cuerdas quedaron fuera de la banda de 0,01 longitudes de onda alrededor de los múltiplos de media longitud de onda amortiguada. Se trata de un caso excepcional, no de una tasa de éxito representativa. Estos resultados, obtenidos con otro protocolo y otra arquitectura, no se agregan a los de la red de 65 cuerdas. Son evidencia de que el éxito observado de ln V no se traslada automáticamente a cualquier tamaño de red.

## 4. Discusión

El resultado principal de las simulaciones es que una red de osciladores acoplados por cuerdas elásticas puede adquirir una respuesta XOR correcta adaptando únicamente la longitud de sus conexiones. Dentro de este modelo, la variante que utiliza el logaritmo de la energía tuvo mayor éxito que la variante que utiliza directamente la energía, con los parámetros y los protocolos comparados.

El logaritmo cambia la escala de la pendiente energética: una misma variación absoluta tiene un peso distinto según el valor de la energía. En una regla que compara las pendientes de dos estados, cada pendiente se divide por su propia energía antes de calcular la diferencia. Esta propiedad describe la operación realizada, pero no demuestra por qué la variante alcanza configuraciones funcionales con más frecuencia. En particular, nuestros ensayos con variantes analíticas sin logaritmo muestran que el buen rendimiento no es exclusivo de esta transformación. Tampoco presentamos el contraste logarítmico como una implementación exacta de propagación de equilibrio.

Aunque las redes entrenadas mediante ln V tendieron a agrupar las longitudes cerca de múltiplos de media longitud de onda, los datos no permiten atribuir el aprendizaje a ese agrupamiento. Una concentración elevada puede coexistir con el fracaso de la tarea. La relación entre las configuraciones de las cuerdas, sus respuestas dinámicas y la adquisición de XOR requiere una investigación específica. En este trabajo se informa sobre la distribución de longitudes como resultado complementario, no como explicación del éxito.

La comparación principal está limitada a una tanda emparejada de 24 redes, una tarea y un conjunto de parámetros. Las repeticiones con otras semillas verifican el rendimiento logarítmico en el modelo, pero no sustituyen una comparación multisemilla de V y ln V con ganancias ajustadas para cada una. La evaluación utiliza los cuatro patrones de XOR, por lo que mide la adquisición de esa función y su reproducibilidad entre fases iniciales, no la generalización a ejemplos desconocidos. La formulación lineal de las cuerdas, la evaluación a tiempos finitos, las derivadas estimadas con los extremos congelados y la necesidad de obtener dos evoluciones contrafactuales son otras limitaciones. No se ha demostrado aquí que el protocolo pueda ser implementado por un dispositivo mecánico autónomo.

## 5. Conclusiones

En simulaciones de una red de 20 osciladores acoplados mediante 65 cuerdas elásticas, fue posible aprender XOR modificando únicamente las longitudes de las cuerdas. La utilización del logaritmo de la energía potencial elástica en la regla contrastiva condujo a 23 redes exitosas de 24, frente a ninguna de las 24 entrenadas con la energía sin normalizar. El resultado se repitió con otras inicializaciones y persistió en los controles de limitación y escala del ajuste. Estos hallazgos justifican continuar el estudio de reglas de adaptación que aprovechen las respuestas físicas de las conexiones. No establecen que el logaritmo sea indispensable ni resuelven el problema de explicar matemáticamente su ventaja en las condiciones evaluadas.

## Disponibilidad de datos y código

Los resultados proceden de los archivos de simulación conservados por el autor. La documentación principal se encuentra en continuum_controls.py, continuum_controls_results.json y CONTINUUM_CONTROLS.md; el control de ajuste en D2_SCALE_CONTROL.md y d2_results.json; y los ensayos complementarios en G7_PROTOCOL.md, G7_REPORT.md, G7_results.json y XOR_NUEVE_CUERDAS_REPLICACION.md. El modelo original está en el repositorio [wave-network-boolean-harmonics](https://github.com/erioxcuba/wave-network-boolean-harmonics). Antes de someter este artículo a una revista se deberá depositar un paquete que vincule cada resultado citado con su código, parámetros y datos por red, y comprobar la ejecución desde una copia limpia de ese paquete.

## Declaración sobre el uso de inteligencia artificial

La investigación se desarrolló con asistencia de ChatGPT, Claude y Gemini en el diseño y programación de las simulaciones, el análisis de resultados, las comprobaciones y la redacción. Las auditorías asistidas por IA no constituyen una revisión por pares realizada por especialistas humanos. La contribución y responsabilidad del autor, la exactitud de las referencias y la versión definitiva de esta declaración deberán ser revisadas por el autor antes de la publicación.

## Referencias

[1] Stern M, Hexner D, Rocks JW, Liu AJ. Supervised Learning in Physical Networks: From Machine Learning to Learning Machines. *Physical Review X*. 2021;11:021045. https://doi.org/10.1103/PhysRevX.11.021045

[2] Altman LE, Stern M, Liu AJ, Durian DJ. Experimental demonstration of coupled learning in elastic networks. *Physical Review Applied*. 2024;22:024053. https://doi.org/10.1103/PhysRevApplied.22.024053

[3] Scellier B, Bengio Y. Equilibrium Propagation: Bridging the Gap between Energy-Based Models and Backpropagation. *Frontiers in Computational Neuroscience*. 2017;11:24. https://doi.org/10.3389/fncom.2017.00024

[4] Wang Q, Wanjura CC, Marquardt F. Training coupled phase oscillators as a neuromorphic platform using equilibrium propagation. *Neuromorphic Computing and Engineering*. 2024;4:034014. https://doi.org/10.1088/2634-4386/ad752b

[5] Karimian M, et al. Effects of synaptic and myelin plasticity on learning in a network of Kuramoto phase oscillators. *Chaos*. 2019;29:083122. https://doi.org/10.1063/1.5092786

[6] Park SH, Lefebvre J. Synchronization and resilience in the Kuramoto white matter network model with adaptive state-dependent delays. *Journal of Mathematical Neuroscience*. 2020;10:16. https://doi.org/10.1186/s13408-020-00091-y

[7] Fletcher NH, Rossing TD. *The Physics of Musical Instruments*. 2nd ed. Springer; 1998. Capítulo 3. https://doi.org/10.1007/978-0-387-21603-4
