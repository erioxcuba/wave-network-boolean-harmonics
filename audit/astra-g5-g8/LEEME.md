# G5–G8 · Comprobación independiente de Astra

Abra Astra_G5_G8.html en un navegador. La lectura y el control del umbral funcionan sin conexión. Las puntuaciones a 45° son las de referencia. Las pruebas adicionales se decidieron después de conocer G8. Esta carpeta es independiente del modelo y el manuscrito.

## Comprobación breve sin el repositorio
Descomprima el archivo y ejecute dentro de la carpeta con Python 3 y NumPy. Se verificó con Python 3.12 y NumPy 2.3.5.

    python verify.py

El resultado esperado está en verify.log. El programa compara los ángulos archivados con los recalculados, las puntuaciones, las comparaciones de McNemar y Holm, los cambios al proyectar y el control de movimiento igualado. Con mpmath instalado, ejecute también

    python geometry_check.py

Esto verifica las identidades por diferenciación a 60 dígitos. La salida está en geometry_check.txt. Para integrar de nuevo las 1.080 trayectorias finales y sus proyecciones en Linux con g++ y OpenMP, use

    g++ -std=c++17 -O3 -march=native -fno-math-errno -fno-trapping-math -ffp-contract=off -fcx-limited-range -fopenmp -shared -fPIC -o forward.so forward.cpp
    OMP_NUM_THREADS=5 OPENBLAS_NUM_THREADS=1 python verify.py --integrate

La compilación local puede introducir diferencias de redondeo. El archivo no contiene binarios ejecutables. El informe distingue volver a calcular la evaluación y repetir el entrenamiento. No se repitió el entrenamiento.

## Datos reducidos
compact.npz contiene, en orden LL, LF, FL, FF de G8 y L, F, S, P, R de G7, los identificadores de regla y semilla, longitudes iniciales y finales, ángulos archivados en grados, salidas independientes rotadas por el objetivo, intervenciones de proyección y arranques nuevos. Cada bloque tiene 120 redes. Las filas conservan el orden de índice dentro de cada lote de 24. Las matrices con prefijo LL_ y L_ guardan las longitudes, estados en forma de correlaciones c (libre) y b (enseñado), pasos y semillas en cuatro instantáneas de las trayectorias lineales. La clave it usa índices desde cero, 49, 99, 199 y 499. Los datos de G5 V y F se incluyen como salidas de piloto. No se distribuyen los repositorios de origen.

## Verificación extensa con archivos originales
Las otras utilidades requieren además pandas, los datos originales y el integrador compilado. Las variables de entorno G7 y G8 deben identificar sendas carpetas con runs/*.npz. Para G6, la variable G6 debe señalar a la carpeta con g6_results.json y g6_intermediate_states.npz. Para G5, guarde una copia de experiments/g5_intermediate_states.npz del commit aacb157 como g5.npz en esta carpeta de análisis. g5_extract.json conserva las cifras de las variantes del informe. Las funciones de este paquete no importan módulos del modelo original.

Desde una copia independiente y vacía de resultados nuevos, ejecute en orden forward_eval.py, fresh.py, xorscan.py, local.py, energy.py, diagnostics.py, decomp.py, phase.py, mechanism.py, replay.py, make_compact.py y verify.py. Algunos archivos de trabajo pueden superar 100 MB. build.py vuelve a generar el HTML desde report.html.in y compact.npz. Los scripts se ejecutan con Python desde el directorio de este archivo. La verificación breve no requiere reconstruir las extracciones de G5 ni acceder a G6.

## Cómo leer los archivos
- forward.log y fresh.log dan las puntuaciones originales y las de los otros arranques. checks.json compara las actualizaciones de los estados guardados con la reconstrucción. breakdown.json da los recuentos por grupo y las intervenciones. En pilot, cada lista contiene perfectas, exactitud, perfectas tras proyectar y fracción de productos positivos.
- energy.csv descompone la señal de V antes del limitador. El signo positivo apunta al centro del intervalo actual. realized indica la proyección del paso limitado sobre esa dirección y no garantiza que disminuya la distancia final.
- phase.csv muestra el descenso medio en grados por enlace en cada subconjunto. mechanism.csv normaliza la contribución de cada subconjunto sobre todos los enlaces, incluidas las entradas nulas. Las subfilas near usan los centros analíticos en mechanism y los extremos numéricos de la tabla en phase. En cada cohorte cambia una observación de frontera. El control principal usa todos los enlaces y ambos cálculos coinciden.
- En mechanism.csv, motion es la suma absoluta por red y por instantánea, promediada. near se refiere a [0,001, 0,05) en longitudes de onda nominales. weight_med es la mediana del peso 1/(Ds Dt) promediado previamente por cuerda con pesos |Δc|, excluyendo señales totales prácticamente nulas. Los nombres inward y outward clasifican según el signo lineal antes del paso. LM y LF conservan ese signo. La comparación principal usa group=any y part=all.
- replay.csv reevalúa la red tras cambiar un solo paso en estados lineales. Los resultados se reinician en la siguiente instantánea, sin encadenar pasos. contraction.csv ofrece diagnósticos exploratorios sobre la distancia al centro de partida. No es una estimación del exponente de Lyapunov de la red.
- xorscan.log compara los signos de cada estado oculto con la aproximación por mayoría. Las paridades se deducen de los intervalos delimitados por los ceros de r. Las etiquetas P y R como nombres de reglas de G7 difieren de las funciones P y R de la energía.
- SHA256SUMS permite comprobar la integridad de los ficheros extraídos antes de regenerarlos.
