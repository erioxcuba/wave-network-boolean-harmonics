# Auditoría independiente CG: existencia y estabilidad de los armónicos

## Alcance
Modelo de cuerda continua amortiguada, ω=3, T=30.65, ρ=0.1, γ_air=0.25, η_in=25/16, A=0.1. Parámetros del artículo. Derivadas parciales a extremos congelados. Sin entrenamiento nuevo, sin editar modelo original o manuscrito. Script autónomo (no importa el código de las reglas ni de C5/C15): análisis cerrado con mpmath a 65 cifras; cuadratura directa de la deformación; análisis de archivos G7 de solo lectura. La auditoría no verifica la dinámica completa ni los datos todavía no publicados de C15.

## 1. Existencia: derivación desde el campo transversal
Sea q=k−i b, k>0, b>0, Q=|q|²; a,z fasores de extremos. Y(x)=a sin[q(L−x)]/sin(qL)+z sin(qx)/sin(qL). S=|a|²+|z|², c=2Re(a z*)/S. Para S>0,

V=(TA²/4)∫₀ᴸ|∂ₓY|²dx = S(P+Rc)=SP(1+rc), r=R/P.

Aquí se conserva la convención energética por unidad de grosor usada en el código. Definir C₀=TA²Q/4; D=sin²(kL)+sinh²(bL). Por integración:

I=sinh(2bL)/(4b)+sin(2kL)/(4k),
J=cos(kL)sinh(bL)/(2b)+cosh(bL)sin(kL)/(2k),
P=C₀ I/D, R=−C₀ J/D.

En L*=mπ/k, m≥1, ν=(−1)^m, u=bL*, C=cosh(u), H=sinh(u): D=H², D′=2bHC, I=HC/(2b), I′=C², J=νH/(2b), J′=νC. Las derivadas de los cocientes se anulan simultáneamente: P′=R′=r′=0.

Derivando otra vez, I″/I=4b² y D″/D=4b²+2Q/H²:

P=C₀C/(2bH), r=−ν/C;
P″/P=−2Q/H²;
r″=νQ/C;
R″=P″r+Pr″=νPQ(1+2/H²)/C.

Estos resultados exactos requieren amortiguamiento positivo; no sustituir b=0 en expresiones singulares. Los mλ_d/2 son puntos fijos comunes de los campos de actualización parciales; no son los únicos posibles. λ_d=2π/k=36.6500081096692, no λ nominal sin pérdidas. La interpolación y discretización numéricas pueden desplazar ligeramente los ceros.

## 2. Criterio común y tres reglas
Definir ε=L−L*: g=−Kε+O(ε²). K>0 restaura para una dinámica continua de longitud; K<0 repele, K=0 requiere análisis de orden superior. Para la actualización del artículo L_next=L+1.5 tanh(10g), el multiplicador local es **M=1−15K**, no 15K. Estabilidad asintótica lineal del mapa fijo: 0<15K<2; K>0 no basta si 15K>2. K=0 o 15K=2 son casos marginales. Para múltiples patrones, promediar las curvaturas con la máscara real (ceros de contraste en ejemplos inactivos). En presencia de muestreo cambiante, el multiplicador cambia: no inferir estabilidad de todas las trayectorias únicamente de la media. En el sistema escalar i.i.d., E ln|M|<0 es el criterio usual de contracción casi segura bajo hipótesis de integrabilidad; no probado para nuestra red no estacionaria. Si no hay intervención, el contraste es exactamente cero y no hay restauración.

### 2.1. Relajación de V o ln V sin contraste (un solo estado congelado)
K_V0=S(P″+R″c), K_log0=V″/V=P″/P+r″c/(1+rc). V>0. Ambos tienen el mismo signo y la misma condición de atracción para un patrón: νc>2C/(1+C²). Para V promediado sobre patrones, la correlación efectiva es ∑Sc/∑S; para ln V promediado no se puede reemplazar c por su media en la función no lineal.

Umbrales: m=1: 0.99992890; m=2: 0.99888966; m=3: 0.99460653; m=4: 0.98393619; m=5: 0.96373049. Salvo correlación de paridad compatible casi perfecta en armónicos bajos, repelen. Distinto de 003: G4 informó que el observable de estiramiento medio aproxima V/(TL) para amplitud pequeña; aun con extremos congelados, su derivada en L* es −V/(TL*²)≠0. No se puede aplicar el criterio anterior a ese observable ni al algoritmo vivo de cambio de signo de 003. Esta auditoría no releyó 003 ni supone que la equivalencia aproximada con V/(TL) a gran amplitud sea exacta.

### 2.2. Contraste de energía V
ΔX=X_t−X_s. K_V=⟨P″ ΔS + R″ Δ(Sc)⟩=(P″/P)⟨ΔV⟩+P r″⟨Δ(Sc)⟩. Exacto. Como P″<0, un aumento medio de energía aporta repulsión al primer sumando, pero el segundo puede compensarlo. No atribuir el signo solo a ΔS o ΔV; los dos sumandos importan. Un patrón con S_t=S_s tiene el mismo signo que el contraste logarítmico; el promedio de varios patrones puede diferir por ponderación incluso con amplitudes iguales en ambos estados de cada ejemplo. V conserva el armónico; no tiene por qué atraerlo.

### 2.3. Contraste logarítmico F
K_F=r″⟨(c_t−c_s)/[(1+rc_s)(1+rc_t)]⟩. Exacto. El término P′/P se cancela para todo L y P″/P en la curvatura armónica. No queda S explícito pero c continúa dependiendo de la fase y de la relación de amplitudes de los extremos. Se elimina la escala común, no toda dependencia de amplitud. Definiendo z=νc, se obtiene K_F=Q⟨z_t/(C−z_t)−z_s/(C−z_s)⟩. Por ejemplo, un único patrón restaura cuando ν(c_t−c_s)>0; uno que cambia la correlación en sentido opuesto repele. General: la fracción de energía en el modo de extremos más tensado f_hard=(1−z)(C+1)/(2(C−z)) disminuye en media si y solo si K_F>0. No equivale a que disminuya V total. Para contraste lineal (control auxiliar), K_L=r″⟨Δc⟩.

## 3. Contraejemplos reproducibles
m=2, c_s=−0.1, c_t=0.5, S_s=1, S_t=1: K_V=+0.159504, K_F=+0.029434; ambos restauran (en V, 15K=2.3926 y el mapa con la ganancia del artículo es inestable por sobrepaso). Si S_t=3, K_V=−0.105745 y K_F=+0.029434. Intercambiar estados invierte ambos signos. También es posible que ambos repelan. Con c_s=c_t=0.2 y S_t=2, S_s=1: K_V=−0.212376, K_F=0. Así, una afirmación universal V repele/F atrae es falsa; no demostrar estabilidad dinámica a partir del signo sin la condición de ganancia.

Fluctuaciones m=2, igual S: fijar c_s=0 y c_t=±0.3 con probabilidades iguales da K_F=+0.00262825; intercambiar libre y maestro da −0.00262825; pares intercambiables (−0.15,+0.15) y (+0.15,−0.15) dan cero. Todos tienen Eδ=0 y Eδ²=0.09. Aumentar la varianza a 0.36 en los pares intercambiables conserva cero. La condición exacta es el promedio de una diferencia de funciones no lineales, no la varianza de δ por sí sola. Con media de δ igual, una expansión local puede identificar una diferencia de varianzas, pero conocer solo ambas varianzas no determina la diferencia no lineal en general. En un caso escalar con multiplicadores 1±a (0<a<1) equiprobables, la deriva lineal media es neutra pero E ln|M|=0.5ln(1−a²)<0: concentración estocástica no demuestra por sí sola una rectificación media. No asumir que este modelo de juguete describe la dinámica de G7.

## 4. Derivada parcial y total
V'=S[P′(1+rc)+Pr′c] a extremos congelados. La derivada total añade P(1+rc)dS/dL + SP r dc/dL. En L* solo se anula el primer término congelado. Contraejemplo: m=2, c=0, S(L)=exp(0.1(L−L*)); derivada parcial 0, derivada total V=0.044560895814, derivada total ln V=0.1. Numéricamente se obtuvieron 0.044560895890 y 0.100000001035 por cuadratura directa. Estas no son trayectorias entrenadas, sino estados de extremos admisibles que demuestran que la igualdad no es identidad.

Matiz importante: los campos de **actualización parcial** se anulan en el armónico para cualquier estado de los osciladores. Por tanto su derivada respecto a los estados se anula allí también; si los estados dependen suavemente de la longitud, el jacobiano local del campo de actualización parcial coincide con el derivado congelado en el punto. No es la derivada total de la energía. Con todos los enlaces simultáneamente en armónicos, el bloque de longitudes es diagonal bajo esas hipótesis (una compuerta que cambia discontinuamente justo en el umbral puede exigir análisis unilateral). Eso no garantiza estabilidad de la planta de osciladores ni del mapa estocástico de enseñanza.

## 5. Verificación numérica independiente
Diferenciación de las integrales cerradas con 65 cifras: máximo |P′|,|R′|,|r′|=1.17e−65 en m=1…9; error máximo de segunda derivada=4.75e−66. Prueba independiente por cuadratura directa de la deformación de una cuerda (128 nodos Gauss-Legendre; diferencias de orden 4; 1200 estados aleatorios físicamente admisibles): 100% de coincidencia de signos de curvatura por encima de 10⁻⁶, para cada una de las cuatro variantes (relajación V, relajación ln V, contraste V y contraste ln V); errores absolutos máximos de curvatura 3.50e−6 y 2.41e−7 (orden de escala variable). No es una comprobación de la implementación tabulada ni de aprendizaje.

## 6. Diagnóstico sobre G7 sin entrenar
Se leen los 25 NPZ preexistentes. A cada enlace de las instantáneas pre-update 499 se le asigna su armónico amortiguado más próximo; se usan sus estados libre y enseñado guardados sin recalcularlos en esa longitud. Restricción principal descrita explícitamente: |L−L*|<0.01 λ_d; subgrupo con al menos un ejemplo activo en la red. No es una nueva simulación ni se afirma que se trate de estados de equilibrio exactamente en L*. Las curvaturas son contrafactuales a estados congelados; los enlaces y redes comparten dependencias. No hacer pruebas de significación por enlace.

En las trayectorias F, 7687/7800 enlaces cerca de un armónico; 4673 de ellos pertenecen a redes con algún maestro activo. Promedio sobre los cuatro ejemplos (incluyendo ceros de intervenciones inactivas).

| Regla evaluada en esos mismos 4673 enlaces | Media 15K | % K>0 | % 0<15K<2 |
|---|---:|---:|---:|
| V | −0.06383 | 51.34 | 51.34 |
| ln V | +0.29915 | 72.50 | 70.85 |
| L (control) | +0.00631 | 60.20 | 60.20 |

Relajación V/log V del estado libre (media de curvaturas) restaura 0 de 4673. En V, 15K geométrico medio=−0.06858; 15K correlación medio=+0.00475; razón de medias de valores absolutos=10.67, no razón universal ni necesariamente el 21 de C15, que corresponde a otro recorte/armónico. F restaura y V repele en el 22.68%; el caso inverso ocurre en 1.52%. En los 7687 enlaces sin excluir redes inactivas las medias son −0.03880 frente a +0.18186, y F restaura 44.07%, es neutra en 39.21%, repele 16.72%. La media de 15K favorece F en las 5 semillas. Para trayectorias L, S, P y R también se calcularon los mismos diagnósticos, incluidos resultados negativos: en los estados de P cerca de un armónico, la media de 15K para V es positiva (+0.15856), y restaura un porcentaje mayor que F (80.26 frente a 70.20). No afirmar ventaja universal de F por estado o trayectoria. Los datos apoyan una diferencia estadística descriptiva de curvaturas en estados de F; no prueban causa suficiente de aprendizaje o de cuantización en una trayectoria desde cero. Las cifras de C15 se acercan pero no se pueden identificar exactamente sin conocer su selección de muestras; no se consultó su script.

## 7. Redacción permitida y cierre
- Las tres reglas de energía parcial, con y sin contraste, comparten los armónicos exactos en el continuo amortiguado. El logaritmo cambia las curvaturas de actualización, no crea esos puntos.
- Relajación V y ln V de un estado tienen la misma dirección: sus diferencias de tasa de convergencia o resultados de red no implican distintas condiciones de signo.
- El contraste V contiene la contribución de curvatura del prefactor energético; F la cancela y repondera los ejemplos mediante la correlación normalizada. El signo de la curvatura de ambas reglas depende de los estados. En estados tardíos de F observados con maestro activo, F tiene una tendencia restauradora más frecuente y una curvatura media positiva; V tiene curvatura media negativa. En ausencia de maestro el sistema contrastivo no restaura.
- El resultado sobre fluctuaciones no es universal ni basta con Eδ²>0. Mantener las condiciones explícitas, el carácter local y los resultados negativos.
- No se ha demostrado una teoría general del rendimiento funcional; no describir la fórmula como gradiente de pérdida ni inferir de este diagnóstico una superioridad universal. No extender a 003 ni a sondeo físico con extremos libres sin pruebas.

Archivos: check_stability.py, check_output.txt, stability_results.json. Los hashes de los 25 NPZ utilizados quedan en los resultados JSON. Para reproducir: ejecutar `python check_stability.py --g7 /ruta/a/G7/runs` con numpy y mpmath. Solo diagnóstico de datos existentes. No se han modificado código original ni manuscrito.
