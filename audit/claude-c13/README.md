# C13 — Auditoría independiente de G12a (Claude)

Informe: [`C13_g12a_audit_claude.md`](C13_g12a_audit_claude.md). La versión HTML, `C13_g12a_audit_claude.html`, se lee mejor descargada.

**Decisión: cerrar la investigación y reformular el manuscrito. F afina mejor; no está demostrado que aprenda XOR mejor.**
- La identidad F = A + B de G12a es exacta si se promedian solo los ejemplos activos. Promediar los cuatro cambia el tamaño de A y de B, pero no F ni las inversiones de signo.
- Las señales, los pasos y las evaluaciones de G11, y todas las cifras de G12a, se reproducen con código propio. Solo 7 recuentos difieren en una unidad, por enlaces justo en la tolerancia de 10⁻¹².
- La comparación a igual movimiento es robusta: 13 de 13 colecciones con tres medidas del movimiento. Pero mide cuánto se afina cada cuerda dentro de su cuenca, no el avance en XOR.
- En un paso, la ventaja de F es sobre todo de dirección. En entrenamiento (G8), la dirección de L con los tamaños de F logra casi lo mismo que F: 107 redes perfectas frente a 109.
- Si cada cuerda se lleva a su armónico, 99 de las 120 redes iniciales de G11 ya resuelven XOR. De las redes que F resuelve en G11 y otra regla no, entre el 85 % y el 89 % acaban con esa otra regla en una estructura que bastaba con afinar.
- Una comparación A frente a F desde G11-L no es indispensable: mediría otra vez afinación.
- Lo demostrado y lo abierto están separados en el §6 del informe.

**Qué no se hizo.**
- No se tocaron el modelo, el manuscrito, `main` ni las ramas de experimentos.
- No se entrenó nada ni se integraron trayectorias de aprendizaje nuevas.
- No se ejecutó código de G11 ni de G12a.

## Archivos

| Archivo | Contenido |
|---|---|
| `C13_g12a_audit_claude.md` / `.html` | Informe |
| `c13_verify.py` → `c13_verify_output.txt` | Puntos 1–3: integridad, señales y pasos de G11, descomposición, cifras de G12a, igualación del movimiento, sensibilidad y análisis post hoc |
| `c13_eval.py` → `c13_eval_output.txt`, `c13_eval_summary.json` | Puntos 2 y 4: evaluaciones de G11 con las redes congeladas y proyección a los armónicos (G7, G8 y G11) |
| `c13_build_html.py` | Genera el HTML a partir del Markdown |
| `.gitattributes` | Impide que git cambie los finales de línea |
| `SHA256SUMS` | Hashes de los demás archivos de esta carpeta |

## Datos de entrada

No se incluyen; están en este mismo repositorio.

| Datos | Rama | Commit | Carpeta |
|---|---|---|---|
| G12a, con los estados de G11 | `audit/g12a-covariance` | `0435439` | `audit/g12a` |
| G7, longitudes finales de L | `experiment/g7-confirmation` | `4c43f6d` | `experiments/g7_confirmation/runs` |
| Paquete de C10 (`compact.npz`) | `audit/astra-g5-g8` | `d1339aa` | `audit/astra-g5-g8` |

Hay que extraer la carpeta de G12a sin convertir los finales de línea, por ejemplo con `git -c core.autocrlf=false archive`. Si no, en Windows fallan 17 de los hashes de su `SHA256SUMS`.

## Reproducir

```
python -I -X utf8 c13_verify.py <audit/g12a> <experiments/g7_confirmation/runs> > c13_verify_output.txt
python -I -X utf8 c13_eval.py <audit/g12a> <audit/astra-g5-g8/compact.npz> c13_eval_summary.json > c13_eval_output.txt
python -X utf8 c13_build_html.py .
```

**Entorno:** Python 3.12.4, NumPy 2.0.0rc2, SciPy 1.13.1.

`c13_eval.py` tarda unos 4 minutos; los demás, segundos.
