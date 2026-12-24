# C12 — Auditoría independiente de G10 (Claude)

Informe: [`C12_g10_audit_claude.md`](C12_g10_audit_claude.md). La versión HTML, `C12_g10_audit_claude.html`, se lee mejor descargada.

**Decisión: abandonar la lectura "F es una aproximación útil del gradiente de la tarea, quizá precondicionada".**
- El gradiente exacto de G10 es correcto. Lo comprobé con un segundo método (modo directo), con una diferencia de 9·10⁻¹³ como mucho, y con diferencias finitas.
- La semilla 60413 se reproduce desde cero, con un error de 4·10⁻¹¹ como mucho. La tabla del informe de G10 sale igual desde los arrays de las 5 semillas.
- F apunta cuesta arriba en el 30–54 % de las redes con señal. Ningún precondicionador definido positivo puede convertir eso en bajada.
- El coseno medio de F con el gradiente va de −0,013 a +0,037, igual que el de L.
- La asimetría del Jacobiano no explica la alineación baja:
  - la parte de las cuerdas casi desaparece cuando las longitudes llegan a los armónicos;
  - al final domina el desafinado de cada lección;
  - un estimador que ignora la asimetría sigue alineado a 0,99 con el gradiente en los estados estacionarios.
- Queda abierto si F sigue el gradiente medio sobre muestras: G10 compara muestra a muestra y no lo prueba.
- Lo demostrado y lo abierto están separados en el §6 del informe.

**Qué no se hizo.**
- No se tocaron el modelo, el manuscrito, `main` ni las ramas de experimentos.
- No se entrenó nada ni se diseñaron experimentos nuevos.
- No se ejecutó código de CG.

## Archivos

| Archivo | Contenido |
|---|---|
| `C12_g10_audit_claude.md` / `.html` | Informe |
| `c12_gradient_check.py` → `c12_gradient_check_output.txt` | Puntos 1 y 2: derivadas de las tablas, repetición de la semilla 60413 desde cero, gradiente en modo directo frente al de CG y frente a diferencias finitas, prueba de un paso, Jacobiano, respuesta estacionaria |
| `c12_analysis.py` → `c12_analysis_output.txt` | Puntos 3–5 sobre las 5 semillas: tabla del informe de G10, prueba de igual norma, alineación por semillas, precondicionado, asimetría y armónicos |
| `c12_build_html.py` | Genera el HTML a partir del Markdown |
| `SHA256SUMS` | Hashes de todos los archivos de esta carpeta |

## Datos de entrada

No se incluyen; están en este mismo repositorio.

| Datos | Rama | Commit | Carpeta |
|---|---|---|---|
| G10 (incluye copias de G7) | `experiment/g10-exact-gradient` | `794a907` | `audit/g10-exact-gradient` |

Hay que reconstruir `G10_audit_data.zip` a partir de sus 16 partes, como indica su README, y extraerlo en una carpeta aparte.

## Reproducir

```
python -X utf8 c12_gradient_check.py <carpeta con G10_audit_data extraído> <audit/g10-exact-gradient>
python -X utf8 c12_analysis.py <carpeta con G10_audit_data extraído> <audit/g10-exact-gradient>
python -X utf8 c12_build_html.py .
```

**Entorno:** Python 3.12.4, NumPy 2.0.0rc2, SciPy 1.13.1.

`c12_gradient_check.py` tarda unos 3 minutos; los demás, segundos.
