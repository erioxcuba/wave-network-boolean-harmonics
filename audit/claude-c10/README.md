# C10 — Auditoría de Claude de G5–G8, fundamento matemático y diseño de G9

Carpeta independiente de auditoría.
- **Qué no se tocó.** No modifica el modelo original, el manuscrito, `main` ni las ramas de los experimentos anteriores.
- **Qué no se hizo.** No hay entrenamientos nuevos: todo se calcula desde los archivos ya publicados de G7, G8 y del paquete de Astra. **G9 no se ha ejecutado.**

## Documentos

| Archivo | Contenido |
|---|---|
| `C10_astra_audit_claude.md` / `.html` | Auditoría adversarial de G5–G8, con veredicto REFORMULAR. Tiene una adenda del 24 dic 2026 (§0) y §8 actualizado; el resto, sin cambios |
| `C10b_taught_state_math.md` / `.html` | Fundamento matemático de la ponderación por el estado con maestro, separando lo demostrado de lo observado |
| `G9_design_draft.md` / `.html` | Diseño propuesto de G9: borrador, no congelado y **no ejecutado**; necesita permiso explícito |
| `figures/` | Seis figuras en PNG y SVG, cada una con un CSV de los números que dibuja |

El HTML enlaza las figuras con rutas relativas (`figures/…`). Para verlas, abrid el HTML desde una copia local de esta carpeta.

## Scripts y salidas

**Análisis de C10.** Son cuatro, los que lista §8 del informe:

| Script | Salidas | Tiempo aprox. |
|---|---|---|
| `c10_math_check.py` | `c10_math_check_output.txt` | ~1 s |
| `c10_data_check.py` | `c10_data_check_output.txt`, `c10_controlA_summary.json` | ~15 s |
| `c10_frame_check.py` | `c10_frame_check_output.txt` | ~5 s |
| `c10_eval_check.py` | `c10_eval_check_output.txt` | ~37 min (2204 s) |

**Adenda del 24 dic 2026:**

| Script | Salidas | Tiempo aprox. |
|---|---|---|
| `c10_taught_state_check.py` | `c10_taught_state_check_output.txt`, `c10_taught_state_summary.json` | ~5 s |
| `g9_design_numbers.py` | `g9_design_numbers_output.txt` | ~1 s |
| `c10_figures.py` | `figures/*` | ~10 s |
| `c10_build_html.py` | `*.html` | < 1 s |

**Dependencia.** `c8_stats.py` es una copia sin cambios de `audit/c8_stats.py` de la rama `audit/claude-c8`, con el mismo SHA-256. La importa `c10_data_check.py`.

**Corrección.** En el mensaje de entrega de C10 dije "cinco scripts `c10_*.py`", pero eran cuatro. Con la adenda hay cinco scripts de análisis (`c10_*_check.py`), más dos de figuras y HTML y uno de diseño.

Los tiempos son aproximados, de mi ejecución en Windows 11; solo `c10_eval_check.py` mide el suyo.

## Entorno
- Python 3.12.4, NumPy 2.0.0rc2, SciPy 1.13.1, mpmath 1.3.0 y matplotlib 3.9.0.
- No hace falta compilar `forward.so`: `c10_eval_check.py` usa un integrador propio en NumPy.

## Datos de entrada
Todo está en este mismo repositorio y se lee sin modificar:

| Qué | Rama | Commit | Carpeta |
|---|---|---|---|
| Paquete de Astra | `audit/astra-g5-g8` | `d1339aa` | `audit/astra-g5-g8` |
| G7 | `experiment/g7-confirmation` | `4c43f6d` | `experiments/g7_confirmation` |
| G8 | `experiment/g8-direction-size` | `a51e9ad` | `experiments/g8_direction_size` |

## Reproducción
Desde la raíz de un clon del repositorio, en Git Bash o en cualquier shell POSIX:

```bash
git fetch origin audit/claude-c10 audit/astra-g5-g8 experiment/g7-confirmation experiment/g8-direction-size
git worktree add --detach ../c10_astra d1339aa
git worktree add --detach ../c10_g7 4c43f6d
git worktree add --detach ../c10_g8 a51e9ad
git worktree add --detach ../c10_audit origin/audit/claude-c10
cd ../c10_audit/audit/claude-c10
A=../../../c10_astra/audit/astra-g5-g8
G7=../../../c10_g7/experiments/g7_confirmation
G8=../../../c10_g8/experiments/g8_direction_size
sha256sum -c SHA256SUMS                                  # integridad de esta carpeta
python -X utf8 c10_math_check.py                     > c10_math_check_output.txt
python -X utf8 c10_data_check.py "$A" "$G7" "$G8"    > c10_data_check_output.txt     # también escribe c10_controlA_summary.json
python -X utf8 c10_frame_check.py "$G7" "$G8"        > c10_frame_check_output.txt
python -X utf8 c10_eval_check.py "$A"                > c10_eval_check_output.txt     # ~37 min
python -X utf8 c10_taught_state_check.py "$G7" "$G8" c10_taught_state_summary.json > c10_taught_state_check_output.txt
python -X utf8 g9_design_numbers.py                  > g9_design_numbers_output.txt
python -X utf8 c10_figures.py "$G8" figures          # lee los dos .json y c10_eval_check_output.txt de esta carpeta
python -X utf8 c10_build_html.py .
git diff --stat                                          # debería no mostrar diferencias, salvo el tiempo total de c10_eval_check
```

**Qué cabe esperar al regenerar.**
- **Las salidas de texto** deberían coincidir línea a línea. La excepción es el tiempo total de `c10_eval_check.py` y, en otra plataforma, alguna última cifra decimal.
- **Las imágenes** pueden diferir en bytes según la versión de matplotlib y las fuentes instaladas, aunque los CSV sean idénticos.
- **Las sumas de `SHA256SUMS`** se calcularon sobre los archivos con fin de línea LF. `.gitattributes` impide que git los convierta al hacer checkout en Windows.
- **En Windows**, la redirección `>` escribe las salidas con CRLF. Para compararlas, usad `git diff --ignore-cr-at-eol`.

## Qué no contiene
- **Ningún entrenamiento nuevo ni código de G9.** El diseño está en `G9_design_draft.md` y espera vuestra evaluación y permiso.
- **Ningún análisis de novedad bibliográfica.** Las limitaciones están en §7 de C10 y en §7 de C10b.
