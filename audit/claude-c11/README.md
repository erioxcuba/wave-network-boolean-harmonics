# C11 — Auditoría independiente de G9 (Claude)

Informe: [`C11_g9_audit_claude.md`](C11_g9_audit_claude.md). La versión HTML, `C11_g9_audit_claude.html`, se lee mejor descargada.

**Veredicto: CIERRE CONDICIONADO.**
- G9 se reproduce entero con código independiente.
- Según las reglas congeladas del protocolo, la hipótesis "la ventaja de F viene de pesar por el estado con maestro" recibe **apoyo parcial**. El peso 1/D_t solo ayuda junto con 1/D_s:
  - LT − LM = +6,7 puntos, con p de Holm 0,129;
  - LF − LS = +70,4 puntos, con p de Holm 0,008.
- Barajar los pesos no empeora los resultados (LSH 174 frente a LT 159).
- Ninguna regla más simple es no inferior a F.
- Las condiciones del cierre son documentales; están en el §5.3 del informe.

**Qué no se hizo.**
- No se tocaron el modelo, el manuscrito, `main` ni las ramas de experimentos.
- No se entrenó nada.
- No se ejecutó código de CG.

## Archivos

| Archivo | Contenido |
|---|---|
| `C11_g9_audit_claude.md` / `.html` | Informe final |
| `c11_math_check.py` → `c11_math_check_output.txt`, `c11_math_summary.json` | C11.1: identidades exactas (sympy), geometría de las cuencas certificada con intervalos (mpmath), contraejemplos y descriptivos sobre estados de G7 y G8 |
| `c11_conflict_check.py` → `c11_conflict_check_output.txt` | Conflictos entre ejemplos en los estados de G8 (§1.8) |
| `c11_verify_runs.py` → `c11_verify_runs_g8_output.txt` | Validación del método de verificación sobre G8 (semilla 73129) |
| `c11_verify_g9.py` → `c11_verify_g9_output.txt` | C11.2–C11.3 sobre el paquete de G9 |
| `c11_stats.py` → `c11_stats_g9_output.txt`, `c11_stats_g9.json`, `c11_stats_selftest_output.txt` | C11.4: estadística con el protocolo congelado y su autoprueba |
| `c11_build_html.py` | Genera el HTML a partir del Markdown |
| `SHA256SUMS` | Hashes de todos los archivos de esta carpeta |

## Datos de entrada

No se incluyen; están en este mismo repositorio.

| Datos | Rama | Commit | Carpeta |
|---|---|---|---|
| G7 | `experiment/g7-confirmation` | `4c43f6d` | `experiments/g7_confirmation` |
| G8 | `experiment/g8-direction-size` | `a51e9ad` | `experiments/g8_direction_size` |
| G9 | `experiment/g9-c11-audit` | `b980786` | `audit/g9-c11` |

Para G9 hay que reconstruir `G9_all_final_states.zip` a partir de sus partes, como indica su README, y extraerlo en una carpeta aparte.

## Reproducir

```
python -X utf8 c11_math_check.py <G7 experiments/g7_confirmation> <G8 experiments/g8_direction_size> c11_math_summary.json
python -X utf8 c11_conflict_check.py <G8 experiments/g8_direction_size>
python -X utf8 c11_verify_runs.py <G8 experiments/g8_direction_size> 73129 LL,LF,FL,FF --tables
python -X utf8 c11_verify_g9.py <audit/g9-c11> <carpeta con G9_all_final_states extraído> <G8 experiments/g8_direction_size>
python -X utf8 c11_stats.py --selftest <G8 experiments/g8_direction_size>
python -X utf8 c11_stats.py --g9 <carpeta con G9_all_final_states extraído> c11_stats_g9.json
python -X utf8 c11_build_html.py .
```

**Entorno:** Python 3.12.4, NumPy 2.0.0rc2, SciPy 1.13.1, mpmath 1.3.0, sympy 1.13.1.

`c11_verify_g9.py` tarda unos 10 minutos; los demás, segundos.
