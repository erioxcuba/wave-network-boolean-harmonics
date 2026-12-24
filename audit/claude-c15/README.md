# C15 — Auditoría adversarial del planteamiento del primer artículo (Claude)

Informe: [`C15_paper1_framing_audit_claude.md`](C15_paper1_framing_audit_claude.md), versión 2.

La versión 1 está en el commit anterior de esta rama. El §9 del informe enumera los cambios y su motivo: las observaciones de CG y su auditoría `audit/cg-stability`.

**Veredicto: corregir antes de redactar. Las correcciones son pocas y concretas; no hace falta replantear el artículo.**
- Los armónicos k_r L = mπ son puntos fijos exactos de todas las reglas con derivadas a extremos congelados del continuo. No lo son de la relajación de 003, que mide el estiramiento medio en la red viva.
- En el armónico, la pendiente de la regla es la misma con o sin la respuesta de la red. La derivada de la energía, no: no se anula. Comprobado en 1 158 cuerdas de redes reales de G7.
- V no repele siempre ni ln V atrae siempre:
  - El signo del coeficiente de V sigue al cambio de energía que impone el maestro, cuerda a cuerda en el 95–97 % de los casos.
  - En los estados de la trayectoria P, V restaura más que ln V.
- El salto descendente sí se estudió en el continuo (G1): grupo A 10/24, C2 10/24. La versión 1 decía lo contrario.
- Con la selección de estados de CG se obtienen exactamente sus cifras en las cinco trayectorias de G7.
- La hipótesis propuesta por CG no es refutable tal como está escrita. El informe propone una versión refutable con tres predicciones; las tres se cumplen con los datos existentes, pero son retrodicciones.

**Qué no se hizo.**
- No se tocaron el modelo, el manuscrito, `main` ni las ramas de experimentos.
- No se entrenó nada; ninguna longitud se actualiza.
- No se ejecutó código de otros paquetes.
- La sección J vuelve a integrar redes guardadas de G7 con una copia propia de las ecuaciones. Antes comprueba que reproduce los estados guardados.

## Archivos

| Archivo | Contenido |
|---|---|
| `C15_paper1_framing_audit_claude.md` | Informe, versión 2 |
| `c15_math_check.py` → `c15_math_check_output.txt` | Comprobaciones A–K: energía, puntos fijos, coeficientes de estabilidad, relajaciones y 003, contraejemplos, fluctuaciones, ruido multiplicativo, estados guardados de G7, derivada total en redes reales y saltos de G1 |
| `.gitattributes` | Impide que git cambie los finales de línea |
| `SHA256SUMS` | Hashes de los demás archivos de esta carpeta |

## Datos de entrada

No se incluyen; están en este mismo repositorio.

| Datos | Rama | Commit | Ruta |
|---|---|---|---|
| G7, estados guardados | `experiment/g7-confirmation` | `4c43f6d` | `experiments/g7_confirmation/runs` |
| G1, resultados | `experiment/g1-boundary-term-validation` | `ea4fd69` | `experiments/g1_boundary_results.json` |

La auditoría de CG (`audit/cg-stability`, commit `a6c00f4`) no se usa como entrada. Solo se compara con ella.

## Reproducir

```
python -I -X utf8 c15_math_check.py <experiments/g7_confirmation/runs> <experiments/g1_boundary_results.json> > c15_math_check_output.txt
```

- Sin argumentos se ejecutan solo las secciones A–H, que no necesitan datos.
- Entorno: Python 3.12.4, NumPy 2.0.0rc2, SciPy 1.13.1, mpmath 1.3.0.
- Tarda unos 35 segundos.
- La salida incluida se generó en Windows, con finales de línea CRLF.
