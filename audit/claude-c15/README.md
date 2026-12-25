# C15 — Auditoría adversarial del planteamiento del primer artículo (Claude)

Informe: [`C15_paper1_framing_audit_claude.md`](C15_paper1_framing_audit_claude.md), versión 2.1.

Las versiones 1 y 2 están en los commits anteriores de esta rama. El §9 del informe enumera los cambios de la 1 a la 2, que respondían a las observaciones de CG y a su auditoría `audit/cg-stability`. El §10 es la fe de erratas de la 2 a la 2.1.

**Veredicto: corregir antes de redactar. Las correcciones son pocas y concretas; no hace falta replantear el artículo.**
- Los armónicos k_r L = mπ son puntos fijos exactos de todas las reglas con derivadas a extremos congelados del continuo. No lo son de la relajación de 003, que mide el estiramiento medio en la red viva.
- En el armónico, la pendiente de la regla es la misma con o sin la respuesta de la red. La derivada de la energía, no: no se anula. Comprobado en 1 158 cuerdas de redes reales de G7.
- V no repele siempre ni ln V atrae siempre:
  - El signo del coeficiente de V sigue al cambio de energía que impone el maestro, cuerda a cuerda en el 95–97 % de los casos.
  - En los estados de la trayectoria P, V restaura más que ln V.
- El salto descendente sí se estudió en el continuo (G1): grupo A 10/24, C2 10/24. La versión 1 decía lo contrario.
- Con la selección de estados de CG se obtienen exactamente sus cifras en las cinco trayectorias de G7.
- La hipótesis propuesta por CG no es refutable tal como está escrita. El informe propone una versión refutable con tres predicciones. Con la corrección de la v2.1, las tres se cumplen a grandes rasgos con los datos existentes, pero son retrodicciones.

**Fe de erratas (v2.1): eliminar el término de energía no basta para que una regla concentre las longitudes.**
- La regla P de G7 no tiene ese término y concentra solo el 21 % de las cuerdas, con distancia media 0,145 λ. V, en los controles del continuo, da 0,124 λ.
- El coeficiente medio de P en sus propios estados es negativo.
- La predicción P3 de la v2 ("las reglas sin término de energía concentran") era falsa como afirmación general. La v2.1 la sustituye: la concentración de cada regla sigue al signo de su coeficiente en los estados que ella misma visita.
- La hipótesis propuesta pasa a tener dos partes. El término de energía explica el fallo de V. Además, para que una regla concentre, lo que queda tras eliminarlo debe devolver las cuerdas al armónico.
- Se corrige también una cifra: V concentra el 19,6–33,3 % de las cuerdas según el control, no el 20–34 %.

**Qué no se hizo.**
- No se tocaron el modelo, el manuscrito, `main` ni las ramas de experimentos.
- No se entrenó nada; ninguna longitud se actualiza.
- No se ejecutó código de otros paquetes.
- La sección J de `c15_math_check.py` vuelve a integrar redes guardadas de G7 con una copia propia de las ecuaciones. Antes comprueba que reproduce los estados guardados.
- `c15b_own_rule_kappa.py` solo lee los estados guardados y el resumen publicado de G7.

## Archivos

| Archivo | Contenido |
|---|---|
| `C15_paper1_framing_audit_claude.md` | Informe, versión 2.1 |
| `c15_math_check.py` → `c15_math_check_output.txt` | Comprobaciones A–K: energía, puntos fijos, coeficientes de estabilidad, relajaciones y 003, contraejemplos, fluctuaciones, ruido multiplicativo, estados guardados de G7, derivada total en redes reales y saltos de G1. Sin cambios desde la v2 |
| `c15b_own_rule_kappa.py` → `c15b_own_rule_kappa_output.txt` | (v2.1) Coeficiente de cada regla de G7 en los estados que ella misma visitó. Antes comprueba que las fórmulas reproducen la señal guardada de cada regla |
| `.gitattributes` | Impide que git cambie los finales de línea |
| `SHA256SUMS` | Hashes de los demás archivos de esta carpeta |

## Datos de entrada

No se incluyen; están en este mismo repositorio.

| Datos | Rama | Commit | Ruta |
|---|---|---|---|
| G7, estados guardados | `experiment/g7-confirmation` | `4c43f6d` | `experiments/g7_confirmation/runs` |
| G7, resumen publicado | `experiment/g7-confirmation` | `4c43f6d` | `experiments/g7_confirmation/G7_results.json` |
| G1, resultados | `experiment/g1-boundary-term-validation` | `ea4fd69` | `experiments/g1_boundary_results.json` |

- Las cifras de los controles del continuo se citan de la rama `experiment/continuous-string-comparison` (commit `b4f66e9`): `experiments/CONTINUUM_CONTROLS.md`, `experiments/CONTINUUM_MECHANISM_CONTROLS.md` y `experiments/observable_ablation.py`.
- La auditoría de CG (`audit/cg-stability`, commit `a6c00f4`) no se usa como entrada. Solo se compara con ella.

## Reproducir

```
python -I -X utf8 c15_math_check.py <experiments/g7_confirmation/runs> <experiments/g1_boundary_results.json> > c15_math_check_output.txt
python -I -X utf8 c15b_own_rule_kappa.py <experiments/g7_confirmation/runs> <experiments/g7_confirmation/G7_results.json> > c15b_own_rule_kappa_output.txt
```

- Sin argumentos, `c15_math_check.py` ejecuta solo las secciones A–H, que no necesitan datos. `c15b_own_rule_kappa.py` necesita los dos argumentos.
- Entorno: Python 3.12.4, NumPy 2.0.0rc2, SciPy 1.13.1, mpmath 1.3.0.
- Tardan unos 35 y 15 segundos, respectivamente.
- Las salidas incluidas se generaron en Windows, con finales de línea CRLF.
