# tim-dinamic

Traducción a Python del proyecto **TIM_DINAMIC** (MATLAB) para simular propagación de ondas y propiedades efectivas
en medios compuestos con inclusiones (bi-/tri-/cuatrifásico) para modos **P, SV y SH**.

## Instalar (modo editable)
```bash
pip install -e .
```

## Ejecutar
```bash
tim-dinamic --model bifasico --wave P --config examples/example_config.json
```

## Estructura
- `src/tim_dinamic/cli.py`: CLI y orquestación.
- `src/tim_dinamic/models/`: entradas por modo y número de fases (bifásico/trifásico/cuatrifásico × P/SV/SH).
- `src/tim_dinamic/core/`: utilerías portadas desde MATLAB (`c1T`, `DeT`, `Epsilon`, `Xi`, etc.).
- `tests/`: pruebas de equivalencia y regresión numérica.

> **Nota**: El código core está con *stubs* `NotImplementedError` listos para pegar la lógica MATLAB traducida.
Se recomienda vectorizar y considerar `@numba.njit` donde convenga.
