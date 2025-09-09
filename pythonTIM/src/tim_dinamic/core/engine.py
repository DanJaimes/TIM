from __future__ import annotations
import json
from pathlib import Path
import numpy as np

from .kernels import compute_effective_properties, forward_wave_response

def run_simulation(phases: int, wave: str, config_path: str|None) -> None:
    params = {}
    if config_path:
        params = json.loads(Path(config_path).read_text(encoding="utf-8"))
    # Defaults (to be adjusted to match MATLAB scripts)
    params.setdefault("frequency_hz", 1000.0)
    params.setdefault("angles_deg", [0.0, 15.0, 30.0, 45.0, 60.0, 75.0, 90.0])
    params.setdefault("volume_fractions", [0.5, 0.5] if phases==2 else ([0.33,0.33,0.34] if phases==3 else [0.25]*4))
    params.setdefault("materials", [{} for _ in range(phases)])

    # 1) Propiedades efectivas (traducción de c1T/c2T/c3T, DeT, etc.)
    eff = compute_effective_properties(phases, params)

    # 2) Respuesta de onda (P/SV/SH) en función de ángulo/frecuencia
    angles = np.deg2rad(np.asarray(params["angles_deg"], dtype=float))
    freq   = float(params["frequency_hz"])
    resp = forward_wave_response(wave, eff, angles, freq)

    # 3) Resultados de consola (placeholder — reemplazar por graficación / guardado CSV)
    print("=== TIM_DINAMIC (Python) ===")
    print(f"Fases: {phases}, Onda: {wave}, f = {freq} Hz")
    print("Ángulos [deg]:", params["angles_deg"])
    print("Respuesta (placeholder):", resp[:min(5, resp.size)], "... ({} pts)".format(resp.size))
