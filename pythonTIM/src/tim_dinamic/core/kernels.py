from __future__ import annotations
import numpy as np
# opcional: from numba import njit

# === Traducciones desde MATLAB pendientes ===
# Colocar aquí las versiones Python de: c1T, c2T, c3T, DeT, Epsilon, F1T, F2T, F3T, H1T, H2T, H3T,
# ISS_T, J1T, J2T, J3T, K1T, K2T, K3T, kssT, lssT, m1F, M1T, m3F, M3T, mssT, nssT, pssT, qssT, Xi, etc.

def compute_effective_properties(phases: int, params: dict) -> dict:
    """Devuelve un diccionario con propiedades efectivas (placeholder).
    Reemplazar por la lógica exacta del MATLAB (teniendo cuidado con 1-based → 0-based y broadcasting).
    """
    vf = np.asarray(params.get("volume_fractions"), dtype=float)
    if abs(vf.sum() - 1.0) > 1e-8:
        raise ValueError("volume_fractions must sum to 1.0")
    # Placeholder: promedios simples; reemplazar con tensores y solución efectiva real.
    eff = {
        "rho_eff": float(np.sum(vf * np.array([m.get("rho", 2500.0) for m in params["materials"]], dtype=float))),
        "c_eff":   float(np.sum(vf * np.array([m.get("c", 4000.0)   for m in params["materials"]], dtype=float))),
    }
    return eff

def forward_wave_response(wave: str, eff: dict, angles_rad: np.ndarray, freq_hz: float) -> np.ndarray:
    """Calcula una respuesta sintética para P/SV/SH (placeholder).
    Reemplazar por las fórmulas provenientes de los scripts BIFASICO_*, TRIFASICO_*, CUATRIFASICO_*.
    """
    if wave == "P":
        base = eff["c_eff"]
    elif wave in {"SV","SH"}:
        base = 0.6 * eff["c_eff"]
    else:
        raise ValueError("unknown wave")
    return base * (1.0 + 0.05*np.cos(2*angles_rad)) * np.ones_like(angles_rad)
