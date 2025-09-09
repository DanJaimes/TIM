from __future__ import annotations
from ..core.engine import run_simulation

def run_cuatrifasico(wave: str, config_path: str|None) -> None:
    # Map MATLAB entrypoints: CUATRIFASICO_P/SV/SH.m (en .rar aparecen como CUTRIFASICO_*)
    if wave not in {"P","SV","SH"}:
        raise ValueError("wave must be one of: P, SV, SH")
    run_simulation(phases=4, wave=wave, config_path=config_path)
