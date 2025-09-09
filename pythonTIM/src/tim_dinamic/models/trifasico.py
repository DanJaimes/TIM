from __future__ import annotations
from ..core.engine import run_simulation

def run_trifasico(wave: str, config_path: str|None) -> None:
    # Map MATLAB entrypoints: TRIFASICO_P/SV/SH.m
    if wave not in {"P","SV","SH"}:
        raise ValueError("wave must be one of: P, SV, SH")
    run_simulation(phases=3, wave=wave, config_path=config_path)
