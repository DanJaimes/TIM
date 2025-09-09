from __future__ import annotations
from ..core.engine import run_simulation

def run_bifasico(wave: str, config_path: str|None) -> None:
    # Map MATLAB entrypoints: BIFASICO_P/SV/SH.m
    if wave not in {"P","SV","SH"}:
        raise ValueError("wave must be one of: P, SV, SH")
    run_simulation(phases=2, wave=wave, config_path=config_path)
