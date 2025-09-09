from __future__ import annotations
import argparse
from .models.bifasico import run_bifasico
from .models.trifasico import run_trifasico
from .models.cuatrifasico import run_cuatrifasico

def main() -> None:
    parser = argparse.ArgumentParser(prog="tim-dinamic", description="TIM_DINAMIC Python runner")
    parser.add_argument("--model", choices=["bifasico", "trifasico", "cuatrifasico"], required=True)
    parser.add_argument("--wave",  choices=["P", "SV", "SH"], required=True)
    parser.add_argument("--config", type=str, default=None, help="Ruta a JSON con parámetros de simulación")
    args = parser.parse_args()

    if args.model == "bifasico":
        run_bifasico(args.wave, args.config)
    elif args.model == "trifasico":
        run_trifasico(args.wave, args.config)
    else:
        run_cuatrifasico(args.wave, args.config)

if __name__ == "__main__":
    main()
