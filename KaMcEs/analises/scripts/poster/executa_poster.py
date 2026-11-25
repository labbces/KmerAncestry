# -*- coding: utf-8 -*-
"""Gera todas as figuras do pôster em figuras/poster/. Uso: python scripts/poster/executa_poster.py"""
import subprocess
import sys
from pathlib import Path

AQUI = Path(__file__).resolve().parent
for s in sorted(AQUI.glob("p[0-9][0-9]_*.py")):
    print(f"\n== {s.name}", flush=True)
    if subprocess.run([sys.executable, s.name], cwd=AQUI).returncode:
        sys.exit(f"{s.name} terminou com erro")
