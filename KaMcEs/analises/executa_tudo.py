# -*- coding: utf-8 -*-
"""Roda todos os scripts na ordem. Uso: python executa_tudo.py [caminho do Rscript]"""
import shutil
import subprocess
import sys
from pathlib import Path

AQUI = Path(__file__).resolve().parent / "scripts"
rscript = sys.argv[1] if len(sys.argv) > 1 else shutil.which("Rscript")
if not rscript:
    sys.exit("Rscript não encontrado: informe o caminho (ver README)")
for pasta in ("figuras", "tabelas"):
    (AQUI.parent / pasta).mkdir(exist_ok=True)
for s in sorted(AQUI.glob("[0-9][0-9]_*")):
    print(f"\n== {s.name}", flush=True)
    r = subprocess.run([rscript if s.suffix == ".R" else sys.executable, s.name], cwd=AQUI)
    if r.returncode:
        sys.exit(f"{s.name} terminou com erro")
