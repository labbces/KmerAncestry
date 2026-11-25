#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
checkflags.py - confere se cada .job chama o .py com flags que existem.

POR QUE ISTO EXISTE
-------------------
O catalogs.job passava `--k-values`, e o catalogs.py so aceita `--ks`. Nada
avisa: o argparse so reclama quando o job roda, na fila, depois de o estagio
inteiro ter sido submetido. E a mensagem que sai aponta para o VALOR
("non-integer value: 7 19 31") quando o problema era o nome da opcao.

Esta conferencia custa milissegundos e roda antes de qualquer submissao.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

RAIZ = Path(__file__).resolve().parent


def opcoes_do_script(py: Path) -> set:
    s = py.read_text(encoding="utf-8", errors="replace")
    o = set(re.findall(r'add_argument\(\s*"(--[a-zA-Z0-9-]+)"', s))
    o |= set(re.findall(r"add_argument\(\s*'(--[a-zA-Z0-9-]+)'", s))
    return o


def flags_do_job(job: Path):
    """So as linhas que montam argumentos - nao as de mensagem ao usuario."""
    flags = set()
    for linha in job.read_text(encoding="utf-8", errors="replace").splitlines():
        nu = linha.strip()
        if nu.startswith("#") or nu.startswith("echo") or nu.startswith("kamces_die"):
            continue
        # LINHA DE R NAO E LINHA DE PYTHON. O hist.job chama os dois no mesmo
        # arquivo, e sem esta linha as flags do Rscript (--quiet, --vanilla)
        # eram cobradas do hist_kmers.py - um falso positivo que barrava o
        # pre-voo de TODOS os estagios.
        if re.search(r"\bRscript\b|\$STAGES/\w+\.R\b", linha):
            continue
        if not re.search(r"ARGS\+?=|ARGS=\(|python3|\$STAGES", linha) and \
           "--" not in linha:
            continue
        if "ARGS" in linha or "$STAGES" in linha or "python3" in linha:
            flags |= set(re.findall(r"(?<![\w-])(--[a-zA-Z0-9-]+)", linha))
    return flags


def main() -> int:
    problemas = 0
    for job in sorted(RAIZ.glob("*.job")):
        texto = job.read_text(encoding="utf-8", errors="replace")
        alvos = set(re.findall(r"\$STAGES/(\w+)\.py", texto))
        if not alvos:
            continue
        aceitas = set()
        for a in alvos:
            py = RAIZ / (a + ".py")
            if py.exists():
                aceitas |= opcoes_do_script(py)
        if not aceitas:
            continue
        ruins = sorted(f for f in flags_do_job(job)
                       if f not in aceitas and f != "--help")
        if ruins:
            problemas += 1
            print("  %-20s chama %s" % (job.name,
                                        ", ".join(sorted(a + ".py" for a in alvos))))
            print("    flag inexistente: %s" % ", ".join(ruins))
            print("    aceitas         : %s" % ", ".join(sorted(aceitas)))
    if problemas:
        print("\n  %d job(s) com flag que o script nao aceita." % problemas)
        return 1
    print("  flags dos .job conferem com os .py")
    return 0


if __name__ == "__main__":
    sys.exit(main())
