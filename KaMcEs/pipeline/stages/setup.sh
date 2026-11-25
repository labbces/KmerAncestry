#!/bin/bash
# =============================================================================
# setup.sh - dependencias Python do KaMcEs.
#
#   ./kamces setup --venv-sourmash   RECOMENDADO: venv a partir do python do
#                                    modulo sourmash, herdando o sourmash e
#                                    acrescentando pyarrow e scipy
#   ./kamces setup --venv            venv a partir do MODULE_PYTHON (isolado)
#   ./kamces setup                   instala em py_pkgs (pip install --target)
#   ./kamces setup --diagnose        mostra o erro REAL de um import quebrado
#
# Rode no NO DE LOGIN: precisa de rede.
#
# Por que --venv e o caminho recomendado:
# 'pip install --target' apenas descompacta os wheels num diretorio. Funciona
# bem para pacotes puros e para o pyarrow, mas quebra com frequencia em scipy,
# que carrega extensoes compiladas e traz a propria OpenBLAS - e ai convive mal
# com o numpy do sistema que continua visivel no sys.path. O sintoma e exato:
#   "The `scipy` install you are using seems to be broken,
#    (extension modules cannot be imported)"
# Um venv resolve porque e um sys.path limpo, com um unico numpy.
# =============================================================================
. "${KAMCES_LIB:-$(dirname "$0")/../lib}/common.sh"
set -uo pipefail

MODO="target"
HERANCA="no"
BASE_MOD=""
PACOTES=()
while [ $# -gt 0 ]; do
    case "$1" in
        --venv)          MODO="venv" ;;
        --venv-sourmash) MODO="venv"; HERANCA="yes"; BASE_MOD="sourmash" ;;
        --heranca)       HERANCA="yes" ;;
        --target)        MODO="target" ;;
        --diagnose)      MODO="diagnose" ;;
        *)               PACOTES+=("$1") ;;
    esac
    shift
done

# Qual python serve de base para o venv. Com --venv-sourmash usamos o do
# modulo sourmash: e o unico que tem a API do sourmash importavel.
if [ "$BASE_MOD" = "sourmash" ]; then
    kamces_load_module "$MODULE_SOURMASH"
    [ "${#PACOTES[@]}" -eq 0 ] && PACOTES=(pyarrow)
else
    kamces_load_module "$MODULE_PYTHON"
    [ "${#PACOTES[@]}" -eq 0 ] && PACOTES=(pyarrow sourmash)
fi

PY_BASE="$(command -v python3)"
echo "=============================================================="
echo " KaMcEs setup  [$MODO]"
echo " python3 : $PY_BASE  ($(python3 --version 2>&1))"
echo "=============================================================="

# ---------------------------------------------------------------- diagnose --
if [ "$MODO" = "diagnose" ]; then
    kamces_python_env
    echo " python3 efetivo : $(command -v python3)"
    echo " PYTHONPATH      : ${PYTHONPATH:-(vazio)}"
    echo " VIRTUAL_ENV     : ${VIRTUAL_ENV:-(nenhum)}"
    echo " glibc           : $(ldd --version 2>/dev/null | head -1)"
    echo
    python3 - <<'PYDIAG'
import sys, traceback, importlib, pathlib
print(" sys.path:")
for p in sys.path:
    print("   %s" % (p or "(cwd)"))
print()
for mod in ("numpy", "scipy", "pyarrow", "sourmash"):
    try:
        m = importlib.import_module(mod)
        print(" %-9s OK    %-10s %s" % (mod, getattr(m, "__version__", "?"),
                                        getattr(m, "__file__", "")))
    except Exception:
        print(" %-9s FALHA - traceback real:" % mod)
        traceback.print_exc()
        print()

# numpy duplicado no sys.path e a causa mais comum do scipy "quebrado"
vistos = []
for p in sys.path:
    if not p:
        continue
    d = pathlib.Path(p) / "numpy"
    if d.is_dir():
        vistos.append(str(d))
if len(vistos) > 1:
    print(" ATENCAO: %d instalacoes de numpy visiveis ao mesmo tempo:" % len(vistos))
    for v in vistos:
        print("   %s" % v)
    print(" Isso costuma ser exatamente a causa. Use:  ./kamces setup --venv")
PYDIAG
    echo
    echo " Se aparecer 'libopenblas' ou 'undefined symbol', e conflito de"
    echo " bibliotecas entre numpy/scipy. A saida limpa e:  ./kamces setup --venv"
    exit 0
fi

# -------------------------------------------------------------------- venv --
if [ "$MODO" = "venv" ]; then
    : "${KAMCES_VENV:?defina KAMCES_VENV no config.sh}"
    if [ -x "$KAMCES_VENV/bin/python3" ]; then
        # Reaproveitar um venv criado a partir de OUTRO python e a armadilha:
        # voce pede --venv-sourmash, ele reusa o venv antigo do MODULE_PYTHON,
        # e o sourmash continua ausente. Comparamos a base antes.
        venv_home="$(sed -n 's/^home = //p' "$KAMCES_VENV/pyvenv.cfg" 2>/dev/null)"
        base_home="$(dirname "$PY_BASE")"
        if [ -n "$venv_home" ] && [ "$venv_home" != "$base_home" ]; then
            echo " ERRO: o venv em $KAMCES_VENV foi criado a partir de outro python."
            echo "   venv  : $venv_home"
            echo "   pedido: $base_home"
            echo " Recrie:"
            echo "   rm -rf $KAMCES_VENV && ./kamces setup $* "
            exit 1
        fi
        echo " venv ja existe: $KAMCES_VENV (mesma base, reaproveitando)"
        echo " para recriar do zero:  rm -rf $KAMCES_VENV"
    else
        VENV_ARGS=()
        if [ "$HERANCA" = "yes" ]; then
            # --system-site-packages: o venv ENXERGA os pacotes do python base.
            # E o que faz o sourmash do modulo continuar importavel sem
            # precisar recompilar nada.
            VENV_ARGS+=(--system-site-packages)
        fi
        echo ">> criando venv em $KAMCES_VENV  (base: $PY_BASE${HERANCA:+, herdando site-packages})"
        "$PY_BASE" -m venv "${VENV_ARGS[@]}" "$KAMCES_VENV" \
            || kamces_die "falhou criar o venv"
    fi
    VPY="$KAMCES_VENV/bin/python3"
    echo ">> atualizando pip"
    "$VPY" -m pip install --upgrade pip setuptools wheel >/dev/null 2>&1
    echo ">> instalando: ${PACOTES[*]}"
    "$VPY" -m pip install --upgrade "${PACOTES[@]}"
    rc=$?
    echo
    echo ">> conferindo os imports DENTRO do venv"
    "$VPY" - <<'PYCHECK'
import importlib
ruins = []
for mod in ("pyarrow", "numpy", "scipy", "sourmash"):
    try:
        m = importlib.import_module(mod)
        print("   %-10s OK    %-10s" % (mod, getattr(m, "__version__", "?")))
    except Exception as e:
        print("   %-10s FALHA %s" % (mod, e))
        causa = e.__cause__ or e.__context__
        n = 0
        while causa is not None and n < 4:
            print("              causa: %s: %s" % (type(causa).__name__, causa))
            causa = causa.__cause__ or causa.__context__
            n += 1
        ruins.append(mod)
raise SystemExit(1 if ruins else 0)
PYCHECK
    rc=$?
    echo
    if [ "$rc" -eq 0 ]; then
        echo " Pronto. O venv passa a ser usado automaticamente por todos os"
        echo " estagios (o py_pkgs sai do PYTHONPATH quando o venv existe)."
        echo " Confirme no no de execucao:  ./kamces doctor"
    else
        echo " Ainda ha pendencias - veja acima."
        if [ "$HERANCA" != "yes" ]; then
            echo
            echo "  Se o que falhou foi o sourmash (compilacao Rust, sem wheel"
            echo "  para esta versao de Python), use o venv que HERDA o modulo:"
            echo "      rm -rf $KAMCES_VENV"
            echo "      ./kamces setup --venv-sourmash"
        fi
    fi
    exit "$rc"
fi

# ------------------------------------------------------------------ target --
echo " destino : $PY_PKGS"
echo " pacotes : ${PACOTES[*]}"
mkdir -p "$PY_PKGS" || kamces_die "nao consegui criar $PY_PKGS"

falhas=()
for pkg in "${PACOTES[@]}"; do
    echo; echo ">> $pkg"
    if python3 -m pip install --upgrade --target="$PY_PKGS" "$pkg"; then
        echo "   instalado"
    else
        echo "   FALHOU"; falhas+=("$pkg")
    fi
done

echo; echo ">> conferindo os imports com o mesmo interpretador"
kamces_python_env
python3 - <<'PYCHECK'
import importlib
ruins = []
for mod in ("pyarrow", "numpy", "scipy", "sourmash"):
    try:
        m = importlib.import_module(mod)
        print("   %-10s OK    %-10s %s" % (mod, getattr(m, "__version__", "?"),
                                           getattr(m, "__file__", "")))
    except Exception as e:
        print("   %-10s FALHA %s" % (mod, e))
        ruins.append(mod)
if ruins:
    print("\n   ainda faltando: %s" % ", ".join(ruins))
    raise SystemExit(1)
print("\n   tudo importa com este interpretador.")
PYCHECK
rc=$?

echo
[ "${#falhas[@]}" -gt 0 ] && echo "Pacotes que nao instalaram: ${falhas[*]}"
if [ "$rc" -eq 0 ]; then
    echo "Pronto. Confirme no no de execucao com:  ./kamces doctor"
else
    echo "Ainda ha pendencias."
    echo
    echo "  Se o scipy diz 'extension modules cannot be imported', o problema e"
    echo "  o proprio --target. Rode:"
    echo "      ./kamces setup --diagnose     # mostra o erro real"
    echo "      ./kamces setup --venv         # a saida confiavel"
fi
exit "$rc"
