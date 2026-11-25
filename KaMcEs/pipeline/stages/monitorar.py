#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
monitorar.py - le a fila do SGE e os logs dos jobs do KaMcEs, e imprime cada
erro UMA vez, com a lista das tarefas em que ele aconteceu: job.tarefa, k,
scaled e a amostra de cada uma.

    python3 monitorar.py --logs <LOGS do config> --usuario <voce> \\
        [--familias refazer,sliding,plots,all] [--job N ...] [--todas]

Normalmente chamado pelo driver:   ./kamces monitorar --refazer

RODA NO NO DE LOGIN, e foi feito para isso
------------------------------------------
  - a fila e UMA consulta ao qmaster (qstat -xml), a mesma que voce faz a mao.
    O qstat -j so e chamado para job parado em erro (Eqw) ou sem log achado;
  - so os logs dos jobs escolhidos sao lidos, e de um log grande so o comeco
    (quem e a tarefa) e o fim (onde o erro fica);
  - o driver chama este script com nice e ionice;
  - nada e escrito em disco, e o qacct NAO e chamado: ele varre a
    contabilidade inteira do cluster, e isso sim pesa. Quando so ele sabe a
    resposta, o comando sai pronto para voce rodar.

QUAIS JOBS
----------
  --refazer  o ultimo refazer, e qualquer outro cuja corrente ainda tenha job
             na fila: o job do refazer e TUDO o que ele submeteu (passadas do
             sliding e consolidacoes), inclusive o que ja saiu da fila. Numa
             corrente do --por-catalogo, quando a passada seguinte esta
             rodando, a que morreu ja terminou - olhar so a fila perderia
             justamente ela. A lista sai das linhas "job N" do log do refazer.
  --sliding  kamces_sliding, kamces_sl_*, kamces_consolidar e kamces_cons_*
             que estao na fila
  --plots    kamces_plots que estao na fila
  --all      tudo isso e qualquer outro kamces_* na fila (o padrao)
  --job N    esse job, na fila ou nao (se for um refazer, com a corrente dele)

O QUE CONTA COMO ERRO, em ordem de precedencia
----------------------------------------------
  1. a mensagem de quem falhou: ERROR [...] dos nossos .py, a ultima linha de
     um traceback do Python, "memory allocation of N bytes failed" (Rust),
     std::bad_alloc, Error/Erro do R, disco cheio, cota, falta de memoria
  2. KaMcEs: ... (o kamces_die dos .job). Fica atras do 1 porque as vezes so
     embrulha o erro de verdade ("a conferencia falhou, veja acima")
  3. a morte vista pelo bash: Abortado/Aborted, Morto/Killed, Falha de
     segmentacao, core dumped...
  4. Execution halted, traceback sem a linha final, Permission denied,
     No such file or directory, command not found
  Por tarefa vale UMA mensagem: a de maior precedencia e, entre as do mesmo
  nivel, a ultima - e a que matou. Numa tarefa que chegou ao "fim:"
  (terminou bem), so o nivel 1 conta: o resto e ruido de comando tolerado.

  Tarefa que parou SEM mensagem nenhuma e sem o "fim:" - e que nao esta
  rodando - aparece a parte: foi morta de fora (h_rt, h_vmem, qdel, no que
  caiu). So o qacct sabe o motivo.

  Tarefas com a mesma mensagem ficam juntas, e a mensagem aparece uma vez.
  "A mesma" ignora numeros, caminhos e o nome da amostra: "memory allocation
  of 34359738368 bytes failed" e "... of 17179869184 bytes ..." sao um erro so.

UMA TENTATIVA SO
----------------
  Se o SGE reagenda uma tarefa, a segunda tentativa vai para o fim do MESMO
  log. So a ultima conta (a partir do ultimo cabecalho "KaMcEs - ..."): um erro
  que a tentativa seguinte ja superou nao e erro.
"""

import argparse
import os
import re
import shutil
import signal
import subprocess
import sys
import textwrap
import time
import xml.etree.ElementTree as ET
from collections import OrderedDict, defaultdict

# ------------------------------------------------------------------ limites --
# Um log do sliding tem uma linha de checkpoint a cada 100 janelas: ~1 MB num
# cromossomo grande, e mais de 1 GB somando um sliding inteiro. Nada disso
# precisa ser lido. Quem a tarefa e esta nas primeiras linhas; o que a matou,
# nas ultimas - um traceback inteiro cabe em poucos KB.
LIMITE_INTEIRO = 128 * 1024         # ate este tamanho, o log e lido inteiro
CABECA = 16 * 1024                  # acima dele: o comeco (quem e a tarefa)...
CAUDA = 64 * 1024                   # ...e o fim (onde o erro fica)
RECENTE_S = 120                     # log mexido ha menos que isto: rodando
TIMEOUT_QSTAT = 60
MAX_REFAZER = 30                    # logs de refazer olhados, no maximo
LIMITE_TAREFAS = 50                 # tarefas listadas por erro (--todas: sem)

# Jobs que nao imprimem o "fim:" - neles, "sem fim" nao quer dizer nada.
SEM_FIM = ("kamces_doctor",)

# ------------------------------------------------------------------ padroes --
R_ANSI = re.compile(r"\x1b\[[0-9;]*[A-Za-z]")
R_PROGRESSO = re.compile(r"^\[\s*[\d.]+%\]\s*")      # prefixo do sliding.py
R_LOG = re.compile(r"^(?P<nome>.+)\.(?P<fluxo>[oe])(?P<jid>\d+)"
                   r"(?:\.(?P<tarefa>\d+))?$")
R_BANNER = re.compile(r"^ KaMcEs - ")
R_FIM = re.compile(r"^fim: \d{4}-\d{2}-\d{2}")

# Acentos viram "." de proposito: um log gravado em Latin-1 e lido como UTF-8
# troca cada letra acentuada por um caractere de substituicao, e o padrao
# precisa casar dos dois jeitos.
N1 = [re.compile(p) for p in (
    r"^ERROR \[[^\]]*\]",
    r"memory allocation of \d+ bytes failed",
    r"panicked at",
    r"terminate called after throwing|std::bad_alloc",
    r"No space left on device|Disk quota exceeded"
    r"|N.o h. espa.o dispon.vel|[Cc]ota de disco excedida",
    r"Cannot allocate memory|N.o . poss.vel alocar mem.ria",
)]
R_ERRO_R = re.compile(r"^(?:Error|Erro)(?: in | em |:)")
# "KaMcEs: aviso - falhou module load" e aviso, nao erro: o job segue.
N2 = re.compile(r"^KaMcEs: (?!aviso)")
SINAIS = (r"Killed|Morto|Aborted|Abortado|Segmentation fault|Falha de segmenta..o"
          r"|Bus error|Erro no barramento|Illegal instruction|Instru..o ilegal"
          r"|Terminated|Terminado|Floating point exception"
          r"|Exce..o de ponto flutuante")
R_BASH = re.compile(r"(?:line|linha) \d+: +\d+ +(?P<msg>(?:" + SINAIS + r")\b.*)$")
R_SINAL_SO = re.compile(r"^(?:" + SINAIS + r")$")
R_CORE = re.compile(r"core dumped|imagem do n.cleo gravada")
N4 = [re.compile(p) for p in (
    r"^Execution halted|^Execu..o interrompida",
    r"Permission denied|Permiss.o negada",
    r"command not found|comando n.o encontrado",
    r"No such file or directory|Arquivo ou diret.rio (?:inexistente|n.o encontrado)",
)]
R_TRACEBACK = re.compile(r"^Traceback \(most recent call last\)")

# cabecalho dos .job (kamces_banner + os echo de cada estagio)
R_H_SAIDA = re.compile(r"^ saida\s*: (\S+)")
R_H_KSC = re.compile(r"\(k=(\d+) scaled=(\d+)\)")
R_H_FASTA = re.compile(r"^ fasta\s*: (\S+)")
R_H_REFS = re.compile(r"^ refs\s*: (.+?)\s*$")
R_H_ENTRADA = re.compile(r"^ entrada\s*: (\S+)")
R_H_KS = re.compile(r"^ ks\s*: (.+?)\s*$")
R_H_ROTULO = re.compile(r"^ rotulo\s*: (\S+)")
# o _w{w}_d{d} da janela vem depois do scaled desde out/2026 (opcional: nomes antigos)
R_ARQ_KSC = re.compile(r"_k(\d+)_sc(\d+)(?:_w\d+_d\d+)?\.parquet$")
R_PLANO = re.compile(r"^INFO \[plano\] ([A-Za-z][\w-]*):(?:.*\bacesso (\S+))?")
R_SKETCH = re.compile(r"^INFO \[sketch\] \(\d+/\d+\) (\S+) k=(\d+) scaled=(\d+)")

# o que o refazer.job imprime quando submete
R_SUBMETEU = re.compile(r"^INFO \[(?:corrente|consolidar|submete)\].*\bjob (\d+)\s*$")

R_CAMINHO = re.compile(r"(?:/[^\s:,;'\"()\[\]]+)+")
R_NUM = re.compile(r"\d+")


# -------------------------------------------------------------------- cores --
class Cor(object):
    """Cor so num terminal; redirecionado para arquivo, texto puro."""

    def __init__(self, ligada):
        self.ligada = ligada

    def _c(self, codigo, txt):
        return "\033[%sm%s\033[0m" % (codigo, txt) if self.ligada else txt

    def negrito(self, t):
        return self._c("1", t)

    def fraco(self, t):
        return self._c("2", t)

    def vermelho(self, t):
        return self._c("1;31", t)

    def amarelo(self, t):
        return self._c("1;33", t)


# ----------------------------------------------------------------- familias --
def familia(nome):
    """A familia de um job pelo nome. Por PREFIXO de proposito: o qstat sem
    -xml corta o nome em 10 caracteres ("kamces_sl_", "kamces_con")."""
    n = nome or ""
    if n.startswith("kamces_ref"):
        return "refazer"
    if n.startswith("kamces_sl") or n.startswith("kamces_con"):
        return "sliding"
    if n.startswith("kamces_plo"):
        return "plots"
    if n.startswith("kamces_"):
        return "outros"
    return None


# -------------------------------------------------------------------- fila --
class NaFila(object):
    """Um job na fila: quais tarefas rodam e quantas esperam."""

    def __init__(self, jid, nome):
        self.jid = jid
        self.nome = nome
        self.rodando = set()       # numero da tarefa (None: job que nao e array)
        self.esperando = 0
        self.hold = False
        self.erro = False          # Eqw: parado em erro, precisa de voce
        self.estados = set()


def conta_tarefas(texto):
    """'15-45:1' -> 31; '3' -> 1; '1,4-6:1' -> 4; '' (nao e array) -> 1."""
    texto = (texto or "").strip()
    if not texto:
        return 1
    total = 0
    for parte in texto.split(","):
        m = re.match(r"^(\d+)(?:-(\d+)(?::(\d+))?)?$", parte.strip())
        if not m:
            total += 1
            continue
        a = int(m.group(1))
        b = int(m.group(2) or a)
        passo = max(1, int(m.group(3) or 1))
        total += max(0, (b - a) // passo + 1)
    return total


def registra(job, estado, tarefas):
    job.estados.add(estado)
    if "q" in estado:                          # qw, hqw, Eqw, hRqw
        job.esperando += conta_tarefas(tarefas)
        if "h" in estado:
            job.hold = True
        if "E" in estado:
            job.erro = True
        return
    # r, t, Rr, dr, s, S: a tarefa comecou e nao terminou
    t = (tarefas or "").strip()
    job.rodando.add(int(t) if t.isdigit() else None)


def roda(cmd, timeout=TIMEOUT_QSTAT):
    """subprocess.run com o que interessa aqui; None se nem deu para rodar."""
    try:
        return subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                              universal_newlines=True, timeout=timeout)
    except (OSError, subprocess.TimeoutExpired):
        return None


def le_fila(usuario):
    """(dict jid -> NaFila, aviso). A fila e None quando nao da para le-la."""
    p = roda(["qstat", "-u", usuario, "-xml"])
    if p is None:
        if shutil.which("qstat") is None:
            return None, "qstat nao encontrado neste no"
        return None, "qstat nao respondeu em %d s" % TIMEOUT_QSTAT
    if p.returncode != 0:
        erro = (p.stderr.strip().splitlines() or ["?"])[0]
        return None, "qstat falhou: %s" % erro
    try:
        raiz = ET.fromstring(p.stdout)
    except ET.ParseError:
        return le_fila_texto(usuario)
    fila = {}
    for jl in raiz.iter("job_list"):
        num = (jl.findtext("JB_job_number") or "").strip()
        if not num.isdigit():
            continue
        jid = int(num)
        job = fila.setdefault(jid, NaFila(jid, (jl.findtext("JB_name") or "").strip()))
        registra(job, (jl.findtext("state") or "").strip(),
                 (jl.findtext("tasks") or "").strip())
    if not fila:
        # XML valido e vazio pode ser um qstat que escreve o XML de outro jeito.
        # Confirmar custa um qstat a mais, e so aqui: tomar "fila vazia" por
        # verdade faria toda tarefa rodando parecer morta sem mensagem.
        fila_txt, _aviso = le_fila_texto(usuario)
        if fila_txt:
            return fila_txt, None
    return fila, None


def le_fila_texto(usuario):
    """Plano B, para um qstat sem -xml: a tabela de sempre. O nome vem cortado
    em 10 caracteres - a familia sai do prefixo, e o nome completo do log."""
    p = roda(["qstat", "-u", usuario])
    if p is None or p.returncode != 0:
        return None, "qstat falhou (nem -xml nem texto)"
    fila = {}
    for linha in p.stdout.splitlines():
        campos = linha.split()
        if len(campos) < 7 or not campos[0].isdigit():
            continue
        jid = int(campos[0])
        resto = campos[7:]                     # depois de data e hora
        if resto and "@" in resto[0]:
            resto = resto[1:]                  # a fila onde roda
        tarefas = resto[1] if len(resto) >= 2 else ""
        job = fila.setdefault(jid, NaFila(jid, campos[2]))
        registra(job, campos[4], tarefas)
    return fila, None


def qstat_j(jid):
    """(pasta do stdout, razoes de erro) segundo o qstat -j."""
    p = roda(["qstat", "-j", str(jid)])
    if p is None or p.returncode != 0:
        return None, []
    pasta = None
    razoes = []
    for linha in p.stdout.splitlines():
        if linha.startswith("stdout_path_list:"):
            valor = linha.split(":", 1)[1].strip()
            pasta = valor.split(":")[-1].strip() or None   # NONE:NONE:/caminho
        elif linha.startswith("error reason"):
            m = re.search(r"\]:\s*(.*)$", linha)
            txt = (m.group(1) if m else linha.split(":", 1)[-1]).strip()
            if txt and txt not in razoes:
                razoes.append(txt)
    return pasta, razoes


# -------------------------------------------------------------------- logs --
class Arquivo(object):
    __slots__ = ("caminho", "nome", "fluxo", "jid", "tarefa")

    def __init__(self, caminho, nome, fluxo, jid, tarefa):
        self.caminho = caminho
        self.nome = nome
        self.fluxo = fluxo
        self.jid = jid
        self.tarefa = tarefa


def indexa(pastas, indice=None, so_jids=None):
    """jid -> [Arquivo]. Le so NOMES de arquivo (um readdir por pasta): sem
    stat, que no /Storage custaria uma ida ao servidor por arquivo - e a pasta
    do sliding acumula dezenas de milhares de logs."""
    indice = indice if indice is not None else defaultdict(list)
    for pasta in pastas:
        try:
            entradas = os.scandir(pasta)
        except OSError:
            continue
        with entradas:
            for e in entradas:
                m = R_LOG.match(e.name)
                if not m:
                    continue
                jid = int(m.group("jid"))
                if so_jids is not None and jid not in so_jids:
                    continue
                tarefa = int(m.group("tarefa")) if m.group("tarefa") else None
                indice[jid].append(Arquivo(e.path, m.group("nome"), m.group("fluxo"),
                                           jid, tarefa))
    return indice


def _linhas(dados):
    # UTF-8 primeiro; um log inteiro em Latin-1 (locale pt_BR.ISO-8859-1) cai
    # no segundo, em que todo byte e valido. Os padroes toleram os dois.
    try:
        txt = dados.decode("utf-8")
    except UnicodeDecodeError:
        txt = dados.decode("latin-1")
    return [R_ANSI.sub("", x) for x in txt.splitlines()]


def le_log(caminho):
    """(linhas do comeco, linhas do fim). Log pequeno: as duas sao o arquivo
    inteiro. Log grande: 64 KB do comeco e 2 MB do fim - o erro que matou uma
    tarefa fica no fim, e quem ela e fica no comeco."""
    try:
        tam = os.path.getsize(caminho)
        with open(caminho, "rb") as fh:
            if tam <= LIMITE_INTEIRO:
                todas = _linhas(fh.read())
                return todas, todas
            # corta nas quebras de linha ANTES de decodificar: um pedaco que
            # comeca no meio de um caractere de 2 bytes nao e UTF-8 valido
            cabeca = fh.read(CABECA)
            cabeca = cabeca[: cabeca.rfind(b"\n") + 1]
            fh.seek(tam - CAUDA)
            cauda = fh.read(CAUDA)
            cauda = cauda[cauda.find(b"\n") + 1:]
            return _linhas(cabeca), _linhas(cauda)
    except OSError:
        return [], []


def ultima_tentativa(linhas):
    """As linhas a partir do ULTIMO cabecalho do kamces_banner (inclusive a
    linha de ==== que vem antes dele)."""
    for i in range(len(linhas) - 1, -1, -1):
        if R_BANNER.match(linhas[i]):
            return linhas[max(0, i - 1):], True
    return linhas, False


def sem_prefixo(linha):
    return R_PROGRESSO.sub("", linha.rstrip())


def classifica(linhas):
    """[(nivel, ordem, mensagem)] de tudo o que parece erro nestas linhas."""
    achados = []
    em_traceback = False
    for i, bruta in enumerate(linhas):
        linha = sem_prefixo(bruta)
        if not linha.strip() or linha.startswith("INFO ["):
            continue                           # atalho: quase todo log e INFO
        if R_TRACEBACK.match(linha):
            em_traceback = True
            continue
        if em_traceback:
            if linha[:1] in (" ", "\t"):
                continue                       # as linhas "File ..." do traceback
            achados.append((1, i, linha.strip()))   # a excecao, enfim
            em_traceback = False
            continue
        if any(p.search(linha) for p in N1):
            achados.append((1, i, linha.strip()))
            continue
        if R_ERRO_R.match(linha):
            msg = linha.strip()
            # "Error in f(x) :" com a mensagem na linha de baixo
            if msg.endswith(":") and i + 1 < len(linhas) and linhas[i + 1].strip():
                msg = msg + " " + linhas[i + 1].strip()
            achados.append((1, i, msg))
            continue
        if N2.match(linha):
            achados.append((2, i, linha.strip()))
            continue
        m = R_BASH.search(linha)
        if m:
            # o bash alinha o nome do sinal com espacos: "Killed          cmd"
            achados.append((3, i, re.sub(r"\s{2,}", " ", m.group("msg").strip())))
            continue
        if R_SINAL_SO.match(linha.strip()) or R_CORE.search(linha):
            achados.append((3, i, linha.strip()))
            continue
        if any(p.search(linha) for p in N4):
            achados.append((4, i, linha.strip()))
    if em_traceback:
        achados.append((4, len(linhas), "Traceback sem a linha final (log cortado?)"))
    return achados


def escolhe(achados, terminou):
    """A mensagem da tarefa: menor nivel; no empate, a ultima. Tarefa que
    terminou bem so tem erro se for de nivel 1."""
    if terminou:
        achados = [a for a in achados if a[0] == 1]
    if not achados:
        return None
    nivel = min(a[0] for a in achados)
    return max((a for a in achados if a[0] == nivel), key=lambda a: a[1])


def _haste(caminho):
    nome = os.path.basename(caminho.rstrip("/"))
    for ext in (".gz", ".fa", ".fasta", ".fna", ".fas", ".sig"):
        if nome.lower().endswith(ext):
            nome = nome[: -len(ext)]
    return nome


class Tarefa(object):
    """Uma tarefa (job.tarefa), com o que o log dela diz."""

    def __init__(self, jid, tarefa, nome):
        self.jid = jid
        self.tarefa = tarefa
        self.nome = nome
        self.caminho = ""
        self.k = "-"
        self.sc = "-"
        self.amostra = "-"
        self.haste = ""            # a amostra crua, para tirar da chave do erro
        self.ref = ""
        self.erro = None           # (nivel, ordem, mensagem)
        self.terminou = False
        self.recente = False

    @property
    def rotulo(self):
        return "%d.%d" % (self.jid, self.tarefa) if self.tarefa is not None \
            else str(self.jid)


def preenche(t, cabeca, corpo):
    """k, scaled, amostra e referencia a partir do cabecalho do .job."""
    saida = entrada = fasta = rotulo = None
    refs = []
    for linha in cabeca[:80]:
        m = R_H_SAIDA.match(linha)
        if m and saida is None:
            saida = m.group(1)
            mk = R_H_KSC.search(linha)
            if mk:
                t.k, t.sc = mk.group(1), mk.group(2)
            continue
        m = R_H_ENTRADA.match(linha)
        if m and entrada is None:
            entrada = m.group(1)
            continue
        m = R_H_FASTA.match(linha)
        if m and fasta is None:
            fasta = m.group(1)
            continue
        m = R_H_REFS.match(linha)
        if m and not refs:
            refs = [x for x in re.split(r"[,\s]+", m.group(1)) if x]
            continue
        m = R_H_KS.match(linha)
        if m:
            t.k = ",".join(m.group(1).split())
            continue
        m = R_H_ROTULO.match(linha)
        if m and rotulo is None:
            rotulo = m.group(1)
            mk = R_H_KSC.search(linha)
            if mk:
                t.k, t.sc = mk.group(1), mk.group(2)

    haste = ""
    if entrada:                                  # plots, pintura: a pasta
        haste = _haste(entrada)
    elif saida and saida.endswith(".parquet"):   # sliding, consolidar
        haste = os.path.basename(os.path.dirname(saida))
        mk = R_ARQ_KSC.search(saida)
        if mk and t.k == "-":
            t.k, t.sc = mk.group(1), mk.group(2)
    elif fasta:
        haste = _haste(fasta)
    elif rotulo:                                 # cache
        haste = rotulo
    elif t.nome.startswith("kamces_cat"):        # catalogs-ms: especie/acesso
        especie = acesso = None
        for linha in corpo:
            m = R_PLANO.match(linha)
            if m and especie is None and not m.group(1).lower().startswith("esbo"):
                especie, acesso = m.group(1), m.group(2)
            m = R_SKETCH.search(linha)
            if m:
                acesso, t.k, t.sc = m.group(1), m.group(2), m.group(3)
        if especie:
            haste = especie + ("/" + acesso if acesso else "")
    if haste:
        t.haste = haste
        caminho = entrada or saida or ""
        t.amostra = haste + (" [unif]" if "_uniformizado" in caminho else "")
    # So uma referencia: e uma passada do --por-catalogo, e QUAL catalogo
    # morreu importa. Com as quatro, repetir a lista em toda linha e ruido.
    if len(refs) == 1:
        t.ref = refs[0]


def analisa(jid, tarefa, arquivos, agora):
    """Uma Tarefa a partir do .o (e do .e, se o job nao usa -j y)."""
    arquivos = sorted(arquivos, key=lambda a: a.fluxo != "o")   # .o primeiro
    t = Tarefa(jid, tarefa, arquivos[0].nome)
    t.caminho = arquivos[0].caminho
    cabeca_total, corpo_total = [], []
    for arq in arquivos:
        cabeca, cauda = le_log(arq.caminho)
        corpo, achou_banner = ultima_tentativa(cauda)
        if not achou_banner:
            corpo = cauda
        cabeca_total.extend(corpo[:80] if achou_banner else cabeca[:80])
        corpo_total.extend(corpo)
        try:
            if agora - os.path.getmtime(arq.caminho) < RECENTE_S:
                t.recente = True
        except OSError:
            pass
    preenche(t, cabeca_total, corpo_total)
    t.terminou = any(R_FIM.match(x) for x in corpo_total)
    t.erro = escolhe(classifica(corpo_total), t.terminou)
    return t


# ----------------------------------------------------------------- refazer --
class Corrida(object):
    """Um ./kamces refazer: o job dele e o que ele submeteu."""

    def __init__(self, jid):
        self.jid = jid
        self.submetidos = []
        self.varredura = False
        self.nada = False
        self.sem_log = False


def le_corrida(jid, indice):
    c = Corrida(jid)
    arqs = indice.get(jid) or []
    if not arqs:
        c.sem_log = True
        return c
    for arq in arqs:
        _cabeca, cauda = le_log(arq.caminho)
        corpo, _achou = ultima_tentativa(cauda)
        for linha in corpo:
            m = R_SUBMETEU.match(linha)
            if m:
                s = int(m.group(1))
                if s != jid and s not in c.submetidos:
                    c.submetidos.append(s)
            elif linha.startswith("INFO [varrer]"):
                c.varredura = True
            elif linha.startswith("INFO [fim] nada a"):
                c.nada = True
    return c


def corridas_do_refazer(indice, nomes, fila):
    """A mais recente, e as outras que ainda tem job na fila. Le do log mais
    novo para o mais velho e para quando todo job do sliding na fila ja tem
    dono - normalmente um ou dois logs."""
    ids = set(j for j, n in nomes.items() if familia(n) == "refazer")
    if fila:
        ids |= set(j for j, f in fila.items() if familia(f.nome) == "refazer")
    ids = sorted(ids, reverse=True)[:MAX_REFAZER]
    sem_dono = set(j for j, f in (fila or {}).items() if familia(f.nome) == "sliding")
    escolhidas = []
    for i, jid in enumerate(ids):
        c = le_corrida(jid, indice)
        ativa = bool(fila) and (jid in fila or any(s in fila for s in c.submetidos))
        if i == 0 or ativa:
            escolhidas.append(c)
        sem_dono -= set(c.submetidos)
        if not sem_dono:
            break
    return escolhidas


# ------------------------------------------------------------------ saida --
def faixas(ids):
    """[1,2,3,7] -> '1-3, 7'."""
    ids = sorted(set(ids))
    partes = []
    i = 0
    while i < len(ids):
        j = i
        while j + 1 < len(ids) and ids[j + 1] == ids[j] + 1:
            j += 1
        partes.append(str(ids[i]) if i == j else "%d-%d" % (ids[i], ids[j]))
        i = j + 1
    return ", ".join(partes)


def chave_do_erro(msg, haste):
    m = msg
    if haste and len(haste) > 2:
        m = m.replace(haste, "<amostra>")
    m = R_CAMINHO.sub("<caminho>", m)
    m = R_NUM.sub("N", m)
    return re.sub(r"\s+", " ", m).strip()


def corta(txt, largura):
    return txt if len(txt) <= largura else txt[: max(10, largura - 3)] + "..."


def descreve_fila(job, nome):
    partes = []
    if job.rodando:
        nums = sorted(x for x in job.rodando if x is not None)
        if nums:
            mostra = ",".join(str(x) for x in nums[:8]) + (",..." if len(nums) > 8 else "")
            partes.append("rodando %d (%s)" % (len(job.rodando), mostra))
        else:
            partes.append("rodando")
    if job.esperando:
        partes.append("esperando %d%s" % (job.esperando, " (hold)" if job.hold else ""))
    if job.erro:
        partes.append("PARADO EM ERRO (Eqw)")
    return "%-8d %-24s %s" % (job.jid, nome, ", ".join(partes) or "/".join(sorted(job.estados)))


def linhas_de_tarefas(tarefas, limite):
    larg_id = max(len(t.rotulo) for t in tarefas)
    larg_k = max(len(t.k) for t in tarefas)
    larg_sc = max(len(t.sc) for t in tarefas)
    larg_am = max(len(t.amostra) for t in tarefas)
    saida = []
    for t in tarefas[: (limite or len(tarefas))]:
        saida.append("     %-*s   k=%-*s  sc=%-*s  %-*s  %s" % (
            larg_id, t.rotulo, larg_k, t.k, larg_sc, t.sc, larg_am, t.amostra, t.ref))
    if limite and len(tarefas) > limite:
        saida.append("     ... e mais %d tarefa(s) com este erro (--todas mostra todas)"
                     % (len(tarefas) - limite))
    return [x.rstrip() for x in saida]


def main():
    # `./kamces monitorar | head` nao pode terminar num traceback de pipe
    if hasattr(signal, "SIGPIPE"):
        signal.signal(signal.SIGPIPE, signal.SIG_DFL)
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--logs", required=True,
                    help="A pasta LOGS do config (com sliding/, plots/, refazer/ ...).")
    ap.add_argument("--usuario", default=os.environ.get("USER", ""),
                    help="De quem e a fila (padrao: $USER).")
    ap.add_argument("--familias", default="all",
                    help="refazer, sliding, plots ou all, separados por virgula.")
    ap.add_argument("--job", action="append", default=[],
                    help="Um job especifico, na fila ou nao (repetivel; aceita 1,2,3).")
    ap.add_argument("--todas", action="store_true",
                    help=f"Lista todas as tarefas de cada erro (padrao: {LIMITE_TAREFAS}).")
    a = ap.parse_args()

    cor = Cor(sys.stdout.isatty() and not os.environ.get("NO_COLOR"))
    largura = max(60, shutil.get_terminal_size((110, 20)).columns)
    t0 = time.time()

    familias = set(x.strip() for x in a.familias.split(",") if x.strip())
    desconhecidas = familias - {"refazer", "sliding", "plots", "all"}
    if desconhecidas:
        print("monitorar: familia desconhecida: %s" % ", ".join(sorted(desconhecidas)),
              file=sys.stderr)
        return 2
    pediu_tudo = "all" in familias
    if pediu_tudo:
        familias = {"refazer", "sliding", "plots", "outros"}
    pedidos = []
    for bruto in a.job:
        for x in bruto.split(","):
            x = x.strip()
            if not x.isdigit():
                print("monitorar: --job precisa de numero(s): %s" % bruto, file=sys.stderr)
                return 2
            pedidos.append(int(x))

    if not os.path.isdir(a.logs):
        print("monitorar: a pasta de logs nao existe: %s" % a.logs, file=sys.stderr)
        return 2

    titulo = ", ".join(x for x in ("refazer", "sliding", "plots") if x in familias)
    if "outros" in familias:
        titulo = "tudo"
    if pedidos:
        titulo = (titulo + " + " if familias and a.familias != "" else "") + \
            "job " + ", ".join(str(j) for j in pedidos)
    print(cor.negrito("KaMcEs") + " monitorar: " + titulo)

    fila, aviso = le_fila(a.usuario)
    if aviso:
        print("   " + cor.amarelo("fila: " + aviso))
        print("   " + cor.fraco("sem a fila nao sei o que ainda roda: tarefa sem \"fim:\" "
                                "pode estar rodando"))

    pastas = [a.logs]                          # a propria pasta e as de cada estagio
    try:
        pastas += sorted(e.path for e in os.scandir(a.logs) if e.is_dir())
    except OSError:
        pass
    indice = indexa(pastas)
    nomes = {}
    for jid, arqs in indice.items():
        nomes[jid] = arqs[0].nome
    for jid, job in (fila or {}).items():
        nomes.setdefault(jid, job.nome)

    # ------------------------------------------------ quais jobs olhar
    alvo = OrderedDict()                       # jid -> None (conjunto ordenado)
    corridas = []
    if "refazer" in familias:
        corridas = corridas_do_refazer(indice, nomes, fila)
        for c in corridas:
            alvo[c.jid] = None
            for s in c.submetidos:
                alvo[s] = None
    for jid in sorted(fila or {}):
        f = familia(fila[jid].nome)
        if f in familias and f != "refazer":
            alvo[jid] = None
    for jid in pedidos:
        alvo[jid] = None
        if familia(nomes.get(jid)) == "refazer" and all(c.jid != jid for c in corridas):
            c = le_corrida(jid, indice)
            corridas.append(c)
            for s in c.submetidos:
                alvo[s] = None

    # ------------------------------------------------ o que esta na fila
    na_fila = [j for j in alvo if fila and j in fila]
    if fila is not None:
        if na_fila:
            print("   na fila:")
            for j in na_fila:
                print("     " + descreve_fila(fila[j], nomes.get(j, fila[j].nome)))
        else:
            print("   " + cor.fraco("nada disso na fila agora"))
    for c in corridas:
        if c.sem_log:
            print("   refazer %d: ainda sem log (esperando na fila?)" % c.jid)
            continue
        if c.varredura:
            print("   refazer %d: so varredura (--varrer), nada submetido" % c.jid)
            continue
        if not c.submetidos:
            estado = "nada a refazer" if c.nada else "nenhum job submetido (ainda?)"
            print("   refazer %d: %s" % (c.jid, estado))
            continue
        fora = [s for s in c.submetidos if not (fila and s in fila)]
        txt = "   refazer %d: submeteu %d job(s)" % (c.jid, len(c.submetidos))
        if fila is not None:
            txt += "; ja sairam da fila: %s" % (faixas(fora) if fora else "nenhum")
        print(txt)
    # Nada da familia pedida na fila: diz qual foi o ultimo, para o --job.
    # So quando a familia foi pedida pelo nome - no --all seria ruido.
    for fam in ("sliding", "plots"):
        if pediu_tudo or fam not in familias or pedidos:
            continue
        if fila is not None and any(familia(fila[j].nome) == fam for j in fila):
            continue
        if fam == "sliding" and corridas and "refazer" in familias:
            continue
        ultimos = sorted((j for j, n in nomes.items() if familia(n) == fam), reverse=True)
        if ultimos:
            print("   " + cor.fraco("nenhum job de %s na fila; o ultimo foi o %d (%s):  "
                                    "./kamces monitorar --job %d"
                                    % (fam, ultimos[0], nomes[ultimos[0]], ultimos[0])))

    # ------------------------------------------------ Eqw: o erro esta na fila
    parados = [j for j in na_fila if fila[j].erro]
    razoes_eqw = []
    for j in parados:
        _pasta, razoes = qstat_j(j)
        razoes_eqw.append((j, razoes))

    # ------------------------------------------------ os logs
    sem_log = []
    por_tarefa = OrderedDict()
    for jid in alvo:
        arqs = indice.get(jid) or []
        if not arqs and fila and jid in fila:
            pasta, _razoes = qstat_j(jid)
            if pasta and os.path.isdir(pasta):
                indexa([pasta], indice, so_jids={jid})
                arqs = indice.get(jid) or []
        if not arqs:
            if not (fila and jid in fila and not fila[jid].rodando):
                sem_log.append(jid)            # esperando sem log e o normal
            continue
        for arq in arqs:
            por_tarefa.setdefault((jid, arq.tarefa), []).append(arq)

    agora = time.time()
    # Em ordem de job e tarefa: a mensagem mostrada de cada erro e a da
    # primeira tarefa que o teve, e isso tem de ser a mesma a cada rodada.
    chaves = sorted(por_tarefa, key=lambda jt: (jt[0], jt[1] if jt[1] is not None else 0))
    tarefas = [analisa(j, t, por_tarefa[(j, t)], agora) for j, t in chaves]

    com_erro = defaultdict(list)               # chave -> [Tarefa]
    exemplos = {}                              # chave -> {mensagem: n}
    silenciosas, rodando, ok = [], [], []
    for t in tarefas:
        roda_agora = bool(fila) and t.jid in fila and (t.tarefa in fila[t.jid].rodando)
        if t.erro is not None and not roda_agora:
            chave = chave_do_erro(t.erro[2], t.haste)
            com_erro[chave].append(t)
            # variante = a mensagem sem o nome da propria amostra: o mesmo
            # erro em cromossomos diferentes nao e "variante"
            ex = exemplos.setdefault(chave, OrderedDict())
            variante = t.erro[2].replace(t.haste, "<amostra>") if len(t.haste) > 2 \
                else t.erro[2]
            if variante not in ex:
                ex[variante] = [0, t.erro[2]]
            ex[variante][0] += 1
        elif t.terminou:
            ok.append(t)
        elif roda_agora or t.recente or (fila is None):
            rodando.append(t)
        elif t.nome in SEM_FIM:
            ok.append(t)
        else:
            silenciosas.append(t)
    lidos = len(tarefas)
    dt = time.time() - t0
    print("   " + cor.fraco("%d log(s) de %d job(s) lidos em %.1f s"
                            % (lidos, len(set(t.jid for t in tarefas)), dt)))
    if sem_log:
        print("   " + cor.amarelo("sem log em %s/*: %s" % (a.logs, faixas(sem_log))))

    # ------------------------------------------------ o relatorio
    limite = 0 if a.todas else LIMITE_TAREFAS
    ordem = sorted(com_erro, key=lambda c: (-len(com_erro[c]),
                                            min((t.jid, t.tarefa or 0) for t in com_erro[c])))
    for chave in ordem:
        grupo = sorted(com_erro[chave], key=lambda t: (t.jid, t.tarefa or 0))
        variantes = exemplos[chave]
        # a mais comum; no empate, a da primeira tarefa (a ordem e fixa)
        msg = max(variantes.values(), key=lambda v: v[0])[1]
        print()
        # A mensagem inteira, quebrada na largura do terminal: cortar no meio
        # tirava justamente o fim, que costuma ser a parte que explica.
        linhas = textwrap.wrap(corta(msg, 600), width=max(40, largura - 8)) or [""]
        print(" " + cor.vermelho("ERRO") + "  " + linhas[0])
        for resto in linhas[1:]:
            print("       " + resto)
        extra = ""
        if len(variantes) > 1:
            extra = "  " + cor.fraco("(%d variantes: numeros ou caminhos diferentes)"
                                     % len(variantes))
        print("   %d tarefa(s)%s" % (len(grupo), extra))
        for linha in linhas_de_tarefas(grupo, limite):
            print(linha)

    if silenciosas:
        grupo = sorted(silenciosas, key=lambda t: (t.jid, t.tarefa or 0))
        t1 = grupo[0]
        print()
        print(" " + cor.amarelo("SEM MENSAGEM") + "  o log parou sem erro e sem o \"fim:\""
              " - morta de fora (h_rt, h_vmem, qdel, no caiu)")
        dica = "qacct -j %d" % t1.jid + (" -t %d" % t1.tarefa if t1.tarefa is not None else "")
        print("   %d tarefa(s); so o qacct sabe o motivo:  %s" % (len(grupo), dica))
        for linha in linhas_de_tarefas(grupo, limite):
            print(linha)

    for jid, razoes in razoes_eqw:
        print()
        print(" " + cor.amarelo("FILA") + "  job %d parado em erro (Eqw) - nenhuma tarefa "
              "dele roda ate voce resolver" % jid)
        vistas = OrderedDict()
        for r in razoes:
            vistas.setdefault(chave_do_erro(r, ""), r)
        for r in list(vistas.values())[:5] or ["(o qstat -j nao disse o motivo)"]:
            print("     " + corta(r, largura - 6))
        print("     " + cor.fraco("qstat -j %d mostra tudo; depois de corrigir, qmod -cj %d "
                                  "solta o job" % (jid, jid)))

    print()
    n_err = sum(len(v) for v in com_erro.values())
    resumo = "%d com erro (%d tipo(s)), %d sem mensagem, %d ok, %d %s" % (
        n_err, len(com_erro), len(silenciosas), len(ok), len(rodando),
        "rodando" if fila is not None else "sem \"fim:\" (rodando ou mortas: sem fila)")
    if fila:
        esperando = sum(fila[j].esperando for j in na_fila)
        if esperando:
            resumo += ", %d esperando" % esperando
    print(" " + cor.negrito("resumo:") + " " + resumo)
    primeiro = None
    for chave in ordem:
        primeiro = sorted(com_erro[chave], key=lambda t: (t.jid, t.tarefa or 0))[0]
        break
    if primeiro is None and silenciosas:
        primeiro = sorted(silenciosas, key=lambda t: (t.jid, t.tarefa or 0))[0]
    if primeiro is not None:
        print(" " + cor.fraco("para ler um log inteiro:  less " + primeiro.caminho))
    return 0


if __name__ == "__main__":
    sys.exit(main())
