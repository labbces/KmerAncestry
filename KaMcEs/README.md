# KaMcEs

**K**-**M**er **A**n**c**estry: atribuição de ancestralidade ao longo de um genoma pela contenção de *k-mers*.

O KaMcEs compara janelas deslizantes de um cromossomo com catálogos de *k-mers* das espécies ancestrais e pinta cada trecho com a espécie mais provável. Foi desenvolvido no TCC *Ancestralidade genômica na cultivar poliploide de cana-de-açúcar SP80-3280* (ESALQ/CENA, USP, 2026), com *Saccharum officinarum*, *S. spontaneum*, *S. robustum* e *S. barberi* como ancestrais.

Este README foi escrito para quem nunca usou o KaMcEs. A [parte 1](#1-antes-de-começar) explica as ideias e os nomes que aparecem em todo lugar. As partes 2 e 3 mostram como instalar e rodar o pipeline do começo ao fim. As demais descrevem **cada script**: o que faz, o que precisa e como rodar.

## Sumário

1. [Antes de começar](#1-antes-de-começar)
2. [Instalação no cluster](#2-instalação-no-cluster)
3. [O pipeline do começo ao fim](#3-o-pipeline-do-começo-ao-fim)
4. [Os comandos do `kamces`](#4-os-comandos-do-kamces)
5. [Os scripts do `pipeline/`](#5-os-scripts-do-pipeline)
6. [Testes de custo computacional (`testes/custo_computacional/`)](#6-testes-de-custo-computacional)
7. [Testes iniciais (`testes/iniciais/`)](#7-testes-iniciais)
8. [Resumos no cluster (`cluster/`)](#8-resumos-no-cluster)
9. [Figuras, tabelas e números do TCC (`analises/`)](#9-figuras-tabelas-e-números-do-tcc)
10. [Pôster](#10-pôster)
11. [Pinturas cromossômicas prontas (`pinturas/`)](#11-pinturas-cromossômicas-prontas)
12. [Problemas comuns](#12-problemas-comuns)

---

## 1. Antes de começar

### O que há em cada pasta

| Pasta | Conteúdo | Onde roda |
|---|---|---|
| [`pipeline/`](pipeline) | o KaMcEs: o comando `kamces`, a configuração e os scripts de cada etapa | cluster com SGE |
| [`testes/custo_computacional/`](testes/custo_computacional) | medem tempo, memória e disco de KMC, FracMinHash, Sourmash e Branchwater | cluster com SGE |
| [`testes/iniciais/`](testes/iniciais) | primeiras versões dos catálogos e da janela deslizante | cluster com SGE |
| [`cluster/`](cluster) | resumem as saídas do KaMcEs em tabelas pequenas, para levar ao computador pessoal | cluster com SGE |
| [`analises/`](analises) | refazem as figuras, as tabelas e os números do TCC | computador pessoal |
| [`pinturas/`](pinturas) | as pinturas cromossômicas em SVG (SP80-3280 e validação) | – |

### O que você precisa ter

- **Para o pipeline e os testes:** acesso a um cluster com **Sun Grid Engine (SGE)**, ou seja, com os comandos `qsub` e `qstat`. Precisa também de Python 3, R e sourmash 4.9 (por `module load` ou instalados por você), além de espaço em disco: os catálogos e as tabelas ocupam centenas de GB.
- **Para as análises:** um computador com Python 3.12 e R 4.6. Os dados resumidos já estão em `analises/dados/`, então não é preciso cluster.

### As ideias que aparecem em todo lugar

| Termo | O que é |
|---|---|
| ***k*-mer** | uma subsequência de *k* bases. Uma sequência de tamanho *L* tem *L* − *k* + 1 *k-mers*. |
| ***sketch* / assinatura (`.sig`)** | uma amostra dos *k-mers* de um conjunto de dados. Cada *k-mer* vira um número (*hash*), e só os menores são guardados. É o formato do [sourmash](https://sourmash.readthedocs.io). |
| ***scaled*** | a fração guardada: com `scaled = 500`, fica cerca de 1 em cada 500 *hashes*. Quanto maior, menor e mais barato o arquivo. |
| **catálogo** | o *sketch* de todas as leituras de uma espécie, para um *k* e um *scaled*. Ex.: `officinarum_50_scaled500.sig`. |
| **tipos de catálogo** | *completo* (todos os acessos), *uniformizado* (acessos somados até a mesma profundidade de *S. spontaneum*), *normalizado* (normalização digital, feita fora do KaMcEs) e, derivados deles, os de *k-mers* *exclusivos* (só de uma espécie) e *repetitivos* (abundância > 100). |
| **janela deslizante** | um trecho de tamanho `w` (ex.: 1 Mbp) que anda pelo cromossomo de `d` em `d` bases (ex.: 1 kbp). |
| **contenção** | a fração dos *hashes* da janela que está no catálogo. Vai de 0 a 1, e a espécie de maior contenção "vence" a janela. |
| **moda móvel** | suaviza as vencedoras: cada trecho fica com a espécie que mais venceu entre as janelas vizinhas. A largura é dada em janelas ou em % das janelas do cromossomo. |
| **pintura** | a figura de cada cromossomo com as cores das espécies, desenhada com o pacote [chromDraw](https://bioconductor.org/packages/chromDraw). |
| **validação** | cromossomos de ancestralidade conhecida (LA Purple, *S. officinarum*; Np-X e AP85-441, *S. spontaneum*), usados para medir o acerto do método. |
| **conjunto** | a combinação "tipo de catálogo × genoma". Cada conjunto tem a sua pasta de saída, porque os números não se comparam entre conjuntos. |

### Como o SGE entra na história

Quase todo comando do `kamces` **não calcula nada no terminal**. Ele monta uma lista de tarefas (o **manifesto**, um arquivo de texto com uma linha por tarefa) e a envia à fila com `qsub`. Cada tarefa roda um arquivo `.job` de `pipeline/stages/`, que lê a sua linha do manifesto e chama um script Python ou R.

Na prática:

- você roda `./kamces <comando>` no nó de login, e ele responde com o número do job;
- você acompanha com `qstat -u $USER` ou `./kamces monitorar`;
- os logs ficam na pasta `LOGS` do `config.sh`, uma subpasta por comando.

Os `.job` não devem ser submetidos à mão, porque dependem do manifesto que o `kamces` monta. Já os scripts `.py` e `.R` que eles chamam podem ser rodados sozinhos, e a [parte 5](#5-os-scripts-do-pipeline) mostra como.

### Os nomes dos arquivos

| Arquivo | Padrão |
|---|---|
| catálogo | `{espécie}[_tipo]_{k}_scaled{N}.sig`, ex.: `officinarum_uniformizado_filtrado_repetitivo_50_scaled500.sig` |
| saída da janela deslizante | `{cromossomo}_k{k}_sc{N}_w{w}_d{d}.parquet`, ex.: `Chr01_Hap1_k50_sc500_w1000000_d1000.parquet` |
| vencedora por janela | o mesmo nome, em `.csv` |
| moda móvel | `{cromossomo}_k{k}_sc{N}_rolling_mode_w{largura}_d{passo}.csv` |
| pintura | `{cromossomo}_k{k}_sc{N}_w{w}_d{d}_pintura_moda.svg` (com passo) ou `..._pintura_moda_sem_passo.svg` (em blocos) |

Nos cromossomos de validação, o nome ganha um prefixo: `of_` (LA Purple), `sp_` (Np-X) ou `AP85_` (AP85-441).

---

## 2. Instalação no cluster

Tudo acontece no nó de login do cluster, dentro da pasta `pipeline/`.

**1. Copie a pasta `pipeline/` para o cluster** e entre nela:

```bash
cd /caminho/no/cluster/KaMcEs/pipeline
chmod +x kamces
```

**2. Crie a sua configuração.** O `config.sh` é o **único arquivo que você edita**: todos os caminhos e parâmetros estão nele.

```bash
cp config.sh.exemplo config.sh
nano config.sh
```

O mínimo a ajustar:

| Variável | O que pôr |
|---|---|
| `BASE`, `KAMCES_DIR`, `DATA` | a sua pasta no cluster, a pasta `pipeline/` e a pasta de dados |
| `MODULE_PYTHON`, `MODULE_R`, `MODULE_SOURMASH` | os nomes dos módulos do seu cluster (`module avail` lista); `""` para não carregar |
| `KS`, `SCALEDS`, `SPECIES` | os *k*, os *scaled* e as espécies. O TCC usou `KS="19 31 50"` e `SCALEDS="50 100 200 500"` |
| `WINDOW_SIZE`, `STEP` | a janela e o passo padrão, em pb. O TCC usou `1000000` e `1000` |
| `CATALOGS_DIR` | onde os catálogos serão gravados |
| `GENOME_DIR` | a pasta com os FASTA do genoma a pintar, **um arquivo por cromossomo** |
| `GENOME_VALID_DIRS` | os cromossomos de validação, no formato `rótulo:pasta:padrão` (há um exemplo no arquivo) |
| `SRA_BASE_URL` | o servidor de onde os FASTQ são baixados |
| `QUEUE`, `MAX_JOBS`, `MEM_FREE` | a fila do SGE, quantas tarefas ao mesmo tempo e quanta RAM livre cada uma pede |
| `R_ENV_DIR` | a pasta dos pacotes do R |
| `CENTROMEROS`, `TELOMEROS` | as saídas do CentIER e do tidk, se quiser marcar centrômeros e telômeros nas pinturas |

Cada variável está comentada no próprio `config.sh.exemplo`.

**3. Exporte a senha do servidor de FASTQ.** Ela **nunca** vai para o `config.sh` nem para o git:

```bash
export SRA_USER='usuario'
export SRA_PASSWORD='...'
```

**4. Instale as dependências Python** (precisa de internet, por isso no nó de login). O jeito recomendado cria um ambiente virtual a partir do Python do módulo do sourmash:

```bash
./kamces setup --venv-sourmash
```

As alternativas são `./kamces setup --venv` (ambiente isolado) e `./kamces setup` (instala em `PY_PKGS`). Se um import falhar, `./kamces setup --diagnose` mostra o erro real.

**5. Instale os pacotes do R** na pasta `R_ENV_DIR`. Os gráficos usam `scattermore`, `ggplot2`, `dplyr`, `tidyr`, `patchwork`, `zip` e `arrow`; as pinturas, o `chromDraw` (Bioconductor) e, opcionalmente, o `rsvg`:

```bash
export R_ENV_DIR=/caminho/do/R_env      # o mesmo do config.sh
mkdir -p "$R_ENV_DIR"
Rscript -e 'install.packages(c("scattermore","ggplot2","dplyr","tidyr","patchwork","zip","arrow","BiocManager"), lib = Sys.getenv("R_ENV_DIR"), repos = "https://cloud.r-project.org")'
Rscript -e '.libPaths(Sys.getenv("R_ENV_DIR")); BiocManager::install("chromDraw", lib = Sys.getenv("R_ENV_DIR"), update = FALSE)'
```

**6. Confira o ambiente.** O `doctor` roda num nó de execução e diz qual Python e quais pacotes cada etapa enxerga:

```bash
./kamces doctor            # vai para a fila; o resultado sai no log
./kamces doctor --local    # o mesmo, aqui no nó de login
./kamces status            # quantos catálogos, tabelas e gráficos já existem
```

---

## 3. O pipeline do começo ao fim

Esta é a sequência usada no TCC. Rode cada passo só depois que os jobs do anterior terminarem (`qstat -u $USER` vazio, ou `./kamces monitorar` sem erros).

Duas convenções valem para quase todos os comandos:

- **o conjunto de catálogos** é escolhido por uma opção: `--uniform` (padrão), `--normal`, `--exclusivos`, `--normalizados`, `--exclusivos-normalizados`, `--repetitivos`, `--repetitivos-normalizados` ou `--all` (completo e uniformizado). As opções podem ser somadas;
- **os cromossomos** são escolhidos com `--genomas principal` (padrão, o `GENOME_DIR`), `validacao`, `valid_AP85` (validação mais o AP85-441) ou `ambos`.

Para testar antes de rodar tudo, quase todo comando aceita `--sample N` (só os *N* primeiros), e `KS` e `SCALEDS` podem ser trocados na frente do comando, sem editar o `config.sh`:

```bash
KS=50 SCALEDS=500 ./kamces sliding --genomas validacao --sample 2
```

### Passo 1. Catálogos de cada espécie

Baixa as leituras de cada acesso, faz o *sketch* e apaga o FASTQ. Depois junta os acessos de cada espécie num catálogo e deriva os *scaled* maiores.

```bash
./kamces catalogs-ms --inventario           # só mostra o que falta (não submete)
./kamces catalogs-ms                        # submete
./kamces catalogs-ms --uniformizado padrao  # os catálogos uniformizados
./kamces refs                               # confere se a janela deslizante achará os catálogos
```

A lista de acessos de cada espécie está em `pipeline/stages/catalogs.py`; o total de bases e o tamanho de cada um, em `pipeline/stages/bases_acessos.tsv` e `tamanhos_acessos.tsv`. Se algum acesso falhar, `./kamces catalogs-ms --reparar` refaz só o que faltou.

**Saída:** `CATALOGS_DIR/{espécie}[_uniformizado]_{k}_scaled{N}.sig`.

### Passo 2. Catálogos normalizados (opcional)

A normalização digital (khmer) é feita **fora** do KaMcEs. Ponha os arquivos, nomeados `{espécie}_k{K}_sc{N}_normalized.sig`, na pasta `CATALOGS_NORM_DIR`. O KaMcEs cria sozinho ligações com o nome padrão na primeira vez que um comando recebe `--normalizados`.

### Passo 3. Espectros de *k-mers* e remoção de erros

```bash
./kamces hist --tabela                # uma tabela de espectro por catálogo
./kamces hist --so-plot               # as figuras, a partir das tabelas
./kamces filtrar --so-calcular        # só calcula os cortes e mostra
./kamces filtrar                      # remove os k-mers de erro
```

O corte é de 30% do primeiro pico do espectro, calculado por catálogo e *k*, e fica gravado no fim do `config.sh` (bloco `FILTRO_CK`). Nos uniformizados vale o corte fixo de `FILTRO_MIN`.

**Saída:** `{catálogo}_filtrado_{k}_scaled{N}.sig`, ao lado do original, e as figuras e tabelas em `HIST_DIR`.

### Passo 4. *K-mers* repetitivos e exclusivos

```bash
./kamces filter-TE                    # repetitivos: abundância > 100 (FILTRO_TE)
./kamces exclusivos                   # exclusivos: o que só uma espécie tem
./kamces exclusivos --resumo          # a tabela de quanto sobrou
```

**Saída:** `{catálogo}_filtrado_repetitivo_{k}_scaled{N}.sig`, `{catálogo}_filtrado_exclusivos_{k}_scaled{N}.sig` e a tabela `CATALOGS_DIR/exclusivos_por_tipo.tsv`.

### Passo 5. Janela deslizante

Para cada cromossomo, *k*, *scaled* e catálogo, calcula a contenção (e os índices de Jaccard, cosseno e Bray-Curtis) de cada janela. É a etapa mais pesada.

```bash
./kamces refs --repetitivos                       # os catálogos estão todos lá?
./kamces sliding --repetitivos --genomas validacao --w 1mb --d 1kb
./kamces sliding --repetitivos --genomas principal --w 1mb --d 1kb
./kamces refazer --repetitivos --w 1mb --d 1kb    # confere e re-submete o que falhou
```

**Saída:** um Parquet por cromossomo × *k* × *scaled*, com uma linha por janela × espécie, na pasta `INDEXES_*` do conjunto.

### Passo 6. Gráficos dos índices (opcional)

```bash
./kamces plots --repetitivos --genomas validacao --w 1mb --d 1kb
```

**Saída:** um zip de PNG por cromossomo, na pasta `PLOTS_*` do conjunto.

### Passo 7. Espécie vencedora, moda móvel e pinturas

```bash
# a espécie de maior contenção em cada janela (um CSV por Parquet)
./kamces pre-rolling-mode --repetitivos --genomas ambos --w 1mb --d 1kb

# a moda móvel, em % das janelas de cada cromossomo: com passo de uma janela e em blocos
./kamces rolling-mode --repetitivos --genomas ambos --porcentagem --w "5 10 20 25 30"
./kamces rolling-mode --repetitivos --genomas ambos --porcentagem --w "5 10 20 25 30" --sem-passo

# as pinturas, com centrômeros (CentIER) e telômeros (tidk) do config.sh
./kamces pintura --modo moda --repetitivos --genomas ambos --w 1mb --d 1kb

# sem suavizar: só officinarum e spontaneum disputam cada janela, e cada janela pinta o próprio passo
./kamces pre-rolling-mode --repetitivos --genomas ambos --w 1mb --d 1kb --so-of-sp
./kamces pintura --modo vencedora --repetitivos --genomas ambos --w 1mb --d 1kb --so-of-sp
```

No `rolling-mode`, o `--w` são as **larguras da moda**, não a janela do `sliding`.

**Saída:** os CSV em `PRE_ROLLING_DIR` e `ROLLING_DIR` e os SVG em `PINTURA_DIR`: uma figura por cromossomo × *k* × *scaled*, com uma barra por largura da moda.

> No TCC, a pintura da SP80-3280 usou só *S. officinarum* e *S. spontaneum*: cada trecho foi para a maior proporção entre as duas. A `pintura --modo moda` aplica essa regra desde 24/11 (as colunas `prop_` do `rolling-mode`), e os scripts de [`cluster/resumo_pinturas/`](#resumo-das-pinturas-clusterresumo_pinturas) também.
>
> **Sem suavização** (desde 14/12): com `--so-of-sp`, o `pre-rolling-mode` deixa só *S. officinarum* e *S. spontaneum* disputarem cada janela (*S. robustum* e *S. barberi* ficam de fora), e a `pintura --modo vencedora` pinta esses CSV direto, sem moda e sem a divisão pela proporção: cada janela do `sliding` pinta o próprio passo (do centro dela, meio passo para cada lado) com a vencedora. Os CSV vão para `PRE_ROLLING_DIR/<conjunto>_of_sp/` e os SVG (`…_pintura_vencedora.svg`) para `PINTURA_DIR/<conjunto>_of_sp/`; os de sempre não são tocados. Com passo de 1 kbp a barra tem muitos blocos, e o chromDraw demora mais (cerca de 5 min com 100 mil blocos).

### Passo 8. Pontos de troca da ancestralidade (`signal` e `rupture`)

Em vez de suavizar as vencedoras, procura onde o sinal muda de nível. O sinal de cada janela é a **diferença** entre as contenções: `diff = contenção(spontaneum) − contenção(officinarum)` (positivo, mais *spontaneum*; negativo, mais *officinarum*). O `rupture` segmenta esse sinal com o pacote [ruptures](https://centre-borelli.github.io/ruptures-docs/) (custo L2, a busca exata do `KernelCPD` com núcleo linear), para cada valor da penalidade.

```bash
# uma vez: o ruptures no python das tarefas (o mesmo modo de instalação de antes)
./kamces setup --venv-sourmash ruptures

# o sinal (sem sobreposição: uma janela a cada w pb; --passo-sinal muda isso)
./kamces signal --repetitivos --ks 50 --scaleds 500 --w 1mb --d 1kb

# os segmentos, para vários beta de uma vez (pen = beta × ln n; 2 = BIC)
./kamces rupture --repetitivos --ks 50 --scaleds 500 --pen "1 2 5 10 20" --min-seg 2mb
```

A primeira rodada confere e cria as pastas em `RUPTURAS_DIR` (padrão `$DATA/rupturas`), com um `LEIAME.txt`; as seguintes só dizem que elas já existiam:

| Pasta | O que tem |
|---|---|
| `sinal/<conjunto>/<cromossomo>/` | `…_p<passo>_sinal.tsv`: uma linha por janela, com as duas contenções e o `diff` (NA quando a janela não tem *hash*) |
| `pontos/<conjunto>/<cromossomo>/` | `…_rupturas.tsv`: os segmentos de cada beta, com início, fim, número de janelas, médias e o rótulo pelo sinal da média do `diff` |
| `calibracao/` | a ancestralidade conhecida (R570) e as métricas de cada beta |
| `figuras/` | as figuras das segmentações |

Antes de dividir pela penalidade, o sinal é dividido pelo ruído (σ robusto, pelo MAD das diferenças entre janelas vizinhas); assim o mesmo beta serve para cromossomos e *k* diferentes. O `--min-seg` é o menor segmento, em pb (no mínimo 2 janelas do sinal). Como as outras pastas de saída, troque `RUPTURAS_DIR` no `config.sh` ao mudar de cultivar.

### Atalho

`./kamces all` encadeia os passos 1, 5 e 6 com `-hold_jid` (cada etapa espera a anterior). É útil quando a configuração já está validada.

---

## 4. Os comandos do `kamces`

Rode sempre de dentro de `pipeline/`. Todos leem o `config.sh`.

| Comando | O que faz | Opções principais |
|---|---|---|
| `setup` | instala as dependências Python | `--venv-sourmash` (recomendado), `--venv`, `--diagnose` |
| `doctor` | diz o que cada etapa enxerga (Python, pacotes, módulos) | `--local` |
| `status` | conta catálogos, tabelas e gráficos já feitos | – |
| `catalogs-ms` | catálogos por espécie (baixa, faz o *sketch*, apaga) | `--inventario`, `--detalhe`, `--uniformizado padrao,metade,quarto`, `--so-merge`, `--reparar` |
| `derivar` | deriva *scaled* maiores dos catálogos que já existem | `--simular`, `--validar`, `--force` |
| `hist` | espectros de *k-mers* dos catálogos | `--tabela`, `--so-plot`, `--niveis`, `--catalogos`, `--grid`, `--compara`, `--corte`, `--xmax`, `--local` |
| `filtrar` | remove os *k-mers* de erro (30% do primeiro pico) | `--so-calcular`, `--catalogos`, `--sample` |
| `filter-TE` | mantém só os *k-mers* repetitivos | `--acima N`, `--catalogos`, `--sample` |
| `exclusivos` | catálogos de *k-mers* exclusivos de cada espécie | `--catalogos`, `--sample`, `--resumo` |
| `refs` | confere se a janela deslizante achará cada catálogo | conjunto |
| `sliding` | janela deslizante: um Parquet por cromossomo × *k* × *scaled* | conjunto, `--genomas`, `--w`, `--d`, `--sample`, `--juntos` |
| `inteiro` | o cromossomo inteiro, sem janela, contra cada catálogo | conjunto, `--genomas`, `--sample`, `--local` |
| `plots` | gráficos dos índices ao longo de cada cromossomo | `--metricas`, `--escalas`, `--ks`, `--scaleds`, `--linha`, `--suavizar`, `--sem-banda`, `--catalogos` |
| `pintura` | pinturas por janela, por faixa, da moda móvel ou da vencedora sem suavizar | `--modo janela\|faixa\|moda\|vencedora`, `--metricas`, `--centromeros`, `--telomeros`, `--so-of-sp` (vencedora) |
| `pre-rolling-mode` | a espécie vencedora de cada janela, em CSV | `--w`, `--d`, `--ks`, `--scaleds`, `--so-of-sp`, `--local` |
| `rolling-mode` | a moda móvel das vencedoras | `--w "..."` (larguras), `--porcentagem`, `--sem-passo`, `--local` |
| `signal` | o sinal `diff` (spontaneum − officinarum) de cada janela, sem sobreposição; cria as pastas de `RUPTURAS_DIR` | `--w`, `--d`, `--ks`, `--scaleds`, `--passo-sinal`, `--local` |
| `rupture` | os pontos de troca do sinal (ruptures, custo L2), um conjunto de segmentos por beta | `--pen "..."` (obrigatório), `--min-seg`, `--ks`, `--scaleds`, `--local` |
| `all` | catálogos, janela deslizante e gráficos encadeados | as do `sliding` |
| `refazer` | confere as saídas do `sliding`, apaga o que quebrou e re-submete | `--varrer` (só relata), `--sem-apagar`, `--estados`, `--rapido`, `--funda` |
| `monitorar` | lista os erros dos jobs, cada um uma vez | `--sliding`, `--plots`, `--refazer`, `--job N`, `--todas` |
| `renomear-janelas` | põe `_w{w}_d{d}` no nome de saídas antigas | `--aplicar` |
| `padronizar-nomes` | corrige nomes antigos de cromossomo nas saídas | `--aplicar` |
| `limpar` | apaga CSV soltos na árvore de Parquet, só se o Parquet existir | – |
| `clean-parts` | descarta partes de jobs interrompidos (pede confirmação) | – |
| `--version` | a versão do pacote | – |

> **Não funcionam nesta versão:** `cache`, `bench` e `bench-ms`. Eles dependem de `cache_catalogos.job`, `bench.py` e `bench_ms.py`, que não fazem parte do pacote.

O manual completo, com o porquê de cada decisão, está em [`pipeline/README.md`](pipeline/README.md).

---

## 5. Os scripts do `pipeline/`

### Arquivos de configuração e apoio

| Arquivo | Para que serve |
|---|---|
| `kamces` | o comando principal: monta os manifestos e submete os jobs |
| `config.sh.exemplo` | modelo da configuração; copie para `config.sh` |
| `VERSION` | a versão e o histórico de mudanças |
| `lib/common.sh` | carregado por todas as etapas: lê o `config.sh`, carrega os módulos e prepara o Python |
| `lib/corrente.sh` | encadeia os jobs do `sliding` para abrir um catálogo por vez |
| `lib/parquetio.py` | grava os Parquet em partes, para retomar um job interrompido |
| `lib/catcache.py` | a cópia `.npy` dos catálogos, lida pelo `sliding` quando existe |
| `lib/tabio.py` | lê e grava CSV ou Parquet pela extensão |
| `stages/bases_acessos.tsv`, `stages/tamanhos_acessos.tsv` | total de bases e tamanho em disco de cada acesso SRA |

### Scripts que podem ser rodados sozinhos

Estes não dependem do SGE. Rode com o Python do ambiente instalado no [passo 4 da instalação](#2-instalação-no-cluster), de dentro de `pipeline/`. Os exemplos mostram as opções principais; `python3 <script> --help` lista todas. Os nomes em maiúsculas (`CATALOGS_DIR`, `INDEXES_DIR`...) são as pastas do seu `config.sh`.

**`stages/sliding.py`**: a janela deslizante de **um** FASTA contra os catálogos de **um** *k* e *scaled*. O `--references` lista os rótulos dos catálogos (o nome sem `_{k}_scaled{N}.sig`), separados por vírgula.

```bash
python3 stages/sliding.py --fasta Chr01_Hap1.fasta --reference-dir CATALOGS_DIR \
    --references officinarum_uniformizado_filtrado_repetitivo,robustum_uniformizado_filtrado_repetitivo,spontaneum_uniformizado_filtrado_repetitivo,barberi_uniformizado_filtrado_repetitivo \
    -k 50 --scaled 500 -w 1000000 -d 1000 --output Chr01_Hap1_k50_sc500_w1000000_d1000.parquet
```

A saída tem uma linha por janela × catálogo, com a contenção (`window_containment_in_reference`), os índices de Jaccard, cosseno e Bray-Curtis e a posição da janela. Se o processo cair no meio, rodar o mesmo comando continua de onde parou.

**`stages/inteiro.py`**: o mesmo, com o cromossomo inteiro como uma janela só.

```bash
python3 stages/inteiro.py --fasta Chr01_Hap1.fasta --reference-dir CATALOGS_DIR \
    --references officinarum,robustum,spontaneum,barberi -k 50 --scaled 500 --output Chr01_Hap1_k50_sc500.tsv
```

**`stages/pre_rolling_mode.py`**: a espécie vencedora de cada janela, a partir da pasta de Parquet de um cromossomo.

```bash
python3 stages/pre_rolling_mode.py --pasta INDEXES_DIR/Chr01_Hap1 --saida PRE_ROLLING_DIR/Chr01_Hap1 --w 1000000 --d 1000 --ks 50 --scaleds 500
```

**`stages/rolling_mode.py`**: a moda móvel, a partir da pasta de CSV de um cromossomo.

```bash
python3 stages/rolling_mode.py --pasta PRE_ROLLING_DIR/Chr01_Hap1 --saida ROLLING_DIR/Chr01_Hap1 --w 5 10 20 --porcentagem
python3 stages/rolling_mode.py --pasta PRE_ROLLING_DIR/Chr01_Hap1 --saida ROLLING_DIR/Chr01_Hap1 --w 5 10 20 --porcentagem --sem-passo
```

**`stages/sinal.py`**: o sinal `diff` de cada Parquet da pasta de um cromossomo.

```bash
python3 stages/sinal.py --pasta INDEXES_DIR/Chr01_Hap1 --saida RUPTURAS_DIR/sinal/repetitivo/Chr01_Hap1 --w 1000000 --d 1000 --ks 50 --scaleds 500
```

**`stages/ruptura.py`**: os segmentos de cada sinal da pasta, um bloco por beta.

```bash
python3 stages/ruptura.py --pasta RUPTURAS_DIR/sinal/repetitivo/Chr01_Hap1 --saida RUPTURAS_DIR/pontos/repetitivo/Chr01_Hap1 --pen 1 2 5 10 20 --min-seg 2000000
```

**`stages/pintura_chromdraw.py`** + **`stages/chromdraw.R`**: as pinturas da moda móvel. O Python monta a entrada do chromDraw, chama o `chromdraw.R` e acaba o SVG.

```bash
export R_ENV_DIR=/caminho/do/R_env
python3 stages/pintura_chromdraw.py ROLLING_DIR/Chr01_Hap1 PINTURA_DIR \
    --centromeros Chr01_Hap1.fasta_centromere_range.txt --telomeros Chr01_Hap1_telomeric_repeat_windows.tsv
```

**`stages/plots.R`**, **`stages/pintura.R`**, **`stages/pintura_faixas.R`**: os gráficos dos índices, a pintura janela a janela e a pintura por faixa, a partir da pasta de Parquet de um cromossomo.

```bash
export R_ENV_DIR=/caminho/do/R_env KAMCES_W=1000000 KAMCES_D=1000
Rscript --vanilla stages/plots.R INDEXES_DIR/Chr01_Hap1 PLOTS_DIR
Rscript --vanilla stages/pintura.R INDEXES_DIR/Chr01_Hap1 PINTURA_DIR contencao
Rscript --vanilla stages/pintura_faixas.R INDEXES_DIR/Chr01_Hap1 PINTURA_DIR window_containment_in_reference
```

**`stages/filtrar_sig.py`**: corta os *k-mers* de baixa (ou alta) abundância de um catálogo, sem carregá-lo inteiro na memória. Equivale ao `sourmash sig filter`.

```bash
python3 stages/filtrar_sig.py --entrada officinarum_31_scaled100.sig --saida officinarum_filtrado_31_scaled100.sig --minimo 6
python3 stages/filtrar_sig.py --entrada officinarum_uniformizado_31_scaled100.sig --saida officinarum_uniformizado_filtrado_repetitivo_31_scaled100.sig --minimo 101
python3 stages/filtrar_sig.py --confere-sourmash     # compara com o sourmash instalado
```

**`stages/exclusivos.py`**: o catálogo exclusivo de uma espécie (o dela menos os das outras). Equivale à cadeia de `sourmash sig subtract`.

```bash
python3 stages/exclusivos.py --entrada officinarum_filtrado_31_scaled500.sig \
    --subtrai robustum_filtrado_31_scaled500.sig spontaneum_filtrado_31_scaled500.sig barberi_filtrado_31_scaled500.sig \
    --saida officinarum_filtrado_exclusivos_31_scaled500.sig
```

**`stages/hist_kmers.py`** + **`stages/hist_plano.py`** + **`stages/hist_kmers.R`**: o espectro de *k-mers*. O primeiro gera a tabela, o segundo decide o que vai em cada figura e o terceiro desenha.

```bash
python3 stages/hist_kmers.py --catalogs-dir CATALOGS_DIR --saida hist_kmers.tsv --raizes officinarum robustum spontaneum barberi --ks 31 --scaled 500
python3 stages/hist_plano.py --tabela hist_kmers.tsv --base figuras/hist_kmers --saida-dir plano/ --raizes officinarum robustum spontaneum barberi
Rscript --vanilla stages/hist_kmers.R plano/
```

**`stages/filtro_ck.py`**: calcula o corte do `filtrar` (30% do primeiro pico) a partir das tabelas do `hist --tabela`.

```bash
python3 stages/filtro_ck.py --tabelas-dir HIST_DIR --catalogos officinarum spontaneum --ks 31 50 --scaleds 500
```

**`stages/uniformizar.py`**: escolhe, por espécie, os acessos cuja soma de bases mais se aproxima da referência.

```bash
python3 stages/uniformizar.py --species officinarum robustum spontaneum barberi --referencia spontaneum --niveis padrao
```

**`stages/derivar.py`**: deriva *scaled* maiores a partir do mais fino que já existe.

```bash
python3 stages/derivar.py --catalogs-dir CATALOGS_DIR --species officinarum spontaneum --ks 31 --scaled 50 100 200 500 --simular
```

**`stages/catalogs.py`**: a via antiga dos catálogos, em Python puro, lendo os FASTQ direto da rede. Hoje o `catalogs-ms` usa o `sourmash scripts manysketch`, mais rápido, mas este script também guarda a **lista de acessos de cada espécie**, usada pelo `catalogs-ms`.

```bash
python3 stages/catalogs.py --print-plan --species officinarum --ks 31 --scaled 500   # só mostra o plano
```

**Conferências e manutenção:**

| Script | Uso |
|---|---|
| `stages/checkrefs.py` | `python3 stages/checkrefs.py --catalogs-dir DIR --species officinarum spontaneum --ks 50 --scaleds 500` (sai com erro se faltar algum catálogo) |
| `stages/checar_sliding.py` | classifica as saídas do `sliding` (ausente, curta, ilegível...); chamado pelo `refazer` |
| `stages/consolidar.py` | `python3 stages/consolidar.py --saida ARQUIVO.parquet` junta as partes de um Parquet interrompido |
| `stages/inteiro_tabela.py` | `python3 stages/inteiro_tabela.py --raiz INTEIRO_DIR --tabela INTEIRO_DIR/inteiro.tsv` junta as saídas do `inteiro` |
| `stages/hist_tabelas.py` | lista, confere e junta as tabelas do `hist --tabela`; chamado pelo `hist` |
| `stages/normalizados.py` | `python3 stages/normalizados.py --origem CATALOGS_NORM_DIR --destino CATALOGS_DIR --especies "officinarum robustum spontaneum barberi"` cria as ligações dos normalizados |
| `stages/reparar_zips.py` | `--varrer` lista os zips por acesso quebrados; `--derivar` refaz os *scaled* grossos; chamado por `catalogs-ms --reparar` |
| `stages/zips_ok.py` | `python3 stages/zips_ok.py --dir PASTA` lista os zips que abrem |
| `stages/planejar_disco.py` | `python3 stages/planejar_disco.py --teto-gb 1000` diz quantas tarefas de catálogo cabem num limite de disco |
| `stages/plano_catalogo.py` | divide o manifesto do `sliding` em passadas de um catálogo por vez |
| `stages/sigfluxo.py` | biblioteca: lê `.sig` em fluxo, sem carregar tudo na memória |
| `stages/monitorar.py` | lê a fila e os logs; chamado por `./kamces monitorar` |
| `stages/renomear_janelas.py` | `python3 stages/renomear_janelas.py --arvores INDEXES_DIR` (só mostra; `--aplicar` renomeia) |
| `stages/padronizar_nomes.py` | corrige nomes antigos de cromossomo; chamado por `./kamces padronizar-nomes` |
| `stages/limpar.py` | `python3 stages/limpar.py --dir INDEXES_DIR` lista CSV soltos; `--apagar` apaga os seguros |
| `stages/checkflags.py`, `checkvars.py`, `checkr.py` | conferências automáticas que o `kamces` roda antes de cada submissão |
| `stages/setup.sh` | instalação; chamado por `./kamces setup` |

### Os `.job` (submetidos pelo `kamces`)

Cada `.job` é uma tarefa do SGE e lê uma linha do manifesto que o `kamces` montou. Não os submeta à mão.

| Job | Comando | O que a tarefa faz |
|---|---|---|
| `catalogs_ms.job` | `catalogs-ms` | baixa um acesso, faz o *sketch* com `manysketch`, apaga o FASTQ |
| `catalogs_ms_merge.job` | `catalogs-ms` | junta os acessos de cada espécie e deriva os *scaled* |
| `reparar_zips.job` | `catalogs-ms --reparar` | deriva os *scaled* grossos dos zips consertados |
| `hist.job`, `hist_tabela.job` | `hist` | espectros de *k-mers* |
| `filtrar.job`, `filter_te.job` | `filtrar`, `filter-TE` | filtro de abundância de um catálogo |
| `exclusivos.job`, `exclusivos_tabela.job` | `exclusivos` | catálogo exclusivo de uma espécie e a tabela final |
| `sliding.job`, `consolidar.job` | `sliding`, `refazer` | janela deslizante de um cromossomo e a junção das partes |
| `refazer.job` | `refazer` | confere as saídas e re-submete o que falta |
| `inteiro.job`, `inteiro_tabela.job` | `inteiro` | cromossomo inteiro e a tabela final |
| `plots.job` | `plots` | gráficos de um cromossomo |
| `pre_rolling_mode.job`, `rolling_mode.job` | `pre-rolling-mode`, `rolling-mode` | vencedoras e moda móvel de um cromossomo |
| `signal.job`, `rupture.job` | `signal`, `rupture` | sinal e pontos de troca de um cromossomo |
| `pintura.job` | `pintura` | pinturas de um cromossomo |
| `padronizar_nomes.job` | `padronizar-nomes` | renomeação das saídas antigas |
| `doctor.job` | `doctor` | diagnóstico do ambiente |

---

## 6. Testes de custo computacional

Os quatro scripts de [`testes/custo_computacional/`](testes/custo_computacional) medem, para 4 amostras (uma por espécie) e 13 valores de *k* (4 a 31), o tempo, a memória máxima e o tamanho da saída de cada ferramenta. Cada um gera um CSV; os quatro foram juntados à mão em `analises/dados/custo_computacional.csv`, que o script `03_figura09_custo.R` usa.

**Antes de rodar**, edite em cada script a linha `cd ...` (a pasta dos seus dados) e, se quiser, as listas `samples` e `ks`. Todos são submetidos com `qsub` e medem com `/usr/bin/time`.

| Script | Ferramenta | Entrada esperada (na pasta do `cd`) | Saída |
|---|---|---|---|
| `kmc_test.sh` | KMC (`module load kmc`) | todos os `*.fastq.gz` da pasta, cada um contado separadamente | `comp_cost.csv` e os arquivos `kmers_k{k}_*` |
| `frac_min_test.sh` | FracMinHash (FracKMC, pela imagem `frackmc.sif` no Singularity) | `samples/{amostra}_inter.fastq.gz` (pares intercalados) e `frackmc.sif` | `frac_test.csv`, `frac_test_results/`, `frac_test_logs/` |
| `sour_test.sh` | `sourmash sketch dna` (sourmash 4.9.4) | `{amostra}_1.fastq.gz` e `{amostra}_2.fastq.gz` | `sour_test.csv`, `sour_test_results/`, `sour_test_logs/` |
| `branchwater_test.sh` | `sourmash scripts manysketch` (plugin Branchwater) | `manysketch_{amostra}.csv`, com as colunas `name,read1,read2` | `branchwater_test.csv`, `branchwater_results/`, `branchwater_logs/` |

```bash
cd testes/custo_computacional
qsub kmc_test.sh
qsub sour_test.sh
```

> **Erro conhecido:** em `sour_test.sh` e `frac_min_test.sh`, a conversão do tempo usa `$2-60` em vez de `$2*60` quando a execução passa de 1 hora. Corrija para `$2*60` antes de rodar. Os tempos do Sourmash em `custo_computacional.csv` têm esse erro; o tempo real está nos logs de `sour_test_logs/`.

---

## 7. Testes iniciais

As primeiras versões da janela deslizante e dos catálogos, em [`testes/iniciais/`](testes/iniciais). Foram substituídas pelo `pipeline/`, mas continuam funcionando e mostram como o método chegou à forma final.

| Script | O que faz | Como rodar |
|---|---|---|
| `genome_subset_test.py` | recorta 1 Mbp do meio do primeiro registro de um FASTA (precisa do Biopython) | edite `input_file` e `output_file` no script e rode `python3 genome_subset_test.py` |
| `branchwater_SP803280.sh` | faz o *sketch* desse recorte com `sourmash scripts singlesketch`, nos 13 valores de *k* | edite o `cd` e rode `qsub branchwater_SP803280.sh`; espera `SP803280_subset.fasta` |
| `final_catalog.sh` | primeira versão dos catálogos: baixa os acessos de cada espécie e roda `manysketch` em *k* = 7, 19 e 31, *scaled* = 1000 | edite o `cd` e preencha `--user` e `--password` do `wget` **só na sua cópia local, nunca no git**; depois `qsub final_catalog.sh` |
| `index_calc.py` | compara *sketches* de amostras com o *sketch* do genoma e gera um CSV de similaridades | `python3 index_calc.py --input-dir PASTA --sample-pattern "SRR*_k*.sig" --genome-pattern "SP803280_subset_k*.sig" --output similaridade.csv`; os nomes precisam do sufixo da ferramenta (`_sour` ou `_branch`) |
| `sliding_window_sourmash_similarity.py` | primeira janela deslizante; lê os catálogos em `.zip` (`{espécie}_{k}.zip`) | `python3 sliding_window_sourmash_similarity.py --fasta genoma.fasta --reference-dir CATALOGOS -k 31 -w 10000 -d 100 --output saida.csv` |
| `sliding_corrigido.py` | a mesma, lendo `.sig` com o *scaled* no nome e retomando jobs interrompidos | igual ao anterior, mais `--scaled 500` e, para retomar, `--resume-log LOG` |
| `optimized_sliding.py` | a versão que deu origem ao `pipeline/stages/sliding.py`: faz o *hash* em blocos, muito mais rápida | igual ao anterior; `--hash-chunk-size` controla o tamanho do bloco |
| `plot_chr_ancestry.py` | gráfico de barras da contenção por cromossomo, *k* e espécie (pandas, matplotlib e seaborn) | `python3 plot_chr_ancestry.py dados.tsv --genoma AP85 -o contencao`; a tabela precisa das colunas `Genoma`, `Chr_short`, `Catálogo`, `k`, `Espécie` e `Contenção` |

---

## 8. Resumos no cluster

As saídas do KaMcEs têm dezenas de GB. Estes scripts as resumem em tabelas pequenas, que vão para `analises/dados/`.

### Resumo da validação (`cluster/resumo_validacao/`)

Resume o acerto e a margem de separação de cada cromossomo de validação, em todos os catálogos, *k* e *scaled*.

| Arquivo | Função |
|---|---|
| `submeter.sh` | submete o array e o job que junta tudo |
| `job_resumo.sh` | uma tarefa por genoma (LA Purple, Np-X, AP85-441); chama o `resumo_validacao.R` |
| `job_juntar.sh` | junta as três saídas em `resumo_validacao/final/` |
| `resumo_validacao.R` | lê os Parquet do `sliding` e grava `summary.tsv`, `curves.tsv.gz`, `arquivos_lidos.tsv` e `especies_lidas.tsv` |

Precisa do R com `data.table` e `arrow` (ou `nanoparquet`). Os jobs procuram as pastas `Chr_SP_indexes_parquet_valid_*` dentro de `BASE` e o R em `BASE/scripts/R_env`.

```bash
export BASE=/caminho/do/projeto
mkdir -p $BASE/scripts/resumo_validacao
cp cluster/resumo_validacao/* $BASE/scripts/resumo_validacao/
cd $BASE/scripts/resumo_validacao
bash submeter.sh
```

O `resumo_validacao.R` também roda sozinho:

```bash
Rscript resumo_validacao.R --out saida/ --pattern "^of_" PASTA_DO_SLIDING_1 PASTA_DO_SLIDING_2
```

**Saída:** `$BASE/resumo_validacao/final/`. Copie cada `summary.tsv` para `analises/dados/resumo_validacao/<genoma>/`.

### Resumo das pinturas (`cluster/resumo_pinturas/`)

Resume as pinturas da SP80-3280 e da validação com a regra de duas espécies (a maior proporção entre *S. officinarum* e *S. spontaneum* em cada trecho da moda). Lê as saídas do `sliding`, do `pre-rolling-mode` e do `rolling-mode` dos repetitivos, com *k* = 50, *scaled* = 500 e janela de 1 Mbp com passo de 1 kbp, além do CentIER e do tidk. Não altera nenhuma delas.

Precisa que o `rolling-mode` tenha gravado as colunas `prop_` (versões a partir de 24/11/2026).

| Arquivo | Função |
|---|---|
| `rodar_44.sh` | monta a lista de cromossomos e submete |
| `resumo_44.job` | uma tarefa por cromossomo ou, com `JUNTAR=1`, o passo final |
| `resumo_44.py` | o resumo em si: subcomandos `conferir`, `tarefa` e `juntar` |

```bash
cd cluster/resumo_pinturas
export KAMCES=/caminho/do/pipeline      # a pasta com o config.sh
bash rodar_44.sh conferir               # o que existe e o que falta
bash rodar_44.sh testar                 # um cromossomo, aqui, sem fila
bash rodar_44.sh submeter               # tudo
```

**Saída:** `DATA/resumo_44/resumo_44.tar.gz`. Descompacte em `analises/dados/resumo_44/`.

### Tabela dos catálogos (`cluster/tabela_catalogos/`)

Conta, para a Tabela 7, os *k-mers* de cada catálogo da Figura 10 (completo, uniformizado e normalizado; *k* = 50 e *scaled* = 500 por padrão) e as leituras e bases dos FASTQ da normalização digital. Os `.sig` são lidos em fluxo pelo `sigfluxo.py` do pipeline, sem teto de abundância, com memória constante. Leituras e bases do completo e do uniformizado não são contadas aqui: vêm do SraRunTable (`analises/dados/sra_runinfo.tsv`).

| Arquivo | Função |
|---|---|
| `rodar_tabela.sh` | `conferir` (lista o que vai ser lido, sem submeter), `testar` e `submeter` |
| `tabela_catalogos.job` | uma tarefa por `.sig` ou FASTQ ou, com `JUNTAR=1`, o passo final |
| `tabela_catalogos.py` | subcomandos `conferir`, `tarefa` e `juntar` |

```bash
cd cluster/tabela_catalogos
export KAMCES=/caminho/do/pipeline      # a pasta com o config.sh
bash rodar_tabela.sh conferir           # confira os catálogos e os FASTQ normalizados
# se os FASTQ normalizados não forem achados:
# export NORM_FASTQ_DIRS="/pasta/dos/normalizados"
bash rodar_tabela.sh submeter
```

**Saída:** `DATA/tabela_catalogos/tabela_catalogos.tar.gz`. Copie `final/catalogos_*.tsv` para `analises/dados/tabela_catalogos/`.

---

## 9. Figuras, tabelas e números do TCC

Tudo em [`analises/`](analises) roda num computador pessoal, a partir dos dados de `analises/dados/` e das pinturas de `pinturas/`.

### Instalação

- Python 3.12: `pip install -r analises/requirements.txt`
- R 4.6, com estes pacotes:

```r
install.packages(c("ggplot2","dplyr","tidyr","readr","stringr","scales","ggtext","fishualize","showtext"))
```

Na primeira vez, o R baixa a fonte IBM Plex Sans; sem internet, usa a padrão.

### Rodar tudo

```bash
cd analises
python executa_tudo.py                                   # acha o Rscript sozinho
python executa_tudo.py "C:/Program Files/R/R-4.6.1/bin/Rscript.exe"   # ou diga onde ele está
```

Leva cerca de 1min30 e grava em `analises/figuras/` e `analises/tabelas/`.

### Rodar um script só

Cada script roda sozinho, de dentro de `analises/scripts/`. Os de número 09 a 11 leem tabelas gravadas pelos anteriores, então respeite a ordem dos números na primeira vez.

```bash
cd analises/scripts
python 05_tabela07.py
Rscript 03_figura09_custo.R
```

| Script | Gera | Lê |
|---|---|---|
| `01_figura01_producao.R` | Figura 1: produção mundial das culturas açucareiras | `dados/faostat_culturas.csv` |
| `02_figura02_pedigree.py` | Figura 2: pedigree da SP80-3280, em duas paletas | `pedigree_dados.py` e `dados/pedigree/layout.svg` |
| `03_figura09_custo.R` | Figura 9 e as razões da seção 4.1 (`custo_razoes_k.csv`, `custo_razoes_input.csv`) | `dados/custo_computacional.csv` |
| `04_figura10_histogramas.R` | Figura 10: espectros de *k-mers* | `dados/hist/hist.tsv` |
| `05_tabela07.py` | Tabela 8: primeiro pico, limiar e fração de *k-mers* de erro (o nome do arquivo é da numeração antiga) | `dados/hist/` |
| `06_figuras11_14_tabela08.R` | Figuras 11 a 14 e Tabela 9: exclusivos, acerto, margem e curvas | `dados/data_cena.csv` e `dados/resumo_validacao/` |
| `07_figuras15_17.py` | Figuras 15 a 17: recortes das grades de índices | `dados/grades/` |
| `08_extrai_validacao.py` | fração de cada espécie nas pinturas de validação (`pinturas_validacao*.csv`) | `../pinturas/validacao/` |
| `09_tabela09.py` | Tabela 10: acerto da validação depois da moda | as tabelas do 08 |
| `10_tabela10.py` | Tabela 11: composição da SP80-3280 por grupo de homologia | `../pinturas/SP80-3280/` e `dados/resumo_44/` |
| `11_figuras18_19.py` | Figuras 18 e 19: as pinturas de um cromossomo e dos 105 | `../pinturas/SP80-3280/`, `dados/resumo_44/` e as tabelas do 10 |
| `12_contas_secao44.py` | contas da seção 4.4 (`contas_secao44.json`) | nada |
| `13_figura_cariotipo_r570.py` | Figura 21: as pinturas dos 67 cromossomos da R570, com os parâmetros da Figura 19, e a composição por cromossomo e por grupo (`composicao_r570_*.csv`) | `../pinturas/R570/` |
| `14_tabela07_catalogos.py` | Tabela 7: leituras, bases e *k-mers* de cada catálogo | `dados/sra_runinfo.tsv` e `dados/tabela_catalogos/` |
| `15_figura_cariotipo_r570_vencedora.py` | o cariótipo da R570 com a vencedora de cada janela, sem suavizar (`pintura --modo vencedora --so-of-sp`), no desenho da Figura 21, e a composição por cromossomo (`composicao_r570_vencedora.csv`) | `../pinturas/R570_vencedora/` (comprimento, centrômero e telômeros de `../pinturas/R570/`) |
| `comum.py`, `comum_figuras.py`, `pedigree_dados.py` | funções e dados usados pelos outros | – |

Opções:

- `python 02_figura02_pedigree.py --dot` regrava `dados/pedigree/pedigree.dot`. Depois de mudar um cruzamento em `pedigree_dados.py`, recalcule as posições com o Graphviz: `dot -Tsvg ../dados/pedigree/pedigree.dot -o ../dados/pedigree/layout.svg`.
- `python 11_figuras18_19.py Chr06_Hap1` desenha a Figura 18 de outro cromossomo.

### As figuras

| Figura | Arquivo em `analises/figuras/` | Origem |
|---|---|---|
| 1 | `figura01_producao.png` | `01_figura01_producao.R` |
| 2 | `figura02_pedigree_original.png` (a do TCC) e `..._cores_das_pinturas.png` | `02_figura02_pedigree.py` |
| 3 | `figura03_scopus.png` | dados do SCOPUS (2026); sem script |
| 4 | `figura04_kmers_sketches.png` | do autor; sem script |
| 5 | `figura05_espectro.jpg` | adaptada de Jenike et al. (2025) |
| 6 | `figura06_illumina.png` | feita com BioRender |
| 7 | `figura07_cromossomos_sp80.png` | Oliveira (2026) |
| 8 | `figura08_janela_deslizante.png` | feita com BioRender |
| 9 | `figura09_custo.png` | `03_figura09_custo.R` |
| 10 | `figura10_histogramas.png` | `04_figura10_histogramas.R` |
| 11 a 14 | `figura11_exclusivos.png` a `figura14_curvas_npx.png` | `06_figuras11_14_tabela08.R` |
| 15 a 17 | `figura15_contencao_grade.png` a `figura17_contencao_validacao.png` | `07_figuras15_17.py` |
| 18 | `figura18_pinturas_chr03_hap5.png` | `11_figuras18_19.py` |
| 19 | `figura19_cariotipo_w20_passo.png` (a do TCC) e `..._blocos.png` | `11_figuras18_19.py` |
| 20 | `figura20_sintenia_r570.png` e `.pdf` | GENESPACE; sem script |
| 21 | `figura_r570_cariotipo_w20_passo.png` | `13_figura_cariotipo_r570.py` |
| – | `figura_r570_cariotipo_vencedora.png` (R570 sem suavizar; fora do TCC) | `15_figura_cariotipo_r570_vencedora.py` |

### Como os números foram obtidos

- **Acerto por janela:** porcentagem de janelas em que a espécie esperada tem a maior contenção; a média é entre cromossomos.
- **Margem:** mediana, entre janelas, da contenção da espécie esperada menos a da melhor concorrente.
- **Acerto depois da moda:** fração do comprimento pintada com a espécie esperada, ponderada pelo comprimento, com as quatro espécies na pintura.
- **Composição da SP80-3280:** cada janela da moda vai para a maior proporção entre *S. officinarum* e *S. spontaneum*; proporções iguais ficam como empate. Com passo, cada ponto é dividido conforme as janelas da moda que o cobrem. Largura de 20%.

---

## 10. Pôster

```bash
pip install -r analises/scripts/poster/requirements_poster.txt
python analises/scripts/poster/executa_poster.py
```

| Script | Gera |
|---|---|
| `p01_figura_kmers.py` | figura conceitual de *k-mers* |
| `p02_workflow.py` | o fluxo dos métodos |
| `p03_resultados_fig1_curvas.py` | curvas de contenção no cromossomo 1 do Np-X |
| `p04_resultados_fig2_heatmap.py` | acerto por catálogo, *k* e *scaled* |
| `p05_resultados_fig3_margem_k.py` | margem de separação em função de *k* |
| `p06_resultados_tabela1.py` | tabela da validação |
| `p07_qrcode.py` | QR code do repositório; `python p07_qrcode.py [logo.png]` (precisa do OpenCV para conferir a leitura) |
| `comum_poster.py` | caminhos, fonte e cores usados por todos |

As saídas vão para `analises/figuras/poster/`, em PNG, SVG e PDF.

---

## 11. Pinturas cromossômicas prontas

| Pasta | Genoma | SVG | Regra |
|---|---|---|---|
| `pinturas/SP80-3280/` | SP80-3280, 105 cromossomos | 214 | duas espécies: *S. officinarum* × *S. spontaneum* |
| `pinturas/validacao/LA_Purple/` | LA Purple (*S. officinarum*) | 672 | quatro espécies |
| `pinturas/validacao/NpX/` | Np-X (*S. spontaneum*) | 288 | quatro espécies |
| `pinturas/validacao/AP85-441/` | AP85-441 (*S. spontaneum*) | 60 | quatro espécies |

Cada SVG traz as cinco larguras da moda (5%, 10%, 20%, 25% e 30%), lado a lado, e abre em qualquer navegador. O nome segue `<cromossomo>_k<k>_sc<scaled>_w<janela>_d<passo>_pintura_moda.svg` (com passo de uma janela) ou `..._sem_passo.svg` (em blocos). Todas usam os catálogos de repetitivos uniformizados. Na validação há *k* = 19, 31 e 50; *scaled* = 100 e 200 só aparecem em parte dos cromossomos (e na cópia 14 do cromossomo 1 da SP80-3280).

---

## 12. Problemas comuns

| Sintoma | Causa provável e solução |
|---|---|
| `qsub: command not found` | você não está no nó de login de um cluster SGE |
| `nao achei neste no um python3 que importe ...` | o Python do nó não tem os pacotes: rode `./kamces doctor` e, se preciso, `./kamces setup --venv-sourmash` |
| tarefa morre com `exit 137`, sem mensagem | faltou memória e o Linux matou o processo: aumente `MEM_FREE` ou reduza `MAX_JOBS` no `config.sh` |
| `ArrowMemoryError: malloc of size N failed` | o `H_VMEM` está pequeno demais; deixe-o vazio (`H_VMEM=""`) |
| o `sliding` não acha um catálogo | rode `./kamces refs` com o mesmo conjunto; os nomes precisam seguir `{espécie}[_tipo]_{k}_scaled{N}.sig` |
| o `catalogs-ms` falha ao baixar | confira `SRA_USER` e `SRA_PASSWORD`, exportados no mesmo terminal |
| pintura sem centrômero ou telômero | confira `CENTROMEROS` e `TELOMEROS` no `config.sh`; o log diz qual cromossomo ficou sem arquivo |
| `there is no package called 'chromDraw'` | instale o chromDraw no `R_ENV_DIR` (ver a [instalação](#2-instalação-no-cluster)) |
| saídas antigas não aparecem no `plots` ou no `refazer` | elas não têm a janela no nome: `./kamces renomear-janelas`, depois `--aplicar` |
| um job caiu no meio | rode o mesmo comando de novo ou `./kamces refazer`: as tarefas continuam de onde pararam |

Para qualquer erro, `./kamces monitorar` mostra cada mensagem uma vez, com as tarefas em que ela ocorreu.

---

