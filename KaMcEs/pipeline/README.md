# KaMcEs

**K**-**M**er **A**n**c**estry — pipeline de ancestralidade em cana-de-açúcar
por assinaturas de k-mers.

```
                 SRA (FASTQ pareados, 78 acessos)
                                │
              ┌─────────────────▼─────────────────┐
      ①       │  catalogs-ms  (manysketch)        │   1 tarefa por ACESSO
              │  baixa → esboça → apaga o FASTQ   │   → zip por (acesso, k)
              └─────────────────┬─────────────────┘
                                │  sig merge por espécie, + downsample
                                │  officinarum_31_scaled200.sig
                                ▼
   105 FASTA  ──────►┌──────────────────────────┐
   (Chr01_Hap1,      │  sliding.py              │   janela deslizante
    Chr01_Copy14,    │  4 métricas × 4 espécies │   → 1 linha por janela×espécie
    …)               └──────────┬───────────────┘
                                │  Chr_SP_indexes/Chr01_Hap1/Chr01_Hap1_k31_sc200_w10000_d100.parquet
                                ▼
                     ┌──────────────────────────┐
      ③             │  plots.R                 │   os 4 índices brutos;
                     │  pintura.R               │   pintura por janela
                     └──────────┬───────────────┘
                                │  zips de PNG por cromossomo
                                ▼
```

## Uso

```bash
vim config.sh                      # todos os caminhos, num arquivo só
export SRA_PASSWORD='...'          # nunca guarde no config.sh

./kamces setup                     # ⓪ instala pyarrow e sourmash
./kamces doctor                    # confere no nó de execução
./kamces cache --scaleds 500       # ⓪ catálogos em .npy (leia sobre memória)

./kamces status                    # o que já existe e o que falta
./kamces catalogs-ms               # ① catálogos por espécie
./kamces filtrar                   # ① completo e normalizado: corte = 30% do 1º máximo, e filtra
./kamces filter-TE                 # ① só os k-mers repetitivos (abundância > 100), uniformizados e normalizados
./kamces exclusivos                # ① o que só uma espécie tem, por tipo (depois do filtrar)
./kamces sliding                   # ② similaridades, um catálogo aberto por vez
./kamces inteiro                   # ② o cromossomo inteiro, sem janela: a contenção em cada catálogo
./kamces plots                     # ③ gráficos por cromossomo
./kamces pre-rolling-mode          # ③ uma janela por linha, com a espécie vencedora (CSV)
./kamces rolling-mode --w "1 5 11" # ③ a moda móvel das vencedoras (--porcentagem: w em %; --sem-passo: blocos)
./kamces pintura --modo moda       # ③ a pintura da moda no chromDraw: até 5 larguras por figura (SVG)
./kamces signal                    # ③ o sinal diff = contenção(sp) − contenção(of), sem sobreposição
./kamces rupture --pen "1 2 5"     # ③ os pontos de troca do sinal (ruptures, custo L2), um conjunto por beta
./kamces pintura --modo moda --centromeros genoma.fa_centromere_range.txt
                                   # ③ a mesma, com o centrômero do CentIER (colchete ao lado da barra)
./kamces pintura --modo moda --telomeros tidk_telomeric_repeat_windows.tsv
                                   # ③ a mesma, com o telômero do tidk (triângulo do outro lado)

./kamces all                       # ①→③ encadeados com -hold_jid
./kamces refazer                   # re-submete SÓ o que não deu certo
./kamces refs                      # o sliding acha as assinaturas de referência?
./kamces renomear-janelas          # põe a janela (_w{w}_d{d}) no nome das saídas antigas
./kamces padronizar-nomes          # um job: os nomes antigos de cromossomo no padrão (prévia; depois --aplicar)
./kamces limpar                    # apaga CSV perdido, só se o .parquet existir
./kamces clean-parts               # descarta partes de jobs interrompidos
```

Nenhum caminho é digitado nos scripts: o `config.sh` é carregado por todos os
estágios antes dos próprios padrões.

## Estrutura

```
KaMcEs/
├── kamces              driver: monta manifestos e submete os arrays
├── config.sh           ÚNICO arquivo que você edita
├── lib/
│   ├── common.sh       carrega config, módulos e ambiente Python, nessa ordem
│   ├── corrente.sh     a corrente de qsub do "um catálogo por vez" (sliding e refazer)
│   ├── parquetio.py    escrita Parquet incremental com retomada por partes
│   └── tabio.py        leitura/escrita CSV-ou-Parquet pela extensão
├── stages/
│   ├── catalogs_ms.job         ① esboço, uma tarefa por acesso
│   ├── catalogs_ms_merge.job   ① merge --all / --uniformizado (niveis) + downsample
│   ├── catalogs.py             lista de acessos por espécie (biblioteca)
│   ├── sliding.py  + .job      ② janela deslizante
│   ├── plano_catalogo.py       ② as passadas de um catálogo (o padrão do sliding)
│   ├── renomear_janelas.py     ② põe o _w{w}_d{d} no nome das saídas antigas
│   ├── inteiro.py  + .job      ② o cromossomo inteiro, sem janela (o esboço do sliding.py)
│   ├── inteiro_tabela.py + .job  ② a tabela do inteiro (segura no array)
│   ├── plots.R     + .job      ③ gráficos (mediana móvel + banda p25–p75)
│   ├── pintura.R   + .job      ③ cada janela com a cor da espécie de maior índice
│   ├── pintura_faixas.R        ③ a pintura anterior, por faixa (--modo faixa)
│   ├── pre_rolling_mode.py + .job  ③ uma janela por linha, com a espécie vencedora (CSV)
│   ├── rolling_mode.py + .job  ③ a moda móvel das vencedoras (CSV por largura)
│   ├── sinal.py + signal.job   ③ o sinal diff de cada janela (TSV)
│   ├── ruptura.py + rupture.job  ③ os segmentos do sinal, um bloco por beta (TSV)
│   ├── pintura_chromdraw.py    ③ a pintura da moda (--modo moda): monta a entrada do chromDraw e acaba o SVG
│   ├── chromdraw.R             ③ chama o pacote chromDraw (Bioconductor) para cada figura
│   ├── filtrar.job / filtrar_sig.py   filtro de abundancia (sig filter, em fluxo)
│   ├── filter_te.job           os k-mers repetitivos (o mesmo filtro, abundancia > FILTRO_TE)
│   ├── filtro_ck.py            o corte do filtrar: 30% do 1º máximo do espectro; grava o FILTRO_CK
│   ├── exclusivos.py + .job    catálogos exclusivos por tipo (sig subtract, em fluxo)
│   ├── exclusivos_tabela.job   a tabela dos exclusivos por espécie e tipo (segura no array)
│   ├── normalizados.py         liga os normalizados (CATALOGS_NORM_DIR) com o nome canônico
│   ├── sigfluxo.py             le e filtra .sig em fluxo (hist, filtrar, exclusivos)
│   ├── hist_kmers.py           ③ espectro: le os .sig em fluxo -> tabela
│   ├── hist_tabelas.py         ③ espectro: as tabelas por .sig (--tabela): lista, confere, junta
│   ├── hist_tabela.job         ③ espectro: uma tabela por tarefa (o array do --tabela)
│   ├── hist_plano.py           ③ espectro: o que vai em cada figura (curvas, cores, eixos)
│   └── hist_kmers.R            ③ espectro: desenha o plano
└── legacy/             o que o pipeline substituiu (não usar)
```

## Saídas

| estágio | onde | formato |
|---|---|---|
| ① catálogos | `catalogs/officinarum_31_scaled200.sig` | sourmash |
| ① filtrados | `catalogs/officinarum_normalizado_filtrado_31_scaled200.sig` (o corte em `catalogs/filtrados_cortes/` e no `FILTRO_CK` do config) | sourmash |
| ① repetitivos | `catalogs/officinarum_uniformizado_filtrado_repetitivo_31_scaled200.sig` (abundância > 100) | sourmash |
| ① exclusivos | `catalogs/officinarum_normalizado_filtrado_exclusivos_31_scaled200.sig` | sourmash |
| ① tabela dos exclusivos | `catalogs/exclusivos_por_tipo.tsv` | espécie, tipo, k, scaled, k-mers |
| ① normalizados | `catalogs/officinarum_normalizado_31_scaled200.sig` (ligação para `CATALOGS_NORM_DIR`) | sourmash |
| ② similaridades | `Chr_SP_indexes/Chr01_Hap1/Chr01_Hap1_k31_sc200_w10000_d100.parquet` | índices e distâncias |
| ② cromossomo inteiro | `inteiro/valid_exclusivos_normalizado/of_Chr01/of_Chr01_k31_sc500.tsv` e a tabela `inteiro/inteiro.tsv` | contenção por catálogo |
| ③ gráficos | `Chr_SP_graficos/Chr01_Hap1_w10000_d100.zip` | um PNG por índice: os 4 brutos (distância e log2 a pedido) |
| ③ pintura | `pintura/uniformizado/Chr01_Hap1_w10000_d100_pintura_contencao.png` | um PNG por índice |
| ③ vencedoras | `pre_rolling_mode/uniformizado/Chr01_Hap1/Chr01_Hap1_k31_sc200_w10000_d100.csv` | uma linha por janela, com a espécie de maior contenção |
| ③ moda móvel | `rolling_mode/uniformizado/Chr01_Hap1/w10000_d100/Chr01_Hap1_k31_sc200_rolling_mode_w5_d1.csv` (sem passo: `…_w5_d5.csv`) | uma linha por janela maior (ou bloco), com a espécie mais votada |
| ③ pintura da moda | `pintura/uniformizado/Chr01_Hap1_k31_sc200_w10000_d100_pintura_moda.svg` (sem passo: `…_pintura_moda_sem_passo.svg`) | chromDraw: uma barra por largura da moda, até 5 por figura |
| ③ sinal | `rupturas/sinal/repetitivo/Chr01_Hap1/Chr01_Hap1_k50_sc500_w1000000_d1000_p1000000_sinal.tsv` | uma linha por janela do sinal: as duas contenções e o `diff` |
| ③ segmentos | `rupturas/pontos/repetitivo/Chr01_Hap1/Chr01_Hap1_k50_sc500_w1000000_d1000_p1000000_rupturas.tsv` | os segmentos de cada beta, com o rótulo |

A nomenclatura é `<cromossomo>_k<k>_sc<scaled>_w<w>_d<d>.parquet`, dentro de
uma pasta por cromossomo/haplótipo: a dos seus CSVs mais a **janela** (tamanho
`w` e passo `d`, em pb). Ver [A janela no nome](#a-janela-no-nome---w---d).

## Os dois eixos

Duas escolhas independentes, e cada combinação tem pasta separada: são
experimentos diferentes e os números não se comparam entre si.

**1. Quais catálogos são a referência** — `sliding`, `inteiro`, `plots`,
`pintura`, `refs`, `cache`, `refazer` (no `hist`, de quais catálogos sai o
espectro):

| flag | referências | pastas (config.sh) |
|---|---|---|
| `--uniform` | `{espécie}_uniformizado` (**padrão**) | `INDEXES_UNIF_DIR`, `PLOTS_UNIF_DIR` |
| `--normal` | `{espécie}` | `INDEXES_DIR`, `PLOTS_SIM_DIR` |
| `--exclusivos` | `{espécie}_uniformizado_filtrado_exclusivos` | `INDEXES_EXCL_DIR`, `PLOTS_EXCL_DIR` |
| `--normalizados` | `{espécie}_normalizado` (normalização digital, de `CATALOGS_NORM_DIR`) | `INDEXES_NORM_DIR`, `PLOTS_NORM_DIR` |
| `--exclusivos-normalizados` | `{espécie}_normalizado_filtrado_exclusivos` (o `./kamces exclusivos` do normalizado) | `INDEXES_EXCL_NORM_DIR`, `PLOTS_EXCL_NORM_DIR` |
| `--repetitivos` | `{espécie}_uniformizado_filtrado_repetitivo` (o `./kamces filter-TE`, abundância > 100) | `INDEXES_REP_DIR`, `PLOTS_REP_DIR` |
| `--repetitivos-normalizados` | `{espécie}_normalizado_filtrado_repetitivo` (o `./kamces filter-TE` do normalizado) | `INDEXES_REP_NORM_DIR`, `PLOTS_REP_NORM_DIR` |
| `--all` | normal e uniform | |

As flags se somam: `--uniform --exclusivos` roda os dois conjuntos, cada um na
sua pasta. O `--all` continua sendo os dois de antes — exclusivos e
normalizados só entram quando pedidos. Na validação, as pastas têm `_VALID_`
(`INDEXES_VALID_EXCL_DIR`, `INDEXES_VALID_NORM_DIR`,
`INDEXES_VALID_EXCL_NORM_DIR`, `INDEXES_VALID_REP_DIR`...). Os normalizados têm
seção própria: [Catálogos normalizados](#catálogos-normalizados---normalizados).
No `hist`, o `--exclusivos` é o do uniformizado e o `--exclusivos-normalizados`,
o do normalizado (desde 04/11/2026); os repetitivos ele desenha em figura
própria, com o x em log (ver [Os repetitivos no hist](#os-repetitivos---repetitivos)).

**Desde out/2026 o padrão é só o uniformizado** (antes era `--all`). Os
catálogos completos continuam a um `--normal` ou `--all` de distância; o
`catalogs-ms` não mudou e segue gerando os dois. No `hist`, o padrão virou os
três níveis uniformizados (`uniformizado`, `metade`, `quarto`); o completo
volta com `--niveis completo,...` ou `--normal`/`--all`.

**2. Quais cromossomos são a consulta** — `sliding`, `inteiro`, `plots`,
`pintura`:

| flag | cromossomos |
|---|---|
| `--genomas principal` | os híbridos do `GENOME_DIR` (**padrão**) |
| `--genomas validacao` | os de *officinarum* e *spontaneum*, de identidade conhecida |
| `--genomas valid_AP85` | os da validação **e mais** os do AP85-441, outra referência de *spontaneum*, de teste |
| `--genomas ambos` | principal e validação |

```bash
./kamces sliding                                  # híbridos, uniformizados
./kamces sliding --all                            # híbridos, as duas referências
./kamces sliding --genomas validacao              # a conferência do método
./kamces sliding --genomas validacao --sample 2   # 1 de officinarum e 1 de spontaneum
./kamces sliding --genomas valid_AP85 --sample 3  # e mais o 1º do AP85-441
./kamces plots   --genomas valid_AP85 --sample 3  # os mesmos três
./kamces sliding --exclusivos                     # contra os catálogos exclusivos
./kamces sliding --normalizados                   # contra os da normalização digital
./kamces sliding --exclusivos-normalizados --genomas validacao --sample 2   # os exclusivos do normalizado
./kamces sliding --repetitivos --repetitivos-normalizados          # contra os k-mers repetitivos
./kamces plots --genomas validacao --normal
./kamces plots --genomas validacao --sample 2 --catalogos exclusivos completos normalizados
./kamces plots --genomas validacao --sample 2 --catalogos exclusivos-normalizados
./kamces plots --genomas validacao --sample 2 --catalogos repetitivos repetitivos-normalizados
```

No `plots`, os conjuntos também vão numa lista, `--catalogos` (por espaço ou
vírgula): `exclusivos`, `completos`, `normalizados`, `uniformizados`,
`exclusivos-normalizados`, `repetitivos`, `repetitivos-normalizados` — o mesmo
que as flags. Cada conjunto sai na pasta dele (`PLOTS_VALID_DIR`,
`PLOTS_VALID_EXCL_DIR`, `PLOTS_VALID_NORM_DIR`, `PLOTS_VALID_REP_DIR`...).
Opção que o `plots` ou a `pintura` não conhecem é erro: antes ela seguia para o
`qsub`, e o comando rodava com o padrão (o uniformizado) sem avisar.

**O `--exclusivos-normalizados` precisa dos exclusivos do normalizado de todas
as espécies em todo `k` × `scaled` do config** (como os outros conjuntos):
`./kamces filtrar` e depois `./kamces exclusivos --catalogos normalizado`. Se
só alguns existem, restrinja: `KS=31 SCALEDS=200 ./kamces sliding
--exclusivos-normalizados ...`; o `./kamces refs --exclusivos-normalizados`
diz o que falta.

**O `--sample N` vai em rodízio entre os rótulos da validação.** Antes, "os 2
primeiros" em ordem alfabética eram `of_Chr01` e `of_Chr02` — dois de
*officinarum* e nenhum de *spontaneum*. Agora saem `of_Chr01` e `sp_Chr01`; com
3, `of_Chr01`, `sp_Chr01` e `of_Chr02`. Vale no `sliding`, no `refazer`, no
`plots` e na `pintura`; os híbridos do principal não têm rótulo e seguem na
ordem de sempre.

**O AP85-441 (`--genomas valid_AP85`).** Os cromossomos
`$DATA/samples/chr_valid/AP85-441_Chr*A.fasta` entram junto com os da
validação, com o rótulo `AP85` no nome (`AP85_AP85-441_Chr1A`), e saem nas
mesmas pastas da validação (`INDEXES_VALID_*`, `PLOTS_VALID_*`). O rodízio é
`of`, `sp`, `AP85`: com `--sample 3` saem `of_Chr01_of`, `sp_Chr01_npXsp` e o
1º do AP85; com 2, só os dois primeiros, como na validação. O `--genomas
validacao` continua só *officinarum* e *spontaneum*: no `plots` e na `pintura`
as pastas `AP85_*` ficam de fora (o log diz quantas). A pasta e o padrão mudam
no config (`GENOME_AP85_DIR`, `GENOME_AP85_PADRAO`); sem eles, valem esses.
Pedir `valid_AP85` sem nenhum FASTA do AP85 é erro.

**O `.part` saiu do nome (03/11).** Os FASTA do AP85 eram
`AP85-441.part_Chr1A.fasta` e agora são `AP85-441_Chr1A.fasta`: o nome na
saída passa de `AP85_AP85-441.part_Chr1A` para `AP85_AP85-441_Chr1A`. As
saídas que já existem continuam com o nome antigo — o `sliding` e o `refazer`
do `valid_AP85` as dão por **ausentes** e recalculam tudo do AP85, e a pintura
não acha o FASTA delas (fica sem centrômero e telômero, com aviso). Para pôr
as antigas no padrão sem recalcular: `./kamces padronizar-nomes` (a prévia) e
depois `--aplicar` — ver [Nomes antigos de
cromossomo](#nomes-antigos-de-cromossomo-kamces-padronizar-nomes). Decida
antes de soltar o `sliding`.

### Por que a validação é um conjunto de cromossomos, e não um catálogo

A pergunta que ela responde é: *se eu deslizar a janela por um cromossomo de
identidade conhecida, o método pinta a espécie certa?* Isso exige cromossomos
cuja resposta já se sabe — não um catálogo a mais. Os caminhos ficam em
`GENOME_VALID_DIRS`, como pares `rótulo:caminho`:

```bash
GENOME_VALID_DIRS="of:/.../parentais/of sp:/.../parentais/sp/NpX"
```

O rótulo vira **prefixo** do nome na saída (`of_Chr01`, `sp_Chr01`). Não é
enfeite: os dois conjuntos têm `Chr01..Chr10` com o mesmo nome, e sem o
prefixo uma tarefa sobrescreveria a outra em silêncio.

**Quais arquivos de cada pasta.** `GENOME_PADRAO` e `GENOME_VALID_PADRAO` são
listas de globs separadas por espaço. Isto não é detalhe: a pasta do
*spontaneum* tem, além dos 10 cromossomos em `.fa`, um `.fasta` do `Chr01` e
dois arquivos de outra nomenclatura (`Cr01AD-sp.fa`, `Cr01-10A-sp.fasta`). Sem
filtro entram os quatro — e o `Chr01` aparece duas vezes, `.fa` e `.fasta`, o
que faria duas tarefas escreverem o mesmo Parquet.

```bash
GENOME_VALID_PADRAO="Chr*.fa"     # exatamente os Chr01-10 em .fa
```

**Todos numa pasta só: `rótulo:caminho:padrão` (desde 03/11).** Os cromossomos
de validação foram para `$DATA/samples/chr_valid` — *officinarum*
(`Chr*_of.fa`), *spontaneum* Np-X (`Chr*_npXsp.fa`) e AP85-441
(`AP85-441_Chr*A.fasta`) na mesma pasta. Com um padrão para a pasta toda, os
dois rótulos pegariam os arquivos um do outro (`of_Chr01_npXsp`). Por isso o par
aceita um terceiro campo, o padrão **daquele rótulo** (vírgula entre vários),
que vale no lugar do `GENOME_VALID_PADRAO`:

```bash
GENOME_VALID_DIRS="of:$DATA/samples/chr_valid:Chr*_of.fa sp:$DATA/samples/chr_valid:Chr*_npXsp.fa"
GENOME_AP85_DIR="$DATA/samples/chr_valid"
GENOME_AP85_PADRAO="AP85-441_Chr*A.fasta"
```

Os nomes na saída do *officinarum* e do *spontaneum* não mudam
(`of_Chr01_of`, `sp_Chr01_npXsp`): as saídas que já existem continuam valendo,
se os FASTA são os mesmos. O par sem o terceiro campo (`rótulo:caminho`)
continua funcionando como antes.

O log conta por rótulo, então a conferência é imediata:

```
   validacao: 20 FASTA (of=10 sp=10)     # com o filtro
   validacao: 23 FASTA (of=10 sp=13)     # sem ele
```

### O que o resolvedor decide por você

No `--uniform`, *spontaneum* entra na sua única versão — ele **é** a referência
de profundidade e não tem `_uniformizado`. Os rótulos são resolvidos contra o
disco **na submissão** e vão na 5ª coluna do manifesto, congelados no
instantâneo; o log mostra o que foi escolhido (aqui, com `--all`):

```
KaMcEs 02 sliding: referencias {normal uniform}  genomas {validacao}
   validacao x normal  -> referencias: officinarum robustum spontaneum barberi
   validacao x normal  -> saida: .../Chr_SP_indexes_parquet_valid
   validacao x uniform -> referencias: officinarum_uniformizado ... spontaneum
   validacao x uniform -> saida: .../Chr_SP_indexes_parquet_valid_uniformizado
```

**A cor de cada espécie é a mesma nas quatro combinações.** Ela sai da raiz do
nome, e não da posição do nível.

## A janela no nome (`--w`, `--d`)

O tamanho da janela e o passo vão no **nome** de cada saída do sliding:

```
Chr01_Hap1_k31_sc200_w10000_d100.parquet      w = 10 kb, d = 100 pb
```

O padrão é o `WINDOW_SIZE` e o `STEP` do `config.sh`; `--w` e `--d` (em pb;
aceitam `10kb`, `1mb`) testam outra janela sem editar nada. Duas janelas nunca
escrevem no mesmo arquivo — antes, uma janela nova caía em cima da antiga e a
retomada morria com `window_size=...`.

```bash
./kamces sliding --w 20000 --d 200 --sample 2   # testar outra janela
./kamces plots   --w 20000 --d 200 --sample 2   # os gráficos dela
./kamces pintura --w 20000 --d 200 --sample 2
./kamces refazer --w 20000 --d 200              # o que falta dela
```

- **A janela vai na linha do manifesto** (colunas 6 e 7), e não no ambiente: é
  ela que a tarefa usa, que o refazer confere e que o instantâneo congela.
- **`plots` e `pintura` leem só a janela pedida** (padrão: a do config) e põem a
  janela no nome do zip e de cada PNG (`Chr01_Hap1_w10000_d100.zip`). Duas
  janelas na mesma grade dariam painéis de resoluções diferentes, com a mesma
  cara.
- **O `refazer` conta "rodou" por janela.** Uma árvore só entra se tiver ao
  menos uma saída (ou `.parts`) da janela pedida — uma janela de teste com
  `--sample 2` não vira 1260 pendências da janela padrão, nem o contrário. Os
  números esperados de janelas (o `--exato` e o "melhor irmão") também são por
  janela.
- O `all` repassa `--w`/`--d` ao sliding e ao plots.

### As saídas de antes: `./kamces renomear-janelas`

As saídas antigas não têm a janela no nome, e o plots, a pintura e o refazer
não as enxergam (o refazer avisa quantas há). O `renomear-janelas` lê o `w` e o
`d` **gravados dentro de cada arquivo** — as colunas `window_size` e `step`,
pelas estatísticas do rodapé — e renomeia. Nada é recalculado, e o nome sai do
que o arquivo diz, não do `config.sh`.

```bash
./kamces renomear-janelas            # só mostra o plano
./kamces renomear-janelas --aplicar  # renomeia
```

Varre todas as árvores de índices (as seis pastas `INDEXES_*`). As pastas
`.parts` vão junto, pelo `w` e `d` das partes. Fica de fora, com aviso: arquivo
com `w` ou `d` **misturado** dentro dele (o refazer o chama de `PARAMETRO`),
ilegível, vazio, `.parts` que discorda do final ao lado, e nome novo já
ocupado. Com jobs do sliding na fila, o `--aplicar` recusa (eles terminariam
gravando no nome antigo); `--forcar` passa por cima. Roda aqui mesmo, com o
`pyarrow` do pipeline (no nó de login sem ele: `qlogin`).

Os zips e PNGs antigos não são renomeados: são saída, e o próximo `plots` os
refaz com o nome novo.

### Nomes antigos de cromossomo: `./kamces padronizar-nomes`

O nome de um cromossomo nas saídas é o que o FASTA dá (`rótulo_` + o nome do
arquivo sem a extensão). Quando o FASTA muda de nome, as saídas antigas param de
casar: em 03/11 o AP85 perdeu o `.part` (`AP85-441.part_Chr1A.fasta` →
`AP85-441_Chr1A.fasta`), e tudo o que já existia como `AP85_AP85-441.part_Chr1A`
passou a contar como ausente para o `sliding` e o `refazer`. O
`padronizar-nomes` põe essas saídas no padrão sem recalcular nada:

```bash
./kamces padronizar-nomes            # um job que só mostra o plano (nada muda)
./kamces padronizar-nomes --aplicar  # um job que renomeia, e registra cada passo
```

- **Varre todas as pastas de saída**: as árvores do sliding e dos gráficos de
  todos os conjuntos (principal e validação, `INDEXES_*` e `PLOTS_*`), e as do
  `inteiro`, do `pre-rolling-mode`, do `rolling-mode` e das pinturas — em
  qualquer profundidade. Renomeia toda pasta e todo arquivo cujo nome começa com
  o nome antigo (`AP85_AP85-441.part_Chr1A`, `…_k19_sc500_w1000000_d1000.parquet`,
  as pastas `.parts`, os zips do `plots`, as pinturas), de baixo para cima.
- **Só renomeia para um nome que um FASTA do config dá.** O padrão sai dos
  FASTA atuais (`GENOME_DIR`, `GENOME_VALID_DIRS`, `GENOME_AP85_DIR`); o único
  desvio conhecido é o `.part`. Um nome com `.part` que não vira nenhum nome do
  padrão (um cromossomo sem FASTA no config) fica como está, com aviso.
- **Conteúdo**: na `INTEIRO_DIR`, a coluna `cromossomo` dos TSV (os de cada
  tarefa e o `inteiro.tsv`) passa ao nome novo; a coluna `fasta` continua com o
  caminho do arquivo que foi usado de fato. As figuras só mudam de **nome**: o
  título desenhado nos PNG e SVG e os nomes dentro dos zips do `plots` ficam
  como estão. Os `.parquet` e os CSV não guardam esse nome.
- **Colisão: o cromossomo fica inteiro como está.** Se o nome novo já existe em
  qualquer pasta (um AP85 que já rodou sem o `.part`, uma pintura nova), nada
  daquele cromossomo é renomeado, em pasta nenhuma, e o relatório diz onde o
  nome novo já aparece. Tire (ou apague) o que sobra e rode de novo.
- **Prévia primeiro.** Sem `--aplicar`, o job só escreve o plano no log e em
  `LOGS/padronizar_nomes/plano_<job>.tsv`. Com `--aplicar`, ele refaz o plano
  (o disco pode ter mudado), corrige os TSV do inteiro, renomeia de baixo para
  cima conferindo antes de cada `mv` que o destino não existe, grava cada passo
  em `registro_<job>.tsv` na hora (é o caminho de volta, se precisar) e, no fim,
  varre de novo para conferir que não sobrou nome antigo. Rodar de novo é
  seguro: o que já está no padrão não é tocado.
- **Com jobs do KaMcEs na fila, o `--aplicar` recusa** (eles poderiam gravar no
  nome antigo depois da troca); `--forcar` passa por cima.
- Ficam de fora os logs, os manifestos e os instantâneos (são o histórico) e os
  nomes que começam com ponto (temporários).

## O cromossomo inteiro, sem janela (`./kamces inteiro`)

O sliding pergunta quanto de cada **janela** está em cada catálogo. O `inteiro`
faz a mesma pergunta para o **cromossomo todo**: um esboço só e, para cada
catálogo,

```
contenção = |cromossomo ∩ catálogo| / |cromossomo|      (hashes distintos)
```

— a mesma conta do `window_containment_in_reference`, com o cromossomo no lugar
da janela. Sem janela não há pintura: sai um número por cromossomo × catálogo.

```bash
SCALEDS=500 ./kamces inteiro --genomas valid_AP85 --sample 3 \
    --exclusivos-normalizados --repetitivos       # o 1º de cada genoma (of, sp, AP85)
SCALEDS=500 ./kamces inteiro --genomas valid_AP85 --exclusivos-normalizados   # todos
./kamces inteiro --tabela                         # só refaz a tabela (não submete)
./kamces inteiro ... --local                      # aqui, sem fila (numa sessão qlogin)
```

**O mesmo esboço do sliding.** O `inteiro.py` importa as funções do
`sliding.py` em vez de copiá-las: o FASTA lido em blocos, registro a registro
(nenhum k-mer atravessa dois registros); o `seq_to_hashes` do sourmash, com o
k-mer que tem N descartado; a semente dos catálogos e o corte do `scaled`; os
catálogos da cache `.npy` quando ela está cheia para o `k` × `scaled` (senão do
`.sig`, e a cache é gravada para as próximas tarefas); a contenção do
`compute_metrics`. Uma janela do tamanho do cromossomo, no sliding, dá o mesmo
número — conferido num teste, contra a conta feita na mão e contra o sliding
com uma janela só.

**Os mesmos eixos.** Conjuntos, `--genomas`, `--sample` (em rodízio) e os `k` ×
`scaled` do config — como no sliding, `SCALEDS=500` restringe. O manifesto é o
do sliding, no modo inteiro. Uma tarefa por cromossomo × `k` × `scaled` ×
conjunto: o `--sample 3` acima, com 3 `k`, um `scaled` e dois conjuntos, são 18
tarefas. Não há `--w`/`--d` nem `--metricas`: só a contenção.

**As saídas** ficam fora das árvores do sliding, em `INTEIRO_DIR` (padrão
`$DATA/inteiro`) — um `.tsv` no meio dos `.parquet` faria o `limpar` e o `plots`
reclamarem dele:

```
inteiro/
├── valid_exclusivos_normalizado/          o sufixo das pastas de índices
│   ├── of_Chr01/of_Chr01_k31_sc500.tsv    uma tarefa: uma linha por catálogo
│   └── ...
├── valid_repetitivo/...
└── inteiro.tsv                            a tabela: todas as tarefas até aqui
```

Quando o array termina, um job (`-hold_jid`) junta tudo em `inteiro.tsv`,
ordenada por conjunto, genoma, cromossomo, `k`, `scaled` e espécie, e lista as
saídas **desta** submissão que faltaram — a tarefa que morreu aparece ali, e
não como umas linhas a menos. No log sai o resumo legível (aqui, de um teste com
dados sintéticos):

```
INFO [resumo] exclusivos_normalizado | of_Chr01 (of)
INFO [resumo]      k  scaled  officinarum     robustum   spontaneum      barberi  maior
INFO [resumo]     21      50      0.76570      0.14855      0.23430      0.00000  officinarum
```

| coluna da tabela | o que é |
|---|---|
| `genoma`, `cromossomo`, `conjunto` | `of`, `sp`, `AP85` (`principal` nos híbridos); `of_Chr01`; `exclusivos_normalizado` |
| `k`, `scaled` | |
| `especie`, `catalogo` | a raiz do nome e o catálogo (`officinarum_normalizado_filtrado_exclusivos`) |
| `contencao` | `hashes_em_comum / hashes_cromossomo` |
| `hashes_em_comum`, `hashes_cromossomo`, `hashes_catalogo` | \|C ∩ R\|, \|C\| e \|R\| |
| `registros`, `comprimento_pb`, `kmers_validos` | do FASTA; `kmers_validos` são os k-mers sem N, antes do corte do `scaled` |
| `fasta`, `arquivo_catalogo` | de onde veio cada lado |

A contenção do cromossomo inteiro tem o mesmo viés da janela (ver [O índice cru
favorece o catálogo mais
completo](#o-índice-cru-favorece-o-catálogo-mais-completo)): compare as espécies
dentro de um conjunto, e não números de conjuntos diferentes. O `manysearch` do
branchwater faria a mesma conta a partir de um esboço do cromossomo; fica como
conferência cruzada, não implementada.

## Memória: por que o sliding derrubava os nós

Este é o número que explica tudo. Carregar os quatro catálogos pela API do
sourmash custa, **medido de ponta a ponta**, 64 bytes por hash de pico:

| scaled | hashes (4 catálogos) | hoje | sem as listas | cache (mmap) |
|---|---|---|---|---|
| 500 | 119.822.721 | 7,1 GB | 5,5 GB | 1,3 GB* |
| 200 | 299.556.804 | 17,9 GB | 13,7 GB | 3,3 GB* |
| 100 | 599.113.608 | 35,7 GB | 27,3 GB | 6,7 GB* |
| 50 | 1.198.227.216 | **71,4 GB** | 54,7 GB | **13,4 GB*** |

\* privados por tarefa: **~0**. Os GB dessa coluna são páginas
**compartilhadas por nó** — uma vez, não por tarefa.

O log do cluster dizia 68,8 bytes/hash; a conta fecha. Com `-tc 12` em
`scaled=50`, o pedido somava 850 GB num nó de 500 GB.

E o pico **não é dos arrays** — esses custam 12 a 16 bytes por hash. É do
`dict` que o sourmash entrega em `.hashes`, mais as cópias que se faziam dele.

### As duas cópias que saíram

```python
pares = list(raw_hashes.items())        # uma tupla por hash, 56 bytes cada
chaves = list(raw_hashes)               # um ponteiro por hash
```

Ambas existiam só para dar um `count=` ao `np.fromiter`, e `len()` já dava
isso. Agora o `fromiter` lê o `dict` direto, em duas passadas — a ordem de
iteração de um `dict` é estável desde o Python 3.7 e ninguém escreve nele no
meio. **Medido: 64 → 49 bytes por hash de pico**, ou 71 → 55 GB em
`scaled=50`.

### A cache `.npy` com mmap

Ajuda, mas não resolve: 55 GB por tarefa continua sendo demais. O que resolve é
não pagar a carga mais de uma vez.

Cada `(rótulo, k, scaled)` é convertido **uma vez** em dois `.npy` ordenados
mais um `.json`. Daí em diante a tarefa abre com `np.load(mmap_mode="r")`:

- **não existe `dict`**: o pico de carga desaparece;
- **não existe cópia**: os arrays ficam no *page cache* do sistema, e todas as
  tarefas do mesmo nó enxergam as **mesmas páginas físicas**. Dez tarefas com o
  mesmo catálogo custam um catálogo;
- as somas (`total_weight`, `squared_weight_sum`) vão no `.json`, então a
  tarefa nem lê os dados para começar — lê só as páginas dos hashes que procura.

Medido: abrir os quatro catálogos por mmap custou **+0,1 MB** privados, contra
305 MB de um `np.load` normal de um único catálogo de 20 milhões de hashes.

```
INFO [cache] 4 catalogo(s) lidos da cache .npy com mmap: nenhum .sig aberto,
             nenhuma copia na memoria
```

### O que a cache NÃO substitui

O sourmash continua sendo necessário, e vale ser exato sobre isso: a cache é
dos **catálogos de referência**, que são fixos e iguais para todas as janelas.
As **janelas** mudam a cada passo de 100 pb e continuam sendo esboçadas pelo
sourmash, hash a hash — é o `hasher.seq_to_hashes()` de sempre, e não há cache
possível para isso.

A mensagem do log diz "nenhum `.sig` aberto", e é literal: nenhum arquivo de
assinatura é lido. Não significa que o sourmash saiu do caminho.

Isto não é uma nota de rodapé: quando a cache foi escrita, o
`sourmash = import_sourmash()` acabou **dentro** do ramo que lê os `.sig`. Pela
via da cache o nome nunca era atribuído, e ele é usado no laço das janelas — a
tarefa morreria de `UnboundLocalError` na primeira janela, depois de mapear o
catálogo e conferir a retomada. O `py_compile` passa: não é erro de sintaxe. O
import agora vem antes de tudo, o que também faz a falta do sourmash aparecer
**cedo**, e não depois de minutos de carga.

Dessa lição saiu o `stages/checkvars.py`, que roda no pré-voo de toda submissão
e recusa um `.py` com nome atribuído em só um ramo de um `if` e usado depois:

```
ERROR [checkvars] sliding.py:2008 em run_pipeline(): 'sourmash' e atribuido so
  no ramo 'else' e usado na linha 2147. Pelo outro ramo ele chega sem valor
  (UnboundLocalError em execucao).
```

**E os números saem idênticos.** 7.500 valores comparados (500 janelas × 14
métricas) entre a via da cache e a via atual, sem uma diferença. Os pesos vão
em `float32`, exato para abundância até 2²⁴; acima disso a cache grava
`float64` sozinha e registra isso no `.json`.

### Encher a cache antes, não durante

```bash
./kamces cache --scaleds 500                  # os leves primeiro
./kamces cache --ks 19 --scaleds 50           # os pesados, um de cada vez
```

A cache também se enche sozinha — a primeira tarefa do sliding que não a
encontra carrega do `.sig` e grava. O problema é *quando*: doze tarefas
começando juntas descobrem a falta ao mesmo tempo e as doze pagam o pico. Por
isso o `./kamces cache` existe e usa **`-tc 2` por padrão**: é a tarefa que
consome memória, e a ideia é não ter várias ao mesmo tempo.

Custo em disco: **12 bytes por hash**. Só o `scaled` 500 nos 3 k são 4 GB; os
quatro `scaled` nos 3 k, 74 GB por conjunto de referências. Encha por demanda.

### Duas garantias

A cache é **tudo ou nada**: meia cache daria o pico do sourmash de qualquer
jeito e misturaria dois caminhos de código onde o número tem de ser igual. E a
validade vem do tamanho e do `mtime` do `.sig` mais a versão do formato — se o
`.sig` mudar, aquela entrada é ignorada e refeita. A cache não pode ser o
motivo de um número errado.

A escrita é atômica (temporário com o pid, depois `os.replace`) e o `.json`
entra **por último**: enquanto ele não está lá, a cache não existe. Duas
tarefas gravando a mesma entrada perdem trabalho, nunca corrompem.

### O log mudou de significado

A linha de memória imprimia `ru_maxrss` chamando de "RSS do processo" — ou
seja, o **pico**, não o valor atual. Isso fazia a varredura parecer dez vezes
mais pesada do que é. Agora diz os dois:

```
INFO [memoria] 4 referencia(s), 299,556,804 hashes no total;
               RSS agora: 4812 MB (pico da carga: 19704 MB)
```

E depois da carga o sliding chama `gc.collect()` **e** `malloc_trim(0)`: sem o
segundo, o alocador do glibc guardava a arena do `dict` e ela continuava
contando como residente pelas horas de varredura seguintes — era isso que os
vizinhos no mesmo nó enxergavam.

## As métricas do sliding

Cada janela × espécie produz, por `(k, scaled)`:

| métrica | índice | distância |
|---|---|---|
| contenção (janela em referência, referência em janela, máx) | sim | — |
| Jaccard | sim | sim |
| cosseno | sim | sim |
| Bray-Curtis | sim | sim |

A distância é `1 − índice`. A contenção não tem coluna de distância: ela é,
por construção, a fração da janela que aparece no catálogo, e `1 − contenção`
não acrescenta leitura nenhuma.

**Sørensen-Dice foi removido.** Ele é uma reparametrização monótona do
Jaccard (`S = 2J/(1+J)`), então ordena as janelas exatamente na mesma ordem —
duas colunas e duas figuras para a mesma informação.

## Retomada no estágio ②

Parquet não aceita append: o arquivo tem um rodapé escrito no fechamento. A
versão CSV do `sliding.py` retomava abrindo em modo `"a"`.

Durante a execução, o KaMcEs grava **partes**:

```
Chr01_Hap1/Chr01_Hap1_k31_sc200_w10000_d100.parquet.parts/part-00000.parquet
                                                         /part-00001.parquet
```

Cada parte é um Parquet completo. Retomar = abrir uma parte nova, sem
reescrever nada. Ao terminar com sucesso, tudo é consolidado em um único
`Chr01_Hap1_k31_sc200_w10000_d100.parquet` e a pasta de partes some.

Uma parte é rotacionada a cada `PART_WINDOWS` janelas (padrão 5000), e não a
cada checkpoint: só depois de fechada ela tem rodapé e pode ser lida. Esse
número é o **teto de retrabalho** se o job morrer. Rotacionar a cada 100
janelas geraria dezenas de milhares de arquivinhos, o que Lustre detesta.

Uma parte cujo job morreu no meio fica sem rodapé, ilegível. Ela é descartada
na retomada e aquelas janelas são recalculadas — que é o comportamento seguro.

### A consolidação também ordena

Por padrão a saída sai ordenada por `(record_id, start_1based, ordem das
referências)`. Isso não é cosmético: na versão CSV, as linhas gravadas numa
retomada iam para o **fim** do arquivo, então as 4 espécies de uma janela
deixavam de ser consecutivas — e o `ratios.py` casaria as linhas erradas. Com a
ordenação na consolidação, o invariante vale sempre, independente de quantas
vezes o job reiniciou.

## O que mudou em relação aos scripts originais

**`sliding.py`** (era `optimized_sliding.py`) — a geração de janelas, as
métricas e a CLI estão intactas. Mudaram cinco pontos de I/O:

- as 19 métricas de ponto flutuante deixam de passar por `f"{v:.10f}"` e viram
  **float64** de verdade. Em Parquet, mantê-las como texto faria o `log2` do R
  converter tudo de volta. Muda os números a partir da 11ª casa
  decimal; a saída CSV continua com as 10 casas fixas;
- `window_size`, `ksize`, `common_scaled` etc. saem como **inteiros**, e
  `uses_abundance` como **booleano**;
- a validação de retomada compara a configuração como **inteiro**. A versão CSV
  comparava `str(...)` porque tudo em CSV é texto; em Parquet isso reprovaria
  todas as linhas;
- `--part-windows`, `--compression`, `--compression-level` e `--no-sort` são
  novos.

**`catalogs.py`** (era `build_species_singlesketch.py`):

- grava `officinarum_31_scaled200.sig`, e não `officinarum_31_s200.sig`. **Isso
  era um bug de integração**: o `sliding.py` procura a referência por
  `{espécie}_{k}_scaled{N}.sig` e nunca teria encontrado o arquivo. Por
  garantia, o `sliding.py` agora aceita os dois sufixos, então catálogos que
  você já gerou continuam válidos;
- um MinHash por `k` (no `scaled` mais fino), com os demais `scaled` derivados
  por `downsample()`;
- FASTQ lidos direto da rede, com repetição por arquivo se a conexão cair.

**`ratios.py`, `plots.R`, `entropy.py`** — como entregues antes.

## Segurança: a senha do servidor de FASTQ

O `final_catalog_scaled.sh` tem a senha do `labbces.cena.usp.br` em texto puro,
no meio do script. Ela já circulou em arquivo e em conversa, então **vale
trocá-la com quem administra o servidor** — e conferir se ela não está em
nenhum repositório ou backup seu.

No KaMcEs ela nunca aparece em arquivo: o `catalogs.py` lê de `SRA_PASSWORD`, e
o driver recusa a submissão se a variável não estiver exportada.

```bash
export SRA_PASSWORD='...'          # ou use um ~/.netrc com permissão 600
./kamces catalogs
```

## As assinaturas de referência precisam ter o nome certo

O `sliding.py` procura a referência por `{espécie}_{k}_scaled{N}.sig` (aceita
também `_s{N}`, e `.zip` no lugar de `.sig`). Se os arquivos em `CATALOGS_DIR`
tiverem outro nome, **todas** as 963 tarefas falham do mesmo jeito.

```bash
./kamces refs
```

Usa exatamente a mesma função de busca do `sliding.py`, então o que passa aqui
passa lá. Quando falta alguma coisa, ele mostra os nomes que aceitaria e os que
existem na pasta, lado a lado.

Isso importa em particular se o seu `CATALOGS_DIR` for a pasta `final_catalogs`
do fluxo antigo: o `merge.sh` gerava nomes como `officinarum_7.zip.sig`, que
não casam. As saídas são regerar com `./kamces catalogs` (o singlesketch já
grava no formato certo) ou renomear.

O `./kamces sliding` roda essa checagem sozinho antes de submeter — não adianta
enfileirar 963 tarefas que vão morrer todas na mesma linha. Para submeter
mesmo assim: `PULAR_REFS=yes ./kamces sliding`.

## Dependências Python: tudo num interpretador só

```bash
./kamces setup --venv-sourmash   # recomendado (ver abaixo)
./kamces setup --venv            # venv isolado, a partir do MODULE_PYTHON
./kamces setup                   # modo antigo: pip install --target=$PY_PKGS
./kamces setup --diagnose        # mostra o erro real de um import quebrado
```

### Por que os scripts antigos funcionavam em qualquer ordem

Porque eles nunca importavam o sourmash de dentro do Python. Usavam a **linha
de comando**:

```bash
sourmash scripts manysketch ...      # final_catalog.sh
sourmash signature merge ...         # merge.sh
```

Um executável tem shebang próprio — algo como
`#!/Storage/progs/sourmash/bin/python` — então ele roda com **o interpretador
dele**, sem ligar para qual `python3` está primeiro no `PATH`. Por isso a ordem
dos `module load` nunca importou.

E os scripts que rodavam `python3` (o `RATIOS.sh`, por exemplo) executavam
código que só usa a biblioteca padrão. Nenhum dos dois mundos se encostava.

O `sliding.py` é o primeiro caso em que os dois precisam do **mesmo**
interpretador ao mesmo tempo: ele faz `import sourmash` e escreve Parquet com
`pyarrow`. Antes ele escrevia CSV — só stdlib — e bastava rodar sob o Python do
módulo sourmash. Quando a saída virou Parquet, a exigência mudou.

(O `./kamces doctor` imprime o shebang do CLI, se você quiser confirmar isso no
seu cluster.)

### O scipy saiu do pipeline

O `entropy.py` usava `scipy.stats.entropy(counts, base=2)` — e o scipy era a
**única** dependência com extensão compilada difícil de instalar em cluster:
as wheels novas exigem glibc e libstdc++ recentes, e as antigas não existem
para Python 3.14.

Como a conta é normalizar as contagens e somar `-p·log2(p)`, ela agora é
numpy puro. Verifiquei a equivalência em 2008 casos, incluindo bins zerados,
vetor todo zero, um bin só e contagens de 10⁹: maior diferença absoluta
**1.8e-15**, zero divergências. O `entropy.py` não importa mais scipy, e o
`setup` não o instala.

Se ele já estiver instalado e quebrado no seu venv, pode remover:

```bash
$KAMCES_VENV/bin/pip uninstall -y scipy
```

### `--venv-sourmash`: herdar em vez de reinstalar

Daí a receita mais simples: criar o venv **a partir do Python do módulo
sourmash**, com `--system-site-packages`, e só acrescentar o que falta.

```bash
./kamces setup --venv-sourmash      # herda sourmash, instala pyarrow e scipy
```

Assim o sourmash continua vindo do módulo, sem recompilar nada (ele é Rust e
pode não ter wheel para a sua versão de Python), e pyarrow e scipy entram no
venv. Um interpretador só, com tudo.

Rode no nó de login (precisa de rede).

**Por que `--venv`.** O `pip install --target` só descompacta os wheels num
diretório. Funciona bem para o pyarrow, mas quebra com frequência no scipy, que
carrega extensões compiladas e traz a própria OpenBLAS — e aí convive mal com o
numpy do sistema, que continua visível no `sys.path`. O sintoma é exato:

```
The `scipy` install you are using seems to be broken,
(extension modules cannot be imported)
```

Com dois numpy no `sys.path` (o de `py_pkgs` e o do Python do cluster), cada um
com sua OpenBLAS, o scipy carrega os símbolos errados. Um venv resolve porque é
um `sys.path` limpo, com **um** numpy.

Quando o venv existe, ele passa a ser usado automaticamente por todos os
estágios e o `py_pkgs` **sai** do `PYTHONPATH` — misturar os dois recria o
problema.

O `--diagnose` mostra o traceback real por trás da mensagem genérica do scipy,
lista o `sys.path` e avisa se houver mais de um numpy visível.

Cada estágio declara o que precisa (`kamces_require_python pyarrow numpy
scipy`, por exemplo), então uma instalação incompleta falha na primeira linha
do job, com mensagem, em vez de na tarefa 400.

## Módulos: quem carrega o quê

| estágio | módulos |
|---|---|
| ① catalogs | `MODULE_SOURMASH` + `MODULE_PYTHON` |
| ② sliding | `MODULE_SOURMASH` + `MODULE_PYTHON` |
| ③ ratios | `MODULE_PYTHON` |
| ④ plots | `MODULE_R` |
| ⑤ entropy | `MODULE_PYTHON` |

O ② precisa do sourmash porque o `sliding.py` chama a API Python dele — o
import é tardio, dentro de `import_sourmash()`, então a falha só aparece na
primeira tarefa, como `PipelineError`.

**A ordem importa, e o KaMcEs não a adivinha.** Os módulos são carregados na
sequência em que aparecem, e o último a mexer no `PATH` decide qual `python3`
roda. Se o módulo do sourmash traz o próprio interpretador — e no seu cluster
traz, porque os scripts antigos carregavam só ele e funcionavam — então:

- `sourmash` depois de `Python` → você roda o python do sourmash;
- `Python` depois de `sourmash` → você roda o 3.13.5, sem sourmash.

Os estágios ① e ② precisam de sourmash **e** pyarrow ao mesmo tempo, e não
existe uma ordem que seja certa em todo cluster. Então eles chamam:

```bash
kamces_require_python sourmash pyarrow
```

que testa as combinações numa subshell, adota a primeira em que **todos** os
imports funcionam, e registra no log qual escolheu:

```
 modulos     : sourmash + Python/3.13.5   [escolhido automaticamente]
 python3     : /Storage/progs/Python-3.13.5/bin/python3 (Python 3.13.5)
```

Se nenhuma combinação servir, o job aborta na primeira linha dizendo o que
falta, em vez de morrer lá adiante com `ModuleNotFoundError`.

Para ver o que cada estágio realmente enxerga:

```bash
./kamces doctor            # submete ao nó de execução (é lá que importa)
./kamces doctor --local    # roda no nó de login
```

Ele imprime, por estágio, qual `python3`, qual versão, o `PYTHONPATH`, e se
`sourmash`, `pyarrow`, `numpy` e `scipy` importam — mais os pacotes e codecs do
R. Um estágio com `sourmash OK` e `pyarrow FALHA` é exatamente o conflito
descrito acima: instale o pyarrow com **esse** interpretador (`module load
sourmash` antes do `00_setup_pyarrow.sh`) ou inverta a ordem dos
`kamces_load_module` no `.job`.

## Notas do cluster

- **`h_vmem` é memória virtual** (`RLIMIT_AS`), não residente. O pyarrow
  dimensiona seu pool de threads pelos núcleos do **nó**, não pelos slots do
  SGE, e cada thread reserva ~8 MiB de stack via `mmap`. Com `h_vmem` apertado
  isso vira `EAGAIN` em `pthread_create` → exceção de C++ → SIGABRT (código
  134). Por isso `ARROW_THREADS=1` e `H_VMEM=16G` no `config.sh`.
- **`module load` vem antes do `set -u`** (a função `module` referencia
  variáveis possivelmente indefinidas) **e antes do `PYTHONPATH`** (o módulo de
  Python pode redefinir `PYTHONPATH` e engolir o `py_pkgs`). O `lib/common.sh`
  já faz nessa ordem.
- **Instale o pyarrow com o mesmo Python dos jobs.** A extensão compilada é
  atrelada à versão.

## O que ainda não foi testado

- **O caminho pyarrow não rodou.** O ambiente onde isto foi escrito não tem
  pyarrow. Testei toda a lógica que não depende dele: as 5 funções de I/O
  alteradas no `sliding.py`, o `RowWriter` no modo CSV, a classificação das 35
  colunas em tipos, a detecção de partes órfãs, o casamento de nomes entre
  ① e ②, e o driver inteiro contra um `qsub` falso.
- **O `plots.R` não rodou** — não há R neste ambiente.
- **O `sliding.py` não rodou de ponta a ponta** — precisa de sourmash.
- **A corrente de um catálogo por vez saindo do driver**, o filtro de janela no
  `plots.R` e na `pintura`, e o `renomear-janelas` foram testados com `qsub`,
  `Rscript` e `pyarrow` de mentira. O plano das passadas e os `-hold_jid` foram
  conferidos linha a linha; o `renomear-janelas` sem `--aplicar` mostra tudo
  antes de mexer em qualquer arquivo.
- **O pré-voo do `exclusivos` não rodou contra o sourmash de verdade** — só
  contra um sourmash de mentira que imita o `sig subtract`. As flags
  `--flatten` e `-A/--abundances-from` são as do sourmash 4.x (o `-A` é
  detectado no `--help`); se o 4.9.4 do cluster discordar, a tarefa morre no
  pré-voo sem gravar nada. Rode `--sample 1` primeiro.
- **O `inteiro` não rodou contra o sourmash de verdade** — só contra um
  sourmash de mentira que imita o `seq_to_hashes` (outro hash, as mesmas
  regras: k-mer canônico, semente, N vira 0). Contra ele, o `inteiro.py` bate
  com a conta feita na mão (FASTA de dois registros, com N e minúscula, blocos
  menores que o `k`) e com o `sliding.py` numa janela do tamanho do registro,
  pela cache `.npy` e pelo `.sig`. O `--scaleds` do `plots` e da `pintura` só
  foi conferido no driver (o R não roda aqui). Rode o `--sample 3` primeiro.
- **O `chromdraw.R` não rodou** — não há R neste ambiente. O desenho das
  prévias e dos testes foi feito pelo **código C++ do próprio chromDraw 2.42.0**
  (o do Bioconductor), compilado aqui, com o mesmo `argv` que o
  `chromDraw::chromDraw()` recebe; o `pintura_chromdraw.py` (a entrada do
  chromDraw e o acabamento do SVG) rodou de verdade, nos CSV do AP85 Chr1A e do
  Np-X Chr01, e o driver e o `pintura.job`, com uma fila de mentira. No cluster:
  instale o chromDraw (seção da pintura da moda) e rode
  `./kamces pintura --modo moda --sample 1` primeiro. O `rolling_mode.py` rodou
  de verdade (só precisa do numpy).
- **O centrômero e o telômero não foram testados com saídas de verdade do
  CentIER e do tidk** — só com arquivos montados no formato que o `centIER.py`
  e o `tidk` gravam (as colunas do tidk estão no código dele, `finder.rs`).
  Nos testes, o colchete e os triângulos caíram na posição do eixo em todas as
  barras conferidas, a 4,25 unidades da borda, e o resto do SVG saiu idêntico
  ao de sem marca; o `{cromossomo}` foi testado com um cromossomo com arquivo
  e outro sem. Rode `--sample 1` com os seus arquivos e confira uma figura.
- **A validação em `chr_valid` foi testada com uma pasta de mentira** (FASTA
  de uma linha com os nomes de verdade, `Centier/` e `tidk/` dentro): o
  `sliding --genomas valid_AP85` pelo driver deu os nomes certos
  (`of_Chr01_of`, `sp_Chr01_npXsp`, `AP85_AP85-441_Chr1A`), e a pintura achou
  o CentIER e o tidk de cada um pelo `{pasta_fasta}`. Para conferir no
  cluster sem soltar nada pesado: um `ls` de cada padrão
  (`ls $DATA/samples/chr_valid/Chr*_of.fa | wc -l`, idem `Chr*_npXsp.fa` e
  `AP85-441_Chr*A.fasta`) e a pintura com `--sample 1`, que diz quantos
  cromossomos acharam o CentIER e o tidk. O `sliding` do `valid_AP85` **não**
  serve de teste: com o nome novo, cada cromossomo do AP85 que entrar é
  calculado de novo, do zero.

Antes de disparar as 945 tarefas, rode **uma** à mão:

```bash
python3 stages/sliding.py --fasta <um.fa> --reference-dir catalogs \
    --output /tmp/teste.parquet -w 10000 -d 1000 -k 31 --scaled 200
python3 -c "import pandas as pd; d=pd.read_parquet('/tmp/teste.parquet'); print(d.dtypes)"
```

O que conferir na saída: `jaccard_similarity` deve ser `float64` (não
`object`), `ksize` deve ser `int64`, e `uses_abundance` deve ser `bool`.

## Refazendo só o que falhou

```bash
./kamces refazer                      # as uniformizadas que JÁ EXISTEM em disco
./kamces refazer --all                # as de catálogo completo também
./kamces refazer --exclusivos         # as dos catálogos exclusivos
./kamces refazer --genomas validacao  # só as dos cromossomos de teste
./kamces refazer --w 20000 --d 200    # outra janela (padrão: a do config)
./kamces refazer --tudo               # inclui também as que nunca rodaram
./kamces refazer --varrer             # só o relatório, nada apagado nem submetido
./kamces refazer --juntos             # o array único, em vez de um catálogo por vez
```

**Confere as duas consultas** (principal e validação) do eixo de catálogos
pedido — os uniformizados, por padrão; com `--all`, as quatro árvores. Os jobs
morrem em qualquer combinação, e olhar uma só era o jeito de deixar centenas
de tarefas perdidas nas outras.

**Roda como job.** São milhares de Parquet, e conferir cada um significa abrir
o rodapé de cada arquivo no `/Storage`. O job classifica, apaga o que quebrou,
escreve a lista de pendentes e dá o `qsub` do array sozinho — tem de ser ele,
porque o tamanho do array só se sabe *depois* de conferir, e o SGE precisa do
tamanho na submissão.

### Um catálogo aberto por vez (o padrão)

**É o padrão do `sliding` e do `refazer`** desde out/2026; o `--juntos` volta
ao array único, com as quatro referências carregadas juntas (o
`--por-catalogo` de antes continua aceito, e não muda nada). Em vez de um
array, uma **corrente** de arrays — um por `(k, scaled, conjunto, referência)`
— encadeada com `-hold_jid`. Em qualquer instante existe **um** catálogo na
memória.

```bash
./kamces sliding              # o plano é o manifesto inteiro
./kamces refazer              # o plano é só o que falta
./kamces sliding --juntos     # o array único de antes
```

O driver mostra as primeiras submissões; a lista inteira fica em
`corrente.txt`, no instantâneo. O `all` faz o plots esperar o **último** job da
corrente: cada consolidar segura no último passo do seu grupo **e** no
consolidar anterior, então o último a terminar é o último consolidar.

**Agrupado também pelo conjunto.** O plano agrupava só por `(k, scaled)` e dava
a todas as linhas do grupo as referências da **primeira** linha. Com dois
conjuntos no mesmo pedido — o `--all`, que era o padrão do refazer até out/2026
— a árvore uniformizada era calculada contra os catálogos completos e gravada
com o nome certo. Medido no plano antigo com `--uniform --exclusivos`: metade
das linhas das passadas contra a referência do outro conjunto. Agora o grupo é
`(k, scaled, lista de referências)`, e as listas das passadas têm o número do
grupo no nome (`passo_g03_k19_sc50_spontaneum.tsv`): o *spontaneum* do completo
e o do uniformizado não colidem mais.

**As partes que só faltava juntar.** No modo de um catálogo por vez, as saídas
com todas as janelas nas `.parts` (`PARTE_PRONTA`) ficavam fora da corrente e
nunca eram consolidadas. Agora o array do consolidar delas sai antes, nos dois
modos.

**Como o plano é montado.** A conferência agrupa o que falta por `(k, scaled,
conjunto)` e só entra no plano o grupo que tem pendência. No exemplo: falta o
`Chr09_Hap3` em `(k50, sc50)` e `(k50, sc100)`, e o `Chr08_Hap8` em
`(k31, sc50)` e `(k50, sc50)`. O plano abre exatamente três grupos:

```
 1. k=50 sc=100  barberi_uniformizado       1 cromossomo: Chr09_Hap3
 2. k=50 sc=100  officinarum_uniformizado   1 cromossomo: Chr09_Hap3
 3. k=50 sc=100  robustum_uniformizado      1 cromossomo: Chr09_Hap3
 4. k=50 sc=100  spontaneum                 1 cromossomo: Chr09_Hap3
 5. k=50 sc=100  consolidar                 1 saída
 6. k=31 sc=50   barberi_uniformizado       1 cromossomo: Chr08_Hap8
 ...
 11. k=50 sc=50  barberi_uniformizado       2 cromossomos: Chr08_Hap8, Chr09_Hap3
```

Doze passadas, e a de `k50/sc50` cobre os dois cromossomos numa só — é por isso
que o agrupamento é por `(k, scaled)` e não por cromossomo. A ordem é `scaled`
decrescente e `k` crescente, do catálogo mais leve para o mais pesado: os
primeiros resultados aparecem rápido e o caso caro fica para o fim, quando você
já sabe que o resto funciona.

**Como as passadas se somam.** Cada uma escreve só a **sua** referência nas
partes da combinação, com `--passada-de-catalogo`, e o array do `consolidar`
junta o Parquet depois da quarta. O `consolidar` de um grupo **não** bloqueia as
passadas do grupo seguinte: ele não abre catálogo nenhum, então pode rodar em
paralelo com elas.

**O teste que decide se o desenho serve:** quatro passadas de uma referência
produzem o **mesmo conjunto de linhas** que uma corrida com as quatro. 32 linhas
contra 32, idênticas. Sem isso a ideia não funcionaria; com isso, funciona.

**Um bloqueio que apareceu no caminho.** A retomada recusava a saída ao
encontrar linha de outra referência — *"reference does not belong to the current
--references selection"* — nas duas vias, CSV e Parquet. Era o guarda certo para
o modo antigo e o impedimento exato do modo novo. O `--passada-de-catalogo`
resolve os dois lados de uma vez: não consolida **e** aceita as linhas das
passadas anteriores, preservando-as e ignorando-as na conta de completude desta.
Comecei com duas flags separadas para as duas coisas e desisti: elas sempre
andam juntas, e duas flags que precisam ser usadas em par são uma armadilha.

**O preço, dito com clareza.** As janelas de um cromossomo são esboçadas **uma
vez por passada** — quatro vezes em vez de uma. Quanto isso custa depende de
onde está o tempo: se o gargalo é comparar a janela com o catálogo, as quatro
passadas custam quase o mesmo que uma corrida (cada uma faz um quarto das
comparações); se o gargalo é esboçar, custa perto de 4×. **Isso se mede em duas
tarefas**, num cromossomo só:

```bash
# as quatro referências juntas (o array único)
SCALEDS=500 KS=19 ./kamces sliding --juntos --sample Chr01_Hap1
# um catálogo por vez: a soma das quatro passadas
SCALEDS=500 KS=19 ./kamces sliding --sample Chr01_Hap1
```

Se as quatro passadas somarem perto do tempo do `--juntos`, o modo de um
catálogo por vez é quase de graça. Se somarem perto de 4×, ele só vale quando a
memória for o problema — e aí o `--juntos` com a cache `.npy` é a alternativa.

**Uma ressalva sobre o encadeamento.** No SGE o `-hold_jid` espera o job
*terminar*, não *terminar bem*. Se uma passada falhar, a seguinte roda de
qualquer forma e a saída fica sem aquela referência — o que a conferência do
próximo `refazer` pega como `INCOMPLETO`, apaga e refaz. Degrada com segurança,
mas não se corrige sozinho no meio da corrente.

### Só as árvores que já existem

O padrão é conferir as combinações uniformizadas (das duas consultas) **que
já têm pasta em disco**; `--all` inclui as normais. Uma árvore que você ainda
não rodou não é *refeita* — ela seria *começada*, e começar 1260 tarefas novas
no meio das que você quer de volta é exatamente o tipo de surpresa que o
`refazer` não deve dar. Ela aparece no log e é pulada (aqui, com `--all`):

```
INFO    principal x normal: /Storage/.../Chr_SP_indexes_parquet nao existe
        - nao rodou ainda, pulando
INFO    principal x uniform: 3 FASTA x 3 k x 4 scaled = 36 tarefa(s)
INFO    validacao x normal: 20 FASTA x 3 k x 4 scaled = 240 tarefa(s)
INFO    validacao x uniform: 20 FASTA x 3 k x 4 scaled = 240 tarefa(s)
INFO  manifesto ideal: 516 combinacao(oes) esperadas
```

`--tudo` desliga esse filtro e inclui as que nunca rodaram (552 acima).

Os **dois eixos** valem aqui como em todo o resto, e é assim que você escolhe
o que voltar para a fila:

```bash
./kamces refazer                              # os uniformizados (o padrão)
./kamces refazer --genomas validacao          # só os cromossomos de teste
./kamces refazer --all                        # uniformizados e completos
./kamces refazer --normal                     # só os catálogos completos
```

Sem `--genomas`, o `refazer` olha os **dois** valores do eixo 2 — ao contrário
do `sliding`, cujo padrão é só o `principal`. São coisas diferentes: submeter é
escolher o que produzir, conferir é não deixar nada para trás.

### Os estados

| estado | o que é | apagado? |
|---|---|---|
| `OK` | existe, abre, as janelas estão completas e os parâmetros conferem | — |
| `AUSENTE` | não existe | — |
| `VAZIO` | 0 bytes | sim |
| `ILEGIVEL` | existe, mas o pyarrow não lê o rodapé (job morto escrevendo) | sim |
| `RESTO` | não existe, e as partes têm só parte das janelas | não — é trabalho aproveitável, o sliding retoma dali |
| `PARTE_PRONTA` | não existe, mas as partes já têm **todas** as janelas | não — vai para o array do `consolidar` |
| `PARTE_SUJA` | as partes têm par (janela, referência) repetido | não — o sliding recusa retomar; precisa da sua decisão |
| `ESQUEMA` | abre, mas faltam colunas que o sliding sempre escreve | sim |
| `ESTRANHO` | o número de linhas não fecha com o de referências | sim |
| `PARAMETRO` | `w`, `step`, `k` ou `scaled` gravados nos dados não são os esperados, ou variam dentro do arquivo | sim |
| `INCOMPLETO` | alguma janela tem menos de uma linha por referência | sim |
| `DUPLICADO` | alguma janela tem mais de uma linha por referência | sim |
| `BURACO` | as janelas de um registro não formam a progressão `1, 1+d, 1+2d…` | sim |
| `CURTO` | tem menos janelas do que o cromossomo comporta | sim |

### A tarefa lê a lista dela, e confere isso

Este foi o defeito mais caro da série, e ele era invisível. Todo `.job` traz
`#$ -V`, que faz o `qsub` exportar **todo** o ambiente de quem submete. Quem
submete o array do sliding é o `refazer.job` — que roda com um `MANIFEST`
próprio, o manifesto **ideal**, com tudo o que deveria existir. Esse `MANIFEST`
herdado podia vencer o `-v MANIFEST=<pendentes>` da linha de comando, e aí:

- o array tinha o **tamanho** da lista de pendentes (`-t 1-N`),
- mas cada tarefa lia a linha `N` do manifesto **ideal**.

O sintoma é exatamente o oposto do que se suspeita. O array refazia o que já
estava pronto — centenas de tarefas que só consolidavam — e **nunca chegava ao
fim da lista**, porque a lista que ele lia era muito maior que o número de
tarefas. Os últimos cromossomos nunca rodavam, e parecia que o `refazer` os
estava ignorando.

Como se vê: num array de 394 tarefas, a tarefa 325 estava processando a linha
325 do `manifest.tsv` (o ideal, com 1.500 linhas), e não a linha 325 do
`refazer_pendentes.tsv`. Para conferir num array em andamento:

```bash
SNAP=.../manifests/instantaneos/refazer.<data>.<pid>
wc -l "$SNAP/manifest.tsv" "$SNAP/refazer_pendentes.tsv"
awk -F'\t' 'NR==325 {print $2}' "$SNAP/refazer_pendentes.tsv"   # a lista certa
awk -F'\t' 'NR==325 {print $2}' "$SNAP/manifest.tsv"            # a lista errada
```

Se o que a tarefa está fazendo casa com a segunda, o array está na lista errada.

**Três travas agora**, porque uma só não bastava para um erro que não dá sinal:

1. **`KAMCES_LISTA`** — um nome que o processo pai **não tem**, então não pode
   ser herdado por acidente. Os `.job` leem
   `MANIFEST="${KAMCES_LISTA:-$MANIFEST}"`, e quem define `KAMCES_LISTA` é só o
   `-v` de quem submeteu.
2. **`unset MANIFEST`** no `refazer.job` antes dos `qsub`: sem a variável no
   ambiente, o `-V` não tem o que vazar.
3. **`KAMCES_LISTA_LINHAS`** — quem submete diz quantas linhas a lista tinha, e
   a tarefa confere antes de ler qualquer coisa:

```
KaMcEs: lista errada: .../manifest.tsv tem 1500 linha(s), e quem submeteu contou 394.
  Esta tarefa leria a linha 325 de um arquivo que nao e a lista dela.
```

Morrer assim custa um segundo. O silêncio custou dias de fila.

### As partes são conferidas e concatenadas

Uma pasta `.parts` sem arquivo final não é mais um caso só. O `refazer` **abre
as partes** e separa três situações, porque elas pedem coisas diferentes:

| situação | o que acontece |
|---|---|
| todas as janelas já estão nas partes | vai para o array do `consolidar`: nada a recalcular |
| faltam janelas | vai para o array do `sliding`, que retoma de onde parou |
| há par (janela, referência) repetido | fica de fora, com um aviso — veja abaixo |

A diferença de custo é o motivo de isso existir. Concatenar não precisa de
sketch nenhum, mas passar pelo `sliding` obriga a carregar os catálogos de
referência inteiros na memória antes de qualquer coisa — no `scaled` 200 foram
**20 GB de RSS e 8 minutos** para 299 milhões de hashes — só para no fim juntar
arquivos que já estavam prontos. O `consolidar` é um array próprio, submetido
**antes** do `sliding` (tarefas curtas e leves esvaziam rápido e não disputam
RAM com o array pesado):

```
INFO [estado] OK=111  AUSENTE=55  RESTO=55  PARTE_PRONTA=55
INFO [consolidar] 55 saida(s) com TODAS as janelas nas partes: nada a
                  recalcular, falta so concatenar
INFO [consolidar] array do consolidar: job 3312
INFO [submete] 110 tarefa(s), ate 12 ao mesmo tempo
INFO [submete] array do sliding: job 3313
```

A concatenação em si **não é código novo**: o `stages/consolidar.py` chama a
mesma `parquetio.RowWriter.consolidate()` que roda no fim de toda tarefa
bem-sucedida do sliding. O que muda é quem chama e quando. E ela é segura por
construção: a troca do arquivo final é atômica (`os.replace`) e as partes só
são removidas depois dela — uma falha no meio deixa as partes onde estavam.

**A `PARTE_SUJA`.** Se as partes contêm o mesmo par (janela, referência) duas
vezes, o `sliding` se recusa a retomar dali: ele aborta com *duplicate
comparison*, e re-submeter só repete a morte. Então ela fica fora da lista, com
um aviso que diz exatamente o que fazer:

```
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
 1 pasta(s) .parts com par (janela, referencia) REPETIDO.
 O sliding recusa retomar dai - ele aborta com "duplicate comparison" -
 entao re-submeter nao resolve, e por isso elas NAO entram na lista.
 Elas tambem NAO sao apagadas: quem decide jogar fora trabalho parcial
 e voce. Para refazer do zero uma delas:
   rm -rf .../Chr04_k19_sc200.parquet.parts
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
```

Apagar isso sozinho seria jogar fora horas de cálculo que talvez você prefira
inspecionar primeiro. No `--rapido` as partes não são abertas, e tudo volta a
ser `RESTO`.

### Três níveis de conferência

O `refazer` não confia no tamanho do arquivo para dizer que ele está bom. A
conferência tem três níveis, e o **padrão é o mais preciso**:

| nível | o que lê | o que só ele pega |
|---|---|---|
| `--rapido` | o rodapé do Parquet (número de linhas, colunas, estatísticas) — nenhum dado | `ILEGIVEL`, `ESQUEMA`, `ESTRANHO`, `PARAMETRO` |
| `--funda` | mais duas colunas: `record_id` e `start_1based` | `INCOMPLETO`, `DUPLICADO`, `BURACO` |
| *(padrão)* | mais os comprimentos dos FASTA | `CURTO` exato |

O rodapé sai de graça: o Parquet guarda o número de linhas e as estatísticas
min/max de cada coluna, então conferir se o arquivo foi escrito com o `step`, o
`w`, o `k` e o `scaled` certos — e se esses valores não **variam dentro** do
arquivo, que é a assinatura de um arquivo costurado de duas corridas — não
custa leitura nenhuma.

A leitura das duas colunas custa um `int64` por linha (as de parâmetro são
constantes, e o Parquet as guarda comprimidas a quase nada). Com ela a
conferência deixa de ser "o total de linhas fecha?" e passa a ser "**cada
janela** tem exatamente uma linha por referência, e os inícios avançam de
`step` em `step` sem furos?". É a diferença entre saber que faltam linhas e
saber **qual janela** está incompleta:

```
INFO [exemplo] INCOMPLETO: Chr01_k19_sc200.parquet - Chr01: 1 janela(s) com
               menos de 4 referencia(s), a primeira em 701
```

### O ponto cego que o nível padrão fecha

O `CURTO` era detectado comparando com o **melhor irmão**: o número de janelas
depende só do cromossomo, do `w` e do `step`, então o maior entre os arquivos do
mesmo cromossomo servia de referência. O furo era conhecido e está documentado
abaixo: se **todos** os arquivos de um cromossomo estiverem curtos pela mesma
quantidade, eles concordam entre si e nada é sinalizado.

Agora o esperado vem do FASTA — a soma de `1 + (comprimento − w) // step` por
registro, a mesma conta que o sliding usa. A diferença, num teste com os 12
arquivos de um cromossomo truncados igualmente:

```
padrão / funda (melhor irmão): OK=12        <- o furo
padrão com FASTA             : CURTO=12     <- pegou
```

Ler os comprimentos não monta k-mer nenhum e não guarda sequência na memória:
é uma varredura de bytes, segundos por arquivo. E o resultado vai para um cache
(`$MANIFEST_DIR/janelas_esperadas.tsv`) com o tamanho e o `mtime` do FASTA mais
o `w` e o `step` na chave — então é pago uma vez, e trocar o `STEP` no
`config.sh` ou substituir um FASTA invalida a linha sozinho. O cache não pode
ser o motivo de uma conferência errada.

### Freio de mão da limpeza

Se a limpeza fosse apagar **mais de 25% dos arquivos que existem**, ela para,
não submete nada e pede `--forcar`:

```
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
 FREIO DE MAO: a limpeza apagaria 68 de 208 arquivos existentes (32.7%),
 acima do limite de 25%.

 Isso costuma ser um parametro trocado no config.sh (STEP, WINDOW_SIZE),
 que condena a arvore inteira de uma vez - e nao um punhado de arquivos
 truncados. Confira os exemplos acima.
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
```

Os `AUSENTE` e os `RESTO` **não entram nessa conta** — eles não são apagados.
A conta é só sobre o que seria destruído. Parar aqui é deliberado: apagar 2.000
arquivos bons porque uma linha do `config.sh` mudou não pode ser um efeito
colateral silencioso. As linhas `[exemplo]` acima do aviso dizem qual é o
motivo de cada categoria; se o motivo estiver certo, `--forcar` segue.

### O `RESTO` que nunca virava arquivo

Vale saber reconhecer isto, porque o sintoma é enganoso: **cromossomos que
continuam faltando depois de um `refazer` que disse ter feito tudo**, e logs
assim, iguais em todas as tarefas:

```
 retomando (saida ou partes ja existem)
INFO [preflight] found 141885 complete sliding window(s)
INFO [resume] loaded 567540 existing row(s), including 141885 completed window(s)
INFO [done] a saida ja contem todas as comparacoes esperadas; nada a acrescentar
fim: ...
```

Era um defeito do `sliding`, corrigido: quando todas as janelas já estavam
calculadas, ele saía nesse ponto **antes de consolidar as partes**. Com o
trabalho todo dentro do `.parts` e nenhum arquivo final, o ciclo se fechava
sobre si mesmo — o `checar_sliding` via `RESTO`, o `refazer` re-submetia, a
tarefa carregava as referências (centenas de milhões de hashes, dezenas de GB
de RSS, minutos de leitura), relia as partes, dizia "nada a acrescentar" e saía
sem gravar. Indefinidamente.

Nenhum dado se perdia: as janelas estavam todas nas partes, faltava juntar.
Agora esse ramo consolida antes de retornar, e a primeira re-submissão depois da
correção grava o `.parquet` e encerra o assunto.

`--sem-apagar` só relata. `--estados 'AUSENTE CURTO'` restringe **as duas**
coisas: o que entra na lista *e* o que é apagado. Se restringisse só a lista, um
`--estados VAZIO` apagaria os `ILEGIVEL` e os `CURTO` sem refazê-los — um buraco
no lugar de um arquivo ruim, que só a corrida seguinte veria (como `AUSENTE`).

`--varrer` é o relatório completo sem consequência: classifica, imprime quantas
tarefas *entrariam* no array e não apaga nem submete nada.

### Como o `CURTO` é detectado sem abrir um FASTA

O número de janelas depende só do cromossomo, do `window_size` e do `step` — é
igual para todo `k`, todo `scaled` e nas quatro árvores. Então o máximo de
`linhas / n_referências` entre os arquivos do **mesmo cromossomo** é o número
de janelas esperado. Nenhum FASTA de 400 MB é aberto.

A ressalva honesta: se **todos** os arquivos de um cromossomo estiverem curtos
pela mesma quantidade, não há com o que comparar e nada é sinalizado. O
relatório imprime as janelas por cromossomo justamente para isso ficar visível:

```
INFO [estado] OK=2564  AUSENTE=390  ILEGIVEL=7  CURTO=3
INFO [janelas] por cromossomo: Chr01_Copy14=1043210, Chr01_Hap1=1122004, ...
```

### A coluna de referências

O manifesto que se refaz sai da **mesma função** que o `sliding` usa para
montar o dele. Isso não é elegância: a 5ª coluna do manifesto é a lista de
referências, e é ela que faz cada tarefa comparar contra os catálogos certos.
A versão anterior reconstruía o manifesto por conta própria, sem essa coluna —
ou seja, refazia a árvore `uniformizado` comparando contra os catálogos
**normais**, e gravava o resultado errado com cara de certo.


### `window_size` / `step` trocados

Trocar `STEP` no `config.sh` sem refazer a árvore produz uma árvore
**misturada sem nenhum sintoma**. Pior: se a árvore inteira estiver no valor
antigo, o teste do "maior da pasta" acha tudo consistente e não sinaliza nada
— todos os arquivos concordam entre si, só que com o parâmetro errado.

**Isso o KaMcEs não pega para você.** O `reparar`, que lia `window_size` e
`step` de cada Parquet e comparava com o `config.sh`, saiu junto com as razões,
e o `refazer` não herdou a conferência: ele compara irmãos entre si, e árvore
inteira no valor antigo é justamente o caso em que os irmãos concordam.

Conferir na mão é curto, porque os dois valores estão gravados em **toda** linha
de dados (`window_size` e `step` são colunas da saída) e o Parquet é colunar —
ler só essas duas não toca o resto do arquivo:

```bash
python3 - <<'FIM'
import collections, glob
import pyarrow.parquet as pq
c = collections.Counter()
for f in glob.glob("/Storage/.../Chr_SP_indexes_parquet/*/*.parquet"):
    t = pq.ParquetFile(f).read_row_group(0, columns=["window_size", "step"])
    c[(t["window_size"][0].as_py(), t["step"][0].as_py())] += 1
for par, n in sorted(c.items()):
    print("w=%-8s step=%-8s %5d arquivo(s)" % (par[0], par[1], n))
FIM
```

Mais de um par na contagem é árvore misturada. E se o `STEP` do `config.sh` não
for o que aparece ali, os arquivos que o `refazer` gravar vão ter uma janela
diferente da dos vizinhos, sem nenhum aviso — ajuste o config **antes** de
submeter, ou apague a árvore e refaça inteira.

### `h_vmem` é obrigatório?

Não. `H_VMEM=""` no `config.sh` faz o KaMcEs não pedir limite nenhum.

Vale entender o que ele é antes de decidir. `h_vmem` vira `RLIMIT_AS`:
**espaço de endereçamento virtual**, não memória residente. numpy, Arrow e
sourmash reservam mapeamentos virtuais grandes que nunca chegam a ser tocados
— um job pode bater no `h_vmem` usando uma fração daquilo de RAM de verdade.
`ArrowMemoryError: malloc of size N failed` tem exatamente essa cara.

O preço de não pedir nada: o SGE perde a única informação que tinha para
espaçar os jobs pelos nós, e quem mata passa a ser o OOM killer do Linux —
`SIGKILL` seco, exit 137, sem traceback nenhum. Com `-tc 20` isso é bem
provável.

Por isso existe o `MEM_FREE`: ele **não limita** o processo, só diz ao
escalonador quanta RAM o job precisa encontrar livre no nó.

```bash
H_VMEM=""          # sem teto de endereçamento
MEM_FREE="24G"     # mas o escalonador ainda espaça os jobs
```

Para ver o que a sua fila aceita:

```bash
qconf -sc | grep -E 'h_vmem|mem_free|h_rss'   # requestable? consumable?
qconf -sq all.q | grep -iE 'h_vmem|h_rt|mem'  # limites e padrões da fila
```

Se `h_vmem` aparecer como `YES` na coluna de consumível, ele é o que a fila usa
para decidir quantos jobs cabem por nó — tirar significa empilhar tarefas.

`H_RT` segue a mesma lógica: com `step=100` os jobs ficam ~10× mais longos, e
um `h_rt` padrão curto da fila mata sem aviso.

### Acrescentando um `k` novo

O `catalogs` pula, **antes de baixar qualquer FASTQ**, cada `(k, scaled)` que já
existe em disco. Se nada falta para uma espécie, ela nem é aberta.

```bash
KS=50 ./kamces catalogs          # só o k novo
./kamces catalogs                # todos; os que já existem são pulados
FORCAR=1 ./kamces catalogs       # refaz tudo
```

> **`KS` é uma string separada por espaço, não um array.** `KS="7 19 31 50"`.
> Com `KS=(7 19 31 50)` o bash expande `$KS` para **apenas o primeiro
> elemento** — todo o pipeline passaria a rodar só com `k=7`, sem erro nenhum.

### Por que o array tem uma tarefa por espécie, e não uma por combinação

Com 4 espécies, 4 valores de `k` e 5 de `scaled` são 80 assinaturas — e o array
tem **4 tarefas**. Não está faltando nada: uma tarefa é uma **espécie**.

O custo dominante aqui é ler os FASTQ pela rede, não montar o esboço. Uma
tarefa por `(espécie, k, scaled)` releria os mesmos gigabytes 20 vezes. Cada
tarefa lê a espécie **uma vez** alimentando todos os `k` ao mesmo tempo.

E os 5 `scaled` não custam 5 esboços. Um sketch com `scaled=N` guarda
exatamente os hashes menores que `MAX_HASH / N`; logo o pedaço de um sketch
`scaled=50` abaixo de `MAX_HASH / 200` **é** o sketch `scaled=200` do mesmo
material — identidade, não aproximação. O KaMcEs monta **um MinHash por `k`**,
no menor `scaled` que aquele `k` precisa, e deriva os demais com
`downsample()` na hora de gravar:

| | sketches vivos por espécie | `add_sequence` por read |
|---|---|---|
| antes | 20 | 20 |
| agora | 4 | 4 |

O log diz qual é qual:

```
INFO [species] officinarum: 4 sketch(es) base na memoria, 16 derivado(s) por
               downsample - k7 em scaled50, k19 em scaled50, ...
INFO [output]  wrote officinarum_19_scaled500.sig with 1583 hashes (derivado de scaled=50)
```

### O que acontece se eu mexer no `config.sh` com um job na fila

Nada — desde esta versão. Vale entender por quê.

O `qsub` passa para o job **caminhos**, não conteúdo: onde está o `config.sh`,
onde está o manifesto, onde está a `lib`. O job lê esses arquivos **quando a
tarefa começa**. Com `-tc 8` num array de 48, as últimas tarefas começam horas
depois — e três coisas davam errado em silêncio:

- editar o `config.sh` no meio faria metade do array rodar com um `KS` e a
  outra metade com outro;
- resubmeter o mesmo estágio **sobrescreve o manifesto** (que tem caminho fixo
  por estágio), e o array anterior passaria a ler as linhas do novo — pegando a
  espécie errada;
- instalar uma versão nova do KaMcEs por cima trocaria o `.job` e o `.py`
  debaixo das tarefas que ainda não começaram.

Agora cada submissão copia config + manifesto + `lib/` + `stages/` para

```
logs/manifests/instantaneos/<estágio>.<data>.<pid>/
```

e o `qsub` aponta para lá. Depois de submeter, **o array é imune**: pode editar
o config, submeter outro estágio e até reinstalar o pacote. O log diz qual
instantâneo cada submissão usou, então dá para reconstruir exatamente o que uma
corrida antiga rodou. Custa ~1 MB por submissão e só os 40 mais recentes ficam.

Uma consequência que vale saber: **um job na fila não pode mais ser
"consertado" editando o config**. Se você mudou de ideia, é `qdel` e submeter
de novo.

### Quando uma espécie demora dias

Uma tarefa por espécie lê os 42 FASTQ de *robustum* **em fila**. Se cada
arquivo leva horas, a espécie leva semanas — e a fila fica com 4 tarefas
enquanto o cluster aceita 8. Reparta as amostras:

```bash
GRUPOS=6 ./kamces catalogs      # 4 espécies x 6 fatias = 24 tarefas
```

Cada fatia leva um terço-ish das amostras (rodízio, para as fatias saírem
parecidas), grava a sua assinatura em `CATALOGS_PARCIAIS`, e um job de merge
encadeado por `-hold_jid` soma tudo. É o modelo `manysketch` + `sourmash sig
merge` de sempre, agora paralelo: união de conjuntos é associativa e a
abundância é uma soma. Verificado — 7 acessos em 3 fatias contra uma passada
única: **zero divergência**, abundâncias inclusive.

Se uma fatia falhar, o merge **não grava** aquela combinação e preserva as
fatias que deram certo: um catálogo pela metade com cara de completo contamina
tudo o que vem depois em silêncio. Re-submeta e rode o merge de novo.

### Espaço em disco e retomada

Cada tarefa segura **um par de FASTQ** enquanto esboça e apaga em seguida, então
o pico do estágio é a soma das tarefas que estiverem baixando ao mesmo tempo.
`stages/tamanhos_acessos.tsv` traz o tamanho real de cada acesso (coluna `Bytes`
do SraRunTable) e o `-tc` é dimensionado a partir dele:

```bash
./kamces catalogs-ms                      # teto padrão de 1000 GB
TETO_DISCO_GB=500 ./kamces catalogs-ms    # metade disso
```

```
   pendentes: 60 acesso(s)
   maior acesso: 82 GB   teto: 1000 GB   folga: 1.3x
   -tc 17: pior caso 971 GB de 1000 GB
```

O cálculo é o **pior caso** — as N maiores rodando juntas — com 30% de folga,
porque o `.gz` do servidor pode não ter exatamente os bytes que o SRA reporta.
Os tamanhos servem só para dimensionar a fila; não entram em nenhuma conta de
k-mer. Além disso, cada tarefa confere o espaço **real** antes de baixar e
espera (até 20 h, de 5 em 5 minutos) em vez de baixar pela metade e morrer.

Para ver onde uma corrida parou, sem submeter nada:

```bash
./kamces catalogs-ms --inventario
```

```
   acessos: 18 completo(s), 0 pela metade, 60 sem nada
   faltam 60 acesso(s); lista em .../catalogs_ms.tsv
```

Ele lê o **disco**, não os logs. O manifesto passa a conter só os acessos que
faltam: acesso completo nem vira tarefa.

### Como sei se um job deu erro

Os `.o` do estágio ficam em `logs/catalogs_ms/`. Três perguntas, três comandos:

```bash
grep -l "ERROR\|KaMcEs:" logs/catalogs_ms/*.o*      # alguma tarefa morreu?
grep -h "INFO \[plano\]" logs/catalogs_ms/*.o* | sort -u   # com que k e scaled cada uma rodou
grep -c "INFO \[saida\]" logs/catalogs_ms/*.o*      # quantas assinaturas saíram
```

A segunda é a que responde "o job pegou o config velho ou o novo": a linha
`[plano]` é impressa a partir dos valores que **aquela tarefa** carregou.

E o principal: o job roda com `set -euo pipefail` e todo erro passa por
`kamces_die`. **Se a tarefa ainda está viva, nenhum erro fatal aconteceu** — o
que pode ter havido é uma tarefa que morreu enquanto as outras seguem, e é isso
que o primeiro comando encontra.

### `./kamces monitorar`: os erros, cada um uma vez

Consulta a fila, acha os logs dos jobs e imprime cada erro **uma vez**, com a
lista das tarefas em que ele aconteceu: `job.tarefa`, `k`, `scaled`, a amostra
e, numa passada de um catálogo (o padrão do sliding), o catálogo.

```bash
./kamces monitorar --refazer        # o último refazer e tudo o que ele submeteu
./kamces monitorar --sliding        # sliding e consolidar na fila
./kamces monitorar --plots          # plots na fila
./kamces monitorar                  # tudo do KaMcEs na fila (= --all)
./kamces monitorar --job 27417      # esse job, na fila ou não
```

```
KaMcEs monitorar: refazer
   na fila:
     27139    kamces_sl_k50sc100       rodando 2 (1,2), esperando 42
     27140    kamces_sl_k50sc100       esperando 45 (hold)
   refazer 27130: submeteu 5 job(s); ja sairam da fila: 27136, 27138

 ERRO  ERROR [unexpected] MemoryError:
   3 tarefa(s)
     27138.1   k=50  sc=100  Chr01_Hap1  officinarum
     27138.2   k=50  sc=100  Chr02_Hap1  officinarum
     27138.3   k=50  sc=100  Chr03_Hap1  officinarum

 ERRO  memory allocation of 34359738368 bytes failed
   2 tarefa(s)  (2 variantes: numeros ou caminhos diferentes)
     27138.4   k=50  sc=100  Chr04_Hap1  officinarum
     27138.5   k=50  sc=100  Chr05_Hap1  officinarum

 SEM MENSAGEM  o log parou sem erro e sem o "fim:" - morta de fora (h_rt, h_vmem, qdel, no caiu)
   1 tarefa(s); so o qacct sabe o motivo:  qacct -j 27138 -t 6
     27138.6   k=50  sc=100  Chr06_Hap1  officinarum

 resumo: 5 com erro (2 tipo(s)), 1 sem mensagem, 7 ok, 2 rodando, 132 esperando
```

- **Uma mensagem por tarefa.** Um mesmo log pode ter o erro de verdade, o
  `Abortado (imagem do núcleo gravada)` do bash e um `Execution halted`: é uma
  morte só. Vale a mais específica, nesta ordem: a mensagem de quem falhou
  (`ERROR [...]`, a última linha de um traceback, o `memory allocation` do
  Rust, o `Erro` do R, disco cheio); o `KaMcEs:` dos `.job`; o sinal visto pelo
  bash; o resto (`No such file`, `Permission denied`). Numa tarefa que chegou
  ao `fim:`, só a primeira classe conta.
- **Tarefas com a mesma mensagem ficam juntas.** "A mesma" ignora números,
  caminhos e o nome da amostra: 60 cromossomos com o mesmo erro são um bloco,
  não 60. Passando de 50 tarefas num erro, `--todas` mostra o resto.
- **Sem mensagem** é a tarefa que parou sem erro no log, sem o `fim:` e já fora
  da fila: morta de fora (`h_rt`, `h_vmem`, `qdel`, nó que caiu). Só o `qacct`
  sabe o motivo, e o comando sai pronto.
- **Job parado em `Eqw`** nunca começou, então não tem log: o motivo vem do
  `qstat -j`.
- **Tarefa reagendada** escreve a nova tentativa no fim do mesmo log. Só a
  última tentativa conta.

**Por que o `--refazer` olha o que já saiu da fila.** Numa corrente de
passadas (um catálogo por vez), quando a passada seguinte está rodando, a que morreu já
terminou e saiu da fila: olhar só a fila perderia justamente ela. A lista de
jobs sai das linhas `job N` do log do próprio refazer. Com `--sliding` e
`--plots` vale só a fila; se não houver nada, ele diz qual foi o último job,
para o `--job`.

**Roda no nó de login, e pode.** É uma consulta ao `qstat` e a leitura dos logs
dos jobs escolhidos, e de cada log só o começo (quem é a tarefa) e o fim (o que
a matou), com `nice` e `ionice`. Num teste com 1.260 logs (um sliding inteiro),
em disco local: 3,5 s e 31 MB de memória. Não chama o `qacct`, que varre a
contabilidade do cluster inteiro. E como job não serviria: a resposta é para o
terminal.

### A via manysketch (`./kamces catalogs-ms`)

O caminho em Python soma k-mer a k-mer pela API do sourmash, e o custo de cada
inserção **cresce com o tamanho do sketch** — o `./kamces bench` mede isso. Em
`scaled=1000` não aparece; em `scaled=50`, com o sketch chegando a dezenas de
milhões de hashes, a corrida vira quadrática:

| fatia | arquivos | reads | tempo estimado |
|---|---|---|---|
| `GRUPOS=12` (2 acessos) | 4 | 52.000.000 | **24 dias** |
| 1 acesso | 2 | 26.000.000 | 6 dias |

Não é falta de paralelismo — é a ferramenta errada para esse `scaled`. O
`manysketch` faz a mesma conta em Rust, multithread, montando o sketch em
bloco:

```bash
./kamces catalogs-ms                 # uma tarefa por acesso
./kamces catalogs-ms --inventario    # só mostra o que falta
```

Para **cada acesso**: baixa os dois mates → `manysketch` com todos os `k` e
`scaled` que faltam numa passada → apaga os FASTQ. No fim, `sourmash sig merge`
por `(k, scaled)`. Três consequências:

- **o pico de disco é um par de FASTQ**, nunca a espécie inteira — era isso que
  estourava o `/Storage` no script antigo, que baixava os 46 antes de esboçar;
- **retomada real**: acesso cujo `.zip` já existe não é rebaixado, e combinação
  já gravada nem começa;
- **a senha nunca aparece em `ps`**: vai para um `.netrc` modo 600 numa pasta
  temporária, removido por `trap` mesmo se o job morrer. Um `wget --password` na
  linha de comando é visível para qualquer usuário do nó.

### Só o `scaled` mais fino é lido do FASTQ

Cada acesso passa pelo `manysketch` **uma vez por `k`**, no menor `scaled` do
config. Os `scaled` grossos saem por `sig downsample` **depois do merge**, uma
vez por `(espécie, k)`.

| | antes | agora |
|---|---|---|
| chamadas de manysketch | 78 × 3 × 4 = 936 | 78 × 3 = **234** |
| zips guardados | 4 por (acesso, k) | **1** por (acesso, k) |
| downsamples | — | 3 por (espécie, k) |

**Por que isso é idêntico, e não aproximado.** O downsample é um filtro pelo
**valor** do hash (guarda os `< MAX/scaled`); o merge é a união com soma de
abundâncias. Filtrar e depois unir dá exatamente o mesmo conjunto que unir e
depois filtrar — a pertinência de um hash ao conjunto grosso não depende de
qual sketch ele veio. Foi conferido hash a hash e abundância a abundância.

`MS_TODOS_SCALED=1` volta ao comportamento antigo, um `manysketch` por
`scaled`, sem derivar nada.

### Re-submeter é seguro (e também conserta zip truncado)

`./kamces catalogs-ms` pula todo acesso cujo zip **existe e abre**. O "e abre"
importa: um `manysketch` interrompido deixa arquivo truncado, que tem bytes,
passava num `[ -s ]` e só estourava lá na frente, no `sig merge`. O
`zips_ok.py` lê o índice no fim de cada zip, e uma re-submissão normal já
refaz o que estiver quebrado.

### O merge confere tudo antes de fundir a primeira combinação

O `catalogs_ms_merge` faz um **pré-voo**: para cada conjunto pedido (`--all`
e cada nível do `--uniformizado`) e todos os `k`, confere que cada acesso da
lista tem o zip fino válido. Se faltar qualquer coisa, ele **não funde nada** e sai dizendo o quê:

```
ERROR [pre-voo] spontaneum: nao vou fundir nada - falta zip:
  spontaneum k=31 scaled=50: 1 de 8 acesso(s) sem zip valido (ex.: SRR32744241)
```

Antes ele fundia metade das combinações e parava no meio, deixando a espécie
pela metade em disco.

### Os zips por acesso não são apagados sozinhos

O merge **mantém** os zips por padrão. `APAGAR_ZIPS=1` pede a limpeza, e ela
vem com trava: o zip por acesso é a única cópia daquele acesso, e desde que o
esboço grava só o `scaled` fino, ele é a fonte de **todos** os `scaled`.

O merge só apaga se **tudo** o que sai daqueles zips estiver em disco:

1. todas as saídas de `--all` da espécie;
2. os **três** níveis uniformizados (padrão, metade e quarto) — mesmo os que a
   corrida não pediu: apagar antes obrigaria a rebaixar FASTQ para o nível que
   faltar.

`APAGAR_ZIPS=sempre` pula as conferências.

### Níveis de profundidade: `--uniformizado padrao,metade,quarto`

O `_uniformizado` de sempre é um nível de três. Os outros dois servem para ver
o efeito da profundidade do catálogo:

| nível | arquivo | alvo |
|---|---|---|
| `padrao` | `{espécie}_uniformizado_{k}_scaled{N}.sig` | o total de *spontaneum* (767,2 Gb) |
| `metade` | `{espécie}_uniformizado_metade_{k}_scaled{N}.sig` | ~1/2 (367,8 Gb) |
| `quarto` | `{espécie}_uniformizado_quarto_{k}_scaled{N}.sig` | ~1/4 (191,8 Gb) |

```bash
./kamces catalogs-ms --uniformizado "metade,quarto" --inventario   # o que vai acontecer
./kamces catalogs-ms --uniformizado "metade,quarto"
./kamces catalogs-ms --uniformizado todos            # = "padrao,metade,quarto"
```

- **Aninhados.** O quarto está dentro da metade, que está dentro do padrão: de
  um nível para o seguinte só **saem** acessos, nenhuma cultivar é trocada por
  outra. Assim a diferença entre os espectros é de profundidade, e não de
  quais cultivares entraram. (Tirar acessos também tira cultivares — de 6 para
  3 e para 2 no *officinarum* —, e isso vale ter em mente ao ler a figura.)
- **O alvo é o que a referência alcança.** Nenhuma combinação dos 8 acessos de
  *spontaneum* chega a 1/2 exato (o mais perto é 95,9%), então a metade dele
  vira o alvo das outras três espécies — o que importa num nível é as quatro
  terem a **mesma** profundidade entre si. No quarto ele bate 100%. Ao fim, as
  quatro ficam a ±1,5% umas das outras em cada nível.
- **Metade e quarto são escolhidos juntos**, entre todos os pares possíveis
  dentro do padrão, minimizando o maior desvio dos dois alvos; o
  desempate é por menos acessos e depois ordem alfabética. Os três níveis são
  calculados sempre e só os pedidos são gravados: pedir o quarto hoje e a
  metade amanhã dá as mesmas listas que pedir os dois juntos.
- *spontaneum* não tem `_uniformizado` no padrão (o normal dele faz esse
  papel), mas **tem** metade e quarto.
- **Sempre do maior para o menor**, não importa a ordem em que vieram.
- **Só baixa o necessário.** Os níveis saem dos zips por acesso; um acesso só
  vai para o download se estiver na seleção de um nível **pedido** cujo
  catálogo falta, e sem o zip fino. Com os zips em disco, é só merge — e aí nem
  a senha é pedida. `--uniformizado` sozinho cuida só dos níveis: um catálogo
  normal que falte não manda baixar nada (`--all` junto faz os dois).

A seleção fica em `logs/manifests/selecao_uniforme.tsv` (nível, espécie,
acesso) e o relatório em `selecao_uniforme.txt`; vai congelada no instantâneo
do merge. `--uniforme` continua valendo, como `--uniformizado padrao`.

### Quando um acesso fica para trás: `./kamces catalogs-ms --reparar`

O `manysketch` pode falhar num acesso e deixar três tipos de sujeira: o zip
que **nunca apareceu**, o de **0 byte** e o **truncado**. Some a isso o
temporário `.{...}.parcial.zip` de uma corrida morta.

```bash
./kamces catalogs-ms --reparar
```

Ele varre, apaga os três tipos de lixo e refaz só o **scaled mais fino** que
faltar — o único que exige reler o FASTQ. Os grossos saem do catálogo fundido,
no `--so-merge`.

**Um bug que isto também corrigiu.** Toda tarefa apagava
`$ZIPS/.${ESPECIE}_*.parcial.zip` ao começar. Com uma tarefa por acesso,
várias tarefas da *mesma espécie* rodam juntas — e esse `rm` apagava o
temporário que a vizinha estava escrevendo. É a explicação mais provável dos
acessos que "deram erro no manysketch" sem motivo visível no log.

### Antes de otimizar, meça

```bash
./kamces bench                  # ~2 min sobre um FASTQ real do servidor
```

Cronometra as três etapas separadamente — rede, descompressão, sketch — e
imprime a taxa do **último quarto contra a do primeiro**. É essa coluna que
decide a estratégia:

- **rede lenta** → o gargalo é o servidor; `GRUPOS` alto é o único remédio.
- **sketch lento e taxa estável** → custo por read; menos `k` por submissão.
- **sketch lento e taxa despencando** → o custo cresce com o tamanho do
  sketch. Aí fatiar não só reparte o trabalho: **reduz o trabalho total**,
  porque cada fatia trabalha num sketch menor.

Medido no cluster (`telura`, sourmash 4.9.4, 200 mil reads):

| etapa | taxa | degradação |
|---|---|---|
| rede + descompressão | 227.023 reads/s | 0,6× |
| 1 sketch k=50 scaled=1000 | 122.223 reads/s | 0,9× |
| 1 sketch k=50 scaled=50 | 14.001 reads/s | **6,0×** |
| 4 sketches scaled=1000 | 47.370 reads/s | 1,0× |
| 4 sketches scaled=50 | 4.334 reads/s | **6,1×** |

A rede é 16× mais rápida que o sketch mais lento: **não é a rede**. E a
degradação de 6× em apenas 200 mil reads, só em `scaled=50`, é a assinatura de
um custo de inserção que cresce com o tamanho do sketch — em `scaled=1000` ela
não existe. Com o custo por read proporcional ao tamanho do sketch, o tempo de
uma fatia vai com o **quadrado** dos reads que ela lê:

| `GRUPOS` | reads por fatia | trabalho total | ondas (`-tc 8`) | tempo relativo |
|---|---|---|---|---|
| 1 | 13.000.000 | 1,00× | 1 | 8,0× |
| 6 | 2.166.666 | 0,17× | 3 | 0,67× |
| 12 | 1.083.333 | 0,08× | 6 | 0,33× |
| 24 | 541.666 | 0,04× | 12 | 0,17× |

Por isso `GRUPOS` alto ganha duas vezes: reparte **e** encolhe.

### Um `k` ou um `scaled` novo: derive antes de baixar

Se já existe o `.sig` **mais fino** de um `(espécie, k)`, todos os `scaled` mais
grossos daquele par saem dele lendo disco — sem rede, sem fila, em segundos:

```bash
./kamces derivar --simular    # o que sairia de graça, o que exige os FASTQ
./kamces derivar              # deriva
```

Rode isso **antes** de qualquer `./kamces catalogs`. O `--simular` separa as
combinações em três listas: as que já existem, as deriváveis e as que
realmente precisam ler os FASTQ porque não há nenhum sketch mais fino daquele
`k`.

E para essa terceira lista ele imprime o **plano mínimo de streaming**: por
`k`, só o `scaled` mais fino precisa passar pelos FASTQ. Saindo de um catálogo
com `k` 7/19/31 × `scaled` 200/500/1000 e pedindo 4 `k` × 5 `scaled`:

```
plano minimo: 4 submissao(oes), 1 sketch por tarefa (o resto deriva depois):
  KS=7 SCALEDS=50 ./kamces catalogs    # 4 especie(s): ...
  KS=19 SCALEDS=50 ./kamces catalogs   # 4 especie(s): ...
  KS=31 SCALEDS=50 ./kamces catalogs   # 4 especie(s): ...
  KS=50 SCALEDS=50 ./kamces catalogs   # 4 especie(s): ...
  ./kamces derivar                     # os scaled grossos, sem rede

  (28 das 44 combinacoes acima saem do derivar depois dessas 4 submissoes)
```

44 combinações a streamar viram 16, em quatro submissões que seguram **um**
sketch cada.

Corolário prático: quando for acrescentar um `scaled` **mais fino** que todos
os que você tem, stream **só ele**, e derive o resto:

```bash
KS=50 SCALEDS=50 ./kamces catalogs   # um k, um scaled: 1 sketch na memória
./kamces derivar                     # 100, 200, 500, 1000 saem de graça
```

Um `k` por submissão em vez de quatro divide a memória por quatro, e é ela que
mata o job em `scaled` fino.

### Isto é metodologicamente igual ao manysketch?

Sim, e nos dois pontos em que dá para duvidar.

**Paired-end e pooling.** O `manysketch` lê um CSV `name,read1,read2`: cada
linha vira uma assinatura que junta os dois mates, e depois um `sig merge` une
os acessos da espécie. O KaMcEs joga todos os FASTQ da espécie — 4 espécies,
78 acessos únicos, **156 arquivos** contando os dois mates — no mesmo MinHash,
de uma passada. É o mesmo objeto: união de hashes com soma de abundâncias.
Rodei os dois caminhos sobre os mesmos arquivos, nas 20 combinações de
`k` × `scaled`: **hashes e abundâncias idênticos em 20 de 20**, e independente
da ordem dos arquivos. Isto é o que o `sourmash sketch dna --merge <nome>` faz
por definição — "produce signatures for all input files and combine them into
one signature".

Uma diferença real, e é a favor do KaMcEs: a lista de *officinarum* traz
`SRR32743801` **duas vezes**. O KaMcEs pula a repetição e diz no log; um CSV de
`manysketch` com a linha duplicada contaria as abundâncias daquele acesso em
dobro.

**Um sketch por `k` em vez de um por `(k, scaled)`.** Isto também é sourmash
padrão, não invenção. Um `sourmash sketch dna` com vários `-p` já constrói
todos os sketches numa passada só, e a documentação interna diz, com todas as
letras, que dá para "sketch the original data set at a high resolution
(e.g. scaled=100) and then downsample it later (to e.g. scaled=1000), and get
the same result as if you'd sketched the data set at scaled=1000". É a mesma
propriedade que o `sliding.py` do KaMcEs já usa quando normaliza referências
para um `scaled` comum, e que o próprio sourmash usa sozinho: "sourmash will
automatically use the larger of two scaled values when comparing two sketches
with different scaled values".

**Não acredite em mim — confira nos seus dados.** Você já tem `scaled`
200/500/1000 esboçados direto. Então:

```bash
./kamces derivar --validar
```

deriva o 500 e o 1000 a partir do 200 que você já tem e compara **hash a hash**
com os arquivos que o sourmash esboçou lendo os FASTQ. Não baixa nada, roda em
segundos, e sai com código 1 se algum par divergir.

### Se ainda assim você quiser cada assinatura de uma passada própria

```bash
SEM_DERIVAR=1 ./kamces catalogs
```

Um MinHash por `(k, scaled)`, zero downsample. O resultado é o mesmo (também
verificado); o custo é a memória: 20 sketches vivos por tarefa em vez de 4.
Como foi memória que derrubou o seu job, use isto **junto** com uma submissão
por `k` e por `scaled`:

```bash
KS=31 SCALEDS=100 SEM_DERIVAR=1 ./kamces catalogs
```

Aí `--sem-derivar` não custa nada — com um `k` e um `scaled` os dois modos são
literalmente o mesmo cálculo.

### O que cada estratégia custa

| estratégia | passadas na rede | sketches por tarefa |
|---|---|---|
| tudo de uma vez (4 `k` × 5 `scaled`) | 1 | 4 (ou 20 com `SEM_DERIVAR`) |
| um `k` por submissão, todos os `scaled` | 4 | 1 (ou 5) |
| um `k` e um `scaled` por submissão | 20 | **1** |

São 156 FASTQ por passada completa. Rede e memória trocam uma pela outra — não
existe canto onde as duas sejam baratas.

### Quanto cada `scaled` compra

Simulação com janela de 10 kb, acerto da contenção contra a espécie verdadeira:

| scaled | hashes/janela | acerto | empate | tamanho do sketch |
|---|---|---|---|---|
| 1000 | 10 | 55,5% | 32,7% | 1× |
| 500 | 20 | 69,6% | 17,4% | 2× |
| 200 | 50 | 82,8% | 6,8% | 5× |
| 100 | 100 | 89,7% | 3,0% | 10× |
| 50 | 200 | 93,3% | 1,5% | 20× |

O grosso do ganho está entre 500 e 100. De 100 para 50 são 3,6 pontos por
**o dobro** de memória — se o `scaled=50` insistir em morrer, pare em 100 sem
culpa.

### Os FASTQ não vão para o disco

O `catalogs.py` abre a URL, descomprime o corpo da resposta **em memória** e
consome read a read; cada read some assim que entra nos sketches. Não existe
`wget`, não existe pasta temporária, o pico de disco é **zero**. (O
`legacy/final_catalog_scaled.sh` baixava tudo para `<espécie>_tmp/` e só
apagava no fim — era dali que vinha o estouro de espaço.)

`FASTQ_CACHE` no `config.sh` existe só para quem **já** tem os arquivos
baixados e quer reaproveitá-los; vazio, o modo é streaming puro.

#### Quando a conexão cai no meio

Um gzip não pode ser lido do meio: o descompressor tem estado. Mas esse estado
está **no nosso processo, intacto** — o que morreu foi só o cano. Então o
leitor conta quantos bytes **comprimidos** já entraram no descompressor e pede
ao servidor, com `Range: bytes=N-`, exatamente os bytes seguintes. Eles entram
no mesmo objeto `zlib` e o fluxo continua no byte exato: **nenhum read perdido,
nenhum repetido**, e nada de recomeçar um FASTQ de 8 milhões de reads do zero.

```
INFO [retry]  A1_1: stream caiu aos 40000 bytes comprimidos (EOFError: ...);
              retomando por Range (2/3)
INFO [stream] A1_1: processed 2000 reads (2 reconexao(oes) por Range)
```

```bash
TENTATIVAS_FASTQ=4 ESPERA_FASTQ=15 ./kamces catalogs   # padrão
SEM_ESTAGIO=1 ./kamces catalogs                        # menos memória
```

Se o servidor ignorar o `Range` e responder 200, isso é detectado e vira
`RetomadaImpossivel` — nunca dados errados em silêncio. Nesse caso o arquivo é
reiniciado a partir de um sketch temporário próprio, que é para isso que ele
existe; `SEM_ESTAGIO=1` dispensa esse sketch (economiza a memória de um
arquivo) e aborta em vez de reiniciar.

Testado contra um servidor HTTP que derruba a conexão de propósito: quedas em
todos os arquivos, com e sem estágio, 20 assinaturas, **zero divergência**
contra a leitura sem quedas.

> **`EOFError` não herda de `OSError`.** A primeira versão deste retry
> capturava `(PipelineError, OSError)` e deixava passar exatamente o erro que
> acontece na prática — `Compressed file ended before the end-of-stream marker
> was reached` — derrubando o job inteiro. Hoje existe uma tupla `QUEDAS` com
> `EOFError`, `zlib.error`, `http.client.HTTPException` e `OSError`.

### Saturação: quando não há o que decidir

Uma margem mediana de **exatamente 0,00%** sobre milhares de faixas não é
ruído — ruído daria um número pequeno mas positivo. É a contenção batendo no
teto 1,0 para duas espécies **ao mesmo tempo**.

Duas espécies congenéricas de *Saccharum* compartilham a maior parte dos
k-mers. Os ~50 hashes de uma janela de 10 kb costumam estar todos presentes em
mais de um catálogo. Quando isso acontece não existe vencedora, e **nenhum
tratamento estatístico posterior inventa uma**: a média de 1,0 com 1,0 continua
1,0. Somar mais janelas por faixa conserta ruído, não saturação.

Medido nos dados de teste, a fração de janelas em que a contenção bate no teto
em mais de uma espécie ao mesmo tempo:

```
  k / scaled        no teto  2+ teto   empate   gap med   gap p90
  k=19  sc=200         86.3%    85.4%    85.4%    0.0000    0.0203
  k=31  sc=200         48.7%    45.1%    45.1%    0.0060    0.0546
```

`2+ teto` alto = o `k` é pequeno demais para essas espécies.

### `./kamces pintura` — quem ganha em cada janela

A contenção satura. Quase toda janela fica entre 0,9 e 1,0 com quase toda
espécie, e em `k=7` fica em 1,0 com **todas** — um catálogo de espécie contém
praticamente todos os 4⁷ = 16.384 7-mers possíveis. O gráfico de valor gasta o
eixo inteiro para mostrar que ele não varia, e espreme o sinal — que é a
*diferença* entre espécies — nos últimos 10% do eixo.

A pintura descarta o valor absoluto de propósito: **cada janela recebe a cor
da espécie com o maior valor do índice**. Uma figura por índice, com uma
trilha por `k × scaled`, todas no mesmo eixo x — um bloco aparece alinhado nas
trilhas em que ele existe.

```bash
./kamces pintura                               # os quatro índices, todos os cromossomos
./kamces pintura --sample Chr01_Hap1           # só um, para ver como ficou
./kamces pintura --metricas contencao,jaccard  # só esses índices
./kamces pintura --normal                      # com os catálogos completos
./kamces pintura --scaleds 500                 # só as trilhas de scaled = 500
./kamces pintura --modo faixa                  # a pintura anterior (abaixo)
```

Saem `Chr01_Hap1_w10000_d100_pintura_contencao.png`, `…_jaccard.png`,
`…_cosine.png` e `…_bray_curtis.png`, em `PINTURA_DIR/<conjunto>/` (padrão
`$DATA/pintura`; antes de out/2026 ficavam na pasta `pintura/` dos gráficos) — a
janela (`--w`/`--d`, padrão o config) no nome. `max_containment`
também é aceito. A distância não entra: distância = 1 − índice, então a
espécie de **menor** distância é a de maior índice, e a pintura sairia
idêntica — o `./kamces` recusa o nome antes de submeter.

O `--scaleds` escolhe quais `scaled` viram trilha, como no `plots` (ver [Só
alguns `scaled`](#só-alguns-scaled)); vale nos dois modos.

#### Mais janelas que pixels

Com passo de 100 pb, um cromossomo de 100 Mb tem um milhão de janelas, e a
trilha tem 3.000 colunas: cada coluna cobre ~300 janelas. Desenhar uma por uma
deixaria o dispositivo gráfico misturar as cores — vermelho com verde vira
marrom, uma cor que não é espécie nenhuma. Então cada coluna **empilha** as
vencedoras das janelas que caem nela, na proporção em que aparecem: onde todas
concordam, a coluna sai de uma cor só; onde discordam, vê-se quanto.

- **Cinza** = empate exato no maior valor. Não há vencedora, e escolher uma
  seria inventar. Em `k` pequeno a contenção bate em 1,0 para várias espécies
  ao mesmo tempo e a trilha fica cinza: esse é o resultado ("este `k` não
  separa as espécies").
- **Em branco** = janela sem nenhum hash (trecho de N no FASTA).

#### O índice cru favorece o catálogo mais completo

A contenção medida é (completude do catálogo) × (contenção verdadeira): a
espécie com mais acessos sequenciados leva vantagem no cromossomo inteiro.
Barberi tem 26 acessos e spontaneum 8; simulando com essas profundidades, o
maior valor da contenção crua pinta spontaneum em 0% de um cromossomo em que
ele é 23%. Para comparar com a profundidade igualada, pinte com os catálogos
uniformizados (`--uniform`). A correção pela linha de base continua na pintura
por faixa.

#### O número que diz se é biologia ou ruído

O log de cada tarefa traz, por índice e por trilha, a composição e a
**concordância entre janelas vizinhas** (o formato; os números são
ilustrativos):

```
[Chr01_Hap1] contencao   k=31  sc=500   barberi 12.0% | officinarum 51.3% | robustum 9.1% | spontaneum 18.4% | empate 9.2% | sem dado 0.1% | vizinhas a 10 kb iguais 71.0% (acaso 34.8%) HA ESTRUTURA
```

Janelas vizinhas de verdade se sobrepõem 99% (passo de 100 pb, janela de
10 kb) e concordam por construção; por isso a conta compara janelas a **uma
largura** de distância, as primeiras sem sobreposição. Ancestralidade vem em
blocos, então numa pintura verdadeira elas concordam quase sempre. O acaso é a
soma dos quadrados das proporções — a chance de duas janelas sorteadas terem a
mesma vencedora. Perto do acaso, a pintura é ruído com cara de biologia.

Decidir janela a janela tem um custo conhecido: em `scaled=500` uma janela de
10 kb carrega ~20 hashes, e a contenção tem resolução de 5%. Uma diferença
real de 4 pontos entre espécies fica abaixo do ruído de uma janela isolada
(tabela abaixo). Nesses `scaled`, a pintura por janela sai salpicada, e a por
faixa — que soma antes de decidir — separa o que ela não separa.

#### A pintura por faixa (`--modo faixa`)

A pintura anterior continua disponível. Ela soma as janelas de cada uma de
1.500 faixas **antes** de decidir, e mostra lado a lado a decisão crua e a
corrigida pela linha de base. Pinta uma métrica por vez:

```bash
./kamces pintura --modo faixa                      # contenção
./kamces pintura --modo faixa --metricas jaccard
```

Sai `Chr01_Hap1_pintura.png`, na mesma pasta.

##### Somar a faixa antes de decidir

Uma janela de 10 kb em `scaled=500` carrega ~20 hashes. A contenção é uma
fração sobre 20, então a **resolução do estimador é 5%** — e uma diferença real
de 4 pontos entre espécies fica *abaixo do ruído de uma janela isolada*.

| | janelas decididas a 1% de margem |
|---|---|
| `scaled=200` | 78% |
| `scaled=500` | 38% |
| `scaled=1000` | 12% |

Decidir por janela e depois votar não funciona: com um piso de 60% de janelas
decididas, a faixa inteira vira cinza — e some justamente o cromossomo de
controle mais limpo, onde o sinal é real mas discreto.

Somando as janelas da faixa **antes** de decidir, a mesma simulação recupera a
margem verdadeira (4%) e acerta a espécie em 100% das faixas, nos três `scaled`.

##### Confiança é transparência, não corte

A cor está sempre lá; a margem sobre a 2ª colocada controla o quanto ela é
firme — cheia a partir de 2 pontos percentuais (`MARGEM_FORTE`), pálida abaixo
disso. Cinza fica só para empate exato. Uma linha inteira cinza continua sendo
o resultado "este `k` não separa as espécies".

O log de cada tarefa dá os números para calibrar:

```
[Chr09_Hap7] k=31  sc=500   margem mediana  4.02% (p90  6.11%) | concordancia  71% | cinza  0.3%
```

`KAMCES_MARGEM_FORTE`, `KAMCES_BASE_Q` e `KAMCES_BINS` ajustam sem editar o script.

Cada arquivo é reduzido às ~1.500 faixas antes de o próximo ser aberto: ler os
nove de uma vez seriam ~9 milhões de linhas na memória para produzir 13 mil.

### `./kamces pre-rolling-mode` — a vencedora de cada janela, em CSV

O `.parquet` do sliding tem uma linha por janela × catálogo (quatro por
janela). O `pre-rolling-mode` faz uma cópia reduzida dele, com **uma linha por
janela** e a espécie de **maior contenção** naquela janela — a entrada da moda
móvel (rolling mode), que olha a sequência de vencedoras ao longo do
cromossomo.

```bash
./kamces pre-rolling-mode --normalizados --genomas valid_AP85 --w 1mb --d 1kb
./kamces pre-rolling-mode ... --ks 19 --scaleds 500       # só esses k e scaled
./kamces pre-rolling-mode ... --sample AP85_AP85-441_Chr1A
./kamces pre-rolling-mode ... --local                     # aqui, sem fila (segundos)
```

Os eixos (`--normalizados`, `--genomas` etc.), a janela (`--w`/`--d`) e o
`--sample` são os mesmos do `plots` e da `pintura`. Sai um CSV por `.parquet`,
com o mesmo nome:

```
PRE_ROLLING_DIR/valid_normalizado/AP85_AP85-441_Chr1A/AP85_AP85-441_Chr1A_k19_sc500_w1000000_d1000.csv
```

| coluna | o que é |
|---|---|
| `record_id` | o registro do FASTA (cabeçalho) |
| `window_size` | tamanho da janela (pb) |
| `step` | salto entre janelas (pb) |
| `ksize` | valor de k |
| `scaled` | valor do scaled (o `common_scaled` do Parquet) |
| `start`, `end` | início e fim da janela (`start_1based`, `end_1based`) |
| `window_containment_in_reference` | a contenção da vencedora (o máximo da janela) |
| `species` | a espécie vencedora, pela raiz do nome do catálogo (`barberi_normalizado` → `barberi`) |

As regras da vencedora são **as da pintura**, para a análise bater com a
figura:

- **`empate`**: duas ou mais espécies com exatamente o mesmo valor máximo.
  Escolher uma seria inventar. Em k pequeno é comum: 2,8% das janelas do AP85
  Chr1A em k=19 (janela de 1 Mb), 1,1% em k=31 e 0,5% em k=50.
- **`NA`**: janela sem nenhum hash (um trecho de N). A contenção vai como está
  no Parquet (0). O `read.csv` do R e o pandas leem o `NA` como faltante.

As linhas saem na ordem dos registros no Parquet e, dentro de cada um, pelo
início da janela. Uma janela sem a linha de algum catálogo (Parquet truncado
ou duplicado) faz o arquivo ser **recusado** — os outros da pasta seguem, e a
tarefa termina com erro para o `monitorar` mostrar. O CSV é escrito num
temporário e renomeado no fim: um CSV pela metade nunca fica com o nome final.

`PRE_ROLLING_DIR` (padrão `$DATA/pre_rolling_mode`) fica **fora** das árvores
do sliding de propósito: lá, o `./kamces limpar` apaga todo CSV que tenha o
`.parquet` ao lado.

#### `--so-of-sp`: só officinarum e spontaneum disputam cada janela

```bash
./kamces pre-rolling-mode --repetitivos --w 1mb --d 1kb --so-of-sp
```

Só os catálogos de *S. officinarum* e *S. spontaneum* entram na escolha da
vencedora; os de *S. robustum* e *S. barberi* ficam de fora da janela inteira
(não vencem, não empatam e não tornam a janela `NA`). A contenção do CSV é a
maior entre as duas; `empate` quando as duas são iguais, `NA` sem hash. Os CSV
têm as mesmas colunas e vão para uma árvore própria,
`PRE_ROLLING_DIR/<conjunto>_of_sp/`; os de quatro espécies continuam onde
estão. Um Parquet sem catálogo de uma das duas é recusado. A pintura desses
CSV, sem suavizar, é a `pintura --modo vencedora --so-of-sp` (abaixo).

### `./kamces rolling-mode` — a moda móvel das vencedoras

Uma janela de 1 Mb, sozinha, é ruidosa: no AP85 Chr1A, que é *S. spontaneum*
puro, 15% das janelas de `k=19` saem barberi. A moda móvel junta `w` janelas
vizinhas da tabela do `pre-rolling-mode` e dá à janela maior a espécie **mais
votada** entre elas. Com vários `w` de uma vez, dá para ver a partir de que
largura os blocos param de mudar.

```bash
./kamces rolling-mode --normalizados --genomas valid_AP85 --w "1 5 11 51 101"
./kamces rolling-mode ... --porcentagem --w "5 10 20 30 50"   # w em % das janelas de cada registro
./kamces rolling-mode ... --sem-passo --w "5 10 20"          # blocos lado a lado, sem sobreposição
./kamces rolling-mode ... --ks 19 --scaleds 500               # só esses k e scaled
./kamces rolling-mode ... --sample AP85_AP85-441_Chr1A
./kamces rolling-mode ... --local                             # aqui, sem fila (segundos)
```

- **O `--w` daqui é a largura da moda**, em janelas da tabela (linhas do CSV),
  e é **ímpar**. Não é a janela do sliding: todas as janelas do sliding que o
  `pre-rolling-mode` tiver feito entram, cada uma na sua subpasta.
- **`--porcentagem`**: o `--w` passa a ser a porcentagem das janelas **de cada
  registro** (1 a 100). O `w` usado é o ímpar mais próximo de p% de n (no meio
  do caminho, o menor) e nunca passa de n. Registros de tamanhos diferentes
  ficam com `w` diferentes — no Np-X Chr01, 5% dá 4.305, 4.563, 5.109 e 5.129
  janelas nos quatro registros —, por isso o `w` usado vai numa coluna.
- **O passo padrão é `d = 1`**: uma janela maior começando em cada janela da
  tabela, enquanto couberem `w` — janelas maiores vizinhas **se sobrepõem**,
  dividindo `w − 1` janelas. A primeira começa na primeira janela e a última
  termina na última, então nenhum trecho do cromossomo fica sem pintura. A
  outra opção é `--sem-passo` (abaixo); um `--d` é recusado.
- A moda anda **dentro de cada registro** do FASTA: nunca junta o fim de um
  haplótipo com o começo do outro. Um registro com menos de `w` janelas não
  gera linha (só acontece com `w` em janelas; com `--porcentagem` sempre cabe).

Quem vota e quem vence:

- votam as janelas com espécie; **`empate` e `NA` não votam**;
- vence a espécie com mais votos;
- **empate na moda**: o `w` ímpar só impede empate quando há dois rótulos — com
  quatro espécies, `[A, A, B, B, C]` empata. Vale a espécie da **janela do
  centro** (o `w` ímpar garante que ela existe), se ela estiver entre as
  empatadas; se não estiver, `empate`;
- nenhum voto: `empate` se houver janela empatada no trecho, `NA` se todas
  forem sem hash.

Com essas regras, `w = 1` devolve a tabela de entrada: conferido no AP85 Chr1A
(113.474 janelas) e no Np-X Chr01 (382.140), sem uma diferença.

Sai um CSV por `w`, numa subpasta com a janela do sliding:

```
ROLLING_DIR/valid_normalizado/AP85_AP85-441_Chr1A/w1000000_d1000/AP85_AP85-441_Chr1A_k19_sc500_rolling_mode_w5_d1.csv
ROLLING_DIR/valid_normalizado/AP85_AP85-441_Chr1A/w1000000_d1000/AP85_AP85-441_Chr1A_k19_sc500_rolling_mode_w5pct_d1.csv
```

O nome é o do CSV de entrada sem o `_w{W}_d{D}` do sliding (que foi para a
subpasta) e com `_rolling_mode_w{w}_d1`; com `--porcentagem`, `_w{p}pct_d1`.

| coluna | o que é |
|---|---|
| `window_id` | `record_id_start_end` da janela maior |
| `record_id` | o registro do FASTA |
| `ksize`, `scaled` | como na entrada |
| `w` | a largura usada, em janelas (com `--porcentagem`, a calculada para o registro) |
| `d` | o passo, em janelas: 1 |
| `start`, `end` | início da primeira janela e fim da última que a janela maior junta (pb) |
| `species` | a espécie da moda, `empate` ou `NA` |
| `vote_fraction` | a fração dos votos que foi para a mais votada (`NA` se ninguém votou) |
| `prop_spontaneum`, `prop_officinarum`, `prop_robustum`, `prop_barberi` | a fração dos votos do trecho que foi para cada espécie (desde 24/11) |

**As proporções** têm o mesmo denominador do `vote_fraction`: só as janelas que
votaram (`empate` e `NA` ficam fora), então as quatro somam 1; ficam `NA` quando
ninguém votou. Exemplo com w = 5: spontaneum, spontaneum, officinarum, empate,
NA → `prop_spontaneum` 0,67, `prop_officinarum` 0,33, as outras 0. A ordem é
spontaneum e officinarum primeiro (as duas que a pintura usa) e depois as outras
do `SPECIES`. A `species` e o `vote_fraction` continuam como antes.

`ROLLING_DIR` tem padrão `$DATA/rolling_mode`, fora das árvores do sliding pelo
mesmo motivo do `PRE_ROLLING_DIR`. Cada CSV é escrito num temporário e
renomeado no fim; um CSV de entrada com erro (colunas faltando, um registro em
dois trechos, janelas fora de ordem) é recusado, os outros seguem, e a tarefa
termina com erro. O log diz, por largura, a composição e a mediana dos votos da
vencedora:

```
INFO [sp_Chr01_npXsp_k19_sc500_w1000000_d1000.csv] w=5% (w usado: 4305, 4563, 5109, 5129): 363,038 janelas maiores; barberi 32.5%, spontaneum 67.5%, empate 0.0%; votos da vencedora (mediana) 67% -> ...
```

Os números do teste (`k=19`, `sc=500`, janela do sliding de 1 Mb com passo de
1 kb):

| `w` | AP85 Chr1A (*S. spontaneum*) | Np-X Chr01 (quatro registros) |
|---|---|---|
| 1 (a entrada) | spontaneum 82,2% · barberi 15,1% · empate 2,8% | spontaneum 56,2% · barberi 40,7% · robustum 0,4% · empate 2,7% |
| 5% | spontaneum 100% | spontaneum 67,5% · barberi 32,5% |
| 10% | spontaneum 100% | spontaneum 70,7% · barberi 29,3% |
| 20% | spontaneum 100% | spontaneum 83,8% · barberi 16,2% |
| 30% | spontaneum 100% | spontaneum 94,2% · barberi 5,8% |
| 50% | spontaneum 100% | spontaneum 100% |

No AP85 o ruído some já em 5%, com a vencedora levando 84% dos votos
(mediana). No Np-X os blocos de barberi encolhem com o `w` e somem em 50% — o
que a moda faz por construção (abaixo): em 50%, um bloco precisa de um quarto
do registro para aparecer.

#### Sem passo (`--sem-passo`): blocos lado a lado

Em vez de andar de uma em uma, a tabela de cada registro é cortada em **blocos
de `w` janelas**, lado a lado, sem sobreposição (`d = w`): cada janela da
tabela entra em um bloco só, e o bloco fica com a espécie mais votada entre as
suas janelas (as mesmas regras de voto). O preço: a fronteira entre duas
espécies só pode cair num corte, a cada `w` janelas.

Quase nunca o número de janelas é múltiplo de `w`. O que sobra no fim (o
resto):

- com **menos de w/2** janelas, entra no último bloco — um pedacinho de 2
  janelas na ponta sairia com uma cor de ruído;
- com **w/2 ou mais**, vira um bloco próprio. Com `--porcentagem` o `w` é
  arredondado para ímpar, e o resto costuma ser quase um bloco inteiro: juntá-lo
  dobraria o último bloco em metade dos registros (no Np-X a 10%, o CM039580.1
  ficaria com um último bloco de 20.511 janelas), e a 50% alguns registros
  virariam um bloco só.

Assim todo bloco tem de w/2 a 1,5w janelas: no Np-X Chr01, 5% dá 20 blocos por
registro, 10% dá 10, 20% dá 5, 30% dá 3 (o resto de um terço entra no último) e
50% dá duas metades. O `d` vai no nome — `…_rolling_mode_w5_d5.csv`,
`…_rolling_mode_w5pct_d5pct.csv` — e nas colunas: `w` é quantas janelas o bloco
junta (o último pode ter mais ou menos) e `d` é o `w` do registro. A pintura
desenha as figuras sem passo separadas das de `d = 1`.

Note que o sem passo tira a sobreposição das **janelas maiores**; as janelas
do sliding continuam se sobrepondo entre si (no exemplo, janelas de 1 Mb
andando de 1 kb em 1 kb — o `--w 1mb --d 1kb` do sliding).

#### O que o `w` faz com um bloco

Num caso limpo — duas espécies, sem ruído, um bloco de A no meio de B — a
conta é exata: a janela maior sai A **exatamente quando a janela do centro
dela está no bloco**, se o bloco tiver pelo menos (w+1)/2 janelas; um bloco
menor não ganha janela maior nenhuma. A moda não borra nem desloca a
fronteira: o `w` decide o **menor bloco que sobrevive**, metade da janela
maior. Conferido em 20.000 casos sorteados (`w`, tamanho e posição do bloco).
Com ruído e quatro espécies a fronteira oscila algumas janelas, e é isso que
comparar vários `w` mostra.

Nas pontas, as primeiras e as últimas (w−1)/2 janelas não são centro de
nenhuma janela maior: no CSV, uma fronteira a menos de (w−1)/2 janelas da ponta
não aparece. (Na pintura de `d = 1`, cada ponto mostra a proporção das janelas
maiores que passam por ele — ver a pintura da moda, abaixo.)

### `./kamces pintura --modo moda` — as larguras lado a lado, no chromDraw

```bash
./kamces pintura --modo moda --normalizados --genomas valid_AP85
./kamces pintura --modo moda ... --sample AP85_AP85-441_Chr1A
./kamces pintura --modo moda ... --w 1mb --d 1kb     # só essa janela do sliding
./kamces pintura --modo moda ... --scaleds 500
./kamces pintura --modo moda ... --centromeros genoma.fa_centromere_range.txt   # o centrômero do CentIER
./kamces pintura --modo moda ... --telomeros tidk_telomeric_repeat_windows.tsv  # o telômero do tidk
```

Quem desenha é o **chromDraw** (Janecka e Lysak; Bioconductor), o pacote dos
cariótipos lineares coloridos: cada largura da moda vira um "cromossomo" de pé,
com as pontas pretas, e um **eixo y em Mb** ao lado mostra a posição. Uma figura por
cromossomo × registro × `k` × `scaled` × janela do sliding, com **uma barra por
largura da moda**, até 5 por figura (mais larguras viram mais figuras: `_2`,
`_3`, …). As larguras em janelas vêm antes das em %, cada grupo em ordem
crescente; embaixo de cada barra vão o `w` em janelas e o tamanho da janela
maior (`5.673 janelas · 6,7 Mb`). As figuras de `d = 1` e as de sem passo saem
separadas (`…_pintura_moda.svg` e `…_pintura_moda_sem_passo.svg`).

- Aqui `--w`/`--d` são a **janela do sliding** (pb), como nos outros modos —
  não a largura da moda. Sem eles, entram todas as janelas do sliding que o
  `rolling-mode` tiver feito, uma figura para cada.
- `--metricas` não vale: a moda é da contenção (a vencedora do
  `pre-rolling-mode`).
- **Quem recebe cada janela maior** (desde 24/11): a **maior entre
  `prop_spontaneum` e `prop_officinarum`** do rolling-mode. O robustum e o
  barberi não pintam: um trecho com 50% robustum, 30% spontaneum e 20%
  officinarum vai para o spontaneum. As duas iguais (inclusive as duas em zero,
  quando só robustum ou barberi votaram) = `empate`, cinza; ninguém votou =
  branco (ou cinza, se havia janela empatada). CSV do rolling-mode de antes de
  24/11, sem as colunas `prop_`, é recusado: rode o `rolling-mode` de novo.
- As cores são as da pintura; cinza = `empate`, branco = `NA` (trecho sem hash).
- Sai `AP85_AP85-441_Chr1A_k19_sc500_w1000000_d1000_pintura_moda.svg` em
  `PINTURA_DIR/<conjunto>/`. Quando o FASTA tem mais de um registro, o registro
  entra no nome: `sp_Chr01_npXsp_CM039579.1_k19_sc500_w1000000_d1000_pintura_moda.svg`.
- **SVG** abre no navegador e entra no Word e no PowerPoint. O **PNG** sai junto
  se o pacote `rsvg` estiver no `R_ENV_DIR` (é opcional).

#### `--modo vencedora`: a vencedora de cada janela, sem suavizar

```bash
./kamces pintura --modo vencedora --repetitivos --w 1mb --d 1kb --so-of-sp
```

Pinta os CSV do **pre-rolling-mode** direto, sem passar pelo rolling-mode: sem
moda e sem a divisão pela proporção. Cada janela do sliding é um ponto no seu
centro e **pinta o próprio passo**, do meio do caminho até o centro da janela
anterior ao meio do caminho até o da seguinte (centro ± d/2). A primeira vai até
0 e a última até o fim da última janela; vizinhas da mesma cor viram um bloco
só. Cinza = `empate`, branco = `NA`.

- Uma figura por registro × k × scaled × janela do sliding, com uma barra:
  `…_k50_sc500_w1000000_d1000_pintura_vencedora.svg`.
- Com `--so-of-sp`, lê `PRE_ROLLING_DIR/<conjunto>_of_sp/` e grava em
  `PINTURA_DIR/<conjunto>_of_sp/`, e o rodapé diz que só as duas disputaram.
  Sem ele, lê os CSV de quatro espécies.
- O centrômero (CentIER), o telômero (tidk), o eixo em Mb e a legenda são os
  da moda; `--w`/`--d` escolhem a janela do sliding (sem eles, todas).
- Com passo de 1 kb, a barra pode ter dezenas de milhares de blocos, e o
  chromDraw ordena os blocos em tempo quadrático (~13 s com 20 mil, ~5 min com
  100 mil por barra).

#### Instalar o chromDraw (uma vez)

O pacote fica no `R_ENV_DIR`, como o ggplot2. Ele compila C++ e traz o
GenomicRanges junto (uns minutos), num nó com o módulo do R carregado:

```bash
Rscript -e 'install.packages("BiocManager", lib = "<R_ENV_DIR>", repos = "https://cloud.r-project.org")'
Rscript -e '.libPaths("<R_ENV_DIR>"); BiocManager::install("chromDraw", lib = "<R_ENV_DIR>", update = FALSE)'
```

Sem ele, a tarefa termina com erro e a mensagem repete esses dois comandos.

#### Com passo (`d = 1`): cada ponto dividido pela proporção

Com `d = 1`, as janelas maiores se sobrepõem, e cada ponto da barra é coberto
por várias delas. O ponto é **dividido na largura da barra pela proporção das
espécies** entre as janelas maiores que passam por ele: 60% spontaneum e 40%
officinarum = 60% da largura roxa e 40% verde, na ordem da legenda, da esquerda
para a direita. Um bloco limpo sai com uma cor só, e a **transição vira uma
diagonal** do tamanho da janela maior — fica claro onde ela está e quão longa
ela é. Com janelas do sliding de 1 Mb, a diagonal tem pelo menos 1 Mb, mesmo
com `w = 1`, porque a própria janela de 1 Mb anda de 1 kb em 1 kb.

- **Só as espécies entram na proporção**, como no voto da moda: `empate` e `NA`
  ficam de fora. Um ponto sem nenhuma espécie fica cinza se alguma janela maior
  nele é `empate`, e branco se todas são `NA`.
- **Nada é agrupado.** A proporção é a de cada passo do sliding; entre dois
  passos a divisão é ligada por uma reta, e só saem do desenho os pontos que
  caem exatamente nessa reta (o desenho não muda). Conferido: a divisão bate
  com a contagem direta das janelas maiores em 8.445 trechos de composição dos
  CSV de teste.
- A divisão é desenhada no SVG, **dentro da barra que o chromDraw desenhou**: o
  chromDraw só pinta blocos de cor sólida, e um bloco por tom seria centenas de
  milhares de blocos por barra.

#### Sem passo: os blocos

Sem passo, os blocos não se sobrepõem, e o próprio chromDraw pinta cada um no
seu trecho, do centro da sua primeira janela do sliding (menos meio passo) ao
centro da última (mais meio passo). A barra vai de 0 ao fim da última janela do
registro, e as pontas levam a cor do primeiro e do último bloco.

#### O acabamento

- O chromDraw contorna **cada bloco** de preto. Com `w` pequeno são centenas
  de blocos, e as linhas viravam listras pretas que escondiam o dado. Ficam as
  pontas pretas, o contorno de cada barra e os nomes; sai só a linha entre
  blocos vizinhos, que é redundante (blocos vizinhos têm cores diferentes).
- O chromDraw não desenha título, legenda nem eixo: eles entram no SVG depois.
  O eixo y marca a posição em Mb (a cada 10 Mb num cromossomo de ~100 Mb).
- **Tudo é desenhado, sem agrupar.** O preço é o tempo e o tamanho: o chromDraw
  ordena os blocos em tempo quadrático (medido aqui: 5 mil blocos por barra,
  ~3 s por figura de 5 barras; 20 mil, ~1 min; 100 mil, ~30 min), e um SVG com
  centenas de milhares de vértices passa de 50 MB. Os CSV são lidos em fluxo:
  5 barras de 1 milhão de linhas cabem em ~600 MB.

O log de cada tarefa repete, por barra, a composição e a mediana dos votos da
vencedora, e quantos blocos (sem passo) ou trechos de composição e vértices
(d = 1) foram desenhados.

#### O centrômero do CentIER (`--centromeros`)

```bash
./kamces pintura --modo moda ... --centromeros /caminho/genoma.fa_centromere_range.txt
./kamces pintura --modo moda ... --centromeros "{pasta_fasta}/Centier/{cromossomo}/*_centromere_range.txt"
./kamces pintura --modo moda ...                    # usa o CENTROMEROS do config.sh
./kamces pintura --modo moda ... --centromeros ""   # sem centrômero nesta execução
```

O intervalo que o [CentIER](https://github.com/simon19891216/CentIER) achou
vira um **colchete fino à direita de cada barra**, do início ao fim do
intervalo, **fora da barra** (a ~4 unidades da borda): a pintura da
ancestralidade não é coberta em ponto nenhum. A legenda ganha o item
"centrômero (CentIER)" e o rodapé, uma frase com o intervalo em Mb e o nome do
arquivo. Vale para as figuras de `d = 1` e para as sem passo. (O estilo foi
escolhido entre quatro — colchete, faixa atrás das barras, triângulos, traço
no eixo; a constrição do próprio chromDraw ficou de fora porque abre um vão
fixo num ponto e empurra tudo que está abaixo, e o eixo em Mb deixaria de
valer abaixo do centrômero.)

- **O arquivo** é o `<genoma>_centromere_range.txt` que o CentIER grava em
  `CentIER_final_results/`: sem cabeçalho, uma linha por intervalo,
  `cromossomo<TAB>início<TAB>fim`, em pb. O README do CentIER não documenta o
  formato; ele está no `centIER.py`, que grava assim. Linhas vazias ou com `#`
  são puladas, e colunas a mais, ignoradas.
- **O nome do cromossomo tem que ser o `record_id` dos CSV.** O CentIER pede
  IDs no formato `>Chr1`; se o FASTA foi renomeado para rodar o CentIER, os
  nomes não batem. Registro sem linha no arquivo fica sem marca, com um aviso
  no log da tarefa.
- **Todas as linhas** de um registro viram colchete: com `--mul_cents`, o
  CentIER pode dar mais de um intervalo por cromossomo.
- Um intervalo que passa do fim da barra (o fim da última janela do sliding) é
  cortado nele, com aviso; um que começa depois do fim fica sem marca, com
  aviso. Início e fim contados de 0 ou de 1 não mudam nada nessa escala.
- **Só o intervalo.** O núcleo de satélite (`_monomer_in_centromere.txt`, em
  posições relativas ao início do intervalo) fica de fora.
- O arquivo é lido **antes da fila**, pelo mesmo código da tarefa
  (`pintura_chromdraw.py --conferir`): uma linha torta (duas colunas, um
  número com ponto) para tudo com o número da linha, e o `./kamces` mostra
  quantos intervalos e quais cromossomos achou — confira se os nomes são os
  dos seus registros.
- **O padrão é o `CENTROMEROS` do `config.sh`** (vazio = sem marca); o
  `--centromeros` passa por cima. Vale só para a `--modo moda`: pedido no
  comando de outro modo é erro, e o do `config.sh` não entra nos outros modos.
- **Um arquivo por cromossomo.** Quando o CentIER rodou um cromossomo por
  vez, numa subpasta cada, o caminho leva marcadores que o `./kamces` troca,
  cromossomo a cromossomo, a partir do FASTA dele (achado nas pastas do
  config: `GENOME_DIR`, `GENOME_VALID_DIRS`, `GENOME_AP85_DIR`):

  | no caminho | vira | exemplos |
  |---|---|---|
  | `{cromossomo}` | o nome do FASTA, sem a extensão e **sem** o rótulo da validação | `Chr01_Hap1`, `Chr01_of`, `Chr01_npXsp`, `AP85-441_Chr1A` |
  | `{pasta_fasta}` | a pasta do FASTA | `$DATA/samples/chr_SP`, `$DATA/samples/chr_valid` |
  | `*` | o arquivo que casar (um só; mais de um é erro) | `Chr01_of.fa_centromere_range.txt` |

  Com o `{pasta_fasta}`, **uma linha serve para o principal e para a
  validação**, porque as duas pastas têm o mesmo arranjo
  (`Centier/<cromossomo>/` e `tidk/<cromossomo>/`):

  ```bash
  CENTROMEROS="{pasta_fasta}/Centier/{cromossomo}/*_centromere_range.txt"
  TELOMEROS="{pasta_fasta}/tidk/{cromossomo}/{cromossomo}_telomeric_repeat_windows.tsv"
  ```

  **O `*` é por causa da extensão:** o CentIER põe o nome do FASTA **inteiro**
  no nome dos arquivos (`prefix = os.path.basename(fasta)` no `centIER.py`):
  de `AP85-441_Chr1A.fasta` sai `AP85-441_Chr1A.fasta_centromere_range.txt`, e
  de `Chr01_of.fa`, `Chr01_of.fa_centromere_range.txt`. O `*` casa os dois.
  Cromossomo sem arquivo fica sem marca, com aviso no log; pasta de
  cromossomo sem FASTA nas pastas do config (um nome antigo, como o
  `AP85_AP85-441.part_Chr1A`) também. Antes da fila, o `./kamces` lê o
  arquivo de cada cromossomo da rodada e diz quantos achou, quais faltam e
  quais não têm FASTA; se nenhum foi achado, é erro quando o caminho veio do
  `--centromeros`, e só aviso quando veio do `config.sh`.
- **Um arquivo só é de um genoma.** Sem `{cromossomo}` nem `{pasta_fasta}`, se
  a mesma rodada pinta dois genomas com nomes de cromossomo repetidos, o
  colchete de um iria para o outro: pinte um genoma por vez (`--genomas ...`)
  ou use os marcadores. O `./kamces` avisa quando a rodada tem mais de um
  genoma.

#### O telômero do tidk (`--telomeros`)

```bash
./kamces pintura --modo moda ... --telomeros "{pasta_fasta}/tidk/{cromossomo}/{cromossomo}_telomeric_repeat_windows.tsv"
./kamces pintura --modo moda ...                  # usa o TELOMEROS do config.sh
./kamces pintura --modo moda ... --telomeros ""   # sem telômero nesta execução
```

A saída do [`tidk search`](https://github.com/tolkit/telomeric-identifier)
vira um **triângulo preto à esquerda de cada barra**, apontando para ela, em
**cada janela com 100 ou mais repetições** (`TELOMEROS_MIN` no `config.sh`),
somando as duas fitas (`TTTAGGG` + `CCCTAAA`): nas pontas, o telômero; no
meio, uma repetição telomérica interna (ITS). Fora da barra (a ponta do
triângulo a ~4 unidades da borda), como o colchete do centrômero, do outro
lado. As pontas pretas do chromDraw continuam só desenho. A legenda ganha
"repetição telomérica (tidk, ≥ 100 por janela de 10 kb)" na segunda linha,
junto do centrômero, e o rodapé explica o triângulo; num registro sem nenhuma
janela acima do corte, o rodapé diz isso.

- **`tidk search --string TTTAGGG` é a função certa** quando a repetição é
  conhecida: `TTTAGGG` é o telômero das plantas (o "tipo Arabidopsis"), o das
  gramíneas; o T2T do sorgo usou o mesmo motivo. O `tidk find` faz a mesma
  conta com a repetição do banco do tidk para um clado (`--clade`), e o `tidk
  explore` serve para achar uma repetição desconhecida.
- **O arquivo** é o `<--output>_telomeric_repeat_windows.tsv` que o tidk grava
  na pasta do `--dir`: `id`, `window`, `forward_repeat_number`,
  `reverse_repeat_number`, `telomeric_repeat`. O `window` é o **fim** da
  janela (de 10 kb, o padrão); a última janela termina no fim do registro.
  `forward` conta `TTTAGGG`, `reverse` conta o complemento reverso,
  `CCCTAAA`: num cromossomo montado, o telômero do início aparece como
  `CCCTAAA` e o do fim como `TTTAGGG` — por isso a conta soma as duas.
- **O nome no `id` tem que ser o `record_id` dos CSV**, como no CentIER;
  registro sem linha fica sem marca, com aviso. `{cromossomo}`,
  `{pasta_fasta}` e `*` no caminho funcionam igual aos do `CENTROMEROS`.
- O corte vale por janela: com janelas de 10 kb, uma janela toda telomérica
  tem umas 1.400 repetições, e 100 são ~700 pb de repetição. Janelas vizinhas
  acima do corte fazem triângulos que se sobrepõem (um bloco de 10 kb tem 0,1
  unidade de altura num cromossomo de 100 Mb).

### `./kamces signal` e `./kamces rupture` — onde a ancestralidade muda

A moda móvel suaviza as vencedoras; aqui o caminho é outro: procurar os
**pontos de troca** de um sinal contínuo. O sinal é a diferença das contenções
de cada janela, `diff = contenção(spontaneum) − contenção(officinarum)`: acima
de zero, a janela puxa para *S. spontaneum*; abaixo, para *S. officinarum*.
Por enquanto só a diferença (escolha do Yuri, 14/12); outros sinais podem
entrar como colunas novas.

```bash
./kamces setup --venv-sourmash ruptures     # uma vez (o modo de instalação de sempre)
./kamces signal  --repetitivos --ks 50 --scaleds 500 --w 1mb --d 1kb
./kamces rupture --repetitivos --ks 50 --scaleds 500 --pen "1 2 5 10 20" --min-seg 2mb
```

**As pastas.** Tudo em `RUPTURAS_DIR` (padrão `$DATA/rupturas`, no
`lib/common.sh`). A primeira rodada do `signal` ou do `rupture` confere se as
pastas existem e cria as que faltam, com um `LEIAME.txt`; as seguintes dizem
"ja existiam". Nada ali é apagado pelo `kamces`.

```
rupturas/
├── LEIAME.txt
├── sinal/<conjunto>/<cromossomo>/    …_p<passo>_sinal.tsv
├── pontos/<conjunto>/<cromossomo>/   …_rupturas.tsv
├── calibracao/                       a ancestralidade conhecida (R570) e as métricas por beta
└── figuras/
```

**O sinal (`stages/sinal.py`).** Lê os Parquet do `sliding` (os mesmos eixos,
`--w/--d`, `--ks`, `--scaleds` e `--sample` do `pre-rolling-mode`). Com passo
de 1 kb, as janelas de 1 Mb vizinhas dividem 99,9% da sequência: o sinal
seria quase constante de uma janela para a outra e o ruído, correlacionado.
Por isso o sinal usa só janelas **sem sobreposição**: uma a cada `w` pb
(`--passo-sinal` muda isso; tem de ser múltiplo do passo do `sliding`).
Colunas: `record_id, window_size, step, ksize, scaled, start, end,
cont_officinarum, cont_spontaneum, diff, window_hash_count`. Janela sem hash:
NA. O Parquet tem de ter um catálogo de cada uma das duas espécies, senão é
recusado.

**Os segmentos (`stages/ruptura.py`).** Para cada registro do FASTA:

1. tira as janelas NA;
2. divide o `diff` pelo ruído, σ = 1,4826 · MAD(Δdiff)/√2 (o MAD das
   diferenças entre janelas vizinhas não enxerga os degraus, só o ruído);
3. procura a segmentação ótima com custo L2 (`KernelCPD` com núcleo linear,
   a busca exata do Pelt em C) e penalidade `pen = beta · ln n`, para cada
   beta do `--pen` (`beta = 2` é o BIC). Com o sinal em unidades de ruído, o
   mesmo beta vale para cromossomos e *k* diferentes;
4. `--min-seg` (pb) é o menor segmento; no mínimo 2 janelas do sinal.

Saída, uma linha por segmento e por beta: `record_id, beta, pen, n_trocas,
segmento, start, end, n_janelas, media_officinarum, media_spontaneum,
media_diff, rotulo`. O rótulo é o sinal da média do `diff` (spontaneum,
officinarum ou empate). Os limites entre segmentos ficam no meio do caminho
entre os centros das duas janelas vizinhas, então os segmentos cobrem o
registro sem sobrepor.

**A calibração.** O beta não se escolhe no olho: na R570, cuja ancestralidade
é conhecida, roda-se uma grade de beta e compara-se cada segmentação com a
verdade (pontos de troca achados dentro de uma tolerância, pb rotulados
certo); nos genomas puros da validação o certo é zero trocas. O beta escolhido
ali é o que vai para a SP80-3280. A pasta `calibracao/` é para isso.

### Desenhando só uma métrica

Cada entrada do `metrics_map` é um PNG de 8400×3600 px. **Desde out/2026 o
padrão são os 4 índices brutos** — contenção, jaccard, cosseno e bray-curtis,
na escala normal: 4 por cromossomo, em vez das 14 de antes. As distâncias
(`jaccard_dist`, `cosine_dist`, `bray_curtis_dist` = 1 − índice) e a escala
log2 continuam lá, mas só saem quando pedidas pelo nome:

```bash
./kamces plots                                             # os 4 índices, escala normal
./kamces plots --so-contencao                              # contenção, escala normal
./kamces plots --metricas contencao,jaccard                # só esses índices (normal)
./kamces plots --metricas contencao --escalas normal,log2  # contenção nas duas escalas
./kamces plots --escalas log2                              # os 4 índices em log2
./kamces plots --metricas jaccard_dist,cosine_dist         # só essas distâncias (normal)
./kamces plots --sample Chr01_Hap1                         # só um cromossomo
./kamces plots --sample 3                                  # os 3 primeiros
./kamces plots --ks "19 31"                                # só esses k (linhas da grade)
./kamces plots --scaleds 500                               # só esse scaled (colunas da grade)
```

O `--sample` e o `--metricas` são independentes e combinam: `--sample 1
--metricas contencao` gera **uma** imagem, que é o jeito mais barato de ver se
a figura ficou como você quer antes de soltar as 105.

#### Só alguns `k`

Sem `--ks`, o `plots.R` lê **todos** os `.parquet` da pasta do cromossomo —
inclusive os de um `k` que ainda não terminou, que entram na grade como
painéis faltando ou pela metade. O `--ks` escolhe quais linhas da grade
(`ksize ~ common_scaled`) entram:

```bash
./kamces plots --ks "19 31"                                # ou --ks 19,31
./kamces plots --ks "19 31" --sample 1 --so-contencao      # uma imagem, para conferir
```

O filtro é pelo **nome** do arquivo (`<cromossomo>_k<k>_sc<scaled>_w<w>_d<d>.parquet`),
antes de abrir qualquer coisa, e aceita só números. As pastas `.parts` de um
`k` que ficou de fora não disparam o aviso de partes não consolidadas — elas
não fazem parte deste gráfico. O log de cada tarefa diz o que passou:

```
[Chr09_Hap7] KAMCES_KS=19,31: 8 de 12 arquivo(s) entram na grade
```

O zip de saída tem o mesmo nome de sempre (`<cromossomo>.zip`): quando o `k`
que faltava terminar, um `./kamces plots` sem `--ks` o substitui pela grade
completa.

#### Só alguns `scaled`

O `--scaleds` faz o mesmo com as **colunas** da grade (`common_scaled`). É o
par do `SCALEDS=500 ./kamces sliding ...`: sem ele, os `.parquet` de outro
`scaled` que já estavam na pasta do cromossomo, da mesma janela, entram na
grade junto.

```bash
./kamces plots --scaleds 500                               # ou --scaleds "200 500", 200,500
./kamces plots --ks "19 31" --scaleds 500                  # os dois filtros juntos
./kamces pintura --scaleds 500                             # na pintura, as trilhas
```

O `SCALEDS` do ambiente **não** filtra o `plots`: ele diz o que o sliding
calcula, e o config sempre o define. Para o gráfico, é o `--scaleds`. As
regras são as do `--ks`: pelo nome do arquivo, antes de abrir qualquer coisa;
só números; as `.parts` de um `scaled` que ficou de fora não disparam o aviso;
e o zip (e o PNG da pintura) tem o nome de sempre. No log:

```
[Chr09_Hap7] KAMCES_SCALEDS=500: 3 de 12 arquivo(s) entram na grade
```

Nome errado não passa em silêncio — o script lista as métricas válidas lidas do
próprio `metrics_map`, e não de uma lista escrita à mão que envelheceria junto:

```
KAMCES_METRICAS: metrica(s) desconhecida(s): containment
  validas: contencao, jaccard, cosine, bray_curtis, jaccard_dist,
           cosine_dist, bray_curtis_dist
```

O log de cada tarefa diz o que sobrou do filtro:

```
[Chr09_Hap7] filtro: 1 imagem(ns) de 10 (contencao/normal)
```

### A linha de tendência: `--linha`, `--suavizar`, `--sem-banda`

Por padrão cada espécie vira uma **mediana móvel de 1 Mb**, com a **banda
p25–p75** das janelas no mesmo trecho — sem a nuvem de pontos.

```bash
./kamces plots                          # mediana móvel de 1 Mb + banda
./kamces plots --suavizar 200kb         # mais detalhe (aceita 500, 500kb, 1mb)
./kamces plots --sem-banda              # só as linhas
./kamces plots --linha faixa            # o gráfico anterior: nuvem + mediana por faixa
./kamces plots --linha pontos           # só a nuvem
```

**Como é calculada.** Numa grade de centros espaçados de 1/5 da largura, cada
centro junta as janelas com início a menos de meia largura dele e tira p25,
mediana e p75 (o `quantile` tipo 7 do R). É uma janela deslizante sobre as
janelas: cada trecho se sobrepõe 80% ao vizinho. A mediana segura degraus — a
troca de um bloco de ancestralidade para outro continua um degrau, não vira
rampa — e não é puxada por um punhado de janelas extremas.

**Por que 1 Mb.** O painel tem ~2.600 px para um cromossomo de ~115 Mb: cada
pixel já cobre ~40 kb. Com 50 kb a mediana mudava de valor a cada pixel, e a
linha saía tão serrilhada quanto a mediana por faixa anterior (1.200 faixas,
~100 kb cada). Com 1 Mb ela anda devagar o bastante para mostrar blocos de
vários Mb; um bloco só some se for menor que ~500 kb. Para olhar detalhe,
`--suavizar 200kb`.

**A banda** mostra onde está a metade central das janelas. As quatro bandas
se sobrepõem — as espécies medem valores parecidos —, então ela vai bem clara
(`ALPHA_BANDA <- 0.12`, no topo do `plots.R`); a leitura principal é a linha.

**Janela sem hash** (trecho de N) mede 0 com todas as espécies: é falta de
dado, não similaridade zero. A mediana móvel deixa essas de fora, e um centro
com menos de 5 janelas vira buraco — a linha e a banda quebram ali, em vez de
ligar as margens com uma reta.

**Saturação.** Onde mais da metade das janelas bate no teto 1,0, a mediana
fica em 1,0. É o mesmo limite da contenção que a pintura contorna.

O que você trocou entra no nome do PNG e do zip, para um modo não sobrescrever
o outro:

| opções | zip |
|---|---|
| (padrão) | `Chr01_Hap1.zip` |
| `--suavizar 200kb` | `Chr01_Hap1_movel200kb.zip` |
| `--sem-banda` | `Chr01_Hap1_sem-banda.zip` |
| `--linha faixa` | `Chr01_Hap1_faixa.zip` |
| `--linha pontos` | `Chr01_Hap1_pontos.zip` |

### Contenção

Jaccard, Sørensen, Bray-Curtis e cosseno comparam a janela (dezenas de hashes)
com o catálogo de uma espécie (dezenas de milhões) como se os dois fossem
comparáveis em tamanho. A união vira praticamente o catálogo inteiro, todas as
similaridades desabam para perto de zero, e o que resta de diferença entre
espécies responde mais ao tamanho de cada catálogo do que à ancestralidade.

```
window_containment_in_reference = |janela ∩ catálogo| / |janela|
```

O tamanho do catálogo sai do denominador. É a medida certa quando os dois lados
são assimétricos — e ela **sempre esteve** nas saídas do sliding, é uma das 35
colunas.

Onde ela aparece agora:

- **`plots.R`** desenha contenção **antes** das demais métricas;
- **`pintura.R`** pinta cada janela com a espécie de maior contenção (e dos outros índices).

> **Mexer nas métricas do `sliding.py` muda o esquema da saída.** Arquivos
> gerados antes e depois não convivem na mesma pasta: o `open_dataset` do R lê
> a árvore como um dataset único e reprova colunas divergentes. Depois de
> alterar, refaça **todo** o sliding.

### Empate técnico

Primeiro e segundo colocados separados por menos que a precisão do `float64`.
Não é "quase empate" — é empate.

O caso comum não é sutil: janela sem nenhum hash amostrado recebe métrica zero
para **todas** as espécies (o sliding escreve `"writing zero metrics"` de
propósito, para a linha não sumir). As quatro ficam iguais em zero.

O `np.argmax` não sabe disso — diante de um empate ele devolve sempre a
primeira coluna. Contar isso como vitória daria à espécie que por acaso está na
primeira posição da ordem de referência um monte de vitórias inexistentes. Num
cromossomo com muitas janelas vazias, isso decidiria o resultado inteiro.

Então **janela empatada não vota**: sai da contagem, e a fração é calculada
sobre `janelas_decididas`. O total aparece em separado:

```
     officinarum     99.97%  (5.998 janelas)   mediana 0.590838
     barberi          0.00%  (0 janelas)       mediana 0.270979
     (40.00% de EMPATE TECNICO, fora da contagem de vitorias)
```

Uma fração alta de empates é informação, não erro: significa que naquele `k` e
`scaled` a maior parte das janelas não tem hash suficiente para decidir nada —
normalmente `scaled` alto demais para uma janela de 10 kb.

### O ponto cego do teste de linhas

Se as 12 combinações de um cromossomo truncarem juntas, o maior irmão também
está truncado e tudo parece consistente. Não há no KaMcEs uma conferência
contra o FASTA — contar as janelas de verdade custa reler o cromossomo inteiro,
e isso é o próprio sliding. O que existe é o relatório de janelas por
cromossomo, e é nele que o caso aparece:

```
INFO [janelas] por cromossomo: Chr01_Copy14=1043210, Chr01_Hap1=1122004, ...
```

Um cromossomo com um número muito fora da linha dos vizinhos é o sintoma. Nesse
caso, apague a pasta dele e deixe o `refazer` tratar tudo como `AUSENTE`.

Para refazer só uma categoria:

```bash
./kamces refazer --estados VAZIO              # só os que ficaram no cabeçalho
./kamces refazer --estados 'VAZIO AUSENTE'    # duas categorias, entre aspas
```

Para restringir a **quais cromossomos** entram, use o `--sample`, que é o mesmo
dos outros estágios:

```bash
./kamces refazer --sample Chr01_Hap1          # só esse cromossomo
./kamces refazer --sample Chr01,Chr02         # esses dois
```

### Quase tudo aparece como `AUSENTE`?

Então a pasta conferida não é a que tem os arquivos. Com quatro árvores isso
tem duas causas comuns: o `INDEXES_DIR` do `config.sh` mudou depois da corrida,
ou você está olhando o eixo errado — `--uniform` confere
`{INDEXES_DIR}_uniformizado`, e uma árvore que nunca rodou é *pulada*, não
reportada como `AUSENTE` (é para isso que serve o filtro de árvores existentes,
duas subseções acima).

O log da submissão diz, antes de qualquer `qsub`, exatamente qual pasta cada
combinação vai conferir. Vale ler essas quatro linhas quando o número vem
estranho.

Um CSV do sliding com exatamente **679 bytes** é o caso `VAZIO` clássico: o
cabeçalho de 35 colunas tem 677 caracteres, mais `\r\n`. O script escreve e dá
flush no cabeçalho assim que abre o arquivo, antes da primeira janela — então
esse tamanho significa que o job foi morto logo no começo, tipicamente por
`h_vmem` ou `h_rt`. Vale abrir o `.e` daquelas tarefas antes de só re-submeter,
senão elas morrem de novo pelo mesmo motivo.

O job de sliding detecta sozinho que a saída existe e entra em modo retomada,
então um `VAZIO` é preenchido do início sem você precisar apagá-lo antes.


## Uma nota sobre tipos de coluna

`window_id` é uma **string** — `Chr01_Copy14_1_10000`, montada como
`{record_id}_{start}_{end}`. Havia duas listas de tipos no pacote (uma no
`parquetio.py`, para o sliding; outra no `ratios.py`) e elas divergiram: a
segunda declarava `window_id` como inteiro, e o Arrow recusava na hora de
escrever:

```
ArrowInvalid: Could not convert 'Chr01_Copy14_1_10000' with type str:
tried to convert to int64
```

Agora existe **uma** classificação, no `parquetio.py` — e com o `ratios.py`
fora, o sliding é o único estágio que escreve Parquet, então não há segunda
lista para divergir de novo.

Junto vinha um problema mais sério: quando a escrita falhava, o `close()` ainda
promovia o arquivo temporário para o nome final — deixando um Parquet **sem
rodapé** na árvore, com cara de pronto. Corrigido: só promove quando a escrita
termina inteira. E o erro de tipo agora diz qual coluna, qual valor e qual tipo
foi declarado, em vez do traceback do Arrow.


## Um `.csv` dentro da árvore de Parquet

```
Invalid: Could not open Parquet input source '.../Chr01_Hap10_k19_sc500.csv':
Parquet magic bytes not found in footer.
```

Duas falhas minhas, encadeadas.

A primeira: o `refazer` escolhia a extensão do destino como `exts[0]`, e essa
lista começava em `.csv`. Então uma combinação `AUSENTE` era regerada **como
CSV dentro da árvore de Parquet**. Agora `.parquet` vem primeiro.

A segunda, mais séria: o `plots.R` apontava o `open_dataset()` para a **pasta**.
O Arrow então tenta ler tudo que houver ali, inclusive um arquivo perdido de
outro formato. Agora ele lista explicitamente os `.parquet`, avisa no log o que
está ignorando, e dá uma mensagem clara se não houver nenhum.

### Consertando o que já ficou torto

Os arquivos gravados como CSV na árvore de Parquet **têm dados** — não jogue
fora sem regerar. Para o `refazer` de hoje um `.csv` não é destino possível:
ele procura o `.parquet` de cada combinação, não acha, e classifica como
`AUSENTE` — que é o tratamento certo, porque o que falta é mesmo o Parquet.

```bash
./kamces refazer --varrer     # confira: devem aparecer como AUSENTE
./kamces refazer              # regera, agora em .parquet
```

Depois que os `.parquet` correspondentes existirem, remova os CSVs com:

```bash
./kamces limpar             # só lista
./kamces limpar --apagar    # apaga
```

A trava é o ponto todo: **um CSV só é apagado quando o `.parquet` de mesmo nome
existe e tem linhas.** Os que ainda não têm substituto ficam onde estão, e ele
diz quais são. Um `find -delete` cru apagaria também os que ainda não foram
regerados — e esses CSVs têm dados de verdade.

## Filtro de abundância (`./kamces filtrar`)

Corta os k-mers de baixa abundância dos catálogos — erro de sequenciamento
aparece 1 ou 2 vezes. Fica só o k-mer com abundância **≥** o corte, e o corte
depende do tipo:

| tipo | corte |
|---|---|
| **completo** e **normalizado** (o padrão do `filtrar`) | **calculado** antes de filtrar, para cada catálogo e `k` |
| uniformizado, metade e quarto | o `FILTRO_MIN` da espécie, como antes |

```
corte = teto(0,30 × Ck)          (FILTRO_FRACAO_CK, padrão 0,30)
Ck    = o 1º máximo depois do erro do espectro (o ● das figuras do hist)
```

O Ck sai da tabela do hist do **menor scaled** que existir
(`hist_kmers_{catálogo}_{k}_scaled{N}.tsv`, do `./kamces hist --tabela`), com o
mesmo detector que marca o ● nas figuras, na mesma curva (abundância ×
k-mers distintos). Num catálogo fundido de várias acessões, esse é o pico
"privado", na profundidade de **uma** acessão. O corte de um catálogo e `k`
vale para todos os scaled: o k-mer que fica no scaled 500 também fica no 50, e
os esboços continuam aninhados. O teto é a tradução exata de "abundância ≥ 30%
de Ck" para abundância inteira (Ck = 20 dá corte 6; Ck = 21, corte 7).

```bash
./kamces hist --tabela --niveis completo,normalizado --scaleds 50   # antes: as tabelas
./kamces filtrar --so-calcular                     # só calcula, mostra e grava os cortes
./kamces filtrar                                   # o completo e o normalizado (o padrão)
./kamces filtrar --catalogos "uniformizado,metade,quarto"   # esses, pelo FILTRO_MIN
./kamces filtrar --sample officinarum_filtrado_31_scaled100.sig   # só esse arquivo
./kamces filtrar --sample 2                        # os 2 primeiros que faltam
FORCAR=1 ./kamces filtrar                          # refaz todos
```

**Os cortes vão para o `config.sh`**, num bloco que o `filtrar` escreve no fim
do arquivo e reescreve a cada cálculo (fundindo com os de outros catálogos e
`k`). O resto do arquivo não é tocado:

```
# >>> FILTRO_CK - escrito pelo ./kamces filtrar; nao edite entre as marcas
#   catalogo                   k  scaled      Ck  fracao  corte  calculado
#   officinarum               19      50      21    0.30      7  2026-10-10
#   officinarum_normalizado   19      50      16    0.30      5  2026-10-10
FILTRO_CK="officinarum_19=7 officinarum_normalizado_19=5 ..."
# <<< FILTRO_CK
```

Catálogo sem a tabela do hist, ou cujo espectro não tem 1º máximo depois do
erro, fica sem filtrar — o comando diz qual, e mostra o `hist --tabela` que
falta.

**Cada filtrado guarda o corte com que foi feito**
(`catalogs/filtrados_cortes/{filtrado}.corte`, gravado pela tarefa só depois do
`.sig`). No corte calculado, rodar de novo pula o que já está certo e **refaz**
o filtrado quando o corte mudou (a tabela mudou, ou a fração), quando não há
registro do corte (filtrado de antes desta versão, feito com o `FILTRO_MIN`) ou
quando a origem é mais nova que ele (catálogo refeito); o comando diz quantos
de cada. No `FILTRO_MIN`, como sempre, o filtrado que existe é pulado.

O `--sample` aceita o nome do filtrado **ou** o da origem
(`officinarum_31_scaled100.sig`), com ou sem caminho e `.sig`, vários
separados por vírgula. Para cada nome ele diz o que vai acontecer: filtrar, já
existe com o corte de agora (`FORCAR=1` refaz) ou a origem não existe. Um nome
que não casa com nenhum catálogo de `KS` × `SCALEDS` é erro — quase sempre um
`k` ou `scaled` fora do config (`KS="50" SCALEDS="100" ./kamces filtrar --sample ...`).

A saída ganha `_filtrado` **no nome do catálogo**, antes do `_{k}`, e fica ao
lado da origem:

```
officinarum_uniformizado_metade_31_scaled100.sig
officinarum_uniformizado_metade_filtrado_31_scaled100.sig
```

Assim ela continua no padrão `{nome}_{k}_scaled{N}.sig`: o `hist` lê
(`--niveis metade --catalogos filtrado`), e o sliding também poderia usar como
referência (`officinarum_filtrado`).

- **É o `sourmash sig filter -m N`.** A abundância de um hash no FracMinHash é a
  contagem exata do k-mer (o esboço escolhe pelo valor do hash, não pela
  contagem), então filtrar o catálogo dá o mesmo que filtrar os k-mers antes
  de esboçar.
- **Em fluxo.** O `sig filter` carregaria o catálogo inteiro (6 a 7 vezes o
  `.sig` em RAM). O `stages/sigfluxo.py` lê as duas listas do arquivo aos
  pedaços, grava as filtradas e recalcula o `md5sum` como o sourmash faz. A
  memória fica em ~100 MB, de qualquer tamanho; 10 milhões de hashes em ~7 s.
- **Conferido contra o sourmash de verdade.** Cada tarefa começa esboçando uma
  assinatura de teste com o sourmash instalado, filtra com o `sig filter` e com
  este filtro, e exige hashes, abundâncias, nome e md5 **idênticos**. Se não
  baterem, a tarefa morre sem escrever nada.
- Uma tarefa por arquivo (espécie × tipo × k × scaled), até `MAX_JOBS` ao mesmo
  tempo (`FILTRO_TC` muda).
- *spontaneum*, a referência de profundidade, não tem `_uniformizado`: o
  normal dele faz esse papel. Como os dois papéis têm cortes diferentes, saem
  em arquivos diferentes:

  | papel | arquivo | corte |
  |---|---|---|
  | completo | `spontaneum_filtrado_{k}_scaled{N}.sig` | calculado |
  | uniformizado | `spontaneum_uniformizado_filtrado_{k}_scaled{N}.sig` | `FILTRO_MIN` |

  O `spontaneum_filtrado` de antes desta versão era o do papel de uniformizado
  (`FILTRO_MIN`). Na primeira rodada, o `filtrar` o **renomeia** para
  `spontaneum_uniformizado_filtrado` antes de fazer o completo — nada é refeito,
  e o uniformizado, os exclusivos dele e o hist continuam iguais.
- Os normalizados entram por ligação (ver [Catálogos
  normalizados](#catálogos-normalizados---normalizados)), e o filtrado deles é
  um arquivo de verdade: `officinarum_normalizado_filtrado_{k}_scaled{N}.sig`.
- O `--corte` do hist desenha o corte de cada catálogo e `k`: o `FILTRO_CK` no
  completo e no normalizado, e o `FILTRO_MIN` nos uniformizados.

Como o corte calculado acompanha o 1º máximo de cada catálogo, ele se ajusta à
profundidade por acessão de cada um — um corte fixo, num catálogo mais raso,
tiraria uma fração maior dos k-mers reais.

## K-mers repetitivos (`./kamces filter-TE`)

O avesso do `filtrar`: fica **só** o k-mer de cobertura alta, abundância
**> 100** (`FILTRO_TE`) — as regiões repetitivas (elementos transponíveis e
afins), que estão em muitas cópias. Por padrão nos uniformizados e nos
normalizados, em todos os `k` × `scaled` do config:

```bash
./kamces filter-TE                       # uniformizados e normalizados, abundância > 100
./kamces filter-TE --acima 200           # outro corte nesta rodada (fica > 200)
./kamces filter-TE --catalogos "uniformizado,metade,quarto,normalizado"
./kamces filter-TE --sample 2            # os 2 primeiros que faltam
./kamces filter-TE --sample officinarum_uniformizado_filtrado_repetitivo_31_scaled200
FORCAR=1 ./kamces filter-TE              # refaz todos
```

A saída ganha `_filtrado_repetitivo` no nome do catálogo e fica ao lado da
origem, sem tocar nos filtrados do `filtrar`:

```
officinarum_uniformizado_31_scaled200.sig
officinarum_uniformizado_filtrado_repetitivo_31_scaled200.sig
officinarum_normalizado_filtrado_repetitivo_31_scaled200.sig
spontaneum_uniformizado_filtrado_repetitivo_31_scaled200.sig   ← do spontaneum_31_scaled200 (a referência)
```

- **"> 100" é o `sourmash sig filter -m 101`**, com o mesmo filtro em fluxo do
  `filtrar` (~100 MB de RAM) e a mesma conferência contra o sourmash de
  verdade no começo de cada tarefa. Sai da origem, sem filtro: acima de 100 o
  corte de baixo do `filtrar` não tira nada, então dá o mesmo.
- *spontaneum* não tem `_uniformizado`: o completo dele faz esse papel, e a
  saída leva o nome do papel (`spontaneum_uniformizado_filtrado_repetitivo`).
- **Cada saída guarda o corte** em `catalogs/filtrados_cortes/`. Rodar de novo
  pula o que já existe com o corte de agora e refaz quando o corte muda
  (`--acima`, `FILTRO_TE`) ou a origem é mais nova.
- Uma tarefa por arquivo, até `MAX_JOBS` ao mesmo tempo (`FILTRO_TC` muda); na
  fila aparece como `kamces_filter_te`, com log em `$LOGS/filter_te`.
- **Nos normalizados sobra pouco.** A normalização digital achata a cobertura:
  nas tabelas do hist (k=31, scaled 100), abundância > 100 são ~3% dos hashes
  nos uniformizados (~9 milhões) e ~0,2% nos normalizados (~100 mil).
- **Como referência das análises por janela:** `--repetitivos` (os do
  uniformizado) e `--repetitivos-normalizados` no `sliding`, `plots`,
  `pintura`, `refazer`, `cache` e `refs`, com pastas próprias
  (`INDEXES_REP_DIR`, `INDEXES_REP_NORM_DIR` e as `_VALID_`; ver [Os dois
  eixos](#os-dois-eixos)). Como os outros conjuntos, precisam existir para todas
  as espécies em todo `k` × `scaled` do config.

- **No espectro:** `./kamces hist --repetitivos --repetitivos-normalizados`, em
  figura própria, com o x em log e sem o teto de 10.000 (ver [Os repetitivos
  no hist](#os-repetitivos---repetitivos)).

```bash
./kamces filter-TE
./kamces hist    --repetitivos --repetitivos-normalizados
./kamces sliding --repetitivos --repetitivos-normalizados --genomas validacao --sample 2
./kamces plots   --genomas validacao --sample 2 --catalogos repetitivos repetitivos-normalizados
```

## Catálogos exclusivos (`./kamces exclusivos`)

Os k-mers que **só uma espécie tem**, **por tipo de catálogo**: o filtrado da
espécie menos os filtrados **do mesmo tipo** das outras, em todos os `k` ×
`scaled` do config. Os tipos são completo, uniformizado e normalizado (o
padrão); metade e quarto também valem, com `--catalogos`. Para o normalizado de
*officinarum*:

```
officinarum_normalizado_filtrado − robustum_normalizado_filtrado   = A   (temporário)
A                                − spontaneum_normalizado_filtrado = B   (temporário)
B                                − barberi_normalizado_filtrado
                                 = officinarum_normalizado_filtrado_exclusivos
```

e o mesmo para cada espécie e tipo, com as outras de subtraendo, na ordem de
`SPECIES`.

```bash
./kamces filtrar                     # antes: os filtrados (completo e normalizado)
./kamces exclusivos                  # completo, uniformizado e normalizado: o que falta
./kamces exclusivos --catalogos "normal,normalizado"   # só esses tipos
./kamces exclusivos --sample 1       # só o primeiro, para conferir antes
./kamces exclusivos --sample officinarum_normalizado_filtrado_exclusivos_31_scaled200
./kamces exclusivos --resumo         # a tabela e quanto sobrou a cada passo (não submete nada)
FORCAR=1 ./kamces exclusivos         # refaz os que já existem
```

**A tabela.** Quando o array termina, um job que segura nele (`-hold_jid`)
junta tudo em `catalogs/exclusivos_por_tipo.tsv`, uma linha por espécie × tipo
× k × scaled:

| coluna | o que é |
|---|---|
| `especie`, `tipo`, `k`, `scaled` | qual é qual (tipo: completo, uniformizado, metade, quarto, normalizado) |
| `hashes_filtrado`, `kmers_filtrado` | o tamanho do filtrado da espécie: hashes do esboço e × scaled |
| `hashes_exclusivos`, `kmers_exclusivos` | o que sobrou depois de tirar as outras: hashes e × scaled |
| `pct_exclusivos` | exclusivos / filtrado, em % |
| `catalogo` | o nome do exclusivo (`officinarum_normalizado_filtrado_exclusivos`) |

`kmers = hashes × scaled` é a estimativa dos k-mers distintos: o FracMinHash
guarda 1 hash em cada scaled, sem olhar a abundância. O `--resumo` mostra a
mesma tabela, legível, com o que sobrava depois de cada subtração; e um
`./kamces exclusivos` sem nada a fazer regrava a tabela na hora.

- **Filtrado menos filtrados, do mesmo tipo.** Sem o filtro no minuendo, o
  exclusivo seria quase todo erro de sequenciamento — um erro é, por natureza,
  de uma espécie só. Nos subtraendos, um k-mer abaixo do corte numa outra
  espécie conta como ausente nela. No tipo uniformizado, *spontaneum* (que não
  tem `_uniformizado`) entra com o `spontaneum_uniformizado_filtrado`
  (`FILTRO_MIN`; ou, antes de o `filtrar` desta versão rodar, com o
  `spontaneum_filtrado` de antes, que era esse papel). O `spontaneum_filtrado`
  com o corte calculado é o completo dele, e não entra no uniformizado.
- **Tipo sem nenhum filtrado** é avisado, com o `filtrar` que falta.
  Combinação sem algum dos filtrados é pulada, e o log diz qual falta.
- **O nome** é `{espécie}{tipo}_filtrado_exclusivos_{k}_scaled{N}.sig`, ao lado
  dos catálogos: `officinarum_filtrado_exclusivos` (completo),
  `officinarum_uniformizado_filtrado_exclusivos`,
  `officinarum_uniformizado_metade_filtrado_exclusivos`,
  `officinarum_normalizado_filtrado_exclusivos`.
- **Exclusivo que já existe é pulado**, a menos que algum dos filtrados de que
  ele sai seja mais novo (o `filtrar` refez com outro corte) ou `FORCAR=1`.
- **Usando os exclusivos.** Como referência das análises por janela, o
  `--exclusivos` no `sliding`, `plots`, `pintura`, `refazer`, `cache` e `refs`
  usa os do **uniformizado** (pastas `INDEXES_EXCL_DIR` e `PLOTS_EXCL_DIR`; ver
  [Os dois eixos](#os-dois-eixos)). O espectro deles, no
  `./kamces hist --exclusivos`.
- **Em fluxo, numa passada.** O `sig subtract` carregaria cada catálogo pela
  API do sourmash, ~64 bytes por hash: 18 GB por tarefa em scaled 200 e mais
  de 70 GB em scaled 50. O `stages/exclusivos.py` faz a cadeia como um merge
  das listas ordenadas do `.sig` (o sourmash grava `mins` em ordem
  crescente), com ~100 MB de RAM de qualquer tamanho — 3 milhões de hashes em
  ~5 s. O A e o B não são gravados: o log e o `--resumo` dão o tamanho depois
  de cada passo, como se existissem. A ordem dos subtraendos não muda o
  resultado, só quanto cada passo tira.
- **Abundâncias e md5.** Ficam as abundâncias do minuendo (o `sig subtract
  --flatten -A minuendo`), e o `md5sum` é recalculado como o sourmash faz.
  Catálogos de `k`, `scaled`, semente ou molécula diferentes, ou uma lista
  fora de ordem, são erro — e nada é gravado.
- **Conferido contra o sourmash de verdade.** Cada tarefa começa com um
  pré-voo: monta assinaturas de teste com o sourmash instalado, roda a cadeia
  de `sourmash sig subtract` com os temporários de verdade, roda o
  `exclusivos.py`, e exige hashes, abundâncias, md5 e o tamanho de cada passo
  **idênticos**. Se não baterem, a tarefa morre sem escrever nada.
- Uma tarefa por tipo × espécie × k × scaled, até `MAX_JOBS` ao mesmo tempo
  (`EXCLUSIVOS_TC` muda).

A tabela sai dos resumos em `catalogs/exclusivos_resumo/` (um TSV por
exclusivo: `catalogo k scaled passo subtrai tirou restam pct_restam`), que cada
tarefa grava.

## Catálogos normalizados (`--normalizados`)

Os catálogos da **normalização digital** são feitos fora do KaMcEs e ficam em
`CATALOGS_NORM_DIR`, com o nome `{espécie}_k{K}_sc{N}_normalized.sig`
(`officinarum_k31_sc200_normalized.sig`; aceita também `_scaled{N}` e
`_normalizado`). O `--normalizados` os põe no `sliding`, `plots`, `pintura`,
`refazer`, `cache`, `refs` e `hist`:

```bash
./kamces refs --normalizados                                    # o sliding acha todos?
./kamces sliding --normalizados                                 # janelas contra os normalizados
./kamces plots --normalizados                                   # gráficos em PLOTS_NORM_DIR
./kamces hist --normalizados                                    # o espectro deles, espécies na cor
./kamces hist --uniform --normalizados --grid especie           # vs. uniformizados: uma figura por espécie, nível na cor
./kamces hist --uniform --normalizados --compara especie+nivel  # o mesmo numa figura só, nível no traço
```

- **Por ligação, com o nome de sempre.** O sliding, a cache, o refs e o hist
  acham cada catálogo como `{rótulo}_{k}_scaled{N}.sig` em `CATALOGS_DIR`. Em
  vez de ensinar um segundo padrão a cada um, o `--normalizados` cria ali uma
  ligação simbólica `{espécie}_normalizado_{k}_scaled{N}.sig` →
  `CATALOGS_NORM_DIR/{espécie}_k{K}_sc{N}_normalized.sig`. Os originais não são
  tocados. As ligações são conferidas a cada comando, em silêncio quando nada
  mudou: catálogo novo ganha ligação, a de um catálogo apagado sai, e um
  **arquivo** de verdade com o nome canônico nunca é substituído (só um aviso).
- **O rótulo é `{espécie}_normalizado`**, distinto do `{espécie}` dos
  completos: a cache `.npy` (que é por rótulo) não mistura os dois, e a legenda
  dos gráficos diz "*S. officinarum* (normalizado)".
- **Todas as espécies em todo `k` × `scaled`**, como nos exclusivos: pintar uma
  janela só entre as espécies que sobraram daria um resultado com cara de
  válido. Se os normalizados existem só em alguns, restrinja:
  `KS=31 SCALEDS=200 ./kamces sliding --normalizados`. O `hist` não exige: ele
  desenha o que houver.
- **Filtrado com o corte deles.** O `./kamces filtrar` filtra os normalizados
  (é o padrão, junto do completo), com o corte calculado do espectro de cada
  um — 30% do 1º máximo, que num normalizado fica perto do C da normalização.
  O filtrado é um arquivo de verdade em `CATALOGS_DIR`
  (`officinarum_normalizado_filtrado_{k}_scaled{N}.sig`), e o hist o lê com
  `--normalizados --catalogos filtrado` (ou `ambos`).
- **O hist precisa de abundância.** Um `.sig` esboçado sem `abund` não tem
  espectro: o hist avisa "sem abundancia" e pula o arquivo.
- **Cor e traço no hist.** Com o nível na cor, o normalizado é **preto**
  (conferido contra os quatro tons de todas as rampas: pior par 18,8 em visão
  normal e 18,3 sob daltonismo); no traço, **twodash**, o único que os quatro
  níveis de profundidade não usam — pela posição ele cairia no pontilhado, que
  é o das linhas de corte. O `--niveis todos` continua sendo os quatro de
  profundidade: o normalizado só entra pelo nome.

Para tirar as ligações (os originais ficam onde estão):

```bash
source config.sh
python3 stages/normalizados.py --origem "$CATALOGS_NORM_DIR" \
    --destino "$CATALOGS_DIR" --especies "$SPECIES" --remover
```

## O espectro de k-mers (`./kamces hist`)

Tudo sai em `HIST_DIR` (padrão `$DATA/hist`): a tabela e as figuras. Pasta
própria de propósito — a tabela não fica no meio dos `.sig` e as figuras não se
misturam com os gráficos por cromossomo.

**Vai para a fila**, em três etapas numa tarefa só:

| etapa | faz |
|---|---|
| `hist_kmers.py` | lê os `.sig` (em fluxo) e escreve a **tabela** `hist_kmers.tsv` |
| `hist_plano.py` | decide **o que vai em cada figura**: curvas, cores, traços, limites, nomes de arquivo |
| `hist_kmers.R` | **desenha** o plano |

Decidir em Python e só desenhar em R tem um motivo: decisão em Python roda e é
testada em qualquer máquina; R só existe no cluster. `--local` roda o mesmo
`hist.job` aqui mesmo, para uma sessão interativa (`qlogin`).

**Antes de submeter, as opções são conferidas** pelo mesmo `hist_plano.py`:
erro de digitação morre no nó de login, não na fila. Ele aceita maiúsculas,
acentos e alguns apelidos (`Área`, `abundância`, `okabe`, `ambas`...).

```bash
./kamces hist                                   # uma figura por nível, espécies na cor
./kamces hist --grid especie --catalogos ambos  # uma figura por espécie: os níveis no degradê
./kamces hist --so-plot --paleta inferno --escalay ambos   # só redesenha, sem reler os .sig
./kamces hist --tabela                          # só as tabelas, uma por .sig (array), sem figura
./kamces hist --repetitivos --repetitivos-normalizados     # os repetitivos (filter-TE), x em log
```

A tabela não mudou de formato: uma `hist_kmers.tsv` de antes serve para o
`--so-plot` com todas as opções novas.

### O eixo y: `--unidadey`

| `--unidadey` | y | |
|---|---|---|
| `abundanciaxdistintos` (padrão) | abundância × k-mers distintos | quantas *ocorrências* de k-mer cada faixa soma |
| `abundancia` | k-mers distintos | o espectro clássico: quantos k-mers diferentes aparecem 1×, 2×, 3×... |

Multiplicar por x tira o peso do pico de erro (a abundância 1 conta 1×) e dá
peso à cobertura. A área sob a curva é o total de k-mers lidos: um catálogo
com metade da profundidade sai com metade da área, e o pico desloca para a
esquerda — que é exatamente o que a comparação entre níveis quer mostrar.

### Só o y muda de escala: `--escalay`

O **x é linear** (abundância 1, 2, 3...), até o `x_max` (abaixo) — menos nas
figuras dos repetitivos, que vão em log ([abaixo](#os-repetitivos---repetitivos)).
O y:

| `--escalay` | |
|---|---|
| `log` (padrão) | o pico de erro e a cauda cabem na mesma figura |
| `linear` | com o teto do KAT: o pico de erro sai pelo topo, de propósito |
| `ambos` | as duas figuras; a linear ganha `_ylinear` no nome |

O `HIST_ESCALA` de antes (que mudava os dois eixos) agora vale como `--escalay`.

### Quais catálogos: `--niveis` e `--catalogos`

| opção | valores | padrão |
|---|---|---|
| `--niveis` | `completo`, `uniformizado`, `metade`, `quarto`, `normalizado` (aceita `normal` = completo, `padrao` = uniformizado, `normalized`, `diginorm`) | `uniformizado`, `metade`, `quarto` |
| `--catalogos` | `normal` (sem filtro), `filtrado`, `exclusivos`, `repetitivo` (aceita `repetitivos`, `te`), `ambos` (normal e filtrado), ou uma lista | `normal` |
| `--exclusivos` | atalho: põe os exclusivos no `--catalogos`; sozinho, só eles, no nível uniformizado | |
| `--normalizados` | atalho do `--niveis normalizado`; com `--uniform`, `uniformizado,normalizado` | |
| `--repetitivos` | atalho: o nível uniformizado com o filtro `repetitivo`; sozinho, só os repetitivos | |
| `--repetitivos-normalizados` | o mesmo, no nível normalizado | |

O nível de cada catálogo sai do nome:

| nível | arquivo |
|---|---|
| `completo` | `{espécie}_{k}_scaled{N}.sig` |
| `uniformizado` | `{espécie}_uniformizado_{k}_scaled{N}.sig` |
| `metade` | `{espécie}_uniformizado_metade_{k}_scaled{N}.sig` |
| `quarto` | `{espécie}_uniformizado_quarto_{k}_scaled{N}.sig` |
| filtrado | os mesmos, com `_filtrado` antes do `_{k}` (o `./kamces filtrar`) |
| exclusivos | `{espécie}_uniformizado_filtrado_exclusivos_{k}_scaled{N}.sig` e `{espécie}_normalizado_filtrado_exclusivos_{k}_scaled{N}.sig` (o `./kamces exclusivos`; o hist lê os do uniformizado e os do normalizado) |
| repetitivos | os mesmos, com `_filtrado_repetitivo` antes do `_{k}` (o `./kamces filter-TE`; em todo nível que ele fez) |
| `normalizado` | `{espécie}_normalizado_{k}_scaled{N}.sig`, a ligação para `CATALOGS_NORM_DIR` (ver [Catálogos normalizados](#catálogos-normalizados---normalizados)) |

```bash
./kamces hist --exclusivos                                     # o espectro dos exclusivos, espécies na cor
./kamces hist --catalogos filtrado --exclusivos                # o filtrado e o pedaço exclusivo dele
./kamces hist --catalogos filtrado --exclusivos --compara filtro   # o mesmo, uma figura por espécie
./kamces hist --exclusivos-normalizados                        # o espectro dos exclusivos do normalizado
./kamces hist --exclusivos --exclusivos-normalizados           # os dois, uma figura por nível
./kamces hist --normalizados                                   # o espectro dos normalizados
./kamces hist --uniform --normalizados --grid especie          # normalizado × uniformizado, por espécie
```

Os exclusivos são um **terceiro valor do filtro**: sem filtro ⊇ filtrado ⊇
exclusivos. No traço, vão em **traço-ponto** (o tracejado é do sem filtro, e o
pontilhado é das linhas de corte); com o filtro na cor, numa figura de uma
espécie, vão em quase preto — um terceiro tom do degradê da espécie ficava a
11 de distância de cor do filtrado, abaixo do piso de 15; o quase preto fica
a 20 (e a 11 sob daltonismo) em todas as rampas. Numa figura de várias
espécies com o filtro na cor, o sem filtro e o filtrado são cinzas e o
exclusivo, o único com matiz (laranja). Pedir só os exclusivos com outros
níveis avisa que esses níveis ficam sem curva.

**O `--catalogos` mudou de sentido.** Antes ele recebia tipos
(`metade_filtrado`...); agora diz só o filtro, e a profundidade foi para o
`--niveis`. Um pedido no formato antigo não é adivinhado — o `normal` mudou de
sentido (era o catálogo completo, agora é "sem filtro") —, e sim respondido com
o comando novo:

```
$ ./kamces hist --catalogos "metade,metade_filtrado"
ERROR [hist] --catalogos agora diz so o FILTRO: normal, filtrado ou ambos. ...
  o que voce pediu, no formato novo:  --niveis metade --catalogos ambos
```

O `--grades` e o `--normal/--uniform` de antes continuam valendo: viram
`--niveis completo` e `--niveis uniformizado`. Sem nenhum deles, o padrão são
os três níveis uniformizados; o completo só entra se for pedido.

A **referência** (*spontaneum*) não tem `_uniformizado`: o catálogo completo
dela *é* o uniformizado dela, e entra no lugar — na figura do nível
`uniformizado` (com uma nota no subtítulo) e na curva "uniformizado" da figura
dela (com completo e uniformizado pedidos juntos, vira uma curva só,
"completo = uniformizado"). Ela **tem** metade e quarto próprios.

### Os repetitivos: `--repetitivos`

Os catálogos do [`./kamces filter-TE`](#k-mers-repetitivos-kamces-filter-te)
(só os k-mers de abundância > 100) entram como um **quarto valor do filtro**,
`repetitivo`, em qualquer nível que o filter-TE fez:

```bash
./kamces hist --repetitivos                              # os do uniformizado, espécies na cor
./kamces hist --repetitivos --repetitivos-normalizados   # uma figura por nível
./kamces hist --repetitivos --repetitivos-normalizados --grid especie   # por espécie: uniformizado × normalizado
./kamces hist --catalogos normal,repetitivo --niveis uniformizado       # o espectro inteiro e, à parte, os repetitivos
./kamces hist --tabela --repetitivos --repetitivos-normalizados         # só as tabelas (depois, --so-plot)
```

**Figura própria, nunca junto dos outros filtros.** Os repetitivos vão da
abundância 101 a 10⁵ ou mais: num x linear, a cauda inteira seria um risco no
chão. Pedidos com outros catálogos, cada um vai para as suas figuras; as dos
repetitivos ganham `_repetitivo` no nome (`hist_kmers_uniformizado_repetitivo.png`).

| | figuras dos repetitivos |
|---|---|
| x | **em log**, da menor abundância (o corte do filter-TE) até a maior — ou até o `--xmax` (abaixo do começo deles, ele é ignorado) |
| curva | **em faixas** de largura constante em log x, 40 por década: cada ponto é a **média** de y por abundância inteira da faixa (abundância sem k-mer conta zero), no meio dela |
| y | o mesmo `--unidadey`, `--escalay` e `--normaliza` das outras (com `pico`, cada curva dividida pelo seu máximo) |
| teto da tabela | **nenhum**: o `hist_kmers.py` descarta acima de 10.000 nos outros catálogos, nos repetitivos não — a cauda é o que eles são |
| picos marcados, `--corte` | não têm: a busca dos picos parte do pico de erro, que eles não têm, e o corte deles é a borda esquerda |

Por que em faixas: um ponto por abundância, com o x indo a 10⁵, é ruído puro na
cauda (1 k-mer aqui, nenhum ali). A média por faixa mantém a unidade das outras
figuras, e com o y padrão (abundância × k-mers distintos) num x em log a altura
acompanha o número de k-mers distintos da faixa: **a área sob a curva conta
k-mers**. No fim da cauda, com o y padrão e sem `--normaliza`, uma faixa com um
k-mer só fica em ~17 — é o piso da curva.

**O que esperar no uniformizado.** O pico da profundidade (▲) dos uniformizados
fica acima de 100 (~550–600 em `k` = 31, nas tabelas reais): o repetitivo do
uniformizado ainda tem esse morro inteiro, antes da cauda. Nos normalizados
não há ▲, e a curva só desce.

Se faltar algum `.sig` repetitivo, o comando diz quantos achou e mostra o
`./kamces filter-TE --catalogos ...` que faz o resto; nenhum, para antes da
fila. Com `--so-plot` e uma tabela sem os repetitivos, para e pede a leitura.

### O que vira curva e o que vira figura: `--compara`

Toda curva é uma combinação de três coisas: **espécie**, **nível** e
**filtro**. O `--compara` diz quais viram curva no mesmo painel — uma ou duas,
com `+`:

- a **primeira** vai na **cor**;
- a **segunda** vai no **traço** (contínuo, tracejado...);
- a que **sobra** vira **figuras separadas**.

O painel é sempre `k` × `scaled`.

| `--compara` | uma figura por | no painel | exemplo de arquivo |
|---|---|---|---|
| `especie+filtro` (padrão; = `--grid tipo`) | nível | espécies na cor | `hist_kmers_metade.png` |
| `nivel+filtro` (= `--grid especie`) | espécie | níveis no degradê da cor dela | `hist_kmers_officinarum.png` |
| `filtro` | espécie e nível | sem filtro × filtrado | `hist_kmers_officinarum_metade_normal-vs-filtrado_compara-filtro.png` |
| `especie+nivel` | filtro | espécies na cor, níveis no traço | `hist_kmers_compara-especie-nivel.png` |
| `nivel+especie` | filtro | níveis na cor, espécies no traço | `hist_kmers_compara-nivel-especie.png` |

As três juntas não entram: seriam até 32 curvas por painel.

**O filtro no traço, com ordem.** O catálogo filtrado é o normal *menos* as
abundâncias abaixo do corte: dali para a direita as duas curvas são a mesma,
ponto a ponto. Por isso o normal vai **tracejado e por baixo**, e o filtrado,
contínuo, **por cima** — onde coincidem, o contínuo cobre o tracejado. **O que
sobra tracejado é exatamente o que o filtro tirou.** (Ao contrário, tracejado
por cima de contínuo da mesma cor, o tracejado some. Transparência também foi
tentada: um tom claro a 35% cai para 1,3–1,5:1 contra o branco — o mesmo
defeito que apagava a área.)

**E a figura vai até onde eles diferem.** Num eixo x até ~1000, o trecho entre
1 e o corte (6 a 10) é 1% da largura: a figura com os dois catálogos saía
idêntica à de só normais. Por isso, quando a figura tem **sem filtro e
filtrado juntos**, o x vai até **5× o maior corte** das espécies dela (30 para
*officinarum* e *robustum*, 45 para *barberi*, 50 para *spontaneum*) — ou até
1,5× o 1º máximo depois do erro, se ele cair mais à direita (sem passar de 10×
o corte), para mostrar onde o corte fica em relação ao sinal. É o pico de erro,
o corte, o vale e o começo do sinal. `--xmax N` mostra o resto. O subtítulo
avisa que, à direita do corte, as duas curvas são a mesma.

**Um gráfico com os dois, ou dois gráficos?** Com o filtro no `--compara` (o
padrão, e o `--grid especie`), sem filtro e filtrado vão **juntos**, no mesmo
gráfico. Sem o filtro no `--compara`, cada catálogo vira **um gráfico à parte**,
com o eixo inteiro:

```bash
./kamces hist --grid especie --catalogos ambos --corte   # juntos: uma figura por espécie, os 3 níveis
./kamces hist --compara filtro --niveis metade --corte   # juntos: só o par, por espécie
./kamces hist --compara nivel --catalogos ambos          # separados: hist_kmers_officinarum.png
                                                         #   e hist_kmers_officinarum_filtrado.png
```

**Se os filtrados não estão lá, o comando para — antes da fila.** O `hist` só
desenha o que leu. Antes, um `--catalogos ambos` sem filtrados saía com as
figuras só dos normais, com o nome de sempre, e o aviso ficava perdido no log
do job — parecia que o `--catalogos` não funcionava. Agora:

| situação | o que acontece |
|---|---|
| `--so-plot` e a tabela não tem nenhum filtrado (ela é de uma leitura sem eles) | para, diz o que a tabela tem e mostra o comando sem o `--so-plot` |
| sem `--so-plot` e nenhum `_filtrado` no disco | para: rode antes o `./kamces filtrar` |
| sem `--so-plot` e só parte deles no disco | segue, e diz quantos achou (`filtrados no disco: 24 de 48`) |
| o job não acha filtrado nenhum (com `--sample`, por exemplo) | erro, não aviso |

E o log diz, figura a figura, quantas curvas de cada catálogo entraram
(`4 sem filtro, 4 filtrada(s)` ou `4 sem filtro - SEM AS FILTRADAS`).

**Filtros do desenho:** `--especies`, `--ks` e `--scaleds` restringem o que é
desenhado (a tabela continua com tudo — combine com `--so-plot`). Os valores
precisam estar no `SPECIES`/`KS`/`SCALEDS` do `config.sh`.

### A aparência: `--tipo` e `--paleta`

`--tipo linhas` (padrão) ou `area`. Na área, cada curva ganha um véu de 10% da
sua cor por baixo e a linha continua por cima, na cor cheia. (Antes a área era
de 18% e as linhas eram desenhadas nas cores claras — era isso que apagava os
tons mais claros.)

| `--paleta` | espécies (cor = espécie) | níveis numa figura de uma espécie | para quê |
|---|---|---|---|
| `degrade` (padrão) | as do TCC | degradê da cor da espécie, do escuro ao médio | o visual de sempre, sem o tom que sumia |
| `contraste` | tijolo, verde, azul, orquídea | degradê dessas | espécies mais separadas, inclusive para daltônicos |
| `okabe-ito` | Okabe & Ito (vermelhão, verde-azulado, azul, roxo) | degradê dessas | a paleta de acessibilidade mais citada |
| a família viridis | as do TCC | o mapa escolhido (abaixo) | níveis mais separados que no degradê |

**A família viridis inteira vale** — os oito mapas do `viridisLite`:
`viridis`, `magma`, `inferno`, `plasma`, `cividis`, `rocket`, `mako` e
`turbo`. De cada um, os 4 tons dos níveis (completo → quarto) foram
escolhidos por busca entre todos os pontos do mapa, para separar ao máximo o
**pior par** de curvas (as quatro se cruzam), com três regras: todo tom a
≥ 3:1 contra o branco (o amarelo do fim dos mapas some numa linha fina e fica
de fora); o mais escuro com luminosidade ≥ 0,18 (preto e índigo quase preto,
em linha fina, ficam iguais); e a luminosidade subindo do completo ao quarto,
para a ordem aparecer até em cinza.

| `--paleta` | tons (completo → quarto) | pior par, visão normal | pior par, daltonismo |
|---|---|---|---|
| `turbo` | índigo, azul, laranja, vinho | **25,6** | **23,7** |
| `inferno` | índigo escuro, roxo, carmim, laranja | 19,7 | 14,4 |
| `magma` | índigo escuro, roxo, magenta, salmão | 18,9 | 13,8 |
| `rocket` | quase preto, vinho, carmim, salmão | 17,9 | 12,8 |
| `mako` | quase preto, roxo-azulado, azul, turquesa | 16,8 | 15,6 |
| `viridis` | roxo, azul, azul-esverdeado, verde | 15,0 | 12,4 |
| `cividis` | azul-marinho, azul-acinzentado, cinza, oliva | 14,3 | 13,6 |
| `plasma` | azul, roxo, rosa, salmão | 13,6 | 9,8 |
| (o `degrade`, para comparar) | o degradê da espécie | 11,4 | 10,3 |

**O `turbo` é o mais contrastante**, e com folga — mas por outro motivo: ele
é ordenado pelo **matiz** (do azul ao vermelho), não pela luminosidade. Os
quatro tons ficam em dois pares de mesma claridade (índigo e vinho, azul e
laranja): em cinza ou numa impressão preto e branco, a ordem se perde. Na
tela, e para daltônicos, é o que mais separa. Se a ordem pela claridade
importa (uma figura que vai ser impressa), `inferno` ou `magma`.

Numa figura com **várias** espécies e os níveis na cor (`--compara
nivel+especie`), os níveis usam a `viridis` (ou o mapa escolhido, numa
paleta da família): o degradê de uma espécie só não serve para todas.

A família viridis é **ordenada**: vale para os níveis. Espécie não tem ordem,
e pintar espécie com uma escala dessas é o erro clássico — nela as espécies
ficam com as cores do TCC.

**Por que os tons claros sumiam.** A rampa antiga ia do preto à cor e da cor
ao branco; metade e quarto caíam perto do branco. Contraste com o fundo
branco, medido:

| | completo | uniformizado | metade | quarto |
|---|---|---|---|---|
| antes, *officinarum* | 5,8:1 | 2,5:1 | 1,7:1 | 1,4:1 |
| `degrade`, qualquer espécie | ≥ 12,7:1 | ≥ 8,0:1 | ≥ 4,9:1 | ≥ 3,1:1 |

**Todas conferidas, não escolhidas no olho** (OKLab, simulação de
daltonismo de Machado et al. 2009, fundo branco):

| paleta | espécies, pior par sob daltonismo | pior par, visão normal | degraus dos níveis (ΔE mínimo) |
|---|---|---|---|
| `degrade` | 13,1 | 17,6 | 11,4 |
| `contraste` | 17,7 | 22,1 | 11,4 |
| `okabe-ito` | 7,6 (verde × roxo: na faixa de atenção) | 16,4 | 11,3 |
| a família viridis | (as do TCC) | | ver a tabela acima |

Acima de 8 é a meta; entre 6 e 8 ainda se distingue, com legenda. O verde
claro do TCC (*officinarum*, `#6BCA70`) fica com 2,0:1 contra o branco — é a
cor original e ficou; a `contraste` resolve isso sem perder a separação.

### Leituras que ajudam

| opção | faz |
|---|---|
| `--normaliza soma` | cada curva dividida pela própria soma: compara **formas** entre catálogos de tamanhos diferentes |
| `--normaliza pico` | cada curva dividida pelo próprio pico de cobertura: alinha os picos em 1 |
| `--corte` | linha pontilhada no corte do filtro (a primeira abundância que o `filtrar` mantém): o calculado (`FILTRO_CK`), por catálogo e `k` — cada painel tem o seu —, e o `FILTRO_MIN` da espécie só para catálogo sem corte calculado; na cor da espécie quando a cor é a espécie, cinza quando o corte é de mais de uma. Nas figuras dos repetitivos não há linha |
| `--xmax N` / `--ymax N` | limites na mão (o `--ymax` só no y linear) |

### Os picos marcados

Cada curva ganha duas marcas, na cor dela, com o valor de x ao lado:

| marca | o que é | como é achado |
|---|---|---|
| ● **1º máximo depois do erro** | num catálogo fundido de várias acessões, o pico "privado": k-mers de uma acessão só, na profundidade de **uma** acessão — quase no mesmo lugar em todos os níveis | do vale de erro em diante, o primeiro ponto que sobe 3% acima do vale e depois cai 3% |
| ▲ **pico da profundidade** | o que anda com o nível: o pico do núcleo, na profundidade **somada** | o máximo logo antes do penhasco mais íngreme da curva (inclinação log-log ≤ −3, e a queda tem de ser curta: de −1 a −3 em menos de 1,5× em x) |

Em `k` alto o pico da profundidade vira **ombro** — um platô que acaba num
penhasco, sem máximo. Aí a marca vai no joelho (onde a curva deixa de ser
plana) e o rótulo ganha um `~` (`~228`): a posição é aproximada.

A busca é feita na curva **em log-log e em baldes** (60 por década de x): em x
baixo cada balde é um x só; em x alto, a média de dezenas de pontos. Assim o
mesmo critério serve para um pico em 30 e para outro em 650, e o ruído da cauda
não cria picos falsos. Testado em curvas sintéticas com a forma da figura real
(o 1º máximo em ~25, os da profundidade em 160/330/650, ombros em k = 50, ruído
de contagem): todos dentro de 15% da posição verdadeira até ~8% de ruído por
ponto; com ruído bem maior, só os ombros erram, e sempre para a esquerda.

Quando dois rótulos encostariam, um some (os pontos ficam). **Os valores de
todos** vão para `hist_kmers_picos.tsv`, ao lado das figuras — uma linha por
espécie × nível × filtro × `k` × `scaled`, com a coluna `ombro`. `--sem-picos`
desliga as marcas (e a tabela); a figura ganha `_sempicos` no nome.

### Os limites dos eixos

| limite | regra |
|---|---|
| `x_max` | **1,5× o pico da profundidade mais à direita da figura** (o ▲ das marcas, abaixo). Sem nenhum: 1,5× o máximo da curva de massa depois do vale; sem nem isso, onde a massa acumulada chega a 99,9%. Piso de 25 |
| `x_max`, sem filtro × filtrado na mesma figura | **5× o maior corte**, ou 1,5× o 1º máximo (acima) |
| `y_max` (só linear) | **1,1×** o maior valor *depois* do vale de erro (o KAT faz assim); piso de 25 sem normalização |

O subtítulo de cada figura diz qual regra valeu e onde caiu o pico.

**No y linear, uma linha de painéis divide a mesma escala.** O `facet_grid`
do ggplot deixa o y livre por *linha* (cada `k`), não por painel: o painel de
`scaled = 500` tem 1/10 das contagens do de `scaled = 50` e fica achatado na
mesma linha. Em log isso quase não aparece.

**Por que o x_max não é mais o 99,9% da massa.** Com o x em log, a regra não
importava. Com o x linear, ela importa muito: num genoma cheio de repetições a
cauda dos repetidos carrega bem mais que 0,1% das ocorrências, e o 99,9% cai
perto de 10.000 — o pico de cobertura vira um risco na borda esquerda.

**Quando não há pico de cobertura nenhum.** Num catálogo fundido de 20
cultivares diferentes, pode não haver vale: cada cultivar contribui k-mers a
uma profundidade própria, os picos somam desalinhados e sobra um decaimento
sem *bump*. Nesse caso o corte do `y_max` é **por abundância**: o máximo a
partir de `HIST_ERRO_ATE` (padrão 10).

**Três armadilhas que este código já contorna.**

- Procurar o vale como "o mínimo da primeira metade da curva" não funciona — a
  curva vai até a abundância 10.000, a primeira metade termina na cauda, e o
  mínimo cai lá no fim. Aqui o vale é o primeiro ponto de virada.
- A suavização que protege essa busca do ruído é feita **em log**: em escala
  linear, a média móvel espalha o pico da abundância 1 para os vizinhos e cria
  um falso "já parou de descer".
- **A descida começa no topo do pico de erro, não em x=1.** Em massa
  (abundância × distintos) o pico de erro nem sempre está em 1: se n(2) > n(1)/2,
  a curva *sobe* de 1 para 2. Começando em x=1, o "vale" virava o próprio x=2.
  Foi o que a primeira figura real de *officinarum* mostrou: o y linear ia a
  28 M pelo pico de erro (o teto pegava a cauda do erro, não o sinal) e o
  `x_max` saía de um pico errado. O topo agora é procurado só até
  `HIST_ERRO_ATE`, e a descida parte dele.

### O que você trocou entra no nome do arquivo

Testar várias configurações não sobrescreve nada: o nome traz as partes fixas
da figura (espécie, nível, filtro) e cada opção fora do padrão.

| comando | arquivo |
|---|---|
| `./kamces hist` | `hist_kmers_metade.png` (um por nível) |
| `./kamces hist --catalogos filtrado` | `hist_kmers_metade_filtrado.png` |
| `./kamces hist --grid especie --catalogos ambos` | `hist_kmers_officinarum_normal-vs-filtrado.png` |
| `./kamces hist --escalay ambos` | `hist_kmers_metade.png` e `hist_kmers_metade_ylinear.png` |
| `./kamces hist --tipo area --paleta inferno` | `hist_kmers_metade_area_inferno.png` |
| `./kamces hist --unidadey abundancia --normaliza soma` | `hist_kmers_metade_distintos_norm-soma.png` |
| `./kamces hist --especies officinarum,spontaneum --ks 31` | `hist_kmers_officinarum-spontaneum_metade_k31.png` |
| `./kamces hist --escalay linear --ymax 3e5 --xmax 300` | `hist_kmers_metade_ylinear_xmax300_ymax300000.png` |
| `./kamces hist --sample 2` | `hist_kmers_sample2_metade.png` |
| `./kamces hist --repetitivos --repetitivos-normalizados` | `hist_kmers_uniformizado_repetitivo.png` e `hist_kmers_normalizado_repetitivo.png` |

O `--sample` entra também no nome da **tabela** — senão uma rodada amostrada
sobrescreveria a completa, e o `--so-plot` seguinte desenharia o subconjunto
sem avisar.

`--so-plot` reaproveita a tabela que já está em disco e só redesenha (a
`hist_kmers.tsv`, ou as tabelas por `.sig` do `--tabela`: ver [Só as
tabelas](#só-as-tabelas---tabela)). Ela só tem os catálogos que foram lidos
quando foi gerada: o que faltar é avisado
(`nenhum catalogo quarto filtrado na tabela`); se nada casar, ou se você pediu
os filtrados e ela não tem nenhum, o comando para e diz quais tipos ela tem.

`--sample` escolhe **quais catálogos** são lidos, para você olhar a figura sem
ler todos os `.sig`:

```bash
./kamces hist --sample 2                                         # os 2 primeiros
./kamces hist --sample officinarum_uniformizado_metade,robustum_uniformizado   # esses
```

### Só as tabelas: `--tabela`

O `--tabela` faz só a parte cara — ler os `.sig` — e grava **uma tabela por
`.sig`**, sem desenhar nada:

```
HIST_DIR/hist_kmers_{catálogo}_{k}_scaled{N}.tsv
         hist_kmers_officinarum_uniformizado_31_scaled200.tsv
```

```bash
./kamces hist --tabela                               # as dos três uniformizados (o pedido de sempre)
./kamces hist --tabela --uniform --normalizados      # uniformizado e normalizado
./kamces hist --tabela --exclusivos --exclusivos-normalizados   # os exclusivos dos dois níveis
./kamces hist --tabela --especies officinarum --ks 31
./kamces hist --tabela --sample 2 --local            # aqui mesmo, sem a fila
FORCAR=1 ./kamces hist --tabela                      # refaz todas
./kamces hist --so-plot --uniform --normalizados     # depois: desenha delas
```

- **O mesmo pedido de sempre.** `--niveis`, `--catalogos`, `--exclusivos`,
  `--normalizados`, `--sample` dizem quais `.sig` entram, como na leitura
  normal; `--especies`, `--ks` e `--scaleds`, que no desenho só filtram a
  figura, aqui dizem **quais tabelas fazer**. As opções de figura (`--paleta`,
  `--grid`...) não valem — o comando avisa.
- **Uma tarefa por `.sig`**, como o `filtrar` e o `exclusivos`, até
  `MAX_JOBS` ao mesmo tempo (`HIST_TC` muda). Cada tabela tem o formato da
  `hist_kmers.tsv` e as **mesmas linhas** que o `.sig` teria nela.
- **Rodar de novo só faz o que falta.** Tabela que já existe é pulada; a que é
  **mais velha que o próprio `.sig`** (catálogo refeito depois) é refeita;
  `FORCAR=1` refaz todas. A gravação é atômica: tarefa que morre no meio não
  deixa tabela com cara de pronta.
- **Aqui, `.sig` sem abundância é erro**, e não "pulado" como na leitura de
  uma vez: a tarefa aparece como falha no `./kamces monitorar`.
- No fim, o comando mostra o `--so-plot` com o mesmo pedido.

**O `--so-plot` junta as tabelas por `.sig`** e desenha delas, sem reabrir os
`.sig`:

| tabelas por `.sig` do pedido | `hist_kmers.tsv` | o `--so-plot` usa |
|---|---|---|
| todas | — | as tabelas por `.sig` |
| só parte | existe | a `hist_kmers.tsv` (e diz quais tabelas faltam) |
| só parte | não existe | as que houver, com aviso do que fica de fora |
| nenhuma | existe | a `hist_kmers.tsv`, como antes |
| nenhuma | não existe | para: rode o `--tabela` ou o hist sem `--so-plot` |

A escolha é pelos **nomes** das tabelas: o `--so-plot` não depende dos `.sig`
— eles só são olhados para dizer o que falta e o que ficou velho (tabela mais
velha que o `.sig` dá aviso). A junção vai para a pasta temporária do job:
a `hist_kmers.tsv` nunca é sobrescrita por um `--so-plot`. O plano das figuras
sai idêntico ao da leitura direta (conferido arquivo a arquivo).

### Leitura em fluxo

O `hist_kmers.py` não carrega o catálogo pela API do sourmash — isso custava 6
a 7 vezes o tamanho do `.sig` em RAM, e o `k=50` não cabia. Ele lê **só a
lista de abundâncias** do arquivo, aos pedaços (`stages/sigfluxo.py`): a
memória fica em ~100 MB, de qualquer tamanho, e o sourmash nem é importado.
Medido: 10 milhões de hashes contados em ~2 s. O plano também é leve: uma
tabela de 1,9 milhão de linhas (4 espécies × 8 tipos × 5 `k` × 4 `scaled`)
vira oito figuras em ~7 s e ~50 MB.

### A cauda não é empilhada no último balde

O `hist_kmers.py` **descarta** as abundâncias acima de `--max-abundancia`
(padrão 10.000, como o `kat hist`) e diz no log quantas foram. Empilhar a
cauda no último balde criaria um pico artificial exatamente na borda direita.
Os **repetitivos** não têm teto: eles são a cauda, e o que passa de 10.000 é o
que tem mais cópias.

### Os hashes são os mesmos entre catálogos

O sourmash usa **MurmurHash com semente 42** sobre o k-mer canônico, e guarda
os hashes menores que `MAX_HASH / scaled`. Duas consequências que valem para
todo o KaMcEs:

- o mesmo k-mer recebe **o mesmo número** em qualquer catálogo com o mesmo `k`
  — é isso que faz contenção e Jaccard significarem alguma coisa;
- um `.sig` **é** um JSON com dois vetores, `mins` e `abundances`. É isso que
  permite ao `hist` e ao `filtrar` lerem o arquivo em fluxo, sem montar a
  assinatura.

## Ajustando a aparência dos gráficos

As quatro variáveis ficam no topo do `stages/plots.R`:

```r
POINTSIZE <- 5                # tamanho do ponto (era 3)
EIXO_X_CIENTIFICO <- TRUE
EIXO_Y_CIENTIFICO <- TRUE     # nunca aplicado nos painéis log2
CIENTIFICO_SEMPRE <- FALSE
```

**Notação científica.** O `rotulo_cientifico()` devolve uma *expressão*, não uma
string — é o que faz o ggplot desenhar o expoente sobrescrito de verdade
(6×10⁷). Uma string sairia literalmente como `10^7`.

Com `CIENTIFICO_SEMPRE <- FALSE` (padrão), valores entre 1e-3 e 1e4 saem como
número comum. É o que evita o eixo y das similaridades virar
`2.5×10⁻¹, 5×10⁻¹, 7.5×10⁻¹` em vez de `0.25, 0.50, 0.75`. Ponha `TRUE` se
quiser notação em tudo.

O y dos painéis `log2` fica sempre em número comum — um expoente de log2 escrito
em notação científica seria ilegível.

**Strips** viraram `k = 19` e `scaled = 500`, via `labeller`.

**Legenda em itálico** (`legend.text = element_text(face = "italic")`), que é a
convenção para nomes específicos latinos.

Aproveitei para trocar o `paste()` do título por `sprintf()`: o `paste` inseria
espaços e o título saía como `Chr01_Hap1 - jaccard ( normal )`. Agora sai
`Chr01_Hap1 - jaccard (normal)`.

## A paleta

A padrão do ggplot2 **reprovava** no teste de daltonismo. Com 6 pares, o verde
(`spontaneum × barberi`) e a mostarda (`spontaneum × robustum`) ficavam com
separação OKLab ΔE **4,0** em deuteranopia — indistinguíveis. O alvo é ≥ 8.

As novas foram construídas com matizes bem espalhados **e luminância
escalonada** — é a luminância que de fato compra separação em daltonismo, não a
matiz — e validadas em **todos** os pares, não só nos adjacentes:

| | pior ΔE protan/deutan | tritanopia | visão normal |
|---|---|---|---|
| 4 cores (espécies) | **13,1** | 13,2 | 17,6 |
| 6 cores (pares) | **10,2** | 13,3 | 17,1 |
| ggplot2 (4 / 6) | 6,3 / 4,0 | 10,5 / 5,1 | 18,5 / 15,2 |

```r
PALETA_ESPECIES <- c("#BE4743", "#6BCA70", "#0059A0", "#C66BBF")
PALETA_PARES    <- c("#DA605A", "#EAA01A", "#036819",
                     "#02B5B2", "#5373D5", "#984192")
```

Limitei o croma a 0,155: sem isso o otimizador entregava cores neon, com
métricas ainda melhores mas visual de marca-texto.

As cores são fixadas por **entidade** (`scale_colour_manual` sobre os níveis do
fator), não por ordem de aparição — então a mesma espécie recebe a mesma cor em
todos os 105 cromossomos, mesmo que alguma falte num arquivo.

Os strips perderam o itálico (`face = "bold"`), e a legenda ganhou o `S.`:
`S. officinarum`, e nos pares `S. spontaneum x S. officinarum`.

## Melhorias de leitura da imagem

Quatro mudanças que alteram **o que se vê**, não só a aparência.

### Ordem de desenho embaralhada (`EMBARALHAR <- TRUE`)

O ggplot desenha as séries na ordem dos níveis do fator. Nas regiões densas — e
com 6000 janelas por painel, quase todas são densas — a **última** espécie
desenhada cobre as anteriores. Isso dá a impressão falsa de que a primeira
espécie não tem sinal ali, quando ela só está por baixo.

`df_concat[sample.int(nrow(df_concat)), ]` embaralha as linhas antes de plotar,
então nenhuma série fica sistematicamente ocultada. É a diferença entre ver
quatro espécies se entrelaçando e ver uma só.

### Altura 12" em vez de 8" (`ALTURA <- 12`)

Com 3 linhas de facet, 8 polegadas davam ~2,2" por painel. O eixo y ficava
espremido a ponto de blocos de ancestralidade próximos se fundirem. A largura
continua 28".

### Transparência (`ALPHA <- 0.55`)

Onde os pontos se acumulam, a cor fica mais saturada. A densidade — quantas
janelas concordam naquele valor — passa a ser informação visível, em vez de uma
mancha chapada.

### E as chaves da legenda

Com `pointsize = 5`, o `scattermore` desenhava pontos minúsculos também na
legenda. `override.aes = list(size = 4, alpha = 1)` deixa as chaves legíveis,
inclusive impressas.

### Escala y livre por linha — opcional (`Y_LIVRE <- FALSE`)

Nos gráficos em log2, a linha `k = 7` usa cerca de 15% do espaço
vertical dela, enquanto `k = 31` precisa da faixa inteira. Com
`Y_LIVRE <- TRUE`, cada k ganha sua própria escala e a estrutura de `k = 7`
aparece.

**Se o objetivo é escolher k e scaled, deixe `FALSE`.** Com escalas diferentes
por linha, amplitudes de painéis distintos deixam de ser comparáveis, que é
justamente o que você quer medir.

### `RECORTE <- 0.005` — o meio-termo certo

O problema da escala única é que um punhado de pontos extremos define o eixo
para todos os painéis. Nos dados de teste, os 1% mais extremos do log2
consumiam **23% da altura**: os 99% restantes ficavam espremidos.

`RECORTE` põe os limites do eixo nos percentis `[0,5%, 99,5%]` calculados sobre
**todos os painéis juntos** — então continua sendo uma escala só, comparável,
mas sem o espaço morto. Os 99% dos dados ganham ~29% mais altura.

Usa `coord_cartesian(ylim=)`, que **recorta a vista** sem descartar dado.
`scale_y_continuous(limits=)` removeria os pontos de fora, mudando o que está
desenhado. E o script registra no log quantos pontos ficaram fora do recorte,
para você não perder o fato de silêncio:

```
[Chr01_Hap1] jaccard (log2): 1832 de 366000 pontos (0.50%) fora do recorte
```

Ponha `RECORTE <- 0` para ver a faixa inteira.

