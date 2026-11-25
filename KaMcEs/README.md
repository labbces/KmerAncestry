# KaMcEs

**K**-**M**er **A**n**c**estry: código, testes, dados e figuras do TCC *Ancestralidade genômica na cultivar poliploide de cana-de-açúcar SP80-3280* (ESALQ/CENA, USP, 2026).

O KaMcEs atribui a ancestralidade de cada trecho de um genoma pela contenção de *k-mers* em janelas deslizantes, comparadas com catálogos das espécies ancestrais de *Saccharum*.

## O que há em cada pasta

| Pasta | Conteúdo | Onde roda |
|---|---|---|
| [`pipeline/`](pipeline) | o KaMcEs: catálogos, janelas deslizantes, gráficos, moda e pinturas | cluster com SGE |
| [`testes/custo_computacional/`](testes/custo_computacional) | medição de tempo, memória e disco de KMC, FracMinHash, Sourmash e Branchwater | cluster com SGE |
| [`testes/iniciais/`](testes/iniciais) | primeiras versões dos catálogos e da janela deslizante | cluster com SGE |
| [`cluster/`](cluster) | scripts que resumem as saídas do KaMcEs em tabelas menores | cluster com SGE |
| [`pinturas/`](pinturas) | pinturas cromossômicas em SVG, da SP80-3280 e dos genomas de validação | – |
| [`analises/`](analises) | scripts, dados, figuras e tabelas do texto | computador pessoal |

## Como rodar

### Figuras e tabelas do TCC

Requisitos: Python 3.12 e R 4.6, com ggplot2, dplyr, tidyr, readr, stringr, scales, ggtext, fishualize e showtext.

```bash
cd analises
pip install -r requirements.txt
python executa_tudo.py                  # ou: python executa_tudo.py "caminho/do/Rscript"
```

Leva cerca de 1min30 e grava em `analises/figuras/` e `analises/tabelas/`. Na primeira vez, o R baixa a fonte IBM Plex Sans; sem internet, usa a padrão. Cada script também roda sozinho, respeitando a ordem dos números.

### KaMcEs

```bash
cd pipeline
cp config.sh.exemplo config.sh          # ajuste os caminhos
export SRA_PASSWORD='...'               # nunca guarde a senha no config.sh
./kamces setup                          # instala as dependências Python
./kamces doctor                         # confere o ambiente no nó de execução
```

Os comandos, na ordem do trabalho:

```bash
./kamces catalogs-ms                    # catálogos por espécie
./kamces hist                           # espectros de k-mers
./kamces filtrar                        # corta os k-mers de erro (30% do primeiro pico)
./kamces exclusivos                     # k-mers exclusivos de cada espécie
./kamces filter-TE                      # k-mers repetitivos (abundância > 100)
./kamces sliding                        # janelas deslizantes e índices
./kamces plots                          # gráficos por cromossomo
./kamces pre-rolling-mode               # espécie de maior contenção por janela
./kamces rolling-mode --porcentagem --w "5 10 20 25 30"
./kamces pintura --modo moda            # pinturas cromossômicas
```

A documentação completa, com todas as opções, está em [`pipeline/README.md`](pipeline/README.md).

## Scripts por etapa

A numeração das seções é a do TCC (Tabela 6). Os scripts de cada figura e tabela estão nas seções [Figuras](#figuras) e [Tabelas e números](#tabelas-e-números).

| Seção | Etapa | Comando | Scripts |
|---|---|---|---|
| 3.3 | Custo computacional | – | `kmc_test.sh`, `frac_min_test.sh`, `sour_test.sh`, `branchwater_test.sh` |
| 3.4.1 | Catálogos por espécie | `catalogs-ms` | `catalogs_ms.job`, `catalogs_ms_merge.job`, `catalogs.py`, `zips_ok.py`, `planejar_disco.py` |
| 3.4.1 | Derivação dos valores de *scaled* | `derivar` | `derivar.py` |
| 3.4.2 | Uniformização | `catalogs-ms --uniformizado` | `uniformizar.py`, `catalogs_ms_merge.job` |
| 3.4.2 | Ligação dos catálogos normalizados | `--normalizados` | `normalizados.py` |
| 3.4.3 | Espectros de *k-mers* | `hist` | `hist.job`, `hist_tabela.job`, `hist_kmers.py`, `hist_tabelas.py`, `hist_plano.py`, `hist_kmers.R` |
| 3.4.3 | Remoção de erros | `filtrar` | `filtrar.job`, `filtro_ck.py`, `filtrar_sig.py`, `sigfluxo.py` |
| 3.4.4 | *K-mers* exclusivos | `exclusivos` | `exclusivos.job`, `exclusivos.py`, `exclusivos_tabela.job` |
| 3.4.4 | *K-mers* repetitivos | `filter-TE` | `filter_te.job`, `filtrar.job`, `filtrar_sig.py` |
| 3.5 | Janela deslizante e índices | `sliding` | `sliding.job`, `sliding.py`, `plano_catalogo.py`, `checkrefs.py`, `corrente.sh`, `parquetio.py`, `catcache.py` |
| 3.6 | Testes iniciais | – | `genome_subset_test.py`, `branchwater_SP803280.sh`, `final_catalog.sh`, `index_calc.py`, `sliding_window_sourmash_similarity.py`, `optimized_sliding.py`, `sliding_corrigido.py`, `plot_chr_ancestry.py` |
| 3.6 | Gráficos dos índices | `plots` | `plots.job`, `plots.R` |
| 3.6 | Resumo da validação | – | `submeter.sh`, `job_resumo.sh`, `job_juntar.sh`, `resumo_validacao.R` |
| 3.7 | Espécie de maior contenção por janela | `pre-rolling-mode` | `pre_rolling_mode.job`, `pre_rolling_mode.py` |
| 3.7 | Moda móvel | `rolling-mode` | `rolling_mode.job`, `rolling_mode.py` |
| 3.7 | Pinturas cromossômicas | `pintura --modo moda` | `pintura.job`, `pintura_chromdraw.py`, `chromdraw.R` |
| 4.5 | Resumo das pinturas da SP80-3280 | – | `rodar_44.sh`, `resumo_44.job`, `resumo_44.py` |

Os scripts com comando estão em `pipeline/stages/`, e `corrente.sh`, `parquetio.py` e `catcache.py`, em `pipeline/lib/`. Os demais arquivos do `pipeline/` são de apoio: instalação, conferências, reparo e reenvio de tarefas.

## Pinturas cromossômicas

| Pasta | Genoma | SVG | Regra |
|---|---|---|---|
| `pinturas/SP80-3280/` | SP80-3280, 105 cromossomos | 214 | duas espécies: *S. officinarum* × *S. spontaneum* |
| `pinturas/validacao/LA_Purple/` | LA Purple (*S. officinarum*) | 672 | quatro espécies |
| `pinturas/validacao/NpX/` | Np-X (*S. spontaneum*) | 288 | quatro espécies |
| `pinturas/validacao/AP85-441/` | AP85-441 (*S. spontaneum*) | 60 | quatro espécies |

Cada SVG traz as cinco larguras da moda (5%, 10%, 20%, 25% e 30%). O nome segue `<cromossomo>_k<k>_sc<scaled>_w<janela>_d<salto>_pintura_moda.svg`, com passo de uma janela, ou `..._sem_passo.svg`, em blocos. Todas usam os catálogos de repetitivos uniformizados. Na validação há k = 19, 31 e 50; *scaled* = 100 e 200 só aparecem em parte dos cromossomos (e na cópia 14 do cromossomo 1 da SP80-3280).

## Figuras

Os scripts estão em `analises/scripts/` e as figuras, em `analises/figuras/`.

| Figura | Script | Dados (`analises/dados/`) |
|---|---|---|
| 1. Produção de culturas açucareiras | `01_figura01_producao.R` | `faostat_culturas.csv` |
| 2. Pedigree da SP80-3280 | `02_figura02_pedigree.py`, `pedigree_dados.py` | `pedigree/` |
| 9. Custo computacional | `03_figura09_custo.R` | `custo_computacional.csv` |
| 10. Histogramas de *k-mers* | `04_figura10_histogramas.R` | `hist/hist.tsv` |
| 11 a 14. Exclusivos e validação | `06_figuras11_14_tabela08.R` | `data_cena.csv`, `resumo_validacao/` |
| 15 a 17. Índices por janela | `07_figuras15_17.py` | `grades/` |
| 18. Pinturas do Chr03_Hap5 | `11_figuras18_19.py`, `comum_figuras.py` | `../pinturas/SP80-3280/` |
| 19. Pinturas dos 105 cromossomos | `11_figuras18_19.py`, `comum_figuras.py` | `../pinturas/SP80-3280/`, `resumo_44/` |

- A Figura 2 sai em duas paletas; a do TCC é `figura02_pedigree_original`.
- A Figura 19 do TCC é a `figura19_cariotipo_w20_passo`; a outra mostra os blocos sem passo.
- As Figuras 15 a 17 são recortes dos gráficos originais, porque as tabelas que os geraram não existem mais.
- As Figuras 3 a 8 e 20 não têm script aqui; os arquivos são os usados no texto:

| Figura | Arquivo | Origem |
|---|---|---|
| 3. Termo *k-mer* nas publicações | `figura03_scopus.png` | dados do SCOPUS (2026) |
| 4. *K-mers* e *sketches* | `figura04_kmers_sketches.png` | do autor |
| 5. Espectro de *k-mers* | `figura05_espectro.jpg` | adaptada de Jenike et al. (2025) |
| 6. Sequenciamento Illumina | `figura06_illumina.png` | feita com BioRender |
| 7. Cromossomos da SP80-3280 | `figura07_cromossomos_sp80.png` | Oliveira (2026) |
| 8. Janela deslizante | `figura08_janela_deslizante.png` | feita com BioRender |
| 20. Sintenia com a R570 | `figura20_sintenia_r570.png` e `.pdf` | GENESPACE |

## Tabelas e números

| Saída (`analises/tabelas/`) | Script | O que traz |
|---|---|---|
| `custo_razoes_k.csv`, `custo_razoes_input.csv` | `03_figura09_custo.R` | razões citadas na seção 4.1 |
| `tabela07.csv` | `05_tabela07.py` | primeiro pico, limiar e fração de *k-mers* de erro |
| `tabela08.csv` | `06_figuras11_14_tabela08.R` | acerto em todos os cromossomos de validação |
| `tabela09.csv` | `08_extrai_validacao.py`, `09_tabela09.py` | acerto depois da moda, por largura e modo |
| `tabela10.csv` | `10_tabela10.py` | composição da SP80-3280 por grupo de homologia |
| `contas_secao44.json` | `12_contas_secao44.py` | hashes por janela, Jaccard esperado, número de janelas |
| `numeros_tabela09.json`, `numeros_secao45.json` | `09_tabela09.py`, `10_tabela10.py` | demais números citados na seção 4.5 |

### Como os números foram obtidos

- **Acerto por janela:** porcentagem de janelas em que a espécie esperada tem a maior contenção; a média é entre cromossomos.
- **Margem:** mediana, entre janelas, da contenção da espécie esperada menos a da melhor concorrente.
- **Acerto após a moda:** fração do comprimento pintada com a espécie esperada, ponderada pelo comprimento, com as quatro espécies na pintura.
- **Composição da SP80-3280:** cada janela da moda vai para a maior proporção entre *S. officinarum* e *S. spontaneum*; iguais ficam como empate. Com passo, cada ponto é dividido conforme as janelas da moda que o cobrem. Largura de 20%.

## Pôster

```bash
pip install -r analises/scripts/poster/requirements_poster.txt
python analises/scripts/poster/executa_poster.py
```

As saídas vão para `analises/figuras/poster/`.

## Scripts do cluster

**Resumo da validação** (`cluster/resumo_validacao/`): copie os arquivos para `$BASE/scripts/resumo_validacao/`, com `BASE` igual à pasta do projeto.

```bash
export BASE=/caminho/do/projeto
bash submeter.sh
```

**Resumo das pinturas** (`cluster/resumo_pinturas/`): precisa do `rolling-mode` com as colunas `prop_`.

```bash
export KAMCES=/caminho/do/pipeline
bash rodar_44.sh conferir               # o que já existe e o que falta
bash rodar_44.sh testar                 # um cromossomo, sem fila
bash rodar_44.sh submeter               # tudo
```

## Limitações conhecidas

- `sour_test.sh` e `frac_min_test.sh` convertem o tempo com `$2-60` em vez de `$2*60` quando a execução passa de 1 hora. Os 52 tempos do Sourmash em `custo_computacional.csv` trazem esse efeito e estão subestimados.
- O `kamces` cita `bench.py`, `bench_ms.py` e `cache_catalogos.job`, que não fazem parte desta versão. Os comandos `bench`, `bench-ms` e `cache` não funcionam.
- Na pintura com passo, a borda de um trecho só com empate sai como uma diagonal que não está nos dados. Em 20%, só ocorre no Chr09_Hap5, que o `11_figuras18_19.py` redesenha.
- As pinturas dos 14 cromossomos fusionados não trazem centrômero; a Figura 19 usa os do resumo do cluster.
- *S. robustum* uniformizado não passa na regra do pico; o valor de 6x foi escolhido à mão.
- O catálogo completo de *S. barberi* em k = 31 e scaled = 200 tem um problema conhecido e é o usado na Figura 17.
- O nome dos arquivos de pintura de validação não informa o catálogo; assume-se repetitivos uniformizados.

## O que não está aqui

| Item | Motivo |
|---|---|
| Remoção de adaptadores e normalização com khmer (3.4.2) | scripts não localizados |
| Arquivo BED e sintenia com o GENESPACE (3.7) | scripts não localizados |
| CentIER e tidk (3.7) | programas externos; o KaMcEs lê as saídas |
| Catálogos, Parquets e tabelas completas | tamanho; ficam no cluster |
| Montagem da SP80-3280 e genomas de validação | ver as referências no TCC |
