# =============================================================================
# plots.R - graficos por cromossomo a partir dos Parquet do sliding
#
#   Rscript --vanilla plots.R <pasta_do_cromossomo> [<pasta_de_saida>]
#
# Le a pasta de UM cromossomo (um arquivo por k x scaled) como um unico
# dataset Arrow, gera os PNGs e compacta num zip.
#
# O QUE SAI, por cromossomo (padrao desde out/2026): os INDICES brutos -
#   contencao, jaccard, cosseno e bray-curtis, na escala bruta.
# As DISTANCIAS (jaccard_dist, cosine_dist, bray_curtis_dist = 1 - indice) e o
# log2 so saem quando pedidos: KAMCES_METRICAS / KAMCES_ESCALAS (o --metricas
# e o --escalas do ./kamces plots).
#
# Cor por reference_name (as quatro especies). Escala log2 com epsilon:
# log2(x + 1e-9), porque indice e distancia podem valer exatamente 0 e
# log2(0) tiraria o ponto da figura sem dizer nada.
#
# KAMCES_METRICAS e KAMCES_ESCALAS restringem o que sai; o --sample do driver
# restringe DE QUAIS cromossomos.
# =============================================================================

sink(tempfile())
options(warn = -1)

lib_dir <- Sys.getenv("R_ENV_DIR", "/Storage/data1/yuri.dantas/scripts/R_env")
.libPaths(c(lib_dir, .libPaths()))

pacotes <- c("scattermore", "ggplot2", "dplyr", "tidyr", "patchwork", "zip", "arrow")
faltando <- pacotes[!vapply(pacotes, requireNamespace, logical(1), quietly = TRUE)]
sink()

if (length(faltando) > 0) {
  # Mensagem util em vez do erro cru "nao ha nenhum pacote chamado 'ggplot2'"
  stop(sprintf(paste0(
    "Pacote(s) ausente(s) em %s:\n  %s\n\n",
    "Instale com:\n",
    "  .libPaths('%s')\n",
    "  install.packages(c(%s), lib='%s', dependencies=TRUE)\n\n",
    "Se a instalacao ja foi tentada, confira o log: install.packages() NAO\n",
    "aborta quando uma dependencia falha ao compilar - ele apenas avisa\n",
    "'had non-zero exit status' e segue adiante."),
    lib_dir, paste(faltando, collapse = ", "), lib_dir,
    paste(sprintf("'%s'", faltando), collapse = ", "), lib_dir), call. = FALSE)
}

sink(tempfile())
suppressPackageStartupMessages({
  library(scattermore, lib.loc = lib_dir)
  library(ggplot2,     lib.loc = lib_dir)
  library(dplyr,       lib.loc = lib_dir)
  library(tidyr,       lib.loc = lib_dir)
  library(patchwork,   lib.loc = lib_dir)
  library(zip,         lib.loc = lib_dir)
  library(arrow,       lib.loc = lib_dir)
})
sink()

# ---------------------------------------------------------------------------
# Aparencia (mexa aqui)
# ---------------------------------------------------------------------------
# A LINHA DE TENDENCIA tem tres modos (KAMCES_LINHA, ou ./kamces plots --linha):
#
#   movel   (padrao) MEDIANA MOVEL de SUAVIZAR_KB, com a BANDA p25-p75 das
#           janelas no mesmo trecho. Sem a nuvem de pontos: a banda mostra a
#           dispersao sem saturar.
#   faixa   o grafico anterior: nuvem de pontos + mediana por faixa fixa
#   pontos  so a nuvem
#
# MEDIANA MOVEL. Numa grade de centros espacados de SUAVIZAR_KB/5, cada centro
# junta as janelas com inicio a menos de SUAVIZAR_KB/2 dele e tira p25,
# mediana e p75. E uma janela deslizante sobre as janelas: cada trecho se
# sobrepoe 80% ao vizinho. A mediana segura degraus (a troca de um bloco de
# ancestralidade para outro continua um degrau, nao vira rampa) e nao e puxada
# por um punhado de janelas extremas.
#
# POR QUE 1 Mb. O painel tem ~2600 px para um cromossomo de ~100 Mb: cada
# pixel ja cobre ~40 kb. Com 50 kb a linha mudava de valor a cada pixel e
# saia tao serrilhada quanto a mediana por faixa antiga; com 1 Mb ela anda
# devagar o bastante para ler blocos de varios Mb, e um bloco so some se for
# menor que ~500 kb. Para olhar detalhe: --suavizar 200.
MODO_LINHA      <- "movel"
SUAVIZAR_KB     <- 1000   # largura da mediana movel (kb)
SUAVIZAR_PADRAO <- 1000   # o que nao entra no nome do arquivo
BANDA           <- TRUE   # FALSE (ou --sem-banda): so a linha
ALPHA_BANDA     <- 0.12   # as quatro bandas se sobrepoem; mais que isso vira
                          # uma mancha que esconde as linhas

# CAMADA HIBRIDA (modo faixa): nuvem fantasma + linha da mediana.
#
# Por que mudou: cada painel tem milhares de janelas por pixel de largura.
# Com pointsize 5 e alpha 0.55, as quatro especies se somavam e o resultado
# era um borrao cinza-marrom - nenhuma cor legivel, nenhuma tendencia visivel.
# Diminuir o ponto sozinho nao resolve (a densidade continua saturando), e
# aumentar a transparencia sozinho apaga tudo. A saida e separar as duas
# perguntas em duas camadas:
#   - a NUVEM (pontos minusculos, quase transparentes) mostra a DISPERSAO;
#   - a LINHA da mediana por bin de posicao mostra a TENDENCIA.
POINTSIZE <- 2          # ponto fantasma (era 5)
ALPHA     <- 0.10       # nuvem de fundo (era 0.55)

LINHA_MEDIANA   <- TRUE   # no modo faixa; os outros modos ajustam abaixo
BINS_X          <- 1200   # em quantas faixas o eixo x e dividido para a
                          # mediana. Mais bins = linha mais fiel e mais ruidosa
MIN_POR_BIN     <- 5      # bin com menos janelas que isso nao vira ponto da
                          # linha: evita degrau de ruido nas bordas
LINHA_ESPESSURA <- 0.75
LINHA_HALO      <- TRUE   # contorno branco sob a linha. Sobre uma nuvem densa,
                          # linha colorida sem halo some; com halo, le-se
                          # mesmo onde a nuvem esta mais escura
LARGURA   <- 28
ALTURA    <- 12         # polegadas (era 8). Com 3 linhas de facet, 8" davam
                        # ~2,2" por painel - o eixo y ficava espremido
EMBARALHAR <- TRUE      # ver nota junto ao df_plot
Y_LIVRE    <- FALSE     # DEIXE FALSO se o objetivo e comparar k e scaled entre
                        # si: com escalas diferentes por linha, amplitudes de
                        # paineis distintos deixam de ser comparaveis.
RECORTE    <- 0.005     # Escala UNICA (comparavel), mas com os limites do eixo
                        # y postos nos percentis [RECORTE, 1-RECORTE] de TODOS
                        # os paineis juntos. Alguns poucos pontos extremos
                        # deixam de esmagar o resto; a escala continua a mesma
                        # nos 9 paineis. 0 desliga o recorte.
LINHA_REF  <- TRUE      # marca a razao 1 (y=0 em log2)
EIXO_X_CIENTIFICO <- TRUE
EIXO_Y_CIENTIFICO <- TRUE     # nunca aplicado nos paineis log2
CIENTIFICO_SEMPRE <- FALSE    # TRUE = notacao tambem em valores pequenos
                              # (0.25 viraria 2.5 x 10^-1). Com FALSE, valores
                              # entre 1e-3 e 1e4 saem como numero comum.

# O ./kamces plots repassa as escolhas por ambiente; vazio = o que esta acima.
.modo_env <- trimws(Sys.getenv("KAMCES_LINHA", ""))
if (nzchar(.modo_env)) MODO_LINHA <- .modo_env
if (!(MODO_LINHA %in% c("movel", "faixa", "pontos")))
  stop(sprintf("KAMCES_LINHA='%s': use movel, faixa ou pontos", MODO_LINHA),
       call. = FALSE)
.suav_env <- suppressWarnings(as.numeric(Sys.getenv("KAMCES_SUAVIZAR", "")))
if (is.finite(.suav_env)) SUAVIZAR_KB <- .suav_env
if (!is.finite(SUAVIZAR_KB) || SUAVIZAR_KB <= 0)
  stop(sprintf("KAMCES_SUAVIZAR='%s': use a largura em kb, maior que zero",
               Sys.getenv("KAMCES_SUAVIZAR", "")), call. = FALSE)
if (identical(Sys.getenv("KAMCES_BANDA", ""), "nao")) BANDA <- FALSE
LINHA_MEDIANA <- LINHA_MEDIANA && MODO_LINHA == "faixa"

# O que foi trocado entra no nome do PNG e do zip: a figura de um modo nao
# sobrescreve a de outro, e da para comparar as duas lado a lado.
SUFIXO_LINHA <- if (MODO_LINHA == "movel") {
  paste0(if (SUAVIZAR_KB != SUAVIZAR_PADRAO)
           sprintf("_movel%skb", format(SUAVIZAR_KB, trim = TRUE)) else "",
         if (BANDA) "" else "_sem-banda")
} else {
  paste0("_", MODO_LINHA)
}

# Notacao cientifica de verdade: 6 x 10^7, com o expoente sobrescrito.
# Devolve uma EXPRESSAO - e o que o ggplot precisa para desenhar o
# sobrescrito. Uma string sairia literalmente como "10^7".
rotulo_cientifico <- function(x) {
  # ATENCAO: esta funcao PRECISA devolver exatamente um elemento por quebra.
  # A versao anterior fazia parse(text = "") para quebras NA, e parse("")
  # devolve uma expressao de comprimento ZERO - o vetor de rotulos encolhia
  # silenciosamente e o ggplot2 abortava com
  #   "`breaks` and `labels` have different lengths".
  # Por isso montamos uma LISTA (um slot por quebra, sempre) em vez de
  # concatenar expressoes.
  texto <- vapply(x, function(v) {
    if (!is.finite(v)) return(NA_character_)
    if (v == 0)        return("0")
    if (!CIENTIFICO_SEMPRE && abs(v) >= 1e-3 && abs(v) < 1e4) {
      return(format(v, trim = TRUE, scientific = FALSE, drop0trailing = TRUE))
    }
    e <- floor(log10(abs(v)))
    m <- signif(v / 10^e, 3)
    # signif() pode arredondar 9.999 para 10: renormaliza para nao sair
    # "10 x 10^3" em vez de "1 x 10^4".
    if (is.finite(m) && abs(m) >= 10) { m <- m / 10; e <- e + 1 }
    if (isTRUE(all.equal(abs(m), 1))) {
      if (m < 0) sprintf("-10^{%d}", e) else sprintf("10^{%d}", e)
    } else {
      sprintf("%s %%*%% 10^{%d}",
              format(m, trim = TRUE, drop0trailing = TRUE), e)
    }
  }, character(1), USE.NAMES = FALSE)

  lapply(texto, function(s) {
    if (is.na(s) || !nzchar(s)) return("")
    expr <- tryCatch(parse(text = s), error = function(e) NULL)
    if (is.null(expr) || length(expr) != 1L) return(s)
    expr[[1]]
  })
}

# ---------------------------------------------------------------------------
# Paleta segura para daltonismo
#
# A padrao do ggplot2 reprovava: com 6 pares, verde e mostarda ficavam com
# separacao OKLab dE 4.0 em deuteranopia - indistinguiveis. Estas foram
# construidas com matizes bem espalhados E luminancia escalonada (e a
# luminancia que de fato compra separacao em daltonismo), depois validadas
# em TODOS os pares, nao so nos adjacentes:
#
#            pior dE (protan/deutan)   tritanopia   visao normal
#   4 cores           13.1                13.2          17.6
#   6 cores           10.2                13.3          17.1
#   (ggplot2)      6.3 / 4.0            10.5 / 5.1    18.5 / 15.2
#
# O alvo e dE >= 8. Ordem das cores segue a ordem das especies/pares.
# COR POR ESPECIE, E NAO POR POSICAO.
#
# As referencias podem vir de tres conjuntos: {especie}, {especie}_uniformizado
# ou {especie}_valid. Atribuir as cores pela ORDEM dos niveis funcionava por
# acidente enquanto eram sempre as mesmas 4 especies em ordem alfabetica - e
# quebrava calado no conjunto de validacao, que tem so DUAS referencias:
# officinarum_valid ficava com o vermelho do barberi. Aqui a cor sai da raiz
# do nome, entao a mesma especie tem a mesma cor nos tres conjuntos.
PALETA_ESPECIES <- c("barberi"     = "#BE4743",
                     "officinarum" = "#6BCA70",
                     "robustum"    = "#0059A0",
                     "spontaneum"  = "#C66BBF")
EXTRA_COR <- "#555555"    # rotulo que nao casa com nenhuma especie conhecida

raiz_especie <- function(n) {
  b <- names(PALETA_ESPECIES)[vapply(names(PALETA_ESPECIES),
                                     function(x) startsWith(n, x), logical(1))]
  if (length(b) > 0) b[1] else n
}
variante_especie <- function(n) {
  r <- raiz_especie(n)
  if (identical(r, n)) "" else sub("^_", "", substring(n, nchar(r) + 1))
}

# "officinarum" -> "S. officinarum"; "officinarum_valid" -> "S. officinarum
# (validacao)"; "a x b" -> "S. a x S. b"
abreviar_especie <- function(x) {
  vapply(as.character(x), function(v) {
    if (grepl("[x\u00d7]", v)) {
      partes <- trimws(strsplit(v, "[x\u00d7]")[[1]])
      partes <- partes[nzchar(partes)]
      if (length(partes) == 0) return(v)
      return(paste(paste0("S. ", partes), collapse = " x "))
    }
    r <- raiz_especie(v); vr <- variante_especie(v)
    # NAO use switch(vr, "" = ...): em R um argumento de NOME VAZIO e erro de
    # PARSE ("tentativa de usar um nome de variavel com comprimento zero"), e
    # o arquivo inteiro deixa de carregar. O caso vazio sai antes do switch.
    sufixo <- if (!nzchar(vr)) "" else switch(vr,
                "valid"        = " (validação)",
                "uniformizado" = " (uniformizado)",
                "uniformizado_filtrado_exclusivos" = " (exclusivos)",
                "normalizado"  = " (normalizado)",
                "normalizado_filtrado_exclusivos" = " (exclusivos do normalizado)",
                "uniformizado_filtrado_repetitivo" = " (repetitivos)",
                "normalizado_filtrado_repetitivo" = " (repetitivos do normalizado)",
                paste0(" (", vr, ")"))
    paste0("S. ", r, sufixo)
  }, character(1), USE.NAMES = FALSE)
}

# Strips do facet como "k = 19" e "scaled = 500"
rotulos_facet <- labeller(
  ksize         = function(x) paste0("k = ", x),
  common_scaled = function(x) paste0("scaled = ", x)
)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("uso: plots.R <pasta_do_cromossomo> [<pasta_de_saida>]")

target_dir   <- args[1]
chr_hap_name <- basename(target_dir)
output_base_dir <- if (length(args) >= 2) args[2] else
  "/Storage/data1/yuri.dantas/data/Chr_SP_graficos_brutos"
if (!dir.exists(output_base_dir)) dir.create(output_base_dir, recursive = TRUE)

# ---------------------------------------------------------------------------
# 1. Mapeamento via Arrow
# ---------------------------------------------------------------------------
# Passamos a LISTA de arquivos, e nao a pasta. Apontar o open_dataset para um
# diretorio faz o Arrow tentar ler tudo que houver ali dentro - inclusive um
# .csv perdido, e ai o erro e "Parquet magic bytes not found in footer".
parquet_files <- list.files(target_dir, pattern = "\\.parquet$",
                            full.names = TRUE, recursive = FALSE)
parquet_files <- parquet_files[!startsWith(basename(parquet_files), ".")]
todos_parquet <- parquet_files

# A JANELA (./kamces plots --w/--d; padrao, a do config). Entram so os
# <cromossomo>_k<k>_sc<scaled>_w<w>_d<d>.parquet desta janela: duas janelas na
# mesma grade dariam paineis de resolucoes diferentes lado a lado, com a mesma
# cara. A janela vai no nome do zip e de cada PNG.
.jw <- trimws(Sys.getenv("KAMCES_W", ""))
.jd <- trimws(Sys.getenv("KAMCES_D", ""))
JANELA_SUF <- if (nzchar(.jw) && nzchar(.jd)) sprintf("_w%s_d%s", .jw, .jd) else ""
janela_do_nome <- function(f) {
  b <- basename(f)
  ifelse(grepl("_w[0-9]+_d[0-9]+\\.parquet$", b),
         sub("^.*(_w[0-9]+_d[0-9]+)\\.parquet$", "\\1", b), "")
}
pb_legivel <- function(x) {
  x <- as.numeric(x)
  if (x >= 1e6 && x %% 1e6 == 0) {
    sprintf("%d Mb", as.integer(x / 1e6))
  } else if (x >= 1e3 && x %% 1e3 == 0) {
    sprintf("%d kb", as.integer(x / 1e3))
  } else {
    sprintf("%d pb", as.integer(x))
  }
}
ROTULO_JANELA <- if (nzchar(JANELA_SUF))
  sprintf(" - janela %s, passo %s", pb_legivel(.jw), pb_legivel(.jd)) else ""
.janelas <- janela_do_nome(parquet_files)
if (nzchar(JANELA_SUF)) {
  .fora <- sum(.janelas != JANELA_SUF)
  parquet_files <- parquet_files[.janelas == JANELA_SUF]
  if (.fora > 0)
    message(sprintf("[%s] janela %s: %d arquivo(s) de outra janela (ou de nome antigo, sem _w_d) ficam de fora",
                    chr_hap_name, JANELA_SUF, .fora))
  if (length(parquet_files) == 0) {
    .tem <- unique(ifelse(nzchar(.janelas), .janelas, "(sem _w_d: ./kamces renomear-janelas)"))
    stop(sprintf("nenhum .parquet da janela %s em %s (a pasta tem: %s)", JANELA_SUF,
                 target_dir, if (length(.tem)) paste(.tem, collapse = ", ") else "nada"),
         call. = FALSE)
  }
} else if (length(unique(.janelas)) > 1) {
  stop(sprintf("%s tem mais de uma janela (%s): diga qual com KAMCES_W e KAMCES_D",
               target_dir, paste(unique(ifelse(nzchar(.janelas), .janelas, "(sem _w_d)")),
                                 collapse = ", ")), call. = FALSE)
}
da_janela <- parquet_files

# KAMCES_KS="19 31" (./kamces plots --ks "19 31"): so esses k entram na grade.
# O filtro e pelo NOME do arquivo (<cromossomo>_k<k>_sc<scaled>.parquet), antes
# de abrir qualquer coisa - um k que ainda nao terminou nem chega a ser lido.
ks_pedidos <- trimws(unlist(strsplit(Sys.getenv("KAMCES_KS", ""), "[ ,]+")))
ks_pedidos <- ks_pedidos[nzchar(ks_pedidos)]
padrao_k <- NULL
if (length(ks_pedidos) > 0) {
  if (any(!grepl("^[0-9]+$", ks_pedidos)))
    stop(sprintf("KAMCES_KS aceita so numeros (recebi: %s)",
                 paste(ks_pedidos, collapse = " ")), call. = FALSE)
  padrao_k <- sprintf("_k(%s)_sc[0-9]+(_w[0-9]+_d[0-9]+)?\\.parquet",
                      paste(ks_pedidos, collapse = "|"))
  parquet_files <- parquet_files[grepl(paste0(padrao_k, "$"), basename(parquet_files))]
  message(sprintf("[%s] KAMCES_KS=%s: %d de %d arquivo(s) entram na grade",
                  chr_hap_name, paste(ks_pedidos, collapse = ","),
                  length(parquet_files), length(da_janela)))
}
# KAMCES_SCALEDS="500" (./kamces plots --scaleds 500): so esses scaled entram na
# grade (as colunas do facet). Tambem pelo NOME: o scaled de uma rodada antiga,
# na mesma pasta e com a mesma janela, nem chega a ser lido.
scs_pedidos <- trimws(unlist(strsplit(Sys.getenv("KAMCES_SCALEDS", ""), "[ ,]+")))
scs_pedidos <- scs_pedidos[nzchar(scs_pedidos)]
padrao_sc <- NULL
if (length(scs_pedidos) > 0) {
  if (any(!grepl("^[0-9]+$", scs_pedidos)))
    stop(sprintf("KAMCES_SCALEDS aceita so numeros (recebi: %s)",
                 paste(scs_pedidos, collapse = " ")), call. = FALSE)
  padrao_sc <- sprintf("_k[0-9]+_sc(%s)(_w[0-9]+_d[0-9]+)?\\.parquet",
                       paste(scs_pedidos, collapse = "|"))
  antes_sc <- length(parquet_files)
  parquet_files <- parquet_files[grepl(paste0(padrao_sc, "$"), basename(parquet_files))]
  message(sprintf("[%s] KAMCES_SCALEDS=%s: %d de %d arquivo(s) entram na grade",
                  chr_hap_name, paste(scs_pedidos, collapse = ","),
                  length(parquet_files), antes_sc))
}

# Partes nao consolidadas: o sliding.py grava em <arquivo>.parquet.parts/ e so
# depois funde tudo no arquivo final, apagando a pasta. Se ela AINDA existe, a
# combinacao correspondente nao terminou - e o .parquet final, se houver, esta
# incompleto. Isso nao gera erro nenhum na leitura: o grafico simplesmente sai
# cobrindo um pedaco do cromossomo, e e facil confundir com biologia.
sobras <- list.dirs(target_dir, recursive = FALSE, full.names = FALSE)
sobras <- sobras[grepl("\\.parts$", sobras)]
# com --ks, as partes de um k que ficou de fora nao interessam a este grafico;
# as de outra janela, tambem nao
if (!is.null(padrao_k)) sobras <- sobras[grepl(paste0(padrao_k, "\\.parts$"), sobras)]
if (!is.null(padrao_sc)) sobras <- sobras[grepl(paste0(padrao_sc, "\\.parts$"), sobras)]
if (nzchar(JANELA_SUF)) sobras <- sobras[endsWith(sobras, paste0(JANELA_SUF, ".parquet.parts"))]
if (length(sobras) > 0) {
  message(sprintf("[%s] ATENCAO: %d pasta(s) de partes NAO consolidadas (%s). Essas combinacoes estao incompletas - rode ./kamces refazer.",
                  chr_hap_name, length(sobras),
                  paste(utils::head(sobras, 5), collapse = ", ")))
}

if (length(parquet_files) == 0 && !is.null(padrao_sc)) {
  stop(sprintf("nenhum .parquet de %sscaled = %s em %s (a pasta tem %d .parquet desta janela)",
               if (!is.null(padrao_k)) paste0("k = ", paste(ks_pedidos, collapse = ", "), " e ")
               else "",
               paste(scs_pedidos, collapse = ", "), target_dir, length(da_janela)),
       call. = FALSE)
}
if (length(parquet_files) == 0 && !is.null(padrao_k)) {
  stop(sprintf("nenhum .parquet de k = %s em %s (a pasta tem %d .parquet de outros k)",
               paste(ks_pedidos, collapse = ", "), target_dir, length(da_janela)),
       call. = FALSE)
}
if (length(parquet_files) == 0) {
  outros <- list.files(target_dir)
  stop(sprintf(paste0(
    "nenhum .parquet em %s\n",
    "  a pasta contem: %s\n",
    "  se ai houver .csv, o estagio anterior gravou no formato errado."),
    target_dir,
    if (length(outros)) paste(utils::head(outros, 8), collapse = ", ") else "(vazia)"),
    call. = FALSE)
}

intrusos <- setdiff(list.files(target_dir), basename(todos_parquet))
intrusos <- intrusos[!startsWith(intrusos, ".")]
if (length(intrusos) > 0) {
  message(sprintf("[%s] ignorando %d arquivo(s) que nao sao .parquet: %s",
                  chr_hap_name, length(intrusos),
                  paste(utils::head(intrusos, 5), collapse = ", ")))
}

# Cobertura por arquivo. So o numero de linhas do rodape de cada Parquet -
# nao le dado nenhum. Um arquivo com muito menos linhas que os irmaos e um job
# que morreu no meio; sem este aviso isso aparecia so como um painel curto no
# grafico, indistinguivel de um efeito real.
linhas_por_arq <- vapply(parquet_files, function(f) {
  n <- tryCatch(as.numeric(arrow::ParquetFileReader$create(f)$num_rows),
                error = function(e) NA_real_)
  if (!is.finite(n))
    n <- tryCatch(as.numeric(nrow(arrow::open_dataset(f, format = "parquet"))),
                  error = function(e) NA_real_)
  n
}, numeric(1))
if (any(is.finite(linhas_por_arq))) {
  ref <- max(linhas_por_arq, na.rm = TRUE)
  curtos <- which(is.finite(linhas_por_arq) & linhas_por_arq < 0.9 * ref)
  for (i in curtos) {
    message(sprintf("[%s] INCOMPLETO: %s tem %s linhas (%.1f%% do maior arquivo da pasta)",
                    chr_hap_name, basename(parquet_files[i]),
                    format(linhas_por_arq[i], big.mark = ".", decimal.mark = ",",
                           scientific = FALSE),
                    100 * linhas_por_arq[i] / ref))
  }
  if (length(curtos) > 0)
    message(sprintf("[%s] %d de %d combinacoes incompletas - o grafico sai com paineis curtos. Rode ./kamces refazer antes de usar para escolher k/scaled.",
                    chr_hap_name, length(curtos), length(parquet_files)))
}

ds <- arrow::open_dataset(parquet_files, format = "parquet")
existing_cols <- names(ds)

get_col <- function(cols, candidates) {
  hit <- intersect(candidates, cols)
  if (length(hit) > 0) hit[1] else NA_character_
}

fonte <- "sliding"

col_color <- get_col(existing_cols, c("reference_name", "comparison_file"))
if (is.na(col_color)) stop("nao encontrei a coluna de agrupamento (reference_name)")

# INDICES e DISTANCIAS, os dois lados de cada metrica. O sliding grava os dois
# (distancia = 1 - indice): o indice responde "quanto se parecem" e a
# distancia "quanto se afastam" - a mesma informacao, mas a segunda separa
# melhor o que esta perto de 1. Desde out/2026 so os indices saem por padrao;
# as colunas de distancia continuam lidas para o KAMCES_METRICAS=..._dist.
col_jaccard      <- get_col(existing_cols, c("jaccard_similarity", "jaccard"))
col_jaccard_d    <- get_col(existing_cols, c("jaccard_distance"))
col_cosine       <- get_col(existing_cols, c("cosine_similarity", "cosine"))
col_cosine_d     <- get_col(existing_cols, c("cosine_distance"))
col_bray         <- get_col(existing_cols, c("bray_curtis_similarity", "bray_curtis"))
col_bray_d       <- get_col(existing_cols, c("bray_curtis_distance"))

# CONTENCAO (so existe na fonte 'similaridades').
#
# Jaccard, Sorensen e cosseno comparam DOIS conjuntos como se fossem
# comparaveis em tamanho. Aqui eles nao sao, nem de longe: a janela tem
# dezenas de hashes (10 kb / scaled) e o catalogo de uma especie tem dezenas
# de MILHOES. A uniao e praticamente o catalogo inteiro, entao a similaridade
# fica minuscula para TODAS as especies - e o pouco que sobra de diferenca
# entre elas responde mais ao tamanho de cada catalogo do que a ancestralidade.
# E por isso que os paineis de k=19 e k=31 vivem entre 2^-10 e 2^-15.
#
# window_containment_in_reference = |janela ∩ catalogo| / |janela|
#
# ou seja: que fracao dos k-mers DESTA JANELA aparece no catalogo daquela
# especie. O tamanho do catalogo sai do denominador, e a pergunta passa a ser
# a que de fato interessa para ancestralidade.
col_contencao <- get_col(existing_cols, c("window_containment_in_reference"))
col_max_cont  <- get_col(existing_cols, c("max_containment"))

# Janela sem nenhum hash (trecho de N no FASTA) mede 0 com todas as especies:
# e falta de dado, nao similaridade zero. A mediana movel deixa essas de fora;
# os modos faixa e pontos continuam como eram.
col_nhash <- if (MODO_LINHA == "movel")
  get_col(existing_cols, c("window_hash_count")) else NA_character_

cols_to_select <- unique(na.omit(c("start_1based", "ksize", "common_scaled",
                                   col_nhash,
                                   col_color, col_contencao, col_max_cont,
                                   col_jaccard, col_jaccard_d,
                                   col_cosine,  col_cosine_d,
                                   col_bray,    col_bray_d)))
cols_to_select <- intersect(cols_to_select, existing_cols)

# Le do disco apenas estas colunas. Em Parquet isso e leitura colunar de
# verdade: as demais colunas nao saem do arquivo.
df_concat <- ds %>%
  dplyr::select(dplyr::all_of(cols_to_select)) %>%
  dplyr::collect()

if (nrow(df_concat) == 0) {
  message(sprintf("[%s] dataset vazio, nada a plotar", chr_hap_name))
  quit(save = "no", status = 0)
}
if (!("start_1based" %in% names(df_concat)))
  stop(sprintf("coluna 'start_1based' ausente em %s - sem eixo x", target_dir))

# Fator com niveis ordenados: garante que a mesma especie receba a mesma cor
# em todos os cromossomos, mesmo que alguma falte num arquivo.
df_concat[[col_color]] <- factor(df_concat[[col_color]],
                                 levels = sort(unique(as.character(df_concat[[col_color]]))))

# ksize e common_scaled como fator ordenado numericamente: sem isso o facet
# ordenaria 1000 antes de 200 e antes de 500 (ordem lexicografica).
if ("ksize" %in% names(df_concat))
  df_concat$ksize <- factor(df_concat$ksize,
                            levels = sort(unique(as.numeric(df_concat$ksize))))
if ("common_scaled" %in% names(df_concat))
  df_concat$common_scaled <- factor(df_concat$common_scaled,
                                    levels = sort(unique(as.numeric(df_concat$common_scaled))))

# Bin do eixo x: calculado UMA vez, porque a grade de posicoes e a mesma para
# as 8 metricas. O centro do bin vira o x da linha da mediana.
if (LINHA_MEDIANA) {
  .x0 <- min(df_concat$start_1based, na.rm = TRUE)
  .x1 <- max(df_concat$start_1based, na.rm = TRUE)
  .larg <- (.x1 - .x0) / BINS_X
  if (!is.finite(.larg) || .larg <= 0) {
    LINHA_MEDIANA <- FALSE
  } else {
    .idx <- pmin(floor((df_concat$start_1based - .x0) / .larg), BINS_X - 1)
    df_concat$.binx <- .x0 + (.idx + 0.5) * .larg
    rm(.idx)
  }
}

# MEDIANA MOVEL: a ordem e a grade saem UMA vez, porque sao as mesmas para as
# 14 figuras. A ordem junta as janelas de cada serie (k, scaled, especie), em
# ordem de posicao; a grade de centros e comum a todas as series, entao os
# pontos das quatro especies caem nos mesmos x.
if (MODO_LINHA == "movel") {
  LARGURA_PB <- SUAVIZAR_KB * 1000
  .nS  <- nlevels(df_concat$common_scaled)
  .nE  <- nlevels(df_concat[[col_color]])
  .gid <- ((as.integer(df_concat$ksize) - 1L) * .nS +
           (as.integer(df_concat$common_scaled) - 1L)) * .nE +
          as.integer(df_concat[[col_color]])
  .ord <- order(.gid, df_concat$start_1based)
  .r   <- rle(.gid[.ord])
  .fim <- cumsum(.r$lengths)
  .ini <- .fim - .r$lengths + 1L
  rm(.gid, .r)
  .x0 <- as.numeric(min(df_concat$start_1based, na.rm = TRUE))
  .x1 <- as.numeric(max(df_concat$start_1based, na.rm = TRUE))
  .grade <- seq(.x0, max(.x0, .x1), by = LARGURA_PB / 5)
  .com_hash <- NULL
  if (!is.na(col_nhash) && col_nhash %in% names(df_concat)) {
    # NA = arquivo de uma versao do sliding sem a coluna (o open_dataset pega
    # o esquema do primeiro arquivo e completa os outros com NA): na duvida a
    # janela FICA. So sai quem se sabe que nao tem hash.
    .com_hash <- is.na(df_concat[[col_nhash]]) | df_concat[[col_nhash]] > 0
    if (!all(.com_hash))
      message(sprintf("[%s] %.2f%% das janelas sem nenhum hash (trecho de N): ficam fora da mediana movel",
                      chr_hap_name, 100 * mean(!.com_hash)))
  }
  message(sprintf("[%s] linha: mediana movel de %s kb, %d centros por serie%s",
                  chr_hap_name, format(SUAVIZAR_KB, trim = TRUE), length(.grade),
                  if (BANDA) ", com a banda p25-p75" else ", sem banda"))
}

# Mediana movel de UMA metrica, para todas as series de uma vez. Para cada
# centro c da grade, as janelas com inicio em [c - L/2, c + L/2] dao p25,
# mediana e p75 (quantile tipo 7, o padrao do R). Centro com menos de
# MIN_POR_BIN janelas vira buraco: a linha e a banda quebram ali em vez de
# ligar as duas margens com uma reta - e o que acontece num trecho grande de N.
mediana_movel <- function(y_todos) {
  partes <- vector("list", length(.ini))
  for (gi in seq_along(.ini)) {
    idx <- .ord[.ini[gi]:.fim[gi]]
    x <- as.numeric(df_concat$start_1based[idx])
    y <- y_todos[idx]
    ok <- is.finite(y) & is.finite(x)
    if (!is.null(.com_hash)) ok <- ok & .com_hash[idx]
    if (sum(ok) < MIN_POR_BIN) next
    i1 <- idx[1]
    x <- x[ok]; y <- y[ok]
    # x ja esta em ordem (a .ord ordena por posicao dentro da serie)
    lo <- findInterval(.grade - LARGURA_PB / 2, x, left.open = TRUE) + 1L
    hi <- findInterval(.grade + LARGURA_PB / 2, x)
    q  <- matrix(NA_real_, nrow = length(.grade), ncol = 3)
    for (j in which(hi - lo + 1L >= MIN_POR_BIN))
      q[j, ] <- stats::quantile(y[lo[j]:hi[j]], c(0.25, 0.5, 0.75), names = FALSE)
    vale <- !is.na(q[, 2])
    if (!any(vale)) next
    m <- sum(vale)
    partes[[gi]] <- data.frame(
      ksize         = rep(df_concat$ksize[i1], m),
      common_scaled = rep(df_concat$common_scaled[i1], m),
      grp_          = rep(df_concat[[col_color]][i1], m),
      x             = .grade[vale],
      lo            = q[vale, 1],
      med           = q[vale, 2],
      hi            = q[vale, 3],
      trecho        = cumsum(!vale)[vale])
  }
  partes <- partes[!vapply(partes, is.null, logical(1))]
  if (length(partes) == 0) return(NULL)
  saida <- do.call(rbind, partes)
  names(saida)[names(saida) == "grp_"] <- col_color
  saida
}

# ---------------------------------------------------------------------------
# 2. Tema (inalterado)
# ---------------------------------------------------------------------------
tema_tcc <- theme_minimal(base_size = 14) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(colour = "grey85", linewidth = 0.45),
    strip.background = element_rect(fill = "#353535", colour = NA),
    strip.text = element_text(colour = "white", face = "bold", size = 13),
    axis.title = element_text(face = "bold", size = 13),
    axis.text.y = element_text(colour = "black", size = 11),
    axis.text.x = element_text(colour = "black", size = 10, angle = 45, hjust = 1),
    legend.position = "bottom",
    legend.title = element_text(face = "bold"),
    legend.text = element_text(face = "italic"),
    plot.title = element_text(face = "bold", size = 17, hjust = 0.5)
  )

# CONTENCAO primeiro: e a metrica que responde "de que especie e esta janela"
# quando janela e catalogo tem tamanhos incomparaveis. As demais continuam
# saindo - servem para comparar k e scaled - mas nao leia ancestralidade
# direto delas.
# ---------------------------------------------------------------------------
# Filtro de metricas e escalas
#
# Cada entrada do metrics_map e um PNG de 8400x3600 px. Rodar as 14 nos 105
# cromossomos e caro em tempo e em disco quando so uma interessa. As duas
# variaveis de ambiente abaixo restringem o que sai, sem editar o script:
#
#   KAMCES_METRICAS=contencao              (ou "contencao,jaccard")
#   KAMCES_ESCALAS=normal                  (ou "log2", ou as duas)
#
# Vazio = o padrao: os quatro indices, na escala bruta (normal). As distancias
# e o log2 so com o nome: KAMCES_METRICAS=jaccard_dist, KAMCES_ESCALAS=log2.
filtro_de <- function(variavel) {
  bruto <- Sys.getenv(variavel, "")
  if (!nzchar(trimws(bruto))) return(NULL)
  itens <- trimws(unlist(strsplit(bruto, "[,;[:space:]]+")))
  itens <- itens[nzchar(itens)]
  if (length(itens) == 0) NULL else itens
}
METRICAS_PEDIDAS <- filtro_de("KAMCES_METRICAS")
ESCALAS_PEDIDAS  <- filtro_de("KAMCES_ESCALAS")

# Nome = metrica + lado. O "_dist" no nome e o que deixa o KAMCES_METRICAS
# escolher so os indices, so as distancias, ou um par especifico:
#   KAMCES_METRICAS=contencao,jaccard          so os indices desses dois
#   KAMCES_METRICAS=jaccard_dist,cosine_dist   so essas distancias
# A contencao nao tem coluna de distancia no sliding: ela e, por construcao,
# uma fracao da janela, e "1 - contencao" nao acrescenta leitura nenhuma.
metrics_map <- list(
  list(col = col_contencao,  name = "contencao",        scale = "normal"),
  list(col = col_contencao,  name = "contencao",        scale = "log2"),
  list(col = col_jaccard,    name = "jaccard",          scale = "normal"),
  list(col = col_jaccard,    name = "jaccard",          scale = "log2"),
  list(col = col_cosine,     name = "cosine",           scale = "normal"),
  list(col = col_cosine,     name = "cosine",           scale = "log2"),
  list(col = col_bray,       name = "bray_curtis",      scale = "normal"),
  list(col = col_bray,       name = "bray_curtis",      scale = "log2"),
  list(col = col_jaccard_d,  name = "jaccard_dist",     scale = "normal"),
  list(col = col_jaccard_d,  name = "jaccard_dist",     scale = "log2"),
  list(col = col_cosine_d,   name = "cosine_dist",      scale = "normal"),
  list(col = col_cosine_d,   name = "cosine_dist",      scale = "log2"),
  list(col = col_bray_d,     name = "bray_curtis_dist", scale = "normal"),
  list(col = col_bray_d,     name = "bray_curtis_dist", scale = "log2")
)
# Metrica cuja coluna nao existe neste Parquet sai da lista em silencio - e o
# que acontece com um arquivo gravado por uma versao anterior do sliding.
metrics_map <- Filter(function(m) !is.na(m$col) && m$col %in% existing_cols,
                      metrics_map)
if (length(metrics_map) == 0)
  stop("nenhuma das colunas de metrica existe neste Parquet", call. = FALSE)

# Aplica o filtro AQUI, depois de o metrics_map existir: assim a mensagem de
# erro pode listar os nomes validos de verdade, em vez de uma lista escrita a
# mao que envelheceria junto com o script.
nomes_validos <- unique(vapply(metrics_map, function(m) m$name, character(1)))
INDICES_BRUTOS <- c("contencao", "jaccard", "cosine", "bray_curtis")
if (is.null(METRICAS_PEDIDAS)) {
  metrics_map <- Filter(function(m) m$name %in% INDICES_BRUTOS, metrics_map)
} else {
  desconhecidas <- setdiff(METRICAS_PEDIDAS, nomes_validos)
  if (length(desconhecidas) > 0)
    stop(sprintf("KAMCES_METRICAS: metrica(s) desconhecida(s): %s\n  validas: %s",
                 paste(desconhecidas, collapse = ", "),
                 paste(nomes_validos, collapse = ", ")), call. = FALSE)
  metrics_map <- Filter(function(m) m$name %in% METRICAS_PEDIDAS, metrics_map)
}
if (is.null(ESCALAS_PEDIDAS)) {
  metrics_map <- Filter(function(m) m$scale == "normal", metrics_map)
} else {
  desconhecidas <- setdiff(ESCALAS_PEDIDAS, c("normal", "log2"))
  if (length(desconhecidas) > 0)
    stop(sprintf("KAMCES_ESCALAS: escala(s) desconhecida(s): %s\n  validas: normal, log2",
                 paste(desconhecidas, collapse = ", ")), call. = FALSE)
  metrics_map <- Filter(function(m) m$scale %in% ESCALAS_PEDIDAS, metrics_map)
}
if (length(metrics_map) == 0)
  stop("o filtro de metricas/escalas nao deixou nada para desenhar", call. = FALSE)
if (!is.null(METRICAS_PEDIDAS) || !is.null(ESCALAS_PEDIDAS))
  message(sprintf("[%s] filtro: %d imagem(ns) de %d (%s)",
                  chr_hap_name, length(metrics_map), length(nomes_validos) * 2,
                  paste(vapply(metrics_map,
                               function(m) paste0(m$name, "/", m$scale),
                               character(1)), collapse = ", ")))

legend_title <- "Species"

# ---------------------------------------------------------------------------
# 3. Renderiza os PNGs
# ---------------------------------------------------------------------------
temp_img_dir <- file.path(tempdir(), chr_hap_name)
if (dir.exists(temp_img_dir)) unlink(temp_img_dir, recursive = TRUE)
dir.create(temp_img_dir, recursive = TRUE)

# Nota: NAO passamos device=ragg::agg_png aqui. O ggsave nao repassa 'dpi'
# para uma funcao de device, entao o ragg cairia no seu res padrao (72) e os
# PNGs sairiam com 1/4 da resolucao, em silencio. O ganho de tamanho nao
# compensa arriscar a estetica. Para reduzir disco sem perder pixel, use o
# optipng no passo 4 (lossless) ou baixe o dpi conscientemente.

for (m in metrics_map) {
  if (is.na(m$col) || !(m$col %in% colnames(df_concat))) next

  # A coluna transformada e criada AQUI e descartada logo depois: manter as
  # quatro colunas log2 vivas o tempo todo dobraria a memoria do data.frame.
  if (m$scale == "log2") {
    # O epsilon existe porque indice e distancia podem valer exatamente 0, e
    # log2(0) = -Inf tiraria o ponto do grafico sem dizer nada.
    df_concat$.y <- log2(df_concat[[m$col]] + 1e-9)
    y_lab <- paste("Log2", m$name)
  } else {
    df_concat$.y <- df_concat[[m$col]]
    y_lab <- m$name
  }

  # Cores fixas por entidade, na ordem em que os niveis aparecem. Sem isto o
  # ggplot usaria a paleta padrao, que reprova em daltonismo. A banda usa as
  # mesmas, no fill.
  niveis <- levels(df_concat[[col_color]])
  cores <- vapply(niveis, function(n) {
    r <- raiz_especie(n)
    if (r %in% names(PALETA_ESPECIES)) unname(PALETA_ESPECIES[[r]]) else EXTRA_COR
  }, character(1))
  valores_cor <- stats::setNames(cores, niveis)

  if (MODO_LINHA == "movel") {
    # ------------------------------------------------ mediana movel + banda --
    mov <- mediana_movel(df_concat$.y)
    if (is.null(mov) || nrow(mov) == 0) {
      message(sprintf("[%s] %s (%s): nenhuma serie com janelas suficientes - figura pulada",
                      chr_hap_name, m$name, m$scale))
      df_concat$.y <- NULL
      next
    }
    rotulo_larg <- if (SUAVIZAR_KB >= 1000 && SUAVIZAR_KB %% 1000 == 0)
      sprintf("%g Mb", SUAVIZAR_KB / 1000) else sprintf("%g kb", SUAVIZAR_KB)
    p <- ggplot() +
      facet_grid(ksize ~ common_scaled, labeller = rotulos_facet,
                 scales = if (Y_LIVRE) "free_y" else "fixed") +
      tema_tcc +
      theme(plot.subtitle = element_text(hjust = 0.5, colour = "grey30", size = 12)) +
      labs(
        title    = sprintf("%s - %s (%s)%s", chr_hap_name, m$name, m$scale, ROTULO_JANELA),
        subtitle = paste0("linha: mediana m\u00f3vel de ", rotulo_larg,
                          if (BANDA) paste0("  \u00b7  faixa: p25\u2013p75 das janelas",
                                            " no mesmo trecho") else ""),
        colour   = legend_title,
        y        = y_lab,
        x        = "Window position (pb)"
      )
    # Banda primeiro, halo branco por cima dela, linha por ultimo. O `trecho`
    # no group quebra a linha e a banda num buraco de N.
    if (BANDA) {
      p <- p + geom_ribbon(
        data = mov,
        aes(x = x, ymin = lo, ymax = hi, fill = .data[[col_color]],
            group = interaction(.data[[col_color]], trecho)),
        alpha = ALPHA_BANDA, inherit.aes = FALSE, show.legend = FALSE) +
        scale_fill_manual(values = valores_cor, guide = "none")
    }
    if (LINHA_HALO) {
      p <- p + geom_line(
        data = mov,
        aes(x = x, y = med, group = interaction(.data[[col_color]], trecho)),
        colour = "white", alpha = 0.9,
        linewidth = LINHA_ESPESSURA + 0.6,
        inherit.aes = FALSE, show.legend = FALSE, lineend = "round")
    }
    p <- p + geom_line(
      data = mov,
      aes(x = x, y = med, colour = .data[[col_color]],
          group = interaction(.data[[col_color]], trecho)),
      linewidth = LINHA_ESPESSURA,
      inherit.aes = FALSE, lineend = "round")
    valores_y <- if (BANDA) c(mov$lo, mov$hi) else mov$med
    nome_valores <- "valores da linha e da banda"
    chave_legenda <- list(alpha = 1, linewidth = 1.4)
  } else {
    # ------------------------------------------- nuvem de pontos (+ faixas) --
    # Ordem de desenho: sem embaralhar, a ULTIMA especie desenhada fica sempre por
    # cima e a primeira some nas regioes densas - o que sugere, falsamente, que ela
    # nao tem sinal ali. Embaralhando, nenhuma serie e sistematicamente ocultada.
    # Isso muda o que se ve, nao apenas a aparencia.
    df_plot <- if (EMBARALHAR) df_concat[sample.int(nrow(df_concat)), ] else df_concat

    # Mediana por (painel, especie, bin de posicao). Feita sobre um data.frame
    # enxuto de 5 colunas, nao sobre o df inteiro: com milhoes de linhas, agrupar
    # o data.frame completo custaria memoria a toa.
    resumo <- NULL
    if (LINHA_MEDIANA) {
      .tmp <- data.frame(ksize         = df_concat$ksize,
                         common_scaled = df_concat$common_scaled,
                         grp_          = df_concat[[col_color]],
                         bin_x         = df_concat$.binx,
                         bin_y         = df_concat$.y,
                         check.names   = FALSE)
      .tmp <- .tmp[is.finite(.tmp$bin_y), ]
      if (nrow(.tmp) > 0) {
        resumo <- .tmp %>%
          dplyr::group_by(ksize, common_scaled, grp_, bin_x) %>%
          dplyr::summarise(bin_y = stats::median(bin_y), bin_n = dplyr::n(),
                           .groups = "drop") %>%
          dplyr::filter(bin_n >= MIN_POR_BIN) %>%
          dplyr::arrange(bin_x) %>%
          as.data.frame()
        names(resumo)[names(resumo) == "grp_"] <- col_color
      }
      rm(.tmp)
    }

    p <- ggplot(df_plot, aes(x = start_1based, y = .data[[".y"]],
                             color = .data[[col_color]])) +
      geom_scattermore(pointsize = POINTSIZE, alpha = ALPHA) +
      facet_grid(ksize ~ common_scaled, labeller = rotulos_facet,
                 scales = if (Y_LIVRE) "free_y" else "fixed") +
      tema_tcc +
      labs(
        # sprintf em vez de paste: o paste inseria espacos em "( normal )"
        title  = sprintf("%s - %s (%s)%s", chr_hap_name, m$name, m$scale, ROTULO_JANELA),
        colour = legend_title,
        y      = y_lab,
        x      = "Window position (pb)"
      )

    # As linhas entram DEPOIS da nuvem, para ficarem por cima. inherit.aes=FALSE
    # porque o aes do grafico base usa a coluna .y do df_plot, que nao existe no
    # resumo.
    if (!is.null(resumo) && nrow(resumo) > 0) {
      if (LINHA_HALO) {
        p <- p + geom_line(
          data = resumo,
          aes(x = bin_x, y = bin_y, group = .data[[col_color]]),
          colour = "white", alpha = 0.9,
          linewidth = LINHA_ESPESSURA + 0.6,
          inherit.aes = FALSE, show.legend = FALSE, lineend = "round")
      }
      p <- p + geom_line(
        data = resumo,
        aes(x = bin_x, y = bin_y, colour = .data[[col_color]]),
        linewidth = LINHA_ESPESSURA,
        inherit.aes = FALSE, lineend = "round")
    }
    valores_y <- df_plot$.y
    nome_valores <- "pontos"
    # Chaves da legenda maiores: com pointsize 5 o scattermore desenha pontos
    # minusculos tambem na legenda, e ela fica ilegivel impressa.
    chave_legenda <- list(size = 4, alpha = 1, linewidth = 1.4)
  }

  p <- p + scale_colour_manual(values = valores_cor, labels = abreviar_especie)

  # Limites do eixo y: um unico intervalo para os 9 paineis - a comparacao
  # entre k e scaled depende disso. O recorte por percentil so tira o espaco
  # morto criado por um punhado de valores extremos; usa coord_cartesian, que
  # RECORTA A VISTA sem descartar dado (scale_y_continuous(limits=) descartaria
  # os pontos de fora, mudando o que esta desenhado). Na mediana movel o
  # recorte olha a linha e a banda, que e o que esta desenhado.
  if (RECORTE > 0) {
    lim <- stats::quantile(valores_y, c(RECORTE, 1 - RECORTE),
                           na.rm = TRUE, names = FALSE)
    lim <- lim + c(-1, 1) * diff(lim) * 0.03
    if (all(is.finite(lim)) && diff(lim) > 0) {
      p <- p + coord_cartesian(ylim = lim)
      n_fora <- sum(valores_y < lim[1] | valores_y > lim[2], na.rm = TRUE)
      if (n_fora > 0) {
        message(sprintf("[%s] %s (%s): %d de %d %s (%.2f%%) fora do recorte",
                        chr_hap_name, m$name, m$scale, n_fora, length(valores_y),
                        nome_valores, 100 * n_fora / length(valores_y)))
      }
    }
  }

  p <- p + guides(colour = guide_legend(override.aes = chave_legenda, nrow = 1))

  if (EIXO_X_CIENTIFICO) {
    p <- p + scale_x_continuous(labels = rotulo_cientifico)
  }
  # O y dos paineis log2 fica em numero comum: um expoente de log2 escrito em
  # notacao cientifica seria ilegivel.
  if (EIXO_Y_CIENTIFICO && m$scale != "log2") {
    p <- p + scale_y_continuous(labels = rotulo_cientifico)
  }

  ggsave(
    file.path(temp_img_dir, paste0(chr_hap_name, JANELA_SUF, "_", fonte, "_",
                                   m$name, "_", m$scale, SUFIXO_LINHA, ".png")),
    plot = p,
    width = LARGURA,
    height = ALTURA,
    dpi = 300,
    limitsize = FALSE
  )

  df_concat$.y <- NULL
  # df_plot e resumo so existem nos modos com nuvem; mov, so no movel
  rm(list = intersect(c("p", "df_plot", "resumo", "mov", "valores_y"), ls()))
  gc(verbose = FALSE)
}

# ---------------------------------------------------------------------------
# 4. Compactacao
# ---------------------------------------------------------------------------
# optipng e lossless: mesmos pixels, arquivo menor. Se nao existir, segue.
if (nzchar(Sys.which("optipng"))) {
  system2("optipng", c("-quiet", "-o2",
                       shQuote(list.files(temp_img_dir, full.names = TRUE))),
          stdout = FALSE, stderr = FALSE)
}

zip_out   <- file.path(output_base_dir, paste0(chr_hap_name, JANELA_SUF, SUFIXO_LINHA, ".zip"))
img_files <- list.files(temp_img_dir, full.names = FALSE)
if (length(img_files) > 0) {
  zip::zipr(zipfile = zip_out, files = img_files, root = temp_img_dir,
            compression_level = 9)
  message(sprintf("[%s] %s: %d PNG -> %s", chr_hap_name, fonte,
                  length(img_files), zip_out))
} else {
  message(sprintf("[%s] nenhum grafico gerado", chr_hap_name))
}

# ---------------------------------------------------------------------------
# 5. Limpeza
# ---------------------------------------------------------------------------
unlink(temp_img_dir, recursive = TRUE)
rm(df_concat, ds)
gc(verbose = FALSE)
