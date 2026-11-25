# =============================================================================
# pintura_faixas.R - pintura cromossomica POR FAIXA: a media de cada faixa
# decide a vencedora, crua e corrigida pela linha de base.
#
#   Rscript --vanilla pintura_faixas.R <pasta_do_cromossomo> [<saida>] [<metrica>]
#
# E a pintura de antes de outubro/2026, que hoje sai com ./kamces pintura
# --modo faixa. A padrao (pintura.R) decide JANELA A JANELA, uma figura por
# indice.
#
# POR QUE ESTA FIGURA EXISTE
# --------------------------
# A contencao SATURA. Quase toda janela tem entre 0,9 e 1,0 de contencao com
# quase toda especie - e em k=7 tem 1,0 com todas, porque um catalogo de
# especie contem praticamente todos os 4^7 = 16.384 7-mers possiveis. Plotar o
# VALOR da contencao gasta o eixo inteiro para mostrar que ele nao varia, e
# espreme o sinal - que e a DIFERENCA entre especies - nos ultimos 10% do eixo.
#
# Aqui o valor absoluto e descartado de proposito. Para cada janela pergunta-se
# so quem ganha e por quanto; depois o cromossomo e pintado com a vencedora de
# cada trecho. E a figura padrao de ancestralidade (chromosome painting), e e a
# que responde "de que especie e este pedaco".
#
# TRECHO SEM VENCEDORA FICA CINZA. Isso nao e falha do desenho: quando as
# quatro contencoes empatam - o caso de k=7 - nao existe vencedora, e pintar
# alguma seria inventar. O cinza e o resultado.
# =============================================================================

sink(tempfile()); options(warn = -1)
lib_dir <- Sys.getenv("R_ENV_DIR", "/Storage/data1/yuri.dantas/scripts/R_env")
.libPaths(c(lib_dir, .libPaths()))
pacotes <- c("ggplot2", "dplyr", "arrow")
faltando <- pacotes[!vapply(pacotes, requireNamespace, logical(1), quietly = TRUE)]
sink()
if (length(faltando) > 0)
  stop(sprintf("pacote(s) ausente(s) em %s: %s", lib_dir,
               paste(faltando, collapse = ", ")), call. = FALSE)
sink(tempfile())
suppressPackageStartupMessages({
  library(ggplot2, lib.loc = lib_dir); library(dplyr, lib.loc = lib_dir)
  library(arrow,   lib.loc = lib_dir)
})
sink()

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1)
  stop("uso: pintura_faixas.R <pasta_do_cromossomo> [<saida>] [<metrica>]", call. = FALSE)
pasta   <- args[1]
out_dir <- if (length(args) >= 2) args[2] else dirname(pasta)
metrica <- if (length(args) >= 3) args[3] else
  Sys.getenv("KAMCES_METRICA_PINTURA", "window_containment_in_reference")
.faixas_env <- suppressWarnings(as.numeric(Sys.getenv("KAMCES_BINS", "")))
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# ---------------------------------------------------------------- ajustes --
BINS        <- 1500    # faixas ao longo do cromossomo
MARGEM_FORTE <- 0.02   # margem ABSOLUTA a partir da qual a cor sai cheia
# LINHA DE BASE POR ESPECIE. A contencao medida e (quanto do repertorio da
# especie o sequenciamento recuperou) x (contencao verdadeira). O primeiro
# fator e uma constante da especie: barberi tem 26 acessos, officinarum 23,
# robustum 21, spontaneum 8. Simulando com essas profundidades, o argmax na
# contencao CRUA pinta spontaneum em 0% de um cromossomo onde ele e 23% - nao
# porque nao esta la, mas porque o catalogo dele e o menos completo.
#
# A base e o valor que a especie marca ONDE ELA NAO E A ANCESTRAL: ali sobra
# so o nucleo compartilhado vezes a recuperacao dela. Um quantil BAIXO da
# distribuicao daquela especie no cromossomo estima isso sem precisar saber
# nada. Testado em 40 repeticoes: p1 e o melhor compromisso (o minimo puro
# depende de uma faixa so; p10 em diante ja corrige demais).
BASE_Q      <- 0.01
LARGURA     <- 16
ALTURA_FAIXA <- 0.62   # altura de cada faixa pintada, em unidades do painel

if (is.finite(.faixas_env)) BINS <- .faixas_env
.base_env <- suppressWarnings(as.numeric(Sys.getenv("KAMCES_BASE_Q", "")))
if (is.finite(.base_env)) BASE_Q <- .base_env
.forte_env <- suppressWarnings(as.numeric(Sys.getenv("KAMCES_MARGEM_FORTE", "")))
if (is.finite(.forte_env)) MARGEM_FORTE <- .forte_env
CRITERIOS <- c("contenção crua", "corrigida pela linha de base")

PALETA <- c("barberi" = "#BE4743", "officinarum" = "#6BCA70",
            "robustum" = "#0059A0", "spontaneum" = "#C66BBF",
            "indeciso" = "#C9C9CE")

# --------------------------------------------------------------- arquivos --
arquivos <- list.files(pasta, pattern = "\\.parquet$", full.names = TRUE)
arquivos <- arquivos[!startsWith(basename(arquivos), ".")]
# A JANELA (./kamces pintura --w/--d; padrao, a do config): so os
# *_w<w>_d<d>.parquet dela entram, e ela vai no nome do PNG. Duas janelas na
# mesma figura dariam trilhas de resolucoes diferentes com a mesma cara.
.jw <- trimws(Sys.getenv("KAMCES_W", ""))
.jd <- trimws(Sys.getenv("KAMCES_D", ""))
JANELA_SUF <- if (nzchar(.jw) && nzchar(.jd)) sprintf("_w%s_d%s", .jw, .jd) else ""
.janelas <- ifelse(grepl("_w[0-9]+_d[0-9]+\\.parquet$", basename(arquivos)),
                   sub("^.*(_w[0-9]+_d[0-9]+)\\.parquet$", "\\1", basename(arquivos)), "")
if (nzchar(JANELA_SUF)) {
  if (any(.janelas != JANELA_SUF))
    message(sprintf("[%s] janela %s: %d arquivo(s) de outra janela (ou de nome antigo, sem _w_d) ficam de fora",
                    basename(pasta), JANELA_SUF, sum(.janelas != JANELA_SUF)))
  arquivos <- arquivos[.janelas == JANELA_SUF]
} else if (length(unique(.janelas)) > 1) {
  stop(sprintf("%s tem mais de uma janela (%s): diga qual com KAMCES_W e KAMCES_D",
               pasta, paste(unique(ifelse(nzchar(.janelas), .janelas, "(sem _w_d)")),
                            collapse = ", ")), call. = FALSE)
}
# KAMCES_SCALEDS="500" (./kamces pintura --scaleds 500): so esses scaled entram.
# Pelo NOME, como a janela: o scaled de uma rodada antiga, na mesma pasta, nem
# chega a ser lido.
scs_pedidos <- trimws(unlist(strsplit(Sys.getenv("KAMCES_SCALEDS", ""), "[ ,]+")))
scs_pedidos <- scs_pedidos[nzchar(scs_pedidos)]
if (length(scs_pedidos) > 0) {
  if (any(!grepl("^[0-9]+$", scs_pedidos)))
    stop(sprintf("KAMCES_SCALEDS aceita so numeros (recebi: %s)",
                 paste(scs_pedidos, collapse = " ")), call. = FALSE)
  padrao_sc <- sprintf("_k[0-9]+_sc(%s)(_w[0-9]+_d[0-9]+)?\\.parquet$",
                       paste(scs_pedidos, collapse = "|"))
  antes_sc <- length(arquivos)
  arquivos <- arquivos[grepl(padrao_sc, basename(arquivos))]
  message(sprintf("[%s] KAMCES_SCALEDS=%s: %d de %d arquivo(s) entram",
                  basename(pasta), paste(scs_pedidos, collapse = ","),
                  length(arquivos), antes_sc))
}
if (length(arquivos) == 0)
  stop(sprintf("nenhum .parquet%s%s em %s",
               if (length(scs_pedidos) > 0)
                 paste0(" de scaled = ", paste(scs_pedidos, collapse = ", ")) else "",
               if (nzchar(JANELA_SUF)) paste0(" da janela ", JANELA_SUF) else "", pasta),
       call. = FALSE)
nome_chr <- basename(pasta)

# ------------------------------------------------------------ um arquivo --
# Cada arquivo e reduzido a ~BINS linhas ANTES do proximo ser aberto. Ler os
# nove de uma vez seriam ~9 milhoes de linhas na memoria para produzir 13 mil.
resumo_de <- function(arq) {
  ds <- arrow::open_dataset(arq, format = "parquet")
  cols <- names(ds)
  if (!(metrica %in% cols)) return(NULL)
  d <- ds %>%
    dplyr::select(dplyr::all_of(c("start_1based", "ksize", "common_scaled",
                                  "reference_name", metrica))) %>%
    dplyr::collect()
  if (nrow(d) == 0) return(NULL)
  names(d)[names(d) == metrica] <- "v"

  # Ordem explicita: nao dependemos da ordem em que o arquivo foi escrito.
  d <- d[order(d$start_1based, d$reference_name), ]
  esp <- sort(unique(d$reference_name))
  n_esp <- length(esp)
  if (n_esp < 2 || nrow(d) %% n_esp != 0) {
    message(sprintf("[%s] %s: %d linhas nao e multiplo de %d especies - pulando",
                    nome_chr, basename(arq), nrow(d), n_esp))
    return(NULL)
  }

  # Reshape: uma coluna por janela, uma linha por especie. E o mesmo truque do
  # ranking.py - sem agrupar por window_id, sem dicionario.
  M <- matrix(d$v, nrow = n_esp)
  pos <- d$start_1based[seq(1, nrow(d), by = n_esp)]
  k   <- d$ksize[1]
  sc  <- d$common_scaled[1]
  rm(d)

  M[!is.finite(M)] <- NA_real_
  ok <- colSums(is.na(M)) == 0
  M <- M[, ok, drop = FALSE]; pos <- pos[ok]
  if (length(pos) == 0) return(NULL)

  larg <- (max(pos) - min(pos) + 1) / BINS
  faixa <- pmin(floor((pos - min(pos)) / larg), BINS - 1)

  # ===================================================================
  # AGREGAR ANTES DE DECIDIR - esta ordem e o ponto todo.
  #
  # A versao anterior decidia por JANELA e depois votava. Isso nao
  # funciona: uma janela de 10 kb em scaled=500 carrega ~20 hashes, entao
  # a contencao tem resolucao de 1/20 = 5%. Uma diferenca real de 4 pontos
  # entre especies fica ABAIXO do ruido de uma janela isolada - simulando,
  # so 38% das janelas passavam de 1% de margem em scaled=500, e 12% em
  # scaled=1000. Com o piso de 60% de janelas decididas, a faixa inteira
  # virava cinza. Era isso que deixava em branco justamente o cromossomo
  # de controle mais limpo.
  #
  # Somando as janelas da faixa PRIMEIRO e decidindo uma vez, a mesma
  # simulacao devolve a margem verdadeira (4%) e acerta a especie em 100%
  # das faixas, nos tres scaled.
  # ===================================================================
  fx <- factor(faixa, levels = seq_len(BINS) - 1)
  n_faixa <- as.vector(table(fx))
  soma <- rowsum(t(M), faixa, reorder = TRUE)      # faixas x especies
  presentes <- as.integer(rownames(soma)) + 1
  media <- matrix(NA_real_, nrow = BINS, ncol = n_esp)
  media[presentes, ] <- soma / n_faixa[presentes]

  # -------------------------------------------------------------------
  # DECIDE DUAS VEZES: na contencao crua e na corrigida pela linha de base.
  # Os dois paineis vao lado a lado de proposito - a diferenca entre eles E
  # o tamanho do vies de profundidade nestes dados, e isso e resultado.
  # -------------------------------------------------------------------
  decide <- function(MAT) {
    ord     <- t(apply(MAT, 1, function(v) sort(v, na.last = TRUE)))
    topo    <- ord[, n_esp]
    segundo <- ord[, n_esp - 1]
    # Margem ABSOLUTA (e nao relativa): depois de subtrair a base os valores
    # ficam perto de zero, e uma razao ali estoura.
    marg <- topo - segundo
    venc <- rep(NA_character_, BINS)
    val  <- !is.na(topo)
    venc[val] <- esp[max.col(MAT[val, , drop = FALSE], ties.method = "first")]
    # SEM LIMIAR DE CINZA. Ele apagava um terco do cromossomo para ganhar ~5
    # pontos de acerto, e o que sobrava ainda errava 40% - nao pagava o que
    # custava. "indeciso" fica so para faixa sem dado ou empate exato.
    venc[is.na(marg) | marg <= 0] <- "indeciso"
    list(especie = ifelse(is.na(venc), "indeciso", venc),
         margem  = ifelse(is.na(marg), 0, marg))
  }

  base <- apply(media, 2, function(v) stats::quantile(v, BASE_Q, na.rm = TRUE))
  media_corr <- sweep(media, 2, base, "-")
  dec <- list(decide(media), decide(media_corr))

  vencedora <- dec[[1]]$especie

  # Concordancia: fracao das janelas da faixa cuja vencedora individual e a
  # mesma da faixa. Nao entra na decisao - e uma medida de consistencia, util
  # para saber se a faixa e um bloco coeso ou uma zona de transicao.
  venc_jan <- esp[max.col(t(M), ties.method = "first")]
  tab <- table(fx, factor(venc_jan, levels = esp))
  concord <- rep(NA_real_, BINS)
  tot <- rowSums(tab)
  for (b in seq_len(BINS)) {
    # vencedora[b] pode ser "indeciso", que nao e coluna de tab.
    if (tot[b] > 0 && !is.na(vencedora[b]) && vencedora[b] %in% esp)
      concord[b] <- tab[b, vencedora[b]] / tot[b]
  }

  x_faixa <- min(pos) + (seq_len(BINS) - 0.5) * larg
  dplyr::bind_rows(lapply(seq_along(CRITERIOS), function(j) {
    dplyr::tibble(
      x = x_faixa,
      criterio = CRITERIOS[j],
      especie = dec[[j]]$especie,
      margem = dec[[j]]$margem,
      concordancia = concord,
      n = n_faixa,
      k = k, scaled = sc, largura = larg)[n_faixa > 0, ]
  }))
}

resumos <- lapply(arquivos, resumo_de)
resumos <- resumos[!vapply(resumos, is.null, logical(1))]
if (length(resumos) == 0)
  stop(sprintf("nenhum arquivo utilizavel em %s (metrica '%s')", pasta, metrica),
       call. = FALSE)
tudo <- dplyr::bind_rows(resumos)

tudo$k      <- factor(tudo$k,      levels = sort(unique(tudo$k)))
tudo$scaled <- factor(tudo$scaled, levels = sort(unique(tudo$scaled)))
tudo$criterio <- factor(tudo$criterio, levels = CRITERIOS)
# COR PELA RAIZ DO NOME, e nao pelo nome inteiro.
#
# A referencia pode chegar como {especie}, {especie}_uniformizado ou
# {especie}_valid, conforme o conjunto. Com o `intersect` sobre os nomes
# inteiros, o conjunto de validacao nao casava com nenhuma cor e a figura saia
# sem nenhuma especie - vazia, sem erro.
# PALETA_BASE guarda o mapa especie -> cor. A PALETA vira o mapa NIVEL -> cor
# logo abaixo, e se `raiz_especie` olhasse para ela veria os nomes ja
# reescritos: startsWith("officinarum_valid", "officinarum_valid") e TRUE, e o
# rotulo sairia "S. officinarum_valid" em vez de "S. officinarum (validacao)".
PALETA_BASE <- PALETA
raiz_especie <- function(n) {
  b <- names(PALETA_BASE)[vapply(names(PALETA_BASE),
                                 function(x) startsWith(n, x), logical(1))]
  if (length(b) > 0) b[1] else n
}
variante_especie <- function(n) {
  r <- raiz_especie(n)
  if (identical(r, n)) "" else sub("^_", "", substring(n, nchar(r) + 1))
}

presentes <- unique(as.character(tudo$especie))
# ordem canonica: a da PALETA, pela raiz; o "indeciso" no fim
ordem <- order(match(vapply(presentes, raiz_especie, character(1)), names(PALETA_BASE)))
niveis <- presentes[ordem]
tudo$especie <- factor(tudo$especie, levels = niveis)

PALETA <- stats::setNames(
  vapply(niveis, function(n) {
    r <- raiz_especie(n)
    if (r %in% names(PALETA_BASE)) unname(PALETA_BASE[[r]]) else "#555555"
  }, character(1)), niveis)

rotulo_esp <- function(x) vapply(as.character(x), function(v) {
  if (v == "indeciso") return("sem vencedora")
  r <- raiz_especie(v); vr <- variante_especie(v)
  # NAO use switch(vr, "" = ...): em R um argumento de NOME VAZIO e erro de
  # PARSE ("tentativa de usar um nome de variavel com comprimento zero"), e o
  # arquivo inteiro deixa de carregar. O caso vazio sai antes do switch.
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
rotulos_facet <- labeller(
  k        = function(v) paste0("k = ", v),
  scaled   = function(v) paste0("scaled = ", v),
  criterio = function(v) v)

# ------------------------------------------------------------------ tema --
tema <- theme_minimal(base_size = 13) +
  theme(
    panel.grid = element_blank(),
    axis.text.y = element_blank(),
    axis.title.y = element_blank(),
    axis.ticks.y = element_blank(),
    strip.background = element_rect(fill = "#353535", colour = NA),
    strip.text = element_text(colour = "white", face = "bold", size = 11),
    axis.title.x = element_text(face = "bold", size = 12),
    axis.text.x = element_text(colour = "black", size = 9.5),
    legend.position = "bottom",
    legend.title = element_text(face = "bold"),
    legend.text = element_text(face = "italic"),
    plot.title = element_text(face = "bold", size = 15, hjust = 0.5),
    plot.caption = element_text(size = 8.5, colour = "grey35", hjust = 0),
    panel.spacing.y = grid::unit(5, "pt"))

# CONFIANCA COMO TRANSPARENCIA. A cor esta sempre la e a MARGEM controla o
# quanto ela e firme: cheia a partir de MARGEM_FORTE, palida abaixo disso.
# Nao ha mais limiar que apague a faixa - so empate exato fica cinza.
tudo$confianca <- pmin(1, pmax(0, tudo$margem / MARGEM_FORTE))
tudo$confianca[tudo$especie == "indeciso"] <- 1

p <- ggplot(tudo) +
  geom_rect(aes(xmin = x - largura / 2, xmax = x + largura / 2,
                ymin = -ALTURA_FAIXA / 2, ymax = ALTURA_FAIXA / 2,
                fill = especie, alpha = confianca)) +
  # Piso em 0,35 e nao em 0: com piso baixo demais a variacao de margem entre
  # faixas vizinhas vira listra, e a listra compete com o sinal que importa,
  # que e a troca de COR.
  scale_alpha_continuous(range = c(0.35, 1), limits = c(0, 1), guide = "none") +
  facet_grid(k + criterio ~ scaled, labeller = rotulos_facet, switch = "y") +
  scale_fill_manual(values = PALETA, labels = rotulo_esp, name = NULL,
                    drop = FALSE) +
  scale_x_continuous(expand = expansion(mult = 0.004),
                     labels = function(v) format(v / 1e6, trim = TRUE)) +
  scale_y_continuous(limits = c(-0.5, 0.5), expand = c(0, 0)) +
  guides(fill = guide_legend(nrow = 1, byrow = TRUE,
                             override.aes = list(colour = NA))) +
  labs(title = sprintf("%s — espécie de maior contenção ao longo do cromossomo",
                       nome_chr),
       x = "posição (Mb)",
       caption = paste0(
         "A contenção das janelas é somada dentro de cada faixa ANTES de decidir: uma janela isolada de 10 kb carrega poucas dezenas de hashes e não separa as espécies sozinha.\n",
         sprintf("CRUA: vence a maior contenção. Como a contenção medida é (completude do catálogo) × (contenção verdadeira), a espécie mais bem sequenciada leva vantagem em todo o cromossomo.\n"),
         sprintf("CORRIGIDA: cada espécie é comparada com a própria linha de base (percentil %.0f da sua contenção neste cromossomo), que estima essa completude e sai da conta.\n",
                 100 * BASE_Q),
         sprintf("Intensidade da cor = margem sobre a 2ª colocada (cheia a partir de %.1f ponto percentual). Cinza = empate exato ou faixa sem dado.",
                 100 * MARGEM_FORTE))) +
  tema

n_linhas <- length(levels(tudo$k)) * length(levels(tudo$criterio))
arq <- file.path(out_dir, sprintf("%s%s_pintura.png", nome_chr, JANELA_SUF))
ggsave(arq, p, width = LARGURA, height = 1.35 + n_linhas * 0.95, dpi = 300,
       limitsize = FALSE)

# ---------------------------------------------------------------------------
# DIAGNOSTICO. O numero que decide tudo e a CONCORDANCIA ENTRE VIZINHAS:
# ande da esquerda para a direita e conte quantas faixas tem a mesma cor da
# anterior. Ancestralidade vem em BLOCOS - pontos de recombinacao sao raros -
# entao uma pintura verdadeira tem vizinhas concordando quase sempre. Se der
# perto do acaso (1/n_especies, ou seja, 25% com quatro), a pintura e ruido
# com cara de biologia, e nenhum criterio de decisao conserta isso: o trabalho
# esta nos catalogos, nao no grafico.
n_esp_pal <- length(setdiff(levels(tudo$especie), "indeciso"))
acaso <- if (n_esp_pal > 0) 100 / n_esp_pal else NA_real_

vizinhas <- tudo %>%
  dplyr::arrange(k, scaled, criterio, x) %>%
  dplyr::group_by(k, scaled, criterio) %>%
  dplyr::summarise(
    concord_viz = 100 * mean(as.character(especie)[-1] ==
                             as.character(especie)[-dplyr::n()]),
    trocas = sum(as.character(especie)[-1] !=
                 as.character(especie)[-dplyr::n()]),
    margem_med = 100 * stats::median(margem),
    cinza = 100 * mean(especie == "indeciso"),
    .groups = "drop")

message(sprintf("[%s] acaso com %d especies = %.0f%% de vizinhas iguais",
                nome_chr, n_esp_pal, acaso))
for (i in seq_len(nrow(vizinhas))) {
  r <- vizinhas[i, ]
  vered <- if (is.na(r$concord_viz)) "?" else
           if (r$concord_viz > acaso + 25) "HA ESTRUTURA" else
           if (r$concord_viz > acaso + 8)  "fraco" else "ruido"
  message(sprintf("[%s] k=%-3s sc=%-5s %-28s vizinhas iguais %5.1f%% | trocas %5d | margem med %5.2fpp | cinza %4.1f%%  %s",
                  nome_chr, r$k, r$scaled, as.character(r$criterio),
                  r$concord_viz, r$trocas, r$margem_med, r$cinza, vered))
}
# Composicao: a fracao do cromossomo atribuida a cada especie. E aqui que o
# vies de profundidade aparece - na crua uma especie mal sequenciada pode ficar
# com 0% de um cromossomo em que ela esta presente.
resumo_global <- tudo %>%
  dplyr::filter(especie != "indeciso") %>%
  dplyr::count(k, scaled, criterio, especie) %>%
  dplyr::group_by(k, scaled, criterio) %>%
  dplyr::mutate(pct = 100 * n / sum(n)) %>%
  dplyr::ungroup()
for (i in seq_len(nrow(resumo_global))) {
  r <- resumo_global[i, ]
  message(sprintf("[%s] k=%-3s sc=%-5s %-28s %-14s %5.1f%% do cromossomo", nome_chr,
                  r$k, r$scaled, as.character(r$criterio),
                  as.character(r$especie), r$pct))
}
message(sprintf(" %s", arq))
