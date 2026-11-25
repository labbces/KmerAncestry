# =============================================================================
# pintura.R - pintura cromossomica JANELA A JANELA, uma figura por indice.
#
#   Rscript --vanilla pintura.R <pasta_do_cromossomo> [<saida>] [<metricas>]
#
# Cada janela recebe a cor da especie com o MAIOR valor do indice. Uma figura
# por indice (contencao, jaccard, cosseno, bray-curtis); dentro dela, uma
# trilha por k x scaled, todas no mesmo eixo x, para que um bloco apareca
# alinhado nas trilhas em que ele existe.
#
# <metricas>: nomes curtos separados por virgula (contencao, jaccard, cosine,
# bray_curtis, max_containment) ou o nome da coluna do Parquet. Vazio = os
# quatro indices. A distancia nao entra: distancia = 1 - indice, entao a
# especie de MENOR distancia e a de maior indice e a pintura seria a mesma.
#
# A FIGURA TEM MAIS JANELAS QUE PIXELS. Com passo de 100 pb, um cromossomo de
# 100 Mb tem 1 milhao de janelas, e a trilha tem uns 3000 pixels: cada coluna
# de pixel cobre centenas de janelas. Desenhar uma por uma deixaria o
# dispositivo grafico misturar as cores (vermelho + verde vira marrom, uma cor
# que nao e especie nenhuma). Aqui cada coluna mostra as vencedoras das
# janelas que caem nela EMPILHADAS, na proporcao em que aparecem: onde todas
# concordam, a coluna sai de uma cor so; onde discordam, ve-se quanto.
#
# EMPATE (cinza): duas ou mais especies com exatamente o mesmo valor maximo.
# Nao ha vencedora, e escolher uma seria inventar. Em k pequeno a contencao
# bate no teto 1,0 para varias especies ao mesmo tempo e a trilha fica cinza:
# esse e o resultado ("este k nao separa as especies").
# SEM DADO (em branco): janela sem nenhum hash, um trecho de N no FASTA.
#
# O INDICE CRU FAVORECE O CATALOGO MAIS COMPLETO. A contencao medida e
# (completude do catalogo) x (contencao verdadeira); a especie com mais
# acessos sequenciados leva vantagem no cromossomo inteiro. Para comparar com
# a profundidade igualada, pinte com os catalogos uniformizados (--uniform).
# A pintura por faixa, com a correcao pela linha de base, continua em
# pintura_faixas.R (./kamces pintura --modo faixa).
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
  stop("uso: pintura.R <pasta_do_cromossomo> [<saida>] [<metricas>]", call. = FALSE)
pasta   <- args[1]
out_dir <- if (length(args) >= 2) args[2] else dirname(pasta)
pedidas <- if (length(args) >= 3) args[3] else Sys.getenv("KAMCES_METRICAS_PINTURA", "")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# ---------------------------------------------------------------- ajustes --
COLUNAS       <- 3000    # colunas da trilha (~1 pixel cada, na largura abaixo)
SUBLINHAS     <- 40      # resolucao vertical do empilhamento: 2,5% cada
LARGURA       <- 16      # polegadas
ALTURA_TRILHA <- 0.62    # polegadas por trilha (k x scaled)

PALETA_BASE <- c("barberi" = "#BE4743", "officinarum" = "#6BCA70",
                 "robustum" = "#0059A0", "spontaneum" = "#C66BBF")
COR_EMPATE  <- "#C9C9CE"

# Nome curto -> colunas aceitas (a primeira que existir no Parquet)
INDICES <- list(
  contencao       = list(cols = "window_containment_in_reference", rotulo = "conten\u00e7\u00e3o"),
  jaccard         = list(cols = c("jaccard_similarity", "jaccard"), rotulo = "Jaccard"),
  cosine          = list(cols = c("cosine_similarity", "cosine"),   rotulo = "cosseno"),
  bray_curtis     = list(cols = c("bray_curtis_similarity", "bray_curtis"),
                         rotulo = "Bray-Curtis"),
  max_containment = list(cols = "max_containment", rotulo = "conten\u00e7\u00e3o m\u00e1xima"))
PADRAO <- c("contencao", "jaccard", "cosine", "bray_curtis")

nome_curto <- function(x) {
  if (x %in% names(INDICES)) return(x)
  for (n in names(INDICES)) if (x %in% INDICES[[n]]$cols) return(n)
  NA_character_
}

itens <- trimws(unlist(strsplit(pedidas, "[,;[:space:]]+")))
itens <- itens[nzchar(itens)]
if (length(itens) == 0) itens <- PADRAO
dist <- itens[grepl("dist", itens)]
if (length(dist) > 0)
  stop(sprintf(paste0(
    "distancia nao se pinta: %s\n",
    "  distancia = 1 - indice, entao a especie de MENOR distancia e a de maior\n",
    "  indice e a pintura sairia identica. Use o nome do indice (jaccard, cosine,\n",
    "  bray_curtis)."), paste(dist, collapse = ", ")), call. = FALSE)
curtos <- vapply(itens, nome_curto, character(1), USE.NAMES = FALSE)
if (anyNA(curtos))
  stop(sprintf("metrica(s) desconhecida(s): %s\n  validas: %s",
               paste(itens[is.na(curtos)], collapse = ", "),
               paste(names(INDICES), collapse = ", ")), call. = FALSE)
METRICAS <- unique(curtos)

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
# KAMCES_SCALEDS="500" (./kamces pintura --scaleds 500): so esses scaled viram
# trilha. Pelo NOME, como a janela: o scaled de uma rodada antiga, na mesma
# pasta, nem chega a ser lido.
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
  message(sprintf("[%s] KAMCES_SCALEDS=%s: %d de %d arquivo(s) viram trilha",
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

# Cor pela RAIZ do nome: a referencia pode chegar como {especie},
# {especie}_uniformizado ou {especie}_valid, e as tres sao a mesma especie.
raiz_especie <- function(n) {
  b <- names(PALETA_BASE)[vapply(names(PALETA_BASE),
                                 function(x) startsWith(n, x), logical(1))]
  if (length(b) > 0) b[1] else n
}
variante_especie <- function(n) {
  r <- raiz_especie(n)
  if (identical(r, n)) "" else sub("^_", "", substring(n, nchar(r) + 1))
}

# --------------------------------------------------------- uma janela so --
# Vencedora de cada janela: a especie com o maior valor; "empate" quando duas
# ou mais dividem exatamente o maximo; NA quando a janela nao tem dado.
# M: especies x janelas.
vencedoras <- function(M, esp, sem_dado) {
  ruim <- colSums(!is.finite(M)) > 0
  M[!is.finite(M)] <- -Inf
  topo <- M[1, ]
  for (i in seq_len(nrow(M))[-1]) topo <- pmax(topo, M[i, ])
  n_topo <- integer(ncol(M))
  for (i in seq_len(nrow(M))) n_topo <- n_topo + (M[i, ] == topo)
  v <- esp[max.col(t(M), ties.method = "first")]
  v[n_topo > 1L] <- "empate"
  v[ruim | sem_dado] <- NA_character_
  v
}

# ------------------------------------------------------------ um arquivo --
# Cada arquivo (um k x scaled) e reduzido a uma tabela de contagens por
# coluna de pixel ANTES do proximo ser aberto: as janelas nao ficam na memoria.
# Devolve itens[[metrica]] = a trilha deste arquivo (NULL se nao der).
resumo_de <- function(arq) {
  ds <- arrow::open_dataset(arq, format = "parquet")
  cols <- names(ds)
  base <- c("start_1based", "ksize", "common_scaled", "reference_name")
  if (!all(base %in% cols)) {
    message(sprintf("[%s] %s: faltam colunas de %s - pulando", nome_chr,
                    basename(arq), paste(base, collapse = ", ")))
    return(NULL)
  }
  col_de <- vapply(METRICAS, function(n) {
    hit <- intersect(INDICES[[n]]$cols, cols)
    if (length(hit) > 0) hit[1] else NA_character_
  }, character(1))
  if (all(is.na(col_de))) {
    message(sprintf("[%s] %s: nenhuma das metricas pedidas existe - pulando",
                    nome_chr, basename(arq)))
    return(NULL)
  }
  extra <- intersect(c("end_1based", "window_size", "window_hash_count"), cols)
  # unname: um vetor COM nomes dentro do all_of() renomearia as colunas
  ler <- unique(c(base, extra, unname(col_de[!is.na(col_de)])))
  d <- ds %>%
    dplyr::select(dplyr::all_of(ler)) %>%
    dplyr::collect()
  if (nrow(d) == 0) return(NULL)
  d$reference_name <- as.character(d$reference_name)

  # Ordem explicita: nao dependemos da ordem em que o arquivo foi escrito.
  # radix nas duas: a mesma ordem (a do C) e rapida com milhoes de linhas.
  d <- d[order(d$start_1based, d$reference_name, method = "radix"), ]
  esp <- sort(unique(d$reference_name), method = "radix")
  n_esp <- length(esp)
  n_jan <- nrow(d) %/% n_esp
  if (n_esp < 2 || nrow(d) %% n_esp != 0 ||
      !all(d$reference_name == rep(esp, times = n_jan))) {
    message(sprintf("[%s] %s: nem toda janela tem as %d especies - pulando",
                    nome_chr, basename(arq), n_esp))
    return(NULL)
  }
  uma <- seq(1, nrow(d), by = n_esp)          # uma linha por janela
  pos <- as.numeric(d$start_1based[uma])
  fim <- if ("end_1based" %in% names(d)) as.numeric(d$end_1based[uma]) else
         if ("window_size" %in% names(d)) pos + as.numeric(d$window_size[uma]) - 1 else
         NULL
  tam <- if (is.null(fim)) NA_real_ else stats::median(fim - pos + 1)
  centro <- if (is.null(fim)) pos else (pos + fim) / 2
  passo <- if (n_jan > 1) stats::median(diff(pos)) else 1
  sem_dado <- if ("window_hash_count" %in% names(d))
    !is.na(d$window_hash_count[uma]) & d$window_hash_count[uma] == 0 else
    rep(FALSE, n_jan)
  k  <- d$ksize[1]
  sc <- d$common_scaled[1]

  coluna <- as.integer(floor((centro - 1) / larg_col))
  n_col <- max(coluna) + 1L
  categorias <- c(esp, "empate")
  n_cat <- length(categorias)
  # janelas a uma largura de distancia: as primeiras vizinhas SEM sobreposicao
  # (sem o tamanho da janela no Parquet, a conta nao e feita: comparar janelas
  # que se sobrepoem daria "estrutura" por construcao)
  lag <- if (is.na(tam)) NA_integer_ else max(1L, as.integer(round(tam / max(passo, 1))))

  itens <- list()
  for (mi in seq_along(METRICAS)) {
    if (is.na(col_de[mi])) next
    met <- METRICAS[mi]
    M <- matrix(as.numeric(d[[col_de[mi]]]), nrow = n_esp)
    v <- vencedoras(M, esp, sem_dado)
    rm(M)
    cid <- match(v, categorias)
    ok <- !is.na(cid)
    cont <- tabulate(coluna[ok] * n_cat + cid[ok], nbins = n_col * n_cat)
    C <- matrix(cont, ncol = n_cat, byrow = TRUE)
    colnames(C) <- categorias

    # diagnostico: composicao e concordancia entre vizinhas sem sobreposicao
    viz <- NA_real_
    if (!is.na(lag) && n_jan > lag) {
      a <- v[seq_len(n_jan - lag)]
      b <- v[(lag + 1L):n_jan]
      dec <- !is.na(a) & !is.na(b) & a != "empate" & b != "empate"
      if (any(dec)) viz <- mean(a[dec] == b[dec])
    }
    itens[[met]] <- list(
      k = k, scaled = sc, C = C, categorias = categorias,
      n_jan = n_jan, sem_dado = sum(is.na(v)), viz = viz,
      tam = tam, lag_kb = if (is.na(lag)) NA_real_ else lag * passo / 1000)
  }
  itens
}

# A GRADE DE COLUNAS e a mesma em todas as trilhas, senao os blocos nao
# alinham. A largura sai do MAIOR fim de janela entre os arquivos: um arquivo
# truncado (job que morreu no meio) nao encolhe a grade dos outros. So uma
# coluna e lida de cada arquivo.
fim_max <- 0
for (arq in arquivos) {
  ds <- arrow::open_dataset(arq, format = "parquet")
  col_fim <- intersect(c("end_1based", "start_1based"), names(ds))
  if (length(col_fim) == 0) next
  v <- ds %>% dplyr::select(dplyr::all_of(col_fim[1])) %>% dplyr::collect()
  if (nrow(v) > 0) fim_max <- max(fim_max, as.numeric(v[[1]]), na.rm = TRUE)
  rm(v, ds)
}
if (!is.finite(fim_max) || fim_max <= 0)
  stop(sprintf("nenhuma janela nos .parquet de %s", pasta), call. = FALSE)
larg_col <- max(1, ceiling(fim_max / COLUNAS))

trilhas <- list()            # trilhas[[metrica]] = lista de trilhas
for (arq in arquivos) {
  itens <- resumo_de(arq)
  if (is.null(itens)) next
  for (met in names(itens)) trilhas[[met]] <- c(trilhas[[met]], list(itens[[met]]))
  rm(itens); gc(verbose = FALSE)
}
if (length(trilhas) == 0)
  stop(sprintf("nenhum arquivo utilizavel em %s", pasta), call. = FALSE)

# ----------------------------------------------------------------- tema --
tema <- theme_minimal(base_size = 13) +
  theme(
    panel.grid = element_blank(),
    axis.text.y = element_blank(),
    axis.title.y = element_blank(),
    axis.ticks.y = element_blank(),
    strip.background = element_rect(fill = "#353535", colour = NA),
    strip.text = element_text(colour = "white", face = "bold", size = 10.5),
    strip.text.y.left = element_text(angle = 0),
    strip.placement = "outside",
    axis.title.x = element_text(face = "bold", size = 12),
    axis.text.x = element_text(colour = "black", size = 9.5),
    legend.position = "bottom",
    legend.text = element_text(face = "italic"),
    plot.title = element_text(face = "bold", size = 15, hjust = 0.5),
    plot.caption = element_text(size = 8.5, colour = "grey35", hjust = 0),
    panel.spacing.y = grid::unit(4, "pt"))

rotulo_esp <- function(x) vapply(as.character(x), function(v) {
  if (v == "empate") return("empate (sem vencedora)")
  r <- raiz_especie(v); vr <- variante_especie(v)
  # NAO use switch(vr, "" = ...): em R um argumento de NOME VAZIO e erro de
  # PARSE, e o arquivo inteiro deixa de carregar. O caso vazio sai antes.
  sufixo <- if (!nzchar(vr)) "" else switch(vr,
              "valid"        = " (valida\u00e7\u00e3o)",
              "uniformizado" = " (uniformizado)",
              "uniformizado_filtrado_exclusivos" = " (exclusivos)",
              "normalizado"  = " (normalizado)",
              "normalizado_filtrado_exclusivos" = " (exclusivos do normalizado)",
              "uniformizado_filtrado_repetitivo" = " (repetitivos)",
              "normalizado_filtrado_repetitivo" = " (repetitivos do normalizado)",
              paste0(" (", vr, ")"))
  paste0("S. ", r, sufixo)
}, character(1), USE.NAMES = FALSE)

pct <- function(x) sprintf("%.1f%%", 100 * x)

# ------------------------------------------------- uma figura por metrica --
for (met in names(trilhas)) {
  lista <- trilhas[[met]]
  ordem <- order(as.numeric(vapply(lista, function(tr) as.character(tr$k), "")),
                 as.numeric(vapply(lista, function(tr) as.character(tr$scaled), "")))
  lista <- lista[ordem]
  rotulos_trilha <- vapply(lista, function(tr)
    sprintf("k = %s \u00b7 sc = %s", tr$k, tr$scaled), character(1))

  # categorias da figura: as especies na ordem da paleta, o empate no fim
  todas <- unique(unlist(lapply(lista, function(tr) tr$categorias)))
  esp_fig <- setdiff(todas, "empate")
  esp_fig <- esp_fig[order(match(vapply(esp_fig, raiz_especie, character(1)),
                                 names(PALETA_BASE)), esp_fig)]
  niveis <- c(esp_fig, "empate")
  paleta <- stats::setNames(
    c(vapply(esp_fig, function(n) {
        r <- raiz_especie(n)
        if (r %in% names(PALETA_BASE)) unname(PALETA_BASE[[r]]) else "#555555"
      }, character(1)), COR_EMPATE), niveis)

  ys <- (seq_len(SUBLINHAS) - 0.5) / SUBLINHAS
  pedacos <- vector("list", length(lista))
  for (ti in seq_along(lista)) {
    tr <- lista[[ti]]
    # mesma ordem de empilhamento em todas as trilhas
    C <- matrix(0, nrow = nrow(tr$C), ncol = length(niveis),
                dimnames = list(NULL, niveis))
    C[, colnames(tr$C)] <- tr$C
    tot <- rowSums(C)
    validas <- which(tot > 0)
    if (length(validas) == 0) next
    Fr <- C[validas, , drop = FALSE] / tot[validas]
    CUM <- Fr %*% (1 * upper.tri(diag(length(niveis)), diag = TRUE))
    qual <- vapply(ys, function(y) 1L + as.integer(rowSums(CUM < y)),
                   integer(length(validas)))
    pedacos[[ti]] <- data.frame(
      trilha    = rotulos_trilha[ti],
      x         = rep(1 + (validas - 0.5) * larg_col, times = SUBLINHAS),
      y         = rep(ys, each = length(validas)),
      categoria = niveis[pmin(as.vector(qual), length(niveis))],
      stringsAsFactors = FALSE)
  }
  pedacos <- pedacos[!vapply(pedacos, is.null, logical(1))]
  if (length(pedacos) == 0) {
    message(sprintf("[%s] %s: nenhuma janela com dado - figura pulada", nome_chr, met))
    next
  }
  df <- do.call(rbind, pedacos)
  df$trilha <- factor(df$trilha, levels = rotulos_trilha)
  df$categoria <- factor(df$categoria, levels = niveis)

  n_jan_med <- stats::median(vapply(lista, function(tr) tr$n_jan, numeric(1)))
  n_col_med <- stats::median(vapply(lista, function(tr) nrow(tr$C), numeric(1)))
  tam_kb <- stats::median(vapply(lista, function(tr) tr$tam, numeric(1)), na.rm = TRUE) / 1000
  rotulo_met <- INDICES[[met]]$rotulo

  p <- ggplot(df, aes(x = x, y = y, fill = categoria)) +
    geom_raster(interpolate = FALSE) +
    facet_grid(trilha ~ ., switch = "y") +
    scale_fill_manual(values = paleta, breaks = niveis, labels = rotulo_esp,
                      name = NULL, drop = FALSE) +
    scale_x_continuous(expand = expansion(mult = 0.004),
                       labels = function(v) format(v / 1e6, trim = TRUE)) +
    # sem limits: o y sai da propria grade (0 a 1). Com limits = c(0, 1), um
    # -1e-18 de arredondamento na borda de baixo virava NA e a subfaixa de
    # baixo sumia
    scale_y_continuous(expand = c(0, 0)) +
    guides(fill = guide_legend(nrow = 1, byrow = TRUE)) +
    labs(title = sprintf("%s \u2014 %s: a esp\u00e9cie de maior valor em cada janela",
                         nome_chr, rotulo_met),
         x = "posi\u00e7\u00e3o (Mb)",
         caption = paste0(
           if (is.finite(tam_kb))
             sprintf("Cada janela de %g kb recebe a cor da esp\u00e9cie com o maior %s. ",
                     round(tam_kb, 1), rotulo_met) else
             sprintf("Cada janela recebe a cor da esp\u00e9cie com o maior %s. ", rotulo_met),
           sprintf("A trilha tem mais janelas que pixels (~%s por coluna): cada coluna empilha as vencedoras na propor\u00e7\u00e3o em que aparecem.\n",
                   format(round(n_jan_med / max(n_col_med, 1)), big.mark = ".")),
           "Coluna de uma cor s\u00f3 = todas as janelas ali concordam. Cinza = empate exato no maior valor (sem vencedora). ",
           "Em branco = janelas sem nenhum hash (trecho de N).")) +
    tema

  arq_png <- file.path(out_dir, sprintf("%s%s_pintura_%s.png", nome_chr, JANELA_SUF, met))
  ggsave(arq_png, p, width = LARGURA, height = 1.9 + length(lista) * ALTURA_TRILHA,
         dpi = 300, limitsize = FALSE)

  # ------------------------------------------------------- diagnostico --
  # A CONCORDANCIA ENTRE VIZINHAS e o numero que decide se a pintura e
  # biologia ou ruido. Janelas vizinhas de verdade se sobrepoem 99% (passo de
  # 100 pb, janela de 10 kb) e concordam por construcao; por isso a conta usa
  # janelas a UMA LARGURA de distancia, as primeiras sem sobreposicao.
  # Ancestralidade vem em blocos, entao numa pintura verdadeira elas
  # concordam quase sempre. O acaso e a soma dos quadrados das proporcoes: a
  # chance de duas janelas sorteadas terem a mesma vencedora.
  for (tr in lista) {
    tot_esp <- colSums(tr$C)
    decid <- tot_esp[setdiff(names(tot_esp), "empate")]
    p_esp <- if (sum(decid) > 0) decid / sum(decid) else decid
    acaso <- sum(p_esp^2)
    com_dado <- sum(tot_esp)
    partes <- vapply(names(tot_esp), function(n)
      sprintf("%s %s", n, pct(tot_esp[[n]] / max(com_dado, 1))), character(1))
    vered <- if (is.na(tr$viz)) "?" else
             if (tr$viz > acaso + 0.25) "HA ESTRUTURA" else
             if (tr$viz > acaso + 0.08) "fraco" else "ruido"
    message(sprintf("[%s] %-11s k=%-3s sc=%-5s %s | sem dado %s | vizinhas a %s kb iguais %s (acaso %s) %s",
                    nome_chr, met, tr$k, tr$scaled, paste(partes, collapse = " | "),
                    pct(tr$sem_dado / max(tr$n_jan, 1)),
                    if (is.na(tr$lag_kb)) "?" else sprintf("%.0f", tr$lag_kb),
                    if (is.na(tr$viz)) "?" else pct(tr$viz), pct(acaso), vered))
  }
  message(sprintf(" %s", arq_png))
  rm(df, pedacos, p); gc(verbose = FALSE)
}
