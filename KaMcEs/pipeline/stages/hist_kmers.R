# =============================================================================
# hist_kmers.R - desenha o espectro de k-mers a partir do PLANO.
#
#   Rscript --vanilla hist_kmers.R <pasta_do_plano>
#
# O QUE DESENHAR NAO E DECIDIDO AQUI. O hist_plano.py ja escolheu tudo - quais
# curvas vao em qual figura, cor, traco, y transformado e
# cortado, limites, rotulos, nome do arquivo - e deixou em quatro tabelas:
#   figuras.tsv  uma linha por .png
#   curvas.tsv   uma linha por curva: cor, traco, rotulos
#   pontos.tsv   os pontos prontos para o ggplot
#   cortes.tsv   as linhas verticais do --corte (pode estar vazia)
# Este script so le e desenha. Decisao em Python roda e e testada em qualquer
# maquina; R so existe no cluster, entao aqui fica o minimo.
#
# Eixo x linear (abundancia do k-mer), ate o x_max do plano - menos nas
# figuras dos REPETITIVOS (./kamces filter-TE), em log, do xmin ao xmax do
# plano (escalax = log). Eixo y em log ou linear, conforme a figura (o
# --escalay ambos gera as duas).
# =============================================================================

sink(tempfile()); options(warn = -1)
lib_dir <- Sys.getenv("R_ENV_DIR", "/Storage/data1/yuri.dantas/scripts/R_env")
.libPaths(c(lib_dir, .libPaths()))
pacotes <- c("ggplot2")
faltando <- pacotes[!vapply(pacotes, requireNamespace, logical(1), quietly = TRUE)]
sink()
if (length(faltando) > 0)
  stop(sprintf("pacote(s) ausente(s) em %s: %s", lib_dir,
               paste(faltando, collapse = ", ")), call. = FALSE)
sink(tempfile())
suppressPackageStartupMessages(library(ggplot2, lib.loc = lib_dir))
sink()

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1)
  stop("uso: hist_kmers.R <pasta_do_plano>", call. = FALSE)
pasta <- args[1]

LARGURA_LINHA <- 0.7     # mm; a mesma em todas as curvas
ALPHA_AREA    <- 0.10    # a area e um veu, nunca um bloco: as linhas mandam

# TUDO COMO TEXTO, convertido a mao depois. Deixar o read.delim adivinhar
# transforma uma coluna toda vazia (d2_valor numa figura sem segunda
# dimensao) em NA logico, e "0.35"/"1.0" em numero numa figura e texto noutra.
le <- function(nome) {
  arq <- file.path(pasta, nome)
  if (!file.exists(arq)) stop(sprintf("plano incompleto: falta %s", arq), call. = FALSE)
  utils::read.delim(arq, colClasses = "character", quote = "", comment.char = "",
                    na.strings = character(0), encoding = "UTF-8",
                    stringsAsFactors = FALSE)
}
fig <- le("figuras.tsv")
cur <- le("curvas.tsv")
pts <- le("pontos.tsv")
cts <- le("cortes.tsv")
# os picos marcados; um plano de antes desta versao nao tem o arquivo
mks <- if (file.exists(file.path(pasta, "marcas.tsv"))) le("marcas.tsv") else
  data.frame(figura = character(0), stringsAsFactors = FALSE)
if (nrow(fig) == 0) stop("o plano nao tem nenhuma figura", call. = FALSE)
# O subtitulo longo vem quebrado pelo plano com as DUAS letras \n (uma TSV
# nao guarda quebra de linha); aqui elas viram a quebra de verdade.
fig$subtitulo <- gsub("\\n", "\n", fig$subtitulo, fixed = TRUE)
pts$x  <- as.numeric(pts$x)
pts$y  <- as.numeric(pts$y)
pts$y0 <- as.numeric(pts$y0)
cts$x  <- as.numeric(cts$x)
cts$vjust <- as.numeric(cts$vjust)
if (nrow(mks) > 0) {
  mks$x <- as.numeric(mks$x)
  mks$y <- as.numeric(mks$y)
}
cur$ordem <- as.integer(cur$ordem)

# Rotulos curtos no eixo y: 1.500.000 vira "1.5 M", 100.000 vira "100 k".
# UM VALOR POR VEZ: o format() de um vetor inteiro escolhe um formato comum a
# todos, e com quebras de 10 mil a 100 milhoes saia "1e+02 k" no lugar de
# "100 k" e "0e+00" no lugar do zero (foi o que a figura real mostrou).
fmt_curto <- function(v) {
  um <- function(x) {
    if (is.na(x)) return("")
    a <- abs(x)
    if (a >= 1e9) return(paste0(format(round(x / 1e9, 1), trim = TRUE), " G"))
    if (a >= 1e6) return(paste0(format(round(x / 1e6, 1), trim = TRUE), " M"))
    if (a >= 1e3) return(paste0(format(round(x / 1e3), trim = TRUE), " k"))
    format(signif(x, 3), trim = TRUE)
  }
  unname(vapply(v, um, character(1)))
}
# Nome de especie em italico na legenda: S. officinarum.
rotulos <- function(txt, italico) {
  if (!italico) return(txt)
  as.expression(lapply(txt, function(s) bquote(italic(.(s)))))
}

rotulos_facet <- labeller(k = function(v) paste0("k = ", v),
                          scaled = function(v) paste0("scaled = ", v))

tema <- theme_minimal(base_size = 13) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = "grey92"),
    strip.background = element_rect(fill = "#353535", colour = NA),
    strip.text = element_text(colour = "white", face = "bold", size = 11),
    axis.title = element_text(face = "bold", size = 12),
    axis.text = element_text(colour = "black", size = 9.5),
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.title = element_text(face = "bold", size = 11),
    legend.text = element_text(size = 10.5),
    legend.key.width = grid::unit(1.6, "lines"),
    # espaco entre as colunas: sem ele o "1000" do fim de um painel encostava
    # no "0" do seguinte e se lia "10000"
    panel.spacing.x = grid::unit(1.3, "lines"),
    plot.title = element_text(face = "bold", size = 15, hjust = 0.5),
    plot.subtitle = element_text(colour = "grey30", size = 10.5, hjust = 0.5))

# ------------------------------------------------------------ uma figura --
desenha <- function(f) {
  cc <- cur[cur$figura == f$id, , drop = FALSE]
  cc <- cc[order(cc$ordem), , drop = FALSE]
  pp <- pts[pts$figura == f$id, , drop = FALSE]
  if (nrow(pp) == 0 || nrow(cc) == 0) {
    message(sprintf("   AVISO: %s sem pontos - pulado", basename(f$arquivo)))
    return(FALSE)
  }
  # a ordem das curvas e a ordem de desenho: o plano poe o normal
  # (tracejado) antes do filtrado, que vem por cima e cobre o tracejado onde
  # as duas curvas coincidem
  pp$curva  <- factor(pp$curva, levels = cc$curva)
  i_curva   <- match(as.character(pp$curva), cc$curva)
  ch1       <- unique(cc$cor_chave)
  pp$cor    <- factor(cc$cor_chave[i_curva], levels = ch1)
  cores     <- stats::setNames(cc$cor_hex[match(ch1, cc$cor_chave)], ch1)
  rot1      <- cc$cor_rotulo[match(ch1, cc$cor_chave)]
  pp$k      <- factor(pp$k, levels = as.character(sort(unique(as.integer(pp$k)))))
  pp$scaled <- factor(pp$scaled, levels = as.character(sort(unique(as.integer(pp$scaled)))))
  log_y     <- f$escalay == "log"
  d2_tipo   <- f$d2_tipo
  tem_d2    <- d2_tipo == "linetype"
  if (tem_d2) {
    ch2   <- unique(cc$d2_chave)
    pp$d2 <- factor(cc$d2_chave[i_curva], levels = ch2)
  }

  p <- ggplot(pp, aes(x = x, y = y, group = curva))
  if (f$tipo == "area")
    p <- p + geom_ribbon(aes(ymin = y0, ymax = y, fill = cor), alpha = ALPHA_AREA,
                         colour = NA, show.legend = FALSE)
  if (tem_d2) {
    v2   <- cc$d2_valor[match(ch2, cc$d2_chave)]
    rot2 <- rotulos(cc$d2_rotulo[match(ch2, cc$d2_chave)], f$italico_d2 == "1")
    # a chave do traco em cinza: a cor e da outra legenda
    g2   <- if (f$mostra_d2 == "1")
      guide_legend(order = 2, override.aes = list(colour = "grey25", linewidth = 1.1))
    else "none"
    p <- p + geom_line(aes(colour = cor, linetype = d2), linewidth = LARGURA_LINHA) +
      scale_linetype_manual(values = stats::setNames(v2, ch2), breaks = ch2,
                            labels = rot2, name = f$leg_d2, guide = g2)
  } else {
    p <- p + geom_line(aes(colour = cor), linewidth = LARGURA_LINHA)
  }
  g1 <- if (f$mostra_cor == "1")
    guide_legend(order = 1, nrow = if (length(ch1) > 5) 2 else 1, byrow = TRUE,
                 override.aes = list(linewidth = 1.4, linetype = "solid"))
  else "none"
  p <- p +
    scale_colour_manual(values = cores, breaks = ch1,
                        labels = rotulos(rot1, f$italico_cor == "1"),
                        name = f$leg_cor, guide = g1) +
    facet_grid(k ~ scaled, labeller = rotulos_facet, scales = "free_y") +
    labs(title = f$titulo, subtitle = f$subtitulo, x = f$xlab, y = f$ylab) +
    tema
  # os picos marcados tambem usam o fill (o miolo do ponto, na cor da curva)
  mk <- if (nrow(mks) > 0) mks[mks$figura == f$id, , drop = FALSE] else mks
  if (f$tipo == "area" || nrow(mk) > 0)
    p <- p + scale_fill_manual(values = cores, guide = "none")

  # as linhas do --corte, so nos paineis onde a especie esta
  cx <- cts[cts$figura == f$id, , drop = FALSE]
  if (nrow(cx) > 0) {
    cx$k      <- factor(cx$k, levels = levels(pp$k))
    cx$scaled <- factor(cx$scaled, levels = levels(pp$scaled))
    for (h in unique(cx$cor_hex)) {
      # (o geom_vline nunca herda o aes do grafico; nao precisa dizer)
      p <- p + geom_vline(data = cx[cx$cor_hex == h, , drop = FALSE],
                          aes(xintercept = x), colour = h, linetype = "dotted",
                          linewidth = 0.5)
    }
    p <- p + geom_text(data = cx, aes(x = x, y = Inf, label = rotulo, vjust = vjust),
                       hjust = -0.25, size = 3, colour = "grey30", inherit.aes = FALSE)
  }

  # OS PICOS: circulo no 1o maximo depois do erro, triangulo no pico da
  # profundidade; miolo na cor da curva, anel branco (para nao sumir em cima
  # das linhas), e o valor de x ao lado, em cinza. check_overlap tira o
  # rotulo que encostaria em outro - o valor de todos esta no _picos.tsv.
  if (nrow(mk) > 0) {
    tipos_mk <- intersect(c("primeiro", "profundidade"), unique(mk$tipo))
    mk$tipo   <- factor(mk$tipo, levels = tipos_mk)
    mk$cor    <- factor(mk$cor_chave, levels = ch1)
    mk$k      <- factor(mk$k, levels = levels(pp$k))
    mk$scaled <- factor(mk$scaled, levels = levels(pp$scaled))
    formas    <- c(primeiro = 21, profundidade = 24)[tipos_mk]
    nomes_mk  <- c(primeiro = "1º máximo depois do erro",
                   profundidade = "pico da profundidade (~ = ombro)")[tipos_mk]
    p <- p +
      geom_point(data = mk, aes(x = x, y = y, shape = tipo, fill = cor),
                 colour = "white", size = 2.6, stroke = 0.6, inherit.aes = FALSE) +
      geom_text(data = mk, aes(x = x, y = y, label = rotulo), vjust = -1.0,
                size = 2.6, colour = "grey20", check_overlap = TRUE, inherit.aes = FALSE) +
      scale_shape_manual(values = formas, breaks = tipos_mk, labels = unname(nomes_mk),
                         name = "picos",
                         guide = guide_legend(order = 3, override.aes = list(
                           fill = "grey40", colour = "white", size = 3)))
  }

  # x linear, ate o x_max do plano (que ja mandou so ate ali, mais um ponto
  # para a linha chegar a borda); nos repetitivos, em log, do xmin (o corte do
  # filter-TE) ao xmax - os limites do coord_cartesian vao na unidade do dado,
  # e a escala os transforma. Um plano de antes desta versao nao tem escalax.
  if (identical(f$escalax, "log")) {
    p <- p + scale_x_log10(labels = fmt_curto, expand = expansion(mult = c(0.01, 0.02))) +
      coord_cartesian(xlim = c(as.numeric(f$xmin), as.numeric(f$xmax)))
  } else {
    p <- p + scale_x_continuous(expand = expansion(mult = c(0, 0.02))) +
      coord_cartesian(xlim = c(0, as.numeric(f$xmax)))
  }
  if (log_y) {
    p <- p + scale_y_log10(labels = fmt_curto)
  } else {
    p <- p + scale_y_continuous(limits = c(0, NA), labels = fmt_curto,
                                expand = expansion(mult = c(0, 0.05)))
  }

  ggsave(f$arquivo, p, width = as.numeric(f$largura), height = as.numeric(f$altura),
         dpi = 300, limitsize = FALSE)
  message(sprintf(" %s", f$arquivo))
  TRUE
}

# ------------------------------------------------------------------ figuras --
GRAVADOS <- character(0)
FALHAS   <- character(0)
for (i in seq_len(nrow(fig))) {
  f <- fig[i, , drop = FALSE]
  ok <- tryCatch(desenha(f), error = function(e) {
    message(sprintf("   ERRO em %s: %s", basename(f$arquivo), conditionMessage(e)))
    NA
  })
  if (isTRUE(ok)) GRAVADOS <- c(GRAVADOS, f$arquivo)
  if (is.na(ok)) FALHAS <- c(FALHAS, f$arquivo)
}

if (length(GRAVADOS) > 0)
  message(sprintf("   %d figura(s): %s", length(GRAVADOS),
                  paste(basename(GRAVADOS), collapse = ", ")))
if (length(FALHAS) > 0) {
  message(sprintf("   %d figura(s) FALHARAM: %s", length(FALHAS),
                  paste(basename(FALHAS), collapse = ", ")))
  quit(save = "no", status = 1)
}
if (length(GRAVADOS) == 0) {
  message("   NENHUMA figura foi gravada.")
  quit(save = "no", status = 1)
}
