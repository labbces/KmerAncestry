#!/usr/bin/env Rscript
# resumo_validacao.R
# Resume os resultados do sliding (KaMcEs) da etapa de validação.
#
# Uso:
#   Rscript resumo_validacao.R --out PASTA_SAIDA [--pattern REGEX] PASTA1 [PASTA2 ...]
#   --pattern filtra os arquivos pelo nome (ex.: "^of_" só LA Purple)
#   PASTAs: as Chr_SP_indexes_parquet_valid_* (busca recursiva dentro delas)
#
# Saídas (pequenas, para levar ao notebook):
#   summary.tsv        uma linha por genoma × cromossomo × catálogo × k × scaled
#                      com acerto (% de janelas) e margem de separação
#   curves.tsv.gz      curvas já suavizadas (mediana móvel de 1 Mb, faixa p25–p75),
#                      amostradas a cada 100 kb — base para as figuras de exemplo
#   arquivos_lidos.tsv como cada arquivo foi interpretado (CONFIRA esta tabela)
#   especies_lidas.tsv como cada reference_name virou espécie (CONFIRA também)
#
# Requer: data.table e (arrow OU nanoparquet)

suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
out_dir <- "resumo_validacao"; padrao <- NULL; pastas <- character()
i <- 1
while (i <= length(args)) {
  if (args[i] == "--out")          { out_dir <- args[i + 1]; i <- i + 2 }
  else if (args[i] == "--pattern") { padrao  <- args[i + 1]; i <- i + 2 }
  else                             { pastas  <- c(pastas, args[i]); i <- i + 1 }
}
if (!length(pastas)) pastas <- "."
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

JANELA_MEDIANA <- 1e6   # mediana móvel de 1 Mb
PASSO_SAIDA    <- 1e5   # um ponto a cada 100 kb nas curvas exportadas
ESPECIES <- c("officinarum", "spontaneum", "robustum", "barberi")

# ---------------------------------------------------------------- leitura
ler_parquet <- function(f) {
  if (requireNamespace("arrow", quietly = TRUE)) {
    as.data.table(arrow::read_parquet(f))
  } else if (requireNamespace("nanoparquet", quietly = TRUE)) {
    as.data.table(nanoparquet::read_parquet(f))
  } else {
    stop("Instale o pacote 'arrow' ou 'nanoparquet'.")
  }
}

# primeira coluna que bate exatamente; senão, a primeira que contém o termo
achar_coluna <- function(nomes, candidatos) {
  exato <- candidatos[candidatos %in% nomes]
  if (length(exato)) return(exato[1])
  for (cand in candidatos) {
    h <- grep(cand, nomes, value = TRUE, ignore.case = TRUE, fixed = FALSE)
    if (length(h)) return(h[1])
  }
  NA_character_
}

# ---------------------------------------------------------------- interpretação dos nomes
# catálogo a partir da pasta Chr_SP_indexes_parquet_valid_* (ou do caminho todo)
catalogo_de <- function(f) {
  # usa o ÚLTIMO trecho "..._valid_*" do caminho (a pasta-mãe também se chama assim)
  pedacos <- regmatches(f, gregexpr("Chr_SP_indexes_parquet_valid[^/\\\\]*", f))[[1]]
  p <- tolower(if (length(pedacos)) pedacos[length(pedacos)] else f)
  base <- if (grepl("normali[sz]", p)) "Normalized" else "Uniformized"
  sub  <- if (grepl("exclusiv|exclusive|excl", p)) "exclusive"
          else if (grepl("repetit|repeat|filter.?te", p)) "repetitive"
          else ""
  trimws(paste(base, sub))
}

especie_de <- function(x) {
  x <- tolower(as.character(x))
  out <- rep(NA_character_, length(x))
  prefixos <- c(officinarum = "offic", spontaneum = "spont",
                robustum = "robus", barberi = "barb")
  for (s in names(prefixos)) out[is.na(out) & grepl(prefixos[[s]], x)] <- s
  out
}

genoma_de <- function(f) {
  s <- tolower(paste(basename(dirname(f)), basename(f)))
  if (grepl("ap85", s))                         return("AP85-441")
  if (grepl("npx", s))                          return("NpX")
  if (grepl("purple|lap|(^|[^a-z])of_", s))     return("LA Purple")
  if (grepl("(^|[^a-z])sp_", s))                return("NpX")
  NA_character_
}

esperada_de <- function(genoma) {
  if (is.na(genoma)) return(NA_character_)
  switch(genoma, "LA Purple" = "officinarum", "NpX" = "spontaneum",
         "AP85-441" = "spontaneum", NA_character_)
}

num_do_nome <- function(b, padrao) {
  m <- regmatches(b, regexpr(padrao, b, perl = TRUE))
  if (length(m)) as.integer(gsub("[^0-9]", "", m)) else NA_integer_
}

cromossomo_de <- function(b) {
  m <- regmatches(b, regexpr("Chr[0-9]+[A-Za-z]?", b, ignore.case = TRUE))
  if (length(m)) m else NA_character_
}

# ---------------------------------------------------------------- curvas suavizadas
suavizar <- function(pos, C, passo) {
  o <- order(pos); pos <- pos[o]; C <- C[o]
  C[is.na(C)] <- 0
  n <- length(C)
  if (n < 3) return(NULL)
  kw <- max(3L, as.integer(round(JANELA_MEDIANA / passo)))
  if (kw %% 2 == 0) kw <- kw + 1L
  if (kw > n) kw <- if (n %% 2 == 1) n else n - 1L
  med <- as.numeric(runmed(C, kw, endrule = "median"))
  idx <- unique(c(seq(1L, n, by = max(1L, as.integer(round(PASSO_SAIDA / passo)))), n))
  h <- kw %/% 2
  q <- vapply(idx, function(i) {
    quantile(C[max(1L, i - h):min(n, i + h)], c(0.25, 0.75), names = FALSE)
  }, numeric(2))
  data.table(pos = pos[idx], med = med[idx], p25 = q[1, ], p75 = q[2, ])
}

# ---------------------------------------------------------------- um arquivo
processar <- function(f) {
  b <- basename(f)
  info <- data.table(
    file = f, catalog = catalogo_de(f), genome = genoma_de(f),
    chromosome = cromossomo_de(b),
    k = num_do_nome(b, "_k[0-9]+(?=_)"), scaled = num_do_nome(b, "_sc[0-9]+(?=_)")
  )
  info[, expected := esperada_de(genome)]

  dt <- ler_parquet(f)
  nm <- names(dt)
  cC   <- achar_coluna(nm, c("window_containment_in_reference", "containment", "contencao", "contenção"))
  cRef <- achar_coluna(nm, c("reference_name", "reference", "species", "ref_name"))
  cIni <- achar_coluna(nm, c("start", "window_start", "inicio"))
  cFim <- achar_coluna(nm, c("end", "window_end", "fim"))
  cRec <- achar_coluna(nm, c("record_id", "record", "seqname", "chrom"))
  cN   <- achar_coluna(nm, c("window_hash_count", "hash_count", "n_hashes"))
  if (anyNA(c(cC, cRef, cIni))) {
    stop("colunas não encontradas (contenção/referência/início). Colunas do arquivo: ",
         paste(nm, collapse = ", "))
  }
  if (is.na(info$k)      && "ksize"  %in% nm) info[, k := as.integer(dt$ksize[1])]
  if (is.na(info$scaled) && "scaled" %in% nm) info[, scaled := as.integer(dt$scaled[1])]

  manter <- if (!is.na(cN)) dt[[cN]] > 0 else rep(TRUE, nrow(dt))
  manter[is.na(manter)] <- FALSE
  d <- data.table(
    rec   = if (is.na(cRec)) "seq" else as.character(dt[[cRec]]),
    start = as.numeric(dt[[cIni]]),
    end   = if (is.na(cFim)) as.numeric(dt[[cIni]]) else as.numeric(dt[[cFim]]),
    ref   = as.character(dt[[cRef]]),
    C     = as.numeric(dt[[cC]])
  )[manter]
  rm(dt)
  d[, sp := especie_de(ref)]
  refs <- unique(d[, .(reference_name = ref, species = sp)])
  d <- d[!is.na(sp), .(C = max(C, na.rm = TRUE)), by = .(rec, start, end, sp)]

  w <- dcast(d, rec + start + end ~ sp, value.var = "C")
  spp <- intersect(ESPECIES, names(w))
  esp <- info$expected
  if (is.na(esp) || !(esp %in% spp) || length(spp) < 2) {
    stop("espécie esperada (", esp, ") ou concorrentes ausentes; espécies lidas: ",
         paste(spp, collapse = ", "))
  }
  for (s in spp) set(w, which(is.na(w[[s]])), s, 0)
  outras <- setdiff(spp, esp)
  Cexp <- w[[esp]]
  Coth <- do.call(pmax, lapply(outras, function(s) w[[s]]))
  m <- as.matrix(w[, spp, with = FALSE])
  topo <- spp[max.col(m, ties.method = "first")]
  inform <- (Cexp + Coth) > 0               # janelas com algum sinal
  certo <- Cexp > Coth

  erros <- table(topo[inform & !certo])
  resumo <- cbind(info[, !"file"], data.table(
    n_windows          = nrow(w),
    n_informative      = sum(inform),
    accuracy_pct       = 100 * mean(certo[inform]),
    margin_median      = median((Cexp - Coth)[inform]),
    C_expected_median  = median(Cexp[inform]),
    C_competitor_median = median(Coth[inform]),
    main_confusion     = if (length(erros)) names(erros)[which.max(erros)] else NA_character_
  ))

  passo <- median(diff(sort(unique(w$start))))
  if (!is.finite(passo) || passo <= 0) passo <- 1000
  curvas <- rbindlist(lapply(split(w, by = "rec"), function(wr) {
    rbindlist(lapply(spp, function(s) {
      cv <- suavizar((wr$start + wr$end) / 2, wr[[s]], passo)
      if (is.null(cv)) return(NULL)
      cv[, `:=`(rec = wr$rec[1], species = s)]
    }))
  }))
  curvas <- cbind(info[rep(1, nrow(curvas)), .(genome, chromosome, catalog, k, scaled)], curvas)

  list(info = info, resumo = resumo, curvas = curvas, refs = refs)
}

# ---------------------------------------------------------------- todos
arqs <- unlist(lapply(pastas, list.files, pattern = "\\.parquet$",
                      recursive = TRUE, full.names = TRUE))
if (!is.null(padrao)) arqs <- arqs[grepl(padrao, basename(arqs), ignore.case = TRUE)]
if (!length(arqs)) stop("Nenhum .parquet encontrado em: ", paste(pastas, collapse = ", "),
                        if (!is.null(padrao)) paste0(" (padrão: ", padrao, ")"))
message(length(arqs), " arquivos .parquet encontrados.")

res <- vector("list", length(arqs))
for (i in seq_along(arqs)) {
  message(sprintf("[%d/%d] %s", i, length(arqs), arqs[i]))
  res[[i]] <- tryCatch(processar(arqs[i]), error = function(e) {
    message("   !! pulado: ", conditionMessage(e))
    list(info = data.table(file = arqs[i], erro = conditionMessage(e)))
  })
}

lidos <- rbindlist(lapply(res, `[[`, "info"), fill = TRUE)
resumo <- rbindlist(lapply(res, `[[`, "resumo"), fill = TRUE)
curvas <- rbindlist(lapply(res, `[[`, "curvas"), fill = TRUE)
refs <- unique(rbindlist(lapply(res, `[[`, "refs"), fill = TRUE))

fwrite(lidos,  file.path(out_dir, "arquivos_lidos.tsv"), sep = "\t")
fwrite(refs,   file.path(out_dir, "especies_lidas.tsv"), sep = "\t")
if (nrow(resumo)) {
  setorder(resumo, genome, chromosome, catalog, k, scaled)
  fwrite(resumo, file.path(out_dir, "summary.tsv"), sep = "\t")
}
if (nrow(curvas)) fwrite(curvas, file.path(out_dir, "curves.tsv.gz"), sep = "\t")

message("\nCatálogos reconhecidos:")
print(lidos[, .N, by = .(catalog)])
message("Genomas reconhecidos:")
print(lidos[, .N, by = .(genome, expected)])
n_err <- if ("erro" %in% names(lidos)) sum(!is.na(lidos$erro)) else 0
message(sprintf("\nPronto: %d resumidos, %d pulados. Saída em %s/", nrow(resumo), n_err, out_dir))
