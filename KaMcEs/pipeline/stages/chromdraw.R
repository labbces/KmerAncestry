# =============================================================================
# chromdraw.R - chama o pacote chromDraw (Bioconductor; Janecka e Lysak) para
# cada figura de uma lista. Quem monta as listas e acaba os SVG e o
# pintura_chromdraw.py (./kamces pintura --modo moda).
#
#   Rscript --vanilla chromdraw.R desenha <lista.tsv>
#       uma linha por figura: dados <TAB> cores <TAB> pasta de saida
#       (o formato de texto do chromDraw: KARYOTYPE/CHR/BLOCK e COLOR)
#   Rscript --vanilla chromdraw.R png <lista.tsv>
#       uma linha por figura: svg <TAB> png <TAB> largura em pixels
#       (so com o pacote rsvg instalado; sem ele, so o SVG - o PNG e opcional)
#
# O chromDraw fica no R_ENV_DIR, como o ggplot2. Para instalar UMA VEZ (compila
# C++ e traz o GenomicRanges junto; uns minutos):
#   Rscript -e 'install.packages("BiocManager", lib = "<R_ENV_DIR>", repos = "https://cloud.r-project.org")'
#   Rscript -e '.libPaths("<R_ENV_DIR>"); BiocManager::install("chromDraw", lib = "<R_ENV_DIR>", update = FALSE)'
# =============================================================================

lib_dir <- Sys.getenv("R_ENV_DIR", "/Storage/data1/yuri.dantas/scripts/R_env")
.libPaths(c(lib_dir, .libPaths()))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2 || !(args[1] %in% c("desenha", "png")))
  stop("uso: chromdraw.R desenha|png <lista.tsv>", call. = FALSE)
modo  <- args[1]
lista <- utils::read.delim(args[2], header = FALSE, sep = "\t", quote = "",
                           colClasses = "character", comment.char = "")

if (modo == "desenha") {
  if (!requireNamespace("chromDraw", quietly = TRUE))
    stop(sprintf(paste0(
      "o pacote chromDraw nao esta em %s. Para instalar uma vez:\n",
      "  Rscript -e 'install.packages(\"BiocManager\", lib = \"%s\", repos = \"https://cloud.r-project.org\")'\n",
      "  Rscript -e '.libPaths(\"%s\"); BiocManager::install(\"chromDraw\", lib = \"%s\", update = FALSE)'"),
      lib_dir, lib_dir, lib_dir, lib_dir), call. = FALSE)
  falhas <- 0L
  for (i in seq_len(nrow(lista))) {
    # a mesma chamada da vinheta do pacote: argc/argv, como um main() de C
    argv <- c("chromDraw", "-c", lista[i, 2], "-d", lista[i, 1], "-o", lista[i, 3])
    r <- tryCatch(chromDraw::chromDraw(argc = length(argv), argv = argv),
                  error = function(e) {
                    message(sprintf("ERROR [chromDraw] %s: %s", lista[i, 1],
                                    conditionMessage(e)))
                    -1L
                  })
    if (!identical(as.integer(r), 0L)) falhas <- falhas + 1L
  }
  if (falhas > 0L) {
    message(sprintf("ERROR [chromDraw] %d de %d figura(s) falharam", falhas, nrow(lista)))
    quit(save = "no", status = 1)
  }
} else {
  if (!requireNamespace("rsvg", quietly = TRUE)) {
    message("INFO [png] o pacote rsvg nao esta no R_ENV_DIR: so o SVG (o PNG e opcional)")
    quit(save = "no", status = 0)
  }
  for (i in seq_len(nrow(lista)))
    rsvg::rsvg_png(lista[i, 1], lista[i, 2], width = as.integer(lista[i, 3]))
}
