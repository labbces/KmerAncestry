# =============================================================================
# 03_figura09_custo.R - Figura 9 do TCC e razoes citadas na secao 4.1
#
# Tempo, memoria e tamanho da saida de KMC, FracMinHash, Sourmash e Branchwater
# em 13 valores de k, para uma amostra por especie.
# Entrada: dados/custo_computacional.csv, montada com as saidas dos scripts de
# testes/custo_computacional/.
# Saidas: figuras/figura09_custo.png
#         tabelas/custo_razoes_k.csv      maximo/minimo entre os k, por amostra
#         tabelas/custo_razoes_input.csv  maior/menor entrada, por k
# =============================================================================
library(dplyr)
library(tidyr)
library(ggplot2)
library(scales)
library(showtext)

arg  <- grep("^--file=", commandArgs(FALSE), value = TRUE)
RAIZ <- if (length(arg)) normalizePath(file.path(dirname(sub("^--file=", "", arg[1])), ".."), "/") else normalizePath("..", "/")
for (p in c("figuras", "tabelas")) dir.create(file.path(RAIZ, p), showWarnings = FALSE)
fonte <- tryCatch({
  font_add_google("IBM Plex Sans", "ibm"); showtext_auto(); showtext_opts(dpi = 300); "ibm"
}, error = function(e) { message("IBM Plex Sans indisponivel"); "" })

BASE  <- 18
CORES <- c("KMC" = "#f71480", "FracMinHash" = "#76069a", "Sourmash" = "#006bff", "Branchwater" = "#77c251")
ROT   <- c(elapsed = "Tempo (s)", mem_gb = "Memória RAM (GB)", size_mb = "Output (MB)")

dados <- read.csv(file.path(RAIZ, "dados/custo_computacional.csv"), sep = ";", fileEncoding = "UTF-8-BOM",
                  strip.white = TRUE, check.names = FALSE)
names(dados) <- trimws(names(dados))
dados <- dados %>%
  mutate(software = factor(software, levels = names(CORES)),
         mem_gb = mem / 1024^2,          # KB para GB
         size_mb = size / 1024^2)        # bytes para MB
stopifnot(nrow(dados) == 4 * 4 * 13)     # ferramentas x amostras x k

longo <- dados %>%
  select(sample, k, software, g_size_gpb, elapsed, mem_gb, size_mb) %>%
  pivot_longer(c(elapsed, mem_gb, size_mb), names_to = "metrica", values_to = "valor") %>%
  mutate(metrica = factor(metrica, levels = names(ROT)))

p <- ggplot(longo, aes(k, valor, colour = software)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  facet_grid(metrica ~ sample, scales = "free_y", labeller = labeller(metrica = ROT)) +
  scale_colour_manual(values = CORES, name = "Software") +
  scale_x_continuous(breaks = sort(unique(longo$k))) +
  scale_y_log10(labels = label_number(big.mark = ".", decimal.mark = ",")) +
  labs(x = "Tamanho do k-mer (k)", y = NULL) +
  theme_minimal(base_size = BASE, base_family = fonte) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(colour = "grey85", linewidth = 0.45),
        panel.border = element_rect(colour = "grey70", fill = NA, linewidth = 0.5),
        strip.background = element_rect(fill = "#2B2B2B", colour = NA),
        strip.text = element_text(colour = "white", face = "bold", size = BASE - 2),
        strip.text.x = element_text(face = "bold.italic"),
        axis.title = element_text(face = "bold", size = BASE - 1),
        axis.text = element_text(colour = "black", size = BASE - 6),
        legend.position = "bottom", legend.title = element_text(face = "bold", size = BASE - 1),
        legend.text = element_text(size = BASE - 2))
ggsave(file.path(RAIZ, "figuras/figura09_custo.png"), p, width = 20, height = 11, dpi = 300, bg = "white")

razoes_k <- longo %>%
  group_by(metrica, software, sample) %>%
  summarise(minimo = min(valor), k_minimo = k[which.min(valor)], maximo = max(valor),
            k_maximo = k[which.max(valor)], razao = maximo / minimo, .groups = "drop")
razoes_input <- longo %>%
  group_by(metrica, software, k) %>%
  summarise(razao = valor[which.max(g_size_gpb)] / valor[which.min(g_size_gpb)], .groups = "drop")
write.csv(razoes_k, file.path(RAIZ, "tabelas/custo_razoes_k.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(razoes_input, file.path(RAIZ, "tabelas/custo_razoes_input.csv"), row.names = FALSE, fileEncoding = "UTF-8")
razoes_k %>% filter(metrica == "elapsed") %>% group_by(software) %>%
  summarise(menor = round(min(razao), 2), maior = round(max(razao), 2)) %>% as.data.frame() %>% print()
