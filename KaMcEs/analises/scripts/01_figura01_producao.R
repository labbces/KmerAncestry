# =============================================================================
# 01_figura01_producao.R - Figura 1 do TCC (secao 1.1)
#
# Producao mundial de cana-de-acucar, beterraba acucareira e outras culturas
# acucareiras, 1961-2024 (FAOSTAT).
# Entrada: dados/faostat_culturas.csv. Saida: figuras/figura01_producao.png
# =============================================================================
library(readr)
library(dplyr)
library(ggplot2)
library(scales)

arg  <- grep("^--file=", commandArgs(FALSE), value = TRUE)
RAIZ <- if (length(arg)) normalizePath(file.path(dirname(sub("^--file=", "", arg[1])), ".."), "/") else normalizePath("..", "/")
for (p in c("figuras", "tabelas")) dir.create(file.path(RAIZ, p), showWarnings = FALSE)

nomes <- c("Sugar cane" = "Cana-de-açúcar", "Sugar beet" = "Beterraba açucareira",
           "Other sugar crops n.e.c." = "Outras culturas açucareiras")
cores <- c("Cana-de-açúcar" = "#1b7837", "Beterraba açucareira" = "#b35806",
           "Outras culturas açucareiras" = "#2166ac")

producao <- read_csv(file.path(RAIZ, "dados/faostat_culturas.csv"), show_col_types = FALSE) %>%
  filter(Element == "Production") %>%
  mutate(Cultura = recode(Item, !!!nomes))

p <- ggplot(producao, aes(Year, Value, color = Cultura)) +
  geom_line(linewidth = 1) +
  geom_point(size = 1.2) +
  scale_y_continuous(labels = label_number(scale = 1e-6, suffix = " M")) +
  scale_x_continuous(breaks = pretty_breaks(n = 12)) +
  scale_color_manual(values = cores, name = "Cultura") +
  labs(title = "Produção mundial de culturas açucareiras (1961–2024)", x = "Ano",
       y = "Produção (toneladas)", caption = "Fonte: FAOSTAT") +
  theme_minimal(base_size = 14) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(colour = "grey85", linewidth = 0.45),
        panel.border = element_rect(colour = "grey70", fill = NA, linewidth = 0.5),
        axis.title = element_text(face = "bold", size = 13),
        axis.text = element_text(colour = "black", size = 10),
        axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "bottom", legend.title = element_text(face = "bold", size = 13),
        legend.text = element_text(size = 12),
        plot.title = element_text(face = "bold", size = 16, hjust = 0.5))

ggsave(file.path(RAIZ, "figuras/figura01_producao.png"), p, width = 9, height = 7, dpi = 300, bg = "white")
cat("figura01_producao.png\n")
