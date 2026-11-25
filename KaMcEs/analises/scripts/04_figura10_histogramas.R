# =============================================================================
# 04_figura10_histogramas.R - Figura 10 do TCC (secao 4.3)
# Histogramas de k-mers (k = 50, scaled = 500) dos catalogos completo,
# uniformizado e normalizado: especies nas colunas, tipos nas linhas.
#
#   - eixos lineares; o eixo y de cada painel e cortado para mostrar o
#     primeiro pico (o valor da abundancia 1, fora da escala, vai no canto)
#   - faixa cinza: zona de erro (abundancia ate 30% do primeiro pico)
#   - ponto: primeiro pico de cobertura
#   - linha tracejada: corte da normalizacao digital (maior queda relativa)
#
# Entrada: dados/hist/hist.tsv. Saida: figuras/figura10_histogramas.png
# =============================================================================
library(ggplot2)
library(dplyr)
library(tidyr)
library(stringr)
library(scales)
library(ggtext)
library(fishualize)
library(showtext)

# ---------------------------------------------------------------- parametros --
# pasta do repositorio (o script pode ser chamado de qualquer lugar)
arg  <- grep("^--file=", commandArgs(FALSE), value = TRUE)
RAIZ <- if (length(arg)) normalizePath(file.path(dirname(sub("^--file=", "", arg[1])), ".."), "/") else normalizePath("..", "/")
for (p in c("figuras", "tabelas")) dir.create(file.path(RAIZ, p), showWarnings = FALSE)
ARQUIVO   <- file.path(RAIZ, "dados/hist/hist.tsv")
SAIDA     <- file.path(RAIZ, "figuras/figura10_histogramas.png")
ABUND_MAX <- 45        # ate onde o eixo x vai
FOLGA_Y   <- 1.15      # o topo de cada painel fica 15% acima da curva visivel
PALETA    <- "Scarus_quoyi"   # fishualize
BASE_SIZE <- 18

# fonte do tema (precisa de internet na primeira vez)
fonte <- tryCatch({
  font_add_google("IBM Plex Sans", "ibm")
  showtext_auto()
  showtext_opts(dpi = 300)
  "ibm"
}, error = function(e) {
  message("IBM Plex Sans indisponivel; usando a fonte padrao")
  ""
})

# ---------------------------------------------------------------- tema --------
# tema_tcc do figura_custo_computacional.R
tema_tcc <- theme_minimal(base_size = BASE_SIZE, base_family = fonte) +
  theme(
    panel.grid.minor   = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(colour = "grey85", linewidth = 0.45),
    panel.border       = element_rect(colour = "grey70", fill = NA, linewidth = 0.5),
    strip.background   = element_rect(fill = "#2B2B2B", colour = NA),
    strip.text         = element_text(colour = "white", face = "bold",
                                      size = BASE_SIZE - 2),
    axis.title         = element_text(face = "bold", size = BASE_SIZE - 1),
    axis.text          = element_text(colour = "black", size = BASE_SIZE - 4),
    axis.text.x        = element_text(angle = 45, hjust = 1),
    legend.position    = "bottom",
    legend.title       = element_text(face = "bold", size = BASE_SIZE - 1),
    legend.text        = element_text(size = BASE_SIZE - 2),
    plot.title         = element_text(face = "bold", size = BASE_SIZE + 2, hjust = 0.5),
    plot.background    = element_rect(fill = "white", colour = NA),
    panel.background   = element_rect(fill = "white", colour = NA)
  )
eixo_x_reto <- theme(axis.text.x = element_text(angle = 0, hjust = 0.5))

# ---------------------------------------------------------------- dados -------
# o hist.tsv tem cabecalhos repetidos no meio e um Ctrl+Z na ultima linha
bruto <- read.delim(ARQUIVO, colClasses = "character")
dados <- bruto %>%
  filter(catalogo != "catalogo", !is.na(n_kmers), n_kmers != "") %>%
  mutate(across(c(filtrado, abundancia, n_kmers), as.numeric)) %>%
  filter(filtrado == 0) %>%                       # so os catalogos sem filtro
  mutate(tipo = recode(tipo, normal = "Completo", uniformizado = "Uniformizado",
                       normalizado = "Normalizado"),
         tipo = factor(tipo, levels = c("Completo", "Uniformizado", "Normalizado")),
         especie = factor(especie,
                          levels = c("barberi", "officinarum", "robustum", "spontaneum"))) %>%
  select(tipo, especie, abundancia, n_kmers) %>%
  # abundancias ausentes valem zero
  complete(nesting(tipo, especie), abundancia = 1:max(abundancia),
           fill = list(n_kmers = 0)) %>%
  arrange(tipo, especie, abundancia)

# ---------------------------------------------------------------- picos -------
# Primeiro pico: media movel de 3; primeiro vale depois da abundancia 1 e o
# primeiro maximo depois dele (ate 100), pelo menos 2% acima do vale.
acha_pico <- function(a, n) {
  s <- stats::filter(n, rep(1 / 3, 3), sides = 2)
  vale <- NA
  for (i in 3:100) {
    if (is.na(vale) && s[i] <= s[i - 1] && s[i] < s[i + 1]) {
      vale <- i
    } else if (!is.na(vale) && s[i] >= s[i - 1] && s[i] > s[i + 1]) {
      if (s[i] >= 1.02 * s[vale]) {
        janela <- (i - 2):(i + 2)
        return(a[janela[which.max(n[janela])]])
      }
      return(NA)
    }
  }
  NA
}
# Corte da normalizacao: a maior queda relativa entre abundancias vizinhas
acha_corte <- function(a, n) {
  i <- 5:39
  a[i[which.min(n[i + 1] / n[i])]] + 0.5
}

resumo <- dados %>%
  group_by(tipo, especie) %>%
  summarise(pico  = acha_pico(abundancia, n_kmers),
            corte = if (first(tipo) == "Normalizado") acha_corte(abundancia, n_kmers) else NA_real_,
            n1    = n_kmers[abundancia == 1],
            .groups = "drop") %>%
  # robustum uniformizado: a curva faz um plato entre 5 e 8, sem pico pela
  # regra acima; uso o maximo local bruto (6), descrito no texto como pico fraco
  mutate(pico = if_else(tipo == "Uniformizado" & especie == "robustum", 6, pico),
         limiar = floor(0.3 * pico))

# topo de cada painel: a curva a partir do fim da zona de erro (ou da abundancia
# 4, ou 8 quando nao ha pico) cabe inteira; o que passa disso e cortado
plot_df <- dados %>%
  filter(abundancia <= ABUND_MAX) %>%
  left_join(resumo, by = c("tipo", "especie")) %>%
  group_by(tipo, especie) %>%
  mutate(a0   = case_when(!is.na(pico) ~ pmax(limiar + 1, 4),
                          tipo == "Normalizado" ~ 4, TRUE ~ 8),
         ymax = FOLGA_Y * max(n_kmers[abundancia >= a0]),
         n_plot = pmin(n_kmers, ymax)) %>%
  ungroup()

topos <- plot_df %>% distinct(tipo, especie, ymax, n1)
picos <- plot_df %>% filter(!is.na(pico), abundancia == pico)
zonas <- resumo %>% filter(!is.na(pico))
cortes <- resumo %>% filter(!is.na(corte))
sem_pico <- resumo %>% filter(is.na(pico), tipo != "Normalizado") %>%
  mutate(rotulo = "sem pico")
ausente <- tibble(tipo = factor("Uniformizado", levels = levels(dados$tipo)),
                  especie = factor("spontaneum", levels = levels(dados$especie)),
                  rotulo = "idêntico ao completo")

mi <- function(v) ifelse(v >= 1e6,
                         paste0(number(v / 1e6, accuracy = 0.1, decimal.mark = ","), " mi"),
                         paste0(number(v / 1e3, accuracy = 1, big.mark = "."), " mil"))
rotulo_esp <- as_labeller(function(x) paste0("*S. ", x, "*"))
# uma cor fixa por especie (da paleta do fishualize), igual em todos os paineis
CORES <- setNames(fish(4, option = PALETA), levels(dados$especie))

# ---------------------------------------------------------------- figura ------
figura10 <- ggplot(plot_df, aes(abundancia, n_plot)) +
  geom_rect(data = zonas, inherit.aes = FALSE,
            aes(xmin = 0.5, xmax = limiar + 0.5, ymin = -Inf, ymax = Inf),
            fill = "grey70", alpha = 0.45) +
  geom_vline(data = cortes, aes(xintercept = corte),
             linetype = "dashed", colour = "grey40", linewidth = 0.6) +
  geom_line(aes(colour = especie), linewidth = 1) +
  geom_point(data = picos, aes(fill = especie), shape = 21, size = 3.2,
             colour = "black", stroke = 0.7) +
  geom_blank(data = topos, aes(x = 1, y = ymax)) +
  geom_blank(data = topos, aes(x = 1, y = 0)) +              # eixo y comeca no zero
  geom_blank(data = ausente, aes(x = 1, y = 8e5)) +          # escala do painel vazio
  geom_blank(data = ausente, aes(x = 1, y = 0)) +
  geom_text(data = topos, aes(x = ABUND_MAX, y = ymax, label = paste0("\u2191 ", mi(n1))),
            hjust = 1, vjust = 1.3, size = 3.6, family = fonte, colour = "grey25") +
  geom_text(data = sem_pico, aes(x = ABUND_MAX, y = Inf, label = rotulo),
            hjust = 1, vjust = 3.4, size = 3.6, family = fonte, colour = "grey25") +
  geom_text(data = ausente, aes(x = (ABUND_MAX + 1) / 2, y = 4e5, label = rotulo),
            size = 4.2, family = fonte, colour = "grey35", lineheight = 0.95) +
  # facet_wrap para cada painel ter a propria escala y (no facet_grid a escala
  # e compartilhada pela linha inteira)
  facet_wrap(vars(tipo, especie), ncol = 4, scales = "free_y", drop = FALSE,
             labeller = labeller(especie = rotulo_esp, .multi_line = FALSE)) +
  scale_colour_manual(values = CORES) +
  scale_fill_manual(values = CORES) +
  scale_x_continuous(breaks = c(1, 10, 20, 30, 40), limits = c(0.5, ABUND_MAX),
                     expand = expansion(mult = c(0, 0.01))) +
  scale_y_continuous(labels = label_number(scale = 1e-3, big.mark = ".", decimal.mark = ","),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Abundância (cobertura do *k-mer*)",
       y = "Número de *k-mers* distintos (mil)") +
  tema_tcc + eixo_x_reto +
  theme(legend.position = "none",
        strip.text = element_markdown(colour = "white", face = "bold", size = BASE_SIZE - 5),
        axis.title.x = element_markdown(face = "bold"),
        axis.title.y = element_markdown(face = "bold"),
        panel.spacing = unit(0.9, "lines"))

ggsave(SAIDA, figura10, width = 13, height = 10, dpi = 300, bg = "white")
print(resumo, n = Inf)
