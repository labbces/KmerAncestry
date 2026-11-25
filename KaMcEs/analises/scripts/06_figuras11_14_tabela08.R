# =============================================================================
# 06_figuras11_14_tabela08.R - Figuras 11 a 14 e Tabela 8 da secao 4.3 do TCC
#
#   Figura 11  k-mers exclusivos por especie e tipo de catalogo (scaled = 500)
#   Figura 12  acerto por catalogo, k e scaled no cromossomo 1 (heatmap)
#   Figura 13  margem de separacao em funcao de k no cromossomo 1
#   Figura 14  curvas de contencao no cromossomo 1 do NpX (exclusivos x
#              repetitivos uniformizados, k = 50, scaled = 500)
#   Tabela 8   acerto em todos os cromossomos (tabelas/tabela08.csv)
#
# Entradas: data_cena.csv e a pasta resumo_validacao (summary.tsv e
# o recorte de curves.tsv.gz usado na Figura 14). Mesmo tema_tcc e mesma paleta de especies
# (fishualize, Scarus_quoyi) da Figura 10.
# =============================================================================
library(ggplot2)
library(dplyr)
library(tidyr)
library(readr)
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
PASTA_VALID <- file.path(RAIZ, "dados/resumo_validacao")
DATA_CENA   <- file.path(RAIZ, "dados/data_cena.csv")
SAIDA       <- file.path(RAIZ, "figuras")
BASE_SIZE   <- 18
PALETA_ESP  <- "Scarus_quoyi"     # especies (igual a Figura 10)
PALETA_CAT  <- "Coris_gaimard"    # completo / repetitivo / exclusivo
PALETA_HEAT <- "Ostracion_whitleyi"

fonte <- tryCatch({
  font_add_google("IBM Plex Sans", "ibm"); showtext_auto(); showtext_opts(dpi = 300); "ibm"
}, error = function(e) { message("IBM Plex Sans indisponivel"); "" })

# ---------------------------------------------------------------- tema --------
tema_tcc <- theme_minimal(base_size = BASE_SIZE, base_family = fonte) +
  theme(
    panel.grid.minor   = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(colour = "grey85", linewidth = 0.45),
    panel.border       = element_rect(colour = "grey70", fill = NA, linewidth = 0.5),
    strip.background   = element_rect(fill = "#2B2B2B", colour = NA),
    strip.text         = element_text(colour = "white", face = "bold", size = BASE_SIZE - 2),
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

ESPECIES <- c("barberi", "officinarum", "robustum", "spontaneum")
CORES_ESP <- setNames(fish(4, option = PALETA_ESP), ESPECIES)
rotulo_esp <- function(x) paste0("*S. ", x, "*")
virgula <- function(x, d = 1) number(x, accuracy = 10^-d, decimal.mark = ",", big.mark = ".")

# nomes dos catalogos em portugues
CATALOGOS <- c("Uniformized repetitive" = "Repetitivos uniformizados",
               "Uniformized"            = "Uniformizado",
               "Uniformized exclusive"  = "Exclusivos uniformizados",
               "Normalized"             = "Normalizado",
               "Normalized repetitive"  = "Repetitivos normalizados",
               "Normalized exclusive"   = "Exclusivos normalizados")
GENOMAS <- c("LA Purple" = "officinarum", "NpX" = "spontaneum", "AP85-441" = "spontaneum")

# ---------------------------------------------------------------- dados -------
resumo <- bind_rows(lapply(c("LA-Purple", "npx", "Ap85-441"), function(g)
  read_tsv(file.path(PASTA_VALID, g, "summary.tsv"), show_col_types = FALSE))) %>%
  mutate(catalogo = factor(CATALOGOS[catalog], levels = CATALOGOS),
         genome = factor(genome, levels = names(GENOMAS)))
chr1 <- resumo %>% filter(chromosome %in% c("Chr01", "Chr1A"))

# ============================================================== Figura 11 =====
cena <- read_delim(DATA_CENA, delim = ";", show_col_types = FALSE,
                   col_types = cols(.default = "c")) %>%
  filter(scaled == "500") %>%
  mutate(pct = as.numeric(str_remove(prop, "%")),
         tipo = factor(str_to_sentence(tipo), levels = c("Completo", "Uniformizado", "Normalizado")),
         especie = factor(especie, levels = ESPECIES),
         k = factor(paste0("k = ", k), levels = paste0("k = ", c(19, 31, 50))))

fig11 <- ggplot(cena, aes(tipo, pct, fill = especie)) +
  geom_col(position = position_dodge(width = 0.85), width = 0.8) +
  geom_text(aes(label = virgula(pct)), position = position_dodge(width = 0.85),
            vjust = -0.5, size = 2.9, family = fonte) +
  facet_wrap(~k) +
  scale_fill_manual(values = CORES_ESP, labels = rotulo_esp) +
  scale_y_continuous(limits = c(0, 70), breaks = seq(0, 70, 10),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "*k-mers* exclusivos (% do catálogo)", fill = "Espécie") +
  tema_tcc + eixo_x_reto +
  theme(axis.title.y = element_markdown(face = "bold"),
        legend.text = element_markdown(size = BASE_SIZE - 2))
ggsave(file.path(SAIDA, "figura11_exclusivos.png"), fig11, width = 13, height = 6.5, dpi = 300, bg = "white")

# ============================================================== Figura 12 =====
heat <- chr1 %>%
  mutate(scaled = factor(scaled),
         k_rot = factor(paste0("k = ", k), levels = paste0("k = ", c(19, 31, 50))),
         catalogo = factor(catalogo, levels = rev(CATALOGOS)),
         painel = factor(paste0(genome, "<br>*S. ", GENOMAS[as.character(genome)], "*"),
                         levels = paste0(names(GENOMAS), "<br>*S. ", GENOMAS, "*")),
         texto = ifelse(accuracy_pct >= 70, "white", "black"))
destaque <- heat %>% filter(catalogo == "Repetitivos uniformizados") %>% distinct(painel, k_rot, catalogo)

fig12 <- ggplot(heat, aes(scaled, catalogo, fill = accuracy_pct)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = round(accuracy_pct), colour = texto), size = 4.2, family = fonte) +
  geom_tile(data = destaque, aes(x = 2, y = catalogo), inherit.aes = FALSE,
            width = 3, height = 0.96, fill = NA, colour = "#FFB029", linewidth = 1.3) +
  facet_grid(painel ~ k_rot, switch = "y") +
  scale_colour_identity() +
  scale_fill_fish(option = PALETA_HEAT, direction = -1, limits = c(50, 100), oob = squish,
                  breaks = c(50, 60, 70, 80, 90, 100), labels = c("≤ 50", 60, 70, 80, 90, 100),
                  name = "Janelas corretas (%)") +
  scale_x_discrete(position = "bottom") +
  labs(x = "*scaled*", y = NULL) +
  tema_tcc + eixo_x_reto +
  theme(panel.grid.major.y = element_blank(), panel.border = element_blank(),
        axis.title.x = element_markdown(face = "bold"),
        strip.placement = "outside", panel.spacing = unit(0.6, "lines"),
        strip.text.y.left = element_markdown(colour = "white", face = "bold", size = BASE_SIZE - 3,
                                             angle = 90, lineheight = 1.1),
        strip.text.x = element_text(colour = "white", face = "bold", size = BASE_SIZE - 2),
        legend.key.width = unit(3, "cm"), legend.title.position = "top",
        legend.title = element_text(hjust = 0.5, face = "bold", size = BASE_SIZE - 3))
ggsave(file.path(SAIDA, "figura12_acerto_heatmap.png"), fig12, width = 11, height = 12, dpi = 300, bg = "white")

# ============================================================== Figura 13 =====
margem <- chr1 %>%
  group_by(genome, catalogo, k) %>%
  summarise(margem = 100 * mean(margin_median), .groups = "drop") %>%
  mutate(subtipo = case_when(str_detect(catalogo, "Repetitivos") ~ "Repetitivos",
                             str_detect(catalogo, "Exclusivos") ~ "Exclusivos",
                             TRUE ~ "Completo"),
         subtipo = factor(subtipo, levels = c("Completo", "Repetitivos", "Exclusivos")),
         base = factor(if_else(str_detect(catalogo, "niformiz"), "Uniformizado", "Normalizado"),
                       levels = c("Uniformizado", "Normalizado")),
         escolhido = catalogo == "Repetitivos uniformizados",
         painel = factor(paste0(genome, "<br>*S. ", GENOMAS[as.character(genome)], "*"),
                         levels = paste0(names(GENOMAS), "<br>*S. ", GENOMAS, "*")))
# Coris_gaimard: azul (completo), laranja (repetitivos), verde (exclusivos)
CORES_SUB <- setNames(fish(4, option = PALETA_CAT)[c(1, 3, 2)], levels(margem$subtipo))

fig13 <- ggplot(margem, aes(k, margem, colour = subtipo, linetype = base,
                            group = catalogo)) +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.6) +
  geom_line(aes(linewidth = escolhido)) +
  geom_point(aes(size = escolhido, shape = base)) +
  facet_wrap(~painel) +
  scale_colour_manual(values = CORES_SUB, name = "Catálogo") +
  scale_linetype_manual(values = c(Uniformizado = "solid", Normalizado = "22"), name = "Tipo") +
  scale_shape_manual(values = c(Uniformizado = 16, Normalizado = 15), guide = "none") +
  scale_linewidth_manual(values = c(`FALSE` = 0.9, `TRUE` = 2.2), guide = "none") +
  scale_size_manual(values = c(`FALSE` = 2.6, `TRUE` = 4.2), guide = "none") +
  scale_x_continuous(breaks = c(19, 31, 50)) +
  scale_y_continuous(labels = function(x) virgula(x, 0)) +
  labs(x = "*k*", y = "Margem de separação (contenção × 100)") +
  guides(colour = guide_legend(order = 1, override.aes = list(linewidth = 1.6)),
         linetype = guide_legend(order = 2, override.aes = list(linewidth = 1, colour = "grey30",
                                                                shape = c(16, 15), size = 2.6))) +
  tema_tcc + eixo_x_reto +
  theme(axis.title.x = element_markdown(face = "bold"),
        strip.text = element_markdown(colour = "white", face = "bold", size = BASE_SIZE - 3,
                                      lineheight = 1.1),
        legend.key.width = unit(1.6, "cm"), legend.box = "vertical",
        legend.spacing.y = unit(0.1, "cm"))
ggsave(file.path(SAIDA, "figura13_margem_k.png"), fig13, width = 13, height = 6.8, dpi = 300, bg = "white")

# ============================================================== Figura 14 =====
curvas <- read_tsv(file.path(PASTA_VALID, "npx", "curves_fig14.tsv.gz"), show_col_types = FALSE) %>%
  filter(chromosome == "Chr01", k == 50, scaled == 500,
         catalog %in% c("Uniformized exclusive", "Uniformized repetitive"))
registro <- sort(unique(curvas$rec))[1]          # primeiro registro do FASTA do Chr01
curvas <- curvas %>% filter(rec == registro)
acertos <- chr1 %>% filter(genome == "NpX", k == 50, scaled == 500,
                           catalog %in% c("Uniformized exclusive", "Uniformized repetitive")) %>%
  transmute(catalog, rotulo = paste0(c("Uniformized exclusive" = "A", "Uniformized repetitive" = "B")[catalog],
                                     "  ", CATALOGOS[catalog], " · ", round(accuracy_pct),
                                     "% das janelas corretas"))
curvas <- curvas %>%
  left_join(acertos, by = "catalog") %>%
  mutate(rotulo = factor(rotulo, levels = sort(unique(rotulo))),
         species = factor(species, levels = ESPECIES),
         esperada = species == "spontaneum")

fig14 <- ggplot(curvas, aes(pos / 1e6, med, colour = species)) +
  geom_ribbon(aes(ymin = p25, ymax = p75, fill = species), colour = NA, alpha = 0.18) +
  geom_line(aes(linewidth = esperada)) +
  facet_wrap(~rotulo, ncol = 1, scales = "free_y") +
  scale_colour_manual(values = CORES_ESP, labels = rotulo_esp, name = "Espécie") +
  scale_fill_manual(values = CORES_ESP, guide = "none") +
  scale_linewidth_manual(values = c(`FALSE` = 0.7, `TRUE` = 1.5), guide = "none") +
  scale_y_continuous(labels = function(x) virgula(x, 2)) +
  labs(x = paste0("Posição no cromossomo 1 do NpX (Mbp)"), y = "Contenção") +
  guides(colour = guide_legend(override.aes = list(linewidth = 1.6))) +
  tema_tcc + eixo_x_reto +
  theme(strip.text = element_text(colour = "white", face = "bold", size = BASE_SIZE - 3, hjust = 0),
        legend.text = element_markdown(size = BASE_SIZE - 2))
ggsave(file.path(SAIDA, "figura14_curvas_npx.png"), fig14, width = 13, height = 9, dpi = 300, bg = "white")

# ============================================================== Tabela 8 ======
tabela8 <- resumo %>%
  filter(scaled == 500,
         (catalog == "Uniformized repetitive" & k == 50) |
         (catalog == "Normalized exclusive" & k %in% c(31, 50))) %>%
  group_by(genome, catalogo, k) %>%
  summarise(n_crom = n(), media = mean(accuracy_pct),
            minimo = min(accuracy_pct), maximo = max(accuracy_pct), .groups = "drop") %>%
  arrange(genome, catalogo, k)
write_csv(tabela8, file.path(RAIZ, "tabelas/tabela08.csv"))
print(tabela8, n = Inf)
cat("registro usado na Figura 14:", registro, "\n")
