# ============================================================================
# TOP 10 GENES BY rank — radar subfigures 
# ============================================================================
library(ggplot2)
library(tidyr)
library(dplyr)
library(patchwork)
library(ggtext)

# --- radar coord ------------------------------------------------------------
coord_radar <- function(theta = "x", start = 0, direction = 1) {
  theta <- match.arg(theta, c("x", "y"))
  r <- if (theta == "x") "y" else "x"
  ggproto("CoordRadar", CoordPolar,
          theta = theta, r = r, start = start,
          direction = sign(direction), clip = "on",
          is_linear = function(coord) TRUE)
}

# --- top 10 genes + population average --------------------------------------
top10_genes <- master %>% arrange(rank) %>% head(10) %>% pull(gene)

other_avg <- master %>%
  filter(!gene %in% top10_genes) %>%
  summarise(PSG    = mean(PSG_norm,    na.rm = TRUE),
            REG    = mean(REG_norm,    na.rm = TRUE),
            BUSTED = mean(BUSTED_norm, na.rm = TRUE),
            AA     = mean(AA_norm,     na.rm = TRUE))

top_data <- master %>%
  filter(gene %in% top10_genes) %>%
  select(gene, PSG = PSG_norm, REG = REG_norm,
         BUSTED = BUSTED_norm, AA = AA_norm)

# --- build one radar per gene -----------------------------------------------
plot_list <- vector("list", length(top10_genes))

for (i in seq_along(top10_genes)) {
  gene <- top10_genes[i]
  gene_data <- top_data[top_data$gene == gene, ]
  
  plot_data <- data.frame(
    series = c("Top gene", "Average of others"),
    PSG    = c(gene_data$PSG,    other_avg$PSG),
    REG    = c(gene_data$REG,    other_avg$REG),
    BUSTED = c(gene_data$BUSTED, other_avg$BUSTED),
    AA     = c(gene_data$AA,     other_avg$AA)
  )
  
  plot_long <- plot_data %>%
    pivot_longer(cols = c(PSG, REG, BUSTED, AA),
                 names_to  = "metric",
                 values_to = "value") %>%
    mutate(
      metric = factor(metric, levels = c("PSG", "REG", "BUSTED", "AA")),
      series = factor(series,
                      levels = c("Top gene", "Average of others"))
    )
  
  plot_list[[i]] <- ggplot(plot_long,
                           aes(x = metric, y = value,
                               color = series, group = series)) +
    geom_polygon(aes(fill = series), alpha = 0.3, linewidth = 1.2) +
    geom_point(size = 3) +
    coord_radar(start = 0) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
    scale_color_manual(values = c("darkred", "lightblue")) +
    scale_fill_manual(values  = c("darkred", "lightblue")) +
    # FIXED: Escaped the period (i, "\\. *") so it doesn't trigger a list
    labs(color = "Gene", fill = "Gene",
         title = paste0(i, "\\. *", gene, "*")) +
    theme_minimal() +
    theme(
      axis.text.x      = element_text(size = 11, face = "bold"),
      axis.text.y      = element_text(size = 9),
      axis.title       = element_blank(),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "gray90", linewidth = 0.5),
      plot.title       = ggtext::element_markdown(hjust = 0.5, size = 13, face = "bold"),
      panel.background = element_rect(fill = "white", color = NA),
      plot.background  = element_rect(fill = "white", color = NA),
      plot.margin      = unit(c(0.5, 0.5, 0.5, 0.5), "cm")
    )
}

the.title <- ""
# --- assemble: 2 rows x 5 columns, one shared legend, one title -------------
combined_plot <- wrap_plots(plot_list, ncol = 5, nrow = 2) +
  plot_layout(guides = "collect") +
  plot_annotation(
    title = the.title,
    theme = theme(plot.title = element_text(hjust = 0.5,
                                            size  = 16,
                                            face  = "bold"))
  ) &
  theme(legend.position = "bottom")

ggsave("Figure S1.pdf",
       combined_plot, width = 16, height = 10, dpi = 1200)
ggsave("Figure S1.tiff", combined_plot, , dpi = 1200, compression = "lzw")
