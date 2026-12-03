library(ggplot2)
library(dplyr)
library(forcats)

## 1. Load the CSV (comma-separated, quoted headers) ------------------------
df <- read.csv("SI item with gene rankings.csv",
               header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
# Sanity checks
stopifnot(all(c("gene", "score", "rank") %in% names(df)))

## 2. Top 10 by score -------------------------------------------------------
df_top <- df %>%
  filter(!is.na(score)) %>%
  arrange(desc(score)) %>%
  slice_head(n = 10) %>%               # remove this line to plot ALL genes
  arrange(score) %>%
  mutate(Gene = fct_reorder(gene, score))

## 3. Lollipop plot ---------------------------------------------------------
p1 <- ggplot(df_top, aes(x = score, y = Gene)) +
  # The "stick" of the lollipop
  geom_segment(aes(x = 0, xend = score, y = Gene, yend = Gene),
               color = "grey85", linewidth = 1) +
  # The "candy" of the lollipop
  geom_point(aes(color = score, size = score)) +
  # Add text labels
  geom_text(aes(label = sprintf("%.2f", score)),
            hjust = -0.4, size = 3.5, family = "sans", color = "grey20") +
  # UPDATED: Color scale matching Panels B and C
  # Green (ROS/flanks) -> Peach (NO) -> Salmon (HMOX1/Domain) -> Dark Red
  scale_color_gradientn(colors = c("#C5E0B4", "#F8CBAD", "#E07B7A", "#B2182B"),
                        name = "Score") +
  # Size scale
  scale_size_continuous(range = c(3, 8), guide = "none") +
  # Expand limits so text doesn't get cut off
  scale_x_continuous(limits = c(0, 0.9), expand = c(0, 0)) +
  # Theme modifications for Nature
  theme_classic() +
  theme(
    axis.line.y   = element_blank(),
    axis.ticks.y  = element_blank(),
    axis.text.y   = element_text(size = 11, face = "bold.italic", color = "black"),
    axis.text.x   = element_text(size = 10, color = "black"),
    axis.title.x  = element_text(size = 12, face = "bold", margin = margin(t = 10)),
    axis.title.y  = element_blank(),
    legend.position = "right",
    legend.title  = element_text(size = 10, face = "bold"),
    plot.title    = element_text(size = 14, face = "bold", hjust = 0),
    plot.subtitle = element_text(size = 11, color = "grey30", margin = margin(b = 15))
  ) +
  labs(
    title    = "",
    subtitle = "",
    x        = "Score" # 
  )
# title    = "Top 10 Prioritized Genes"
ggsave("Figure 2A.pdf", p1, width = 6, height = 5, dpi = 1200)
ggsave("Figure 2A.tiff", p1, width = 6, height = 5, dpi = 1200, compression = "lzw")