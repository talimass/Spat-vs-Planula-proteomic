


library(dplyr)
library(tidyr)
library(tibble)
library(pheatmap)

# make sure df is loaded
df <- read.csv("/Users/talimass/Documents/Documents - MacBook Pro/GitHub/Spat-vs-Planula-proteomic/Data/All data_20260201.csv")

df_expr <- df %>%
  filter(Sample %in% c("Spat", "Planula")) %>%
  group_by(Protein.Description, Sample) %>%
  summarise(Total = sum(Total.Spectral.Count, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = Sample, values_from = Total, values_fill = 0)

# take top proteins to keep it readable
top_n <- 100
df_top <- df_expr %>%
  mutate(TotalAll = Spat + Planula) %>%
  arrange(desc(TotalAll)) %>%
  slice_head(n = top_n) %>%
  select(-TotalAll)

mat <- df_top %>%
  column_to_rownames("Protein.Description") %>%
  as.matrix()


top_n <- 40

pheatmap(
  mat_log[1:top_n, ],
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  scale = "none",
  show_rownames = FALSE,
  color = colorRampPalette(c("#2166ac", "white", "#b2182b"))(50),
  main = "Differential protein abundance\nSpat vs Planula"
)


