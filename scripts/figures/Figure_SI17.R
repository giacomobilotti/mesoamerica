### Figure SI 17 ----
# Create the DAG for the paper's supplement
# The model is run in the causal_model.R script

library(ggdag)
library(dagitty)
library(ggplot2)
library(dplyr)
library(ggraph)

# (assuming your `dag` is already defined via dagify(), e.g.)
dag <- dagify(
  Area ~ GEO,
  Persistence ~ GEO + Area,
  coords = list(x = c(GEO = 0, Area = 1, Persistence = 2),
                y = c(GEO = 0, Area = 1, Persistence = 0))
)

tidy_dag <- tidy_dagitty(dag)

# Edge labels: match each edge to its explanation
edge_labels <- tribble(
  ~name,         ~to,           ~label,
  "GEO",         "Area",        "Farming (limits size)",
  "GEO",         "Persistence", "Habitability (independent of size)",
  "Area",        "Persistence", "Bigger sites are more resilient"
)

plot_data <- tidy_dag$data |>
  left_join(edge_labels, by = c("name", "to")) |>
  mutate(
    mid_x = (x + xend) / 2,
    mid_y = (y + yend) / 2
  )

gg_dag <- ggplot(plot_data, aes(x = x, y = y, xend = xend, yend = yend)) +
  geom_dag_edges_link(
    edge_colour = "grey50",
    edge_width = 0.9,
    arrow = arrow(length = unit(12, "pt"), type = "closed"),
    start_cap = circle(11, "mm"),   # gap between arrow start and node edge
    end_cap   = circle(11, "mm")    # gap between arrowhead and node edge
  ) +
  geom_dag_point(size = 22, colour = "#1B4F72", fill = "#5DADE2",
                 shape = 21, stroke = 1.6) +
  geom_dag_text(colour = "white", fontface = "bold", size = 4) +
  geom_label(
    aes(x = mid_x, y = mid_y, label = label),
    inherit.aes = FALSE,
    data = filter(plot_data, !is.na(label)),
    size = 3, label.size = 0, fill = "white", alpha = 0.85
  ) +
  # inner padding: expands the coordinate space around the nodes
  scale_x_continuous(expand = expansion(mult = 0.25)) +
  scale_y_continuous(expand = expansion(mult = 0.25)) +
  theme_dag() +
  # outer padding: margin around the whole plot panel
  theme(plot.margin = margin(t = 1, r = 1, b = 1, l = 1))

ggsave(gg_dag, filename = file.path("figures", "Figure_SI17.tiff"),
       units = "in", width = 5, height = 5)
