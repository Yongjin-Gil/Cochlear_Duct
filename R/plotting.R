# Plot helpers. Colours, sizes and labels follow the original scripts.

save_pdf <- function(plot, name, width, height, config) {
  path <- file.path(ensure_dir(project_path(config$paths$figures)), name)
  grDevices::pdf(path, width = width, height = height)
  on.exit(grDevices::dev.off())
  # Accept a plot, a list of plots (one per page) or a drawing function.
  if (is.function(plot)) {
    plot()
  } else if (inherits(plot, "list")) {
    lapply(plot, print)
  } else {
    print(plot)
  }
  log_step("Saved ", path)
  invisible(path)
}

umap_theme <- function(axis_size = 20, title_size = 30) {
  bold <- function(...) ggplot2::element_text(face = "bold", ...)
  ggplot2::theme(
    axis.line = ggplot2::element_blank(),
    panel.border = ggplot2::element_rect(colour = "black", fill = NA),
    axis.title = bold(size = axis_size),
    axis.text = bold(size = axis_size),
    legend.title = bold(size = 16),
    legend.text = bold(size = 15),
    plot.title = bold(hjust = 0.5, size = title_size)
  )
}

plot_umap_groups <- function(object, group, colors, title, ...) {
  Seurat::DimPlot(
    object,
    reduction = "umap_harmony", group.by = group, pt.size = 0.000001
  ) +
    ggplot2::coord_fixed(ratio = 1) +
    ggplot2::labs(x = "UMAP_1", y = "UMAP_2") +
    umap_theme(...) +
    ggplot2::scale_color_manual(values = colors) +
    ggplot2::ggtitle(title)
}

plot_umap_gene <- function(object, gene, color) {
  Seurat::FeaturePlot(
    object,
    features = gene, reduction = "umap_harmony", pt.size = 0.000001
  ) +
    ggplot2::coord_fixed(ratio = 1) +
    ggplot2::labs(x = "UMAP_1", y = "UMAP_2") +
    umap_theme() +
    ggplot2::scale_color_gradient(low = "lightgrey", high = color) +
    Seurat::NoLegend()
}

# Star-shaped network: edges join the target to its partners only.
plot_gene_network <- function(genes, target, module_colors) {
  nodes <- data.frame(
    name = genes$Gene,
    color = unname(module_colors[as.character(genes$module)])
  )
  edges <- data.frame(from = target, to = setdiff(genes$Gene, target))
  graph <- igraph::graph_from_data_frame(
    edges,
    vertices = nodes, directed = FALSE
  )

  ggraph::ggraph(graph, layout = "fr") +
    ggraph::geom_edge_link(alpha = 0.2, show.legend = FALSE) +
    ggraph::geom_node_point(
      ggplot2::aes(fill = .data$color),
      shape = 21, color = "black", size = 5, stroke = 1, show.legend = FALSE
    ) +
    ggrepel::geom_label_repel(
      ggplot2::aes(x = .data$x, y = .data$y, label = .data$name),
      box.padding = grid::unit(0.5, "lines"),
      label.padding = grid::unit(0.15, "lines"),
      size = 5, fontface = "bold", label.size = 0.2,
      fill = "white", color = "black", segment.color = "grey50"
    ) +
    ggplot2::theme_void() +
    ggplot2::scale_fill_identity() +
    ggplot2::labs(title = paste(target, "Network"))
}

plot_go_terms <- function(result, color, title, show_category) {
  bold <- function(...) {
    ggplot2::element_text(color = "black", face = "bold", ...)
  }
  enrichplot::dotplot(result, font.size = 15, showCategory = show_category) +
    ggplot2::theme_bw() +
    ggplot2::scale_fill_gradient(low = "lightgrey", high = color) +
    ggplot2::theme(
      axis.title.x = bold(size = 10),
      axis.text.x = bold(size = 10),
      axis.text.y = bold(size = 10),
      legend.title = ggplot2::element_text(face = "bold"),
      legend.text = ggplot2::element_text(face = "bold")
    ) +
    ggplot2::ggtitle(title)
}

heatmap_theme <- function(text_size, x_vjust, y_vjust) {
  bold <- function(...) ggplot2::element_text(face = "bold", ...)
  ggplot2::theme_minimal(base_size = 14) +
    ggplot2::theme(
      plot.title = bold(hjust = 0.5, size = 16),
      axis.text.x = bold(
        size = text_size, angle = 90, hjust = 1, vjust = x_vjust,
        color = "black"
      ),
      axis.text.y = bold(
        size = text_size, hjust = 1, vjust = y_vjust, color = "black"
      ),
      axis.title.x = ggplot2::element_text(margin = ggplot2::margin(t = 10)),
      axis.title.y = ggplot2::element_text(margin = ggplot2::margin(r = 10)),
      panel.grid = ggplot2::element_blank(),
      panel.spacing.y = grid::unit(0.5, "lines"),
      strip.text = ggplot2::element_blank(),
      strip.text.y = bold(angle = 0, size = 12),
      legend.text = bold(size = 12),
      legend.title = bold(size = 12)
    )
}
