# Plot methods (spec 05 §5.6). Base graphics only; Okabe-Ito colours.

qsp_okabe_ito <- c(
  "#E69F00",
  "#56B4E9",
  "#009E73",
  "#F0E442",
  "#0072B2",
  "#D55E00",
  "#CC79A7",
  "#000000"
)

#' Plot the reaction network of a model
#'
#' Species are drawn on a circle (sorted by ID); each reaction is drawn as
#' arrows from its reactants to its products. Synthesis and degradation are
#' drawn from/to a node labelled "(none)". The layout is deterministic.
#'
#' @param x A `qsp_model`.
#' @param ... Not used; any argument is an error.
#'
#' @return Invisibly, a list with `nodes` (data frame of species positions)
#'   and `edges` (data frame of drawn arrows).
#' @export
#' @examples
#' m <- qsp_model("binding", time_unit = "h") |>
#'   add_compartment("central", volume = 1, unit = "L") |>
#'   add_species("Drug", "central", initial = 10, unit = "nmol/L") |>
#'   add_species("Target", "central", initial = 5, unit = "nmol/L") |>
#'   add_species("Complex", "central", initial = 0, unit = "nmol/L") |>
#'   add_parameter("kon", value = 0.1, unit = "L/nmol/h") |>
#'   add_reaction("binding", "Drug + Target -> Complex",
#'                rate = "kon * Drug * Target")
#' plot(m)
plot.qsp_model <- function(x, ...) {
  qsp_check_dots_empty(...)
  layout <- qsp_network_layout(x)
  nodes <- layout$nodes
  edges <- layout$edges

  old <- graphics::par(mar = c(1, 1, 3, 1))
  on.exit(graphics::par(old), add = TRUE)
  graphics::plot.new()
  graphics::plot.window(xlim = c(-1.4, 1.4), ylim = c(-1.4, 1.4), asp = 1)
  graphics::title(main = paste0(x$name, " - reaction network"))

  if (nrow(nodes) == 0L) {
    graphics::text(0, 0, "(no species)")
    return(invisible(layout))
  }
  if (nrow(edges) > 0L) {
    colours <- qsp_okabe_ito[
      ((match(edges$reaction, unique(edges$reaction)) - 1L) %%
        length(qsp_okabe_ito)) +
        1L
    ]
    shrink <- 0.12
    dx <- edges$x1 - edges$x0
    dy <- edges$y1 - edges$y0
    len <- sqrt(dx^2 + dy^2)
    len[len == 0] <- 1
    for (reversible in c(FALSE, TRUE)) {
      i <- edges$reversible == reversible
      if (!any(i)) {
        next
      }
      graphics::arrows(
        edges$x0[i] + shrink * dx[i] / len[i],
        edges$y0[i] + shrink * dy[i] / len[i],
        edges$x1[i] - shrink * dx[i] / len[i],
        edges$y1[i] - shrink * dy[i] / len[i],
        length = 0.08,
        col = colours[i],
        code = if (reversible) 3L else 2L
      )
    }
  }
  empty <- nodes$id == qsp_empty_node
  graphics::points(
    nodes$x,
    nodes$y,
    pch = 21,
    cex = 4,
    bg = ifelse(empty, "grey90", "white")
  )
  graphics::text(nodes$x, nodes$y, ifelse(empty, "(none)", nodes$id), cex = 0.8)
  invisible(layout)
}

# Node standing for "no species" (synthesis source / degradation sink). Not a
# valid species ID, so it cannot collide with one.
qsp_empty_node <- ".none"

# Deterministic circle layout of species and reaction arrows.
qsp_network_layout <- function(model) {
  ids <- sort(as.character(names(model$species)), method = "radix")
  n <- length(ids)
  angle <- if (n > 0L) pi / 2 - 2 * pi * (seq_len(n) - 1L) / n else numeric()
  nodes <- data.frame(id = ids, x = cos(angle), y = sin(angle))

  edge_rows <- list()
  needs_empty <- FALSE
  for (rid in names(model$reactions)) {
    parsed <- qsp_parse_reaction(model$reactions[[rid]]$reaction, rid)
    from <- names(parsed$reactants)
    to <- names(parsed$products)
    if (length(from) == 0L) {
      from <- qsp_empty_node
      needs_empty <- TRUE
    }
    if (length(to) == 0L) {
      to <- qsp_empty_node
      needs_empty <- TRUE
    }
    for (f in from) {
      for (t in to) {
        edge_rows[[length(edge_rows) + 1L]] <- data.frame(
          reaction = rid,
          from = f,
          to = t,
          reversible = parsed$reversible
        )
      }
    }
  }
  if (needs_empty) {
    nodes <- rbind(nodes, data.frame(id = qsp_empty_node, x = 0, y = 0))
  }
  if (length(edge_rows) == 0L) {
    edges <- data.frame(
      reaction = character(),
      from = character(),
      to = character(),
      reversible = logical(),
      x0 = numeric(),
      y0 = numeric(),
      x1 = numeric(),
      y1 = numeric()
    )
  } else {
    edges <- do.call(rbind, edge_rows)
    # Species referenced by reactions but not defined are placed at the
    # centre; validate() reports them.
    pos <- function(id, coord) {
      i <- match(id, nodes$id)
      ifelse(is.na(i), 0, nodes[[coord]][i])
    }
    edges$x0 <- pos(edges$from, "x")
    edges$y0 <- pos(edges$from, "y")
    edges$x1 <- pos(edges$to, "x")
    edges$y1 <- pos(edges$to, "y")
  }
  list(nodes = nodes, edges = edges)
}
