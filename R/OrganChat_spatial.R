# Functions for the OrganChat output of many organ pairs on a spatial section.
#
# `cells`: one row per cell of the section with x, y (mm), organ, group, cell_type and gid ("organ|group");
# organ, group and gid are NA outside the organs and cell groups.
# Path table: OrganChat output of one organ pair with sender_organ, receiver_organ, sender_type and receiver_type.

# ---- OrganChat output of a multi-organ run ---------------------------------------------------------------------

#' LS class of an OrganChatDB category
#' @noRd
ls_class <- function(category) {
  fcase(grepl("cytokine", category), "Cytokine",
        category == "hormone_peptide", "Peptide hormone",
        grepl("hormone_nonpeptide", category), "Non-peptide hormone",
        default = "Metabolite")
}

#' Colours of the LS classes
#' @format a character vector of 4 colours, named by LS class.
#' @export
OC_class_colors <- c(`Peptide hormone` = "#762A83", `Non-peptide hormone` = "#C2A5CF",
                     Cytokine = "#BF812D", Metabolite = "#35978F")

#' Read the path tables of all organ pairs of a run
#' @param dir run directory, one <pair>/pathways.csv.gz per organ pair.
#' @param drop_receptors receptors to remove.
#' @param select columns to read (NULL: all).
#' @return a data.table, the paths of all organ pairs.
#' @importFrom data.table fread rbindlist
#' @export
OC_read_paths <- function(dir, drop_receptors = NULL, select = NULL) {
  f <- Sys.glob(file.path(dir, "*", "pathways.csv.gz"))
  stopifnot(length(f) > 0)
  f <- f[file.size(f) > 0]                              # an empty file: no pathway passed the cutoffs
  paths <- rbindlist(lapply(f, fread, select = select), fill = TRUE)
  paths[!Receptor %in% drop_receptors]
}

#' Communications: one row per LS-R pair, sender group and receiver group, with the highest chatP of its paths
#' @param paths OC_read_paths output.
#' @return a data.table, one row per communication.
#' @importFrom data.table .N :=
#' @export
OC_communications <- function(paths) {
  comm <- paths[, .(chatP = max(chatP), n_paths = .N),
                by = .(LS, LS_name, Receptor, category, sender_organ, Sender.group, sender_type,
                       receiver_organ, Receiver.group, receiver_type)]
  comm[, `:=`(sender_gid = paste(sender_organ, Sender.group, sep = "|"),
              receiver_gid = paste(receiver_organ, Receiver.group, sep = "|"),
              LS_class = ls_class(category))]
  comm[]
}

#' Level of LS and receptors in every cell group: mean expression and METAFlux flux
#' @param inputs OrganChat inputs (or their .rds files), named by organ.
#' @param genes,metabolites features.
#' @return data.table: feature, group, value, type ("expression" or "flux"), organ, cell_type.
#' @importFrom data.table as.data.table setnames rbindlist :=
#' @export
OC_group_levels <- function(inputs, genes, metabolites) {
  one <- function(o) {
    z <- inputs[[o]]
    if (is.character(z)) z <- readRDS(z)
    m <- cal_meanExpr(z$data, celluse = names(z$idents), geneuse = intersect(genes, rownames(z$data)),
                      idents = z$idents, mean_method = "mean")
    a <- as.data.table(as.table(as.matrix(m)))[, type := "expression"]
    fl <- intersect(metabolites, rownames(z$flux))
    if (length(fl)) a <- rbind(a, as.data.table(as.table(as.matrix(z$flux[fl, , drop = FALSE])))[, type := "flux"])
    setnames(a, 1:3, c("feature", "group", "value"))
    a[, `:=`(feature = as.character(feature), group = as.character(group), organ = o,
             cell_type = z$labels$cell_type[match(group, z$labels$group_id)])]
  }
  rbindlist(lapply(names(inputs), one))
}

# ---- distances on the section ----------------------------------------------------------------------------------

#' Distances between cell groups and between organs on a section
#'
#' Distance from a sender to a receiver: median over the receiver cells of the distance to the nearest sender cell.
#' @return list: `groups` (gid, organ, group, cell_type, n), `group_pairs` and `organ_pairs` (d_median_um, d_min_um).
#' @param cells one row per cell of the section: x, y (mm), organ, group and cell_type (NA outside the organs).
#' @importFrom data.table CJ .N :=
#' @importFrom stats median
#' @export
OC_spatial_distance <- function(cells) {
  g <- cells[!is.na(group)][, gid := paste(organ, group, sep = "|")]
  groups <- g[, .(organ = organ[1], group = group[1], cell_type = cell_type[1], n = .N), by = gid]
  nn_d <- function(from, to) RANN::nn2(from, to, k = 1)$nn.dists[, 1]
  um <- function(by) lapply(split(g[, .(x = x * 1000, y = y * 1000)], by), as.matrix)
  XY <- um(g$gid)
  gp <- CJ(sender_gid = names(XY), receiver_gid = names(XY))[sender_gid != receiver_gid]
  gp[, c("d_median_um", "d_min_um") := { d <- nn_d(XY[[sender_gid]], XY[[receiver_gid]]); list(median(d), min(d)) },
     by = .(sender_gid, receiver_gid)]
  XO <- um(g$organ)
  op <- CJ(sender_organ = names(XO), receiver_organ = names(XO))[sender_organ != receiver_organ]
  op[, c("d_median_um", "d_min_um") := { d <- nn_d(XO[[sender_organ]], XO[[receiver_organ]]); list(median(d), min(d)) },
     by = .(sender_organ, receiver_organ)]
  list(groups = groups, group_pairs = gp, organ_pairs = op)
}

#' Label position of each organ: centre of its densest bin
#' @param bin bin size (mm).
#' @param cells cells of the section (as in OC_spatial_distance).
#' @return a data.table: organ, x, y.
#' @importFrom data.table .N .SD
#' @export
OC_spatial_anchor <- function(cells, bin = .2) {
  a <- cells[!is.na(organ), .(n = .N, x = mean(x), y = mean(y)), by = .(organ, bx = round(x / bin), by = round(y / bin))]
  a[order(-n)][, .SD[1], by = organ][, .(organ, x, y)]
}

# ---- distance adjustment of chatP (optional) -------------------------------------------------------------------

#' Distance adjustment of chatP, applied to the OrganChat output
#'
#' For each signal (the same LS from the same sender) the farthest receiver keeps its chatP and closer receivers are
#' raised: odds' = odds * exp((d_max - d) / lambda), odds = chatP / (1 - chatP), d = sender-receiver distance,
#' d_max = largest d among the receivers of the signal. No chatP decreases.
#' @param comm communications or paths; all receivers of a signal must be included.
#' @param dist data.frame with the `sender` and `receiver` columns and `distance`, or a matrix (senders x receivers);
#'   any unit.
#' @param lambda length scale, in the unit of `dist`.
#' @param sender,receiver,ls,prob column names in `comm`.
#' @return `comm` with `distance`, `distance_max` and `chatP_dist` (adjusted chatP).
#' @importFrom stats ave
#' @export
OC_distance_adjust <- function(comm, dist, lambda, sender = "Sender.group", receiver = "Receiver.group",
                               ls = "LS", prob = "chatP") {
  stopifnot(is.data.frame(comm), all(c(sender, receiver, ls, prob) %in% names(comm)), lambda > 0)
  s <- as.character(comm[[sender]])
  r <- as.character(comm[[receiver]])
  if (is.matrix(dist)) {
    i <- match(s, rownames(dist))
    j <- match(r, colnames(dist))
    d <- ifelse(is.na(i) | is.na(j), NA_real_, dist[cbind(ifelse(is.na(i), 1L, i), ifelse(is.na(j), 1L, j))])
  } else {
    stopifnot(all(c(sender, receiver, "distance") %in% names(dist)))
    d <- dist$distance[match(paste(s, r, sep = "\r"), paste(dist[[sender]], dist[[receiver]], sep = "\r"))]
  }
  if (anyNA(d)) warning(sum(is.na(d)), " rows without a distance are left unchanged")
  d_max <- ave(d, paste(s, comm[[ls]], sep = "\r"), FUN = function(v) if (all(is.na(v))) NA_real_ else max(v, na.rm = TRUE))
  p <- comm[[prob]]
  odds <- p / (1 - p) * exp((d_max - d) / lambda)
  comm$distance <- d
  comm$distance_max <- d_max
  comm$chatP_dist <- ifelse(is.na(odds), p, ifelse(p >= 1, 1, odds / (1 + odds)))
  comm
}

# ---- plots -----------------------------------------------------------------------------------------------------

#' Organs on the section (cells outside the organs in grey)
#' @param anchors OC_spatial_anchor output.
#' @param pal colours named by organ.
#' @param abbr labels named by organ (NULL: organ names).
#' @param cells cells of the section (as in OC_spatial_distance).
#' @param point_size size of the points.
#' @return a ggplot object.
#' @import ggplot2
#' @importFrom data.table copy :=
#' @export
OC_spatial_organ_plot <- function(cells, anchors, pal, abbr = NULL, point_size = .12) {
  anchors <- copy(anchors)[, label := if (is.null(abbr)) organ else abbr[organ]]
  ggplot(cells, aes(x, y)) +
    geom_point(data = cells[is.na(organ)], colour = "grey88", size = point_size, shape = 16, stroke = 0) +
    geom_point(data = cells[!is.na(organ)], aes(colour = organ), size = point_size, shape = 16, stroke = 0, show.legend = FALSE) +
    geom_label(data = anchors, aes(label = label), fontface = "bold", border.colour = NA, fill = alpha("white", .7)) +
    scale_colour_manual(values = pal) +
    coord_equal() +
    theme_void()
}

#' LS and receptor on the section, with the sender -> receiver distance
#'
#' Expression smoothed over the `knn` nearest cells; cells >= 25% of the 99.9th percentile are drawn.
#' @param ls_expr,rec_expr per-cell expression (order of `cells`).
#' @param knn RANN::nn2 index (cells x k).
#' @param sender,receiver gid of the two groups.
#' @param distance_mm label of the arrow.
#' @param cells cells of the section, with gid.
#' @param ls_name,rec_name names of the LS and receptor (legend titles).
#' @return a ggplot object.
#' @import ggplot2
#' @importFrom data.table data.table
#' @importFrom stats median quantile
#' @export
OC_spatial_LR_plot <- function(cells, ls_expr, rec_expr, ls_name, rec_name, knn, sender, receiver, distance_mm) {
  smooth <- function(v) rowMeans(matrix(v[knn], ncol = ncol(knn)))
  centre <- function(g) cells[gid == g, .(x = median(x), y = median(y))]
  m <- data.table(cells[, .(x, y)], L = smooth(ls_expr), R = smooth(rec_expr))
  mr <- m[R >= .25 * quantile(R, .999)][order(R)]
  ml <- m[L >= .25 * quantile(L, .999)][order(L)]
  a <- centre(sender)
  b <- centre(receiver)
  sh <- .35 / sqrt((b$x - a$x)^2 + (b$y - a$y)^2)              # arrow ends 0.35 mm from the two centres
  ggplot(m, aes(x, y)) +
    geom_point(colour = "grey90", size = .1, shape = 16, stroke = 0) +
    geom_point(data = mr, aes(colour = R), size = .45, shape = 16, stroke = 0) +
    geom_point(data = ml, aes(fill = L), size = .45, shape = 21, colour = "transparent", stroke = 0) +
    scale_colour_gradient(low = "#C6DBEF", high = "#08306B", name = paste0(rec_name, "\n(receptor)")) +
    scale_fill_gradient(low = "#FDD0C0", high = "#99000D", name = paste0(ls_name, "\n(ligand)")) +
    guides(fill = guide_colourbar(order = 1), colour = guide_colourbar(order = 2)) +
    annotate("curve", x = a$x + (b$x - a$x) * sh, y = a$y + (b$y - a$y) * sh,
             xend = b$x - (b$x - a$x) * sh, yend = b$y - (b$y - a$y) * sh,
             curvature = -.25, linewidth = .6, arrow = arrow(length = unit(2, "mm"), type = "closed")) +
    annotate("label", x = (a$x + b$x) / 2 + .6, y = (a$y + b$y) / 2, label = sprintf("%.1f mm", distance_mm),
             border.colour = NA, fill = alpha("white", .85)) +
    coord_equal(clip = "off") +
    theme_void()
}

#' One receiving organ at four scales: organ -> cell group -> signal -> downstream
#'
#' Four stacked, tilted planes. 1: sender organs -> receiver. 2: cell groups of the `focus` organs -> receiver
#' groups. 3: selected signals, LS -> receptor -> receiver group. 4: the receiver, per-cell expression of `genes`.
#' @param cm communications into `receiver` with `passed` (selected signals) and `receiver_label`.
#' @param receiver receiving organ.
#' @param focus sender organs of plane 2.
#' @param expr cells x genes expression matrix (order of `cells`).
#' @param genes up to 4 genes of plane 4.
#' @param organ_pal colours named by organ.
#' @param groups cell groups of plane 2: gid, label, col; optional hjust, nudge_x, nudge_y of the label.
#' @param receiver_pal colours named by `receiver_label`.
#' @param node_v vertical positions (0-1) of plane-3 nodes, named by node; others are spread evenly.
#' @param zoom_node receiver label linked to plane 4 (default: the first).
#' @param n_background grey background cells.
#' @param class_pal colours of the LS classes.
#' @param cells cells of the section, with gid.
#' @param anchors OC_spatial_anchor output.
#' @return a ggplot object.
#' @import ggplot2
#' @importFrom data.table data.table rbindlist setnames copy fcase fifelse .N :=
#' @importFrom stats median quantile
#' @export
OC_multiscale_plot <- function(cells, anchors, cm, receiver, focus, expr, genes, organ_pal, groups, receiver_pal,
                               node_v = NULL, zoom_node = NULL, n_background = 60000, class_pal = OC_class_colors) {
  # plane k: (u, v) in [0, w] x [0, 1], sheared and flattened, planes stacked downwards
  shear <- .3; squash <- .62; gap <- .73; w <- 1.35
  to_plane <- function(u, v, k) data.table(X = u + shear * v, Y = squash * v - gap * (k - 1))
  xr <- range(cells$x); yr <- range(cells$y); S <- max(diff(xr), diff(yr)) * 1.02
  proj <- function(x, y, k) to_plane((x - xr[1]) / S + (1 - diff(xr) / S) / 2 + (w - 1) / 2,
                                     (y - yr[1]) / S + (1 - diff(yr) / S) / 2, k)
  pts <- function(d) geom_point(data = d, aes(X, Y), colour = d$col, size = d$size, alpha = d$alpha, shape = 16, stroke = 0)
  planes <- rbindlist(lapply(1:4, function(k) cbind(to_plane(c(0, w, w, 0), c(0, 0, 1, 1), k), layer = k)))
  pas <- cm[passed == TRUE]
  adr <- cells[organ == receiver]
  adr_c <- adr[, .(x = median(x), y = median(y))]
  gcent <- cells[!is.na(gid), .(x = median(x), y = median(y)), by = gid]
  set.seed(1)
  bg <- cells[sample(.N, n_background)]
  bg_pts <- function(k) cbind(bg, proj(bg$x, bg$y, k))[, .(X, Y, col = "grey70", size = .1, alpha = 1)]

  # plane 1: sender organs -> receiver, coloured by the class of the top selected signal
  e1 <- merge(cm[, .(w = sum(chatP)), by = sender_organ],
              pas[, .(cls = LS_class[which.max(chatP)]), by = sender_organ], all.x = TRUE)
  e1 <- merge(e1, anchors[, .(sender_organ = organ, x, y)], by = "sender_organ")
  e1 <- cbind(e1, proj(e1$x, e1$y, 1), setnames(proj(adr_c$x, adr_c$y, 1)[rep(1, nrow(e1))], c("Xe", "Ye")))
  c1 <- cells[!is.na(organ)][, c("X", "Y") := proj(x, y, 1)]
  lab1 <- anchors[organ %in% c(focus, receiver)][, c("X", "Y") := proj(x, y, 1)]

  # plane 2: cell groups -> receiver groups
  gl <- copy(groups)
  for (v in c("hjust", "nudge_x", "nudge_y")) if (!v %in% names(gl)) gl[, (v) := 0]
  c2 <- cells[organ %in% c(focus, receiver) & !is.na(group)][, c("X", "Y") := proj(x, y, 2)]
  c2[, `:=`(label = gl$label[match(gid, gl$gid)], col = gl$col[match(gid, gl$gid)])]
  g2 <- cm[sender_organ %in% focus, .(w = max(chatP)), by = .(sender_gid, receiver_gid)]
  g2[gcent, c("xs", "ys") := .(i.x, i.y), on = .(sender_gid = gid)][gcent, c("xe", "ye") := .(i.x, i.y), on = .(receiver_gid = gid)]
  g2 <- cbind(g2, proj(g2$xs, g2$ys, 2), setnames(proj(g2$xe, g2$ye, 2), c("Xe", "Ye")))
  lab2 <- c2[!is.na(label), .(X = median(X), Y = median(Y)), by = .(receiving = organ == receiver, label)][order(receiving)]
  lab2 <- gl[, .(label, col, hjust, nudge_x, nudge_y)][lab2, on = "label", mult = "first"]

  # plane 3: LS -> receptor -> receiver group
  s3 <- pas[, .(w = max(chatP)), by = .(LS_name, Receptor, receiver_label, cls = LS_class)]
  roles <- list(LS = unique(s3$LS_name), Receptor = unique(s3$Receptor), `Receiver group` = unique(s3$receiver_label))
  n3 <- rbindlist(lapply(seq_along(roles), function(i) {
    nm <- roles[[i]]
    if (!is.null(node_v)) nm <- nm[order(match(nm, names(node_v)))]
    v <- if (length(nm) == 1) .5 else seq(.82, .18, length.out = length(nm))
    if (!is.null(node_v)) v <- ifelse(nm %in% names(node_v), node_v[nm], v)
    data.table(name = nm, role = names(roles)[i], to_plane(w * c(.36, .57, .76)[i], unname(v), 3))
  }))
  n3[, col := fcase(role == "Receiver group", receiver_pal[name], role == "Receptor", "black",
                    default = class_pal[s3$cls[match(name, s3$LS_name)]])]
  e3 <- rbind(unique(s3[, .(a = LS_name, b = Receptor, cls, w = max(w), ra = "LS", rb = "Receptor"), by = .(LS_name, Receptor)]),
              s3[, .(a = Receptor, b = receiver_label, cls, w, ra = "Receptor", rb = "Receiver group")], fill = TRUE)
  e3[n3, c("X", "Y") := .(i.X, i.Y), on = .(a = name, ra = role)][n3, c("Xe", "Ye") := .(i.X, i.Y), on = .(b = name, rb = role)]

  # plane 4: the receiver, expression scaled to the 95th percentile of the expressing cells
  bz <- adr[, .(x0 = min(x) - .3, x1 = max(x) + .3, y0 = min(y) - .3, y1 = max(y) + .3)]
  zi <- cells[, which(x >= bz$x0 & x <= bz$x1 & y >= bz$y0 & y <= bz$y1)]
  zs <- max(bz$x1 - bz$x0, bz$y1 - bz$y0)
  SZ <- .42                                                           # side of each map
  quad <- data.table(gene = genes, uc = w * c(.27, .73, .27, .73)[seq_along(genes)], vc = c(.73, .73, .25, .25)[seq_along(genes)])
  xn <- (cells$x[zi] - bz$x0) / zs + (1 - (bz$x1 - bz$x0) / zs) / 2
  yn <- (cells$y[zi] - bz$y0) / zs + (1 - (bz$y1 - bz$y0) / zs) / 2
  z4 <- rbindlist(lapply(seq_along(genes), function(i) {
    e <- expr[zi, genes[i]]
    data.table(value = pmin(e / quantile(e[e > 0], .95), 1), to_plane(quad$uc[i] - SZ / 2 + SZ * xn, quad$vc[i] - SZ / 2 + SZ * yn, 4))
  }))[order(value)]
  lab4 <- cbind(quad, to_plane(quad$uc, quad$vc + SZ / 2 + .015, 4))

  # dashed lines from the receiver on one plane to the next plane
  if (is.null(zoom_node)) zoom_node <- roles[["Receiver group"]][1]
  from <- rbind(proj(adr_c$x, adr_c$y, 1), proj(adr_c$x, adr_c$y, 2), n3[name == zoom_node & role == "Receiver group", .(X, Y)])
  cone <- rbindlist(lapply(1:3, function(k) data.table(x = from$X[k], y = from$Y[k], rbind(to_plane(0, 1, k + 1), to_plane(w, 1, k + 1)))))

  ar <- arrow(length = unit(.8, "mm"), type = "closed", angle = 25)
  ggplot() +
    geom_polygon(data = planes, aes(X, Y, group = layer), fill = "#FDFDFD", colour = "black", linewidth = .4) +
    geom_segment(data = cone, aes(x, y, xend = X, yend = Y), linetype = 2, colour = "grey45", linewidth = .3) +
    pts(rbind(bg_pts(1), c1[, .(X, Y, col = organ_pal[organ], size = .14, alpha = .8)])) +
    geom_curve(data = e1[!sender_organ %in% focus], aes(X, Y, xend = Xe, yend = Ye), colour = "grey40",
               linewidth = .35, curvature = .25, arrow = ar) +
    geom_curve(data = e1[sender_organ %in% focus], aes(X, Y, xend = Xe, yend = Ye),
               colour = class_pal[e1[sender_organ %in% focus]$cls], linewidth = .8, curvature = .25, arrow = ar) +
    geom_text(data = lab1[organ != receiver], aes(X, Y, label = organ), vjust = -.9, fontface = "bold") +
    geom_label(data = lab1[organ == receiver], aes(X, Y, label = organ), hjust = -.12, fontface = "bold",
               border.colour = NA, fill = alpha("white", .85)) +
    pts(rbind(bg_pts(2), c2[, .(X, Y, col, size = fifelse(organ == receiver, .3, .12), alpha = 1)])) +
    geom_curve(data = g2, aes(X, Y, xend = Xe, yend = Ye), colour = gl$col[match(g2$sender_gid, gl$gid)],
               linewidth = .5, curvature = .2, arrow = ar) +
    ggrepel::geom_text_repel(data = lab2, aes(X, Y, label = label), colour = lab2$col, fontface = "bold",
                             nudge_x = lab2$nudge_x, nudge_y = lab2$nudge_y, hjust = lab2$hjust, direction = "y",
                             segment.size = .3, min.segment.length = 0, lineheight = .9, seed = 1) +
    geom_segment(data = e3, aes(X, Y, xend = Xe, yend = Ye), colour = class_pal[e3$cls], linewidth = .8 + e3$w * 1.6,
                 arrow = arrow(length = unit(1.6, "mm"), type = "closed", angle = 25)) +
    geom_point(data = n3, aes(X, Y), colour = n3$col, size = 5) +
    geom_text(data = n3[role == "LS"], aes(X, Y, label = name), hjust = 1.25, fontface = "bold") +
    geom_text(data = n3[role == "Receptor"], aes(X, Y, label = name), vjust = -1.2, fontface = "bold.italic") +
    geom_text(data = n3[role == "Receiver group"], aes(X, Y, label = name), hjust = -.3, fontface = "bold") +
    geom_point(data = z4, aes(X, Y, colour = value), size = .5, shape = 16, stroke = 0) +
    geom_text(data = lab4, aes(X, Y, label = gene), fontface = "bold.italic") +
    scale_colour_gradient(low = "grey80", high = "#B2182B", name = "Scaled expression", breaks = c(0, .5, 1)) +
    coord_fixed(xlim = c(-.03, w + shear + .03), ylim = c(-3 * gap - .03, squash + .14), expand = FALSE, clip = "off") +
    theme_void() +
    theme(legend.position = "bottom")
}

#' Chord diagram between the cell groups of several organs (OC_chorddiagram for more than one organ pair)
#'
#' Sender groups on top, receiver groups at the bottom.
#' @param paths path tables (OC_read_paths).
#' @param senders,receivers organs, in sector order.
#' @param label_fun function(organ, cell_type) -> sector label (unique across the organs).
#' @param intensity chatP of a communication (LS-R pair between two groups) from its paths: "sum" (every path
#'   counted) or "max". `style` then summarises the communications between two groups.
#' @param suffix of the sender and receiver labels.
#' @param order sector order.
#' @param transparency of the links.
#' @param label.font 2 = bold.
#' @param title FALSE: no title.
#' @param category,chatP_cutoff,style,big.gap,directional,grid.col,direction.type,link.arr.type,link.target.prop,small.gap,annotationTrack,scale,title.font,title.cex,title.line,title.adj,label.cex,circle.margin
#'   as in OC_chorddiagram.
#' @return the plotted links (invisibly): from, to, value.
#' @importFrom data.table as.data.table CJ data.table .N
#' @importFrom graphics strwidth title
#' @export
OC_chorddiagram_multi <- function(paths, senders, receivers, label_fun = function(organ, cell_type) cell_type,
                                  category = "All", chatP_cutoff = NULL, style = "total.chatP", intensity = "sum",
                                  big.gap = 20, directional = 1, grid.col = NULL, direction.type = c("diffHeight", "arrows"),
                                  link.arr.type = "big.arrow", link.target.prop = TRUE, small.gap = 1,
                                  annotationTrack = "grid", scale = FALSE, title.font = 2, title.cex = 0.2,
                                  title.line = 0, title.adj = 0.5, label.cex = 0.75, circle.margin = 0.5,
                                  suffix = c("(s)", "(r)"), order = NULL, transparency = 0.5, label.font = 1, title = TRUE) {
  stopifnot(style %in% c("total.counts", "ave.weight", "total.chatP"), intensity %in% c("sum", "max"))
  p <- as.data.table(paths)[sender_organ %in% senders & receiver_organ %in% receivers]
  if (!is.null(chatP_cutoff)) p <- p[chatP >= chatP_cutoff]
  if (category != "All") {
    cat_ <- category
    p <- p[grepl(cat_, category, fixed = TRUE)]
  }
  if (intensity == "max")
    p <- p[, .(chatP = max(chatP)),
           by = .(sender_organ, Sender.group, sender_type, receiver_organ, Receiver.group, receiver_type, LS, Receptor)]
  # sectors: organs in the given order, then groups
  grp <- function(organs, o, g, t) {
    z <- unique(p[, .(organ = get(o), group = get(g), type = get(t))])
    z <- z[order(match(organ, organs), group)]
    z[, label := label_fun(organ[1], type), by = organ]
  }
  S <- grp(senders, "sender_organ", "Sender.group", "sender_type")
  R <- grp(receivers, "receiver_organ", "Receiver.group", "receiver_type")
  if (anyDuplicated(c(paste0(S$label, suffix[1]), paste0(R$label, suffix[2]))))
    stop("sector labels must be unique: set `label_fun` or `suffix`")
  # one row per sender group x receiver group
  sm <- p[, .(total.counts = .N, total.chatP = sum(chatP), ave.weight = sum(chatP) / .N),
          by = .(s = paste(sender_organ, Sender.group), r = paste(receiver_organ, Receiver.group))]
  ij <- CJ(i = seq_len(nrow(S)), j = seq_len(nrow(R)))
  df.output <- data.frame(from = paste0(S$label[ij$i], suffix[1]), to = paste0(R$label[ij$j], suffix[2]),
                          sm[data.table(s = paste(S$organ, S$group)[ij$i], r = paste(R$organ, R$group)[ij$j]),
                             on = .(s, r), .(total.counts, total.chatP, ave.weight)])
  df.output[is.na(df.output$total.counts), c("total.counts", "total.chatP", "ave.weight")] <- 0
  df.plot <- data.frame(from = df.output$from, to = df.output$to, value = df.output[[style]])
  df.plot <- df.plot[df.plot$value > 0, ]
  if (nrow(df.plot) == 0) stop("No pathway found.")
  circlize::circos.par(start.degree = 180, circle.margin = circle.margin)
  circlize::chordDiagram(df.plot, big.gap = big.gap, directional = directional, grid.col = grid.col,
                         direction.type = direction.type, link.arr.type = link.arr.type,
                         link.target.prop = link.target.prop, small.gap = small.gap, annotationTrack = annotationTrack,
                         preAllocateTracks = list(track.height = max(strwidth(unlist(dimnames(df.plot))))),
                         scale = scale, order = order, transparency = transparency)
  circlize::circos.trackPlotRegion(track.index = 1, panel.fun = function(x, y) {
    xlim <- circlize::get.cell.meta.data("xlim")
    ylim <- circlize::get.cell.meta.data("ylim")
    circlize::circos.text(mean(xlim), ylim[1] + 0.1, circlize::get.cell.meta.data("sector.index"),
                          facing = "clockwise", niceFacing = TRUE, adj = c(0, 0.5), cex = label.cex, font = label.font)
  }, bg.border = NA)
  if (title)
    title(paste0("From top (", paste(senders, collapse = ", "), ") to bottom (", paste(receivers, collapse = ", "), ")"),
          font = title.font, cex = title.cex, line = title.line, adj = title.adj)
  circlize::circos.clear()
  invisible(df.plot)
}

# column names used inside data.table and ggplot2 expressions (for R CMD check; no effect when the file is sourced)
utils::globalVariables(c(".", "L", "LS", "LS_class", "LS_name", "R", "Receiver.group", "Receptor", "Sender.group",
                         "X", "Xe", "Y", "Ye", "ave.weight", "category", "cell_type", "chatP", "cls", "feature", "gene",
                         "gid", "group", "hjust", "i.X", "i.Y", "i.x", "i.y", "label", "name", "nudge_x", "nudge_y",
                         "organ", "passed", "r", "receiver_gid", "receiver_label", "receiver_organ", "receiver_type",
                         "receiving", "role", "s", "sender_gid", "sender_organ", "sender_type", "total.chatP",
                         "total.counts", "type", "value", "x", "y"))
