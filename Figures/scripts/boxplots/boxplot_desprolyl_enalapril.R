# Figure 3a | Desprolyl-enalapril | MZmine feature 25762 | Drug mixture 6
# Inputs: UCSD_updated_iimn_2_quant.csv and UCSD_updated_iimn_2.mgf.
# In RStudio: source this file. It looks in the input directory and working directory
# or opens a file chooser. It never writes to the input files.
# Command line: Rscript Figure_3a_feature_25762_v3.R <quant.csv> <spectra.mgf> [output_folder]
# Dependencies: install.packages(c("data.table", "BiocManager"))
#               BiocManager::install("limma")
# Implements the Fig. 3a analysis only. All calculations start with the two
# exports. The calculation runs offline.
# The vector PDF includes the panel letter. Place at top left at 100%.

check <- function(ok, reason) if (!isTRUE(ok)) stop(reason, call. = FALSE)
target <- 25762L
communities <- paste0("Group", 1:4)
groups <- c("Control", communities)
display <- c("Control", "fast", "medium-fast", "medium-slow", "slow")

# Cross-check the MGF independently. Keep the complete CSV feature family for
# empirical Bayes fitting and multiplicity correction, even for rows without MS/MS.
spectrum_for <- function(path, id) {
  lines <- trimws(readLines(path, warn = FALSE))
  starts <- which(lines == "BEGIN IONS")
  ends <- which(lines == "END IONS")
  key <- which(lines == paste0("FEATURE_ID=", id))
  check(length(key) == 1L && length(starts) == length(ends),
        "The MGF must contain one unambiguous entry for feature 25762.")
  k <- findInterval(key, starts)
  check(k > 0L && key < ends[k], "Incomplete MGF entry.")
  b <- lines[starts[k]:ends[k]]
  field <- function(name) {
    prefix <- paste0(name, "=")
    v <- b[startsWith(b, prefix)]
    check(length(v) == 1L, paste("Missing or repeated MGF field", name))
    substring(v, nchar(prefix) + 1L)
  }
  npeaks <- sum(grepl("^[0-9.]+[[:space:]]+[0-9.]+", b))
  check(npeaks == as.integer(field("Num peaks")) && npeaks > 0L &&
        as.integer(field("SCANS")) == id && field("MSLEVEL") == "2",
        "MGF spectrum ID, MS level or fragment count mismatch.")
  raw_scan <- as.integer(sub(".*:([0-9]+)[^0-9]*$", "\\1", field("SOURCE_SCAN_USI")))
  list(feature = id, mz = as.numeric(field("PEPMASS")), rt_s = as.numeric(field("RTINSECONDS")),
       file = field("FILENAME"), raw_scan = raw_scan, peaks = npeaks, block = b)
}

# Map complete filenames to plate positions. Columns 2 through 11 are drug
# mixtures 1 through 10. Use the timestamped acquisitions for the ten paired filenames.
design_for <- function(headers) {
  pattern <- "^(BHI|group[1-4])_([B-G])(10|11|[2-9])T(0|72)(_[0-9]{14})?\\.mzML Peak area$"
  cols <- grep(pattern, headers, value = TRUE)
  v <- function(k) sub(pattern, paste0("\\", k), cols)
  src <- v(1)
  a <- data.frame(column = cols, filename = sub(" Peak area$", "", cols),
                  group = ifelse(src == "BHI", "Control", paste0("Group", substring(src, 6))),
                  well = paste0(v(2), v(3)), mix = as.integer(v(3)) - 1L,
                  time = as.integer(v(4)), timestamped = nzchar(v(5)), stringsAsFactors = FALSE)
  paired_wells <- c("B2T0","B3T72","B6T0","B7T72","D10T0","D11T72","D2T0","D5T0","D6T0","D9T72")
  untimed_filenames <- paste0("group3_", paired_wells, ".mzML")
  repeated <- sub("_[0-9]{14}\\.mzML$", ".mzML", a$filename[a$timestamped])
  check(identical(sort(repeated), sort(untimed_filenames)) && all(untimed_filenames %in% a$filename),
        "Unexpected file pairing. Check the sample metadata.")
  a <- a[!a$filename %in% untimed_filenames, ]
  check(nrow(a) == 300L && !anyDuplicated(a$filename) &&
        !anyDuplicated(a[c("group", "well", "time")]) && all(table(a$mix, a$group, a$time) == 3L),
        "Expected three independent wells in each mixture, group and time cell.")
  a <- a[order(a$mix, match(a$group, groups), a$time, a$well), ]
  a$replicate <- rep(1:3, nrow(a)/3L)
  a$slot <- 2L * (match(a$group, groups) - 1L) + 1L + as.integer(a$time == 72L)
  a
}

# One limma fit per mixture, with all 38,008 features, 10 cell means and 30 wells.
# Both one-sided tests use a zero null on log2(area + 1000). The observed
# effect cutoff of 1 is applied separately, after the single Holm correction.
fit_mix <- function(areas, design_rows, feature_row) {
  z <- log2(areas[, design_rows$column, drop = FALSE] + 1000)
  cell <- factor(paste0(design_rows$group, "_T", design_rows$time))
  X <- model.matrix(~ 0 + cell)
  colnames(X) <- levels(cell)
  check(qr(X)$rank == 10L && nrow(X) == 30L, "Unexpected design matrix.")
  sources <- diag(ncol(X))
  colnames(sources) <- rownames(sources) <- colnames(X)
  # Secondary contrasts are included as in the manuscript analysis.
  medium <- sources[, "Control_T72"] - sources[, "Control_T0"]
  K <- do.call(cbind, lapply(communities, function(g) {
    t72 <- sources[, paste0(g, "_T72")]
    delta <- t72 - sources[, paste0(g, "_T0")]
    cbind(delta, t72 - sources[, "Control_T72"], delta - medium)
  }))
  K <- cbind(K, medium)
  fit <- limma::eBayes(limma::contrasts.fit(limma::lmFit(z, X), K))
  constant <- rowSums(z != z[, 1L]) == 0L
  component <- function(j) {
    beta <- fit$coefficients[, j, drop = FALSE]
    se <- sqrt(fit$s2.post) * fit$stdev.unscaled[, j, drop = FALSE]
    valid <- is.finite(se) & se > 0 & is.finite(beta) & is.finite(fit$df.total) &
             fit$df.total > 0 & !constant
    p <- pt(beta / se, df = fit$df.total, lower.tail = FALSE)
    p[!valid | !is.finite(p)] <- 1
    list(p = p, effect = beta[feature_row, ], p_target = p[feature_row, ])
  }
  temporal <- component(c(1L, 4L, 7L, 10L))
  versus_medium <- component(c(2L, 5L, 8L, 11L))
  joint <- pmax(temporal$p, versus_medium$p)
  list(p = joint, summary = data.frame(
    feature = target, mixture = design_rows$mix[1], community = communities,
    t72_vs_t0_log2fc = temporal$effect, t72_vs_t0_p_up = temporal$p_target,
    group_vs_ctrl_log2fc = versus_medium$effect, group_vs_ctrl_p_up = versus_medium$p_target,
    p_joint = joint[feature_row, ], row.names = NULL))
}

analyse <- function(csv, mgf) {
  ms <- spectrum_for(mgf, target)
  headers <- names(data.table::fread(csv, nrows = 0L, check.names = FALSE))
  a <- design_for(headers)
  meta <- c("row ID", "row m/z", "row retention time")
  dat <- data.table::fread(csv, select = c(meta, a$column), check.names = FALSE,
                           data.table = FALSE, showProgress = FALSE)
  check(nrow(dat) == 38008L && !anyNA(dat[[1]]) && !anyDuplicated(dat[[1]]),
        "Unexpected feature universe. Use the complete UCSD_updated_iimn_2 export.")
  i <- match(target, dat[[1]])
  check(!is.na(i) && abs(dat[[2]][i] - ms$mz) < 1e-4 &&
        abs(dat[[3]][i] * 60 - ms$rt_s) < 0.02 &&
        abs(ms$mz - 280.15435) < 1e-4 && abs(ms$rt_s - 316.74) < 0.02 &&
        ms$file == "group1_B7T72.mzML" && ms$raw_scan == 4638L,
        "Feature ID, m/z, RT or source scan does not match the Figure 3a export.")
  areas <- as.matrix(dat[a$column])
  check(is.numeric(areas) && all(is.finite(areas)) && all(areas >= 0),
        "Resolve missing, non-numeric or negative peak areas before fitting.")
  rownames(areas) <- as.character(dat[[1]])
  family <- array(1, c(nrow(areas), 4, 10))
  for (m in 1:10) {
    fit <- fit_mix(areas, a[a$mix == m, ], i)
    family[, , m] <- fit$p
    if (m == 6L) stats <- fit$summary
  }
  stopifnot(length(family) == 1520320L, all(is.finite(family)))
  corrected <- array(p.adjust(as.vector(family), method = "holm"), dim(family))
  stats$holm_family_size <- length(family)
  stats$p_joint_holm <- corrected[i, , 6]
  stats$passes <- with(stats, p_joint_holm < .05 & t72_vs_t0_log2fc >= 1 &
                         group_vs_ctrl_log2fc >= 1)
  z <- a[a$mix == 6L, ]
  z$area <- as.numeric(areas[i, z$column])
  check(nrow(z) == 30L && all(table(z$slot) == 3L) && all(stats$passes) &&
        all(stats$p_joint_holm > 0), "Check the Figure 3a selection and contrasts.")
  check(all(z$area[z$time == 0 | z$group == "Control"] == 0) &&
          max(z$area) < 47500, "Check the assay controls or the fixed plotting range.")
  list(wells = z, stats = stats, spectrum = ms, design = a)
}

# The placement and lettering follow the figure artwork.
# Units are PostScript points from the top left of the 98 x 166 pt panel.
# Illustrator's visible bounds include both halves of a centred outline.
dot_diameter_mm <- 0.864
dot_stroke_pt <- 0.25
dot_radius_pt <- (dot_diameter_mm * 72 / 25.4 - dot_stroke_pt) / 2

make_panel <- function(a) {
  items <- list()
  add <- function(type, name, ...) {
    items[[length(items) + 1L]] <<- list(type = type, name = name, ...)
  }
  dark <- "#231F20"
  line <- function(name, x, y, x2, y2, width = .556, colour = "#000000")
    add("line", name, x = x, y = y, x2 = x2, y2 = y2, width = width, colour = colour)
  label <- function(name, s, x, y, size = 6, face = 1L, rotate = 0, colour = dark)
    add("label", name, s = s, x = x, y = y, size = size, face = face,
        rotate = rotate, align = 0, colour = colour)
  # Draw actual well areas. Horizontal offsets separate coincident wells.
  x <- c(33.9916,40.1183,46.2424,52.3690,58.4931,64.6171,70.7438,76.8679,82.9945,89.1186)
  y <- function(area) 107.4644 - 17.50 * area / 1e4
  fill <- c("#4DB3E6","#FFB74D","#A5D6A7","#FF8A65","#9575CD")
  ink  <- c("#1976D2","#F57C00","#388E3C","#D84315","#5E35B1")
  label("Panel", "a", 2.5552, 11.5154, 12, 2, colour = "#241F20")
  label("Title", paste("Feature",target), 37.0635, 19.9783, 7, 2, colour = "#000000")
  line("Y axis", 30.3161, 22.9336, 30.3161, 111.5079)
  line("X axis", 30.3161, 111.5079, 92.7941, 111.5079)
  for (j in 0:4) {
    yy <- y(j * 10000)
    line(paste("Y tick", j), 28.468, yy, 30.3161, yy)
    label(paste("Y label",j), as.character(j), 24.1294, yy + 2.0593)
  }
  label("Area units", "Peak area (10", 20.7769, 88.0376, 6, 2, 90)
  label("Area exponent", "4", 18.7788, 49.6731, 3.498, 2, 90)
  label("Area units close", ")", 20.7769, 47.7278, 6, 2, 90)
  label("Time unit", "Time (h)", 8.8101, 118.6301, 5.7429)
  time_x <- c(32.3857,36.7812,44.5723,49.1172,57.1064,61.6514,69.2930,73.8379,81.3438,85.8887)
  gx <- c(38.8770,51.4482,63.1943,75.6572,87.9087)
  gy <- c(146.5208,135.8626,160.8652,163.5312,138.5293)
  for (j in seq_len(5L)) {
    line(paste(groups[j],"time span"), x[2*j-1], 122.3010, x[2*j], 122.3010, .5,dark)
    label(paste(groups[j],"name"),display[j],gx[j],gy[j],6,2,90)
  }
  for (i in seq_along(x)) {
    z <- a$wells[a$wells$slot == i, ]
    z <- z[order(z$area, z$filename), ]
    j <- (i+1L) %/% 2L
    tag <- paste(target, groups[j], paste(z$time[1], "h"), sep = " | ")
    h <- x[i]
    line(paste(tag,"tick"),h,111.5079,h,113.3587)
    label(paste(tag,"time"),as.character(z$time[1]),time_x[i],118.698)
    # Inclusive quartiles. All three observations lie within 1.5 IQR of the box.
    q <- as.numeric(quantile(z$area, 0:4/4, type = 7))
    yy <- y(q)
    if (q[1] < q[5]) {
      line(paste(tag,"lower whisker"), h, yy[1], h, yy[2], .2793)
      line(paste(tag,"upper whisker"), h, yy[4], h, yy[5], .2793)
      add("box", paste(tag,"IQR"), x = h-1.225, y = yy[4], w = 2.45,
          h = yy[2]-yy[4], fill = fill[j], width = .2793, colour = "#000000")
    }
    line(paste(tag,"median"), h-1.225, yy[3], h+1.225, yy[3])
    dx <- if (i %in% c(4L,8L)) c(-1,1,0) else if (i==10L) c(0,1,-1) else c(0,-1,1)
    # Match the order of the outlines where wells overlap.
    draw_order <- c("213","321","132","312","312","132","321","312","213","132")
    for (r in as.integer(strsplit(draw_order[i], "", fixed=TRUE)[[1]])) {
      add("dot",paste(tag,z$filename[r],z$area[r],sep = " | "),x = h + 1.74*dx[r],
          y = y(z$area[r]), radius = dot_radius_pt, fill = ink[j],
          width = dot_stroke_pt, colour = dark)
    }
  }
  # Keep the manuscript's regular lowercase p, e and raised exponent.
  # All digits come from the joint Holm analysis above.
  px <- c(50.5757,63.2676,75.2744,87.6899)
  py <- c(82.8069,91.8372,71.6712,78.5842)
  bx <- c(46.4766,58.4931,71.1973,83.2481)
  by <- c(50.3969,94.3158,72.7039,79.4915)
  for (i in 1:4) {
    tag <- paste(communities[i],"joint Holm p")
    sci <- strsplit(sprintf("%.2e", a$stats$p_joint_holm[i]), "e", fixed = TRUE)[[1]]
    line(paste(tag,"span"),bx[i],by[i],bx[i]+if(i==2L) 6.3655 else 5.8454,by[i],.5,dark)
    label(paste(tag,"mantissa"),paste0("p = ",sci[1],"e"),px[i],py[i],6,1,90,"#000000")
    label(paste(tag,"power"),as.character(as.integer(sci[2])),
          px[i]-1.9981,py[i]-25.1895,3.498,1,90,"#000000")
  }
  stopifnot(sum(vapply(items, function(o) o$type == "dot", logical(1))) == 30L)
  items
}

panel_pdf <- function(items, path) {
  # Use native Arial on the Mac and a portable Helvetica fallback elsewhere.
  use_mac <- isTRUE(capabilities("aqua"))
  if (use_mac) {
    grDevices::quartz(type = "pdf", file = path, width = 98/72,
                      height = 166/72, family = "Arial", bg = "transparent",
                      title = "Figure 3a | Feature 25762")
  } else {
    grDevices::pdf(path, width = 98/72, height = 166/72, family = "Helvetica",
                   useDingbats = FALSE, version = "1.4", bg = "transparent",
                   title = "Figure 3a | Feature 25762")
  }
  on.exit(dev.off())
  grid::grid.newpage()
  pt <- function(x) grid::unit(x, "bigpts")
  for (o in items) {
    x <- o$x
    y <- 166 - o$y
    if (o$type == "label") {
      gp <- grid::gpar(col = o$colour, fontsize = o$size, fontface = o$face,
                       fontfamily = if (use_mac) "Arial" else "Helvetica")
      grid::grid.text(o$s, x = pt(x), y = pt(y), hjust = 0, vjust = 0,
                      rot = o$rotate, gp = gp)
    } else {
      gp <- grid::gpar(col = o$colour, lwd = o$width * 96/72,
                       lineend = "butt", linejoin = "mitre")
      if (o$type == "line") grid::grid.lines(pt(c(x, o$x2)), pt(c(y, 166-o$y2)), gp = gp)
      if (o$type == "box") {
        gp$fill <- grDevices::adjustcolor(o$fill, alpha.f = 128/255)
        grid::grid.rect(pt(x),pt(y),pt(o$w),pt(o$h),just=c("left","top"),gp=gp)
      }
      if (o$type == "dot") {
        gp$fill <- o$fill
        grid::grid.circle(pt(x),pt(y),r=pt(o$radius),gp=gp)
      }
    }
  }
  invisible(path)
}


# Run from the console, RStudio's Source button or Rscript.
run_figure3a <- function(csv, mgf, output) {
  for (pkg in c("limma","data.table")) {
    check(requireNamespace(pkg, quietly = TRUE), paste("Install",pkg,"as described at the top."))
  }
  check(file.exists(csv) && file.exists(mgf), "Supply the quantification CSV and MGF paths.")
  a <- analyse(csv, mgf)
  objs <- make_panel(a)
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  check(dir.exists(output), "Cannot create the output folder.")
  target_file <- function(name) file.path(output, name)
  panel_pdf(objs, target_file("Figure_3a_feature_25762_v3.pdf"))
  z <- a$wells
  # Same column names as the source-data tab. Keep the complete timestamp.
  plot_data <- data.frame(Feature = target, filename = sub("\\.mzML$", "", z$filename),
                          Peak_Area = z$area, Group = sub("_.*$", "", z$filename),
                          ATTRIBUTE_time = z$time)
  write.csv(plot_data, target_file("Source_data_Fig_3a_feature_25762_v3.csv"), row.names = FALSE)
  write.csv(a$stats, target_file("Figure_3a_joint_Holm_v3.csv"), row.names = FALSE)
  writeLines(a$spectrum$block, target_file("Feature_25762.mgf"))
  write.csv(a$design[,c("filename","mix","group","time","well","replicate","timestamped")],
            target_file("UCSD_300_files_used.csv"), row.names = FALSE)
  record <- c(sprintf("Quantification file: %s | MD5 %s",basename(csv),tools::md5sum(csv)),
              sprintf("Spectra file: %s | MD5 %s",basename(mgf),tools::md5sum(mgf)),
              sprintf("MGF feature %d | m/z %.5f | %.2f s | %s | source scan %d",
                      target,a$spectrum$mz,a$spectrum$rt_s,a$spectrum$file,a$spectrum$raw_scan),
              "All 38,008 features x 10 mixtures x 4 communities in one Holm family.",
              "Raw peak area plotted. Two one-sided moderated tests on log2(area + 1000).",
              "Control = medium only. Three distinct wells per group and time. No pairing.",
              "Markers: 0.864 mm outside diameter including a centred 0.25 pt stroke.",
              "The p labels use the joint Holm-adjusted results.",
              capture.output(sessionInfo()))
  writeLines(record, target_file("Figure_3a_run_record.txt"))
  print(a$stats[, c("community", "t72_vs_t0_log2fc", "p_joint_holm")], row.names = FALSE)
  message("Saved panel a and the corresponding data in ", normalizePath(output))
  invisible(a)
}

local({
  args <- if (interactive()) character() else commandArgs(trailingOnly = TRUE)
  # Prefer a pair next to the script when using a self-contained download.
  src <- grep("^--file=", commandArgs(), value = TRUE)
  script_dir <- if (length(src)) dirname(normalizePath(sub("^--file=", "", src[1L]), mustWork = FALSE)) else getwd()
  frames <- sys.frames()
  source_files <- unlist(lapply(frames,function(f) f$ofile), use.names=FALSE)
  if (length(source_files)) script_dir <- dirname(normalizePath(tail(source_files,1L), mustWork = FALSE))
  locate <- function(name, dirs) {
    files <- file.path(unique(dirs), name)
    if (any(file.exists(files))) return(files[which(file.exists(files))[1L]])
    if (interactive()) {
      message("Select ", name)
      return(file.choose())
    }
    stop("Missing ", name, ". Provide both paths as described at the top.")
  }
  quant <- if (length(args) >= 1L) args[1] else
    locate("UCSD_updated_iimn_2_quant.csv", c(file.path(script_dir,"input"), script_dir, getwd()))
  mgf <- if (length(args) >= 2L) args[2] else
    locate("UCSD_updated_iimn_2.mgf", c(dirname(quant), file.path(script_dir,"input"), getwd()))
  out <- if (length(args) >= 3L) args[3] else file.path(dirname(quant), "Figure_3a_25762_v3")
  run_figure3a(quant, mgf, out)
})
