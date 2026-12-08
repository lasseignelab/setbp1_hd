# nolint start
##### calc_nonzero #####
# fxn removes genes with zero variance across samples
# counts = counts dataframe/matrix
calc_nonzero <- function(counts) {
  nonzero_cts <- counts %>%
    as.data.frame() %>%
    rownames_to_column() %>%
    rowwise() %>%
    filter(var(c_across(-rowname)) != 0) %>%
    ungroup() %>%
    column_to_rownames(var = "rowname")
}


##### get_imp_feats #####
# pcameta = df of PC's/patterns + metadata aggrgated,
# modeltype = model type to use for finding variable importance (gbm, svm, rf)
# suffix = suffix to look for for PC/pattern columns
# numpc = number of PC's or patterns,
# featlist = list of 3 metadata columns to use for model recipe, and
# filepath = filepath for saving PDF of feature importance plots for each PC
# function returns a list of feature importance info for each PC
get_imp_feats <- function(pcameta, modeltype, suffix, numpc, sra, filepath) {
  vi_list <- NULL

  for (i in 1:numpc) {
    temp <- pcameta %>%
      select(PC = i, !starts_with(suffix))

    # make model fit obj
    set.seed(42)
    # Support Vector Machine Model
    if (modeltype == "svm") {
      mod <- svm(PC ~ .,
        data = temp,
        probability = TRUE
      )
    } else if (modeltype == "gbm") {
    # Generalized Boosted Model
      mod <- gbm(PC ~ .,
        data = temp,
        n.trees = 500,
        interaction.depth = 1,
        n.cores = 2
      )
    } else if (modeltype == "rf") {
    # Random Forest Model
      mod <- ranger(PC ~ .,
        data = temp,
        classification = FALSE
      )
    } else {
      stop("Model type not available! Please use 'svm', 'gbm', or 'rf'")
    }
    # create explainer for PC/pattern
    explained <- explain(mod,
      data = temp[, -1], # all metadata cols as predictors
      y = temp[, 1], # PC as outcome to pred in col 1
      label = paste0(modeltype, " model for ", sra, suffix, i)
    )
    vi <- model_parts(explained)

    # variable importance
    set.seed(1)
    vi <- model_parts(explained)
    vi_list[[i]] <- vi
  }
  # set filename for plots and object
  savename <- paste0(filepath, "feature_importance_", modeltype)

  # plot variable importance
  pdf(paste0(savename, "_plots.pdf"))
  print(plot(vi_list))
  dev.off()
  # file save message
  print(paste0("Plot saved to: ", savename, "_plots.pdf"))

  # save results
  saveRDS(vi_list, paste0(savename, ".rds"))
  # file save message
  print(paste0("Explainer object saved to: ", savename, ".rds"))
  return(vi_list)
}

##### rse_pca accepts #####
# pcameta = dataframe (with PCs and metadata)
# var_explained = PCs meeting variance explained cutoff
# color_by = desired pcameta metadata variable to color PC's by
# sra = SRA number or some other identifier for the dataset for plot title
# filepath = filepath for saving PCA plot
rse_pca <- function(
    pcameta, var_explained, color_by, shape = 16, sra, filepath) {
  pdf(filepath)
  for (i in 1:(nrow(var_explained) - 1)) {
    set.seed(42)

    pca_plot <- pcameta %>%
      # color by discrete values
      ggplot(
        aes(
          x = pcameta[, i],
          y = pcameta[, i + 1],
          color = pcameta[, color_by],
          shape = pcameta[, shape]
        )
      ) + {
        if (class(pcameta[, color_by]) == "factor") {
          scale_colour_viridis_d(
            name = paste0(color_by), # fix names and wrap long names
            labels = function(x) str_wrap(x, width = 15)
          )
        }
      } + {
        # color by continuous values, check for discrete vs continuous
        if (class(pcameta[, color_by]) != "factor") {
          scale_colour_viridis_c(
            # wrap long names
            name = paste0(color_by),
            labels = function(x) str_wrap(x, width = 15)
          )
        }
      } +
      geom_point(size = 6, alpha = 0.6) +
      xlab(paste0(
        "PC", i, " ",
        # % variance explained by PC
        round(var_explained[i, 2] * 100, digits = 2),
        "% Variance"
      )) +
      ylab(paste0(
        "PC", i + 1, " ",
        # % variance explained by PC
        round(var_explained[i + 1, 2] * 100, digits = 2),
        "% Variance"
      )) +
      labs(title = str_wrap(paste0("PCA of ", sra), width = 23)) +
      theme(
        panel.background = element_blank(),
        text = element_text(face = "bold", size = 12)
      )

    print(pca_plot)
  }
  dev.off()
}

##### pca_topvar_plot #####
# imp_feats_res = DALEX object of feature importance from get_imp_feats
# pcameta = df of PC's + metadata aggrgated,
# var_explained = a df with columns "PC" and "var_explained" values
# sra = sra ID for data set being analyzed
# study = study title for data set being analyzed
# modeltype = model used with explainer
# filepath = filepath to save PCA's
# function plots and saves PCA's colored by variable importance
pca_topvar_plot <- function(
    imp_feats_res, pcameta, var_explained, sra, modeltype, filepath) {
  # plot
  savefile <- paste0(filepath, "/PCA_coloredby_imp_feat_", modeltype, ".pdf")
  pdf(savefile)

  for (i in 1:(length(imp_feats_res) - 1)) {
    # find top variable by median dropout loss
    top_v <- imp_feats_res[[i]] %>%
      group_by(variable) %>%
      # find highest median
      summarise(Median_DL = median(dropout_loss)) %>%
      filter(variable %in% colnames(pcameta)) %>%
      arrange(desc(Median_DL))

    top_v <- top_v$variable[1] # name of top variable for PC

    pca_plot <- pcameta %>%
      # color by discrete values
      ggplot(
        aes(
          x = pcameta[, i],
          y = pcameta[, i + 1],
          color = pcameta[, top_v]
        )
      ) + {
      if (class(pcameta[, top_v]) == "factor") {
          scale_color_discrete(
            name = paste0(top_v), # fix names and wrap long names
            labels = function(x) str_wrap(x, width = 15)
          )
        }
      } + {
        # color by continuous values
        if (class(pcameta[, top_v]) != "factor") {
          # check for discrete vs continuous
          scale_color_continuous(
            name = paste0(top_v), # fix names and wrap long names
            labels = function(x) str_wrap(x, width = 15)
          )
        }
      } +
      geom_point(size = 4) +
      xlab(paste0(
        "PC", i, " ",
        # % variance explained by PC
        round(var_explained[i, 2] * 100, digits = 2),
        "% Variance"
      )) +
      ylab(paste0(
        "PC", i + 1, " ",
        # % variance explained by PC
        round(var_explained[i + 1, 2] * 100, digits = 2),
        "% Variance"
      )) +
      labs(title = str_wrap(paste0("PCA of ", sra, ": ")), width = 23)

    print(pca_plot)
    # PC "colored by" message
    print(paste0("PC", i, " Colored by most important variable: ", top_v))
  }
  dev.off()
  # file save message
  print(paste0("Plot saved to: ", savefile))
}

##### simplify_cts #####
# reformats RSE w/ nonzero var genes into a simplified dataframe with
# rownames as columns
# checks for adj_cts assay and uses it be default, otherewise uses TPM
simplify_cts <- function(rse) {
  # check if there are cts adjustments -- use TPM if not
  if (is.null(assays(rse)$adj_cts)) {
    cts <- assays(rse)$TPM
  } else {
    cts <- assays(rse)$adj_cts
  }
  cts <- cts %>%
    as.data.frame() %>%
    rownames_to_column()
}

##### top_quartile #####
# accepts RSE and returns dataframe of top quartile variable genes
# checks for adj_cts assay and uses it be default, otherewise uses TPM
top_quartile <- function(rse) {
  # check if there are cts adjustments -- use TPM if not
  if (is.null(assays(rse)$adj_cts)) {
    cts <- assays(rse)$TPM
  } else {
    cts <- assays(rse)$adj_cts
  }
  var_genes <- cts %>%
    as.data.frame() %>%
    rownames_to_column() %>%
    rowwise() %>%
    mutate(Variance = var(c_across(-rowname))) %>%
    ungroup()

  var_quart <- quantile(var_genes$Variance)
  top_quart <- var_genes %>%
    filter(Variance >= var_quart[4]) %>%
    select(!Variance)
}

##### SETBP1 locus plots #####
# colours shared by the edit-site read classes and the label strips
locus_plot_colors <- c(
  # read classes
  ref = "grey72", other = "grey90",
  del_CAGCG = "#B2182B", del_CAGCA = "#EF8A62",
  PATH2_E545X = "#E66101", PATH3_Y1066X = "#5E3C99", VUS2_T1387M = "#FDB863",
  # genotype / line labels
  WT = "#D9D9D9", KO = "#B2182B",
  PATH2 = "#E66101", PATH3 = "#5E3C99", VUS2 = "#FDB863",
  # Cardo day, Shaw stage
  "15" = "#DEEBF7", "21" = "#9ECAE1", "34" = "#4292C6",
  iPSC = "#E5F5E0", NPC = "#74C476",
  uncertain = "white", conflict = "white"
)

##### plot_edit_site_reads #####
# per-run read evidence at SETBP1 edit sites, with label strips underneath
# counts = one row per run x site x read class: run, site, class, n
#   (class "ref", "other" or an allele name)
# samples = one row per run: run, library, lib_order, lib_label and every
#   column named in strips
# strips = named character vector, strip title -> column of samples
# colors = named fill colours covering read classes and strip values
# site_labels = optional named vector, site -> facet label
# class_labels = optional named vector, read class -> legend label
# Returns a cowplot grid (bars on top, strips below, aligned on runs).
plot_edit_site_reads <- function(counts, samples, strips, colors,
                                 site_labels = NULL, class_labels = NULL,
                                 title = NULL, subtitle = NULL) {
  samples <- samples %>%
    arrange(lib_order, run) %>%
    mutate(
      lib_index = match(library, unique(library)),
      run_in_lib = ave(seq_along(run), library, FUN = seq_along)
    ) %>%
    mutate(x = (lib_index - 1) * (max(run_in_lib) + 0.6) + run_in_lib)
  lib_pos <- samples %>%
    group_by(lib_label) %>%
    summarise(x = mean(x), .groups = "drop")
  xlim <- range(samples$x) + c(-0.7, 0.7)

  bars <- counts %>%
    inner_join(select(samples, run, x), by = "run") %>%
    group_by(site, run) %>%
    mutate(total = sum(n), frac = if (sum(n) > 0) n / sum(n) else 0 * n) %>%
    ungroup()
  if (!is.null(site_labels)) {
    bars <- mutate(bars, site = factor(site_labels[site], levels = unique(site_labels[unique(site)]))) # nolint
  }
  totals <- distinct(bars, site, run, x, total)
  alleles <- setdiff(unique(bars$class), c("ref", "other"))
  # stack alleles at the bottom so their fraction reads from 0
  bars$class <- factor(bars$class, levels = c("other", "ref", rev(alleles)))
  class_names <- c(ref = "reference", other = "other sequence", class_labels)

  p_bars <- ggplot(bars, aes(x, frac, fill = class)) +
    geom_col(width = 0.9) +
    geom_text(
      data = totals, aes(x, 1.03, label = total), inherit.aes = FALSE,
      size = 2, angle = 90, hjust = 0
    ) +
    facet_wrap(~site, ncol = 1) +
    scale_fill_manual(
      values = colors, breaks = c(alleles, "ref", "other"),
      labels = function(b) ifelse(b %in% names(class_names), class_names[b], b),
      name = "Read sequence"
    ) +
    scale_x_continuous(limits = xlim, expand = c(0, 0)) +
    scale_y_continuous(
      limits = c(0, 1.22), breaks = c(0, 0.5, 1), expand = c(0, 0)
    ) +
    labs(
      x = NULL, y = "Fraction of spanning reads",
      title = title, subtitle = subtitle
    ) +
    theme_bw(base_size = 9) +
    theme(
      axis.text.x = element_blank(), axis.ticks.x = element_blank(),
      panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
      legend.position = "top", strip.text = element_text(hjust = 0)
    )

  strip_df <- samples %>%
    select(run, x, all_of(unname(strips))) %>%
    mutate(across(all_of(unname(strips)), ~ replace_na(as.character(.x), "NA"))) %>% # nolint
    pivot_longer(-c(run, x), names_to = "column", values_to = "value") %>%
    mutate(
      strip = factor(names(strips)[match(column, strips)], levels = rev(names(strips))), # nolint
      # a trailing "?" (weak call) keeps the value's colour
      fill_value = sub("\\?$", "", value),
      # white text on dark tiles
      dark = fill_value %in% names(colors) &
        colSums(col2rgb(colors[fill_value]) * c(0.299, 0.587, 0.114)) / 255 < 0.5 # nolint
    )
  p_strips <- ggplot(strip_df, aes(x, strip, fill = fill_value)) +
    geom_tile(width = 1, height = 0.92, colour = "white") +
    geom_text(aes(label = value, colour = dark), size = 1.9) +
    scale_colour_manual(values = c("FALSE" = "black", "TRUE" = "white"), guide = "none") + # nolint
    scale_fill_manual(values = colors, na.value = "grey97", guide = "none") +
    scale_x_continuous(
      limits = xlim, breaks = lib_pos$x, labels = lib_pos$lib_label,
      expand = c(0, 0)
    ) +
    labs(x = NULL, y = NULL) +
    theme_minimal(base_size = 9) +
    theme(
      axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7),
      panel.grid = element_blank()
    )

  n_sites <- n_distinct(bars$site)
  cowplot::plot_grid(
    p_bars, p_strips,
    ncol = 1, align = "v", axis = "lr",
    rel_heights = c(1.2 + 1.6 * n_sites, 0.9 + 0.32 * length(strips))
  )
}
# nolint end
