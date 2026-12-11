custom_boxplot <- function(vector1, vector2, type = c("test", "cor"), xlabel = "", ylabel = "", title = "", pvalue = NA) {
  type <- match.arg(type)

  if (is.na(pvalue)) {
    pvalue <- 1
  }

  p <- NULL

  if (type == "test") {
    if (is.factor(vector1)) {
      factor_vec <- vector1
      numeric_vec <- as.numeric(vector2)
    } else if (is.factor(vector2)) {
      factor_vec <- vector2
      numeric_vec <- as.numeric(vector1)
    } else {
      stop("In test mode, one of the input vectors must be a factor!")
    }

    valid_idx <- !is.na(factor_vec) & !is.na(numeric_vec)
    factor_vec <- droplevels(factor_vec[valid_idx])
    numeric_vec <- numeric_vec[valid_idx]
    n_levels <- length(levels(factor_vec))

    if (n_levels < 2) {
      warning("Skipping boxplot for '", xlabel, "' (module: ", title, "): fewer than 2 non-NA factor levels.")
      return(NULL)
    }

    plot_data <- data.frame(
      Category = factor_vec,
      Value = numeric_vec
    )

    p <- ggplot(plot_data, aes(x = Category, y = Value, fill = Category)) +
      geom_boxplot(alpha = 0.7, outlier.color = "red", outlier.shape = 16) +
      theme_minimal() +
      labs(
        title = title,
        x = xlabel,
        y = ylabel
      ) +
      guides(fill = guide_legend(title = xlabel))

    if (n_levels == 2) {
      test_res <- tryCatch(
        {
          plot_data %>%
            t_test(Value ~ Category) %>%
            add_xy_position(x = "Category")
        },
        error = function(e) NULL
      )

      if (is.null(test_res) || nrow(test_res) == 0 || is.na(test_res$p[1])) {
        return(NULL)
      }

      test_res$label <- paste0("p = ", signif(test_res$p, 2))

      if (test_res$p[1] < pvalue) {
        p <- p + stat_pvalue_manual(
          test_res,
          label = "label",
          inherit.aes = FALSE,
          tip.length = 0.01,
          step.increase = 0.1,
          hide.ns = FALSE
        )
      } else {
        p <- NULL
      }
    } else {
      tukey_res <- tryCatch(
        {
          plot_data %>%
            tukey_hsd(Value ~ Category) %>%
            add_xy_position(x = "Category")
        },
        error = function(e) NULL
      )

      if (is.null(tukey_res) || nrow(tukey_res) == 0 || all(is.na(tukey_res$p.adj))) {
        return(NULL)
      }

      tukey_res$label <- paste0("p = ", signif(tukey_res$p.adj, 2))

      if (any(tukey_res$p.adj < pvalue, na.rm = TRUE)) {
        p <- p + stat_pvalue_manual(
          tukey_res,
          label = "label",
          inherit.aes = FALSE,
          tip.length = 0.01,
          step.increase = 0.1,
          hide.ns = FALSE
        )
      } else {
        p <- NULL
      }
    }
  }

  if (type == "cor") {
    vector1 <- as.numeric(vector1)
    vector2 <- as.numeric(vector2)
    valid_idx <- !is.na(vector1) & !is.na(vector2)
    vector1 <- vector1[valid_idx]
    vector2 <- vector2[valid_idx]

    if (length(vector1) < 3 || sd(vector1) == 0 || sd(vector2) == 0) {
      return(NULL)
    }

    test_c <- cor.test(vector1, vector2, method = "pearson")
    if (!is.na(test_c$p.value) && test_c$p.value < pvalue) {
      plot_df <- data.frame(x = vector1, y = vector2)
      p <- ggplot(data = plot_df, aes(x = x, y = y)) +
        geom_point() +
        ggpubr::stat_cor(method = "pearson") +
        geom_smooth(formula = y ~ x, method = lm) +
        theme_minimal() +
        labs(
          title = title,
          x = xlabel,
          y = ylabel
        )
    } else {
      p <- NULL
    }
  }

  return(p)
}

#############################################################################################################################

ModuleTrait <- function(MEs, Pheno, method = "cor", Plot = TRUE, plot.title = "", return_melt = TRUE,
                        Factor_Covars = character(0), Numeric_Covars = character(0)) {
  # method:
  #        "lm"   -> Linear regression adjusted for all covariates
  #        "cor"  -> Pearson correlation for numeric variables and Spearman correlation for categorical variables
  #        "test" -> Pearson correlation for numeric variables
  #                  t-test for binary variables
  #                  ANOVA test for multi-level categorical variables

  suppressMessages(library(reshape2))
  suppressWarnings(library(ggplot2))
  suppressWarnings(library(stringr))

  if (plot.title == "") {
    plot.title <- "Module-Trait relationship"
  }
  plot.subtitle <- ""
  plot.legend <- ""

  method <- match.arg(method, c("cor", "lm", "test"), several.ok = FALSE)

  if (is.null(Factor_Covars)) Factor_Covars <- character(0)
  if (is.null(Numeric_Covars)) Numeric_Covars <- character(0)
  Factor_Covars <- trimws(as.character(Factor_Covars))
  Numeric_Covars <- trimws(as.character(Numeric_Covars))
  Factor_Covars <- Factor_Covars[!is.na(Factor_Covars) & Factor_Covars != ""]
  Numeric_Covars <- Numeric_Covars[!is.na(Numeric_Covars) & Numeric_Covars != ""]

  all_var <- c(Factor_Covars, Numeric_Covars)
  if (length(all_var) == 0) {
    stop("At least one variable must be provided in Factor_Covars or Numeric_Covars.")
  }

  if (!all(Factor_Covars %in% colnames(Pheno))) {
    stop("The following Factor variables were not found in Pheno:\n", paste(setdiff(Factor_Covars, colnames(Pheno)), collapse = ", "))
  }
  if (!all(Numeric_Covars %in% colnames(Pheno))) {
    stop("The following Numerical variables were not found in Pheno:\n", paste(setdiff(Numeric_Covars, colnames(Pheno)), collapse = ", "))
  }

  MEs <- as.data.frame(MEs, check.names = FALSE)
  if (nrow(MEs) != nrow(Pheno)) {
    stop("MEs and Pheno dataframes must have the same number of rows.")
  }

  for (v in Factor_Covars) {
    Pheno[, v] <- as.factor(Pheno[, v])
  }

  for (v in Numeric_Covars) {
    Pheno[, v] <- as.numeric(Pheno[, v])
  }

  cor_val <- matrix(data = NA_real_, nrow = ncol(MEs), ncol = length(all_var))
  colnames(cor_val) <- all_var
  rownames(cor_val) <- colnames(MEs)
  cor_p <- cor_val
  cor_plot <- NA

  message("Total number of modules: ", ncol(MEs))
  message("Total number of variables: ", length(all_var))

  if (method == "cor") {
    plot.subtitle <- "Spearman correlation for categorical variables \nand Pearson correlation for numeric variables."
    plot.legend <- "Correlation"
    colnames(cor_val) <- paste0(colnames(cor_val), ".Corr")

    k <- 0
    total_tests <- ncol(MEs) * length(all_var)
    message("Total number of test: ", ncol(MEs), " * ", length(all_var), " = ", total_tests)
    message("")

    for (i in seq_len(ncol(MEs))) {
      for (j in seq_along(all_var)) {
        k <- k + 1
        message("Analysis result ", k, "/", total_tests, " (module: ", colnames(MEs)[i], ", variable: ", all_var[j], "):")
        message("")

        if (all_var[j] %in% Factor_Covars) {
          message("      Spearman correlation test between ", colnames(MEs)[i], " Eigengene and ", all_var[j], "...")
          res1 <- tryCatch(
            cor.test(as.numeric(MEs[, i]), as.numeric(Pheno[, all_var[j]]), method = "spearman", exact = FALSE),
            error = function(e) list(estimate = NA_real_, p.value = NA_real_)
          )
        } else {
          message("      Pearson correlation test between ", colnames(MEs)[i], " Eigengene and ", all_var[j], "...")
          res1 <- tryCatch(
            cor.test(as.numeric(MEs[, i]), Pheno[, all_var[j]], method = "pearson", exact = FALSE),
            error = function(e) list(estimate = NA_real_, p.value = NA_real_)
          )
        }

        cor_val[i, j] <- res1$estimate
        cor_p[i, j] <- res1$p.value
        message("")
      }
    }
  }

  if (method == "test") {
    plot.subtitle <- "T-test and ANOVA test for categorical variables \nand Pearson correlation for numeric variables."
    plot.legend <- "Correlation/\nStatistic"

    col.type <- vector(length = ncol(cor_val), mode = "character")

    k <- 0
    total_tests <- ncol(MEs) * length(all_var)
    message("Total number of test: ", ncol(MEs), " * ", length(all_var), " = ", total_tests)
    message("")

    for (i in seq_len(ncol(MEs))) {
      for (j in seq_along(all_var)) {
        k <- k + 1
        message("Analysis result ", k, "/", total_tests, " (module: ", colnames(MEs)[i], ", variable: ", all_var[j], "):")
        message("")

        if (all_var[j] %in% Factor_Covars) {
          df <- data.frame(module = as.numeric(MEs[, i]), variable = droplevels(Pheno[, all_var[j]]))
          df <- df[!is.na(df$module) & !is.na(df$variable), , drop = FALSE]
          df.split <- split(df, df$variable, drop = TRUE)

          if (length(df.split) < 2) {
            warning("Variable '", all_var[j], "' has fewer than 2 non-NA levels for module ", colnames(MEs)[i], ". Returning NA.")
            col.type[j] <- "test"
            cor_val[i, j] <- NA_real_
            cor_p[i, j] <- NA_real_
          } else if (length(df.split) == 2) {
            message("      T test on ", colnames(MEs)[i], " Eigengene grouped by ", all_var[j], "...")
            col.type[j] <- "t_stat"
            res1 <- tryCatch(
              t.test(df.split[[1]]$module, df.split[[2]]$module),
              error = function(e) list(statistic = NA_real_, p.value = NA_real_)
            )
            cor_val[i, j] <- res1$statistic
            cor_p[i, j] <- res1$p.value
          } else {
            message("      ANOVA test for ", colnames(MEs)[i], " Eigengene grouped by ", all_var[j], "...")
            col.type[j] <- "F_val"
            res1 <- tryCatch(
              {
                fit <- aov(formula = module ~ variable, data = df)
                sm <- summary(fit)[[1]]
                list(f_val = sm["F value"][1, 1], p_val = sm["Pr(>F)"][1, 1])
              },
              error = function(e) list(f_val = NA_real_, p_val = NA_real_)
            )
            cor_val[i, j] <- res1$f_val
            cor_p[i, j] <- res1$p_val
          }
        } else {
          message("      Pearson correlation test between ", colnames(MEs)[i], " and ", all_var[j], "...")
          col.type[j] <- "Corr"
          res1 <- tryCatch(
            cor.test(as.numeric(MEs[, i]), Pheno[, all_var[j]], method = "pearson", exact = FALSE),
            error = function(e) list(estimate = NA_real_, p.value = NA_real_)
          )
          cor_val[i, j] <- res1$estimate
          cor_p[i, j] <- res1$p.value
        }
        message("")
      }
    }

    colnames(cor_val) <- paste(colnames(cor_val), col.type, sep = ".")
  }

  if (method == "lm") {
    plot.subtitle <- "Linear regression analysis \nusing ME ~ Var1 + Var2 + Var3 + ... model."
    plot.legend <- "Estimate"

    cor_val <- vector(length = ncol(MEs), mode = "list")
    cor_p <- vector(length = ncol(MEs), mode = "list")
    names(cor_p) <- names(cor_val) <- colnames(MEs)
    lm_data <- cbind.data.frame(MEs, Pheno)
    coef_names <- NULL

    k <- 0
    message("Total number of test: ", ncol(MEs))
    message("")

    for (m in colnames(MEs)) {
      k <- k + 1
      message("Analysis result ", k, "/", ncol(MEs), " (module: ", m, "):")
      message("")
      message("      Linear regression analysis on ", m, " using the following model...")

      lhs <- paste0("`", m, "`")
      rhs <- paste0("`", all_var, "`", collapse = " + ")
      lm_model_str <- paste(lhs, rhs, sep = " ~ ")
      message("      ", lm_model_str)
      lm_model <- as.formula(lm_model_str)

      res1 <- try(lm(lm_model, data = lm_data, na.action = na.omit), silent = TRUE)
      if (!inherits(res1, "try-error")) {
        lm_summary <- summary(res1)
        coef_mat <- lm_summary$coefficients[-1, , drop = FALSE]
        cor_val[[m]] <- coef_mat[, 1]
        cor_p[[m]] <- coef_mat[, 4]
        coef_names <- rownames(coef_mat)
      } else {
        warning("lm failed for module: ", m)
      }
      message("")
    }

    if (is.null(coef_names)) {
      stop("Linear regression failed for all modules.")
    }

    for (m in colnames(MEs)) {
      if (is.null(cor_val[[m]])) {
        cor_val[[m]] <- rep(NA_real_, length(coef_names))
        cor_p[[m]] <- rep(NA_real_, length(coef_names))
      }
    }

    cor_val <- do.call(rbind, cor_val)
    cor_p <- do.call(rbind, cor_p)
    colnames(cor_val) <- colnames(cor_p) <- coef_names
    rownames(cor_val) <- rownames(cor_p) <- colnames(MEs)
  }

  data <- cbind.data.frame(melt(cor_val), melt(cor_p)[, 3])
  names(data) <- c("var1", "var2", "cor_val", "cor_p")

  if (method != "lm") {
    data$var2 <- str_remove(data$var2, pattern = "\\.[^.]*$")
  }

  if (Plot) {
    textMatrix <- paste(signif(cor_val, 3), "\n(", signif(cor_p, 3), ")", sep = "")
    dim(textMatrix) <- dim(cor_val)

    data <- cbind.data.frame(data, melt(textMatrix)[, 3])
    names(data)[5] <- "text"

    cor_plot <- ggplot(data, aes(x = var2, y = var1, fill = cor_val)) +
      geom_tile(color = "black") +
      geom_text(aes(label = text), color = "black", size = 3) +
      scale_fill_gradient2(low = "blue", mid = "white", high = "red", na.value = "grey90") +
      labs(x = "", y = "", title = plot.title, subtitle = plot.subtitle, fill = plot.legend) +
      theme(
        text = element_text(size = 20, color = "black"),
        plot.title = element_text(size = 14),
        plot.subtitle = element_text(size = 12),
        legend.text = element_text(size = 12),
        legend.title = element_text(size = 12),
        axis.text.x = element_text(angle = 45, vjust = 0.5, hjust = 0.5)
      )
  }

  if (return_melt) {
    return(list(Result = data[, 1:4], Plot = cor_plot))
  } else {
    cor_fdr <- apply(cor_p, 2, function(x) {
      p.adjust(x, method = "fdr")
    })
    if (is.null(dim(cor_fdr))) {
      cor_fdr <- matrix(
        cor_fdr,
        nrow = nrow(cor_p),
        ncol = ncol(cor_p),
        dimnames = dimnames(cor_p)
      )
    }
    colnames(cor_p) <- paste0(colnames(cor_p), ".Pval")
    colnames(cor_fdr) <- paste0(colnames(cor_fdr), ".FDR")
    data <- cbind.data.frame(cor_val, cor_p, cor_fdr)
    return(list(Result = data, Plot = cor_plot))
  }
}
