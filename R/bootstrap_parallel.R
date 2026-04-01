# bootstrap_comparison_parallel.R
#
# Drop-in parallel replacement for FAVA's bootstrap_comparison.R.
# Uses furrr + future for chunked parallelization of:
#   1. The bootstrap replicates loop inside pairwise_comparison()
#   2. The group-pair loop inside bootstrap_fava()
#
# Changes from the original are marked with ### PARALLEL ###
#
# Usage:
#   library(future)
#   plan(multisession, workers = availableCores())   # call once before bootstrap_fava()
#   result <- bootstrap_fava(...)
#   plan(sequential)                                 # reset when done

### PARALLEL ### ---------------------------------------------------------------
library(furrr)
library(future)
# Recommended chunk size: aim for ~10 chunks per worker.
# e.g. 4 workers, 1000 reps → chunks of 25 (40 chunks total) is fine;
# chunks of 100 (10 chunks total) is also good and has lower overhead.
.default_chunk_size <- function(n_replicates) {
  n_workers <- max(1L, future::nbrOfWorkers())
  max(1L, ceiling(n_replicates / (n_workers * 10L)))
}
### PARALLEL ### ---------------------------------------------------------------


# ── pairwise_comparison ────────────────────────────────────────────────────────

pairwise_comparison_parallel <- function(group_pair,
                                         relab_clean,
                                         n_replicates,
                                         groups,
                                         K,
                                         S,
                                         w,
                                         normalized,
                                         alternative,
                                         ### PARALLEL ### new arg with sensible default
                                         chunk_size = .default_chunk_size(n_replicates)) {
  
  . <- NULL   # R CMD CHECK appeasement
  
  if (length(group_pair) != 2) {
    stop(paste0("There must be exactly 2 groups. There are ",
                length(groups), " groups in the provided relab_pair matrix."))
  }
  
  # Split into groups ──────────────────────────────────────────────────────────
  A      <- relab_clean[groups == group_pair[[1]], ]
  B      <- relab_clean[groups == group_pair[[2]], ]
  pooled <- rbind(A, B)
  m <- nrow(A);  n <- nrow(B);  N <- m + n
  
  if (!is.null(w)) {
    wA      <- w[groups == group_pair[[1]]]
    wB      <- w[groups == group_pair[[2]]]
    wPooled <- c(wA, wB)
  } else {
    wPooled <- rep(1 / N, N)
    wA      <- rep(1 / m, m)
    wB      <- rep(1 / n, n)
  }
  
  S_eff <- if (is.null(S)) diag(K) else S
  
  # ── OBSERVED difference (unchanged) ─────────────────────────────────────────
  observed_difference <-
    fava_fast(relab_matrix = A, K = K, S = S_eff, normalized = normalized, w = wA) -
    fava_fast(relab_matrix = B, K = K, S = S_eff, normalized = normalized, w = wB)
  
  # ── BOOTSTRAP replicates — chunked parallel ──────────────────────────────────
  #
  # Strategy: split the 1:n_replicates index into chunks of `chunk_size`.
  # Each future worker runs a whole chunk inside a single closure, avoiding
  # the per-replicate future-dispatch overhead.
  #
  ### PARALLEL ###
  chunk_indices <- split(
    seq_len(n_replicates),
    ceiling(seq_len(n_replicates) / chunk_size)
  )
  
  # Everything the workers need must be captured explicitly so furrr can
  # serialize it. We snapshot the objects here.
  .pooled  <- pooled
  .wPooled <- wPooled
  .K       <- K
  .S_eff   <- S_eff
  .norm    <- normalized
  .m       <- m
  .n       <- n
  .N       <- N
  
  bootstrap_diffs <- furrr::future_map(
    chunk_indices,
    function(chunk) {
      # Each element of `chunk` is one replicate index (unused beyond length).
      vapply(chunk, function(i) {
        a_samp <- sample.int(.N, .m, replace = TRUE)
        b_samp <- sample.int(.N, .n, replace = TRUE)
        
        fava_fast(relab_matrix = .pooled[a_samp, ], K = .K, S = .S_eff,
                  normalized = .norm,
                  w = .wPooled[a_samp] / sum(.wPooled[a_samp])) -
          fava_fast(relab_matrix = .pooled[b_samp, ], K = .K, S = .S_eff,
                    normalized = .norm,
                    w = .wPooled[b_samp] / sum(.wPooled[b_samp]))
      }, numeric(1L))
    },
    .options = furrr::furrr_options(seed = TRUE)   # L'Ecuyer-CMRG RNG per worker
  ) |> unlist(use.names = FALSE)
  ### PARALLEL ###
  
  # ── P-value ─────────────────────────────────────────────────────────────────
  p_val <- switch(alternative,
                  greater   = mean(bootstrap_diffs >= observed_difference),
                  less      = mean(bootstrap_diffs <= observed_difference),
                  two.sided = mean(abs(bootstrap_diffs) >= abs(observed_difference)),
                  stop("Valid options for alternative are 'greater', 'less', and 'two.sided'.")
  )
  
  diff_label <- paste0(group_pair[[1]], " - ", group_pair[[2]])
  
  return(list(
    comparison            = diff_label,
    P_value               = p_val,
    observed_difference   = observed_difference,
    bootstrap_difference  = bootstrap_diffs
  ))
}


# ── bootstrap_fava ─────────────────────────────────────────────────────────────

bootstrap_fava <- function(relab_matrix,
                           n_replicates = 1000,
                           group,
                           K           = NULL,
                           S           = NULL,
                           w           = NULL,
                           time        = NULL,
                           normalized  = FALSE,
                           seed        = NULL,
                           alternative = "two.sided",
                           ### PARALLEL ### new arg; NULL → auto-chosen per pairwise call
                           chunk_size  = NULL) {
  
  P_value <- P_value_numeric <- Comparison <- Difference <- combn <- . <- NULL
  
  relab_matrix <- as.data.frame(relab_matrix)
  
  if (normalized && any(!sapply(list(time, w, S), is.null))) {
    stop("FAVA can be either normalized or weighted, but not both.")
  }
  if (!is.null(time) && !is.null(w)) {
    stop("Please specify either time or w, but not both.")
  }
  
  # Seeds: set globally for the observed stats; furrr handles workers separately.
  if (!is.null(seed)) set.seed(seed)
  
  # Coerce grouping columns to character
  if (!is.null(group)) {
    if (any(sapply(relab_matrix[, group], is.numeric))) {
      num_grps <- if (length(group) > 1) group[sapply(relab_matrix[, group], is.numeric)] else group
      relab_matrix[, num_grps] <- sapply(
        relab_matrix[num_grps],
        function(col) paste0("group_", col)
      )
    }
    relab_matrix[, group] <- sapply(relab_matrix[, group], as.character)
  }
  
  process_out <- process_relab(relab_matrix = relab_matrix, K = K, S = S,
                               w = w, time = time, group = group)
  K                  <- process_out$K
  S                  <- process_out$S
  w                  <- process_out$w
  time               <- process_out$time
  group              <- process_out$group
  multiple_groups    <- process_out$multiple_groups
  relab_check_out    <- process_out$relab_matrix_clean
  relab_clean        <- relab_check_out$relab_matrix
  groups             <- relab_check_out$group
  
  if (length(unique(groups)) < 2) {
    stop(paste0("bootstrap_fava must be provided with multiple groups to compare. ",
                "The grouping column '", group, "' contains only: '",
                unique(groups), "'"))
  }
  
  # Resolve chunk_size once so it is consistent across all pair calls
  ### PARALLEL ###
  .chunk_size <- if (is.null(chunk_size)) .default_chunk_size(n_replicates) else chunk_size
  
  # ── Two-group fast path ──────────────────────────────────────────────────────
  if (length(unique(groups)) == 2) {
    
    bootstrap_list <- pairwise_comparison(
      group_pair  = unique(groups),
      relab_clean = relab_clean,
      n_replicates = n_replicates,
      groups      = groups, K = K, S = S, w = w,
      normalized  = normalized, alternative = alternative,
      chunk_size  = .chunk_size          ### PARALLEL ###
    )
    
    p_values <- data.frame(
      Comparison = bootstrap_list$comparison,
      P_value    = bootstrap_list$P_value
    ) |>
      dplyr::mutate(
        P_value_numeric = as.numeric(P_value),
        P_value = ifelse(P_value_numeric == 0,
                         paste0("<", 1 / n_replicates),
                         P_value_numeric)
      )
    
    observed_difference  <- data.frame(Comparison = bootstrap_list$comparison,
                                       Difference = bootstrap_list$observed_difference)
    bootstrap_difference <- data.frame(Comparison = bootstrap_list$comparison,
                                       Difference = bootstrap_list$bootstrap_difference)
    
    bootstrap_plot <- ggplot2::ggplot(
      data    = bootstrap_difference,
      mapping = ggplot2::aes(x = Comparison, y = Difference)
    ) +
      ggplot2::geom_violin(fill = "grey", color = NA, alpha = 0.6) +
      ggplot2::geom_boxplot(alpha = 0, width = 0.3) +
      ggplot2::geom_jitter(alpha = 0.3, width = 0.05, size = 2) +
      ggplot2::theme_bw() +
      ggplot2::ylab("Difference in FAVA") +
      ggplot2::geom_point(data = observed_difference, color = "red", size = 5)
    
    return(list(P_values                  = p_values,
                bootstrap_distribution_plot = bootstrap_plot,
                observed_difference       = observed_difference,
                bootstrap_difference      = bootstrap_difference))
    
  } else {
    
    # ── Multi-group path — pairs run in parallel ─────────────────────────────
    group_pairs <- t(combn(unique(groups), 2))
    
    ### PARALLEL ###
    # Run each pairwise comparison as a separate future.
    # Each future itself spawns chunked sub-futures for its replicates, so
    # the two levels of parallelism are composed automatically by future.
    #
    # If the number of pairs is small (e.g. 3 pairs, 4 cores), parallelising
    # at the pair level is enough; if there are many pairs it gives a second
    # dimension of concurrency on top of the within-pair chunking.
    bootstrap_list <- furrr::future_map(
      seq_len(nrow(group_pairs)),
      function(pair_i) {
        pairwise_comparison(
          group_pair   = group_pairs[pair_i, ],
          relab_clean  = relab_clean,
          n_replicates = n_replicates,
          groups       = groups, K = K, S = S, w = w,
          normalized   = normalized, alternative = alternative,
          chunk_size   = .chunk_size
        )
      },
      .options = furrr::furrr_options(seed = TRUE)
    )
    ### PARALLEL ###
    
    # ── Assemble outputs (identical to original) ─────────────────────────────
    p_values <- lapply(bootstrap_list,
                       function(pair) c(pair$comparison, pair$P_value)) |>
      do.call(rbind, x = _) |>
      data.frame() |>
      `colnames<-`(c("Comparison", "P_value")) |>
      dplyr::mutate(
        P_value_numeric = as.numeric(P_value),
        P_value = ifelse(P_value_numeric == 0,
                         paste0("<", 1 / n_replicates),
                         P_value_numeric)
      )
    
    observed_difference <- lapply(
      bootstrap_list,
      function(lst) c(lst$comparison, lst$observed_difference)
    ) |>
      do.call(rbind, x = _) |>
      data.frame() |>
      `colnames<-`(c("Comparison", "Difference")) |>
      dplyr::mutate(Difference = as.numeric(Difference))
    
    observed_difference$Comparison <- stringr::str_replace_all(
      observed_difference$Comparison, " - ", " -\n"
    )
    
    bootstrap_difference <- lapply(bootstrap_list, function(lst) lst$bootstrap_difference) |>
      do.call(cbind, x = _) |>
      t() |>
      data.frame() |>
      dplyr::mutate(.before = 1, Comparison = observed_difference$Comparison) |>
      tidyr::pivot_longer(cols = -1, names_to = "rep", values_to = "Difference")
    
    bootstrap_difference$Comparison <- stringr::str_replace_all(
      bootstrap_difference$Comparison, "\\.\\.\\.|\\.\\.", " -\n"
    )
    
    bootstrap_plot <- ggplot2::ggplot(
      data    = bootstrap_difference,
      mapping = ggplot2::aes(x = Comparison, y = Difference)
    ) +
      ggplot2::geom_violin(fill = "grey", color = NA, alpha = 0.6) +
      ggplot2::geom_boxplot(alpha = 0, width = 0.3) +
      ggplot2::geom_jitter(alpha = 0.3, width = 0.05, size = 2) +
      ggplot2::theme_bw() +
      ggplot2::ylab("Difference in FAVA") +
      ggplot2::geom_point(data = observed_difference, color = "red", size = 5)
    
    return(list(P_values                    = p_values,
                bootstrap_distribution_plot = bootstrap_plot,
                observed_difference         = observed_difference,
                bootstrap_difference        = bootstrap_difference))
  }
}


# ── fava_fast (unchanged from original) ───────────────────────────────────────

fava_fast <- function(relab_matrix,
                      K          = NULL,
                      S          = NULL,
                      w          = NULL,
                      time       = NULL,
                      group      = NULL,
                      normalized = FALSE) {
  
  w_default <- multiple_groups <- relab_grouping_vars <- . <- NULL
  
  if (is.null(group)) {
    if (normalized) {
      fava_norm(relab_matrix = relab_matrix)
    } else {
      (gini_simpson_pooled_fast(relab_matrix, K, w, S) -
         gini_simpson_mean_fast(relab_matrix, K, w, S)) /
        gini_simpson_pooled_fast(relab_matrix, K, w, S)
    }
  } else {
    fava_list <- c()
    for (subgroup in unique(relab_matrix$group)) {
      include   <- relab_matrix$group == subgroup
      relab_sub <- relab_matrix[include, ]
      w_sub     <- if (w_default) w[names(w) == subgroup] else w[include]
      
      fava_list <- c(fava_list,
                     ifelse(normalized,
                            fava_norm(relab_matrix = relab_sub),
                            (gini_simpson_pooled_fast(relab_sub, K, w_sub, S) -
                               gini_simpson_mean_fast(relab_sub, K, w_sub, S)) /
                              gini_simpson_pooled_fast(relab_sub, K, w_sub, S)))
    }
    
    fava_df <- data.frame(unique(relab_matrix$group), fava_list)
    colnames(fava_df) <- c(group, "FAVA")
    
    if (multiple_groups) {
      fava_df <- dplyr::left_join(dplyr::distinct(relab_grouping_vars), fava_df)
    }
    return(fava_df)
  }
}
