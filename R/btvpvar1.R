#' tvpvarConnectedness: TVP-VAR(SV) + Connectedness + FEVD/IRF helpers
#'
#' A compact toolkit around \code{bvarsv} and \code{ConnectednessApproach}
#' for fitting TVP-VAR(SV), computing IRFs/FEVDs, and plotting results,
#' plus convenience helpers for connectedness matrices.
#'
#' @docType package
#' @name tvpvarConnectedness
NULL

# ------------------------------ Utilities -------------------------------------

#' Pick a training window length tau
#' @param Tn Number of observations
#' @param p  Lag order
#' @return Integer tau
#' @export
pick_tau <- function(Tn, p) {
  max(min(60, floor(Tn/3)), max(20, 5 * p))
}

#' (internal) Normalize a key: lower-case alnum only
#' @keywords internal
.key_norm <- function(x) tolower(gsub("[^[:alnum:]]+", "", x))

#' (internal) Closest matches via edit distance
#' @keywords internal
.closest_matches <- function(missing, pool, k = 5) {
  sapply(missing, function(x) {
    d <- utils::adist(x, pool, ignore.case = TRUE)
    paste(utils::head(pool[order(d)], k), collapse = ", ")
  }, USE.NAMES = TRUE)
}

#' (internal) Resolve selection (numeric positions or names) to positions
#' @keywords internal
.resolve_pos <- function(sel, names_vec, label) {
  keys <- .key_norm(names_vec)
  map  <- tapply(seq_along(keys), keys, FUN = function(v) v[1L])

  if (is.null(sel)) return(seq_along(names_vec))

  if (is.numeric(sel)) {
    bad <- sel[sel < 1 | sel > length(names_vec)]
    if (length(bad)) stop(label, " positions out of range: ", paste(bad, collapse = ", "))
    return(as.integer(sel))
  }

  if (is.character(sel)) {
    wanted <- .key_norm(sel)
    idx    <- unname(map[wanted])
    miss   <- is.na(idx)
    if (any(miss)) {
      sugg <- .closest_matches(sel[miss], names_vec, k = 5)
      stop(
        label, " not found: ", paste(sel[miss], collapse = ", "),
        "\nClosest matches:\n",
        paste(paste0("  - ", names(sugg), " \u2192 ", sugg), collapse = "\n")
      )
    }
    return(as.integer(idx))
  }

  stop(label, " must be numeric indices or character names.")
}

# ------------------------- TVP-VAR(SV) estimation -----------------------------

#' Fit Primiceri-style TVP-VAR with Stochastic Volatility
#'
#' Thin wrapper around \code{bvarsv::bvar.sv.tvp}. Stores column names in
#' \code{attr(fit, "Y_names")} for downstream helpers.
#'
#' @param Y Numeric matrix/data.frame (T x K)
#' @param p Lag order (default 2)
#' @param tau Training window (if NULL, uses \code{pick_tau(Tn,p)})
#' @param nrep,nburn,thinfac,verbose_every MCMC controls passed to backend
#' @return An object from \code{bvarsv::bvar.sv.tvp} with attribute \code{Y_names}
#' @export
obtvpvar <- function(Y, p = 2, tau = NULL,
                       nrep = 20000, nburn = 5000, thinfac = 10,
                       verbose_every = 10000) {
  stopifnot(is.matrix(Y) || is.data.frame(Y))
  Y <- as.matrix(Y)
  if (!is.numeric(Y)) stop("Y must be numeric.")
  Tn <- nrow(Y); K <- ncol(Y)
  if (K < 2) stop("Need >= 2 variables.")
  if (is.null(tau)) tau <- pick_tau(Tn, p)
  if (tau + p + 5 >= Tn) stop("Training window 'tau' too large.")
  if (is.null(colnames(Y))) colnames(Y) <- paste0("y", seq_len(K))

  set.seed(5813)
  fit <- bvarsv::bvar.sv.tvp(
    Y, p = p, tau = tau, save.parameters = TRUE,
    nrep = nrep, nburn = nburn, thinfac = thinfac, itprint = verbose_every
  )
  attr(fit, "Y_names") <- colnames(Y)
  fit
}

# ------------------------------ IRFs ------------------------------------------

#' Tidy IRFs (median & 90% bands) at a given time index
#' @param fit Model from \code{fit_tvpvar()}
#' @param nhor Horizon length
#' @param t_index Time index (default: last)
#' @param scenario See \code{bvarsv::impulse.responses}
#' @return tibble with columns: response, impulse, h, q05, q50, q95
#' @export
obtvpvar_irf <- function(fit, nhor = 20, t_index = NULL, scenario = 3) {
  vars <- attr(fit, "Y_names"); K <- length(vars)
  if (is.null(t_index)) t_index <- dim(fit$H.postmean)[3]
  out <- vector("list", K * K); idx <- 1L

  for (resp in seq_len(K)) {
    for (imp in seq_len(K)) {
      irf <- bvarsv::impulse.responses(
        fit, impulse.variable = imp, response.variable = resp,
        t = t_index, nhor = nhor, scenario = scenario, draw.plot = FALSE
      )$irf
      h  <- seq_len(ncol(irf))
      qs <- apply(irf, 2, stats::quantile, probs = c(0.05, 0.5, 0.95), na.rm = TRUE)
      out[[idx]] <- tibble::tibble(
        response = vars[resp], impulse = vars[imp],
        h = h, q05 = qs[1, ], q50 = qs[2, ], q95 = qs[3, ]
      )
      idx <- idx + 1L
    }
  }
  dplyr::bind_rows(out)
}

#' Tidy IRFs for selected impulses/responses
#' @inheritParams irfs_tidy
#' @param impulses Character vector or positions (rows)
#' @param responses Character vector or positions (cols)
#' @return tibble
#' @export
obtvpvar_irfchoose <- function(fit, impulses = NULL, responses = NULL,
                             nhor = 20, t_index = NULL, scenario = 3) {
  vars <- attr(fit, "Y_names"); K <- length(vars)
  if (is.null(t_index)) t_index <- dim(fit$H.postmean)[3]
  imp_pos <- .resolve_pos(impulses,  vars, "Impulse variables")
  res_pos <- .resolve_pos(responses, vars, "Response variables")

  out <- vector("list", length(imp_pos) * length(res_pos)); idx <- 1L
  for (i in imp_pos) {
    for (r in res_pos) {
      obj <- bvarsv::impulse.responses(
        fit, impulse.variable = i, response.variable = r,
        t = t_index, nhor = nhor, scenario = scenario, draw.plot = FALSE
      )
      irf <- obj$irf
      qs  <- apply(irf, 2, stats::quantile, probs = c(0.05, 0.5, 0.95), na.rm = TRUE)
      out[[idx]] <- tibble::tibble(
        impulse  = vars[i],
        response = vars[r],
        h   = seq_len(ncol(irf)),
        q05 = qs[1, ], q50 = qs[2, ], q95 = qs[3, ]
      )
      idx <- idx + 1L
    }
  }
  dplyr::bind_rows(out)
}

# ------------------------------ FEVD ------------------------------------------

#' FEVD at time t and horizon H (median & 90% bands)
#' @param fit Model from \code{fit_tvpvar()}
#' @param H Horizon (>=1)
#' @param t_index Time index (default: last)
#' @param scenario See \code{bvarsv::impulse.responses}
#' @return tibble with shares (percent) per response/shock
#' @export
obtvpvar_fevd<- function(fit, H = 20, t_index = NULL, scenario = 3) {
  vars <- attr(fit, "Y_names"); K <- length(vars)
  if (is.null(t_index)) t_index <- dim(fit$H.postmean)[3]

  irf_draws <- vector("list", K)
  for (resp in seq_len(K)) {
    impulse_list <- vector("list", K)
    for (imp in seq_len(K)) {
      obj <- bvarsv::impulse.responses(
        fit, impulse.variable = imp, response.variable = resp,
        t = t_index, nhor = max(1, H - 1), scenario = scenario, draw.plot = FALSE
      )
      draws_full <- if (H == 1) {
        matrix(obj$contemporaneous, ncol = 1)
      } else {
        cbind(obj$contemporaneous, obj$irf[, 1:(H - 1), drop = FALSE])
      }
      impulse_list[[imp]] <- draws_full
    }
    irf_draws[[resp]] <- impulse_list
  }

  rows <- list()
  for (resp in seq_len(K)) {
    numerators <- lapply(irf_draws[[resp]], function(M) rowSums(M^2, na.rm = TRUE))
    numerators_mat <- do.call(cbind, numerators)
    denom <- rowSums(numerators_mat, na.rm = TRUE)
    denom[denom <= .Machine$double.eps] <- NA_real_
    fevd_draws <- numerators_mat / denom
    for (imp in seq_len(K)) {
      qs <- apply(fevd_draws[, imp, drop = FALSE], 2, stats::quantile,
                  probs = c(0.05, 0.5, 0.95), na.rm = TRUE)
      rows[[length(rows) + 1L]] <- tibble::tibble(
        response = vars[resp], shock = vars[imp], H = H,
        fevd_p05 = qs[1], fevd_p50 = qs[2], fevd_p95 = qs[3]
      )
    }
  }
  dplyr::bind_rows(rows) |>
    dplyr::mutate(fevd_pct = 100 * fevd_p50)
}

#' Time-varying FEVD for selected responses (percent)
#' @param responses Character or positions of responses to trace
#' @param H Horizon
#' @param t_start,t_end Time window (indices)
#' @return tibble with columns: t_index,response,shock,H,fevd_p05,fevd_p50,fevd_p95,fevd_pct
#' @export
obtvpvarfevdtm <- function(fit, responses, H = 12,
                                   t_start = 1, t_end = NULL, scenario = 3) {
  vars <- attr(fit, "Y_names"); K <- length(vars)
  res_pos <- .resolve_pos(responses, vars, "Response variables")

  Tdim <- dim(fit$H.postmean)[3]
  if (is.null(t_end)) t_end <- Tdim
  t_idx <- seq.int(max(1, t_start), min(Tdim, t_end))
  if (!length(t_idx)) stop("No valid time indices in [t_start, t_end].")

  rows <- vector("list", length(res_pos) * length(t_idx) * K); j <- 1L

  for (r in res_pos) {
    for (tt in t_idx) {
      irf_draws <- vector("list", K)
      for (imp in seq_len(K)) {
        obj <- bvarsv::impulse.responses(
          fit, impulse.variable = imp, response.variable = r,
          t = tt, nhor = max(1, H - 1), scenario = scenario, draw.plot = FALSE
        )
        draws_full <- if (H == 1) {
          matrix(obj$contemporaneous, ncol = 1)
        } else {
          cbind(obj$contemporaneous, obj$irf[, 1:(H - 1), drop = FALSE])
        }
        irf_draws[[imp]] <- draws_full
      }
      numerators_mat <- do.call(cbind, lapply(irf_draws, function(M) rowSums(M^2, na.rm = TRUE)))
      denom <- rowSums(numerators_mat, na.rm = TRUE)
      denom[denom <= .Machine$double.eps] <- NA_real_
      shares <- numerators_mat / denom  # draws x K

      for (imp in seq_len(K)) {
        qs <- stats::quantile(shares[, imp], probs = c(0.05, 0.5, 0.95), na.rm = TRUE)
        rows[[j]] <- tibble::tibble(
          t_index = tt, response = vars[r], shock = vars[imp],
          H = H, fevd_p05 = qs[[1]], fevd_p50 = qs[[2]], fevd_p95 = qs[[3]]
        )
        j <- j + 1L
      }
    }
  }
  dplyr::bind_rows(rows) |>
    dplyr::mutate(fevd_pct = pmax(0, pmin(100, 100 * fevd_p50)))
}

# ------------------------------ Plot helpers ----------------------------------

#' Plot IRFs grid (responses x impulses)
#' @param irf_df Output of \code{irfs_tidy()} or \code{irfs_tidy_select()}
#' @param responses,impulses Optional filters
#' @export
obtvpvarplot_irfs <- function(irf_df, responses = NULL, impulses = NULL) {
  dd <- irf_df
  if (!is.null(responses)) dd <- dplyr::filter(dd, .data$response %in% responses)
  if (!is.null(impulses))  dd <- dplyr::filter(dd, .data$impulse  %in% impulses)

  ggplot2::ggplot(dd, ggplot2::aes(.data$h, .data$q50)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$q05, ymax = .data$q95), alpha = 0.2) +
    ggplot2::geom_line(linewidth = 0.7) +
    ggplot2::facet_grid(response ~ impulse, scales = "free_y") +
    ggplot2::labs(x = "Horizon", y = "Response", title = "TVP-VAR IRFs (median & 90% bands)") +
    ggplot2::theme_minimal(base_size = 12)
}

#' Plot IRFs grid (impulses x responses), optional free y-scale
#' @param irf_df Tidy IRF tibble
#' @param free_y Logical
#' @export
plot_irfs_grid_selected <- function(irf_df, free_y = TRUE) {
  ggplot2::ggplot(irf_df, ggplot2::aes(.data$h, .data$q50)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$q05, ymax = .data$q95), alpha = 0.2) +
    ggplot2::geom_line(linewidth = 0.7) +
    ggplot2::facet_grid(impulse ~ response, scales = if (free_y) "free_y" else "fixed") +
    ggplot2::labs(x = "Horizon", y = "Response",
                  title = "TVP-VAR IRFs (median & 90% bands)") +
    ggplot2::theme_minimal(base_size = 12)
}

#' FEVD stacked bar (paper-style) for a single t & H
#' @param fevd_df Output of \code{fevd_at_t()}
#' @param label_size Numeric text size
#' @export
obtvpvarplot_fevd<- function(fevd_df, label_size = 2) {
  df <- dplyr::select(fevd_df, .data$response, .data$shock, .data$fevd_pct)
  df <- dplyr::mutate(df, fevd_pct = pmax(0, pmin(100, .data$fevd_pct)))

  ggplot2::ggplot(df, ggplot2::aes(.data$response, .data$fevd_pct, fill = .data$shock)) +
    ggplot2::geom_col(position = "stack", width = 0.8) +
    ggplot2::geom_text(ggplot2::aes(label = scales::number(.data$fevd_pct, accuracy = 0.1)),
                       position = ggplot2::position_stack(vjust = 0.5),
                       size = label_size, color = "black") +
    ggplot2::labs(x = NULL, y = "FEVD (share, %)", title = "FEVD at chosen time & horizon") +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(legend.position = "bottom")
}

#' Time-varying FEVD area plots (one plot per response)
#' @param fevd_time_df Output of \code{fevd_overtime_selected()}
#' @return A named list of ggplot objects
#' @export
obtvpvarplotfevdtm <- function(fevd_time_df) {
  responses <- unique(fevd_time_df$response)
  purrr::map(stats::setNames(responses, responses), function(rsp) {
    dd <- dplyr::filter(fevd_time_df, .data$response == rsp)
    Hval <- if ("H" %in% names(dd)) unique(dd$H) else NA
    ggplot2::ggplot(dd, ggplot2::aes(x = .data$t_index, y = .data$fevd_pct, fill = .data$shock)) +
      ggplot2::geom_area(position = "stack", alpha = 0.9) +
      ggplot2::labs(
        x = "Time index", y = "FEVD share (%)",
        title = paste0("Time-varying FEVD (H=", Hval, ") for ", rsp)
      ) +
      ggplot2::scale_y_continuous(limits = c(0, 100)) +
      ggplot2::theme_minimal(base_size = 12) +
      ggplot2::theme(legend.position = "bottom")
  })
}

# ----------------------- Connectedness (TVP-VAR engine) -----------------------

#' Run Connectedness with TVP-VAR engine
#'
#' Convenience wrapper over \code{ConnectednessApproach::ConnectednessApproach}
#' using the "TVP-VAR" model and time-domain connectedness. Returns the DCA
#' object plus common plots.
#'
#' @param X matrix/data.frame/zoo (T x N). If not zoo, a simple index is used.
#' @param p VAR lags, @param H forecast horizon
#' @param kappa length-2 numeric for TVP-VAR forgetting factors
#' @param corrected_tci logical, use bias-corrected TCI
#' @return list with \code{dca} and several ggplot objects
#' @export
connectedness <- function(X, p = 1, H = 10, kappa = c(0.99, 0.99),
                                 corrected_tci = TRUE) {
  if (!zoo::is.zoo(X)) {
    stopifnot(is.matrix(X) || is.data.frame(X))
    X <- zoo::zoo(as.matrix(X), order.by = seq_len(nrow(X)))
  }
  dca <- ConnectednessApproach::ConnectednessApproach(
    X, nlag = p, nfore = H, window.size = nrow(X),
    model = "TVP-VAR", connectedness = "Time", corrected = corrected_tci,
    VAR_config = list(TVPVAR = list(kappa1 = kappa[1], kappa2 = kappa[2], prior = "BayesPrior")),
    Connectedness_config = list(TimeConnectedness = list(generalized = TRUE))
  )
  list(
    dca     = dca,
    p_tci   = ConnectednessApproach::PlotTCI(dca),
    p_to    = ConnectednessApproach::PlotTO(dca),
    p_from  = ConnectednessApproach::PlotFROM(dca),
    p_net   = ConnectednessApproach::PlotNET(dca),
    p_netwk = ConnectednessApproach::PlotNetwork(dca)
  )
}

# -------------------------- Connectedness helpers -----------------------------

#' (internal) Extract TO/FROM matrix at a time index
#' @param dca Connectedness object
#' @param type "TO" or "FROM"
#' @param t_index Optional time index (default: last)
#' @keywords internal
.connected_get_matrix <- function(dca, type = c("TO", "FROM"), t_index = NULL) {
  type <- match.arg(type)
  M <- switch(type, "TO" = dca$TO, "FROM" = dca$FROM)
  if (is.null(M)) stop(sprintf("dca$%s is NULL; estimate time-domain connectedness first.", type))
  A <- if (length(dim(M)) == 3L) {
    if (is.null(t_index)) t_index <- dim(M)[3]
    M[, , t_index, drop = TRUE]
  } else {
    as.matrix(M)
  }
  diag(A) <- 0
  A
}

#' (internal) Convert weighted adjacency matrix to edges/nodes data
#' @param M numeric square matrix
#' @param min_edge optional threshold
#' @param top_n optional keep top-N edges by weight
#' @return list(edges = tibble, nodes = tibble)
#' @keywords internal
.connected_to_graph_df <- function(M, min_edge = 0, top_n = NULL) {
  tbl <- as.data.frame(as.table(M), stringsAsFactors = FALSE)
  names(tbl) <- c("from", "to", "weight")
  tbl$from <- as.character(tbl$from); tbl$to <- as.character(tbl$to)

  edges <- dplyr::filter(tbl, .data$from != .data$to, is.finite(.data$weight), !is.na(.data$weight), .data$weight > 0)
  if (!is.null(min_edge)) edges <- dplyr::filter(edges, .data$weight >= min_edge)
  if (!is.null(top_n) && nrow(edges) > top_n) edges <- dplyr::slice_max(edges, .data$weight, n = top_n)
  if (nrow(edges) == 0) stop("No edges after thresholds.")

  vars <- sort(unique(c(edges$from, edges$to)))
  to_sum_v   <- stats::setNames(rowSums(M, na.rm = TRUE), rownames(M))
  from_sum_v <- stats::setNames(colSums(M, na.rm = TRUE), colnames(M))
  align <- function(v) { out <- unname(v[vars]); out[is.na(out)] <- 0; out }

  nodes <- tibble::tibble(
    name  = vars,
    to    = align(to_sum_v),
    from  = align(from_sum_v),
    total = to + from
  )
  list(edges = edges, nodes = nodes)
}

#' (internal) Get pairwise N x N matrix at time t from DCA
#' @param dca Connectedness object
#' @param t_index Optional time index (default: last)
#' @return numeric matrix (diagonal zeroed)
#' @keywords internal
.connected_get_pairwise <- function(dca, t_index = NULL) {
  M3 <- if (!is.null(dca$CT)) dca$CT else dca$TABLE
  if (is.null(M3)) stop("Could not find a pairwise N×N×T array in `dca` (tried $CT, $TABLE).")
  if (length(dim(M3)) != 3L) stop("Pairwise table must be 3D (N×N×T).")
  if (is.null(t_index)) t_index <- dim(M3)[3]
  A <- M3[, , t_index, drop = TRUE]
  A[!is.finite(A)] <- 0
  diag(A) <- 0
  A
}
