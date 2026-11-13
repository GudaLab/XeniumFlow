# Cell-type annotation ---------------------------------------------------------

xs_annotation_progress <- function(progress, fraction, label) {
  if (is.function(progress)) progress(fraction, label)
  invisible(NULL)
}

xs_annotation_clusters <- function(obj) {
  md <- obj[[]]
  if (!"seurat_clusters" %in% names(md))
    stop("Run preprocessing and clustering before cluster-level annotation.")
  clusters <- as.character(md$seurat_clusters)
  if (anyNA(clusters) || any(!nzchar(clusters)))
    stop("Every cell must have a valid Seurat cluster label.")
  clusters
}

xs_apply_cluster_annotation <- function(obj, labels, method, diagnostics = NULL) {
  clusters <- xs_annotation_clusters(obj)
  label_names <- names(labels)
  labels <- as.character(labels)
  names(labels) <- label_names
  if (is.null(names(labels)) || anyNA(names(labels)) || any(!nzchar(names(labels))))
    stop("Cluster annotation labels must be a named vector.")
  if (anyDuplicated(names(labels)))
    stop("Each cluster may be labeled only once; duplicate cluster IDs were supplied.")
  missing <- setdiff(unique(clusters), names(labels))
  if (length(missing)) labels[missing] <- "Unassigned"
  assigned <- unname(labels[clusters])
  assigned[is.na(assigned) | !nzchar(assigned)] <- "Unassigned"
  obj$xs_cell_type <- factor(assigned, levels = unique(assigned))
  obj$xs_annotation_method <- rep(method, ncol(obj))
  obj@misc$xs_annotation_table <- diagnostics
  obj@misc$xs_annotation_method <- method
  obj@misc$xs_signature_scores <- NULL
  obj
}

xs_clear_generated_labels <- function(obj) {
  for (field in intersect(c("xs_cell_type", "xs_annotation_method", "xs_niche",
      "xs_pseudotime", "xs_pseudotime_raw", "xs_trajectory_reachable",
      "xs_trajectory_partition", "xs_trajectory_root"), names(obj[[]])))
    obj[[field]] <- NULL
  for (field in c("xs_annotation_table", "xs_annotation_method", "xs_signature_scores",
                  "xs_trajectory"))
    obj@misc[[field]] <- NULL
  obj
}

# References shared by the SpatioProfiler apps (DAVIS_SINGLER_REFERENCES, R/davis_common.R).
xs_singler_reference <- function(reference = "mouse_rnaseq") davis_singler_reference(reference)

xs_annotate_singler <- function(obj, reference = "mouse_rnaseq", progress = NULL) {
  clusters <- xs_annotation_clusters(obj)
  xs_annotation_progress(progress, 0.08, "Normalize query expression")
  query <- xs_get_data(xs_ensure_normalized(obj))
  xs_annotation_progress(progress, 0.20, "Load curated celldex reference")
  ref <- xs_singler_reference(reference)
  common <- intersect(rownames(query), rownames(ref))
  if (length(common) < 20L)
    stop("Fewer than 20 genes overlap the selected SingleR reference. Check the species and gene symbols.")
  xs_annotation_progress(
    progress, 0.35,
    paste("Match", format(length(common), big.mark = ","), "panel genes to the reference")
  )
  xs_annotation_progress(progress, 0.48, "Score Seurat clusters with SingleR")
  pred <- SingleR::SingleR(
    test = query[common, , drop = FALSE], ref = ref[common, ],
    labels = ref$label.main, clusters = clusters,
    assay.type.test = "logcounts", assay.type.ref = "logcounts",
    fine.tune = TRUE, prune = TRUE, num.threads = 1
  )
  xs_annotation_progress(progress, 0.86, "Prune low-confidence labels")
  raw <- as.character(pred$labels)
  pruned <- as.character(pred$pruned.labels)
  final <- pruned
  final[is.na(final) | !nzchar(final)] <- "Unassigned"
  names(final) <- rownames(pred)
  ncells <- table(clusters)
  details <- data.frame(
    cluster = rownames(pred),
    predicted_label = raw,
    pruned_label = pruned,
    assigned_label = unname(final[rownames(pred)]),
    delta_next = as.numeric(pred$delta.next),
    cells = as.integer(ncells[rownames(pred)]),
    shared_genes = length(common),
    reference = reference,
    method = "SingleR",
    stringsAsFactors = FALSE,
    row.names = NULL
  )
  xs_annotation_progress(progress, 0.96, "Publish SingleR labels")
  list(
    object = xs_apply_cluster_annotation(obj, final, "SingleR", details),
    table = details, method = "SingleR"
  )
}

xs_parse_manual_cluster_labels <- function(text) {
  lines <- trimws(strsplit(text %||% "", "\n", fixed = TRUE)[[1]])
  lines <- lines[nzchar(lines)]
  if (!length(lines)) stop("Enter at least one 'cluster: label' mapping.")
  parsed <- lapply(seq_along(lines), function(i) {
    line <- lines[i]
    pos <- regexpr(":", line, fixed = TRUE)
    if (pos < 1L) stop("Invalid manual mapping on line ", i, ": use 'cluster: label'.")
    cluster <- trimws(substr(line, 1L, pos - 1L))
    label <- trimws(substr(line, pos + 1L, nchar(line)))
    if (!nzchar(cluster) || !nzchar(label))
      stop("Invalid manual mapping on line ", i, ": both cluster and label are required.")
    c(cluster = cluster, label = label)
  })
  clusters <- vapply(parsed, `[[`, "", "cluster")
  if (anyDuplicated(clusters)) stop("Each cluster may be listed only once.")
  stats::setNames(vapply(parsed, `[[`, "", "label"), clusters)
}

xs_annotate_manual <- function(obj, text, progress = NULL) {
  clusters <- xs_annotation_clusters(obj)
  xs_annotation_progress(progress, 0.20, "Parse manual cluster labels")
  labels <- xs_parse_manual_cluster_labels(text)
  unknown <- setdiff(names(labels), unique(clusters))
  if (length(unknown))
    stop("Manual mappings contain unknown clusters: ", paste(unknown, collapse = ", "))
  full <- stats::setNames(rep("Unassigned", length(unique(clusters))), unique(clusters))
  full[names(labels)] <- labels
  xs_annotation_progress(progress, 0.75, "Assign labels to cells")
  ncells <- table(clusters)
  details <- data.frame(
    cluster = names(full), assigned_label = unname(full),
    cells = as.integer(ncells[names(full)]), method = "Manual",
    stringsAsFactors = FALSE, row.names = NULL
  )
  xs_annotation_progress(progress, 0.96, "Publish manual labels")
  list(object = xs_apply_cluster_annotation(obj, full, "Manual", details),
       table = details, method = "Manual")
}

xs_gpt_marker_lists <- function(markers, top_n = 10L) {
  if (length(top_n) != 1L || !is.finite(top_n) || top_n < 1 || top_n != floor(top_n))
    stop("The marker count must be a positive integer.")
  if (is.null(markers) || !nrow(markers) ||
      !all(c("cluster", "gene") %in% names(markers)))
    stop("GPTCelltype requires cluster marker results. Run marker analysis first or allow XeniumFlow to calculate them.")
  fc <- if ("avg_log2FC" %in% names(markers)) "avg_log2FC" else
    if ("avg_logFC" %in% names(markers)) "avg_logFC" else NULL
  z <- markers
  if (!is.null(fc)) z <- z[is.finite(z[[fc]]) & z[[fc]] > 0, , drop = FALSE]
  if (!nrow(z)) stop("No positive cluster markers are available for GPTCelltype.")
  if (!is.null(fc)) z <- z[order(as.character(z$cluster), -z[[fc]]), , drop = FALSE]
  lists <- lapply(split(z, as.character(z$cluster), drop = TRUE), function(d)
    head(unique(as.character(d$gene[!is.na(d$gene) & nzchar(d$gene)])), as.integer(top_n)))
  Filter(length, lists)
}

xs_openai_content <- function(response) {
  choices <- response$choices
  if (is.data.frame(choices) && "message.content" %in% names(choices))
    return(as.character(choices$message.content[[1]]))
  if (is.list(choices) && length(choices)) {
    first <- choices[[1]]
    if (is.list(first$message) && !is.null(first$message$content))
      return(as.character(first$message$content))
    if (!is.null(first$message.content)) return(as.character(first$message.content))
  }
  stop("The OpenAI response did not contain an annotation message.")
}

xs_parse_gpt_labels <- function(content, clusters) {
  if (length(content) != 1L || is.na(content) || !nzchar(trimws(content)))
    stop("GPTCelltype returned an empty or invalid annotation message.")
  clean <- trimws(gsub("^```(?:json)?|```$", "", trimws(content),
                       ignore.case = TRUE, perl = TRUE))
  parsed <- tryCatch(jsonlite::fromJSON(clean, simplifyVector = FALSE),
                     error = function(e) NULL)
  if (!is.null(parsed)) {
    if (!is.list(parsed) || !length(parsed) || is.null(names(parsed)) ||
        !all(vapply(parsed, function(x) is.character(x) && length(x) == 1L &&
          !is.na(x) && nzchar(trimws(x)), logical(1))))
      stop("GPTCelltype must return a JSON object with one non-empty text label per cluster.")
    labels <- vapply(parsed, trimws, "")
  } else {
    if (grepl("^[{\\[]", clean)) stop("GPTCelltype returned invalid JSON labels.")
    lines <- trimws(strsplit(clean, "\n", fixed = TRUE)[[1]])
    pairs <- lapply(lines, function(line) {
      hit <- regexec("^\\s*(?:cluster\\s*)?([^:=-]+)\\s*[:=-]\\s*(.+?)\\s*$",
                     line, ignore.case = TRUE, perl = TRUE)
      part <- regmatches(line, hit)[[1]]
      if (length(part) != 3L) return(NULL)
      stats::setNames(trimws(part[[3]]), trimws(part[[2]]))
    })
    if (!length(pairs) || any(vapply(pairs, is.null, logical(1))))
      stop("GPTCelltype returned invalid cluster label mappings.")
    labels <- unlist(pairs, use.names = TRUE)
  }
  names(labels) <- trimws(sub("^cluster\\s*", "", names(labels), ignore.case = TRUE))
  labels <- gsub('^["\' ]+|["\', ]+$', "", labels)
  if (anyDuplicated(names(labels))) stop("GPTCelltype returned duplicate cluster labels.")
  if (anyNA(labels) || anyNA(names(labels)) || any(!nzchar(names(labels))) || any(!nzchar(labels)))
    stop("GPTCelltype returned empty cluster labels.")
  if (length(setdiff(names(labels), clusters)))
    stop("GPTCelltype returned unexpected cluster IDs; no labels were applied.")
  missing <- setdiff(clusters, names(labels))
  if (length(missing))
    stop("GPTCelltype did not return labels for clusters: ", paste(missing, collapse = ", "),
         ". Review the model name and retry.")
  labels[clusters]
}

xs_openai_request <- function(model, messages, api_key, timeout = 90,
                              post = httr::POST) {
  if (!requireNamespace("httr", quietly = TRUE) || !requireNamespace("jsonlite", quietly = TRUE))
    stop("GPTCelltype annotation requires the CRAN packages 'httr' and 'jsonlite'.")
  if (length(timeout) != 1L || !is.finite(timeout) || timeout <= 0)
    stop("The API request timeout must be a positive number of seconds.")
  on.exit({ api_key <- NULL; response <- NULL }, add = TRUE)
  # Authentication errors can contain part of a credential. Do not forward
  # raw transport conditions or API error bodies into logs or downloads.
  response <- tryCatch(withCallingHandlers(
    post("https://api.openai.com/v1/chat/completions",
      httr::add_headers(Authorization = paste("Bearer", api_key)),
      httr::timeout(timeout),
      body = list(model = model, messages = messages, temperature = 0), encode = "json"),
    warning = function(w) invokeRestart("muffleWarning"),
    message = function(m) invokeRestart("muffleMessage")),
    error = function(e) stop("OpenAI request failed or timed out. Check internet access and retry; request details were withheld to protect your key.",
      call. = FALSE))
  status <- httr::status_code(response)
  if (status >= 400L) {
    detail <- switch(as.character(status),
      `400` = "Check the model name and request settings.",
      `401` = "The API key was rejected; enter a valid key and retry.",
      `403` = "The account does not have permission for this request.",
      `404` = "The selected model or endpoint is not available to this account.",
      `429` = "The request exceeded the account's quota or rate limit; check billing and retry later.",
      "The service could not complete the request; retry later.")
    stop(sprintf("OpenAI request failed (HTTP %d). %s", status, detail), call. = FALSE)
  }
  tryCatch(jsonlite::fromJSON(
    httr::content(response, as = "text", encoding = "UTF-8"), simplifyVector = FALSE),
    error = function(e) stop("OpenAI returned an unreadable response; no labels were applied.", call. = FALSE))
}

xs_annotate_gptcelltype <- function(obj, markers, api_key, tissue = "brain",
                                    species = "mouse", model = "gpt-4o-mini",
                                    top_n = 10L, progress = NULL,
                                    request = xs_openai_request) {
  if (!requireNamespace("httr", quietly = TRUE) ||
      !requireNamespace("jsonlite", quietly = TRUE))
    stop("GPTCelltype annotation requires the CRAN packages 'httr' and 'jsonlite'.")
  clusters <- sort(unique(xs_annotation_clusters(obj)))
  api_key <- trimws(api_key %||% "")
  if (!nzchar(api_key)) stop("Enter an OpenAI API key for GPTCelltype annotation.")
  if (!nzchar(trimws(model %||% "")) || grepl("[\r\n]", model))
    stop("Enter a valid OpenAI model name.")
  on.exit({ api_key <- NULL }, add = TRUE)
  xs_annotation_progress(progress, 0.18, "Prepare positive markers for each cluster")
  marker_lists <- xs_gpt_marker_lists(markers, top_n)
  missing_markers <- setdiff(clusters, names(marker_lists))
  if (length(missing_markers))
    stop("No positive markers were found for clusters: ", paste(missing_markers, collapse = ", "))
  marker_text <- paste(vapply(clusters, function(cluster)
    paste0(cluster, ": ", paste(marker_lists[[cluster]], collapse = ", ")),
    character(1)), collapse = "\n")
  prompt <- paste0(
    "Identify one concise cell type for each cluster of ", species, " ", tissue,
    " cells using the positive marker genes below. Return only a valid JSON object ",
    "whose keys are the exact cluster IDs and values are cell type names. Do not add ",
    "markdown, explanations, or extra keys.\n", marker_text
  )
  xs_annotation_progress(progress, 0.48, "Send marker names to the OpenAI API")
  response <- request(
    model = trimws(model),
    messages = list(
      list(role = "system", content = "You are a careful cell-type annotation assistant."),
      list(role = "user", content = prompt)
    ),
    api_key = api_key
  )
  xs_annotation_progress(progress, 0.82, "Validate GPTCelltype response")
  content <- xs_openai_content(response)
  if (any(grepl(api_key, content, fixed = TRUE)))
    stop("OpenAI returned an unsafe response; no labels were stored.", call. = FALSE)
  labels <- xs_parse_gpt_labels(content, clusters)
  ncells <- table(xs_annotation_clusters(obj))
  details <- data.frame(
    cluster = clusters, assigned_label = unname(labels[clusters]),
    cells = as.integer(ncells[clusters]),
    top_markers = vapply(clusters, function(x) paste(marker_lists[[x]], collapse = ", "),
                         character(1)),
    model = trimws(model), method = "GPTCelltype", stringsAsFactors = FALSE,
    row.names = NULL
  )
  xs_annotation_progress(progress, 0.96, "Publish GPTCelltype labels")
  list(object = xs_apply_cluster_annotation(obj, labels, "GPTCelltype", details),
       table = details, method = "GPTCelltype")
}
