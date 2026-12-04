# Calculates IRR between the labels in 2 csv files.
# For differences, prompts user to manually input whether the diff is equivalent or not.

# Note: this script was designed by Kat Ong and implemented with the help of Claude and R documentation

# Usage: Rscript irr.R file1.csv file2.csv


suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(tibble)
  library(stringr)
})

IRR_TARGET <- 0.85  # threshold for codes that meet IRR
IOU_AUTO_YES <- 0.80  # if overlap > this, automatic match
IOU_AUTO_NO <- 0.20  # if overlap <  this, automatic discrepancy
DECISIONS_CSV <- "irr_decisions.csv"
OUT_PREFIX <- "irr_results"
PROMPT_WIDTH <- 45


# check args / usage
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) {
  stop("Usage: Rscript irr.R file1.csv file2.csv")
}

f1 <- args[1]
f2 <- args[2]

# verify csv file type
is_csv_ext <- function(file_path) {
  tolower(tools::file_ext(file_path)) == "csv"
}
stopifnot(is_csv_ext(f1), is_csv_ext(f2), file.exists(f1), file.exists(f2))


# does a pass over a cell, removing markup and
# collecting all coded intervals [start, end] in the clean text
OPEN_RE <- "^\\[\\s*([A-Za-z][A-Za-z0-9_-]*)\\s*:\\s*"
TRIM_RE <- "[[:space:][:punct:]]"

parse_cell <- function(txt) {
  if (is.na(txt) || txt == "") {
    return(list(clean = "", segs = NULL, ok = TRUE))
  }
  chars <- strsplit(txt, "")[[1]]
  n <- length(chars)
  out <- character(n)
  k <- 0L  # ct clean chars
  st_code  <- character(0)  # stack
  st_start <- integer(0)
  st_raw   <- integer(0)
  segs <- list()
  i <- 1L
  
  while (i <= n) {
    ch <- chars[i]
    
    if (ch == "[") {
      rest <- paste(chars[i:min(n, i + 200L)], collapse = "")
      mm   <- regmatches(rest, regexec(OPEN_RE, rest))[[1]]
      
      if (length(mm) > 0) {
        st_code  <- c(st_code, tolower(mm[2]))
        st_start <- c(st_start, k + 1L)
        st_raw   <- c(st_raw, i)
        i <- i + nchar(mm[1])
        next
      }
    } else if (ch == "]" && length(st_code) > 0) {  # pop this interval
      s <- st_start[length(st_start)]
      e <- k
      code <- st_code[length(st_code)]
      st_code  <- st_code[-length(st_code)]
      st_start <- st_start[-length(st_start)]
      raw_s <- st_raw[length(st_raw)]
      st_raw <- st_raw[-length(st_raw)]
      
      # trim whitespace + punct
      while (s <= e && grepl(TRIM_RE, out[s])) s <- s + 1L
      while (e >= s && grepl(TRIM_RE, out[e])) e <- e - 1L
      if (e >= s) {
        segs[[length(segs) + 1]] <- tibble(
          code = code, start = s, end = e,
          text = paste(out[s:e], collapse = ""),
          raw_start = raw_s, raw_end = i
        )
      }
      i <- i + 1L
      next
    }
    
    k <- k + 1L
    out[k] <- ch
    i <- i + 1L
  }
  
  list(
    clean = paste(out[seq_len(k)], collapse = ""),
    segs  = if (length(segs)) bind_rows(segs) else NULL,
    ok    = length(st_code) == 0  # whether there are unbalanced brackets left
  )
}




# gets rid of ALL blank rows and columns
trim_block <- function(m, path) {
  m[is.na(m)] <- ""
  blank <- matrix(!nzchar(trimws(m)), nrow = nrow(m), ncol = ncol(m))  # nzchar() drops dims
  
  keep_cols <- which(colSums(!blank) > 0)
  if (length(keep_cols) < 1) stop(path, ": no data found.")
  
  row_blank <- rowSums(!blank[, keep_cols, drop = FALSE]) == 0
  if (row_blank[1]) stop(path, ": the first row (the header) is blank.")
  keep_rows <- which(!row_blank)
  if (length(keep_rows) < 2) stop(path, ": need a header row and at least one response row.")
  
  message(sprintf("%s: read %d rows x %d columns; kept %d responses x %d questions (removed %d blank row(s), %d blank column(s)).",
                  basename(path), nrow(m), ncol(m), length(keep_rows) - 1L, length(keep_cols),
                  nrow(m) - length(keep_rows), ncol(m) - length(keep_cols)))
  structure(m[keep_rows, keep_cols, drop = FALSE],
            orig_rows = keep_rows, orig_cols = keep_cols)  # spreadsheet positions
}




# maps 1 -> "A", 27 -> "AA" for getting cell coords
col_letter <- function(n) {
  s <- ""
  while (n > 0) { rem <- (n - 1) %% 26; s <- paste0(LETTERS[rem + 1], s); n <- (n - 1) %/% 26 }
  s
}



# runs parse_cell() on all cells in the file
# and constructs a table of intervals + a table of the clean text w/out markup
parse_file <- function(path) {
  raw <- read_csv(path, col_names = FALSE, col_types = cols(.default = col_character()),
                  na = character(), show_col_types = FALSE)
  m <- trim_block(as.matrix(raw), path)
  orig_rows <- attr(m, "orig_rows")
  orig_cols <- attr(m, "orig_cols")
  
  questions <- trimws(m[1, ])
  questions[!nzchar(questions)] <- paste0("Q", which(!nzchar(questions)))
  questions <- make.unique(questions)
  df <- as.data.frame(m[-1, , drop = FALSE], stringsAsFactors = FALSE)
  names(df) <- questions
  
  segs <- list(); cleans <- list()
  for (j in seq_along(df)) {
    for (r in seq_len(nrow(df))) {
      p <- parse_cell(df[[j]][r])
      cleans[[length(cleans) + 1]] <- tibble(
        question = questions[j], respondent = r, clean = p$clean, ok = p$ok,
        raw = df[[j]][r], cell = paste0(col_letter(orig_cols[j]), orig_rows[r + 1]))
      if (!is.null(p$segs)) {
        segs[[length(segs) + 1]] <- mutate(p$segs, question = questions[j], respondent = r)
      }
    }
  }
  list(
    questions = questions,
    nrow = nrow(df),
    segs = if (length(segs)) bind_rows(segs) else
      tibble(code = character(), start = integer(), end = integer(),
             text = character(), raw_start = integer(), raw_end = integer(),
             question = character(), respondent = integer()),
    cleans = bind_rows(cleans)
  )
}



p1 <- parse_file(f1)
p2 <- parse_file(f2)


# validity checks
if (length(p1$questions) != length(p2$questions) || p1$nrow != p2$nrow) {
  cat("file 1 dim:", length(p1$questions), ",", p1$nrow, "\n")
  cat("file 2 dim:", length(p2$questions), ",", p2$nrow, "\n")
  stop("The two files have different dimensions (columns or rows).")
}
if (!identical(p1$questions, p2$questions)) {
  warning("Header names differ between files; matching columns by position.")
  # remap file 2's question names onto file 1's by position
  map <- setNames(p1$questions, p2$questions)
  p2$segs$question   <- unname(map[p2$segs$question])
  p2$cleans$question <- unname(map[p2$cleans$question])
}
questions <- p1$questions

# are cells able to be compared?
cells <- inner_join(p1$cleans, p2$cleans, by = c("question", "respondent"),
                    suffix = c("_1", "_2")) %>%
  mutate(
    same_text = str_squish(clean_1) == str_squish(clean_2),
    reason = case_when(
      !ok_1 & !ok_2 ~ "unbalanced brackets in both files",
      !ok_1         ~ "unbalanced brackets in file 1",
      !ok_2         ~ "unbalanced brackets in file 2",
      !same_text    ~ "underlying response text differs between files",
      TRUE          ~ NA_character_
    )
  )

# if there are cells with mismatched brackets, we don't consider them
cells <- inner_join(p1$cleans, p2$cleans, by = c("question", "respondent"),
                    suffix = c("_1", "_2")) %>%
  mutate(
    same_text = str_squish(clean_1) == str_squish(clean_2),
    reason = case_when(
      !ok_1 & !ok_2 ~ "unbalanced brackets in both files",
      !ok_1         ~ "unbalanced brackets in file 1",
      !ok_2         ~ "unbalanced brackets in file 2",
      !same_text    ~ "underlying response text differs between files",
      TRUE          ~ NA_character_
    )
  )
skipped <- cells %>% filter(!is.na(reason)) %>% select(question, respondent, reason)
valid   <- cells %>% filter(is.na(reason))
valid_key <- paste(valid$question, valid$respondent, sep = "\r")

if (nrow(skipped) > 0) {
  message(nrow(skipped), " cell(s) skipped (see the skipped_cells csv).")
}

clean_lookup <- setNames(valid$clean_1, valid_key)

keep <- function(segs) segs[paste(segs$question, segs$respondent, sep = "\r") %in% valid_key, ]
s1 <- keep(p1$segs)
s2 <- keep(p2$segs)






# client decisions
decisions <- if (file.exists(DECISIONS_CSV)) {
  read_csv(DECISIONS_CSV, col_types = cols(.default = col_character()), show_col_types = FALSE)
} else {
  tibble(key = character(), decision = character())
}
dec_lookup <- setNames(decisions$decision, decisions$key)

stdin_con <- NULL




# SOME HELPERS

# takes prompt from readline or std::in and cats it
ask <- function(prompt) {
  if (interactive()) return(readline(prompt))
  if (is.null(stdin_con)) { stdin_con <<- file("stdin"); open(stdin_con) }
  cat(prompt)
  ans <- readLines(stdin_con, n = 1)
  if (length(ans) == 0) stop("No input available (stdin closed).")
  ans
}

# wrap text in >> <<
mark <- function(text, s, e) {
  paste0(substr(text, 1, s - 1), ">>", substr(text, s, e), "<<", substr(text, e + 1, nchar(text)))
}

# side-by-side cell display in console
side_by_side <- function(left, right, width) {
  l <- strwrap(left, width = width)
  r <- strwrap(right, width = width)
  n <- max(length(l), length(r))
  l <- c(l, rep("", n - length(l)))
  r <- c(r, rep("", n - length(r)))
  paste0(str_pad(l, width, side = "right"), " | ", r)
}






# prompts the client in the console to mark an interval as
# the same code (agreement) or not (discrepancy).
prompt_client <- function(q, r, code, a, b, iou, info) {
  key <- paste(q, r, code, a$start, a$end, b$start, b$end, sep = "|")
  if (key %in% names(dec_lookup)) return(dec_lookup[[key]] == "y")
  
  w <- PROMPT_WIDTH
  total_w <- 2 * w + 3
  left  <- mark(info$raw_1, a$raw_start, a$raw_end)
  right <- mark(info$raw_2, b$raw_start, b$raw_end)
  
  cat("\n", strrep("=", total_w), "\n", sep = "")
  cat(sprintf("Question: %s | Respondent #%d | Code: %s | Overlap (IoU): %.2f\n",
              q, r, toupper(code), iou))
  cat(sprintf("File 1 (%s): cell %s    File 2 (%s): cell %s\n",
              basename(f1), info$cell_1, basename(f2), info$cell_2))
  cat(strrep("-", total_w), "\n", sep = "")
  cat(str_pad(paste0("CODER 1 - cell ", info$cell_1), w, side = "right"), " | ",
      paste0("CODER 2 - cell ", info$cell_2), "\n", sep = "")
  cat(strrep("-", total_w), "\n", sep = "")
  cat(side_by_side(left, right, w), sep = "\n")
  cat(strrep("-", total_w), "\n", sep = "")
  cat("The code in question is marked >> <<\n")
  repeat {
    ans <- tolower(trimws(ask("Count as the same code? [y]es / [n]o / [q]uit and save: ")))
    if (ans %in% c("y", "n")) break
    if (ans == "q") stop("Quit by user. Decisions so far are saved; rerun to resume.")
    cat("Please enter y, n, or q.\n")
  }
  dec_lookup[[key]] <<- ans
  write_csv(tibble(key = names(dec_lookup), decision = unname(dec_lookup)), DECISIONS_CSV)
  ans == "y"
}





# takes in the code intervals from file 1 and file b and pairs them together
# one-to-one. returns the pairs, a list of leftover intervals from a, and
# a list of leftover intervals from b
pair_spans <- function(a, b) {
  if (nrow(a) == 0 || nrow(b) == 0) {
    return(list(pairs = NULL, un_a = seq_len(nrow(a)), un_b = seq_len(nrow(b))))
  }
  inter <- outer(seq_len(nrow(a)), seq_len(nrow(b)), function(i, j)
    pmax(0, pmin(a$end[i], b$end[j]) - pmax(a$start[i], b$start[j]) + 1))
  len_a <- a$end - a$start + 1
  len_b <- b$end - b$start + 1
  union <- outer(len_a, len_b, "+") - inter
  iou <- inter / union  # computes overlap / union
  
  cand <- which(iou >= IOU_AUTO_NO & iou > 0, arr.ind = TRUE)
  if (nrow(cand) > 0) cand <- cand[order(-iou[cand]), , drop = FALSE]
  
  used_a <- integer(0); used_b <- integer(0); pairs <- list()
  for (m in seq_len(nrow(cand))) {
    i <- cand[m, 1]; j <- cand[m, 2]
    if (i %in% used_a || j %in% used_b) next
    used_a <- c(used_a, i); used_b <- c(used_b, j)
    pairs[[length(pairs) + 1]] <- list(i = i, j = j, iou = iou[i, j])
  }
  list(pairs = pairs,
       un_a = setdiff(seq_len(nrow(a)), used_a),
       un_b = setdiff(seq_len(nrow(b)), used_b))
}





events <- list()



add_event <- function(q, r, code, kind, total, adj, strict, detail = "") {
  events[[length(events) + 1]] <<- tibble(
    question = q, respondent = r, code = code, kind = kind,
    total = total, score_adjudicated = adj, score_strict = strict, detail = detail)
}


keys <- bind_rows(s1, s2) %>%
  distinct(question, respondent, code) %>%
  mutate(question = factor(question, levels = questions)) %>%
  arrange(question, respondent, code) %>%
  mutate(question = as.character(question))

split1 <- split(s1, paste(s1$question, s1$respondent, s1$code, sep = "\r"))
split2 <- split(s2, paste(s2$question, s2$respondent, s2$code, sep = "\r"))




# MAIN LOOP
for (g in seq_len(nrow(keys))) {
  q <- keys$question[g]; r <- keys$respondent[g]; code <- keys$code[g]
  k <- paste(q, r, code, sep = "\r")
  a <- split1[[k]]; if (is.null(a)) a <- s1[0, ]
  b <- split2[[k]]; if (is.null(b)) b <- s2[0, ]
  info <- valid[match(paste(q, r, sep = "\r"), valid_key), ]
  
  res <- pair_spans(a, b)
  
  for (p in res$pairs) {
    ai <- a[p$i, ]; bj <- b[p$j, ]
    detail <- sprintf("c1 [%d-%d] '%s' | c2 [%d-%d] '%s' | IoU %.2f",
                      ai$start, ai$end, ai$text, bj$start, bj$end, bj$text, p$iou)
    if (ai$start == bj$start && ai$end == bj$end) {
      add_event(q, r, code, "exact", 2, 2, 2, detail)
    } else if (p$iou >= IOU_AUTO_YES) {
      add_event(q, r, code, "auto_overlap_agree", 2, 2, 0, detail)
    } else if (prompt_client(q, r, code, ai, bj, p$iou, info)) {
      add_event(q, r, code, "client_agree", 2, 2, 0, detail)
    } else {
      add_event(q, r, code, "client_disagree", 2, 0, 0, detail)  # 0/1 for each coder
    }
  }
  # unmatched spans: one discrepancy (0/1) each
  for (i in res$un_a) add_event(q, r, code, "unmatched_c1", 1, 0, 0,
                                sprintf("c1 [%d-%d] '%s'", a$start[i], a$end[i], a$text[i]))
  for (j in res$un_b) add_event(q, r, code, "unmatched_c2", 1, 0, 0,
                                sprintf("c2 [%d-%d] '%s'", b$start[j], b$end[j], b$text[j]))
}

events <- bind_rows(events)
if (nrow(events) == 0) stop("No codes found in the comparable cells.")




# compute IRR matrices
build_matrix <- function(events, score_col, value = c("pct", "total")) {
  value <- match.arg(value)
  ev <- events %>% mutate(score = .data[[score_col]])
  sm <- function(d) summarise(d, score = sum(score), total = sum(total), .groups = "drop")
  
  all <- bind_rows(
    ev %>% group_by(code, question) %>% sm(),
    ev %>% group_by(code) %>% sm() %>% mutate(question = "ALL"),
    ev %>% group_by(question) %>% sm() %>% mutate(code = "ALL"),
    ev %>% sm() %>% mutate(code = "ALL", question = "ALL")
  ) %>%
    mutate(pct = score / total,
           question = factor(question, levels = c(questions, "ALL")),
           code = factor(code, levels = c(sort(setdiff(unique(code), "ALL")), "ALL")))
  
  all %>%
    select(code, question, v = all_of(value)) %>%
    pivot_wider(names_from = question, values_from = v, names_sort = TRUE) %>%
    arrange(code) %>%
    mutate(code = toupper(as.character(code)))
}

m_adj    <- build_matrix(events, "score_adjudicated", "pct")
m_strict <- build_matrix(events, "score_strict", "pct")
m_counts <- build_matrix(events, "score_adjudicated", "total")




# output csvs
fmt_matrix <- function(m) {
  m %>% mutate(across(-code, ~ case_when(
    is.na(.x)         ~ "",
    .x < IRR_TARGET   ~ sprintf("%.1f%% *", .x * 100),
    TRUE              ~ sprintf("%.1f%%", .x * 100))))
}

summarise_long <- function(events) {
  sm <- function(d) summarise(d,
                              instances = sum(total),
                              agreement_adjudicated = sum(score_adjudicated) / sum(total),
                              agreement_strict = sum(score_strict) / sum(total),
                              .groups = "drop")
  bind_rows(
    events %>% group_by(code, question) %>% sm(),
    events %>% group_by(code) %>% sm() %>% mutate(question = "ALL"),
    events %>% group_by(question) %>% sm() %>% mutate(code = "ALL"),
    events %>% sm() %>% mutate(code = "ALL", question = "ALL")
  ) %>%
    mutate(question = factor(question, levels = c(questions, "ALL")),
           code = factor(code, levels = c(sort(setdiff(unique(code), "ALL")), "ALL"))) %>%
    arrange(code, question) %>%
    mutate(code = toupper(as.character(code)),
           question = as.character(question),
           below_target = agreement_adjudicated < IRR_TARGET)
}

out_files <- c(
  matrix_adjudicated = paste0(OUT_PREFIX, "_matrix_adjudicated.csv"),
  matrix_strict      = paste0(OUT_PREFIX, "_matrix_strict.csv"),
  instances          = paste0(OUT_PREFIX, "_instances.csv"),
  summary            = paste0(OUT_PREFIX, "_summary.csv"),
  event_log          = paste0(OUT_PREFIX, "_event_log.csv"),
  skipped_cells      = paste0(OUT_PREFIX, "_skipped_cells.csv")
)

write_csv(fmt_matrix(m_adj),    out_files[["matrix_adjudicated"]])
write_csv(fmt_matrix(m_strict), out_files[["matrix_strict"]])
write_csv(m_counts,             out_files[["instances"]], na = "")
write_csv(summarise_long(events), out_files[["summary"]])
write_csv(events,               out_files[["event_log"]])
write_csv(skipped,              out_files[["skipped_cells"]])




# print some results to console!
cat("\n=== Agreement by code (adjudicated) ===\n")
by_code <- events %>%
  group_by(code) %>%
  summarise(agreement = sum(score_adjudicated) / sum(total),
            strict = sum(score_strict) / sum(total),
            instances = sum(total), .groups = "drop") %>%
  mutate(code = toupper(code),
         below_target = ifelse(agreement < IRR_TARGET, "<-- below target", ""))
print(as.data.frame(by_code), row.names = FALSE, digits = 3)

cat("\nManually adjudicated pairs:", sum(events$kind %in% c("client_agree", "client_disagree")), "\n")
cat("Results written to:\n", paste0("  ", out_files, collapse = "\n"), "\n", sep = "")
