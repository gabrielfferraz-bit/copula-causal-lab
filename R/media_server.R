# media_server.R -- HTTP byte-range (RFC 7233) responses for the local lesson media.
# Shiny's static file server answers every Range request with "200 OK" and the whole file, so a <video> cannot seek (currentTime
# assignments are ignored until the file is fully buffered). app.R routes /media-stream/<file> through serve_media(); the files stay in
# www/media/ (single source of truth). Only the extensions listed in MEDIA_TYPES are served, and only plain file names (no sub-paths).

MEDIA_TYPES <- c(mp4 = "video/mp4", txt = "text/plain; charset=UTF-8")

# Interpret a Range header for a resource of `size` bytes.
# Returns NULL (no usable header: serve the whole file, as RFC 7233 allows), "unsatisfiable" (416), or c(start, end) as 0-based inclusive offsets.
parse_byte_range <- function(header, size) {
  if (is.null(header) || length(header) != 1 || !nzchar(header)) return(NULL)
  m <- regmatches(header, regexec("^bytes=([0-9]*)-([0-9]*)$", trimws(header)))[[1]]
  if (length(m) != 3 || (!nzchar(m[2]) && !nzchar(m[3]))) return(NULL)              # malformed, other unit, or multi-range: ignore the header
  if (!nzchar(m[2])) { n <- as.numeric(m[3]); return(if (n <= 0) "unsatisfiable" else c(max(0, size - n), size - 1)) }   # suffix range "-N"
  start <- as.numeric(m[2]); if (nzchar(m[3]) && as.numeric(m[3]) < start) return(NULL)                                   # last < first: invalid syntax, ignore
  if (start >= size) return("unsatisfiable")
  c(start, if (nzchar(m[3])) min(as.numeric(m[3]), size - 1) else size - 1)
}

serve_media <- function(req, root = file.path("www", "media")) {
  nm <- utils::URLdecode(sub("^/media-stream/", "", req$PATH_INFO)); ext <- tolower(tools::file_ext(nm)); f <- file.path(root, nm)
  if (!nzchar(nm) || grepl("[/\\\\]", nm) || nm %in% c(".", "..") || !(ext %in% names(MEDIA_TYPES)) || !file.exists(f))
    return(shiny::httpResponse(404L, "text/plain; charset=UTF-8", "Not found"))
  size <- file.size(f); hdr <- list("Accept-Ranges" = "bytes", "Cache-Control" = "public, max-age=3600", "X-Content-Type-Options" = "nosniff")
  rg <- parse_byte_range(req$HTTP_RANGE, size)
  if (identical(rg, "unsatisfiable")) return(shiny::httpResponse(416L, "text/plain; charset=UTF-8", "Range Not Satisfiable", c(hdr, list("Content-Range" = sprintf("bytes */%.0f", size)))))
  start <- if (is.null(rg)) 0 else rg[1]; end <- if (is.null(rg)) size - 1 else rg[2]
  con <- file(f, "rb"); on.exit(close(con), add = TRUE); if (start > 0) seek(con, start, rw = "read"); body <- readBin(con, "raw", n = end - start + 1)
  if (!is.null(rg)) hdr[["Content-Range"]] <- sprintf("bytes %.0f-%.0f/%.0f", start, end, size)
  shiny::httpResponse(if (is.null(rg)) 200L else 206L, MEDIA_TYPES[[ext]], body, hdr)
}
