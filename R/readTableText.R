#' @include readTableGrid.R
NULL

## Text files for `readTable()`: the bytes are read in the encoding the user
## declares (`encoding`, UTF-8 by default; a UTF-8 byte-order mark is
## dropped), and the records are split into fields with the quoting the user
## declares (`quote`). Nothing is guessed and nothing is lost: a line with
## bytes that are not valid in the declared encoding stops, and a double
## quote that does not enclose a whole field stops. Rows are the file's
## records: a line break inside a quoted field continues the record, as a
## spreadsheet program counts it.

## Encodings in which a line break is more than one byte: the file is
## converted as a whole before it is split into lines.
.wideEncodingPattern <- "^(UTF-?(16|32)|UCS-?(2|4))"

.isUtf8Name <- function(encoding) {
    identical(toupper(gsub("[-_ ]", "", encoding)), "UTF8")
}

.checkEncodingArg <- function(encoding) {
    one <- is.character(encoding) && length(encoding) == 1L &&
        !is.na(encoding) && nzchar(encoding)
    known <- one && tryCatch(
        !is.na(iconv("", from = encoding, to = "UTF-8")),
        error = function(e) FALSE, warning = function(w) FALSE
    )
    if (!known) {
        .mastroAbort(c(
            "{.arg encoding} must name one encoding of the text file, e.g.
            {.val UTF-8} (the default), {.val latin1} or
            {.val windows-1252}.",
            "i" = "{.code iconvlist()} lists the encodings this system can
                read."
        ))
    }
}

.checkQuoteArg <- function(quote) {
    if (!identical(quote, "\"") && !identical(quote, "")) {
        .mastroAbort(c(
            "{.arg quote} must be {.code quote = \"\\\"\"} (a field may be
            enclosed in double quotes) or {.code quote = \"\"} (the file
            uses no quoting).",
            "i" = "No other quote character is read."
        ))
    }
}

## `sep`: NULL (the separator of the file's extension) or one character
## that is not a line end, not the quote character, not a digit or a
## letter. It may be the decimal mark (numbers in quotes).
.isSepChar <- function(sep, quote) {
    one <- is.character(sep) && length(sep) == 1L && !is.na(sep) &&
        nchar(sep) == 1L
    one && !grepl("[\r\n[:alnum:]]", sep) && !identical(sep, quote)
}

.checkSepArg <- function(sep, quote) {
    if (is.null(sep) || .isSepChar(sep, quote)) {
        return(invisible(NULL))
    }
    .mastroAbort(c(
        "{.arg sep} must be one character that separates the fields of a
        text file, not a line end, not the quote character, not a digit or
        a letter; got {.code {(paste(deparse(sep), collapse = \"\"))}}.",
        "i" = "For example {.code sep = \";\"} for a file separated by
            semicolons, or {.code sep = \"\\t\"} for tabs. Without
            {.arg sep}, a .csv file is read with commas and a .tsv or .txt
            file with tabs."
    ))
}

.abortTextBytes <- function(file, encoding, line, shown) {
    .mastroAbort(c(
        "Line {line} of {.path {basename(file)}} holds bytes that are not
        valid {.val {encoding}} text: {(.showText(shown))}.",
        "x" = "A file that cannot be read whole is not read at all: rows
            would be lost or cells changed.",
        "i" = "Declare the file's encoding with {.arg encoding}, for example
            {.code encoding = \"windows-1252\"} (what Excel on Windows
            writes for \"CSV\") or {.code encoding = \"latin1\"}, or
            save the file as UTF-8."
    ))
}

## Zero bytes in a file declared in an 8-bit encoding, or a UTF-16
## byte-order mark in a file declared as UTF-8: a UTF-16 file has both
## from its first line on; zero bytes found only further down may come from
## one. Advice only.
.wideBytesWhat <- c(
    mark = "starts with the byte-order mark of a UTF-16 file",
    zero = "holds zero bytes, which text in this encoding never has"
)

.abortWideBytes <- function(file, encoding, line, mark) {
    .mastroAbort(c(
        "Line {line} of {.path {basename(file)}} cannot be read as
        {.val {encoding}} text: it
        {(.wideBytesWhat[[if (mark) 'mark' else 'zero']])}.",
        "i" = "Such bytes {(if (mark || line == 1L) 'come' else 'may come')}
            from a UTF-16 file (what Excel writes for
            \"Unicode Text\"). If this is one, declare it with
            {.code encoding = \"UTF-16LE\"} (or {.code \"UTF-16BE\"});
            nothing is assumed without the declaration."
    ))
}

## Line ends: CR LF, LF and a lone CR each end a line (a lone CR is what
## "CSV (Macintosh)" writes); all become LF.
.unifyLineEnds <- function(bytes) {
    cr <- which(bytes == as.raw(13L))
    if (length(cr) == 0L) {
        return(bytes)
    }
    n <- length(bytes)
    crlf <- cr[cr < n & bytes[pmin(cr + 1L, n)] == as.raw(10L)]
    bytes[setdiff(cr, crlf)] <- as.raw(10L)
    if (length(crlf) > 0L) {
        bytes <- bytes[-crlf]
    }
    bytes
}

## The number of the line that holds byte `pos`.
.lineOfByte <- function(bytes, pos) {
    sum(bytes[seq_len(pos)] == as.raw(10L)) + 1L
}

## A file in an encoding whose characters take several bytes for every
## character (UTF-16, UTF-32): converted as a whole.
.wideTextLines <- function(bytes, encoding, file) {
    txt <- iconv(list(bytes), from = encoding, to = "UTF-8")
    if (is.na(txt)) {
        .mastroAbort(c(
            "{.path {basename(file)}} is not valid {.val {encoding}} text.",
            "i" = "Declare the file's encoding with {.arg encoding}, or save
                the file as UTF-8."
        ))
    }
    txt <- gsub("\r\n?", "\n", sub("^\ufeff", "", txt))
    strsplit(txt, "\n", fixed = TRUE)[[1L]]
}

## The lines of a text file as UTF-8 text; line ends CR LF, LF or CR.
.readTextLines <- function(file, encoding) {
    bytes <- readBin(file, "raw", file.size(file))
    bom <- as.raw(c(0xef, 0xbb, 0xbf))
    if (.isUtf8Name(encoding) && identical(bytes[seq_len(3L)], bom)) {
        bytes <- bytes[-seq_len(3L)]
    }
    if (grepl(.wideEncodingPattern, toupper(encoding))) {
        return(.wideTextLines(bytes, encoding, file))
    }
    if (length(bytes) == 0L) {
        return(character())
    }
    ## the mark is checked for UTF-8 only: in a declared 8-bit encoding
    ## the bytes FF FE are text, and the declaration stands
    mark <- bytes[seq_len(2L)]
    utf16 <- identical(mark, as.raw(c(0xff, 0xfe))) ||
        identical(mark, as.raw(c(0xfe, 0xff)))
    if (utf16 && .isUtf8Name(encoding)) {
        .abortWideBytes(file, encoding, 1L, mark = TRUE)
    }
    bytes <- .unifyLineEnds(bytes)
    zero <- which(bytes == as.raw(0L))
    if (length(zero) > 0L) {
        .abortWideBytes(file, encoding, .lineOfByte(bytes, zero[1L]),
                        mark = FALSE)
    }
    lines <- strsplit(rawToChar(bytes), "\n", fixed = TRUE, useBytes = TRUE)
    .decodeLines(lines[[1L]], encoding, file)
}

## The lines as UTF-8 text: checked as UTF-8, or converted from the declared
## encoding. A line that is not valid stops.
.decodeLines <- function(lines, encoding, file) {
    if (.isUtf8Name(encoding)) {
        bad <- which(!validUTF8(lines))
        shown <- iconv(lines[bad[1L]], "UTF-8", "UTF-8", sub = "byte")
    } else {
        converted <- iconv(lines, from = encoding, to = "UTF-8")
        bad <- which(is.na(converted))
        shown <- iconv(lines[bad[1L]], encoding, "UTF-8", sub = "byte")
        if (length(bad) == 0L) {
            .warnLooksUtf8(file, encoding, lines, converted)
        }
        lines <- converted
    }
    if (length(bad) > 0L) {
        .abortTextBytes(file, encoding, bad[1L], shown)
    }
    Encoding(lines) <- "UTF-8"
    lines
}

## A file declared in another encoding than UTF-8 whose bytes are valid
## UTF-8 and hold characters of more than one byte: one warning that shows
## a text as the declared encoding reads it. The declaration stands.
.warnLooksUtf8 <- function(file, encoding, raw, converted) {
    wide <- grepl("[\\x80-\\xff]", raw, perl = TRUE, useBytes = TRUE)
    if (!any(wide) || !all(validUTF8(raw))) {
        return(invisible(NULL))
    }
    k <- which(wide)[1L]
    shown <- converted[k]
    Encoding(shown) <- "UTF-8"
    .mastroWarn(c(
        "{.path {basename(file)}} is declared as {.val {encoding}} text, but
        its bytes are valid UTF-8 with characters of more than one byte;
        read as {.val {encoding}}, line {k} is
        {(.showText(.shortField(shown)))}.",
        "i" = "The file looks like UTF-8: if it is, leave {.arg encoding} at
            its default ({.val UTF-8}). The declaration stands."
    ), class = "mastro_warning_input")
}

## ---- The separator of the extension ----------------------------------------

## The separators a file may use instead of its extension's, with their
## names in a message.
.sepNames <- c(
    "," = "comma", ";" = "semicolon", "\t" = "tab", "|" = "vertical bar"
)

## How a candidate separator occurs in the lines looked at: the most
## frequent count per line (the smaller one on a tie) and the number of
## lines that hold exactly that count.
.sepCounts <- function(lines, sep) {
    n <- nchar(lines, type = "bytes") -
        nchar(gsub(sep, "", lines, fixed = TRUE), type = "bytes")
    tab <- table(n)
    mode <- as.integer(names(tab)[which.max(tab)])
    list(counts = n, mode = mode, lines = max(tab))
}

## A separator that "gives a table": its most frequent count is at least 1
## and covers at least 90% of the lines looked at.
.sepFits <- function(cnt, n) {
    cnt$mode >= 1L && cnt$lines >= 0.9 * n
}

## Without a declared `sep`, a file whose extension's separator does not
## give a table, while another separator does, stops and names both. The
## first 50 non-empty lines are looked at as raw text (quotes ignored).
## Nothing is applied.
.checkExtensionSep <- function(lines, sep, file) {
    at <- utils::head(which(nzchar(lines)), 50L)
    if (length(at) == 0L) {
        return(invisible(NULL))
    }
    looked <- lines[at]
    own <- .sepCounts(looked, sep)
    others <- setdiff(names(.sepNames), sep)
    cands <- lapply(stats::setNames(others, others), .sepCounts,
                    lines = looked)
    fits <- others[vapply(cands, .sepFits, logical(1), n = length(at))]
    if (.sepFits(own, length(at))) {
        ## it does not fit either when the first line differs from it while
        ## another separator fits that line too
        first <- fits[vapply(cands[fits], function(cd) {
            cd$counts[1L] == cd$mode
        }, logical(1))]
        if (own$counts[1L] == own$mode || length(first) == 0L) {
            return(invisible(NULL))
        }
        fits <- first
    }
    if (length(fits) == 0L) {
        return(invisible(NULL))
    }
    .abortExtensionSep(file, sep, own, cands[fits], at)
}

## Why the extension's separator does not give a table.
.sepMisfit <- function(sep, own, at) {
    name <- .sepNames[[sep]]
    n <- length(at)
    if (.sepFits(own, n)) {
        return(sprintf(
            paste(
                "line %d, the first that is not empty, holds %d %s%s, while",
                "%d of the first %d non-empty lines hold %d"
            ),
            at[1L], own$counts[1L], name, if (own$counts[1L] == 1L) "" else "s",
            own$lines, n, own$mode
        ))
    }
    if (own$mode == 0L && own$lines == n) {
        return(sprintf(
            "none of the first %d non-empty lines holds a %s", n, name
        ))
    }
    if (own$mode == 0L) {
        return(sprintf(
            "%d of the first %d non-empty lines hold no %s (line %d is one)",
            own$lines, n, name, at[own$counts == 0L][1L]
        ))
    }
    off <- which(own$counts != own$mode)[1L]
    sprintf(
        paste(
            "the number of %ss differs from line to line: %d in %d of the",
            "first %d non-empty lines, but %d in line %d"
        ),
        name, own$mode, own$lines, n, own$counts[off], at[off]
    )
}

## "A semicolon occurs 3 times in each of the first 6 non-empty lines."
.sepOccurs <- function(cand, sep, n) {
    lines <- if (cand$lines == n) {
        sprintf("the first %d", n)
    } else {
        sprintf("%d of the first %d", cand$lines, n)
    }
    sprintf(
        "A %s occurs %d time%s in each of %s non-empty lines.",
        .sepNames[[sep]], cand$mode, if (cand$mode == 1L) "" else "s", lines
    )
}

.sepCode <- function(sep) {
    sprintf("sep = %s", encodeString(sep, quote = "\""))
}

.abortExtensionSep <- function(file, sep, own, fits, at) {
    occurs <- vapply(names(fits), function(s) {
        .sepOccurs(fits[[s]], s, length(at))
    }, character(1))
    ways <- vapply(names(fits), function(s) {
        sprintf("If the file is separated by %ss, declare `%s`.",
                .sepNames[[s]], .sepCode(s))
    }, character(1))
    .mastroAbort(c(
        "{.path {basename(file)}} is read with {(.sepNames[[sep]])}s between
        the fields, as its extension
        .{(tolower(tools::file_ext(file)))} says, but
        {(.sepMisfit(sep, own, at))}.",
        stats::setNames(.cliEscape(occurs), rep("x", length(occurs))),
        stats::setNames(.cliEscape(ways), rep("i", length(ways))),
        "i" = "To read the file as its extension says, declare
            {.code {(.sepCode(sep))}}. Nothing is applied without your
            declaration."
    ))
}

## ---- Fields ----------------------------------------------------------------

## A separator as a regular expression (PCRE), outside and inside a
## character class alike: an ASCII character by its code (`|`, `.`, `]`
## and `\` are special), any other as it is.
.sepPattern <- function(sep) {
    code <- utf8ToInt(enc2utf8(sep))
    if (code > 127L) sep else sprintf("\\x{%x}", code)
}

## Records split at the separator, every field kept (also empty ones at the
## end of a record).
.splitPlain <- function(records, sep) {
    strsplit(paste0(records, sep), sep, fixed = TRUE)
}

## The records of the lines: a record goes on to the next line while it
## holds an odd number of double quotes (a quoted field with a line break).
## `line` is the file line where each record starts.
.textRecords <- function(lines) {
    nQuotes <- nchar(lines, type = "bytes") -
        nchar(gsub("\"", "", lines, fixed = TRUE), type = "bytes")
    closed <- cumsum(nQuotes) %% 2L == 0L
    rid <- cumsum(c(TRUE, utils::head(closed, -1L)))
    first <- !duplicated(rid)
    if (all(first)) {
        return(list(text = lines, line = seq_along(lines)))
    }
    text <- vapply(
        split(lines, rid), paste, character(1), collapse = "\n",
        USE.NAMES = FALSE
    )
    list(text = text, line = which(first))
}

## A field as a message shows it: at most 60 characters.
.shortField <- function(field) {
    if (nchar(field) > 60L) {
        return(paste0(substring(field, 1L, 57L), "..."))
    }
    field
}

.abortStrayQuote <- function(file, line, field) {
    .mastroAbort(c(
        "A double quote in line {line} of {.path {basename(file)}} does not
        open and close a field: {(.showText(.shortField(field)))}.",
        "x" = "A quote counts only where it encloses a whole field; read
            anywhere else, it would join rows or cut a field.",
        "i" = "Put the field in quotes and double each quote inside it (as
            in {.code \"5\"\" vial\"}), or declare {.code quote = \"\"} if
            the file uses no quoting."
    ))
}

## Where the fields of a record stop matching: the field that holds the
## stray quote, and its file line.
.strayQuotePlace <- function(x, match, sep, firstLine) {
    starts <- as.integer(match)
    ends <- starts + attr(match, "match.length") - 1L
    pos <- 1L
    for (k in seq_along(starts)) {
        if (starts[k] != pos) {
            break
        }
        pos <- ends[k] + 1L
    }
    from <- if (any(ends == pos - 1L)) starts[ends == pos - 1L] + 1L else pos
    rest <- substring(x, pos)
    brk <- regexpr(paste0("[", sep, "\n]"), rest, perl = TRUE)
    to <- if (brk > 0L) pos + brk - 2L else nchar(x)
    before <- substring(x, 1L, pos - 1L)
    list(
        field = substring(x, from, to),
        line = firstLine + nchar(before) - nchar(gsub("\n", "", before))
    )
}

## Records that hold a double quote: a field is either enclosed in quotes
## (opening right after the separator or at the start of the record,
## closing right before the separator or the end, "" inside for one quote)
## or holds no quote at all. Anything else stops.
.splitWithQuotes <- function(text, line, sep, file) {
    s <- .sepPattern(sep)
    pattern <- sprintf("%s(?:\"((?:[^\"]++|\"\")*+)\"|([^%s\"]*+))", s, s)
    x <- paste0(sep, text)
    m <- gregexpr(pattern, x, perl = TRUE)
    covered <- vapply(m, function(g) sum(attr(g, "match.length")), 1)
    bad <- which(covered != nchar(x))
    if (length(bad) > 0L) {
        k <- bad[1L]
        place <- .strayQuotePlace(x[k], m[[k]], s, line[k])
        .abortStrayQuote(file, place$line, place$field)
    }
    ## the content of each field: the quoted part (group 1) or the whole
    ## unquoted field (group 2)
    from <- do.call(rbind, lapply(m, attr, "capture.start"))
    len <- do.call(rbind, lapply(m, attr, "capture.length"))
    quoted <- from[, 1L] > 0L
    from <- ifelse(quoted, from[, 1L], from[, 2L])
    len <- ifelse(quoted, len[, 1L], len[, 2L])
    rec <- rep.int(seq_along(m), lengths(m))
    tok <- substring(x[rec], from, from + len - 1L)
    doubled <- quoted & grepl("\"\"", tok, fixed = TRUE)
    tok[doubled] <- gsub("\"\"", "\"", tok[doubled], fixed = TRUE)
    unname(split(tok, factor(rec, levels = seq_along(m))))
}

## The fields of every record as a matrix (short records filled with "").
.fieldMatrix <- function(fields) {
    n <- lengths(fields)
    out <- matrix("", length(fields), max(1L, n))
    out[cbind(rep.int(seq_along(fields), n), sequence(n))] <-
        unlist(fields, use.names = FALSE)
    out
}

## A text file as text cells: no type guessing, no header. Rows are the
## file's records (empty lines included). `fromExtension`: the separator is
## the extension's, not declared, so it is checked first.
.readTextCells <- function(
    file, sep, encoding = "UTF-8", quote = "\"", fromExtension = FALSE
) {
    .readTextRecords(file, sep, encoding, quote, fromExtension)$cells
}

## The cells, and for each record its number of fields and the file line
## where it starts.
.readTextRecords <- function(
    file, sep, encoding = "UTF-8", quote = "\"", fromExtension = FALSE
) {
    lines <- .readTextLines(file, encoding)
    if (length(lines) == 0L) {
        return(list(cells = matrix(character(), 0L, 0L), fields = integer(),
                    lines = integer()))
    }
    if (fromExtension) {
        .checkExtensionSep(lines, sep, file)
    }
    if (!nzchar(quote) || !any(grepl("\"", lines, fixed = TRUE))) {
        fields <- .splitPlain(lines, sep)
        return(list(cells = .fieldMatrix(fields), fields = lengths(fields),
                    lines = seq_along(lines)))
    }
    rec <- .textRecords(lines)
    fields <- vector("list", length(rec$text))
    hasQuote <- grepl("\"", rec$text, fixed = TRUE)
    fields[!hasQuote] <- .splitPlain(rec$text[!hasQuote], sep)
    fields[hasQuote] <- .splitWithQuotes(
        rec$text[hasQuote], rec$line[hasQuote], sep, file
    )
    .warnMultiLineRecords(rec$line, length(lines), file)
    list(
        cells = .fieldMatrix(fields), fields = lengths(fields),
        lines = rec$line
    )
}

## ---- Records with another number of fields ---------------------------------

## The body of a table in a text file is rectangular. Among the body records
## that are not empty, all hold the same raw number of fields (empty fields
## at their end included); when no number is held by more than half of them,
## the groups are named and none is taken as the reference. The header may
## differ from the body only by empty fields at its end: the body's number
## is at least the position of the header's last non-empty field, and no
## body record holds a value beyond the header's fields. Whole records
## count, whatever `range` names; records above or below the table are not
## compared. Any deviation stops: nothing is filled, shifted or dropped.
## Without `range`, when every body record holds a value beyond the
## header's fields, the stop names the possible causes and picks none: a
## title or a note above the table, a header that lacks headings, or the
## separator inside fields that are not quoted. Limits no count can see: a
## line whose mistakes leave its number of fields unchanged, and a header
## row of sample information that lost a field, are read as they stand.
.checkRecordFields <- function(grid, empty, rows, src, note, where) {
    if (is.null(grid$fields)) {
        return(invisible(NULL))
    }
    nf <- function(r) {
        out <- grid$fields[r]
        out[is.na(out)] <- 0L
        out
    }
    last <- function(r) {
        m <- (!empty[r, , drop = FALSE]) * 1L
        out <- max.col(m, ties.method = "last")
        out[rowSums(m) == 0L] <- 0L
        out
    }
    head <- rows$header
    body <- rows$body[last(rows$body) > 0L]
    if (length(body) == 0L) {
        return(invisible(NULL))
    }
    h <- list(
        line = grid$lines[head[which.max(nf(head))]],
        fields = max(nf(head)), need = max(last(head)),
        rows = length(head),
        lines = grid$lines[c(head[1L], head[length(head)])]
    )
    b <- data.frame(row = body, line = grid$lines[body], fields = nf(body),
                    last = last(body))
    if (!is.null(note) && all(b$last > h$fields)) {
        ex <- .titleExample(grid, head, last(head) > 0L, b, where)
        .abortTitleLine(src, h, b, ex)
    }
    counts <- table(b$fields)
    shared <- as.integer(names(counts)[which.max(counts)])
    kind <- if (max(counts) <= nrow(b) / 2) {
        "tie"
    } else if (shared < h$need) {
        "narrow"
    } else {
        "odd"
    }
    bad <- b$fields != shared | b$last > h$fields
    if (kind != "odd" || any(bad)) {
        .abortRecordFields(
            src, h, b, list(kind = kind, shared = shared, bad = bad), note
        )
    }
    invisible(NULL)
}

## "1 field", "3 fields".
.nFields <- function(n) {
    sprintf("%d field%s", n, ifelse(n == 1L, "", "s"))
}

## "a comma", "a tab"; another separator as written in R.
.sepWord <- function(sep) {
    if (sep %in% names(.sepNames)) {
        return(paste("a", .sepNames[[sep]]))
    }
    encodeString(sep, quote = "\"")
}

## "line 4", "lines 2 and 4", "lines 2, 4, 5, 6 and 7, and 3 more".
.someLines <- function(lines) {
    shown <- utils::head(lines, 5L)
    text <- if (length(shown) == 1L) {
        sprintf("line %d", shown)
    } else {
        sprintf("lines %s and %d",
                paste(utils::head(shown, -1L), collapse = ", "),
                utils::tail(shown, 1L))
    }
    if (length(lines) > 5L) {
        text <- sprintf("%s, and %d more", text, length(lines) - 5L)
    }
    text
}

## The lines the stop on records names: each group of lines, or each
## refused line with what is wrong with it.
.recordLines <- function(h, b, f) {
    if (f$kind != "odd") {
        groups <- split(b$line, b$fields)
        return(vapply(names(groups), function(k) {
            sprintf("%s: %s", .nFields(as.integer(k)),
                    .someLines(groups[[k]]))
        }, character(1), USE.NAMES = FALSE))
    }
    b <- b[f$bad, , drop = FALSE]
    beyond <- ifelse(b$last > h$fields, sprintf(
        "a value beyond the header's %s", .nFields(h$fields)
    ), "")
    why <- ifelse(
        b$fields < f$shared, "too few",
        ifelse(b$fields > f$shared, "too many", "")
    )
    why <- ifelse(
        nzchar(why) & nzchar(beyond), paste0(why, ": ", beyond),
        paste0(why, beyond)
    )
    out <- sprintf("line %d has %s (%s)", b$line, .nFields(b$fields), why)
    if (length(out) > 5L) {
        out <- c(
            utils::head(out, 5L), sprintf("and %d more", length(out) - 5L)
        )
    }
    out
}

.recordHead <- function(h, b, f) {
    head <- sprintf("the header, line %d, holds %s", h$line,
                    .nFields(h$fields))
    most <- if (all(b$fields == f$shared)) "all" else "most"
    n <- sum(f$bad)
    switch(f$kind,
        tie = sprintf(paste(
            "the lines of the table do not share one number of fields, and",
            "no number is held by more than half of them; %s. The reader",
            "names each group and picks none."
        ), head),
        narrow = sprintf(paste(
            "%s lines of the table hold %s, fewer than the header needs: %s,",
            "with a heading in field %d."
        ), most, .nFields(f$shared), head, h$need),
        odd = sprintf(paste(
            "%s of the table %s not fit: %s lines of the table hold %s,",
            "and %s."
        ), if (n == 1L) "1 line" else sprintf("%d lines", n),
        if (n == 1L) "does" else "do", most, .nFields(f$shared), head)
    )
}

.abortRecordFields <- function(src, h, b, f, note) {
    shown <- .recordLines(h, b, f)
    .mastroAbort(c(
        "In {.path {basename(src$file)}}, {(.recordHead(h, b, f))}",
        stats::setNames(.cliEscape(shown), rep("x", length(shown))),
        "x" = "Read as they stand, their values would land in other columns.
            Nothing is filled, shifted or dropped.",
        "i" = "Usual causes: the separator ({(.sepWord(src$sep))}) inside a
            field that is not quoted, for example in a number with a
            thousands or decimal comma, or in a name; a line break inside
            a field that is not quoted; a field that was lost.",
        "i" = "Correct those fields or put them in quotes. When the lines only
            differ by empty cells at their end, open the file in a
            spreadsheet program and save it again: it writes every line
            with the same number of fields.",
        if (is.null(note)) {
            c("i" = "Whole lines are counted, also their fields outside the
                    columns of {.arg range}.")
        },
        note
    ))
}

## ---- A header narrower than every line below it ----------------------------

## Without `range`, every body record holds a value beyond the header's
## fields. Either the first header row is a title or a note above the table,
## or it is the header and either lacks headings (R's `write.table()` writes
## no heading over the row names) or the separator stands inside fields
## that are not quoted. The reader cannot tell which, so the stop names all
## and counts only fields, never missing headings.

## "line 1, which holds 2 fields"; "lines 1 to 2, of which the widest holds
## 4 fields".
.titleHead <- function(h) {
    if (h$rows == 1L) {
        return(sprintf(
            "line %d, which holds %s", h$lines[1L], .nFields(h$fields)
        ))
    }
    sprintf("lines %d to %d, of which the widest holds %s", h$lines[1L],
            h$lines[2L], .nFields(h$fields))
}

## What the lines below the header hold.
.titleRows <- function(b) {
    if (length(unique(b$fields)) == 1L) {
        return(sprintf(
            "all following lines of the table hold %s",
            .nFields(b$fields[1L])
        ))
    }
    sprintf("every following line of the table holds more (%d to %d fields)",
            min(b$fields), max(b$fields))
}

## "line 1 is the header, the lines below it hold up to 2 fields beyond
## its last field", counted to the last non-empty field of the lines below
## the header (the largest such position), not to their raw number of
## fields (padding is not a field beyond).
.titleBeyond <- function(h, b) {
    n <- .nFields(max(b$last) - h$fields)
    if (h$rows == 1L) {
        return(sprintf(paste(
            "line %d is the header, the lines below it hold up to %s beyond",
            "its last field"
        ), h$lines[1L], n))
    }
    sprintf(paste(
        "lines %d to %d are the header, the lines below them hold up to %s",
        "beyond the header's last field"
    ), h$lines[1L], h$lines[2L], n)
}

## The example rectangle, if the first header row is a title: it starts at
## the first non-empty line below that row (one line below it, unless empty
## lines follow it) and keeps the table's other edges (`where`). Given only
## when the lines below the header share one number of fields and, read
## with it, the declared header rows and a body row remain. With it, every
## line that would become a header row and its first cells.
.titleExample <- function(grid, head, filled, b, where) {
    below <- c(head[-1L][filled[-1L]], b$row)
    if (length(unique(b$fields)) > 1L || length(below) <= length(head)) {
        return(NULL)
    }
    rect <- c(
        r1 = min(below), r2 = where[["r2"]], c1 = where[["c1"]],
        c2 = where[["c2"]]
    )
    rows <- seq.int(rect[["r1"]], length.out = length(head))
    cells <- .cellTextMatrix(grid, rows, seq.int(rect[["c1"]], rect[["c2"]]))
    cells[is.na(cells)] <- ""
    list(
        range = .a1Range(rect), lines = grid$lines[rows],
        cells = lapply(seq_along(rows), function(i) {
            vapply(
                utils::head(cells[i, ], 5L), .shortField, character(1),
                USE.NAMES = FALSE
            )
        })
    )
}

## "The header would then start at line 2, whose first cells are ..."; with
## several header rows, the first cells of each line.
.titleHeaderCells <- function(ex) {
    shown <- vapply(ex$cells, .joinQuoted, character(1))
    n <- length(shown)
    if (n == 1L) {
        return(sprintf(paste(
            "The header would then start at line %d, whose first cells are",
            "%s: check that these are headings."
        ), ex$lines[1L], shown))
    }
    each <- sprintf("%s (line %d)", shown, ex$lines)
    sprintf(paste(
        "The header would then be lines %d to %d, with the first cells %s",
        "and %s: check that all of them are headings."
    ), ex$lines[1L], ex$lines[n], paste(each[-n], collapse = ", "), each[n])
}

.titleExampleText <- function(ex) {
    if (is.null(ex)) {
        return("Nothing is applied without your declaration.")
    }
    sprintf(paste(
        "For example: `range = \"%s\"`. %s Nothing of this is applied",
        "without your declaration."
    ), ex$range, .titleHeaderCells(ex))
}

.abortTitleLine <- function(src, h, b, ex) {
    .mastroAbort(c(
        "In {.path {basename(src$file)}}, the header is {(.titleHead(h))},
        while {(.titleRows(b))}: every line below it holds a value beyond
        the header's last field.",
        "i" = "If line {h$lines[1L]} is a title or a note above the table,
            {.arg range} names where the table starts, from its real first
            header row. {(.titleExampleText(ex))}",
        "i" = "If {(.titleBeyond(h, b))}: either the header lacks headings
            (files written by R's {.fn write.table} with row names lack
            the first heading; give each column a heading in the file), or
            the separator stands inside fields that are not quoted
            ({(.sepWord(src$sep))} inside a number or a name, or a
            {.arg sep} that is not the file's)."
    ))
}

## A quoted field may hold a line break; the record then spans several
## lines and is read as one row. An unbalanced quote looks the same, so the
## reader says where (a warning; the read goes on).
.warnMultiLineRecords <- function(starts, nLines, file) {
    spans <- diff(c(starts, nLines + 1L))
    multi <- which(spans > 1L)
    if (length(multi) == 0L) {
        return(invisible(NULL))
    }
    .warnMultiLine(file, length(multi), starts[multi[1L]], spans[multi[1L]])
}

.warnMultiLine <- function(file, n, first, span) {
    .mastroWarn(c(
        "{n} record(s) of {.path {basename(file)}} span more than one line:
        a quoted field holds a line break, and the field is read as one
        cell.",
        "i" = "The first starts in line {first} and spans {span} lines.",
        "!" = "A double quote that was not meant to open a field looks the
            same: if line {first} was not meant to go on, look at the
            quotes there."
    ), class = "mastro_warning_input")
}
