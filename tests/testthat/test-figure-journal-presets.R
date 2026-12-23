test_that("journal presets include elsevier, plos, and 600 dpi defaults", {
    ## Elsevier preset: 90 / 140 / 190 mm, 600 dpi, 7 pt base, >= 6 pt.
    spEls <- figureSpec("elsevier", columns = "single")
    expect_equal(spEls$width, 90)
    expect_equal(figureSpec("elsevier", columns = "oneHalf")$width, 140)
    expect_equal(figureSpec("elsevier", columns = "double")$width, 190)
    expect_equal(spEls$dpi, 600L)
    expect_equal(spEls$minSize, 6)

    ## PLOS preset: 8-12 pt text, 600 dpi, TIFF/EPS only, maxHeight 222.3.
    expect_no_warning(spPlos <- figureSpec("plos", columns = "single"))
    expect_equal(spPlos$width, 85)
    expect_equal(figureSpec("plos", columns = "double")$width, 190.5)
    expect_equal(spPlos$dpi, 600L)
    expect_equal(spPlos$minSize, 8)
    expect_equal(spPlos$maxSize, 12)
    expect_equal(spPlos$maxHeight, 222.3)
    expect_identical(spPlos$formats, c("tiff", "eps"))

    ## Nature, Metabolomics and Analytical Chemistry: 600 dpi.
    expect_equal(figureSpec("nature")$dpi, 600L)
    expect_equal(figureSpec("metabolomics")$dpi, 600L)
    expect_equal(figureSpec("analchem")$dpi, 600L)
    ## The other presets:
    expect_equal(figureSpec("default")$dpi, 300L)
    expect_equal(figureSpec("bioinformatics")$dpi, 350L)
    expect_equal(figureSpec("cell")$dpi, 300L)
})

test_that("per-preset line width and maximum height warnings trigger", {
    ## ACS minimum line width is 0.5 pt; Metabolomics is 0.3 pt.
    expect_warning(
        figureSpec("analchem", lineWidth = 0.3),
        "0\\.5", class = "mastro_warning_assumption"
    )
    expect_warning(
        figureSpec("metabolomics", lineWidth = 0.28),
        "0\\.3", class = "mastro_warning_assumption"
    )
    expect_no_warning(figureSpec("nature", lineWidth = 0.3))

    ## Maximum heights: Nature 170 mm, PLOS 222.3 mm, ACS 232.8 mm.
    expect_warning(
        figureSpec("nature", height = 180),
        "170", class = "mastro_warning_assumption"
    )
    expect_warning(
        figureSpec("plos", height = 230),
        "222\\.3", class = "mastro_warning_assumption"
    )
    expect_warning(
        figureSpec("analchem", height = 240),
        "232\\.8", class = "mastro_warning_assumption"
    )
    expect_no_warning(figureSpec("nature", height = 150))
})

test_that("saveFigure warns on disallowed formats and reports metadata", {
    skipIfFastTests()
    ex <- qcMetrics(exampleData(), verbose = FALSE)
    p <- plotRSD(ex)

    ## PLOS accepts TIFF or EPS only: PDF warns, TIFF does not.
    pdfPlos <- tempfile(fileext = ".pdf")
    tifPlos <- tempfile(fileext = ".tiff")
    on.exit(unlink(c(pdfPlos, tifPlos)), add = TRUE)
    expect_warning(
        saveFigure(p, pdfPlos, spec = "plos", verbose = FALSE),
        "tiff.*eps", ignore.case = TRUE,
        class = "mastro_warning_assumption"
    )
    expect_no_warning(
        msgsTif <- capture.output(
            withCallingHandlers(
                saveFigure(p, tifPlos, spec = "plos", verbose = TRUE),
                message = function(m) {
                    cat(conditionMessage(m))
                    invokeRestart("muffleMessage")
                }
            )
        )
    )
    msgStr <- paste(msgsTif, collapse = " ")
    expect_match(msgStr, "px at 600 dpi")
    expect_match(msgStr, "font:")

    ## Vector export reports font (and embedded status when cairo is active).
    pdfNat <- tempfile(fileext = ".pdf")
    on.exit(unlink(pdfNat), add = TRUE)
    msgsPdf <- capture.output(
        withCallingHandlers(
            saveFigure(p, pdfNat, spec = "nature", verbose = TRUE),
            message = function(m) {
                cat(conditionMessage(m))
                invokeRestart("muffleMessage")
            }
        )
    )
    expect_match(paste(msgsPdf, collapse = " "), "font:")
})

test_that("saveFigure() reports the pixel size the file has", {
    ex <- qcMetrics(exampleData(), verbose = FALSE)
    ## 134.5 mm at 300 dpi are 1588.6 pixels; the device writes 1588.
    sp <- figureSpec("default", width = 134.5, height = 86.8, dpi = 300)
    file <- withr::local_tempfile(fileext = ".png")
    said <- paste(capture.output(withCallingHandlers(
        saveFigure(plotRSD(ex), file, spec = sp, verbose = TRUE),
        message = function(m) {
            cat(conditionMessage(m))
            invokeRestart("muffleMessage")
        }
    )), collapse = " ")
    ## A PNG file holds its width and height in bytes 17 to 24.
    header <- readBin(file, "raw", 24L)
    size <- readBin(header[17:24], "integer", 2L, size = 4L, endian = "big")
    expect_identical(size, c(1588L, 1025L))
    expect_match(said, sprintf("%d x %d px", size[1L], size[2L]), fixed = TRUE)
})

test_that("?figureSpec and ?saveFigure document RGB, 1200 dpi, and presets", {
    fsTxt <- helpPagePlainText("figureSpec")
    expect_match(fsTxt, "RGB", fixed = TRUE)
    expect_match(fsTxt, "1200", fixed = TRUE)
    expect_match(fsTxt, "elsevier", ignore.case = TRUE)
    expect_match(fsTxt, "plos", ignore.case = TRUE)
    sfTxt <- helpPagePlainText("saveFigure")
    expect_match(sfTxt, "RGB", fixed = TRUE)
})
