#' @include pretreat.R
#' @include results.R
NULL

## Paired-bootstrap margin and complexity selection rule and `suggested()`
## extractor.

.gradeOrderValue <- function(grades) {
    map <- c(A = 1L, B = 2L, C = 3L, D = 4L, none = 5L)
    vals <- map[as.character(grades)]
    vals[is.na(vals)] <- 5L
    unname(vals)
}

.computeBootstrapDiffCIs <- function(scores, bootScores, bestIdx) {
    n <- length(scores)
    diffEst <- scores - scores[bestIdx]
    isBootMat <- !is.null(bootScores) && is.matrix(bootScores) &&
        nrow(bootScores) == n
    if (!isBootMat) {
        return(list(
            est = diffEst, lower = diffEst, upper = diffEst,
            nValid = rep(NA_integer_, n), hasBoot = FALSE, nCol = 0L
        ))
    }
    nCol <- as.integer(ncol(bootScores))
    lower <- rep(NA_real_, n)
    upper <- rep(NA_real_, n)
    nValid <- integer(n)
    bestBoot <- bootScores[bestIdx, ]
    nValid[bestIdx] <- as.integer(sum(is.finite(bestBoot)))
    if (nCol < 2L) {
        for (i in setdiff(which(is.finite(scores)), bestIdx)) {
            diffs <- bootScores[i, ] - bestBoot
            nValid[i] <- as.integer(sum(is.finite(diffs)))
        }
        return(list(
            est = diffEst, lower = lower, upper = upper,
            nValid = nValid, hasBoot = TRUE, nCol = nCol
        ))
    }
    if (nValid[bestIdx] >= 2L) {
        lower[bestIdx] <- 0
        upper[bestIdx] <- 0
    }
    for (i in setdiff(which(is.finite(scores)), bestIdx)) {
        diffs <- bootScores[i, ] - bestBoot
        diffs <- diffs[is.finite(diffs)]
        nValid[i] <- as.integer(length(diffs))
        if (length(diffs) >= 2L) {
            qs <- stats::quantile(diffs, probs = c(0.025, 0.975), names = FALSE)
            lower[i] <- qs[1L]
            upper[i] <- qs[2L]
        }
    }
    list(
        est = diffEst, lower = lower, upper = upper,
        nValid = nValid, hasBoot = TRUE, nCol = nCol
    )
}

.insufficientBootResult <- function(
    scores, cis, eligible, nms, checkIdx, minValid
) {
    badIdx <- checkIdx[cis$nValid[checkIdx] < minValid]
    badTxt <- paste(
        sprintf(
            "\"%s\" (%d/%d)", nms[badIdx], cis$nValid[badIdx], cis$nCol
        ),
        collapse = ", "
    )
    needTxt <- if (cis$nCol < 2L) {
        sprintf(
            "need at least %d valid draws per comparison (only %d drawn)",
            minValid, cis$nCol
        )
    } else {
        sprintf(
            paste(
                "need at least %d/%d valid draws per comparison;",
                "insufficient for %s"
            ),
            minValid, cis$nCol, badTxt
        )
    }
    res <- .unrankedRuleResult(
        scores,
        sprintf(
            paste(
                "Unranked: too few finite paired bootstrap draws to form",
                "confidence intervals (%s)."
            ),
            needTxt
        )
    )
    res$diffFromBest <- stats::setNames(cis$est, nms)
    res$ciLower <- stats::setNames(cis$lower, nms)
    res$ciUpper <- stats::setNames(cis$upper, nms)
    res$nValidBoot <- stats::setNames(cis$nValid, nms)
    res$eligible <- stats::setNames(
        as.logical(eligible & is.finite(scores)), nms
    )
    res
}

## What a ranking found when its reference stays in the top group: the
## comparison does not show that any candidate improves on the reference
## beyond the margin. It is what was found, not that the step is unneeded
## outright. The one place this sentence is written; a sentence on the
## best-scoring method can come before it.
.referenceStaysConclusion <- function(
    what = "candidate", reference = "\"none\""
) {
    sprintf(
        paste(
            "The comparison does not show that any %s improves on %s beyond",
            "the margin."
        ),
        what, reference
    )
}

## The summary of a ranking. With `conclude = FALSE` the conclusion drawn
## when `noneId` stays in the top group (`.referenceStaysConclusion()`) is
## left out, for a caller that draws its own (the joint check).
.formatSelectionSummary <- function(
    suggestedId, topIds, complexity, margin, marginAbs, unitLabel = "",
    noneId = "none", conclude = TRUE
) {
    pct <- round(100 * margin)
    uTxt <- if (nzchar(unitLabel)) paste0(" ", unitLabel) else ""
    if (!is.null(noneId) && noneId %in% topIds) {
        stays <- if (is.finite(marginAbs) && marginAbs <= 0) {
            if (is.finite(margin) && margin > 0) {
                sprintf(
                    paste(
                        "\"%s\" stays inside the top group (no eligible",
                        "candidate scored better than \"%s\")."
                    ),
                    noneId, noneId
                )
            } else {
                sprintf(
                    "\"%s\" stays inside the top group (margin = 0%%).",
                    noneId
                )
            }
        } else {
            sprintf(
                "\"%s\" stays inside the top group (margin = %d%% = %.3g%s).",
                noneId, pct, marginAbs, uTxt
            )
        }
        return(paste(c(stays, if (isTRUE(conclude)) {
            .referenceStaysConclusion(reference = sprintf("\"%s\"", noneId))
        }), collapse = " "))
    }
    if (length(topIds) == 1L) {
        return(sprintf(
            paste(
                "\"%s\" (complexity %d) leads all alternatives beyond the",
                "%d%% margin (%.3g%s)."
            ),
            suggestedId, complexity[[suggestedId]], pct, marginAbs, uTxt
        ))
    }
    sprintf(
        paste(
            "Top group within %d%% margin (%.3g%s): %s;",
            "suggesting simplest method \"%s\" (complexity %d)."
        ),
        pct, marginAbs, uTxt, paste(topIds, collapse = ", "),
        suggestedId, complexity[[suggestedId]]
    )
}

.unrankedRuleResult <- function(scores, reason) {
    n <- length(scores)
    nms <- names(scores)
    naVec <- stats::setNames(rep(NA_real_, n), nms)
    list(
        ranked = FALSE,
        bestId = NA_character_,
        suggested = NA_character_,
        topGroup = character(),
        margin = NA_real_,
        marginAbs = NA_real_,
        diffFromBest = naVec,
        ciLower = naVec,
        ciUpper = naVec,
        inTopGroup = stats::setNames(rep(FALSE, n), nms),
        eligible = stats::setNames(rep(FALSE, n), nms),
        summary = paste(as.character(reason), collapse = " ")
    )
}

## Reason for an unranked step when the margin's reference is missing. The
## margin is 10% of the best method's improvement over "none"; another
## candidate, such as the worst one, must not stand in for it.
.missingBaselineReason <- function(baselineId, nms) {
    shown <- if (is.null(baselineId)) "none" else baselineId
    why <- if (shown %in% nms) {
        "could not be scored"
    } else {
        "is not among the scored candidates"
    }
    sprintf(
        paste(
            "Unranked: the margin is 10%% of the best method's improvement",
            "over \"%s\", and \"%s\" %s."
        ),
        shown, shown, why
    )
}

## Orders methods from simplest to least simple: by complexity tier, then by
## evidence grade (A before B before C); the score is only the last
## tie-break.
.orderSimplestFirst <- function(ids, complexity, grades, scores) {
    ids[order(
        complexity[ids],
        .gradeOrderValue(grades[ids]),
        scores[ids]
    )]
}

## Relative gain threshold above which keeping baseline in topGroup is unclear.
.cannotTellGainThreshold <- 0.10

## Checks whether the no-operation baseline stayed in the top group even though
## the best eligible candidate improved the score by more than 10% of the
## baseline's score. In that case the interval is too wide to distinguish "no
## correction needed" from "not enough information".
.cannotTellBaselineGain <- function(
    scores, bestIdx, topIds, baselineId, baselineIsNone,
    threshold = .cannotTellGainThreshold
) {
    if (!isTRUE(baselineIsNone) || is.null(baselineId) ||
            !(baselineId %in% topIds)) {
        return(list(triggered = FALSE, relGain = NA_real_))
    }
    bestId <- names(scores)[bestIdx]
    if (identical(bestId, baselineId)) {
        return(list(triggered = FALSE, relGain = 0))
    }
    baseScore <- scores[[baselineId]]
    if (!is.finite(baseScore) || baseScore <= 0) {
        return(list(triggered = FALSE, relGain = NA_real_))
    }
    relGain <- (baseScore - scores[bestIdx]) / baseScore
    list(
        triggered = is.finite(relGain) && relGain > threshold,
        relGain = relGain
    )
}

## Summary message when baseline stays in topGroup despite >10% best-score gain.
.formatCannotTellSummary <- function(
    bestId, baselineId, scores, relGain, topIds, margin, marginAbs,
    unitLabel = ""
) {
    uTxt <- if (nzchar(unitLabel)) paste0(" ", unitLabel) else ""
    sprintf(
        paste(
            "No suggestion: the comparison cannot tell with these data.",
            "\"%s\" stayed inside the top group (margin = %d%% = %.3g%s;",
            "top group: %s), yet \"%s\" improved the score by %.0f%%",
            "(%.3g%s against %.3g%s for \"%s\"). `suggested()` returns NA."
        ),
        baselineId, round(100 * margin), marginAbs, uTxt,
        paste(topIds, collapse = ", "), bestId, 100 * relGain,
        scores[[bestId]], uTxt, scores[[baselineId]], uTxt, baselineId
    )
}

## Keeps a computed rule's evidence (differences and their intervals) but
## withholds the ranking: no top group and no suggestion. Used when the
## criterion that produced the scores is not validated for these data (the
## step shows diagnostic scores without ranking).
.withholdRanking <- function(rule, reason) {
    if (!isTRUE(rule$ranked)) {
        return(rule)
    }
    rule$ranked <- FALSE
    rule$bestId <- NA_character_
    rule$suggested <- NA_character_
    rule$topGroup <- character()
    rule$inTopGroup[] <- FALSE
    rule$agreement <- NULL
    rule$candidateSet <- NULL
    rule$cannotTell <- NULL
    rule$summary <- paste(as.character(reason), collapse = " ")
    rule
}

## Assembles the ranked rule result list and checks the cannot-tell threshold.
.buildRankedRuleResult <- function(
    scores, nms, bestIdx, topIds, inTop, eligible, scored, cis,
    complexity, baselineId, margin, marginAbs, unitLabel, baselineIsNone,
    conclude, checkCannotTell, cannotTellBaseline = baselineIsNone
) {
    ct <- if (isTRUE(checkCannotTell)) {
        .cannotTellBaselineGain(
            scores, bestIdx, topIds, baselineId, cannotTellBaseline
        )
    } else {
        list(triggered = FALSE, relGain = NA_real_)
    }
    isCT <- isTRUE(ct$triggered)
    list(
        ranked = TRUE,
        bestId = nms[bestIdx],
        suggested = if (isCT) NA_character_ else topIds[1L],
        topGroup = topIds,
        cannotTell = isCT,
        margin = as.double(margin),
        marginAbs = marginAbs,
        diffFromBest = stats::setNames(cis$est, nms),
        ciLower = stats::setNames(cis$lower, nms),
        ciUpper = stats::setNames(cis$upper, nms),
        nValidBoot = stats::setNames(cis$nValid, nms),
        inTopGroup = inTop,
        eligible = stats::setNames(as.logical(eligible & scored), nms),
        summary = if (isCT) {
            .formatCannotTellSummary(
                nms[bestIdx], baselineId, scores, ct$relGain, topIds, margin,
                marginAbs, unitLabel
            )
        } else {
            .formatSelectionSummary(
                topIds[1L], topIds, complexity, margin, marginAbs, unitLabel,
                noneId = if (isTRUE(baselineIsNone)) baselineId else NULL,
                conclude = conclude
            )
        }
    )
}

## Top group and suggestion selection rule.
## - `best` is the best-scoring method that may be suggested (`eligible`).
## - The margin is `margin` times the improvement of `best` over `baselineId`.
## - `inTopGroup` applies the interval rule to every scored method, eligible
##   or not: a method leaves the top group only when the whole 95% interval of
##   its difference from the best lies above the margin. Baseline-only and
##   label-aware methods are never suggested, which `eligible` records; that
##   does not make them worse than the best.
## - `topGroup` lists the eligible members, simplest first; `suggested` is
##   the first of them.
## - `conclude` is passed to `.formatSelectionSummary()`.
.applySelectionRule <- function(
    scores,
    bootScores = NULL,
    complexity,
    grades = NULL,
    eligible = NULL,
    baselineId = "none",
    margin = 0.10,
    unitLabel = "",
    baselineIsNone = TRUE,
    conclude = TRUE,
    checkCannotTell = TRUE,
    cannotTellBaseline = baselineIsNone
) {
    nms <- names(scores)
    scored <- is.finite(scores)
    if (is.null(eligible)) {
        eligible <- stats::setNames(scored, nms)
    }
    if (is.null(grades)) {
        grades <- stats::setNames(rep("none", length(scores)), nms)
    }
    validElig <- which(eligible & scored)
    if (length(validElig) == 0L) {
        return(.unrankedRuleResult(
            scores, "No eligible label-free candidates succeeded."
        ))
    }
    hasBase <- !is.null(baselineId) && baselineId %in% nms &&
        is.finite(scores[[baselineId]])
    if (!hasBase) {
        return(.unrankedRuleResult(
            scores, .missingBaselineReason(baselineId, nms)
        ))
    }
    bestIdx <- validElig[which.min(scores[validElig])]
    marginAbs <- max(
        0, as.double(margin) * max(0, scores[[baselineId]] - scores[bestIdx])
    )
    cis <- .computeBootstrapDiffCIs(scores, bootScores, bestIdx)
    if (isTRUE(cis$hasBoot)) {
        minValid <- max(2L, as.integer(ceiling(0.5 * cis$nCol)))
        baseIdx <- match(baselineId, nms)
        checkIdx <- unique(c(validElig, baseIdx[!is.na(baseIdx)]))
        if (any(cis$nValid[checkIdx] < minValid)) {
            return(.insufficientBootResult(
                scores, cis, eligible, nms, checkIdx, minValid
            ))
        }
    }
    inTop <- scored & is.finite(cis$lower) & (cis$lower <= marginAbs + 1e-12)
    inTop[bestIdx] <- TRUE
    names(inTop) <- nms
    topIds <- .orderSimplestFirst(
        nms[inTop & eligible & scored], complexity, grades, scores
    )
    .buildRankedRuleResult(
        scores, nms, bestIdx, topIds, inTop, eligible, scored, cis,
        complexity, baselineId, margin, marginAbs, unitLabel, baselineIsNone,
        conclude, checkCannotTell, cannotTellBaseline = cannotTellBaseline
    )
}

## ---- The two halves of the resamples ---------------------------------------

## A check that ranks names a single method only when both halves of its
## resamples and all resamples together name the same one. The top group, the
## margin and the intervals shown come from all resamples; the halves decide
## only whether one method is named.

## The positions of the first and of the second half of `n` resamples (or
## masks), the first half taking the extra one when `n` is odd. NULL with
## fewer than four, as each half needs two: a half of one resample uses the
## point scores and confirms nothing. Then no halves are formed and the check
## withholds a suggestion (`suggested()` returns NA; `.notCheckedOnHalves()`).
.resampleHalves <- function(n) {
    n <- as.integer(n)
    if (length(n) != 1L || is.na(n) || n < 4L) {
        return(NULL)
    }
    first <- (n + 1L) %/% 2L
    list(seq_len(first), first + seq_len(n - first))
}

## "5000 each" or "5001 and 5000": the sizes of the two halves.
.halfSizesPhrase <- function(sizes) {
    if (sizes[[1L]] == sizes[[2L]]) {
        return(sprintf("%d each", as.integer(sizes[[1L]])))
    }
    sprintf("%d and %d", as.integer(sizes[[1L]]), as.integer(sizes[[2L]]))
}

## "the 10000 resamples (5000 each)"; for the imputation check, whose halves
## are halves of the masks, "the 100 masks (50 each, with 5000 resamples
## each)".
.halvesWhat <- function(nResamples, nMasks = NULL) {
    if (is.null(nMasks)) {
        return(sprintf(
            "the %d resamples (%s)", as.integer(sum(nResamples)),
            .halfSizesPhrase(nResamples)
        ))
    }
    resTxt <- if (nResamples[[1L]] == nResamples[[2L]]) {
        sprintf("%d resamples each", as.integer(nResamples[[1L]]))
    } else {
        sprintf(
            "%d and %d resamples", as.integer(nResamples[[1L]]),
            as.integer(nResamples[[2L]])
        )
    }
    sprintf(
        "the %d masks (%s, with %s)", as.integer(sum(nMasks)),
        .halfSizesPhrase(nMasks), resTxt
    )
}

## The fields a stored result gains from the halves or cannot-tell withhold:
## `agreement`, `candidateSet`, and (when triggered) `cannotTell`.
.agreementFields <- function(rule) {
    Filter(Negate(is.null), list(
        agreement = rule$agreement,
        candidateSet = rule$candidateSet,
        cannotTell = if (isTRUE(rule$cannotTell)) TRUE
    ))
}

## A single method is named only when the selection on all resamples and the
## selection on each half name the same one: the halves decide only whether a
## method is named; the method is the one the rule gives on all resamples.
## `rule` is the selection on all resamples and `halves` the selection on
## each half. The result gains `agreement` (`agreed`, TRUE when a method is
## named; the halves' suggestions, `whole`, the suggestion on all resamples,
## the halves' top groups, their numbers of resamples and, for the imputation
## check, of masks) and `candidateSet` (the methods named: the halves', and
## the one of all resamples when the halves agree on another). When no method
## is named, `suggested` is NA while the check stays ranked. `fmt` holds what
## `.formatSelectionSummary()` needs.
.agreeOnHalves <- function(rule, halves, nResamples, fmt, nMasks = NULL) {
    sug <- vapply(halves, function(h) {
        if (isTRUE(h$ranked)) h$suggested else NA_character_
    }, character(1))
    whole <- rule$suggested
    halvesAgree <- !anyNA(sug) && identical(sug[[1L]], sug[[2L]])
    agreed <- halvesAgree && identical(sug[[1L]], whole)
    rule$agreement <- list(
        agreed = agreed, suggested = sug, whole = whole,
        topGroup = lapply(halves, function(h) h$topGroup),
        nResamples = as.integer(nResamples),
        nValidBoot = lapply(halves, function(h) h$nValidBoot),
        nMasks = if (!is.null(nMasks)) as.integer(nMasks)
    )
    rule$candidateSet <- unique(c(sug[!is.na(sug)], if (halvesAgree) whole))
    what <- .halvesWhat(nResamples, nMasks)
    if (agreed) {
        rule$summary <- paste(rule$summary, sprintf(
            "Both halves of %s suggested \"%s\".", what, whole
        ))
        return(rule)
    }
    rule$suggested <- NA_character_
    rule$summary <- .disagreementSummary(
        rule, .halvesNamedSentence(sug, whole, what), fmt
    )
    rule
}

## The first sentence when no method is named: what the two halves
## suggested and, when they agree with each other, what all resamples
## together suggest, and that the choice depends on chance.
.halvesNamedSentence <- function(sug, whole, what) {
    named <- ifelse(is.na(sug), "no method", sprintf("\"%s\"", sug))
    if (!anyNA(sug) && identical(sug[[1L]], sug[[2L]])) {
        return(sprintf(
            paste(
                "No single suggestion: both halves of %s suggested %s, but on",
                "all of them together the simplest method in the top group is",
                "\"%s\", so the choice between them depends on chance."
            ),
            what, named[[1L]], whole
        ))
    }
    sprintf(
        paste(
            "No single suggestion: the two halves of %s suggested %s and %s,",
            "so the choice between them depends on chance."
        ),
        what, named[[1L]], named[[2L]]
    )
}

## Trailing summary clause stating that suggested() returns NA.
.notCheckedReturnSentence <- "`suggested()` returns NA."

## With fewer than four resamples no halves are formed (`.resampleHalves()`):
## the check stays ranked and keeps its score table and top group, but
## withholds `suggested` (`NA_character_`) and explains why.
.notCheckedOnHalves <- function(rule, nResamples, fmt = NULL) {
    if (!isTRUE(rule$ranked)) {
        return(rule)
    }
    n <- as.integer(nResamples)
    rule$suggested <- NA_character_
    rule$notCheckedOnHalves <- TRUE
    lead <- sprintf(
        paste(
            "No suggestion: checking agreement on two halves of the",
            "resamples needs at least 4 resamples (2 in each half), and %s."
        ),
        if (n == 1L) "1 was drawn" else sprintf("%d were drawn", n)
    )
    uTxt <- if (!is.null(fmt) && nzchar(fmt$unitLabel)) {
        paste0(" ", fmt$unitLabel)
    } else {
        ""
    }
    topTxt <- sprintf(
        "Top group within %d%% margin (%.3g%s): %s.",
        round(100 * rule$margin), rule$marginAbs, uTxt,
        paste(rule$topGroup, collapse = ", ")
    )
    noneIn <- !is.null(fmt$noneId) && fmt$noneId %in% rule$topGroup
    concl <- if (isTRUE(rule$cannotTell)) {
        "The comparison cannot tell with these data."
    } else if (noneIn && isTRUE(fmt$conclude)) {
        .referenceStaysConclusion(reference = sprintf("\"%s\"", fmt$noneId))
    }
    rule$summary <- paste(c(
        lead,
        topTxt,
        concl,
        .notCheckedReturnSentence
    ), collapse = " ")
    rule
}

## What a check says when it names no method: `lead` (what the halves and
## all resamples named, `.halvesNamedSentence()`), the methods it cannot
## separate (the top group of all resamples) and where the halves are.
.disagreementSummary <- function(rule, lead, fmt) {
    uTxt <- if (nzchar(fmt$unitLabel)) paste0(" ", fmt$unitLabel) else ""
    noneIn <- !is.null(fmt$noneId) && fmt$noneId %in% rule$topGroup
    paste(c(
        lead,
        sprintf(
            paste(
                "Methods that cannot be separated on these data (top group",
                "within %d%% margin, %.3g%s): %s."
            ),
            round(100 * rule$margin), rule$marginAbs, uTxt,
            paste(rule$topGroup, collapse = ", ")
        ),
        if (noneIn && isTRUE(fmt$conclude)) {
            .referenceStaysConclusion(reference = sprintf("\"%s\"", fmt$noneId))
        },
        .halvesStoredSentence
    ), collapse = " ")
}

## Where a check that named no method keeps its two halves. The joint check
## takes the drift check's summary without it and says its own
## (`.driftRuleSummary()`).
.halvesStoredSentence <- paste(
    "`suggested()` returns NA; the two halves are stored in the result's",
    "`agreement`."
)

## The selection rule on all resamples, and on each half of them
## (`.agreeOnHalves()`): the halves are the first and the second half of the
## columns of `bootScores`. As `.applySelectionRule()` when nothing is
## ranked; with fewer than four resamples, as well, and the summary says the
## suggestion was not checked on two halves (`.notCheckedOnHalves()`).
.selectWithHalves <- function(
    scores, bootScores = NULL, complexity, grades = NULL, eligible = NULL,
    baselineId = "none", margin = 0.10, unitLabel = "", baselineIsNone = TRUE,
    conclude = TRUE
) {
    one <- function(boot, checkCT = TRUE) {
        .applySelectionRule(
            scores, boot, complexity, grades, eligible, baselineId, margin,
            unitLabel, baselineIsNone, conclude, checkCannotTell = checkCT
        )
    }
    rule <- one(bootScores, checkCT = TRUE)
    nCol <- if (is.matrix(bootScores)) ncol(bootScores) else 0L
    cols <- .resampleHalves(nCol)
    if (!isTRUE(rule$ranked)) {
        return(rule)
    }
    fmt <- list(
        unitLabel = unitLabel, conclude = conclude,
        noneId = if (isTRUE(baselineIsNone)) baselineId
    )
    if (is.null(cols)) {
        return(.notCheckedOnHalves(rule, nCol, fmt))
    }
    if (isTRUE(rule$cannotTell)) {
        rule$candidateSet <- rule$topGroup
        return(rule)
    }
    halves <- lapply(
        cols, function(cc) one(bootScores[, cc, drop = FALSE], checkCT = FALSE)
    )
    .agreeOnHalves(rule, halves, lengths(cols), fmt)
}

## ---- Won only by the tie-break ----------------------------------------------

## The suggestion is the simplest method in the top group, which need not be
## the best-scoring one. When the suggested method won by this tie-break, the
## summary names the best-scoring method with both scores, and
## `wonByTieBreak` is TRUE. FALSE when no method is named. Applied by each
## check after its halves (`.selectWithHalves()` itself only checks the
## halves), so it is said only for a method that is named.
.markTieBreak <- function(rule, scores, unitLabel = "") {
    rule$wonByTieBreak <- .wonByTieBreak(rule)
    if (!rule$wonByTieBreak) {
        return(rule)
    }
    sug <- rule$suggested
    best <- rule$bestId
    uTxt <- if (nzchar(unitLabel)) paste0(" ", unitLabel) else ""
    rule$summary <- paste(rule$summary, sprintf(
        paste(
            "\"%s\" is suggested because it is the simplest method in the top",
            "group, not because it scored best: \"%s\" scored best (%.3g%s,",
            "against %.3g%s for \"%s\")."
        ),
        sug, best, scores[[best]], uTxt, scores[[sug]], uTxt, sug
    ))
    rule
}

## TRUE when a method is named and it is not the best-scoring one.
.wonByTieBreak <- function(rule) {
    named <- function(v) length(v) == 1L && !is.na(v)
    isTRUE(rule$ranked) && named(rule$suggested) && named(rule$bestId) &&
        !identical(rule$suggested, rule$bestId)
}

## The fields a stored result gains: `bestId`, the best-scoring method that
## may be suggested (NA when nothing is ranked), and `wonByTieBreak`.
.tieBreakFields <- function(rule) {
    ranked <- !is.null(rule) && isTRUE(rule$ranked)
    list(
        bestId = if (ranked && length(rule$bestId) == 1L) {
            as.character(rule$bestId)
        } else {
            NA_character_
        },
        wonByTieBreak = ranked && isTRUE(rule$wonByTieBreak)
    )
}

.extractAssessmentObject <- function(x, result = NULL) {
    if (inherits(x, "mastroAssessment")) {
        return(x)
    }
    x <- .asMastro(x, requireRecord = TRUE)
    rec <- S4Vectors::metadata(x)$mastroRecord
    resList <- rec$results
    isAssess <- vapply(resList, function(item) {
        inherits(item$value, "mastroAssessment")
    }, logical(1))
    assessNames <- names(resList)[isAssess]
    if (is.null(result)) {
        if (length(assessNames) == 0L) {
            .mastroAbort(c(
                "No stored method assessment found on {.arg x}.",
                "i" = paste(
                    "Run e.g. {.code x <- assessNormalization(x)} or",
                    "{.code x <- assessDrift(x)} first."
                )
            ))
        }
        target <- assessNames[length(assessNames)]
        return(results(x, target))
    }
    if (!.isSingleString(result)) {
        .mastroAbort(
            "{.arg result} must be a single result name or {.code NULL}."
        )
    }
    val <- results(x, result)
    if (!inherits(val, "mastroAssessment")) {
        shown <- if (length(assessNames) > 0L) {
            paste0('"', assessNames, '"', collapse = ", ")
        } else {
            "none"
        }
        .mastroAbort(c(
            "Result {.val {result}} is not a {.cls mastroAssessment} object.",
            "i" = .cliLiteral(sprintf("Stored assessments: %s.", shown))
        ))
    }
    val
}

#' Retrieve the suggested method or pipeline from an assessment
#'
#' Extracts the parsimony-selected suggestion from a stored `mastroAssessment`
#' result on `x` (or from a `mastroAssessment` object) following MastroLab's
#' paired-bootstrap margin and complexity rule. When an assessment
#' intentionally withholds ranking, `suggested()` returns `NA_character_`
#' (or `NULL` for unranked `assessPipelines()`). Examples include
#' `assessNormalization()` without a measured dilution factor,
#' `assessScaling()`, and `assessBatch()` and `assessTransformation()`,
#' which always show their numbers only.
#'
#' `NA` (or `NULL`) also comes from a ranked check that names no single
#' method. This happens when the two halves of the resamples and all resamples
#' together do not name the same method, when fewer than 4 resamples were drawn
#' (`nBoot` 1 to 3, so two halves of at least 2 resamples cannot be formed), or
#' when the `"none"` baseline stays inside the top group even though the best
#' eligible candidate improves the score by more than 10% of `"none"`'s score
#' (in which case the comparison cannot tell with these data, and
#' `results(x, name)$cannotTell` is `TRUE`). To distinguish unranked
#' assessments from ranked checks that withheld a suggestion, read
#' `results(x, name)$ranked`: `FALSE` when the check does
#' not rank, `TRUE` when the halves did not agree, could not be formed, or the
#' comparison could not tell. Then `results(x, name)$agreement` holds what each
#' half and all resamples named (`NULL` when fewer than 4 resamples were drawn
#' or `cannotTell` is `TRUE`), `results(x, name)$candidateSet` the candidate
#' methods, and the summary says why no method was suggested. Passing `NA` as a
#' method to a verb, `mastroPipeline()` or `pretreat()` stops with a message
#' that says what to do.
#'
#' @param x A `MastroExperiment`, `SummarizedExperiment`, or `mastroAssessment`
#'     object.
#' @param result Optional character string naming a stored assessment result on
#'     `x` (for example `"assessDrift"` or `"assessImputation"`). When `NULL`
#'     (default), inspects the most recently stored `mastroAssessment` on `x`.
#'
#' @return For step-level assessments, a character scalar giving the suggested
#'     method ID, or `NA_character_` when the check does not rank, fewer than
#'     4 resamples were drawn (`nBoot < 4`), its two halves did not name the
#'     same method, or the comparison could not tell (`cannotTell` is `TRUE`).
#'     This applies to `assessStep()`, `assessDrift()`, `assessBatch()`,
#'     `assessNormalization()`, `assessTransformation()`,
#'     `assessImputation()`, and `assessScaling()`. For `assessPipelines()`,
#'     returns the suggested `mastroPipeline` object, or `NULL` under those
#'     same conditions.
#'
#' @section What it needs:
#' Either a `mastroAssessment` object or a `MastroExperiment` containing at
#' least one stored assessment. Supported producers are `assessStep()`,
#' `assessDrift()`, `assessBatch()`, `assessNormalization()`,
#' `assessTransformation()`, `assessImputation()`, `assessScaling()`, and
#' `assessPipelines()`.
#'
#' @references
#' Wiesenfarth M et al. (2021) Methods and open-source toolkit for analyzing and
#' visualizing challenge results. *Sci Rep* 11(1):2369.
#' \doi{10.1038/s41598-021-82017-6}
#'
#' @family assessment
#' @seealso `assessStep()`, `assessPipelines()`, `plotAssessmentDifferences()`,
#'     `reportAssessment()`, and
#'     `vignette("choosing-methods-with-evidence", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- assessDrift(
#'     exampleData(), candidates = c("none", "linear"),
#'     nBoot = 40L, verbose = FALSE
#' )
#' suggested(ex, "assessDrift")
suggested <- function(x, result = NULL) {
    assessObj <- .extractAssessmentObject(x, result = result)
    if (identical(assessObj$step, "pipelines")) {
        return(assessObj$suggestedPipeline)
    }
    assessObj$suggested
}
