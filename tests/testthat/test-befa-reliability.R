# Omega coefficients from the standardized draws

test_that("omega follows the standardized loadings draw by draw", {
  object <- .fake_befa()
  rel <- befa_reliability(object)
  expect_s3_class(rel, "befa_reliability")
  expect_identical(posterior::variables(rel$omega_draws),
                   c("omega_total", "omega_F1", "omega_F2"))
  expect_identical(unname(dim(rel$omega_draws)), c(100L, 2L, 3L))

  # The subscales follow the true loadings: items 1-3 and items 4-5.
  expect_identical(rel$subscale_items,
                   list(F1 = paste0("Item_", 1:3), F2 = paste0("Item_", 4:5)))
  std <- .metric_draws(object, "std")
  L <- matrix(.stacked_draws(std, "Lambda_std")[7, ], 5, 2)
  psi <- 1 - rowSums(L^2)
  sums <- colSums(L)
  # The cross-loadings of a subscale count in the variance of its sum only.
  sub1 <- colSums(L[1:3, ])
  sub2 <- colSums(L[4:5, ])
  omega <- .stacked_draws(rel$omega_draws,
                          posterior::variables(rel$omega_draws))[7, ]
  expect_equal(omega, c(sum(sums^2) / (sum(sums^2) + sum(psi)),
                        sub1[1]^2 / (sum(sub1^2) + sum(psi[1:3])),
                        sub2[2]^2 / (sum(sub2^2) + sum(psi[4:5]))))
  expect_true(all(omega > 0 & omega < 1))
})

test_that("the subscales list the names of their items", {
  object <- .fake_befa()
  object$data$item_names <- c("v1", "v2", "v3", "w1", "w2")
  expect_identical(befa_reliability(object)$subscale_items,
                   list(F1 = c("v1", "v2", "v3"), F2 = c("w1", "w2")))
  # Fits without item names number their items.
  object$data$item_names <- NULL
  expect_identical(befa_reliability(object)$subscale_items$F2,
                   c("Item_4", "Item_5"))
})

test_that("a factor on which no item loads mostly has no omega", {
  # The third factor of .fake_befa() has loadings near zero.
  object <- .fake_befa(M = 3L)
  rel <- befa_reliability(object)
  expect_identical(rel$subscale_items$F3, character(0))
  expect_true(all(is.na(.stacked_draws(rel$omega_draws, "omega_F3"))))
  expect_true(is.na(rel$subscales["F3", "Estimate"]))
  expect_false(anyNA(rel$subscales[c("F1", "F2"), ]))
  expect_false(anyNA(unlist(rel$total)))

  object$reliability <- rel
  s <- summary(object)
  expect_true(all(is.na(unlist(s$tables$table5_reliability["F3", ]))))
  out <- gsub("\\s+", " ", paste(utils::capture.output(print(s)),
                                 collapse = " "))
  expect_match(out, "F3 Total", fixed = TRUE)
  expect_match(out, "Blank: no item loads mostly on that factor.",
               fixed = TRUE)
})

test_that("omega is the same in every metric of the same solution", {
  cor <- befa_reliability(.fake_befa("cor"))
  cov <- befa_reliability(.fake_befa("cov", lambda_prior = "normal"))
  raw <- befa_reliability(.fake_befa("raw"))
  expect_equal(unclass(cov$omega_draws), unclass(cor$omega_draws))
  expect_equal(unclass(raw$omega_draws), unclass(cor$omega_draws))
})

test_that("the summaries hold the mean, SD and credible interval", {
  rel <- befa_reliability(.fake_befa(), probs = c(0.1, 0.9))
  total <- as.vector(.stacked_draws(rel$omega_draws, "omega_total"))
  expect_named(rel$total, c("Estimate", "SD", "Lower", "Upper"))
  expect_equal(rel$total$Estimate, mean(total))
  expect_equal(rel$total$SD, stats::sd(total))
  expect_equal(c(rel$total$Lower, rel$total$Upper),
               stats::quantile(total, c(0.1, 0.9), names = FALSE))
  expect_identical(rownames(rel$subscales), c("F1", "F2"))
  expect_true(all(rel$subscales$Lower < rel$subscales$Estimate &
                    rel$subscales$Estimate < rel$subscales$Upper))
  expect_identical(rel$probs, c(0.1, 0.9))
})

test_that("stored coefficients are returned and probabilities are checked", {
  object <- .fake_befa()
  object$reliability <- "stored"
  expect_identical(befa_reliability(object), "stored")
  object$reliability <- NULL
  expect_error(befa_reliability(object, probs = 0.5), "two probabilities")
  expect_error(befa_reliability(object, probs = c(0, 1)), "two probabilities")
})
