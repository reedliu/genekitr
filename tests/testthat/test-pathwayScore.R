test_that("pathwayScore agrees with GSVA and reports member coverage", {
  skip_if_not_installed("GSVA", "2.0.0")
  values <- matrix(c(1, 4, 7, 9, 3, 8, 6, 4, 2, 5, 7, 2),
                   nrow = 4, dimnames = list(LETTERS[1:4], paste0("S", 1:3)))
  sets <- list(Set1 = c("A", "B", "missing"), Set2 = c("C", "D"), Small = "A")
  used <- list(Set1 = c("A", "B"), Set2 = c("C", "D"))
  gsva <- pathwayScore(values, sets, min_size = 2)
  ss <- pathwayScore(values, sets, method = "ssgsea", min_size = 2)

  expect_equal(gsva$scores, GSVA::gsva(GSVA::gsvaParam(values, used), verbose = FALSE))
  expect_equal(ss$scores, GSVA::gsva(GSVA::ssgseaParam(values, used), verbose = FALSE))
  expect_equal(gsva$coverage$matched, c(2, 2, 1))
  expect_identical(gsva$coverage$scored, c(TRUE, TRUE, FALSE))
  expect_identical(gsva$members, used[rownames(gsva$scores)])
  expect_equal(plotPathwayScore(gsva, "Set1")$data$score,
               unname(gsva$scores["Set1", ]))
  expect_error(pathwayScore(values, sets, min_size = 4), "largest overlap")
  values[1, 1] <- NA_real_
  expect_error(pathwayScore(values, sets, min_size = 2), "missing values")
})

test_that("pathwayScore maps protein IDs and records gene collisions", {
  skip_if_not_installed("GSVA", "2.0.0")
  proteins <- c("P04637", "P00533", "P38398", "P31749", "P60484")
  ids <- c("7157", "1956", "672", "207", "5728")
  values <- matrix(c(1, 4, 7, 9, 3, 8, 6, 4, 2, 5, 7, 2, 8, 1, 3),
                   nrow = 5, dimnames = list(proteins, paste0("S", 1:3)))
  ref <- data.frame(gene_id = ids, uniprot = proteins)
  sets <- list(geneset = data.frame(term = c("A", "A", "B", "B"), gene = ids[1:4]))
  fit <- pathwayScore(values, sets, id_reference = ref, min_size = 2)
  mapped <- values
  rownames(mapped) <- ids
  expect_identical(fit$scores, pathwayScore(mapped, sets, min_size = 2)$scores)
  expect_identical(fit$row_audit$gene_id, ids)

  ref$uniprot[1] <- paste(proteins[1], "K7PPA8", sep = "; ")
  values <- rbind(values, K7PPA8 = c(3, 2, 1))
  expect_message(
    duplicate <- pathwayScore(values, sets, id_reference = ref, min_size = 2),
    "2 input feature row\\(s\\) excluded"
  )
  expect_identical(duplicate$row_audit$score_status[c(1, 6)], rep("duplicate_gene", 2))
  expect_identical(rownames(duplicate$scores), "B")
})
