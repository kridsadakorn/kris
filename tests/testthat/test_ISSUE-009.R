test_that("ISSUE-009: cases are projected with the control centre and scale", {
  set.seed(9)
  con <- matrix(rnorm(40 * 30), 40, 30)
  X <- rbind(con, con + 5)
  status <- rep(c(1, 2), each = 40)
  res <- cal.pc.projection(X, status, no.pc = 3, data.type = "linear")
  pc.con <- res$PC[res$status == "control", ]
  pc.case <- res$PC[res$status == "case", ]
  shift <- sweep(pc.case, 2, pc.case[1, ] - pc.con[1, ])
  # Every case differs from its control copy by the same non-zero offset
  expect_equal(shift, pc.con, tolerance = 1e-8)
  expect_gt(max(abs(colMeans(pc.case))), 0.1)
  # Identical individuals get identical scores
  res2 <- cal.pc.projection(rbind(con, con), status, no.pc = 3, data.type = "linear")
  expect_equal(res2$PC[1:40, ], res2$PC[41:80, ], tolerance = 1e-8)
})

test_that("ISSUE-009: data.type changes the scaling; default is snp", {
  data(example_SNP)
  st <- rep(c(1, 2), length.out = nrow(simsnp$snp))
  a <- cal.pc.projection(simsnp$snp, st, no.pc = 3)
  b <- cal.pc.projection(simsnp$snp, st, no.pc = 3, data.type = "snp")
  l <- cal.pc.projection(simsnp$snp, st, no.pc = 3, data.type = "linear")
  expect_equal(a$PC, b$PC)
  expect_false(isTRUE(all.equal(abs(a$PC), abs(l$PC))))
})

test_that("ISSUE-009: one case and IDs and labels are kept in order", {
  data(example_SNP)
  st <- c(2, rep(1, nrow(simsnp$snp) - 1))
  ids <- paste0("id", seq_len(nrow(simsnp$snp)))
  res <- cal.pc.projection(simsnp$snp, st, individual_id = ids,
                           labels = sample_labels, no.pc = 2)
  expect_equal(dim(res$PC), c(103, 2))
  expect_equal(res$id, c(ids[-1], ids[1]))
  expect_equal(res$label, c(sample_labels[-1], sample_labels[1]))
  expect_equal(res$status, c(rep("control", 102), "case"))
})
