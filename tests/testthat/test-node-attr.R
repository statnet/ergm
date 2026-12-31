#  File tests/testthat/test-node-attr.R in package ergm, part of the Statnet
#  suite of packages for network analysis, https://statnet.org .
#
#  This software is distributed under the GPL-3 license.  It is free, open
#  source, and has the attribution requirements (GPL Section 7) at
#  https://statnet.org/attribution .
#
#  Copyright 2003-2026 Statnet Commons
################################################################################

test_that("nodal attribute formulas load attributes only when evaluated", {
  nw <- network.initialize(3)
  nw %v% "score" <- 1:3
  nw %v% "unused" <- 4:6
  class(nw) <- c("tracked_vertex_attributes", class(nw))

  lookups <- character()
  local_mocked_s3_method("get.vertex.attribute", "tracked_vertex_attributes",
                        function(x, attrname, ...){
    lookups <<- c(lookups, attrname)
    if(attrname=="unused") stop("unused attribute was queried")
    NextMethod()
  })

  attr_name <- "score"
  expect_equal(as.vector(ergm_get_vattr(~get(attr_name) + score, nw)), 2*(1:3))
  expect_identical(lookups, "score")

  lookups <- character()
  expect_identical(as.vector(ergm_get_vattr(~if(FALSE) unused else score, nw)), 1:3)
  expect_identical(lookups, "score")
  expect_error(ergm_get_vattr(~unused, nw), "unused attribute was queried")
})

test_that("vertex attribute extraction preserves vertex order and value shapes", {
  nw <- network.initialize(4)
  set.vertex.attribute(nw, "score", c(2L, 4L), v=c(2, 4))
  vectors <- list(c(a=2L, b=3L), c(a=4L, b=5L))
  set.vertex.attribute(nw, "vectors", vectors, v=c(2, 4))
  set.vertex.attribute(nw, "ragged", list(integer(), 1L, 1:2), v=2:4)
  matrices <- list(matrix(1:4, 2), matrix(5:8, 2))
  set.vertex.attribute(nw, "matrices", matrices, v=c(2, 4))

  expect_identical(.get_vertex_attribute(nw, "score"), c(NA_integer_, 2L, NA_integer_, 4L))
  expected <- rbind(c(NA_integer_, NA_integer_), vectors[[1]],
                    c(NA_integer_, NA_integer_), vectors[[2]])
  expect_identical(.get_vertex_attribute(nw, "vectors"), expected)
  expect_identical(.get_vertex_attribute(nw, "ragged"), list(NULL, integer(), 1L, 1:2))
  expect_identical(.get_vertex_attribute(nw, "matrices"),
                   list(NULL, matrices[[1]], NULL, matrices[[2]]))

  expect_identical(as.vector(ergm_get_vattr(~rowSums(vectors, na.rm=TRUE), nw)), c(0, 5, 0, 9))
  expect_error(ergm_get_vattr("vectors", nw, multiple="matrix"), "has missing data")
})
