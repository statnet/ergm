#' @name dyad_attr
#'
#' @title Dyad attribute matrices
#' @description Terms such as \ergmTerm{ergm}{edgecov}{()} and
#'   \ergmTerm{ergm}{dyadcov}{()} expect covariate matrices whose
#'   dimension match the adjacency matrix of the model. The
#'   recommended way to pass them to the model is by setting a network
#'   attribute. However, some operators, such as
#'   \ergmTerm{ergm}{S}{()} (subgraph) may change the dimensions of
#'   the network. Setting and querying the dyad covariate matrix using
#'   these functions will also set metadata that will automatically
#'   adjust or subset the matrix as needed.
#'
#' @details Dyad attributes can match vertices in one of two ways:
#' \describe{
#'
#' \item{Unnamed:}{ `value` must have appropriate dimension (\eqn{n
#'   \times n}{n * n} for unipartite networks, \eqn{n_1 \times n_2}{n1
#'   * n2} for bipartite and must *not* have row or column names. A
#'   special vertex attribute is set to keep track of subsetting.}
#'
#' \item{Named:}{The provided matrix must have both row and column names and may
#'   have any dimension. It is assumed that they correspond to vertex
#'   names (the `x %v% "vertex.names"`), and changing the vertex names
#'   after assigning the attribute will lead to undefined behaviour.}
#'
#' }
#'
#' @note Using `%d%` to access an attribute set using `%n%` will
#'   return that attribute as is. `%d%` tags the attribute name it is
#'   given, so using `%n%` to access an attribute set using `%d%` will
#'   return `NULL`.
#'
#' @param x an object capable of having vertex and network attributes.
#' @param attrname name of the dyad attribute.
#' @param value matrix of appropriate dimension with unnamed rows and
#'   columns or a matrix with named rows and columns.
#' @param nomatch how the extraction behaves when the network has
#'   vertices not found in the dyad attribute: `0` for the "zero"
#'   value appropriate for the storage mode of the matrix (i.e., `0`,
#'   `0L`, `""`, `FALSE`), `NA` for appropriate `NA` value,
#'   \code{\link{I}(\var{VAL})} for \var{VAL}, and `NULL` to stop with
#'   an error.
#' @param nomatch_inform whether to inform the user about the
#'   unmatched vertices, and how.
#' @param ... additional arguments to methods.
#'
#' @examples
#' data(florentine)
#'
#' # Named dyad matrix
#' flobusiness %d% "flom" <- as.matrix(flomarriage)
#' # Notice the new network attribute prefixed with "%d%":
#' flobusiness 
#' flob4 <- get.inducedSubgraph(flobusiness, c(7:8, 1:2))
#' # Attribute is 16*16 as before:
#' flob4
#' # Only the relevant actors are extracted:
#' flob4 %d% "flom"
#'
#' # Now, add two more actors who did not have original dyad settings.
#' add.vertices(flob4, 2, list(list(vertex.names = "Corleone"),
#'                             list(vertex.names = "Barzini")))
#' flob4
#' # The default is to silently interpolate 0:
#' flob4 %d% "flom"
#' # Other options:
#' get.dyad.attribute(flob4, "flom", nomatch = NA) # Leave as NA.
#' get.dyad.attribute(flob4, "flom", nomatch = I(1)) # Interpolate 1.
#' get.dyad.attribute(flob4, "flom", nomatch_inform = "message") # Interpolate 0 and inform.
#' \dontrun{
#' get.dyad.attribute(flob4, "flom", nomatch = NULL) # Stop.
#' }
#'
#' # What if vertices are missing in the dyad matrix when we set the attribute?
#' flob4 %d% "flom" <- -as.matrix(flomarriage)
#' flob4 %d% "flom"
#'
#' # The matrix dimensions don't have to match the sociomatrix.
#' flobb <- get.inducedSubgraph(flobusiness, 3:4, 5:7) # bipartite
#' as.matrix(flobb)
#' flobb %d% "flom" <- as.matrix(flomarriage) * 2
#' flobb %d% "flom"
#'
#' # Unnamed dyad matrix
#' flobusiness %d% "flom" <- unname(as.matrix(flomarriage))
#' flobusiness # Now, there is a vertex attribute that keeps track of vertices.
#'
#' flob4 <- get.inducedSubgraph(flobusiness, c(7:8, 1:2))
#' flob4 %d% "flom"
#'
#' \dontrun{
#' # This is an error:
#' flob4 %d% "flom" <- unname(as.matrix(flomarriage))
#' }
NULL

#' @describeIn dyad_attr Set a dyad attribute.
#' @export
set.dyad.attribute <- function(x, attrname, value, ...) UseMethod("set.dyad.attribute")

DYADATTRTAG <- "%d%"

#' @rdname dyad_attr
#' @export
set.dyad.attribute.network <- function(x, attrname, value, ...) {
  aname <- paste0(DYADATTRTAG, attrname)
  unnamed <- is.null(rn <- rownames(value)) + is.null(cn <- colnames(value))

  if (unnamed == 2L) {
    i <- seq_len(network.size(x))
    if (is.bipartite(x)) {
      if ((nrow(value) != b1.size(x) || ncol(value) != b2.size(x)))
        stop("dyad attribute is not a b1*b2 rectangular matrix")
      i[i > (b <- x%v%"bipartite")] <- i - b
    } else {
      if (any(dim(value) != network.size(x)))
        stop("dyad attribute is not an n*n square matrix")
    }
    x %v% aname <- i
  } else if (unnamed == 0L) {
    vn <- x %v% "vertex.names"
    if (!all(vn %in% rn) || !all(vn %in% cn))
      warning("Dyad attribute matrix row and/or column names do not cover all vertex names in the network.")
  } else stop("Either both rows and columns must be named or neither.")

  x %n% aname <- value
  modify_in_place(x)
}

#' @describeIn dyad_attr Alias for `set.dyad.attribute(x, attrname, value)`.
#' @export
`%d%<-` <- function(x, attrname, value) UseMethod("set.dyad.attribute")

#' @describeIn dyad_attr Get a dyad attribute, adjusting for any transformations such as taking of a subgraph.
#' @export
get.dyad.attribute <- function(x, attrname, nomatch = 0,
                               nomatch_inform = c("no", "message", "warning"), ...) UseMethod("get.dyad.attribute")

#' @rdname dyad_attr
#' @export
get.dyad.attribute.network <- function(x, attrname, nomatch = 0,
                                       nomatch_inform = c("no", "message", "warning"), ...) {
  if (! (aname <- paste0(DYADATTRTAG, attrname))
      %in% list.network.attributes(x)) return(x %n% attrname)

  a <- x %n% aname
  vn <- x %v% "vertex.names"

  if (is.null(dimnames(a))) {
    rn <- seq_len(nrow(a))
    cn <- seq_len(ncol(a))
    xi <- x %v% aname
  } else {
    rn <- rownames(a)
    cn <- colnames(a)
    xi <- vn
  }

  # Indexing will automatically pad any vertices that don't have an
  # index with rows or columns of NA.
  if (is.bipartite(x)) {
    b1i <- seq_len(x %n% "bipartite")
    xi1 <- xi[b1i]
    xi2 <- xi[-b1i]
  } else {
    xi1 <- xi2 <- xi
  }

  m1 <- match(xi1, rn)
  m2 <- match(xi2, cn)

  if (!identical(m1, seq_along(m1)) || !identical(m2, seq_along(m2))) {
    a <- structure(a[m1, m2],
                   dimnames = if (is.bipartite(x)) list(vn[b1i], vn[-b1i])
                              else list(vn, vn))

    um1 <- is.na(m1)
    um2 <- is.na(m2)

    if (any(um1) || any(um2)) {
      if (is.null(nomatch) || (nomatch_inform <- match.arg(nomatch_inform)) != "no") {
        uvn <- vn[c(um1, um2)[seq_along(xi)]]
        msg <- paste0("Dyad attribute ", sQuote(attrname), " has no values for vertices: ",
                     paste(sQuote(uvn), collapse = ", "))
      }

      if (is.null(nomatch)) ergm_Init_stop(msg)
      # NB: We are only interested in whether the outermost class is AsIs.
      else if (identical(class(nomatch)[1L], "AsIs"))
        val <- structure(nomatch, class = class(nomatch)[-1L])
      else if (is.na(nomatch))
        val <- NA
      else if (nomatch == 0)
        val <- vector(storage.mode(a), 1)
      else ergm_Init_stop("Invalid dyad replacement value.")
      
      a[um1, ] <- a[, um2] <- val

      msg2 <- paste0(": replacing with ", deparse1(val), ".")
      switch(nomatch_inform,
             message = ergm_Init_message(msg, msg2),
             warning = ergm_Init_warning(msg, msg2))
    }
  }
  a
}

#' @describeIn dyad_attr Alias for `get.dyad.attribute(x, attrname)`.
#' @export
`%d%` <- function(x, attrname) UseMethod("get.dyad.attribute")
