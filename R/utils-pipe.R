#' Pipe operator
#'
#' Pass the left-hand result into the first argument of the next call.
#' Use \code{.} to place it in a different argument.
#'
#' @name %>%
#' @rdname pipe
#' @keywords internal
#' @export
#' @importFrom magrittr %>%
#' @usage lhs \%>\% rhs
#' @param lhs A value or the magrittr placeholder.
#' @param rhs A function call using the magrittr semantics.
#' @return The value returned by the right-hand call.
#' @examples
#' c(2, 4, 8) %>% mean()
NULL
