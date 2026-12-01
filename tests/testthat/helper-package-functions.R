copy_library_functions <- function(names, env) {
  for (name in names) {
    package_function <- get(
      name, envir = asNamespace("ramp.library"), inherits = FALSE
    )
    if (!is.function(package_function)) {
      stop("Package binding is not a function: ", name)
    }
    local_function <- eval(
      call("function", formals(package_function), body(package_function)),
      envir = env
    )
    assign(name, local_function, envir = env)
  }
  invisible(env)
}
