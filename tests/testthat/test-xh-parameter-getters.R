testthat::test_that("XH parameter getters expose constructor parameters for the selected host", {
  modules <- c("SEIR", "SEIRV", "SIR", "SIRS", "garki")

  for (module in modules) {
    constructor <- paste0("make_XH_obj_", module)
    getter <- paste0("get_XH_pars.", module)
    changer <- paste0("change_XH_pars.", module)
    env <- new.env(parent = baseenv())
    copy_library_functions(c(constructor, getter, changer), env)
    env$checkIt <- ramp.xds::checkIt
    parameter_names <- setdiff(names(formals(env[[constructor]])), c("nStrata", "options"))
    objects <- list(env[[constructor]](2L), env[[constructor]](5L, list(b = 0.3)))
    model <- list(XH_obj = objects)

    for (i in seq_along(objects)) {
      expected <- objects[[i]][parameter_names]
      result <- env[[getter]](model, i)
      testthat::expect_setequal(names(result), parameter_names)
      testthat::expect_identical(result, expected[names(result)])
      testthat::expect_true(all(lengths(result) == c(2L, 5L)[i]))
      testthat::expect_identical(model$XH_obj, objects)

      changed <- env[[changer]](model, options = list(b = 0.6), i = i)
      testthat::expect_identical(env[[getter]](changed, i)$b, 0.6)
      testthat::expect_identical(changed$XH_obj[[3L - i]], objects[[3L - i]])
    }

    testthat::expect_identical(
      getS3method("get_XH_pars", module, envir = asNamespace("ramp.library")),
      get(getter, envir = asNamespace("ramp.library"), inherits = FALSE)
    )
  }
})
