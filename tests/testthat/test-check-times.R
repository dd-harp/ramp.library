test_that("library check methods accept times before the species index", {
  times <- c(-2, 0, 3)
  registrations <- getNamespaceInfo("ramp.library", "S3methods")
  for (generic in c("check_XH", "check_MY", "check_L")) {
    check <- getExportedValue("ramp.xds", generic)
    index <- if (generic == "check_XH") "i" else "s"
    modules <- registrations[registrations[, 1] == generic, 2]
    for (module in modules) {
      method <- getS3method(generic, module)
      expect_identical(names(formals(method)), c("xds_obj", "t", index))
      component <- sub("^check_", "", generic)
      model <- setNames(list(list(NULL, structure(list(), class = module))),
                        paste0(component, "_obj"))
      expect_identical(check(model, times, 2), model)
      expect_identical(check(model, t=times, 2), model)
      expect_identical(do.call(check, c(list(model), setNames(list(2), index))), model)
    }
  }
})
