# Compile errors (design §8): a construct outside the subset is an error of
# class pmx_ode_error_compile naming the construct, its position and the
# nearest supported alternative.


test_that("rxode2's features outside the subset name themselves", {
  base <- "d/dt(x) <- -k * x\n"
  expect_compile_error(paste0(base, "y <- ifelse(x > 1, 1, 0)"), "ifelse", "if (...)")
  expect_compile_error(paste0(base, "y <- x\ny ~ prop(0.1)"), "~", "pmx_ode_sim(sigma = )")
  expect_compile_error(paste0(base, "for (i in 1:3) y <- i"), "for")
  expect_compile_error(paste0(base, "while (x > 1) y <- 1"), "while")
  expect_compile_error(paste0(base, "y <- transit(3, 1)"), "transit", "d/dt()")
  expect_compile_error(paste0(base, "mtime(t1) <- 2"), "mtime(t1) <-")
  expect_compile_error(paste0(base, "y <- sum(x, 1)"), "sum", "+")
  expect_compile_error(paste0(base, "y <- log10(x)"), "log10", "log(x) / log(10)")
  expect_compile_error(paste0(base, "y <- rnorm(1)"), "rnorm", "pmx_ode_sim()")
  expect_compile_error(paste0(base, "y <<- 1"), "<<-", "<-")
  expect_compile_error(paste0(base, "y <- x[1]"), "[")
})

test_that("a misspelt function suggests the table's name", {
  expect_compile_error("d/dt(x) <- -expp(k) * x", "expp", "exp()")
  expect_compile_error("d/dt(x) <- -exp(k, 2) * x", "exp()", "exp(x)")
})

test_that("misuse of the language is refused where it is written", {
  err <- expect_compile_error("d/dt(x) <- -k * x\nt <- 2", "t <-")
  expect_identical(err$line, 2L)
  expect_identical(err$column, 1L)
  expect_compile_error("d/dt(x) <- -k * x\ny <- 2 * linCmt()", "linCmt()", "name <- linCmt()")
  expect_compile_error("cl <- 1\ny <- linCmt()", "linCmt()", "v (or vc, v1)")
  expect_compile_error("v <- 1\ny <- linCmt()", "linCmt()", "cl or k")
  expect_compile_error("cl <- 1\nv <- 2\na <- linCmt()\nb <- linCmt()", "linCmt()")
  expect_compile_error("d/dt(x) <- -k * x\nf(y) <- 0.5", "f(y)", "d/dt(y)")
  expect_compile_error("d/dt(x) <- -k * x\nx <- 2", "x <-", "x(0)")
  expect_compile_error("y <- 1", "model", "d/dt(x)")
  expect_compile_error("d/dt(x) <- -k * x\nalag(x) <- x / 10", "alag/f/rate/dur/x(0)")
  expect_compile_error("d/dt(x) <- -k * x\nf(x) <- t", "alag/f/rate/dur/x(0)")
  expect_compile_error("d/dt(x) <- -k * x\n2 + 2", "+")
  expect_compile_error("d/dt(x) <- -k * x\ny <- 'a'", "\"a\"")
})

test_that("a local read before every path assigns it is refused", {
  err <- expect_compile_error(
    "if (k > 1) {\n  a <- 2\n}\nd/dt(x) <- -a * x", "a",
    "an assignment to `a` on every path before"
  )
  expect_identical(err$line, 4L)
  # Assigned on both branches, it is fine.
  expect_s3_class(pmx_ode_model(
    "if (k > 1) {\n  a <- 2\n} else {\n  a <- 3\n}\nd/dt(x) <- -a * x"
  ), "pmx_ode_model")
  expect_compile_error("d/dt(x) <- -a * x\na <- 1", "a")
})

test_that("the corpus's one model outside the subset is refused for ifelse()", {
  texts <- corpus_model_texts()
  refused <- character()
  for (name in names(texts)) {
    e <- tryCatch({
      pmx_ode_model(texts[[name]])
      NULL
    }, pmx_ode_error_compile = function(e) e)
    if (!is.null(e)) refused[[name]] <- e$construct
  }
  expect_identical(refused, c(lib_tgi_no_sat_expo = "ifelse"))
})

test_that("a linCmt() parameter assigned after linCmt() is refused (#52)", {
  err <- expect_compile_error("v <- 10\ncl <- 1\ncp <- linCmt()\ncl <- 5", "cl <-",
                              "before linCmt()")
  expect_identical(err$line, 4L)
  expect_compile_error("v <- 10\ncl <- 1\ncp <- linCmt()\nv <- 20", "v <-")
  expect_compile_error("v <- 10\ncl <- 1\ncp <- linCmt()\nif (a > 0) cl <- 5", "cl <-")
  expect_compile_error("V <- 10\nk <- 1\ncp <- linCmt()\nV <- 5", "V <-")
  # Assigned twice before it is fine: the closed form and the expanded ODEs
  # both read the last value.
  m <- pmx_ode_model("v <- 10\ncl <- 5\ncl <- 1\ncp <- linCmt()")
  got <- pmx_ode_solve(m, pmx_ode_events(amt = 100, cmt = "central", time = 1:2))
  expect_equal(got$central, 100 * exp(-0.1 * 1:2), tolerance = 1e-13)
})

test_that("linCmt() inside an if is refused (#53)", {
  err <- expect_compile_error(
    "cl <- 1\nv <- 10\nd/dt(x) <- -x\nif (a > 0) cp <- linCmt() else cp <- 7",
    "linCmt()", "name <- linCmt()"
  )
  expect_identical(err$line, 4L)
  expect_compile_error("cl <- 1\nv <- 10\nif (a > 0) {\n  cp <- linCmt()\n}", "linCmt()")
  # The same top-level-only search found an assignment to a compartment
  # inside an if but not its statement.
  err <- expect_compile_error("d/dt(x) <- -k * x\nif (a > 0) x <- 2", "x <-", "x(0)")
  expect_identical(err$line, 2L)
})

test_that("reserved names and the result's columns are refused as compartments and outputs (#54)", {
  for (name in c("t", "time", "pi", "id")) {
    expect_compile_error(paste0("d/dt(", name, ") <- -k * ", name), paste0("d/dt(", name, ")"))
    expect_compile_error(paste0("cmt(", name, ")\nd/dt(x) <- -k * x"), paste0("cmt(", name, ")"))
  }
  expect_compile_error("d/dt(x) <- -k * x\nid <- x * 2", "id <-")
  expect_compile_error("cl <- 1\nv <- 10\nid <- linCmt()", "id <-")
  # The compiler's own names for derivatives and dosing: `.d.x` is x's
  # derivative, `.f.x` its bioavailability.
  for (name in c(".d.x", ".lag.x", ".f.x", ".rate.x", ".dur.x", ".init.x")) {
    expect_compile_error(paste0("d/dt(x) <- -k * x\n", name, " <- 2"), paste0(name, " <-"))
  }
  expect_compile_error("d/dt(.d.x) <- -k * .d.x", "d/dt(.d.x)")
  # A name that only starts with a dot is the model's.
  m <- pmx_ode_model("d/dt(x) <- -k * x\n.y <- 2 * x")
  got <- pmx_ode_solve(m, pmx_ode_events(amt = 10, time = 1), c(k = 0.5))
  expect_equal(got$.y, 20 * exp(-0.5), tolerance = 1e-5)
})

test_that("an incomplete linCmt() set, an empty model and an unbraced one are compile errors (#59)", {
  incomplete <- c(
    "cl <- 1\nv <- 10\nq <- 2\ncp <- linCmt()",
    "cl <- 1\nv <- 10\nq2 <- 2\nvp2 <- 30\ncp <- linCmt()",
    "cl <- 1\nv <- 10\nq <- 2\nvp <- 20\nq2 <- 2\ncp <- linCmt()",
    "cl <- 1\nv <- 10\nq <- 2\nvp <- 20\nvp2 <- 30\ncp <- linCmt()",
    "cl <- 1\nv <- 10\nq <- 2\nvss <- 20\ncp <- linCmt()",
    "k <- 1\nv <- 10\nk12 <- 2\ncp <- linCmt()",
    "k <- 1\nv <- 10\nk21 <- 2\ncp <- linCmt()",
    "k <- 1\nv <- 10\nk12 <- 2\nk21 <- 1\nk13 <- 2\ncp <- linCmt()",
    "k <- 1\nv <- 10\nk13 <- 2\nk31 <- 1\ncp <- linCmt()"
  )
  for (text in incomplete) {
    err <- expect_compile_error(text, "linCmt()")
    expect_identical(err$line, 1L + lengths(regmatches(text, gregexpr("\n", text))),
                     label = text)
  }
  for (empty in list("", character(), quote({}), "\n# nothing\n")) {
    err <- expect_error(pmx_ode_model(empty), class = "pmx_ode_error_compile")
    expect_identical(err$construct, "model")
  }
  expect_error(pmx_ode_model({}), class = "pmx_ode_error_compile")
  err <- expect_error(pmx_ode_model(d/dt(x) <- -k * x), class = "pmx_ode_error_compile")
  expect_identical(err$construct, "model")
  expect_match(err$alternative, "{", fixed = TRUE)
})

test_that("a linCmt() set that mixes parameterisations is refused (#60)", {
  mixed <- c(
    "cl <- 1\nv <- 10\nk <- 3\ncp <- linCmt()",
    "k <- 1\nv <- 10\nq <- 2\nvp <- 20\ncp <- linCmt()",
    "k <- 1\nv <- 10\nk12 <- 2\nk21 <- 1\nvp <- 20\ncp <- linCmt()",
    "cl <- 1\nv <- 10\nk12 <- 2\nk21 <- 1\ncp <- linCmt()",
    "cl <- 1\nv <- 10\nq <- 2\nvp <- 20\nk13 <- 2\nk31 <- 1\ncp <- linCmt()",
    "cl <- 1\nv <- 10\nvp <- 20\ncp <- linCmt()"
  )
  for (text in mixed) expect_compile_error(text, "linCmt()")
  # Each set alone is fine: micro-constants, k = cl / v = 0.1 either way.
  for (text in c("k <- 0.1\nv <- 10\ncp <- linCmt()", "cl <- 1\nv <- 10\ncp <- linCmt()")) {
    got <- pmx_ode_solve(pmx_ode_model(text),
                         pmx_ode_events(amt = 100, cmt = "central", time = 1:2))
    expect_equal(got$central, 100 * exp(-0.1 * 1:2), tolerance = 1e-13, label = text)
  }
})
