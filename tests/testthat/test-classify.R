# The classifier (design §4.1) against labels written by reading each model;
# the labels and their reasons are in helper-compile.R.


test_that("each corpus model's class is its hand label", {
  texts <- corpus_model_texts()
  for (name in names(hand_labels)) {
    expect_identical(pmx_ode_model(texts[[name]])$class, hand_labels[[name]],
                     label = name)
  }
  # Every corpus model the compiler accepts has a label.
  accepted <- setdiff(names(texts), "lib_tgi_no_sat_expo")
  expect_setequal(names(hand_labels), accepted)
})

test_that("each rule of the classifier", {
  cls <- function(text) pmx_ode_model(text)$class
  expect_identical(cls("d/dt(x) <- -k * x"), "linear")
  expect_identical(cls("d/dt(x) <- -k * x + r"), "linear")
  expect_identical(cls("d/dt(x) <- -x / v"), "linear")
  expect_identical(cls("d/dt(x) <- -x * x"), "general")
  expect_identical(cls("d/dt(x) <- -v / x"), "general")
  expect_identical(cls("d/dt(x) <- -exp(x)"), "general")
  expect_identical(cls("d/dt(x) <- -k * t * x"), "general")
  expect_identical(cls("c <- x / v\nd/dt(x) <- -k * c"), "linear")
  expect_identical(cls("c <- x / v\nd/dt(x) <- -c * c"), "general")
  expect_identical(cls("if (k > 1) a <- 1 else a <- 2\nd/dt(x) <- -a * x"), "linear")
  expect_identical(cls("if (x > 1) a <- 1 else a <- 2\nd/dt(x) <- -a * x"), "general")
  expect_identical(cls("cl <- 1\nv <- 2\ncp <- linCmt()"), "closed-form")
  expect_identical(cls("cl <- 1\nv <- 2\ncp <- linCmt()\nd/dt(e) <- k * (cp - e)"), "linear")
  expect_identical(cls("cl <- 1\nv <- 2\ncp <- linCmt()\nd/dt(e) <- k * cp * e"), "general")
})

test_that("an if's branches both count toward a local's kind (#42)", {
  # dC/dt = -C^2 from 10: C(t) = 10 / (1 + 10 t), when `a` is the state.
  t <- c(0.5, 1, 2)
  exact <- 10 / (1 + 10 * t)
  ev <- pmx_ode_events(amt = 10, cmt = "central", time = t)
  models <- list(
    list(text = "if (flag > 0) a <- central else a <- 1\nd/dt(central) <- -a * central",
         flag = 1),
    list(text = "a <- central\nif (flag > 0) a <- 1\nd/dt(central) <- -a * central",
         flag = 0)
  )
  for (s in models) {
    m <- pmx_ode_model(s$text)
    expect_identical(m$class, "general", label = s$text)
    got <- pmx_ode_solve(m, ev, c(flag = s$flag))$central
    expect_equal(got, exact, tolerance = 1e-5, label = s$text)
    tight <- pmx_ode_solve(with_solver(m, method = "dopri5", rtol = 1e-12, atol = 1e-14),
                           ev, c(flag = s$flag))$central
    expect_equal(tight, exact, tolerance = 1e-10, label = s$text)
  }
})

test_that("a derivative inside an if counts in a linCmt() model (#53)", {
  m <- pmx_ode_model(paste(
    "cl <- 1\nv <- 10\ncp <- linCmt()",
    "if (flag > 0) {\n  d/dt(eff) <- keo * (cp - eff)\n} else {\n  d/dt(eff) <- 0\n}",
    sep = "\n"
  ))
  expect_identical(m$class, "linear")
  # cp = 10 e^(-t / 10) and eff' = keo (cp - eff) from 0.
  t <- c(1, 2, 4)
  keo <- 0.5
  exact <- keo * 10 / (keo - 0.1) * (exp(-0.1 * t) - exp(-keo * t))
  ev <- pmx_ode_events(amt = 100, cmt = "central", time = t)
  got <- pmx_ode_solve(m, ev, c(flag = 1, keo = keo))
  expect_equal(got$eff, exact, tolerance = 1e-10)
  expect_equal(got$central, 100 * exp(-0.1 * t), tolerance = 1e-12)
  expect_identical(pmx_ode_solve(m, ev, c(flag = 0, keo = keo))$eff, c(0, 0, 0))
})
