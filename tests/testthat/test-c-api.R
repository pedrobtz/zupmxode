# The C API's refusals (design §4.6, §8): a bad call returns its status
# code and never raises an R error; and the R wrapper's own refusals.

test_that("bad calls return their status codes, never an R error", {
  m <- thread_models()$general
  big <- pmx_ode_subjects(m, population_events(1))
  small <- pmx_ode_subjects(m, population_events(1, times = 1))
  want <- c(ok = 0L, version = 16L, version0 = 16L, buffer = 18L, arena = 19L, null = 17L,
            null_theta = 17L, output = 17L, output_neg = 17L, error_model = 17L, sd = 17L,
            sd_nan = 17L, method = 17L, method_range = 17L)
  for (what in names(want)) {
    expect_no_error(st <- test_c_api(m, big[[1]], small[[1]], what))
    expect_identical(st, want[[what]], label = what)
  }
  # A subject of another model with the same dimensions, in this model's arena.
  other <- pmx_ode_model("d/dt(depot) <- -ka * depot\nd/dt(central) <- ka * depot - vmax * central / (km + central) * wt / 71")
  foreign <- pmx_ode_subjects(other, population_events(1, times = 1))
  expect_identical(test_c_api(m, big[[1]], foreign[[1]], "other_model"), 17L)
  # Each code has its own description.
  msgs <- vapply(c(0:2, 16:21), function(s) .Call(zpx_status_message_r, s), "")
  expect_false(anyDuplicated(msgs) > 0)
  expect_identical(.Call(zpx_status_message_r, 99L), "unknown status")
})

test_that("an arena made for another model is refused, with its status (#64)", {
  # The same text compiled twice: two models with one IR, so a subject of
  # either passes the fingerprint check and only the arena's model differs.
  text <- "d/dt(depot) <- -ka * depot\nd/dt(central) <- ka * depot - vmax * central / (km + central) * wt / 70"
  a <- pmx_ode_model(text)
  b <- pmx_ode_model(text)
  subs <- pmx_ode_subjects(a, population_events(1))
  expect_identical(test_c_api(a, subs[[1]], list(ptr = model_ptr(a)), "arena_model"), 0L)
  expect_no_error(st <- test_c_api(a, subs[[1]], list(ptr = model_ptr(b)), "arena_model"))
  expect_identical(st, 19L)
})

test_that("a steady state that does not converge: status 2 in C, a warning in R (#64)", {
  # LSODA, so the steady state is found by dosing interval after interval;
  # one interval allowed cannot reach it (test-steady-state.R).
  m <- with_solver(pmx_ode_method(pmx_ode_model("d/dt(central) <- -k * central"), "lsoda"),
                   ss_cap = 1)
  ev <- pmx_ode_events(amt = 100, ii = 12, ss = 1L, cmt = "central", time = c(1, 6))
  subs <- pmx_ode_subjects(m, ev)
  got <- test_eval_threads(m, subs, c(k = 0.05), numeric(), list(central = add(1)), 1L)
  expect_identical(got$status, 2L)
  # The predictions are still written: those of pmx_ode_solve(), which
  # warns the same way.
  expect_warning(want <- pmx_ode_solve(m, ev, c(k = 0.05)), class = "pmx_ode_warning_steady_state")
  expect_identical(got$pred[[1]], want$central)
  expect_warning(r <- pmx_ode_subject_eval(m, subs[[1]], c(k = 0.05), sigma = list(central = add(1))),
                 class = "pmx_ode_warning_steady_state")
  expect_identical(r$pred, want$central)
  # Converged, there is no status and no warning.
  ok <- with_solver(m, ss_cap = 1000)
  subs_ok <- pmx_ode_subjects(ok, ev)
  expect_identical(test_eval_threads(ok, subs_ok, c(k = 0.05), numeric(), list(central = add(1)),
                                     1L)$status, 0L)
  expect_no_warning(pmx_ode_subject_eval(ok, subs_ok[[1]], c(k = 0.05),
                                         sigma = list(central = add(1))))
})

test_that("a subject prepared for another model is refused", {
  a <- thread_models()$general
  b <- thread_models()$linear
  subs <- pmx_ode_subjects(a, population_events(1))
  expect_error(pmx_ode_subject_eval(b, subs[[1]], c(ka = 1, k = 1), sigma = list(central = add(1))),
               class = "pmx_ode_error_argument")
  # Same compartments, parameters and outputs, other equations.
  c2 <- pmx_ode_model("d/dt(depot) <- -ka * depot\nd/dt(central) <- ka * depot - vmax * central / (km + central) * wt / 71")
  expect_error(pmx_ode_subject_eval(c2, subs[[1]], c(ka = 1, vmax = 1, km = 1),
                                    sigma = list(central = add(1))),
               class = "pmx_ode_error_argument")
  # The same model on the other tier is the same model.
  for (tier in available_tiers()) {
    r <- pmx_ode_subject_eval(pmx_ode_tier(a, tier), subs[[1]], c(ka = 0.8, vmax = 10, km = 2),
                              sigma = list(central = add(1)))
    expect_identical(r$pred, pmx_ode_solve(a, population_events(1), c(ka = 0.8, vmax = 10, km = 2))$central)
  }
})

test_that("a subject saved and loaded again must be prepared again", {
  m <- thread_models()$general
  subs <- pmx_ode_subjects(m, population_events(1))
  path <- withr::local_tempfile(fileext = ".rds")
  saveRDS(subs, path)
  back <- readRDS(path)
  expect_error(pmx_ode_subject_eval(m, back[[1]], c(ka = 0.8, vmax = 10, km = 2),
                                    sigma = list(central = add(1))),
               class = "pmx_ode_error_argument")
  # The original still works, twice, with the same bits.
  r1 <- pmx_ode_subject_eval(m, subs[[1]], c(ka = 0.8, vmax = 10, km = 2), sigma = list(central = add(1)))
  r2 <- pmx_ode_subject_eval(m, subs[[1]], c(ka = 0.8, vmax = 10, km = 2), sigma = list(central = add(1)))
  expect_identical(r1, r2)
})

test_that("a subject outlives the model object it was prepared with", {
  subs <- local({
    m <- thread_models()$general
    pmx_ode_subjects(m, population_events(1))
  })
  gc()
  m <- thread_models()$general
  r <- pmx_ode_subject_eval(m, subs[[1]], c(ka = 0.8, vmax = 10, km = 2), sigma = list(central = add(1)))
  expect_identical(r$pred, pmx_ode_solve(m, population_events(1), c(ka = 0.8, vmax = 10, km = 2))$central)
})

test_that("pmx_ode_subjects() and pmx_ode_subject_eval() refuse bad arguments", {
  m <- sim_model()
  ev <- sim_events()
  bad <- function(expr) expect_error(expr, class = "pmx_ode_error_argument")
  bad(pmx_ode_subjects("m", ev))
  bad(pmx_ode_subjects(m, ev, eta = "nope"))
  bad(pmx_ode_subjects(m, ev, eta = c("eta.cl", "eta.cl")))
  bad(pmx_ode_subjects(m, ev, eta = NA_character_))
  ev2 <- ev
  ev2$eta.cl <- 0
  bad(pmx_ode_subjects(m, ev2, eta = "eta.cl"))
  subs <- pmx_ode_subjects(m, ev)
  s <- subs[[1]]
  eta <- c(eta.cl = 0, eta.v = 0)
  ok <- function(...) {
    args <- utils::modifyList(list(model = m, subject = s, theta = sim_theta(), eta = eta,
                                   sigma = list(cp = add(1))), list(...))
    do.call(pmx_ode_subject_eval, args)
  }
  expect_no_error(ok())
  bad(ok(model = "m"))
  bad(ok(subject = "s"))
  bad(ok(theta = sim_theta()[1:2]))
  bad(ok(theta = unname(sim_theta())))
  bad(ok(theta = c(tcl = 0, tv = 3, nope = 1)))
  bad(ok(eta = c(eta.cl = 0)))
  bad(ok(eta = "a"))
  bad(ok(sigma = list(cp = add(1), central = add(1))))
  bad(ok(sigma = list(nope = add(1))))
  bad(ok(tol = c(1e-6)))
  bad(ok(tol = c(-1, 1e-6)))
  bad(ok(tol = c(NA, 1e-6)))
  # A covariate-split: wt in the table is not theta.
  mc <- thread_models()$closed
  sc <- pmx_ode_subjects(mc, population_events(1))
  expect_identical(attr(sc, "theta"), c("tcl", "tv", "tka"))
  expect_identical(attr(sc, "eta"), character())
})

test_that("each solve failure has its own status code (#50)", {
  # Before #50 every failure of the solve was ZUPMXODE_E_MODEL (21), out
  # of memory included, so an estimator could not tell it from a model
  # whose rate constants are not positive.
  ms <- thread_models()
  sub <- function(m) pmx_ode_subjects(m, population_events(1))[[1]]
  # The closed form's rates: cl = theta (-1 here) is not positive.
  closed <- sub(ms$closed)
  expect_identical(test_c_api(ms$closed, closed, closed, "theta_neg"), 21L)
  # The matrix exponential's matrix not finite (theta Inf) is a solver
  # failure of the subject, NaN from there (#46).
  linear <- sub(ms$linear)
  expect_identical(test_c_api(ms$linear, linear, linear, "theta_inf"), 1L)
  # A failed allocation cannot be made here: each failure class is mapped
  # to its status as the solve reports it. LSODA's workspace is out of
  # memory (22), a timeline past the arena the arena's (19), a method
  # the subject cannot take a bad argument (17), the closed form's spec
  # or rates the model's (21).
  general <- sub(ms$general)
  want <- c(cause_no_memory = 22L, cause_arena = 19L, cause_method = 17L, cause_model = 21L,
            cause_events = 20L, cause_failed = 1L)
  for (what in names(want)) {
    expect_identical(test_c_api(ms$general, general, general, what), want[[what]], label = what)
  }
  msgs <- vapply(c(0:2, 16:22), function(s) .Call(zpx_status_message_r, s), "")
  expect_false(anyDuplicated(msgs) > 0)
})
