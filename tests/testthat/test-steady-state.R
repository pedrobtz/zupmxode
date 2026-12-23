# Steady state for models with no closed form (design §4.2): repeated
# dosing until the state before a dose stops moving, with a cap.

test_that("a general model's steady state is where repeated dosing goes", {
  m <- with_solver(pmx_ode_model("cp <- central / v\nd/dt(central) <- -vmax * cp / (km + cp)"),
                   rtol = 1e-10, atol = 1e-12)
  p <- c(v = 20, vmax = 10, km = 2)
  ss <- pmx_ode_solve(m, pmx_ode_events(amt = 100, ii = 24, ss = 1L, cmt = "central",
                                         time = c(0, 6, 23.9)), p)
  long <- pmx_ode_solve(m, pmx_ode_events(amt = 100, ii = 24, addl = 299, cmt = "central",
                                           time = 299 * 24 + c(0, 6, 23.9)), p)
  expect_equal(ss$central, long$central, tolerance = 1e-7)
})

test_that("the cap: converging on the last interval allowed is no warning", {
  # LSODA: a linear model would take the matrix exponential, whose steady
  # state is solved directly, with no intervals to count.
  m <- pmx_ode_method(pmx_ode_model("d/dt(central) <- -k * central"), "lsoda")
  ev <- pmx_ode_events(amt = 100, ii = 12, ss = 1L, cmt = "central", time = 1)
  warns <- function(cap) {
    w <- FALSE
    withCallingHandlers(
      pmx_ode_solve(with_solver(m, ss_cap = cap), ev, c(k = 0.05)),
      pmx_ode_warning_steady_state = function(cnd) {
        w <<- TRUE
        invokeRestart("muffleWarning")
      }
    )
    w
  }
  # The fewest intervals that converge, found from below.
  cap <- 1
  while (warns(cap) && cap < 200) cap <- cap + 1
  expect_lt(cap, 200)
  expect_false(warns(cap))
  expect_true(warns(cap - 1))
  # The steady state there is the closed form's, within ss_tol's reach.
  closed <- pmx_ode_solve(pmx_ode_model("k <- tk\nv <- 1\ncp <- linCmt()"), ev, c(tk = 0.05))
  got <- pmx_ode_solve(with_solver(m, ss_cap = cap, rtol = 1e-10, atol = 1e-12), ev, c(k = 0.05))
  expect_equal(got$central, closed$central, tolerance = 1e-6)
})

test_that("a steady-state infusion longer than its interval is refused at its row (#43)", {
  # Before #43 each solver gave its own wrong trough for AMT 100 at RATE 10
  # (10 h) every 5 h, k = 0.1: closed 264.87, expm 160.65, lsoda and dopri5
  # 100; the explicit doses' trough is 200.
  m <- pmx_ode_model("cl <- exp(tcl)\nv <- exp(tv)\nf(central) <- fc\ncp <- linCmt()")
  p <- c(tcl = log(1), tv = log(10), fc = 1)
  ss <- function(...) {
    d <- data.frame(ID = 1, TIME = c(0, 0), EVID = c(1, 0), AMT = c(100, 0), CMT = 1,
                    RATE = c(10, 0), II = c(5, 0), SS = c(1, 0))
    over <- list(...)
    for (k in names(over)) d[[k]][1] <- over[[k]]
    d
  }
  for (meth in c("closed", "expm", "lsoda", "dopri5")) {
    mm <- pmx_ode_method(m, meth)
    for (d in list(ss(), ss(SS = 2), ss(RATE = 0, DUR = 10))) {
      err <- expect_error(pmx_ode_solve(mm, d, p), class = "pmx_ode_error_events")
      expect_identical(err$row, 1L, label = meth)
      expect_match(err$rule, "SS", fixed = TRUE, label = meth)
    }
    # Bioavailability lengthens a given RATE's infusion (design §6.2):
    # 40 at RATE 10 is 4 h, under II 5, until F = 2 makes it 8 h.
    expect_no_error(pmx_ode_solve(mm, ss(AMT = 40), p))
    err <- expect_error(pmx_ode_solve(mm, ss(AMT = 40), replace(p, "fc", 2)),
                        class = "pmx_ode_error_events")
    expect_identical(err$row, 1L, label = meth)
    # An infusion as long as its interval is a constant input: rate / k.
    got <- pmx_ode_solve(mm, ss(AMT = 50), p)$central
    expect_equal(got, 100, tolerance = 1e-6, label = meth)
  }
})

test_that("a model's dur() under its interval is solved, at any placeholder (#43)", {
  # The count that sizes the arenas runs before pre gives dur(): it must
  # not refuse what the subject's own values allow.
  m <- pmx_ode_model("dur(central) <- d0\nd/dt(central) <- -k * central")
  p <- c(d0 = 0.5, k = 0.1)
  ss <- data.frame(ID = 1, TIME = c(0, 0.79), EVID = c(1, 0), AMT = c(10, 0), CMT = 1,
                   RATE = c(-2, 0), II = c(0.8, 0), SS = c(1, 0))
  long <- data.frame(ID = 1, TIME = c(0, 400 * 0.8 + 0.79), EVID = c(1, 0),
                     AMT = c(10, 0), CMT = 1, RATE = c(-2, 0), II = c(0.8, 0),
                     ADDL = c(400, 0))
  want <- pmx_ode_solve(pmx_ode_method(m, "expm"), long, p)$central
  for (meth in c("expm", "lsoda", "dopri5")) {
    mm <- with_solver(pmx_ode_method(m, meth), rtol = 1e-10, atol = 1e-12)
    expect_equal(pmx_ode_solve(mm, ss, p)$central, want, tolerance = 1e-6, label = meth)
  }
  # A prepared subject is counted before pre too (src/zpx_api.c).
  mm <- pmx_ode_method(m, "expm")
  subs <- pmx_ode_subjects(mm, ss)
  r <- pmx_ode_subject_eval(mm, subs[[1]], p[attr(subs, "theta")],
                            sigma = list(central = add(1)))
  expect_identical(r$pred, pmx_ode_solve(mm, ss, p)$central)
  p[["d0"]] <- 0.9
  err <- expect_error(pmx_ode_solve(m, ss, p), class = "pmx_ode_error_events")
  expect_identical(err$row, 1L)
})
