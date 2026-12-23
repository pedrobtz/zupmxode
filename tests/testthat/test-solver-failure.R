# A solver failure (design §8): NA for the subject from where it failed,
# a warning naming the subject and the time, the other subjects intact.

test_that("a subject whose model breaks down is NA from there; the others are solved", {
  # The derivative is NaN once t passes tend: no solver can go on. (A
  # finite-time blow-up such as dx/dt = x^2 is not a test both solvers
  # see: LSODA can step over the pole and report success.)
  m <- pmx_ode_model("d/dt(x) <- -x * sqrt(tend - t)")
  ev <- rbind(cbind(pmx_ode_events(amt = 1, cmt = "x", time = c(0.5, 2, 3), id = 1), tend = 1),
              cbind(pmx_ode_events(amt = 1, cmt = "x", time = c(0.5, 2, 3), id = 2), tend = 10))
  for (method in names(solver_codes)) {
    w <- NULL
    got <- withCallingHandlers(
      pmx_ode_solve(with_solver(m, method = method), ev, double()),
      pmx_ode_warning_solver = function(cnd) {
        w <<- cnd
        invokeRestart("muffleWarning")
      }
    )
    expect_false(is.null(w), label = method)
    expect_identical(w$id, 1)
    # Dormand-Prince stops where its steps fail, just past 1; LSODA runs on
    # with NaN to the end of the interval it was given: (0.5, 2] either way.
    expect_true(w$time >= 0.5 && w$time <= 2, label = paste(method, w$time))
    # x(t) = exp(-2/3 (tend^1.5 - (tend - t)^1.5)) while t <= tend.
    exact <- function(t, tend) exp(-2 / 3 * (tend^1.5 - (tend - t)^1.5))
    one <- got[got$id == 1, ]
    expect_equal(one$x[1], exact(0.5, 1), tolerance = 1e-5)
    expect_true(all(is.na(one$x[2:3])), label = method)
    two <- got[got$id == 2, ]
    expect_equal(two$x, exact(c(0.5, 2, 3), 10), tolerance = 1e-5)
  }
})

test_that("a general solver failing inside a steady state is NA from its row (#67)", {
  # The steady state's intervals run from 0 to II in their own time, so
  # with tend = 5 and II = 12 the derivative is NaN within the first.
  m <- pmx_ode_model("d/dt(x) <- -k * x * x * sqrt(tend - t)")
  one <- function(id, tend) {
    data.frame(ID = id, TIME = c(0, 1, 2, 5), EVID = c(0, 1, 0, 0), AMT = c(0, 1, 0, 0),
               CMT = 1, II = c(0, 12, 0, 0), SS = c(0, 1, 0, 0), tend = tend, k = 0.1)
  }
  ev <- rbind(one(1, 5), one(2, 100))
  for (method in names(solver_codes)) {
    mm <- with_solver(m, method = method)
    w <- list()
    got <- withCallingHandlers(pmx_ode_solve(mm, ev), pmx_ode_warning_solver = function(cnd) {
      w[[length(w) + 1L]] <<- cnd
      invokeRestart("muffleWarning")
    })
    expect_length(w, 1L)
    expect_identical(w[[1]]$id, 1, label = method)
    # The steady state's record, at the dose's time.
    expect_identical(w[[1]]$time, 1, label = method)
    s1 <- got[got$id == 1, ]
    expect_identical(s1$x[1], 0, label = method)
    expect_true(all(is.na(s1$x[2:3])), label = method)
    # The other subject is what it is solved alone.
    alone <- suppressWarnings(pmx_ode_solve(mm, ev[ev$ID == 2, ]))
    expect_identical(got$x[got$id == 2], alone$x, label = method)
    expect_true(all(is.finite(alone$x)), label = method)
  }
})
