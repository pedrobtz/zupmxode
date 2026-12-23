# Event-table errors (design §8): each names the row and the rule, as
# pmx_ode_error_events.

test_that("each rule is refused at its row", {
  cases <- list(
    list(TIME = c(0, 2, 1), EVID = 0, AMT = 0, CMT = 1, row = 3L, rule = "TIME"),
    list(TIME = c(0, NaN), EVID = 0, AMT = 0, CMT = 1, row = 2L, rule = "TIME"),
    list(TIME = 0:1, EVID = c(0, 7), AMT = 0, CMT = 1, row = 2L, rule = "EVID"),
    list(TIME = 0:1, EVID = c(0, 0), AMT = c(0, 5), CMT = 1, row = 2L, rule = "AMT"),
    list(TIME = 0, EVID = 1, AMT = -1, CMT = 1, row = 1L, rule = "AMT"),
    list(TIME = 0, EVID = 1, AMT = 1, CMT = 3, row = 1L, rule = "CMT"),
    list(TIME = 0, EVID = 1, AMT = 1, CMT = 1, RATE = -3, row = 1L, rule = "RATE"),
    list(TIME = 0, EVID = 1, AMT = 1, CMT = 2, RATE = -1, row = 1L, rule = "rate()"),
    list(TIME = 0, EVID = 1, AMT = 1, CMT = 2, RATE = -2, row = 1L, rule = "dur()"),
    list(TIME = 0, EVID = 1, AMT = 1, CMT = 1, RATE = 1, DUR = 2, row = 1L, rule = "DUR"),
    list(TIME = 0, EVID = 1, AMT = 1, CMT = 1, ADDL = 3, row = 1L, rule = "ADDL"),
    list(TIME = 0, EVID = 1, AMT = 1, CMT = 1, II = -1, row = 1L, rule = "II"),
    list(TIME = 0, EVID = 1, AMT = 1, CMT = 1, SS = 1, row = 1L, rule = "SS"),
    list(TIME = 0, EVID = 0, AMT = 0, CMT = 1, SS = 1, II = 12, row = 1L, rule = "SS")
  )
  for (cs in cases) {
    row <- cs$row
    rule <- cs$rule
    cs$row <- NULL
    cs$rule <- NULL
    err <- do.call(bad, cs)
    expect_identical(err$row, row, label = rule)
    expect_match(err$rule, rule, fixed = TRUE, label = rule)
  }
})

test_that("the model's lag and bioavailability are checked at the dose", {
  d <- data.frame(TIME = 0, EVID = 1, AMT = 1, CMT = "depot")
  expect_identical(bad(TIME = 0, EVID = 1, AMT = 1, CMT = 1,
                       params = sched_params(lag = -1))$row, 1L)
  expect_identical(bad(TIME = 0, EVID = 1, AMT = 1, CMT = 1,
                       params = sched_params(fdepot = NaN))$row, 1L)
})

test_that("an unknown compartment name names the model's compartments", {
  err <- bad(TIME = 0, EVID = 1, AMT = 1, CMT = "gut")
  expect_match(err$rule, "depot, central", fixed = TRUE)
})

test_that("a missing column value and a missing TIME column are refused", {
  err <- bad(TIME = c(0, 1), EVID = 0, AMT = c(0, NA), CMT = 1)
  expect_identical(err$row, 2L)
  expect_error(sched_timeline(sched_model(), data.frame(EVID = 0), sched_params()),
               class = "pmx_ode_error_events")
  expect_error(sched_timeline(sched_model(), data.frame(TIME = 0, AMT = "a"),
                              sched_params()), class = "pmx_ode_error_events")
})

test_that("parameters the model needs and the table does not carry are an error", {
  d <- data.frame(TIME = 0, EVID = 0, AMT = 0, CMT = 1)
  expect_error(sched_timeline(sched_model(), d, c(ka = 1)),
               class = "pmx_ode_error_argument")
  expect_error(sched_timeline(sched_model(), list(), sched_params()),
               class = "pmx_ode_error_argument")
  two <- data.frame(ID = 1:2, TIME = 0, EVID = 0, AMT = 0, CMT = 1)
  expect_error(sched_timeline(sched_model(), two, sched_params()),
               class = "pmx_ode_error_argument")
})

test_that("the C entry refuses columns of the wrong type or length", {
  d <- c(0, 1)
  i <- c(0L, 0L)
  args <- list(d, i, d, i, d, d, d, i, i, d, d, d, d, 2L)
  expect_error(do.call(.Call, c(list(zpx_schedule_r), replace(args, 1, list(1:2)))),
               "bad double column")
  expect_error(do.call(.Call, c(list(zpx_schedule_r), replace(args, 2, list(c(0, 0))))),
               "bad integer column")
  expect_error(do.call(.Call, c(list(zpx_schedule_r), replace(args, 3, list(0)))),
               "bad double column")
})

test_that("a missing ID is refused at its row by pmx_ode_solve() and pmx_ode_subjects() (#57)", {
  m <- pmx_ode_model("d/dt(central) <- -k * central\ncp <- central")
  base <- data.frame(ID = c(1, 1, 2, 2), TIME = c(0, 1, 0, 1), AMT = c(10, 0, 10, 0))
  cases <- list(
    list(id = c(NA, NA, 2, 2), row = 1L),
    list(id = c(1, 1, 2, NA), row = 4L),
    list(id = c(1, NaN, 2, 2), row = 2L),
    list(id = c("a", "a", NA, "b"), row = 3L)
  )
  for (cs in cases) {
    d <- base
    d$ID <- cs$id
    err <- expect_error(pmx_ode_solve(m, d, c(k = 0.1)), class = "pmx_ode_error_events")
    expect_identical(err$row, cs$row)
    err <- expect_error(pmx_ode_subjects(m, d), class = "pmx_ode_error_events")
    expect_identical(err$row, cs$row)
  }
  # pmx_ode_sim() too, before it copies one subject n times.
  d <- base[1:2, ]
  d$ID <- NA
  for (n in list(NULL, 3)) {
    err <- expect_error(pmx_ode_sim(m, d, theta = c(k = 0.1), n = n),
                        class = "pmx_ode_error_events")
    expect_identical(err$row, 1L)
  }
})

test_that("repeated parameter names are refused (#58)", {
  m <- pmx_ode_model("d/dt(central) <- -k * central\ncp <- central")
  ev <- pmx_ode_events(amt = 10, time = 1)
  expect_error(pmx_ode_solve(m, ev, c(k = 1, k = 2)), class = "pmx_ode_error_argument")
  expect_error(pmx_ode_solve(m, ev, c(k = 1, k = 1)), class = "pmx_ode_error_argument")
  expect_error(pmx_ode_sim(m, ev, theta = c(k = 1, k = 2)), class = "pmx_ode_error_argument")
  # One name once is the value used.
  expect_identical(pmx_ode_solve(m, ev, c(k = 2))$cp, 10 * exp(-2))
})

test_that("event or covariate columns that repeat, in any case, are refused in either order (#58)", {
  m <- pmx_ode_model("d/dt(central) <- -k * central\ncp <- central * wt")
  base <- data.frame(ID = 1, TIME = c(0, 1), EVID = c(1, 0), AMT = c(10, 0), wt = 2)
  extra <- list(
    time = c(0, 5),
    amt = c(5, 0),
    id = c(2, 2),
    Evid = c(1, 0),
    wt = c(3, 3)
  )
  expect_identical(pmx_ode_solve(m, base, c(k = 0.1))$cp, 10 * exp(-0.1) * 2)
  for (col in names(extra)) {
    add <- stats::setNames(data.frame(extra[[col]]), col)
    for (d in list(cbind(base, add), cbind(add, base))) {
      err <- expect_error(pmx_ode_solve(m, d, c(k = 0.1)), class = "pmx_ode_error_events",
                          label = col)
      expect_identical(err$row, NA_integer_, label = col)
      expect_error(pmx_ode_subjects(m, d), class = "pmx_ode_error_events", label = col)
    }
  }
})

test_that("a covariate or event column that is not plain numbers is refused on both routes (#47)", {
  m <- pmx_ode_model("d/dt(central) <- -k / wt * central\ncp <- central")
  base <- data.frame(ID = 1, TIME = c(0, 1), EVID = c(1, 0), AMT = c(10, 0), CMT = 1, II = 0,
                     wt = 2)
  not_numbers <- list(
    factor = function(x) factor(x),
    character = function(x) as.character(x),
    Date = function(x) as.Date(x, origin = "1970-01-01"),
    POSIXct = function(x) as.POSIXct(x, origin = "1970-01-01", tz = "UTC"),
    difftime = function(x) as.difftime(x, units = "hours"),
    matrix = function(x) matrix(x, length(x), 2),
    list = function(x) I(as.list(x))
  )
  for (col in c("wt", "TIME", "AMT", "EVID", "CMT", "II", "ID")) {
    for (type in names(not_numbers)) {
      # CMT by name is allowed, as a factor too.
      if (col == "CMT" && type %in% c("factor", "character")) next
      # ID may be any atomic vector.
      if (col == "ID" && !type %in% c("matrix", "list")) next
      d <- base
      d[[col]] <- not_numbers[[type]](d[[col]])
      label <- paste(col, type)
      err <- expect_error(pmx_ode_solve(m, d, c(k = 0.1)), class = "pmx_ode_error_events",
                          label = label)
      expect_identical(err$row, 1L, label = label)
      err <- expect_error(pmx_ode_subjects(m, d), class = "pmx_ode_error_events",
                          label = label)
      expect_identical(err$row, 1L, label = label)
    }
  }
  # Integers and logicals are numbers: the doubles' result.
  want <- pmx_ode_solve(m, base, c(k = 0.1))
  expect_equal(want$cp, 10 * exp(-0.1 / 2), tolerance = 1e-12)
  int <- base
  int[] <- lapply(int, as.integer)
  expect_identical(pmx_ode_solve(m, int, c(k = 0.1))$cp, want$cp)
  expect_identical(pmx_ode_subject_eval(m, pmx_ode_subjects(m, int)[[1]], c(k = 0.1),
                                        sigma = list(cp = add(1)))$pred, want$cp)
  lgl <- base
  lgl$wt <- TRUE
  one <- base
  one$wt <- 1
  expect_identical(pmx_ode_solve(m, lgl, c(k = 0.1)), pmx_ode_solve(m, one, c(k = 0.1)))
})

test_that("pmx_ode_events() refuses arguments that are not plain numbers (#47)", {
  not_numbers <- list(
    factor = factor(c("100", "50")),
    character = c("100", "50"),
    Date = as.Date(c(0, 12), origin = "1970-01-01"),
    POSIXct = as.POSIXct(c(0, 12), origin = "1970-01-01", tz = "UTC"),
    matrix = matrix(c(100, 50), 2, 2),
    list = list(100, 50)
  )
  for (arg in c("amt", "time", "dose_time", "ii", "addl", "rate", "dur", "ss")) {
    for (type in names(not_numbers)) {
      args <- list(amt = c(100, 50), time = c(2, 10))
      args[[arg]] <- not_numbers[[type]]
      expect_error(do.call(pmx_ode_events, args), class = "pmx_ode_error_argument",
                   label = paste(arg, type))
    }
  }
  # Integers are numbers: the doubles' table.
  expect_identical(pmx_ode_events(amt = 100L, dose_time = 0L, time = 2L, ii = 12L, addl = 1),
                   pmx_ode_events(amt = 100, dose_time = 0, time = 2, ii = 12, addl = 1))
})

test_that("EVID, CMT, ADDL and SS must be whole numbers in R's integer range (#48)", {
  m <- pmx_ode_model("d/dt(depot) <- -ka * depot\nd/dt(central) <- ka * depot - k * central")
  p <- c(ka = 1, k = 0.1)
  # Row 2 is a dose with an interval, so each column's value there is read.
  base <- data.frame(TIME = c(0, 0, 50), EVID = c(0, 1, 0), AMT = c(0, 10, 0),
                     CMT = c(1, 1, 2), II = c(0, 12, 0), ADDL = 0, SS = 0)
  big <- .Machine$integer.max + 1
  refused <- list(EVID = c(1.5, 0.5, big, Inf), CMT = c(1.5, 1.9, big, -big),
                  ADDL = c(2.5, 2.9, big, Inf), SS = c(1.5, 0.5, big))
  for (col in names(refused)) {
    for (x in refused[[col]]) {
      d <- base
      d[[col]][2] <- x
      label <- paste(col, x)
      err <- expect_error(sched_timeline(m, d, p), class = "pmx_ode_error_events", label = label)
      expect_identical(err$row, 2L, label = label)
      err <- expect_error(pmx_ode_solve(m, d, p), class = "pmx_ode_error_events", label = label)
      expect_identical(err$row, 2L, label = label)
      err <- expect_error(pmx_ode_subjects(m, d), class = "pmx_ode_error_events", label = label)
      expect_identical(err$row, 2L, label = label)
    }
  }
  # The whole numbers on either side are read as given: the doses written
  # out by hand.
  doses <- function(d) {
    t <- sched_timeline(m, d, p)
    t[t$kind == "bolus", c("time", "cmt")]
  }
  for (addl in c(2, 3)) {
    d <- base
    d$ADDL[2] <- addl
    expect_identical(doses(d)$time, 12 * (0:addl))
  }
  for (cmt in c(1, 2)) {
    d <- base
    d$CMT[2] <- cmt
    expect_identical(doses(d)$cmt, as.integer(cmt))
  }
  d <- base
  d$EVID[2] <- 2
  d$AMT[2] <- 0
  d$II[2] <- 0 # an interval on a record that is not a dose is refused (#49)
  expect_identical(nrow(doses(d)), 0L)
  expect_identical(sched_timeline(m, d, p)$kind, c("obs", "on", "obs"))
  for (ss in c(1, 2)) {
    d <- base
    d$SS[2] <- ss
    expect_identical(sched_timeline(m, d, p)$ss[2], as.integer(ss))
  }
})

test_that("pmx_ode_events() refuses ADDL, SS and CMT that are not whole numbers (#48)", {
  big <- .Machine$integer.max + 1
  for (bad in list(list(addl = 2.5), list(addl = big), list(addl = Inf), list(ss = 1.5),
                   list(ss = big), list(cmt = 1.5), list(cmt = big), list(addl = NA))) {
    expect_error(do.call(pmx_ode_events, c(list(amt = 1, ii = 12), bad)),
                 class = "pmx_ode_error_argument", label = names(bad))
  }
  for (addl in c(2, 3)) {
    e <- pmx_ode_events(amt = 1, ii = 12, addl = addl)
    expect_identical(e$ADDL, as.integer(addl))
  }
  expect_identical(pmx_ode_events(amt = 1, ii = 12, ss = 2)$SS, 2L)
  expect_identical(pmx_ode_events(amt = 1, cmt = 2)$CMT, 2)
})

test_that("ADDL and II on a record that is not a dose are refused at its row (#49)", {
  # Accepted and ignored before #49: the additional doses an observation
  # asks for never happen.
  cases <- list(
    list(EVID = c(1, 0), ADDL = c(0, 3), II = c(0, 12), rule = "ADDL"),
    list(EVID = c(1, 0), II = c(0, 12), rule = "II"),
    list(EVID = c(1, 2), II = c(0, 12), rule = "II"),
    list(EVID = c(1, 3), ADDL = c(0, 1), II = c(0, 12), rule = "ADDL")
  )
  for (cs in cases) {
    rule <- cs$rule
    cs$rule <- NULL
    d <- c(list(TIME = c(0, 1), AMT = c(100, 0), CMT = 2), cs)
    err <- do.call(bad, d)
    expect_identical(err$row, 2L, label = rule)
    expect_match(err$rule, rule, fixed = TRUE, label = rule)
  }
  # The same rule on every solver, at the table's row.
  m <- pmx_ode_model("d/dt(central) <- -k * central")
  ev <- data.frame(ID = 1, TIME = c(0, 1, 2), EVID = c(1, 0, 0), AMT = c(100, 0, 0),
                   CMT = 1, II = c(0, 0, 12), ADDL = c(0, 0, 3))
  for (meth in c("expm", "lsoda", "dopri5")) {
    err <- expect_error(pmx_ode_solve(pmx_ode_method(m, meth), ev, c(k = 0.1)),
                        class = "pmx_ode_error_events")
    expect_identical(err$row, 3L, label = meth)
  }
})
