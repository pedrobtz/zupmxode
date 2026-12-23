# The verifier (src/core/ir.c) is what makes IR safe to lower: each error it
# reports, reached, and each limit straddled at limit - 1, limit and
# limit + 1 (assurance Limits rows).

test_that("a well-formed IR is accepted", {
  expect_identical(verdict(raw_ir())$status, "ok")
  expect_identical(verdict(raw_ir(insn(1, 0, 0, 0, 0), nconst = 1L), 1)$status,
                   "ok")
})

test_that("each kind of malformed IR is refused with its error", {
  msg <- function(code, consts = double()) verdict(code, consts)$message
  expect_match(msg(integer()), "shorter")
  expect_match(msg(raw_ir()[-21]), "shorter")
  x <- raw_ir(); x[1] <- 1L
  expect_match(msg(x), "magic")
  x <- raw_ir(); x[2] <- 0L
  expect_match(msg(x), "version")
  expect_match(msg(raw_ir(ny = -1L)), "count")
  expect_match(msg(c(raw_ir(), 0L)), "length")
  expect_match(msg(raw_ir(nconst = 2L), 1), "constant pool")
  expect_match(msg(raw_ir(insn(99, 0, 0, 0, 0))), "unknown opcode")
  # An operand past its range, one per kind of operand.
  expect_match(msg(raw_ir(insn(8, 1, 0, 0, 0))), "operand")   # register
  expect_match(msg(raw_ir(insn(1, 0, 0, 0, 0))), "operand")   # constant
  expect_match(msg(raw_ir(insn(3, 0, 0, 0, 0))), "operand")   # state
  expect_match(msg(raw_ir(insn(6, 1, 0, 0, 0))), "operand")   # output
  expect_match(msg(raw_ir(insn(20, 0, 15, 0, 0))), "operand") # function
  expect_match(msg(raw_ir(insn(21, 0, 0, 0, 0))), "operand") # 1-arg as 2
  expect_match(msg(raw_ir(insn(8, 0, 0, 0, 1))), "operand")   # unused != 0
  # Jumps: to itself, backward, past the end; forward to the end is fine.
  expect_match(msg(raw_ir(insn(40, 0, 0, 0, 0))), "jump")
  expect_match(msg(raw_ir(insn(8, 0, 0, 0, 0, 40, 0, 0, 0, 0))), "jump")
  expect_match(msg(raw_ir(insn(40, 2, 0, 0, 0))), "jump")
  expect_identical(verdict(raw_ir(insn(40, 1, 0, 0, 0)))$status, "ok")
  expect_match(msg(raw_ir(insn(41, 0, 0, 0, 0))), "jump")
})

test_that("the verdict names the block and instruction", {
  v <- verdict(raw_ir(insn(8, 0, 0, 0, 0, 99, 0, 0, 0, 0)))
  expect_identical(c(v$block, v$insn), c(2L, 1L))
})

test_that("instructions per block: 1e6 is accepted, 1e6 + 1 refused", {
  mov <- c(8L, 0L, 0L, 0L, 0L)
  for (n in c(1e6 - 1, 1e6, 1e6 + 1)) {
    code <- raw_ir()
    code[15] <- as.integer(n)
    code <- c(code, rep(mov, n))
    expect_identical(verdict(code)$status == "ok", n <= 1e6, label = n)
  }
})

test_that("registers per block: 65536 is accepted, 65537 refused", {
  for (n in c(65535L, 65536L, 65537L)) {
    code <- raw_ir(insn(8, n - 1L, 0, 0, 0), nreg = n)
    expect_identical(verdict(code)$status == "ok", n <= 65536L, label = n)
  }
})

test_that("slots: 65536 states, parameters, work and outputs, not 65537", {
  for (n in c(65535L, 65536L, 65537L)) {
    ok <- n <= 65536L
    expect_identical(verdict(raw_ir(ny = n))$status == "ok", ok)
    expect_identical(verdict(raw_ir(npar = n))$status == "ok", ok)
    expect_identical(verdict(raw_ir(nwork = n))$status == "ok", ok)
    expect_identical(verdict(raw_ir(nout = n))$status == "ok", ok)
  }
})

test_that("constants: 1e6 is accepted, 1e6 + 1 refused", {
  for (n in c(1e6 - 1, 1e6, 1e6 + 1)) {
    code <- raw_ir(nconst = as.integer(n))
    expect_identical(verdict(code, double(n))$status == "ok", n <= 1e6,
                     label = n)
  }
})

test_that("what is not an integer and a double vector is refused", {
  expect_identical(.Call(zpx_ir_verify_r, as.double(raw_ir()), double())$status,
                   "ir")
  expect_identical(.Call(zpx_ir_verify_r, raw_ir(), integer())$status, "ir")
})

test_that("the assembler's output is what the verifier accepts", {
  for (hb in list(hb_one_cpt(), hb_branches(), hb_ops())) {
    expect_identical(ir_verify(hb$ir)$status, "ok")
  }
  expect_error(ir_asm(list(rhs = "frob r0")), "unknown IR opcode")
  expect_error(ir_asm(list(rhs = "mov r0")), "takes 2 operands")
  expect_error(ir_asm(list(rhs = "jmp nowhere")), "bad operand")
})

test_that("a constant reaches the IR as its exact bits", {
  # Through text a constant would depend on R's decimal reader, which is
  # not exact under valgrind or on macOS arm64; the compiler writes bits.
  for (x in c(2 / 3, 0.1, pi, -0, 5e-324, .Machine$double.xmax, 1 / 3 * 1e-300)) {
    expect_identical(writeBin(ir_number(ir_bits(x)), raw()), writeBin(x, raw()))
    ir <- ir_asm(list(rhs = paste0("const r0 ", ir_bits(x), "\nstoreo 0 r0")),
                 nout = c(rhs = 1))
    expect_identical(writeBin(ir$consts, raw()), writeBin(x, raw()))
  }
  m <- pmx_ode_model("k <- 2 / 3\nd/dt(x) <- -k * x")
  expect_true(any(vapply(m$ir$consts, identical, NA, 2 / 3)))
  expect_identical(ir_number("0.5"), 0.5)
})

test_that("each block's output length is the buffer the solver gives it (#45)", {
  ev <- pmx_ode_events(amt = 100, cmt = 1L, time = c(1, 5, 10))
  exact <- 100 * exp(-0.1 * c(1, 5, 10))
  # The honest shape solves.
  m <- restored_with(shaped_ir())
  for (meth in c("expm", "lsoda", "dopri5")) {
    mm <- with_solver(pmx_ode_method(m, meth), rtol = 1e-10, atol = 1e-12)
    expect_equal(pmx_ode_solve(mm, ev, c(k = 0.1))$central, exact, tolerance = 1e-8,
                 label = meth)
  }
  # Before #45 each of these verified and was lowered and run: rhs with
  # nout 20 storing out[19] wrote past dopri5's derivative into the next
  # arena field, giving 0, 0, 0 for the exact 90.48, 60.65, 36.79.
  bad <- list(
    pre = shaped_ir(nout = list(pre = 6L)),
    pre_short = ir_asm(list(pre = "const r0 0\nconst r1 1\nstoreo 0 r0\nstoreo 1 r1",
                            rhs = "loadp r0 0\nloady r1 0\nmul r2 r0 r1\nneg r3 r2\nstoreo 0 r3"),
                       ny = 1L, npar = 1L, nout = c(pre = 4L, rhs = 1L)),
    rhs = shaped_ir("const r4 1.1\nstoreo 19 r4", nout = list(rhs = 20L)),
    rhs_short = ir_asm(list(pre = pre_defaults_asm), ny = 1L, npar = 1L,
                       nout = c(pre = 5L, rhs = 0L)),
    ivl = shaped_ir(nout = list(ivl = 3L), ivl = "const r0 1\nstoreo 2 r0"),
    err = shaped_ir(nout = list(err = 1L), err = "const r0 1\nstoreo 0 r0")
  )
  for (k in names(bad)) {
    expect_identical(ir_verify(bad[[k]])$status, "ok", label = k)
    m <- restored_with(bad[[k]])
    for (meth in c("expm", "lsoda", "dopri5")) {
      err <- expect_error(pmx_ode_solve(pmx_ode_method(m, meth), ev, c(k = 0.1)),
                          class = "pmx_ode_error_ir")
      expect_identical(err$block, sub("_short$", "", k), label = paste(k, meth))
    }
    err <- expect_error(pmx_ode_subjects(m, ev), class = "pmx_ode_error_ir")
    expect_identical(err$block, sub("_short$", "", k), label = k)
  }
})

test_that("a restored model's names are the lengths its IR declares (#69)", {
  ev <- pmx_ode_events(amt = 100, cmt = 1L, time = c(1, 5))
  edits <- list(
    states = function(m) {
      m$states <- c(m$states, "extra")
      m
    },
    params = function(m) {
      m$params <- c(m$params, "extra")
      m
    },
    captures = function(m) {
      m$captures <- c(m$captures, "extra")
      m
    }
  )
  for (k in names(edits)) {
    m <- restored_with(shaped_ir(), edits[[k]])
    expect_error(pmx_ode_solve(m, ev, c(k = 0.1, extra = 1)), class = "pmx_ode_error_ir",
                 label = k)
    expect_error(pmx_ode_subjects(m, ev), class = "pmx_ode_error_ir", label = k)
  }
})
