# Shared by test-ir-verify.R and test-ir-serialise.R (the suite runs
# shuffled, so nothing a test uses may live at a test file's top level).

verdict <- function(code, consts = double()) {
  .Call(zpx_ir_verify_r, as.integer(code), as.double(consts))
}

# An IR with one block `rhs` of the given instructions (a matrix of 5-int
# rows) and header counts.
raw_ir <- function(insns = matrix(integer(), 0, 5), ny = 0L, npar = 0L,
                   nwork = 0L, nconst = 0L, nreg = 1L, nout = 1L) {
  desc <- c(0L, 0L, 0L, 0L, 0L, 0L, nreg, nout, nrow(insns), 0L, 0L, 0L,
            0L, 0L, 0L)
  c(ir_magic, ir_version, ny, npar, nwork, nconst, desc, as.vector(t(insns)))
}

insn <- function(...) matrix(as.integer(c(...)), ncol = 5, byrow = TRUE)


save_restore <- function(x) {
  path <- withr::local_tempfile(fileext = ".rds", .local_envir = parent.frame())
  saveRDS(x, path)
  readRDS(path)
}

# From test-ir-verify.R (#45, #69).
# A compiled one-compartment model whose IR is swapped for `ir` and taken
# through saveRDS() and readRDS(), as an altered saved model reaches a
# session (D18).
restored_with <- function(ir, edit = identity) {
  m <- pmx_ode_model("d/dt(central) <- -k * central")
  m$ir <- ir
  m$state <- new.env(parent = emptyenv())
  save_restore(edit(m))
}

# pre's five outputs for one state, as the compiler writes them: lag 0,
# f 1, rate 0, dur 0, initial amount 0.
pre_defaults_asm <- "const r0 0\nconst r1 1\nstoreo 0 r0\nstoreo 1 r1\nstoreo 2 r0\nstoreo 3 r0\nstoreo 4 r0"

# The model's own blocks, one of them changed: one state, one parameter.
shaped_ir <- function(rhs_extra = "", nout = list(), nwork = 0L, ivl = "", err = "") {
  out <- utils::modifyList(list(pre = 5L, rhs = 1L, post = 0L), nout)
  ir_asm(list(
    pre = pre_defaults_asm,
    ivl = ivl,
    rhs = paste0("loadp r0 0\nloady r1 0\nmul r2 r0 r1\nneg r3 r2\nstoreo 0 r3\n", rhs_extra),
    err = err),
    ny = 1L, npar = 1L, nwork = nwork, nout = unlist(out))
}
