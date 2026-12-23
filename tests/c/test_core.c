/* Builds src/core/ with no R headers on the include path and checks it.
 * Exit status 0 on success. */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "core.h"
#include "ir.h"
#include "solve.h"

static int failed = 0;

static void check(int ok, const char *what) {
  if (!ok) {
    fprintf(stderr, "FAIL: %s\n", what);
    failed = 1;
  }
}

/* rhs computes exp(par[0]) * y[0] into register 3 (no store, so the test
 * reads the register file): ny 1, npar 1, one constant, four registers. */
static int32_t ir_code[] = {
  ZPX_IR_MAGIC, ZPX_IR_VERSION, 1, 1, 0, 1,
  0, 0, 0,  0, 0, 0,  4, 1, 4,  0, 0, 0,  0, 0, 0,
  ZPX_OP_LOADP, 0, 0, 0, 0,
  ZPX_OP_CALL1, 1, ZPX_FN_EXP, 0, 0,
  ZPX_OP_LOADY, 2, 0, 0, 0,
  ZPX_OP_MUL, 3, 1, 2, 0,
};
static const double ir_consts[] = {0.5};

/* Blocks for the solver's checks: pre writes its five defaults for one
 * state, the rest nothing. */
static void pre1(double t, const double *y, double *out, const double *par, double *work) {
  (void) t, (void) y, (void) par, (void) work;
  out[0] = 0, out[1] = 1, out[2] = 0, out[3] = 0, out[4] = 0;
}
static void none(double t, const double *y, double *out, const double *par, double *work) {
  (void) t, (void) y, (void) out, (void) par, (void) work;
}

/* A closed-form solve of a one-state model with the spec lc: whether it
 * was refused as a spec that does not fit, rather than for its rates. */
static int closed_misfit(const int *lc) {
  zpx_blocks b = {{pre1, none, none, none, none}, 1, 0, 0, 1};
  zpx_record rec[1];
  memset(rec, 0, sizeof rec);
  zpx_solve_opts o;
  memset(&o, 0, sizeof o);
  o.method = ZPX_M_CLOSED;
  o.rtol = 1e-6;
  o.atol = 1e-8;
  memcpy(o.lc, lc, sizeof o.lc);
  size_t size = zpx_solve_arena_size(&b, 1, 1);
  void *arena = malloc(size + 8);
  double out[3];
  int orow[1];
  zpx_subject_result res;
  zpx_solve_subject(&b, &o, rec, 1, NULL, 1, out, 1, orow, 0, arena, size, &res);
  free(arena);
  return res.error == ZPX_SOLVE_E_SOLVER && res.message != NULL &&
         strstr(res.message, "not the model's") != NULL;
}

int main(void) {
  zpx_ir ir;
  int block, insn;
  size_t n = sizeof(ir_code) / sizeof(ir_code[0]);

  check(zupmxode_core_abi() == ZUPMXODE_CORE_ABI, "core ABI");

  /* Accepted and evaluated, then altered one operand at a time. */
  check(zpx_ir_verify(ir_code, n, ir_consts, 1, &ir, &block, &insn) == ZPX_IR_OK,
        "a well-formed IR is accepted");
  double y = 3, par = 0, out = -1, regs[4];
  zpx_ir_eval(&ir, ZPX_RHS, 0, &y, &out, &par, NULL, regs);
  check(regs[3] == 3.0, "the reference evaluator computes exp(0) * 3");

  ir_code[n - 5 + 1] = 4; /* mul's destination: register 4 of 4 */
  check(zpx_ir_verify(ir_code, n, ir_consts, 1, &ir, &block, &insn) == ZPX_IR_E_OPERAND,
        "a register past nreg is refused");
  check(block == ZPX_RHS && insn == 3, "the refusal names block and instruction");
  ir_code[n - 5 + 1] = 3;

  check(zpx_ir_verify(ir_code, n - 1, ir_consts, 1, &ir, &block, &insn) == ZPX_IR_E_LENGTH,
        "a truncated IR is refused");
  check(isnan(zpx_gamma(0.0)) && isnan(zpx_gamma(-2.0)), "gamma is NaN at its poles");
  check(zpx_pow(0.0, -1.0) == INFINITY && zpx_pow(-0.0, -1.0) == INFINITY,
        "a zero base has no sign in pow");

  /* The solver's shape (#45): pre 5 per state, rhs 1 per state, ivl at
   * most nwork, err none. */
  check(zpx_ir_verify(ir_code, n, ir_consts, 1, &ir, &block, &insn) == ZPX_IR_OK, "re-verify");
  check(zpx_ir_check_solver(&ir, &block) == ZPX_IR_E_SHAPE && block == ZPX_PRE,
        "pre with no outputs for a state is not the solver's shape");
  ir.block[ZPX_PRE].nout = 5;
  check(zpx_ir_check_solver(&ir, &block) == ZPX_IR_OK, "pre 5, rhs 1 is the solver's shape");
  ir.block[ZPX_RHS].nout = 2;
  check(zpx_ir_check_solver(&ir, &block) == ZPX_IR_E_SHAPE && block == ZPX_RHS, "rhs 2 of 1");
  ir.block[ZPX_RHS].nout = 1;
  ir.block[ZPX_IVL].nout = 1;
  check(zpx_ir_check_solver(&ir, &block) == ZPX_IR_E_SHAPE && block == ZPX_IVL,
        "ivl past nwork");
  ir.block[ZPX_IVL].nout = 0;
  ir.block[ZPX_ERR].nout = 1;
  check(zpx_ir_check_solver(&ir, &block) == ZPX_IR_E_SHAPE && block == ZPX_ERR, "err 1");

  /* A closed-form spec that does not fit the model is the subject's
   * error before y or cap is read (#69): three compartments for one
   * state, and a capture index past ncap (1). */
  int lc_ok[10] = {1, 0, 0, -1, 0, 0, -1, -1, -1, -1};
  int lc_ncmt[10] = {3, 0, 0, -1, 0, 0, -1, -1, -1, -1};
  int lc_cap[10] = {1, 0, 0, -1, 5, 0, -1, -1, -1, -1};
  check(!closed_misfit(lc_ok), "a spec that fits is solved (k = cap[0])");
  check(closed_misfit(lc_ncmt), "three compartments for one state");
  check(closed_misfit(lc_cap), "a capture index past ncap");

  if (!failed) printf("core: ok (ABI %d, IR %d)\n", ZUPMXODE_CORE_ABI, ZPX_IR_VERSION);
  return failed;
}
