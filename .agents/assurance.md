# Assurance

How this package meets the shared `assurance.md` rules. CI checks this
file (r-actions `assurance.yml`), so keep the headings and table
columns as they are.

- **Statuses:** a cell is a fact, `gap #<issue>` or `n/a: <reason>`.
- **Kinds:** delete the ones that do not apply.
- **Tables:** delete a table only when no kind requires it. Delete the
  example rows.

Written 2026-11-15 in Stage 0, before any code beyond the scaffold existed;
Stage 2 filled the rows of the IR, the lowering, the math table and the
compiled model.
Every row comes from [design.md](design.md) and [roadmap.md](roadmap.md),
so almost every cell is a gap naming the stage issue whose pull request
writes its test. Each stage turns its rows into facts.

## Kinds

`compiled` `untrusted-input` `spec` `lifecycle`

<!-- Evidence: compiled, src/ and vendored liblsoda (design §4.3);
untrusted-input, a saved model's IR read back from disk (§4.1, D18) and
event tables from user data (§4.2); spec, PREDPP event semantics, the
closed-form solutions, LSODA and Dormand-Prince (§4.3, §6.2); lifecycle,
the compiled model holding a MIR context and the prepared subjects
(§4.6, §4.7). Not emits: results are R objects, and no bytes are written
for another program to read. -->

## Required checks

`Where` names the workflow file under `.github/workflows/` that runs the
check. Add `(own)` when that workflow is the package's own rather than a
call to r-actions.

| Check         | Status  | Where              |
| ------------- | ------- | ------------------ |
| sanitizers    | done    | native-checks.yaml |
| valgrind      | done    | native-checks.yaml |
| rchk          | done    | native-checks.yaml |
| gctorture     | done    | gctorture.yaml     |
| analyzers     | done    | native-checks.yaml |
| alloc-failure | done    | alloc-failure.yaml |
| mutation      | done    | mutation.yaml      |
| fuzz          | done    | fuzz.yaml          |
| fuzz-reach    | done    | fuzz.yaml          |
| threadcheck   | done    | native-checks.yaml |

## Boundaries

One row per boundary the package crosses. An oracle knows the answer:

- a conformance suite or test vectors;
- a reference implementation;
- a round trip;
- equivalent inputs compared;
- the bytes the other side received.

"No crash" is not an oracle.

<!-- markdownlint-disable MD013 -->
| Boundary                         | Oracle                                                         | Carried by |
| -------------------------------- | -------------------------------------------------------------- | ---------- |
| serialised IR                    | round trip; altered or truncated IR refused by the verifier    | tests/testthat/test-ir-serialise.R |
| serialised IR                    | an accepted IR touches only its declared arrays (ASan), and one with the solver's shape only the buffers the solver gives it | tests/fuzz/fuzz_ir_verify.c |
| serialised IR                    | a block whose output length is not the solver's buffer, or names whose lengths are not the header's, refused before a solve, per block | tests/testthat/test-ir-verify.R |
| lowering to MIR, two tiers       | native and interpreter give identical doubles                  | tests/testthat/test-tiers.R |
| lowering to MIR, two tiers       | the reference evaluator, and R's arithmetic on the same inputs | tests/testthat/test-tiers.R |
| lowering to MIR, two tiers       | a failed lowering: the interpreter's doubles under auto, an error naming the block asked for native (the C status mocked: MIR fails only on a bug, or out of memory, which the alloc-failure sweep reaches) | tests/testthat/test-tiers.R |
| math table                       | Rmpfr at 200 bits for finite arguments                         | tests/testthat/test-math-table.R |
| math table                       | R's own functions at poles, infinities, NaN and zero           | tests/testthat/test-math-table.R |
| rxode2 model language subset     | R's value of each construct; rxode2 parses and translates (`rxModelVars()`) what we accept | tests/testthat/test-language.R |
| PREDPP event semantics           | hand-computed timelines, rule by rule                          | tests/testthat/test-events-rules.R |
| PREDPP event semantics           | the timeline sorted, every dose expanded, every infusion ended; the count that sizes arenas before `pre` equal to the full count | tests/fuzz/fuzz_scheduler.c |
| PREDPP event semantics           | a steady-state infusion longer than II refused on every solver; one as long as II at rate / k | tests/testthat/test-steady-state.R |
| PREDPP event semantics           | rxode2 and mrgsolve on the same events (three-engine record)   | tests/testthat/test-closed-form.R |
| closed-form solutions            | rxode2 `linCmt()` and mrgsolve `PKMODEL`                       | tests/testthat/test-closed-form.R |
| closed-form solutions            | 200-bit superposition over 1,000 doses                         | tests/testthat/test-closed-form.R |
| LSODA and Dormand–Prince         | rxode2 and mrgsolve; closed form on linear models              | tests/testthat/test-ode.R |
| LSODA and Dormand–Prince         | a failure inside a steady state: NA from its record, the other subject what it is alone | tests/testthat/test-solver-failure.R |
| LSODA, vendored                  | two contexts in turn against each alone, and the exact solution | tests/c/test_lsoda.c |
| matrix exponential               | LSODA at tight tolerance; closed form where one exists         | tests/testthat/test-expm.R |
| matrix exponential               | a matrix not finite and no steady state: NA from the record, the exact answer for the other subject | tests/testthat/test-expm.R |
| parallel runtime                 | one thread, bit for bit, on every corpus case and both tiers   | tests/testthat/test-threads.R |
| parallel runtime                 | R's allocations in a solve do not grow with its subjects       | tests/testthat/test-alloc.R |
| NONMEM-style data frames        | the same records from `pmx_ode_events()`; NONMEM's reading of MDV, DV, case and numbered compartments | tests/testthat/test-nonmem-data.R |
| population simulation draws     | `MASS::mvrnorm()` from the same seed; omega within sampling error over 10^4 subjects | tests/testthat/test-sim.R |
| residual error models           | each formula applied by hand to `pmx_ode_solve()` with the same draws | tests/testthat/test-sim.R |
| C API `zupmxode_subject_eval()`  | `pmx_ode_solve()` on the same model and subjects, every corpus case and output | tests/testthat/test-subject-eval.R |
| C API `zupmxode_subject_eval()`  | the serial results, from many threads through the registered table | tests/testthat/test-subject-eval.R |
| C API `zupmxode_subject_eval()`  | the status code of each refusal (an arena for another model included) and of an unconverged steady state, and no R error | tests/testthat/test-c-api.R |
| C API `zupmxode_subject_eval()`  | each solve-failure class its own status: the closed form's rates and the matrix exponential's failure reached, out of memory and the rest by the solve's report (a failed allocation is the alloc-failure sweep's) | tests/testthat/test-c-api.R |
| C API header                     | compiles alone as C99, `-Wall -Wextra -Wpedantic -Werror`      | tests/c/test_header.c |
<!-- markdownlint-enable MD013 -->

## Objects

One row per object that outlives the call that made it. "Sequences" is
the test of its out-of-order use (abort then read, use after end, use
after free). The guard columns name the test, or say why the guard
cannot apply.

<!-- markdownlint-disable MD013 -->
| Object                          | Sequences | Fork    | Unwind  | Owner   |
| ------------------------------- | --------- | ------- | ------- | ------- |
| compiled model (MIR context)    | tests/testthat/test-model-object.R | tests/testthat/test-model-object.R | tests/testthat/test-model-object.R | n/a: the lowered code embeds its constants and points into no IR or R object |
| per-thread interpreter contexts | tests/testthat/test-threads.R | n/a: made and freed within one call | tests/testthat/test-threads.R | an external pointer of the call, finalised on an interrupt |
| prepared subjects               | tests/testthat/test-c-api.R | n/a: plain C memory with no handle, thread or descriptor | n/a: its external pointer and finalizer exist before its memory, and only that memory's own allocation failure can raise after it | its external pointer, made before the memory; copies its records and points into no R object or model |
| evaluation arena (C API)        | tests/testthat/test-c-api.R | n/a: made and freed within a call in R; a C caller's own | n/a: in R, held by an external pointer with a finalizer from before it is made; in C, the caller's | an external pointer of the call in R; the caller in C, who keeps the model alive |
<!-- markdownlint-enable MD013 -->

## Limits

One row per limit the package enforces. "Straddled by" is the test of
`limit - 1`, `limit` and `limit + 1` on every path that reaches it.

| Limit                         | Unit       | Straddled by |
| ----------------------------- | ---------- | ------------ |
| matrix-exponential state cap  | states     | tests/testthat/test-expm.R |
| general steady-state cap      | iterations | tests/testthat/test-steady-state.R |
| IR instructions per block     | instructions | tests/testthat/test-ir-verify.R |
| IR registers per block        | registers  | tests/testthat/test-ir-verify.R |
| IR states, parameters, work and outputs | slots | tests/testthat/test-ir-verify.R |
| IR constants                  | constants  | tests/testthat/test-ir-verify.R |
| timeline entries per subject  | entries    | tests/testthat/test-events-rules.R |
