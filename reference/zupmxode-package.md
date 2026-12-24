# zupmxode: Population Pharmacokinetic and Pharmacodynamic Simulation

Simulates population pharmacokinetic and pharmacodynamic models written
in a subset of the 'rxode2' model language over 'NONMEM'-style event
records, with no C compiler on the machine. Models are parsed in R and
compiled to native code through the 'MIR' just-in-time compiler, or run
by its interpreter where native code cannot be made. Closed-form
compartment models are solved exactly, linear systems by the scaling and
squaring matrix exponential of Higham (2005)
[doi:10.1137/04061101X](https://doi.org/10.1137/04061101X) , and the
rest by the Livermore Solver for Ordinary Differential Equations with
Automatic method switching (LSODA) of Petzold (1983)
[doi:10.1137/0904010](https://doi.org/10.1137/0904010) , through the
bundled 'liblsoda' library, or by the method of Dormand and Prince
(1980)
[doi:10.1016/0771-050X(80)90013-3](https://doi.org/10.1016/0771-050X%2880%2990013-3)
. Subjects are solved in parallel with 'OpenMP'.

## See also

Useful links:

- <https://pedrobtz.github.io/zupmxode/>

- <https://github.com/pedrobtz/zupmxode>

- Report bugs at <https://github.com/pedrobtz/zupmxode/issues>

## Author

**Maintainer**: Pedro Baltazar <pedrobtz@gmail.com> \[copyright holder\]

Authors:

- Pedro Baltazar <pedrobtz@gmail.com> \[copyright holder\]

Other contributors:

- Simon Frost (Author of the bundled liblsoda library,
  src/vendor/liblsoda/) \[contributor, copyright holder\]

- Yu Feng (Reentrant liblsoda version, src/vendor/liblsoda/lsoda.c)
  \[contributor\]

- McWilliam Cosmology Center, Carnegie Mellon University (liblsoda,
  src/vendor/liblsoda/lsoda.c) \[copyright holder\]

- Heng Li (C translation of LSODA that liblsoda derives from)
  \[contributor\]

- Linda Petzold (Original LSODA author) \[contributor\]

- Alan Hindmarsh (Original LSODA author) \[contributor\]
