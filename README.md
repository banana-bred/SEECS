# SEECS: (ro)vibrational Schrödinger Equation solver with Exterior Complex Scaling

As above, so implemented, with a B-spline basis.

## What ?

Numerically solves the 1D Schrödinger equation for a diatomic molecule,

$$\left[ -\frac{1}{2\mu} \frac{d^2}{dR^2} + V(R) + \frac{j(j+1)}{2\mu R^2} \right ] \psi(R) = E \psi(R)$$

given a tabulated internuclear potential $V(R)$, a reduced mass $\mu$, and a rotational quantum number $j$.
Returns the energies $E$, wavefunctions $\psi(R)$ evaluated on a grid, and the rotational constant $B_v$ for each state.
The B-spline coefficients of each state and its values and slopes at the box edges are also available.

**Exterior Complex Scaling (ECS)** makes the solutions above the dissociation threshold meaningfully different than (half-)box states.
ECS is similar in goal and effect to other methods like Complex Absorbing Potentials (CAPs, AKA optical potentials).
CAPs get their name from their method.
Adding an imaginary potential to the tail end of the real-valued potential to produce a complex-valued potential beyond some cutoff distance $R_0$.
ECS differs in that the potential remains real and it is the R-grid that changes past a cutoff distance $R_0$: the R-grid past $R_0$ gets rotated into the complex plane by an angle $\theta$:

$$R \longrightarrow z(R) = R_0 + (R - R_0)\,e^{i\theta}, \qquad R > R_0,$$

Waves at $R>R_0$ decay, allowing the continuum to be represented in a finite basis of bound-state wavefunctions (hopefully) without reflection artifacts.

## How ?

Uses a basis of clamped B-splines of order $k$ on the box $[R_\mathrm{min}, R_\mathrm{max}]$ with `nelem` knot intervals.
By default, the box is given by the extent of the potential grid, but can be chosen independently.
Hamiltonian ($H$) and overlap ($S$) matrices are assembled element-by-element with Gauss–Legendre quadrature.
The generalized problem $Hc = ESc$ is solved with a real symmetric solver (no ECS) or a complex-symmetric solver (ECS).
True bound states in the ECS case will be mostly real, while resonances will have a significant imaginary component associated with the resonance width $\Gamma$.
The rotational constants $B_v = \langle v|1/(2\mu R^2)|v\rangle$ are computed as quadratic forms on the eigenvectors for each vibrational state.

### Boundary conditions (BCs)

Each edge of the B-spline box gets one of three conditions:

| edge B-spline | $b$ | condition |
|---|---|---|
| dropped (`ndropl=1`/`ndropr=1`) | not allowed | $\psi = 0$ |
| kept (`ndropl=0`/`ndropr=0`) | not given | $\psi' = 0$ |
| kept (`ndropl=0`/`ndropr=0`) | `bl`/`br` given | $\psi'/\psi = +bl$ at $R_\mathrm{min}$, $\psi'/\psi = -br$ at $R_\mathrm{max}$ |

In the case of ECS, $b_r$ refers to $d\psi/dz$ on the contour.

## Units

If called as a library, everything is in Hartree atomic units.
If the `program` is called, then the namelist parameters can be used to select unit conversions.
The scaling angle `theta` is given in degrees; `R0`, `rmin`, `rmax`, `box_rmin`, `box_rmax` are in the same units as the input $R$ grid (`runits_in`), and `bl`, `br` in the inverse of those units because they are 1/length.
The output files for edge values and B-spline basis are in atomic units.

## Building

SEECS builds with [fpm](https://fpm.fortran-lang.org/):

```sh
fpm build
fpm test
fpm run < input.namelist
fpm install
```

LAPACK is required.
By default SEECS declares the LAPACK interfaces itself and links a system LAPACK.
If instead you want to use the Fortran stdlib [stdlib](https://github.com/fortran-lang/stdlib) version of LAPACK, then you should ensure that stdlib is a dependency in `fpm.toml`, e.g.,
```toml
[dependencies]
stdlib = { git = "https://github.com/fortran-lang/stdlib", branch = "stdlib-fpm" }
```
and set the preprocessor flag `USE_STDLIB_LAPACK`, e.g.,
```sh
fpm build --flags="-D USE_STDLIB_LAPACK"
```
The `link = ["lapack"]` entry in `fpm.toml` is then no longer required.

## Usage

There are three main ways to use SEECS.

1. Use the `PROGRAM`, i.e. run it directly by feeding it a Fortran namelist file (see [Input](#input))
2. Use the `rvsolve` subroutine, available from the main `seecs` module. This is one call that will return $\psi$ (and optionally $\psi'$), energies, and rotational constants on a uniform grid.
Here, the box is the full extent of the potential grid.
Passing `R0` and `theta` after `nwf` opts in for ECS with complex outputs.
```fortran
use seecs, only: rvsolve

    call rvsolve( R, V, jrot, kx, nelem, redmass, ndropl, ndropr &
            , nwf, wf, energies, brv, nR_wf, R_wf, rmin, rmax, dwf)
  ```
3. Using a few main internals directly, which are also made accessible through the main `seecs` module.
Build a basis once, solve any number of potential curves on it, and just work directly with B-spline coefficients.
This will easily give Franck-Condon factors, matrix elements of other operators, or multiple BCs on the same knots.
```fortran
    use iso_fortran_env, only: dp => real64
    use seecs,           only: basis_type, make_basis, solve_curve &
                             , evaluate_wf, get_edge_vals          &
                             , get_nodes_and_weights, build_overlap_matrix

    type(basis_type)      :: basis
    real(dp), allocatable :: Ex(:), Ea(:)
    real(dp), allocatable :: Cx(:,:), Ca(:,:)
    real(dp), allocatable :: Rq(:), wq(:), S(:,:), K(:,:)

    ! -- box [rmin,rmax]
    call make_basis(basis, rmin, rmax, kx, nelem, ndropl=1, ndropr=1)

    ! -- energies and coefficients for two curves
    call solve_curve(basis, Rx, Vx, redmass, jrot, Ex, Cx) ! ground
    call solve_curve(basis, Ra, Va, redmass, jrot, Ea, Ca) ! excited

    ! -- evaluate any f(R) at the Gauss-Legendre quadrature nodes
    call get_nodes_and_weights(basis, Rq, wq)
    call build_overlap_matrix(basis, 0*Rq + 1.0_dp, S)  ! overlap
    call build_overlap_matrix(basis, K_at(Rq),       K) ! K(R) at the nodes

    FC   = matmul(transpose(Cx), matmul(S, Ca)) ! Franck-Condon factors
    Kvib = matmul(transpose(Ca), matmul(K, Ca)) ! <v|K|v'>

    ! -- psi psi' on a grid in the box, and at box edges
    call evaluate_wf(basis,   Ca(:, 1:nwf), Rgrid, wf, dwf)
    call get_edge_vals(basis, Ca(:, 1:nwf), wfl, dwfl, wfr, dwfr)
```
The log-derivative values can be passed to `solve_curve` as the optional arguments `bl` and `br`.
The potential is interpolated at the order of the basis by default, but this is probably too high of an order for something as smooth as a potential energy surface.
Instead, the optional argument `vorder` sets another order for the potential, e.g., `vorder=4` for a cubic spline interpolant.
Passing complex `energies` and `coeffs` routes to the complex solver, which uses the ECS contour if `R0` and `theta` are passed.
**NOTE:** complex states are NOT normalized with respect to the inner product. They are normalized as $c^T S c = 1$.
It's also worth noting that `make_basis` will snap `R0` to the nearest interior knot.

The `seecs` module exists to be the main interface.
Everything else is public but is more likely to be changed in the future by yours truly.

To use SEECS from another fpm project, add it as a dependency:
```toml
[dependencies]
SEECS = { path = "../SEECS" }
# or
# SEECS = { git = "https://github.com/banana-bred/SEECS" }
```
Or just compile it separately and link to it like you would any other library.

## Utilities

Some utilities are provided in the `util` directory:
- multiresonanceplot.jl: a julia script for plotting ECS energies
- runtemplate: a `bash` script for using an ECS template like the one in the `templates` directory and doing several runs

### multiresonanceplot.jl

Requires the julia programming language.
Plots the result of at least one run of SEECS, but only works for complex energies.
It expects multiple files and can be called from your shell:

```sh
julia util/multiresonanceplot.jl output/ecs*energies*.dat
```
or in a julia script/REPL

```julia
using Glob
include("util/multiresonanceplot.jl")
plot_energies(glob("output/ecs*energies.dat"); kwargs...)
```
where `kwargs...` are passed to `Plots.scatter!`

### runtemplate

Requires `bash`.
This script expects a template namelist containing the markers `<<R0>>` and `<<THETA>>` as its positional argument,
and optionally `<<OUTDIR>>` for the output directory.
This loops over several values for the scaling radius `R0` and angle `THETA`.
This is only for the ECS case. For more info, run
```
./util/runtemplate -h
```

## Input

Run the code using `fpm`:

```
fpm run < example/ecs.namelist
```

or directly using the executable

```
path/to/seecs < example/noecs.namelist
```

SEECS reads a Fortran namelist via standard input, e.g., `fpm run < input.namelist`, where `input.namelist` contains
```fortran
&control
  k        = 6           ! B-spline order (k = p+1)
  nelem    = 200         ! knot intervals; must be >> nwf
  ndropl   = 1           ! drop 1 spline at small-R edge  -> wf(Rmin)=0
  ndropr   = 1           ! drop 1 spline at large-R edge  -> wf(Rmax)=0
  jrot     = 0           ! rotational quantum number j
  nwf      = 40          ! number of states to return (lowest first)
  nR_wf    = 500         ! points at which to evaluate wf(R)
  redmass  = 0.9480647   ! reduced mass (munits_in)

  ! -- ECS
  do_ecs = .true.
  R0     = 6.0   ! <-- scaling radius (runits_in)
  theta  = 15.0  ! <-- scaling angle (degrees)

  ! rmin   = ... ! <-- evaluation grid minimum
  ! rmax   = ... ! <-- evaluation grid maximum

  ! -- B-spline box (omitted -> ends of potential grid)
  ! box_rmin = ...
  ! box_rmax = ...

  ! -- optional: log-derivative boundary conditions [1/runits_in]
  !    dwf/wf = bl at Rmin, dwf/wf = -br at Rmax
  ! bl = ...
  ! br = ...

  ! -- optional: evaluation grid from a file (one R per line); replaces nR_wf/rmin/rmax
  ! rgrid_input_file = "..."

  ! -- files
  potential_input_file = "example/V.dat"
  energies_output_file = "example/output/ecs_energies.dat"
  wfs_output_file      = "example/output/ecs_wfs.dat"

  ! -- optional outputs
  ! dwfs_output_file  = "output/ecs_dwfs.dat"   !! dwf(R)
  ! edges_output_file = "output/ecs_edges.dat" !! wf, dwf at box edges
  ! basis_output_file = "output/ecs_basis.dat" !! B-spline basis information
  ! -- input units
  runits_in  = "bohr"      ! R column units (bohr, au, angstrom)
  eunits_in  = "hartree"   ! V column units (hartree, au, invcm, Rydberg, eV )
  munits_in  = "amu"       ! redmass units (au, amu)

  ! -- output units
  runits_out = "bohr"      ! (bohr, au, angstrom)
  eunits_out = "eV"        ! (hartree, au, invcm, Rydberg, eV)
  bunits_out = "invcm"     ! (hartree, au, invcm, MHz)
/
```

## Output

Two files are always produced for each run of SEECS, given by the following variables:

- `wfs_output_file`: wavefunctions (solutions) evaluated on a grid of internuclear distances R
- `energies_output_file`: energies and rotational constants of the wavefunctions

Three more are optionally written when their names are given:

- `dwfs_output_file`: $\psi'(R)$ on the R-grid (au)
- `edges_output_file`: $\psi$ and $\psi'$ of each state at both box edges
- `basis_output_file`: B-spline basis parameters

Only `nwf` returned states are written.
To get all of them, just set `nwf` to the number of active B-splines, `nelem + k - 1 - ndropl - ndropr`.

## Tests

Do some basic identity and analytic-result checks by running `fpm test`.
This basically just compares different routes in the code that should be equivalent and tests results against some analytic Morse and simple harmonic oscillator results.

## Status / limitations
- Just a 1D solver. Nothing multidimensional.
- No build alternative to fpm ([waiting on good makefile generation](https://en.wikipedia.org/wiki/Waiting_for_Godot)).
- Tests cover analytic cases and identities only.

## License

MIT
