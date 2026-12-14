# YAeHMOP: Yet Another extended Hueckel Molecular Orbital Package

This software was original written by Greg Landrum during his time in the Hoffmann Group at Cornell University. Modifications to support COHP analysis and f-orbitals were provided by Wingfield Glassey.

The license has been updated to the standard BSD 2-clause license for the github version of the code.


## Double-zeta p orbitals

A p shell may now have two Slater exponents, as d and f shells already could. In the parameter
table, set `Nzeta = 2` on the p line and give `exp1 exp2 coeff1 coeff2`; the contraction is
normalized as for d/f. A contracted inner function plus a diffuse tail gives, for example,
interlayer coupling across a van der Waals gap that a single exponent cannot reach.

- Single-zeta tables give exactly the original results (`.band` and `.out` are identical to
  those of the unmodified code); a double-zeta p with `exp1 = exp2` gives the single-zeta bands.
- Overlap integrals (bands, DOS, COOP, H/S dumps) use both exponents. The molecular
  electrostatics uses the exact potential of the contracted density, and a zeta variation shifts
  both exponents and renormalizes the contraction.
- The Mueller iteration still uses a single-zeta p (as it already does for d) and says so in the `.out`.
- The `.MO` file appends `coeff1 exp2 coeff2` to the line of a double-zeta p (single-zeta files are
  unchanged), and viewkel reads it for MO surfaces and contours.
