IntegrateODE is an implementation of a set of standard algorithms for numerically integrating systems of ordinary differential equations.

The library can be compiled using GNU Make with the provided Makefile. The result is a static library.

The algorithms currently implemented are all explicit Runge-Kutta methods. They are the following:
Euler's Method (1st order)
Midpoint Method (2nd order)
Bogacki–Shampine method (3rd order)
Dormand–Prince method (5th order)

All algorithms are implemented using adaptive step-sizing using embedded lower-order interpolants.
The exception is Euler's method, which uses the trapezoidal method for adaptive step-sizing because it requires no more function evaluations than Euler's method on its own.

To use this library, define a subroutine for the first-order system of differential equations, and set the necessary parameters in a call to the subroutine Integrate().
The result is two arrays that output the values of the independent and dependent variables across the desired interval.

See the provided tests for further examples and the calling conventions.
