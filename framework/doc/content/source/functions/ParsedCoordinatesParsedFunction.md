# ParsedCoordinatesParsedFunction

!syntax description /Functions/ParsedCoordinatesParsedFunction

## Description

`ParsedCoordinatesParsedFunction` evaluates another function $f$, given by
[!param](/Functions/ParsedCoordinatesParsedFunction/function), at parsed coordinates and time, and
applies an outer parsed expression $G$ to the result:

!equation
g(x, y, z, t) = G\left(x, y, z, t, f(X, Y, Z, T)\right)

Each coordinate argument is a parsed expression in $x$, $y$, $z$, and $t$, given by
[!param](/Functions/ParsedCoordinatesParsedFunction/x_transform),
[!param](/Functions/ParsedCoordinatesParsedFunction/y_transform),
[!param](/Functions/ParsedCoordinatesParsedFunction/z_transform), and
[!param](/Functions/ParsedCoordinatesParsedFunction/t_transform). Each defaults to the identity. The
outer expression [!param](/Functions/ParsedCoordinatesParsedFunction/expression) is a parsed
expression in $x$, $y$, $z$, $t$, and $f$, and defaults to $f$. Named constants for both kinds of
expressions are given with [!param](/Functions/ParsedCoordinatesParsedFunction/constant_names) and
[!param](/Functions/ParsedCoordinatesParsedFunction/constant_expressions).

Gradients, time derivatives, and automatic differentiation (AD) derivatives are propagated through the
transforms, $f$, and $G$ by the chain rule. The derivatives of the parsed expressions are computed
symbolically, so AD evaluation does not require just-in-time compilation. $f$ must support AD
evaluation, either directly or through its `gradient` and `timeDerivative` methods.

A common use is interpolating tabulated data in transformed variables. For an Arrhenius-type
diffusivity, $\ln D$ is linear in $1/T$, so the data are tabulated as $\ln D$ on a grid of
$10^4/T$ and a second, environmental condition, and interpolated with [PiecewiseBilinear.md]. The
`ParsedCoordinatesParsedFunction` then maps the temperature to $10^4/T$ before the interpolation,
and exponentiates and adds a term linear in the environmental condition afterward.

## Example Input Syntax

!listing test/tests/functions/parsed_coordinates_parsed_function/parsed_coordinates_parsed_function.i block=Functions

!syntax parameters /Functions/ParsedCoordinatesParsedFunction

!syntax inputs /Functions/ParsedCoordinatesParsedFunction

!syntax children /Functions/ParsedCoordinatesParsedFunction
