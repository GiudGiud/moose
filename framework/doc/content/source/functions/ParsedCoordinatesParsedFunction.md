# ParsedCoordinatesParsedFunction

!syntax description /Functions/ParsedCoordinatesParsedFunction

## Description

`ParsedCoordinatesParsedFunction` evaluates a parsed expression $f$ at parsed coordinates and time,
and applies an outer parsed expression $G$ to the result:

!equation
g(x, y, z, t) = G\left(x, y, z, t, f(X, Y, Z, T)\right)

The inner expression [!param](/Functions/ParsedCoordinatesParsedFunction/f_at_transformed_coords) is
written in $x$, $y$, $z$ and $t$, which stand for the transformed coordinates $X$, $Y$, $Z$ and $T$.
Each transformed argument is itself a parsed expression in the coordinates this function was called
at, given by [!param](/Functions/ParsedCoordinatesParsedFunction/x_transform),
[!param](/Functions/ParsedCoordinatesParsedFunction/y_transform),
[!param](/Functions/ParsedCoordinatesParsedFunction/z_transform) and
[!param](/Functions/ParsedCoordinatesParsedFunction/t_transform); each defaults to the identity. The
outer expression [!param](/Functions/ParsedCoordinatesParsedFunction/expression) is a parsed
expression in $x$, $y$, $z$, $t$ and $f$, and defaults to $f$.

### Symbols

Beyond the coordinates, every expression may use the symbols declared with
[!param](/Functions/ParsedCoordinatesParsedFunction/symbol_names), each bound to the postprocessor,
scalar variable, function or constant named by the corresponding entry of
[!param](/Functions/ParsedCoordinatesParsedFunction/symbol_values). This is how another function,
such as a table interpolated with [PiecewiseBilinear.md], is sampled at the transformed coordinates.

Where a function-valued symbol is evaluated follows the parameter it appears in: inside
`f_at_transformed_coords` it is evaluated at the transformed coordinates $(X, Y, Z, T)$, and in the
transforms and in `expression` at the coordinates this function was called at. Symbols are evaluated
for every expression whether or not that expression uses them.

Named constants baked into the expressions at construction, rather than looked up per evaluation,
are given with [!param](/Functions/ParsedCoordinatesParsedFunction/constant_names) and
[!param](/Functions/ParsedCoordinatesParsedFunction/constant_expressions).

### Derivatives

Gradients, time derivatives, and automatic differentiation (AD) derivatives are propagated through
the transforms, the symbols, $f$ and $G$ by the chain rule. The derivatives of the parsed
expressions are taken symbolically at construction, and a function-valued symbol contributes through
its own `gradient` and `timeDerivative`, so a symbol's spatial dependence is accounted for rather
than treated as constant.

## Example Input Syntax

A common use is interpolating tabulated data in transformed variables. For an Arrhenius-type
diffusivity, $\ln D$ is linear in $1/T$, so the data are tabulated as $\ln D$ on a grid of
$10^4/T$ and a second, environmental condition, and interpolated with [PiecewiseBilinear.md]. The
`ParsedCoordinatesParsedFunction` then maps the temperature to $10^4/T$ before the interpolation,
and exponentiates and adds a term linear in the environmental condition afterward.

!listing test/tests/functions/parsed_coordinates_parsed_function/parsed_coordinates_parsed_function.i block=Functions

!syntax parameters /Functions/ParsedCoordinatesParsedFunction

!syntax inputs /Functions/ParsedCoordinatesParsedFunction

!syntax children /Functions/ParsedCoordinatesParsedFunction
