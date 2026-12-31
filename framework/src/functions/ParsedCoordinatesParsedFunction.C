//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#include "ParsedCoordinatesParsedFunction.h"

#include "FEProblemBase.h"

registerMooseObject("MooseApp", ParsedCoordinatesParsedFunction);

InputParameters
ParsedCoordinatesParsedFunction::validParams()
{
  InputParameters params = Function::validParams();
  params += MooseParsedFunctionBase::validParams();
  params += FunctionParserUtils<false>::validParams();
  params.addClassDescription(
      "Evaluates a parsed expression at coordinates and time given by parsed expressions, and "
      "applies a parsed expression to the result.");
  params.addRequiredCustomTypeParam<std::string>(
      "f_at_transformed_coords",
      "FunctionExpression",
      "Expression giving the value f, in which x, y, z and t are the transformed coordinates and "
      "time");
  for (const std::string coord : {"x", "y", "z", "t"})
    params.addCustomTypeParam<std::string>(coord + "_transform",
                                           coord,
                                           "FunctionExpression",
                                           "Expression in x, y, z, and t giving the transformed " +
                                               coord +
                                               " at which 'f_at_transformed_coords' is "
                                               "evaluated");
  params.addCustomTypeParam<std::string>(
      "expression",
      "f",
      "FunctionExpression",
      "Expression in x, y, z, t, and f giving the value of this function, where f is the value of "
      "'f_at_transformed_coords' at the transformed coordinates");
  params.addParam<std::vector<std::string>>(
      "constant_names", {}, "Names of constants used in the parsed expressions");
  params.addParam<std::vector<std::string>>(
      "constant_expressions",
      {},
      "Values of the constants in 'constant_names' (can be FParser expressions)");
  return params;
}

ParsedCoordinatesParsedFunction::ParsedCoordinatesParsedFunction(const InputParameters & parameters)
  : Function(parameters),
    MooseParsedFunctionBase(parameters),
    FunctionParserUtils<false>(parameters)
{
  // 'f' names the value of 'f_at_transformed_coords' in the outer expression
  for (const auto & var : _vars)
    if (var == "f")
      paramError("symbol_names",
                 "The symbol 'f' is pre-declared as the value of 'f_at_transformed_coords' and "
                 "must not be declared in 'symbol_names'");

  const std::vector<std::string> coords = {"x", "y", "z", "t"};
  for (const auto k : index_range(coords))
    setupParser(coords[k] + "_transform", coords, _transforms[k], _transform_derivatives[k]);

  setupParser("f_at_transformed_coords", coords, _f, _f_derivatives);
  setupParser("expression", {"x", "y", "z", "t", "f"}, _expression, _expression_derivatives);
}

void
ParsedCoordinatesParsedFunction::initialSetup()
{
  // Deferred to initialSetup so that functions named in 'symbol_values' have been constructed
  if (!_symbols)
    _symbols = std::make_unique<const ParsedFunctionSymbols>(
        _pfb_feproblem, _vals, isParamValid("_tid") ? getParam<THREAD_ID>("_tid") : 0);
}

void
ParsedCoordinatesParsedFunction::setupParser(const std::string & param_name,
                                             const std::vector<std::string> & coordinates,
                                             SymFunctionPtr & parser,
                                             std::vector<SymFunctionPtr> & derivatives)
{
  std::vector<std::string> variables = coordinates;
  variables.insert(variables.end(), _vars.begin(), _vars.end());

  parser = std::make_shared<SymFunction>();
  parsedFunctionSetup(parser,
                      verifyFunction(getParam<std::string>(param_name)),
                      MooseUtils::join(variables, ","),
                      getParam<std::vector<std::string>>("constant_names"),
                      getParam<std::vector<std::string>>("constant_expressions"),
                      comm());

  derivatives.resize(variables.size());
  for (const auto j : index_range(variables))
  {
    derivatives[j] = std::make_shared<SymFunction>(*parser);
    if (derivatives[j]->AutoDiff(variables[j]) != -1)
      paramError(
          param_name, "Failed to differentiate the expression with respect to ", variables[j]);
    functionsOptimize(derivatives[j]);
  }
}

template <typename T>
T
ParsedCoordinatesParsedFunction::evaluateParser(const SymFunctionPtr & parser,
                                                const std::vector<SymFunctionPtr> & derivatives,
                                                const std::vector<T> & args) const
{
  std::vector<Real> raw(args.size());
  for (const auto i : index_range(args))
    raw[i] = MetaPhysicL::raw_value(args[i]);

  T out = FunctionParserUtils<false>::evaluate(parser, raw, name());

  if constexpr (!std::is_same_v<T, Real>)
    for (const auto i : index_range(args))
      out.derivatives() +=
          FunctionParserUtils<false>::evaluate(derivatives[i], raw, name()) * args[i].derivatives();

  return out;
}

template <typename T>
T
ParsedCoordinatesParsedFunction::genericValue(const T & t, const GenericPoint<T> & p) const
{
  mooseAssert(_symbols, "Symbols should have been resolved in initialSetup");

  // Arguments of the transforms and of G: the coordinates this function was called at, followed by
  // the symbols evaluated there
  std::vector<T> args = {p(0), p(1), p(2), t};
  for (const auto m : make_range(_symbols->size()))
    args.push_back(_symbols->value(m, t, p));

  // The transformed coordinates
  std::array<T, 4> q;
  for (const auto k : index_range(q))
    q[k] = evaluateParser(_transforms[k], _transform_derivatives[k], args);

  // f, whose symbols are evaluated at the transformed coordinates
  const GenericPoint<T> transformed(q[0], q[1], q[2]);
  std::vector<T> f_args = {q[0], q[1], q[2], q[3]};
  for (const auto m : make_range(_symbols->size()))
    f_args.push_back(_symbols->value(m, q[3], transformed));
  const T f = evaluateParser(_f, _f_derivatives, f_args);

  // G takes f between the coordinates and the symbols
  args.insert(args.begin() + 4, f);
  return evaluateParser(_expression, _expression_derivatives, args);
}

Real
ParsedCoordinatesParsedFunction::value(Real t, const Point & p) const
{
  return genericValue(t, p);
}

ADReal
ParsedCoordinatesParsedFunction::value(const ADReal & t, const ADPoint & p) const
{
  return genericValue(t, p);
}

std::array<Real, 4>
ParsedCoordinatesParsedFunction::coordinateDerivatives(Real t, const Point & p) const
{
  // Seed unit derivatives in x, y, z, t (indices 0-3) and read them back from the AD value
  ADPoint ad_p(p);
  ADReal ad_t(t);
  for (const auto i : make_range(3))
    Moose::derivInsert(ad_p(i).derivatives(), i, 1.0);
  Moose::derivInsert(ad_t.derivatives(), 3, 1.0);

  const ADReal g = value(ad_t, ad_p);
  return {g.derivatives()[0], g.derivatives()[1], g.derivatives()[2], g.derivatives()[3]};
}

RealGradient
ParsedCoordinatesParsedFunction::gradient(Real t, const Point & p) const
{
  const auto d = coordinateDerivatives(t, p);
  return RealGradient(d[0], d[1], d[2]);
}

Real
ParsedCoordinatesParsedFunction::timeDerivative(Real t, const Point & p) const
{
  return coordinateDerivatives(t, p)[3];
}
