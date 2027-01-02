//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#include "MooseParsedFunctionWrapper.h"
#include "FEProblem.h"
#include "MooseUtils.h"

#include <limits>

MooseParsedFunctionWrapper::MooseParsedFunctionWrapper(FEProblemBase & feproblem,
                                                       const std::string & function_str,
                                                       const std::vector<std::string> & vars,
                                                       const std::vector<std::string> & vals,
                                                       const THREAD_ID tid)
  : _function_str(function_str), _vars(vars), _symbols(feproblem, vals, tid)
{
  for (const auto i : make_range(_symbols.size()))
    _initial_vals.push_back(_symbols.initialValue(i));

  _function_ptr =
      std::make_unique<ParsedFunction<Real, RealGradient>>(_function_str, &_vars, &_initial_vals);

  for (auto & v : _vars)
    _addr.push_back(&_function_ptr->getVarAddress(v));
}

MooseParsedFunctionWrapper::~MooseParsedFunctionWrapper() {}

void
MooseParsedFunctionWrapper::setupSymbolDerivatives()
{
  if (_symbol_derivatives.size() == _vars.size())
    return;

  // libMesh only differentiates with respect to x, y, z and t, which leaves out the dependence the
  // expression has on its symbols. Those derivatives are built here, from a parser that sees the
  // same variables, in the same order, as the libMesh one.
  FunctionParserADBase<Real> parser;
  parser.AddConstant("NaN", std::numeric_limits<Real>::quiet_NaN());
  parser.AddConstant("pi", libMesh::pi);
  parser.AddConstant("e", std::exp(Real(1)));

  std::vector<std::string> variables = {"x", "y", "z", "t"};
  variables.insert(variables.end(), _vars.begin(), _vars.end());

  if (parser.Parse(_function_str, MooseUtils::join(variables, ",")) != -1)
    mooseError(
        "Unable to parse expression '", _function_str, "' for derivatives\n", parser.ErrorMsg());

  parser.SetADFlags(FunctionParserADBase<Real>::ADAutoOptimize);
  parser.Optimize();

  for (const auto & var : _vars)
  {
    auto & derivative = _symbol_derivatives.emplace_back(
        std::make_unique<FunctionParserADBase<Real>>(parser));
    if (derivative->AutoDiff(var) != -1)
      mooseError("Unable to take the derivative of expression '",
                 _function_str,
                 "' with respect to symbol '",
                 var,
                 "'\n",
                 derivative->ErrorMsg());

    // A null parser is the shortcut for a derivative that vanishes everywhere, which is the case
    // for every symbol the expression does not actually use
    if (derivative->isZero())
      derivative.reset();
  }
}

template <>
Real
MooseParsedFunctionWrapper::evaluate(Real t, const Point & p)
{
  updateSymbols(t, p);
  return (*_function_ptr)(p, t);
}

template <>
DenseVector<Real>
MooseParsedFunctionWrapper::evaluate(Real t, const Point & p)
{
  updateSymbols(t, p);
  DenseVector<Real> output(LIBMESH_DIM);
  (*_function_ptr)(p, t, output);
  return output;
}

template <>
RealVectorValue
MooseParsedFunctionWrapper::evaluate(Real t, const Point & p)
{
  DenseVector<Real> output = evaluate<DenseVector<Real>>(t, p);

  return RealVectorValue(output(0)
#if LIBMESH_DIM > 1
                             ,
                         output(1)
#endif
#if LIBMESH_DIM > 2
                             ,
                         output(2)
#endif
  );
}

RealGradient
MooseParsedFunctionWrapper::evaluateGradient(Real t, const Point & p)
{
  setupSymbolDerivatives();
  updateSymbols(t, p);
  RealGradient gradient = _function_ptr->gradient(p, t);

  // Chain rule through the symbols: dG/dx_j += sum_i (dG/ds_i) ds_i/dx_j. The symbols are only
  // asked for their own derivatives where the expression depends on them, so that a symbol naming
  // a function which cannot differentiate itself is only an error where it actually matters.
  for (const auto i : index_range(_symbol_derivatives))
  {
    const auto dG_ds = symbolDerivative(i, t, p);
    if (dG_ds != 0)
      gradient += dG_ds * _symbols.gradient(i, t, p);
  }

  return gradient;
}

Real
MooseParsedFunctionWrapper::evaluateDot(Real t, const Point & p)
{
  setupSymbolDerivatives();
  updateSymbols(t, p);
  Real dot = _function_ptr->dot(p, t);

  // Chain rule through the symbols: dG/dt += sum_i (dG/ds_i) ds_i/dt
  for (const auto i : index_range(_symbol_derivatives))
  {
    const auto dG_ds = symbolDerivative(i, t, p);
    if (dG_ds != 0)
      dot += dG_ds * _symbols.timeDerivative(i, t, p);
  }

  return dot;
}

Real
MooseParsedFunctionWrapper::symbolDerivative(const std::size_t i,
                                             const Real t,
                                             const Point & p) const
{
  if (!_symbol_derivatives[i])
    return 0;

  std::vector<Real> args = {p(0), p(1), p(2), t};
  for (const auto * const addr : _addr)
    args.push_back(*addr);

  auto & derivative = *_symbol_derivatives[i];
  const Real result = derivative.Eval(args.data());
  if (derivative.EvalError())
    mooseError("Unable to evaluate the derivative of expression '",
               _function_str,
               "' with respect to symbol '",
               _vars[i],
               "' at ",
               p,
               ", time ",
               t);

  return result;
}

void
MooseParsedFunctionWrapper::updateSymbols(Real t, const Point & pt)
{
  // Constant symbols keep whatever they were last set to, which callers are allowed to change
  // through getVarAddress(), so only the symbols that track something are refreshed here
  for (const auto i : index_range(_addr))
    if (!_symbols.isConstant(i))
      (*_addr[i]) = _symbols.value(i, t, pt);
}
