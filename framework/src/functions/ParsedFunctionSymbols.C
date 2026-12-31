//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#include "ParsedFunctionSymbols.h"

#include "FEProblemBase.h"
#include "Function.h"
#include "MooseVariableScalar.h"
#include "MooseUtils.h"

ParsedFunctionSymbols::ParsedFunctionSymbols(FEProblemBase & fe_problem,
                                             const std::vector<std::string> & symbol_values,
                                             const THREAD_ID tid)
{
  for (const auto & symbol_value : symbol_values)
  {
    // Case when a Postprocessor is found by the name given in the input values
    const ReporterName r_name(symbol_value, "value");
    if (fe_problem.getReporterData().hasReporterValue<PostprocessorValue>(r_name))
      _sources.push_back(&fe_problem.getPostprocessorValueByName(symbol_value));

    // Case when a scalar variable is found by the name given in the input values
    else if (fe_problem.hasScalarVariable(symbol_value))
      _sources.push_back(&fe_problem.getScalarVariable(tid, symbol_value).sln()[0]);

    // Case when a function is found by the name given in the input values
    else if (fe_problem.hasFunction(symbol_value))
    {
      const Function & function = fe_problem.getFunction(symbol_value, tid);
      _sources.push_back(&function);
    }

    // Case when a Real is supplied
    else
    {
      try
      {
        _sources.push_back(MooseUtils::convert<Real>(symbol_value, true));
      }
      catch (const std::invalid_argument & e)
      {
        mooseError("'No postprocessor, scalar variable, or function with the name '",
                   symbol_value,
                   "' found. ",
                   e.what());
      }
    }
  }
}

Real
ParsedFunctionSymbols::value(const std::size_t i, const Real t, const Point & p) const
{
  const auto & source = _sources[i];
  if (const auto constant = std::get_if<Real>(&source))
    return *constant;
  if (const auto tracked = std::get_if<const Real *>(&source))
    return **tracked;
  return std::get<const Function *>(source)->value(t, p);
}

ADReal
ParsedFunctionSymbols::value(const std::size_t i, const ADReal & t, const ADPoint & p) const
{
  const auto & source = _sources[i];
  if (const auto constant = std::get_if<Real>(&source))
    return *constant;
  if (const auto tracked = std::get_if<const Real *>(&source))
    return **tracked;
  return std::get<const Function *>(source)->value(t, p);
}

bool
ParsedFunctionSymbols::isConstant(const std::size_t i) const
{
  return std::holds_alternative<Real>(_sources[i]);
}

Real
ParsedFunctionSymbols::initialValue(const std::size_t i) const
{
  const auto & source = _sources[i];
  if (const auto constant = std::get_if<Real>(&source))
    return *constant;
  if (const auto tracked = std::get_if<const Real *>(&source))
    return **tracked;
  return 0;
}
