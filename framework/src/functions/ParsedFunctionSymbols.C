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
#include "Postprocessor.h"

ParsedFunctionSymbols::ParsedFunctionSymbols(FEProblemBase & fe_problem,
                                             const std::vector<std::string> & symbol_values,
                                             const THREAD_ID tid)
{
  for (const auto & symbol_value : symbol_values)
  {
    // Case when a Postprocessor is found by the name given in the input values
    const ReporterName r_name(symbol_value, "value");
    if (fe_problem.getReporterData().hasReporterValue<PostprocessorValue>(r_name))
    {
      // A Reporter declaring a 'value' also matches here, and is only reachable by reference
      const Postprocessor * pp = nullptr;
      if (fe_problem.hasUserObject(symbol_value))
        pp = dynamic_cast<const Postprocessor *>(&fe_problem.getUserObjectBase(symbol_value));

      if (pp)
        _sources.push_back(pp);
      else
        _sources.push_back(&fe_problem.getPostprocessorValueByName(symbol_value));
    }

    // Case when a scalar variable is found by the name given in the input values
    else if (fe_problem.hasScalarVariable(symbol_value))
      _sources.push_back(&fe_problem.getScalarVariable(tid, symbol_value));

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

template <typename T, typename P>
T
ParsedFunctionSymbols::valueHelper(const std::size_t i, const T & t, const P & p) const
{
  const auto & source = _sources[i];
  if (const auto constant = std::get_if<Real>(&source))
    return *constant;
  if (const auto tracked = std::get_if<const Real *>(&source))
    return **tracked;
  if (const auto pp = std::get_if<const Postprocessor *>(&source))
    return (*pp)->getCurrentValue();
  if (const auto scalar = std::get_if<const MooseVariableScalar *>(&source))
    return (*scalar)->sln()[0];
  return std::get<const Function *>(source)->value(t, p);
}

Real
ParsedFunctionSymbols::value(const std::size_t i, const Real t, const Point & p) const
{
  return valueHelper(i, t, p);
}

ADReal
ParsedFunctionSymbols::value(const std::size_t i, const ADReal & t, const ADPoint & p) const
{
  return valueHelper(i, t, p);
}

RealGradient
ParsedFunctionSymbols::gradient(const std::size_t i, const Real t, const Point & p) const
{
  const auto & source = _sources[i];
  if (const auto function = std::get_if<const Function *>(&source))
    return (*function)->gradient(t, p);

  // Constants, Reporter values, postprocessors and scalar variables hold a single value for the
  // whole domain
  return 0;
}

Real
ParsedFunctionSymbols::timeDerivative(const std::size_t i, const Real t, const Point & p) const
{
  const auto & source = _sources[i];
  if (const auto function = std::get_if<const Function *>(&source))
    return (*function)->timeDerivative(t, p);

  const Moose::PointArg point_arg = {p};
  if (const auto pp = std::get_if<const Postprocessor *>(&source))
    return (*pp)->dot(point_arg, Moose::currentState());
  if (const auto scalar = std::get_if<const MooseVariableScalar *>(&source))
    return MetaPhysicL::raw_value((*scalar)->dot(point_arg, Moose::currentState()));

  // A constant cannot change in time, and a Reporter value offers no time derivative
  return 0;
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
  if (const auto pp = std::get_if<const Postprocessor *>(&source))
    return (*pp)->getCurrentValue();
  if (const auto scalar = std::get_if<const MooseVariableScalar *>(&source))
    return (*scalar)->sln()[0];
  return 0;
}
