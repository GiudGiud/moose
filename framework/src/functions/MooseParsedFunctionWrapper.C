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
  updateSymbols(t, p);
  return _function_ptr->gradient(p, t);
}

Real
MooseParsedFunctionWrapper::evaluateDot(Real t, const Point & p)
{
  updateSymbols(t, p);
  return _function_ptr->dot(p, t);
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
