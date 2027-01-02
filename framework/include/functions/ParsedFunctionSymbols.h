//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#pragma once

#include "MooseTypes.h"
#include "ADReal.h"

#include <string>
#include <variant>
#include <vector>

class FEProblemBase;
class Function;
class MooseVariableScalar;
class Postprocessor;

/**
 * Resolves the 'symbol_values' entries of a parsed function object to the quantities they name.
 * Each entry is a postprocessor name, a scalar variable name, a function name, or a constant
 * number. Postprocessor and scalar variable values follow the solution, while function symbols are
 * evaluated at the point the expression is evaluated at.
 * @see MooseParsedFunctionBase for the 'symbol_names' and 'symbol_values' parameters
 */
class ParsedFunctionSymbols
{
public:
  /**
   * @param fe_problem Problem used to look up postprocessors, scalar variables and functions
   * @param symbol_values The 'symbol_values' entries to resolve
   * @param tid Thread id of the object owning the expression
   */
  ParsedFunctionSymbols(FEProblemBase & fe_problem,
                        const std::vector<std::string> & symbol_values,
                        const THREAD_ID tid = 0);

  /// The number of resolved symbols
  std::size_t size() const { return _sources.size(); }

  ///@{ Value of symbol \p i, with function symbols evaluated at (t, p)
  Real value(std::size_t i, Real t, const Point & p) const;
  ADReal value(std::size_t i, const ADReal & t, const ADPoint & p) const;
  ///@}

  /**
   * Spatial gradient of symbol \p i, with function symbols differentiated at (t, p). Every other
   * kind of symbol holds one value for the whole domain and so has no spatial variation.
   */
  RealGradient gradient(std::size_t i, Real t, const Point & p) const;

  /**
   * Time derivative of symbol \p i, with function symbols differentiated at (t, p). Postprocessors
   * and scalar variables are asked through the functor dot() interface, which reports whatever
   * those objects can provide: a post-processor warns once and returns zero, since it cannot
   * differentiate itself.
   */
  Real timeDerivative(std::size_t i, Real t, const Point & p) const;

  /**
   * Value of symbol \p i before any evaluation has taken place, for initializing a parser. Function
   * symbols have no value without a point to evaluate at and are reported as zero.
   */
  Real initialValue(std::size_t i) const;

  /**
   * Whether symbol \p i is a constant, so that nothing an evaluation does can change its value. A
   * consumer that caches symbol values must leave these alone after initializing them, because
   * MooseParsedFunction lets callers overwrite a constant symbol through getVarAddress().
   */
  bool isConstant(std::size_t i) const;

private:
  /**
   * A constant, a Reporter value tracked by reference, a postprocessor, a scalar variable, or a
   * function. Postprocessors and scalar variables are kept as objects rather than as references to
   * their values so that their derivatives can be requested through the functor interface.
   */
  using Source = std::variant<Real,
                              const Real *,
                              const Postprocessor *,
                              const MooseVariableScalar *,
                              const Function *>;

  /// The quantity each entry of 'symbol_values' names, in input order
  std::vector<Source> _sources;

  /// Implementation of the value() overloads, for matching plain or AD time and point types
  template <typename T, typename P>
  T valueHelper(std::size_t i, const T & t, const P & p) const;
};
