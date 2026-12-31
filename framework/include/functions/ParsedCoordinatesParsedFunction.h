//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#pragma once

#include "Function.h"
#include "MooseParsedFunctionBase.h"
#include "FunctionParserUtils.h"
#include "ParsedFunctionSymbols.h"

/**
 * Evaluates g(x,y,z,t) = G(x, y, z, t, f(X, Y, Z, T)), where the transformed coordinates X, Y, Z,
 * T, the inner expression f, and the outer expression G are all parsed expressions. Symbols bound
 * with 'symbol_names' and 'symbol_values' are available in every expression; a symbol naming a
 * function is evaluated at the transformed coordinates inside f and at the coordinates this
 * function was called at everywhere else. Derivatives are propagated through the transforms, the
 * symbols, f and G by the chain rule.
 */
class ParsedCoordinatesParsedFunction : public Function,
                                        public MooseParsedFunctionBase,
                                        public FunctionParserUtils<false>
{
public:
  static InputParameters validParams();

  ParsedCoordinatesParsedFunction(const InputParameters & parameters);

  virtual void initialSetup() override;

  using Function::value;
  virtual Real value(Real t, const Point & p) const override;
  virtual ADReal value(const ADReal & t, const ADPoint & p) const override;

  using Function::gradient;
  virtual RealGradient gradient(Real t, const Point & p) const override;

  using Function::timeDerivative;
  virtual Real timeDerivative(Real t, const Point & p) const override;

private:
  /// Point type matching the scalar type \p T, so that Real and AD evaluation share one body
  template <typename T>
  using GenericPoint = Moose::GenericType<Point, Moose::IsADType<T>::value>;

  /// Parse the expression in parameter \p param_name and its derivatives with respect to each of
  /// \p variables, which are the coordinate variables followed by the symbol names
  void setupParser(const std::string & param_name,
                   const std::vector<std::string> & coordinates,
                   SymFunctionPtr & parser,
                   std::vector<SymFunctionPtr> & derivatives);

  /// Evaluate \p parser at \p args, chaining the derivatives of \p args through the symbolic
  /// partial derivatives in \p derivatives. The derivatives are only read for AD evaluation.
  template <typename T>
  T evaluateParser(const SymFunctionPtr & parser,
                   const std::vector<SymFunctionPtr> & derivatives,
                   const std::vector<T> & args) const;

  /// Shared body of the Real and AD evaluations
  template <typename T>
  T genericValue(const T & t, const GenericPoint<T> & p) const;

  /// Derivatives of this function with respect to (x, y, z, t)
  std::array<Real, 4> coordinateDerivatives(Real t, const Point & p) const;

  /// The quantities bound to 'symbol_names', resolved once the other functions exist
  std::unique_ptr<const ParsedFunctionSymbols> _symbols;

  /// Parsed transforms for X, Y, Z, T, as functions of (x, y, z, t) and the symbols
  std::array<SymFunctionPtr, 4> _transforms;

  /// Derivatives of each transform with respect to x, y, z, t and each symbol
  std::array<std::vector<SymFunctionPtr>, 4> _transform_derivatives;

  /// Parsed inner expression f, as a function of the transformed coordinates and the symbols
  SymFunctionPtr _f;

  /// Derivatives of f with respect to X, Y, Z, T and each symbol
  std::vector<SymFunctionPtr> _f_derivatives;

  /// Parsed outer expression G(x, y, z, t, f) and the symbols
  SymFunctionPtr _expression;

  /// Derivatives of G with respect to x, y, z, t, f and each symbol
  std::vector<SymFunctionPtr> _expression_derivatives;
};
