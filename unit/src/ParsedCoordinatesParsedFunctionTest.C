//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#include "MooseObjectUnitTest.h"
#include "Function.h"

/**
 * Tests ParsedCoordinatesParsedFunction against a closed form. The inner expression is
 * f(x, y, z, t) = x^2 + 2 y + 3 z + 4 t, evaluated at the parsed coordinates
 * (X, Y, Z, T) = (2 x + y, y^2, z, t + x), and the outer expression is G = f^2 + x y + t, so
 *   g(x, y, z, t) = F^2 + x y + t,  F = (2 x + y)^2 + 2 y^2 + 3 z + 4 (t + x),
 * whose derivatives are all known analytically. Every check runs both with the inner expression
 * written out directly and with it reached through a function-valued symbol.
 */
class ParsedCoordinatesParsedFunctionTest : public MooseObjectUnitTest
{
public:
  ParsedCoordinatesParsedFunctionTest() : MooseObjectUnitTest("MooseUnitApp") { buildFunctions(); }

protected:
  /**
   * Build the composed function with the inner expression reached either directly or through a
   * function-valued symbol, which must give identical results.
   */
  const Function & buildFunction(const std::string & name, bool through_symbol)
  {
    InputParameters params = _factory.getValidParams("ParsedCoordinatesParsedFunction");
    if (through_symbol)
    {
      params.set<std::string>("f_at_transformed_coords") = "inner";
      params.set<std::vector<std::string>>("symbol_names") = {"inner"};
      params.set<std::vector<std::string>>("symbol_values") = {"inner"};
    }
    else
      params.set<std::string>("f_at_transformed_coords") = "x*x + 2*y + 3*z + 4*t";
    params.set<std::string>("x_transform") = "2*x + y";
    params.set<std::string>("y_transform") = "y*y";
    params.set<std::string>("t_transform") = "t + x";
    params.set<std::string>("expression") = "f*f + x*y + t";
    _fe_problem->addFunction("ParsedCoordinatesParsedFunction", name, params);

    auto & f = _fe_problem->getFunction(name);
    f.initialSetup();
    return f;
  }

  void buildFunctions()
  {
    InputParameters inner = _factory.getValidParams("ParsedFunction");
    inner.set<std::string>("expression") = "x*x + 2*y + 3*z + 4*t";
    _fe_problem->addFunction("ParsedFunction", "inner", inner);
    // MooseParsedFunction builds its parser in initialSetup rather than its constructor
    _fe_problem->getFunction("inner").initialSetup();

    _g = &buildFunction("g", false);
    _g_symbol = &buildFunction("g_symbol", true);
  }

  ///@{ The inner function at the parsed coordinates, and its derivatives in (x, y, z, t)
  static Real innerValue(Real t, const Point & p)
  {
    return Utility::pow<2>(2 * p(0) + p(1)) + 2 * Utility::pow<2>(p(1)) + 3 * p(2) + 4 * (t + p(0));
  }
  static Real innerDx(Real /*t*/, const Point & p) { return 4 * (2 * p(0) + p(1)) + 4; }
  static Real innerDy(Real /*t*/, const Point & p) { return 2 * (2 * p(0) + p(1)) + 4 * p(1); }
  static Real innerDz(Real /*t*/, const Point & /*p*/) { return 3; }
  static Real innerDt(Real /*t*/, const Point & /*p*/) { return 4; }
  ///@}

  ///@{ The composed function and its derivatives in (x, y, z, t)
  static Real exactValue(Real t, const Point & p)
  {
    return Utility::pow<2>(innerValue(t, p)) + p(0) * p(1) + t;
  }
  static Real exactDx(Real t, const Point & p)
  {
    return 2 * innerValue(t, p) * innerDx(t, p) + p(1);
  }
  static Real exactDy(Real t, const Point & p)
  {
    return 2 * innerValue(t, p) * innerDy(t, p) + p(0);
  }
  static Real exactDz(Real t, const Point & p) { return 2 * innerValue(t, p) * innerDz(t, p); }
  static Real exactDt(Real t, const Point & p) { return 2 * innerValue(t, p) * innerDt(t, p) + 1; }
  ///@}

  /**
   * Compare against the closed form to round-off. The parsed expressions evaluate in double
   * precision and the function parser's optimizer is free to reassociate them, so agreement is
   * to a few ulp rather than exact.
   */
  static void expectClose(Real computed, Real expected)
  {
    EXPECT_NEAR(computed, expected, 1e-12 * (1 + std::abs(expected)));
  }

  /// Evaluation points, chosen to make every transform and every chain-rule term nonzero
  const std::vector<std::pair<Real, Point>> _points = {{0.25, Point(0.3, -0.7, 1.1)},
                                                       {3.0, Point(1.5, 2.0, -0.5)}};

  /// The composed function, with the inner expression written out directly
  const Function * _g;

  /// The same composition, with the inner expression reached through a function-valued symbol
  const Function * _g_symbol;
};

TEST_F(ParsedCoordinatesParsedFunctionTest, value)
{
  for (const auto * const g : {_g, _g_symbol})
    for (const auto & [t, p] : _points)
      expectClose(g->value(t, p), exactValue(t, p));
}

TEST_F(ParsedCoordinatesParsedFunctionTest, gradient)
{
  for (const auto * const g : {_g, _g_symbol})
    for (const auto & [t, p] : _points)
    {
      const auto grad = g->gradient(t, p);
      expectClose(grad(0), exactDx(t, p));
      expectClose(grad(1), exactDy(t, p));
      expectClose(grad(2), exactDz(t, p));
    }
}

TEST_F(ParsedCoordinatesParsedFunctionTest, timeDerivative)
{
  for (const auto * const g : {_g, _g_symbol})
    for (const auto & [t, p] : _points)
      expectClose(g->timeDerivative(t, p), exactDt(t, p));
}

TEST_F(ParsedCoordinatesParsedFunctionTest, adValue)
{
  for (const auto * const g : {_g, _g_symbol})
    for (const auto & [t, p] : _points)
    {
      // Seed unit derivatives in x, y, z (slots 0-2) and t (slot 3)
      ADPoint ad_p(p);
      ADReal ad_t(t);
      for (const auto i : make_range(3))
        Moose::derivInsert(ad_p(i).derivatives(), i, 1.0);
      Moose::derivInsert(ad_t.derivatives(), 3, 1.0);

      const ADReal value = g->value(ad_t, ad_p);

      expectClose(MetaPhysicL::raw_value(value), exactValue(t, p));
      expectClose(value.derivatives()[0], exactDx(t, p));
      expectClose(value.derivatives()[1], exactDy(t, p));
      expectClose(value.derivatives()[2], exactDz(t, p));
      expectClose(value.derivatives()[3], exactDt(t, p));
    }
}
