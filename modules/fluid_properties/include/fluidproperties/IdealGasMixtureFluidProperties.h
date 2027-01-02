//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#pragma once

#include "VaporMixtureFluidProperties.h"
#include "NaNInterface.h"
#include "GasTransportUtils.h"

class SinglePhaseFluidProperties;

/**
 * Overrides the value methods for a property from some arguments
 */
#define override_property(want, prop1, prop2)                                                      \
  template <typename CppType>                                                                      \
  CppType want##_from_##prop1##_##prop2##_templ(                                                   \
      const CppType & prop1, const CppType & prop2, const std::vector<CppType> & x) const;         \
  virtual Real want##_from_##prop1##_##prop2(Real prop1, Real prop2, const std::vector<Real> & x)  \
      const override;                                                                              \
  virtual ADReal want##_from_##prop1##_##prop2(                                                    \
      const ADReal & prop1, const ADReal & prop2, const std::vector<ADReal> & x) const override

/**
 * Class for fluid properties of an ideal gas mixture
 */
class IdealGasMixtureFluidProperties : public VaporMixtureFluidProperties, public NaNInterface
{
public:
  static InputParameters validParams();

  IdealGasMixtureFluidProperties(const InputParameters & parameters);

  usingVaporMixtureFluidPropertiesMembers;

  virtual unsigned int numberOfComponents() const override { return _n_components; }

  virtual const SinglePhaseFluidProperties & getPrimaryFluidProperties() const override;
  virtual const SinglePhaseFluidProperties &
  getSecondaryFluidProperties(unsigned int i = 0) const override;

  /**
   * Gets the fluid properties of a component
   *
   * @param[in] i   Index of the component (0 is the primary component)
   */
  const SinglePhaseFluidProperties & getComponentFluidProperties(unsigned int i) const;

  /**
   * Computes the specific enthalpy of a component, which an interdiffusion energy flux
   * sum_k h_k j_k weights with the mass diffusion flux of that component [J/kg]
   *
   * @param[in] p   Pressure [Pa]
   * @param[in] T   Temperature [K]
   * @param[in] i   Index of the component (0 is the primary component)
   */
  Real componentEnthalpy(Real p, Real T, unsigned int i) const;
  ADReal componentEnthalpy(const ADReal & p, const ADReal & T, unsigned int i) const;

  /**
   * Computes the isobaric specific heat of a component [J/(kg K)]
   *
   * @param[in] p   Pressure [Pa]
   * @param[in] T   Temperature [K]
   * @param[in] i   Index of the component (0 is the primary component)
   */
  Real componentIsobaricSpecificHeat(Real p, Real T, unsigned int i) const;
  ADReal componentIsobaricSpecificHeat(const ADReal & p, const ADReal & T, unsigned int i) const;

  /**
   * Computes all mass fractions
   *
   * @param[in] x_secondary   Secondary mass fractions
   */
  template <typename CppType>
  std::vector<CppType>
  secondaryToAllMassFractions_templ(const std::vector<CppType> & x_secondary) const;
  std::vector<ADReal> secondaryToAllMassFractions(const std::vector<ADReal> & x_secondary) const;
  std::vector<Real> secondaryToAllMassFractions(const std::vector<Real> & x_secondary) const;

  /**
   * Computes the mixture specific heat ratio
   *
   * @param[in] p   Pressure
   * @param[in] T   Temperature
   * @param[in] x   All mass fractions
   */
  template <typename CppType>
  CppType mixtureSpecificHeatRatio_templ(const CppType & p,
                                         const CppType & T,
                                         const std::vector<CppType> & x) const;
  ADReal
  mixtureSpecificHeatRatio(const ADReal & p, const ADReal & T, const std::vector<ADReal> & x) const;
  Real mixtureSpecificHeatRatio(Real p, Real T, const std::vector<Real> & x) const;

  /**
   * Computes the specific heat ratio of a mixture whose components all have constant specific
   * heats. Deprecated: use the version with pressure and temperature arguments.
   *
   * @param[in] x   All mass fractions
   */
  ADReal mixtureSpecificHeatRatio(const std::vector<ADReal> & x) const;
  Real mixtureSpecificHeatRatio(const std::vector<Real> & x) const;

  /**
   * Computes the mixture molar mass
   *
   * @param[in] x   All mass fractions
   */
  template <typename CppType>
  CppType mixtureMolarMass_templ(const std::vector<CppType> & x) const;
  ADReal mixtureMolarMass(const std::vector<ADReal> & x) const;
  Real mixtureMolarMass(const std::vector<Real> & x) const;

  /**
   * Computes molar fractions
   *
   * @param[in] x   All mass fractions
   */
  template <typename CppType>
  std::vector<CppType> molarFractionsFromMassFractions_templ(const std::vector<CppType> & x) const;
  std::vector<ADReal> molarFractionsFromMassFractions(const std::vector<ADReal> & x) const;
  std::vector<Real> molarFractionsFromMassFractions(const std::vector<Real> & x) const;

  /// Keeps the version of the base class, which takes the molar masses of the components
  using VaporMixtureFluidProperties::massFractionsFromMolarFractions;

  /**
   * Computes mass fractions, the inverse of molarFractionsFromMassFractions
   *
   * @param[in] psi   All molar fractions
   */
  template <typename CppType>
  std::vector<CppType>
  massFractionsFromMolarFractions_templ(const std::vector<CppType> & psi) const;
  std::vector<ADReal> massFractionsFromMolarFractions(const std::vector<ADReal> & psi) const;
  std::vector<Real> massFractionsFromMolarFractions(const std::vector<Real> & psi) const;

  override_property(p, v, e);
  override_property(T, v, e);
  override_property(v, p, T);
  override_property(rho, p, T);
  override_property(e, p, T);
  override_property(h, p, T);
  override_property(T, p, h);
  override_property(s, p, T);
  override_property(c, p, T);
  override_property(cp, p, T);
  override_property(cv, p, T);
  override_property(mu, p, T);
  override_property(k, p, T);
  override_property(e, p, rho);

#undef override_property

  /**
   * Computes the Chapman-Enskog binary diffusion coefficient of a pair of components, which must
   * both have Lennard-Jones parameters (see IdealGasMixtureInterface) [m^2/s]
   */
  virtual Real
  binaryDiffusionCoefficient(Real p, Real T, unsigned int i, unsigned int j) const override;
  virtual ADReal binaryDiffusionCoefficient(const ADReal & p,
                                            const ADReal & T,
                                            unsigned int i,
                                            unsigned int j) const override;

  /**
   * Computes the mixture-averaged diffusion coefficient of a component, which approximates its
   * diffusion through the remaining components with a single Fickian coefficient, from the
   * Chapman-Enskog binary diffusion coefficients with the rule of Wilke (see the gas transport
   * utilities) [m^2/s]. All components must have Lennard-Jones parameters.
   *
   * @param[in] p             Pressure [Pa]
   * @param[in] T             Temperature [K]
   * @param[in] x_secondary   Secondary mass fractions
   * @param[in] i             Index of the component (0 is the primary component)
   */
  template <typename CppType>
  CppType mixtureAveragedDiffusionCoefficient_templ(const CppType & p,
                                                    const CppType & T,
                                                    const std::vector<CppType> & x_secondary,
                                                    unsigned int i) const;
  Real mixtureAveragedDiffusionCoefficient(Real p,
                                           Real T,
                                           const std::vector<Real> & x_secondary,
                                           unsigned int i) const;
  ADReal mixtureAveragedDiffusionCoefficient(const ADReal & p,
                                             const ADReal & T,
                                             const std::vector<ADReal> & x_secondary,
                                             unsigned int i) const;

protected:
  /// Names of component fluid properties
  const std::vector<UserObjectName> _component_fp_names;
  /// Number of components
  const unsigned int _n_components;
  /// Number of secondary components
  const unsigned int _n_secondary_components;

  /// Component fluid properties objects
  std::vector<const SinglePhaseFluidProperties *> _component_fps;
  /// Lennard-Jones parameters of the components, or nullptr for components without them
  std::vector<const GasTransportUtils::LennardJonesParameters *> _lennard_jones;

  /// Whether all components have constant specific heats, so that the internal energy is linear
  /// in temperature and the temperature follows explicitly from it
  bool _constant_specific_heats;
  /// Temperature at which Newton's method starts to compute the temperature from the internal
  /// energy when some components have temperature-dependent specific heats [K]
  Real _T_newton_start;

  /// Rules that combine the viscosities and thermal conductivities of the components
  enum class TransportMixingRule
  {
    MOLE_FRACTION_AVERAGE,
    WILKE
  };
  /// Rule that combines the viscosities and thermal conductivities of the components
  const TransportMixingRule _transport_mixing_rule;
  ///@{ Factors (M_j / M_i)^(1/4) and [8 (1 + M_i / M_j)]^(-1/2) of the interaction factors of
  /// Wilke, which depend on the molar masses M_i and M_j of components i and j only
  std::vector<std::vector<Real>> _wilke_molar_mass_factor;
  std::vector<std::vector<Real>> _wilke_normalization;
  ///@}

private:
  /**
   * Combines a transport property of the components with the transport mixing rule. The option
   * wilke weights the component values with the interaction factors of Wilke, computed from the
   * component viscosities and molar masses, which gives the rule of Wilke for the viscosity and
   * that of Mason and Saxena for the thermal conductivity.
   *
   * @param[in] psi   Molar fractions of the components
   * @param[in] y     Transport property of the components
   * @param[in] mu    Viscosities of the components, used by the rule of Wilke only
   */
  template <typename CppType>
  CppType mixTransportProperty(const std::vector<CppType> & psi,
                               const std::vector<CppType> & y,
                               const std::vector<CppType> & mu) const;

  /// Implements binaryDiffusionCoefficient for Real and AD arguments
  template <typename CppType>
  CppType binaryDiffusionCoefficient_templ(const CppType & p,
                                           const CppType & T,
                                           unsigned int i,
                                           unsigned int j) const;

  /// Implements the deprecated mixtureSpecificHeatRatio(x)
  template <typename CppType>
  CppType constantSpecificHeatRatio(const std::vector<CppType> & x) const;

  /**
   * Computes the temperature from a mass-specific energy of the mixture, either the specific
   * internal energy or the specific enthalpy, which do not depend on pressure for an ideal gas, by
   * solving energy = sum_k x_k z_k(T) for the temperature. When all components have constant
   * specific heats, the energy is linear in temperature and the temperature follows explicitly;
   * otherwise it comes from Newton's method.
   *
   * @param[in] energy     Specific internal energy or specific enthalpy [J/kg]
   * @param[in] x          All mass fractions
   * @param[in] enthalpy   Whether the energy is the specific enthalpy rather than the specific
   *                       internal energy
   * @param[in] caller     Name of the calling property function, for error messages
   */
  template <typename CppType>
  CppType temperatureFromEnergy(const CppType & energy,
                                const std::vector<CppType> & x,
                                bool enthalpy,
                                const std::string & caller) const;
};
