#ifndef COOLPROPMODELCALC_H
#define COOLPROPMODELCALC_H

/*---------------------------------------------------------------------------*\
  CoolPropModelCalc.H

  A CoolProp (6.4.x) backed reconstruction of the REFPROP-based "modelCalc"
  thermo/model class used by HRMFoam (github.com/davidpschmidt/HRMFoam).

  ---------------------------------------------------------------------------
  STATUS / SCOPE  -- read this before integrating
  ---------------------------------------------------------------------------
  The public interface below was reconstructed from the *usage* of modelCalc
  in createFields.H and readThermodynamicProperties.H. The modelCalc header
  itself was not available, so the following distinction matters:

  VERIFIED against observed usage (safe to rely on):
      - constructor parameter list and order
      - p()
      - update_props(h, x, y, rho)
      - update_psi(rho, y, x, h)
      - rhoL(), rhoV(), rhog(), psi(), K(), cpGas(), set_alpha(alpha)

  RECONSTRUCTED -- you MUST reconcile with the real modelCalc.H:
      1) Base class. modelCalc is handed to
             compressible::turbulenceModel::New(rho, U, phi, Model)
         so it must be usable as a fluidThermo&. CoolPropModelCalc now
         derives from fluidThermo. basicThermo owns the p and T fields
         (via lookupOrConstruct); CoolPropModelCalc owns the remainder
         (psi, mu, alpha "thermalDiff", rhoL, rhoV, …).
      2) The HRM model-term routines (equilibrium quality xbar, Downar-Zapolski
         relaxation time theta, source M and dM/dp) live in xEqn.H / pEqn.H,
         which were not available. They are provided here as helpers; rename to
         match your actual call sites.

  UNITS: CoolProp's low-level AbstractState API is mass-based SI
  (Pa, J/kg, kg/m^3, K) -- identical to OpenFOAM. The molar<->mass and
  kPa<->Pa conversions that REFPROP required are intentionally ABSENT.
  When grafting, delete any such conversions from the old code.
\*---------------------------------------------------------------------------*/

#include <memory>

// CoolProp 6.4.x low-level (performant) API
#include "AbstractState.h"
#include "CoolProp.h"
#include "DataStructures.h"   // PQ_INPUTS, HmassP_INPUTS, QT_INPUTS, iDmass, iP, iHmass ...

#include "fluidThermo.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "dimensionedScalar.H"
#include "Switch.H"
#include "IOdictionary.H"



namespace Foam
{

/*---------------------------------------------------------------------------*\
                       Class CoolPropModelCalc Declaration
\*---------------------------------------------------------------------------*/

class CoolPropModelCalc
:
    public fluidThermo
{
    // Private data

    const fvMesh& mesh_;

    // --- Downar-Zapolski / HRM parameters (from thermophysicalProperties) ---
    dimensionedScalar theta_0_;        // Theta_0   [s]
    scalar pNonDimExp_;     // exponent b on dimensionless dp  [-]
    Switch            pcritical_;      // use critical-pressure (high-p) form
    Switch            compressible_;   // retain (d rho/d p) two-phase term
    dimensionedScalar theta_floor_;    // lower clip on theta  [s]
    dimensionedScalar theta_max_;      // upper clip on theta  [s]  (prevents alphaV→0 divergence)
    scalar alphaFracExp_;   // exponent a on void fraction  [-]

    // --- references to externally owned solver fields ---
    volScalarField& rho_;
    volScalarField& x_;
    volScalarField& y_;
    volVectorField& U_;

    IOobject::writeOption cw_;

    // --- fluid identification + constants read from thermophysicalProperties --
    word    fluidName_;     // condensable, e.g. "Water"
    word    gasName_;       // non-condensable, e.g. "Nitrogen"
    scalar  pCrit_;         // critical pressure of condensable [Pa]
    scalar  pMin_, pMax_;   // pressure bounds for condensable lookups [Pa]
    scalar  pMinGas_;       // pressure floor for non-condensable gas lookups [Pa]
                            // auto-set to max(pMin_, gas triple-point pressure)
    Switch  adiabatic_;     // mirror of the solver's 'adiabatic' switch
    word    adiabatInletPatch_; // patch whose area-avg h sets h_ uniformly
                                // when adiabatic=yes (empty → use initFromT)
    dimensionedScalar cpGas_;

    // --- CoolProp states (reused; do NOT use PropsSI per cell) ---
    std::shared_ptr<CoolProp::AbstractState> fluid_;  // condensable
    std::shared_ptr<CoolProp::AbstractState> gas_;    // non-condensable

    // --- owned thermodynamic fields ---
    // NOTE: p_ and T_ are NOT declared here; they are owned by the
    //       basicThermo base via lookupOrConstruct and accessed as
    //       the protected members basicThermo::p_ and basicThermo::T_.

    // h_ is constructed from T (read by basicThermo) at startup, following
    // exactly the heThermo pattern: NO_READ, boundary types derived from T's
    // boundary types via basicThermo::heBoundaryTypes(). fixedValue T patches
    // become fixedEnergy h patches; zeroGradient T → gradientEnergy h.
    volScalarField h_;        // specific enthalpy  [J/kg]

    volScalarField psi_;      // two-phase compressibility (d rho/d p)|x,h
    volScalarField mu_;       // mixture dynamic viscosity
    volScalarField alpha_;    // thermal diffusivity (k/cp) for turbulence
                              // (IOobject name "thermalDiff" — distinct from
                              //  basicThermo::alpha_ "thermo:alpha")
    volScalarField rhoL_;     // sat. liquid density at local p
    volScalarField rhoV_;     // sat. vapor  density at local p
    volScalarField rhog_;     // non-condensable gas density
    volScalarField K_;        // mixture thermal conductivity
    volScalarField hL_;       // sat. liquid enthalpy at local p
    volScalarField hV_;       // sat. vapor  enthalpy at local p
    volScalarField psat_;     // saturation (vapor) pressure at local T

        // --- cached HRM model-term fields (filled by update()) ---
        volScalarField MSave_;    // model source term M        [1/s]
        volScalarField dMdp_;     // d M / d p                  [kg^-1 m s]
        volScalarField xbar_;     // equilibrium quality        [-]
        volScalarField theta_;    // relaxation time            [s]
        volScalarField LiqMolA_;  // mole frac. species a, liq  [-]
        volScalarField VapMolA_;  // mole frac. species a, vap  [-]

    // Private Member Functions

    //- Read fluid names / constants from thermophysicalProperties dict
    void readControls();

    //- Build the reusable CoolProp AbstractState objects
    void buildStates();

        //- Fill h_ cell-by-cell and patch-by-patch from T_ and p_ via CoolProp.
    //  Called once after buildStates() in the constructor.
    //  Mirrors heThermo::init(p_, T_, he_).
    void initFromT();

    //- CoolProp enthalpy lookup at (p [Pa], T [K]).
    //  Falls back to saturated-liquid h when PT_INPUTS fails (two-phase dome).
    scalar hFromPT(scalar p, scalar T) const;

    //- HRM model source M [1/s] evaluated at an arbitrary pressure field
        //  (used for M and, by finite difference over dp, for dM/dp)
        tmp<volScalarField> modelSource
        (
            const volScalarField& pUse,
            const volScalarField& h,
            const volScalarField& x,
            const volScalarField& rho
        ) const;

    //- Disallow default bitwise copy/assignment
    CoolPropModelCalc(const CoolPropModelCalc&) = delete;
    void operator=(const CoolPropModelCalc&) = delete;


public:

    TypeName("CoolPropModelCalc");

    // Constructor -- EXACT parameter order observed in createFields.H

    // NOTE: h is no longer a constructor parameter. T is read by basicThermo
    // (MUST_READ from the time directory) and h is derived from it via
    // CoolProp PT lookups, exactly as heThermo derives he from T.
    CoolPropModelCalc
        (
            const dimensionedScalar& theta_0,
            const dimensionedScalar& pNonDimExp,
            const Switch&            pcritical,
            const Switch&            compressible,
            const dimensionedScalar& theta_floor,
            const dimensionedScalar& theta_max,
            const dimensionedScalar& alphaFracExp,
            volScalarField&          rho,
            volScalarField&          x,
            volScalarField&          y,
            volVectorField&          U,
            IOobject::writeOption    conditionalWrite
            );

    //- Destructor
    virtual ~CoolPropModelCalc() = default;


    // -----------------------------------------------------------------------
    // fluidThermo / basicThermo pure-virtual overrides
    // -----------------------------------------------------------------------

    //- Update thermo (no-op here; update_props is called explicitly by solver)
    virtual void correct() override {}

    virtual word thermoName() const override { return "CoolPropModelCalc"; }
    virtual bool incompressible() const override { return false; }
    virtual bool isochoric()      const override { return false; }

    // Density
    virtual tmp<volScalarField> rho() const override;
    virtual tmp<scalarField>    rho(const label patchi) const override;

    // Enthalpy field (owned; derived from T at startup, then solved in hEqn)
    virtual volScalarField&       he()       override { return h_; }
    virtual const volScalarField& he() const override { return h_; }

    // he(p, T, ...) — evaluated via CoolProp PT_INPUTS.
    // Called by fixedEnergyFvPatchScalarField and
    // gradientEnergyFvPatchScalarField during BC updates to keep h consistent
    // with the T boundary conditions.
    virtual tmp<volScalarField> he
    (
        const volScalarField& p,
        const volScalarField& T
    ) const override;
    virtual tmp<scalarField> he
    (
        const scalarField& p,
        const scalarField& T,
        const labelList& cells
    ) const override;
    virtual tmp<scalarField> he
    (
        const scalarField& p,
        const scalarField& T,
        const label patchi
    ) const override;

    //- Chemical enthalpy (zero for this mixture model)
    virtual tmp<volScalarField> hc() const override;

    //- Temperature from h (not implemented; CoolProp update_props sets T)
    virtual tmp<scalarField> THE
    (
        const scalarField& h,
        const scalarField& p,
        const scalarField& T0,
        const labelList& cells
    ) const override;
    virtual tmp<scalarField> THE
    (
        const scalarField& h,
        const scalarField& p,
        const scalarField& T0,
        const label patchi
    ) const override;

    // Heat capacities
    virtual tmp<volScalarField> Cp() const override;
    virtual tmp<scalarField> Cp
    (
        const scalarField& p,
        const scalarField& T,
        const label patchi
    ) const override;
    virtual tmp<scalarField> Cp
    (
        const scalarField& p,
        const scalarField& T,
        const labelList& cells
    ) const override;

    virtual tmp<volScalarField> Cv() const override;
    virtual tmp<scalarField> Cv
    (
        const scalarField& p,
        const scalarField& T,
        const label patchi
    ) const override;

    virtual tmp<scalarField> rhoEoS
    (
        const scalarField& p,
        const scalarField& T,
        const labelList& cells
    ) const override;

    virtual tmp<volScalarField> gamma() const override;
    virtual tmp<scalarField> gamma
    (
        const scalarField& p,
        const scalarField& T,
        const label patchi
    ) const override;

    virtual tmp<volScalarField> Cpv() const override;
    virtual tmp<scalarField> Cpv
    (
        const scalarField& p,
        const scalarField& T,
        const label patchi
    ) const override;

    virtual tmp<volScalarField> CpByCpv() const override;
    virtual tmp<scalarField> CpByCpv
    (
        const scalarField& p,
        const scalarField& T,
        const label patchi
    ) const override;

    //- Molecular weight [kg/kmol] — approximate (water 18 kg/kmol)
    virtual tmp<volScalarField> W() const override;

    // Transport
    virtual tmp<volScalarField> mu() const override;
    virtual tmp<scalarField>    mu(const label patchi) const override;

    //- Override basicThermo::alpha() to return our CoolProp-computed
    //  thermal diffusivity ("thermalDiff") instead of the zero-initialised
    //  basicThermo::alpha_ ("thermo:alpha").
    virtual const volScalarField& alpha() const override { return alpha_; }
    virtual const scalarField& alpha(const label patchi) const override
    {
        return alpha_.boundaryField()[patchi];
    }

    virtual tmp<volScalarField> kappa() const override;
    virtual tmp<scalarField>    kappa(const label patchi) const override;

    virtual tmp<volScalarField> alphahe() const override;
    virtual tmp<scalarField>    alphahe(const label patchi) const override;

    virtual tmp<volScalarField> kappaEff(const volScalarField& alphat) const override;
    virtual tmp<scalarField>    kappaEff
    (
        const scalarField& alphat,
        const label patchi
    ) const override;

    virtual tmp<volScalarField> alphaEff(const volScalarField& alphat) const override;
    virtual tmp<scalarField>    alphaEff
    (
        const scalarField& alphat,
        const label patchi
    ) const override;

    //- Density correction (called by some pressure solvers; update rho_ in-place)
    virtual void correctRho
    (
        const volScalarField& deltaRho,
        const dimensionedScalar& rhoMin,
        const dimensionedScalar& rhoMax
    ) override;
    virtual void correctRho(const volScalarField& deltaRho) override;

    //- Compressibility [s^2/m^2]
    virtual const volScalarField& psi() const override { return psi_; }


    // -----------------------------------------------------------------------
    // HRMFoam-specific interface (VERIFIED)
    // -----------------------------------------------------------------------

    //- Refresh saturation/phase properties from current p_ and h
    //  (rhoL, rhoV, rhog, hL, hV, K, mu, psat, T)
    void update_props
        (
            const volScalarField& h,
            const volScalarField& x,
            const volScalarField& y,
            volScalarField& rho
            );

    //- Refresh two-phase compressibility psi_ (gated by 'compressible')
    void update_psi
        (
            const volScalarField& rho,
            const volScalarField& y,
            const volScalarField& x,
            const volScalarField& h
            );

    //- Saturated / gas densities and mixture properties
    const volScalarField& rhoL() const { return rhoL_; }
    const volScalarField& rhoV() const { return rhoV_; }
    const volScalarField& rhog() const { return rhog_; }
    const volScalarField& K()    const { return K_;    }

    //- Non-condensable specific heat (constant)
    const dimensionedScalar& cpGas() const { return cpGas_; }

    //- Set the thermal diffusivity used by the turbulence model
    void set_alpha(const volScalarField& a) { alpha_ = a; }

    //- Reconstruct h_ from the current T_ and p_ fields.
    //  Call this whenever T changes outside of the hEqn loop
    //  (e.g. after loading a restart).
    void correctEnergy() { initFromT(); }

    // -----------------------------------------------------------------------
    // HRMFoam-specific interface (RECONSTRUCTED)
    // -----------------------------------------------------------------------


    inline scalar pMin() const { return pMin_; }
    inline scalar pMax() const { return pMax_; }

        //- Per-timestep combined update: refresh properties and recompute
        //  xbar, theta, M and dM/dp. 'dp' is the stabilised pressure step
        //  used for the finite-difference dM/dp (i.e. stabilise(dp,dpMin)).
        void update
        (
            const volScalarField& h,
            const volScalarField& rho,
            const volScalarField& x,
            const volScalarField& y,
            const volScalarField& dp
        );

        //- Relaxation source  (xbar - x)/theta   [1/s]   (used in xEqn.H)
        tmp<volScalarField> DxDt() const;

        //- Cached model source term M            [1/s]
        const volScalarField& MTerm() const { return MSave_; }

        //- Cached derivative dM/dp               [kg^-1 m s]
        const volScalarField& dMdp() const { return dMdp_; }

        //- Mole fractions of the condensable species per phase
        const volScalarField& Liq_Mol_a() const { return LiqMolA_; }
        const volScalarField& Vap_Mol_a() const { return VapMolA_; }

    // -----------------------------------------------------------------------
    // Saturation helpers (RECONSTRUCTED)
    // -----------------------------------------------------------------------

    //- Saturation (vapor) pressure field at local temperature
    const volScalarField& psat() const { return psat_; }

    //- Equilibrium quality xbar = (h - hL)/(hV - hL), clipped to [0,1]
    tmp<volScalarField> equilibriumQuality(const volScalarField& h) const;

    //- Vapor void fraction alpha_v = (rhoL - rho)/(rhoL - rhoV), clipped
    tmp<volScalarField> voidFraction(const volScalarField& rho) const;

    //- Downar-Zapolski relaxation timescale theta  [s]
    tmp<volScalarField> relaxationTime
        (
            const volScalarField& rho,
            const volScalarField& x
            ) const;
};


} // End namespace Foam


// ************************************************************************* //

#endif // COOLPROPMODELCALC_H
