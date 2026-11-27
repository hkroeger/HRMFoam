/*---------------------------------------------------------------------------*\
  CoolPropModelCalc.C

  Implementation. The CoolProp property evaluation here is the verified
  REFPROP replacement. See the header for what is reconstructed vs verified.

  CoolProp call cheatsheet (mass-based SI):
      state->update(PQ_INPUTS,    p, Q);      // p [Pa], Q in [0,1]
      state->update(HmassP_INPUTS,h, p);      // h [J/kg], p [Pa]
      state->update(QT_INPUTS,    Q, T);      // Q, T [K]  -> p() gives psat(T)
      state->rhomass();   // kg/m^3
      state->hmass();     // J/kg
      state->T();         // K
      state->p();         // Pa
      state->viscosity(); // Pa.s
      state->conductivity();              // W/(m.K)
      state->first_partial_deriv(iDmass, iP, iHmass);  // (d rho/d p)|_h
\*---------------------------------------------------------------------------*/

#include "coolpropmodelcalc.h"
#include "zeroGradientFvPatchFields.H"
#include "gradientEnergyFvPatchScalarField.H"
#include "mixedEnergyFvPatchScalarField.H"

using CoolProp::AbstractState;

namespace Foam
{
    defineTypeNameAndDebug(CoolPropModelCalc, 0);
}

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::CoolPropModelCalc::readControls()
{
    // CoolPropModelCalc IS the thermophysicalProperties IOdictionary (via
    // basicThermo → IOdictionary).  Reading a separate local IOdictionary
    // with the same name in the same registry displaces *this from the
    // objectRegistry, causing lookupObject<basicThermo>() to fail later.
    // Use the inherited dictionary interface instead.

    // Fluid identification for CoolProp. Add these keywords to
    // constant/thermophysicalProperties (they replace REFPROP's fluid.dat):
    //     coolpropFluid   Water;
    //     coolpropGas     Nitrogen;
    //     coolpropBackend HEOS;   // or "BICUBIC&HEOS" for tabulated speedup
    fluidName_ = this->getOrDefault<word>("coolpropFluid", "Water");
    gasName_   = this->getOrDefault<word>("coolpropGas",   "Nitrogen");

    pMin_ = this->getOrDefault<scalar>("pMinLookup", 1.0e3);   // [Pa]
    pMax_ = this->getOrDefault<scalar>("pMaxLookup", 10e6);   // [Pa]

    // pCrit: read if pcritical is active, otherwise CoolProp can supply it
    pCrit_ = this->getOrDefault<scalar>("pCrit", 0.0);

    // Adiabatic mode: h_ is set uniformly from the area-averaged enthalpy of
    // the named inlet patch rather than being reconstructed from (T, p).
    adiabatic_         = this->getOrDefault<Switch>("adiabatic", false);
    adiabatInletPatch_ = this->getOrDefault<word>("adiabatInletPatch", word::null);
}


void Foam::CoolPropModelCalc::buildStates()
{
    // Same reasoning as readControls(): use the inherited dictionary interface.
    const word backend =
        this->getOrDefault<word>("coolpropBackend", "HEOS");

    fluid_.reset(AbstractState::factory(backend, fluidName_));
    gas_.reset(AbstractState::factory(backend, gasName_));

    // If pCrit was not supplied, take it from CoolProp's reducing state
    if (pCrit_ <= 0)
    {
        pCrit_ = fluid_->p_critical();
    }

    // pMin_ (from thermophysicalProperties) is chosen for the condensable.
    // The non-condensable gas may have a higher triple-point pressure —
    // CoolProp HEOS rejects calls below it.  Use the gas triple point as
    // the effective lower bound for all gas_ lookups.
    pMinGas_ = max(pMin_, gas_->trivial_keyed_output(CoolProp::iP_triple));

    Info<< "CoolPropModelCalc: backend=" << backend
         << " fluid=" << fluidName_ << " gas=" << gasName_
         << " pCrit=" << pCrit_ << " Pa"
         << " pMinGas=" << pMinGas_ << " Pa" << endl;
}


// * * * * * * * * * * * * * * * * Constructor  * * * * * * * * * * * * * * * //

Foam::CoolPropModelCalc::CoolPropModelCalc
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
        )
    :
    // basicThermo (via fluidThermo) reads thermophysicalProperties, then
    // calls lookupOrConstruct for "p" (MUST_READ) and "T" (MUST_READ).
    // Both fields are user-provided in the time directory.
    // h_ is NOT read; it is derived from T via initFromT() after buildStates().
    fluidThermo(rho.mesh(), word::null),
    mesh_(rho.mesh()),
    theta_0_(theta_0),
    pNonDimExp_(pNonDimExp.value()),
    pcritical_(pcritical),
    compressible_(compressible),
    theta_floor_(theta_floor),
    theta_max_(theta_max),
    alphaFracExp_(alphaFracExp.value()),
    rho_(rho),
    x_(x),
    y_(y),
    U_(U),
    cw_(conditionalWrite),
    fluidName_("Water"),
    gasName_("Nitrogen"),
    pCrit_(0.0),
    pMin_(1.0e3), pMax_(10e6), pMinGas_(1.0e3),
    cpGas_("cpGas", dimSpecificHeatCapacity, 1.0e3),

    // h_ is NOT read from disk. BCs are derived from T_'s BC types via
    // basicThermo::heBoundaryTypes() (which maps fixedValue→fixedEnergy,
    // zeroGradient→gradientEnergy, etc.). Cell values are filled in
    // initFromT() after buildStates() runs.
    h_
    (
        IOobject("h", mesh_.time().timeName(), mesh_,
                 IOobject::NO_READ, IOobject::AUTO_WRITE),
        mesh_,
        dimEnergy/dimMass,
        this->heBoundaryTypes(),
        this->heBoundaryBaseTypes()
    ),

    psi_
    (
        IOobject("thermo:psi", mesh_.time().timeName(), mesh_,
                 IOobject::NO_READ, IOobject::writeOption(conditionalWrite)),
        mesh_,
        dimensionedScalar("psi", dimensionSet(0,-2,2,0,0), 0.0),
        zeroGradientFvPatchScalarField::typeName
        ),
    mu_
    (
        IOobject("mu", mesh_.time().timeName(), mesh_,
                 IOobject::NO_READ, IOobject::writeOption(conditionalWrite)),
        mesh_,
        dimensionedScalar("mu", dimDynamicViscosity, 1.0e-3),
        zeroGradientFvPatchScalarField::typeName
        ),
    alpha_
    (
        IOobject("thermalDiff", mesh_.time().timeName(), mesh_,
                 IOobject::NO_READ, IOobject::writeOption(conditionalWrite)),
        mesh_,
        dimensionedScalar("alpha", dimensionSet(1, -1, -1, 0, 0, 0, 0), 1.0e-5),
        zeroGradientFvPatchScalarField::typeName
        ),
    rhoL_
    (
        IOobject("rhoL", mesh_.time().timeName(), mesh_,
                 IOobject::NO_READ, IOobject::writeOption(conditionalWrite)),
        mesh_, dimensionedScalar("rhoL", dimDensity, 1000.0),
        zeroGradientFvPatchScalarField::typeName
        ),
    rhoV_
    (
        IOobject("rhoV", mesh_.time().timeName(), mesh_,
                 IOobject::NO_READ, IOobject::writeOption(conditionalWrite)),
        mesh_, dimensionedScalar("rhoV", dimDensity, 1.0),
        zeroGradientFvPatchScalarField::typeName
        ),
    rhog_
    (
        IOobject("rhog", mesh_.time().timeName(), mesh_,
                 IOobject::NO_READ, IOobject::writeOption(conditionalWrite)),
        mesh_, dimensionedScalar("rhog", dimDensity, 1.0),
        zeroGradientFvPatchScalarField::typeName
        ),
    K_
    (
        IOobject("kappa", mesh_.time().timeName(), mesh_,
                 IOobject::NO_READ, IOobject::writeOption(conditionalWrite)),
        mesh_,
        dimensionedScalar("kappa", dimensionSet(1,1,-3,-1,0), 0.6),
        zeroGradientFvPatchScalarField::typeName
        ),
    hL_
    (
        IOobject("hL", mesh_.time().timeName(), mesh_,
                 IOobject::NO_READ, IOobject::NO_WRITE),
        mesh_, dimensionedScalar("hL", dimEnergy/dimMass, 0.0),
        zeroGradientFvPatchScalarField::typeName
        ),
    hV_
    (
        IOobject("hV", mesh_.time().timeName(), mesh_,
                 IOobject::NO_READ, IOobject::NO_WRITE),
        mesh_, dimensionedScalar("hV", dimEnergy/dimMass, 0.0),
        zeroGradientFvPatchScalarField::typeName
        ),
    psat_
    (
        IOobject("psat", mesh_.time().timeName(), mesh_,
                 IOobject::NO_READ, IOobject::writeOption(conditionalWrite)),
        mesh_, dimensionedScalar("psat", dimPressure, 1.0e5),
        zeroGradientFvPatchScalarField::typeName
    ),
    MSave_
    (
        IOobject("MSave", mesh_.time().timeName(), mesh_,
                 IOobject::NO_READ, IOobject::writeOption(conditionalWrite)),
        mesh_, dimensionedScalar("MSave", dimensionSet(0,0,-1,0,0), 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),
    dMdp_
    (
        IOobject("dMdp", mesh_.time().timeName(), mesh_,
                 IOobject::NO_READ, IOobject::writeOption(conditionalWrite)),
        mesh_, dimensionedScalar("dMdp", dimensionSet(-1,1,1,0,0), 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),
    xbar_
    (
        IOobject("xbar", mesh_.time().timeName(), mesh_,
                 IOobject::NO_READ, IOobject::writeOption(conditionalWrite)),
        mesh_, dimensionedScalar("xbar", dimless, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),
    theta_
    (
        IOobject("theta", mesh_.time().timeName(), mesh_,
                 IOobject::NO_READ, IOobject::writeOption(conditionalWrite)),
        mesh_, dimensionedScalar("theta", dimTime, 1.0),
        zeroGradientFvPatchScalarField::typeName
    ),
    LiqMolA_
    (
        IOobject("Liq_Mol_a", mesh_.time().timeName(), mesh_,
                 IOobject::NO_READ, IOobject::writeOption(conditionalWrite)),
        mesh_, dimensionedScalar("Liq_Mol_a", dimless, 1.0),
        zeroGradientFvPatchScalarField::typeName
    ),
    VapMolA_
    (
        IOobject("Vap_Mol_a", mesh_.time().timeName(), mesh_,
                 IOobject::NO_READ, IOobject::writeOption(conditionalWrite)),
        mesh_, dimensionedScalar("Vap_Mol_a", dimless, 1.0),
        zeroGradientFvPatchScalarField::typeName
    )
{
    readControls();
    buildStates();

    // Derive h from T and p via CoolProp — mirrors heThermo::init(p_, T_, he_).
    // After this, h_ holds physically consistent values and its boundary
    // conditions are live (fixedEnergy patches will call he(p,T,patchi)).
    initFromT();

    // Adiabatic override: set all interior h_ cells to the area-averaged
    // enthalpy of the nominated inlet patch.  This preserves the physically
    // conserved h_in throughout the domain instead of using the local
    // equilibrium value from (T, p) which would zero out DxDt everywhere.
    // Non-inlet boundaries are also forced to zeroGradient so that walls
    // with a fixedValue-T BC do not impose a different h (e.g. h_wall ≠ h_in).
    if (adiabatic_ && adiabatInletPatch_ != word::null)
    {
        const label patchi =
            mesh_.boundaryMesh().findPatchID(adiabatInletPatch_);
        if (patchi < 0)
        {
            FatalErrorInFunction
                << "adiabatInletPatch '" << adiabatInletPatch_
                << "' not found in mesh boundary"
                << exit(FatalError);
        }

        // Override all non-inlet patches to zeroGradient so that the
        // enthalpy is not re-evaluated from the local wall temperature.
        forAll(h_.boundaryField(), pi)
        {
            if (pi == patchi) continue;
            h_.boundaryFieldRef().set
            (
                pi,
                fvPatchField<scalar>::New
                (
                    zeroGradientFvPatchScalarField::typeName,
                    h_.mesh().boundary()[pi],
                    h_.internalField()
                )
            );
        }

        const scalarField& hPatch = h_.boundaryField()[patchi];
        const scalarField& magSf  = mesh_.magSf().boundaryField()[patchi];
        const scalar hInlet = gSum(hPatch * magSf) / gSum(magSf);
        Info<< "CoolPropModelCalc: adiabatic=yes — setting h_ uniformly from patch '"
            << adiabatInletPatch_ << "': h_in = " << hInlet << " J/kg" << endl;
        h_.primitiveFieldRef() = hInlet;
        h_.correctBoundaryConditions();
    }

    // Initialise property fields from the freshly derived h
    update_props(h_, x_, y_, rho_);
    update_psi(rho_, y_, x_, h_);
    // Sane initial values for the cached HRM fields
    xbar_  = equilibriumQuality(h_);
    theta_ = relaxationTime(rho_, x_);
    MSave_ = modelSource(p_, h_, x_, rho_);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::CoolPropModelCalc::update_props
    (
        const volScalarField& h,
        const volScalarField& x,
        const volScalarField& y,
        volScalarField& rho
        )
{
    const scalarField& pc = p_.primitiveField();
    const scalarField& hc = h.primitiveField();
    const scalarField& xc = x.primitiveField();
    const scalarField& yc = y.primitiveField();

    scalarField& rhoL = rhoL_.primitiveFieldRef();
    scalarField& rhoV = rhoV_.primitiveFieldRef();
    scalarField& rhog = rhog_.primitiveFieldRef();
    scalarField& hL   = hL_.primitiveFieldRef();
    scalarField& hV   = hV_.primitiveFieldRef();
    scalarField& K    = K_.primitiveFieldRef();
    scalarField& mu   = mu_.primitiveFieldRef();
    scalarField& Tf   = T_.primitiveFieldRef();
    scalarField& psat = psat_.primitiveFieldRef();

    forAll(pc, c)
    {
        const double p = min(max(pc[c], pMin_), pMax_);

        // --- saturated liquid at local p ---
        fluid_->update(CoolProp::PQ_INPUTS, p, 0.0);
        rhoL[c]           = fluid_->rhomass();
        hL[c]             = fluid_->hmass();
        const double kL      = fluid_->conductivity();
        const double muL     = fluid_->viscosity();

        const double cpL_sat = fluid_->cpmass();    // for psat extrapolation
        const double T_sat   = fluid_->T();         // Tsat(p)

        // --- saturated vapor at local p ---
        fluid_->update(CoolProp::PQ_INPUTS, p, 1.0);
        rhoV[c]      = fluid_->rhomass();
        hV[c]        = fluid_->hmass();
        const double kV  = fluid_->conductivity();
        const double muV = fluid_->viscosity();

        // --- local mixture temperature from (p,h) ---
        //  In the two-phase dome T = Tsat(p); for superheated vapour (h > hV)
        //  use HmassP_INPUTS.  h is clipped to hL from below to handle
        //  start-up enthalpy inconsistencies.
        {
            const double h_clip = max(hc[c], hL[c]);
            if (h_clip < hV[c])
            {
                Tf[c] = T_sat;
            }
            else
            {
                fluid_->update(CoolProp::HmassP_INPUTS, h_clip, p);
                Tf[c] = fluid_->T();
            }
        }

        // --- saturation pressure for the Downar-Zapolski dpStar ---
        //  Derived from h (argument), NOT from the mixture temperature T_.
        //  In two-phase cells Tf = Tsat(p), so psat(Tf) = p → dpStar = 0,
        //  which kills the relaxation time.  Instead, extrapolate the liquid
        //  temperature above Tsat using the conserved enthalpy h:
        //    T_eff = Tsat(p) + max(h - hL, 0) / cpL_sat
        //  When h > hL(p) (superheated / flashing liquid), T_eff > Tsat(p)
        //  and psat(T_eff) > p, giving a finite, physically meaningful dpStar.
        {
            const double T_crit = fluid_->T_critical();
            const double dT     = max(hc[c] - hL[c], 0.0) / max(cpL_sat, 1.0);
            const double T_eff  = min(T_sat + dT, T_crit - 0.5);
            fluid_->update(CoolProp::QT_INPUTS, 0.0, T_eff);
            psat[c] = fluid_->p();
        }

        // --- non-condensable gas (PT_INPUTS, not HmassP_INPUTS) ---
        // hc[c] is the water-based mixture enthalpy; it is unrelated to the
        // Nitrogen enthalpy scale and can land inside Nitrogen's two-phase
        // dome at low pressures near pMinGas_.  Use PT_INPUTS(p, T) instead:
        // T_ was just computed above for this cell, giving a well-defined
        // single-phase superheated-vapor state for Nitrogen at any mixture
        // temperature above its boiling point.
        const double p_gas = min(max(pc[c], pMinGas_), pMax_);
        gas_->update(CoolProp::PT_INPUTS, p_gas, Tf[c]);
        rhog[c]          = gas_->rhomass();
        const double kG  = gas_->conductivity();
        const double muG = gas_->viscosity();

        // --- mixture transport props (mass-fraction weighting via x,y) ---
        K[c]  = (1.0 - yc[c])*((1.0 - xc[c])*kL  + xc[c]*kV ) + yc[c]*kG;
        mu[c] = (1.0 - yc[c])*((1.0 - xc[c])*muL + xc[c]*muV) + yc[c]*muG;
    }

    rhoL_.correctBoundaryConditions();
    rhoV_.correctBoundaryConditions();
    rhog_.correctBoundaryConditions();
    K_.correctBoundaryConditions();
    mu_.correctBoundaryConditions();
    T_.correctBoundaryConditions();
    psat_.correctBoundaryConditions();
    hL_.correctBoundaryConditions();
    hV_.correctBoundaryConditions();

    // thermal diffusivity for the turbulence model: alpha = k / cp
    // (cp from a mixture cp; here approximated with cpGas as fallback --
    //  reconcile with how modelCalc built alphaMix in createFields.H)
    // alpha_ is normally set by the solver via set_alpha(K()/cpMix).
}


void Foam::CoolPropModelCalc::update_psi
    (
        const volScalarField& rho,
        const volScalarField& y,
        const volScalarField& x,
        const volScalarField& h
        )
{
    scalarField& psi = psi_.primitiveFieldRef();

    if (!compressible_)
    {
        psi = 0.0;                       // symmetric pressure matrix (paper)
        psi_.correctBoundaryConditions();
        return;
    }

    const scalarField& pc = p_.primitiveField();
    const scalarField& xc = x.primitiveField();
    const scalarField& yc = y.primitiveField();

    forAll(pc, c)
    {
        const double p = min(max(pc[c], pMin_), pMax_);

        // Compute (d rho/d p)|_h for each phase:
        //   psiL = 0  (liquid treated as incompressible; the true value
        //              ~ρ/K_T ≈ 5e-7 kg/m³/Pa is negligible beside psiV,
        //              and the saturation-curve FD gives the wrong sign for
        //              liquid water because ρL_sat decreases with p)
        //   psiV via FD along the saturation curve (PQ_INPUTS at p±dp):
        //              for vapour the sign is correct and the magnitude is
        //              a good proxy for (∂ρV/∂p)|_h.
        //              HmassP_INPUTS was used previously but fails with the
        //              BICUBIC backend near pMin_ (compressed-liquid region
        //              outside the table).
        // Stencil points are clamped to [pMin_, pMax_]; dp_span is the
        // actual pressure difference used as the FD denominator.
        const double dp_fd  = max(p * 1.0e-4, 1.0);
        const double p_hi   = min(p + dp_fd, pMax_);
        const double p_lo   = max(p - dp_fd, pMin_);
        const double dp_span = p_hi - p_lo;

        // psiL = (∂ρL/∂p)|_h.  The saturation-curve FD (ρL_sat at p±dp)
        // gives a negative value for water because saturated liquid density
        // decreases with rising pressure (Tsat increases, driving thermal
        // expansion that outweighs mechanical compression).  The true
        // constant-h liquid compressibility is small and positive
        // (~ρ/K_T ≈ 5e-7 kg/m³/Pa) — negligible beside the vapour term.
        // Treat liquid as incompressible: psiL = 0.
        const double psiL = 0.0;

        // psiV = (∂ρV/∂p)|_h via saturation-curve FD (PQ_INPUTS at p±dp).
        // For vapour, saturated density increases with pressure, so the
        // saturation-curve path gives the correct sign and order of magnitude.

        fluid_->update(CoolProp::PQ_INPUTS, p_hi, 1.0);
        const double rhoV_p = fluid_->rhomass();
        fluid_->update(CoolProp::PQ_INPUTS, p_lo, 1.0);
        const double rhoV_m = fluid_->rhomass();
        const double psiV   = (dp_span > 0) ? (rhoV_p - rhoV_m) / dp_span : 0.0;

        // Gas compressibility: use PT_INPUTS(p, T) rather than HmassP_INPUTS.
        // The mixture enthalpy h is water-based and bears no relation to the
        // Nitrogen enthalpy scale; passing it to HmassP_INPUTS can land inside
        // Nitrogen's two-phase dome (especially near pMinGas_) where
        // first_partial_deriv is undefined.  T_ is already updated by
        // update_props() before update_psi() is called, so PT_INPUTS gives a
        // well-defined single-phase superheated-vapor state for any mixture
        // temperature well above Nitrogen's boiling point.
        const double p_gas  = min(max(pc[c], pMinGas_), pMax_);
        const double T_cell = T_.primitiveField()[c];
        gas_->update(CoolProp::PT_INPUTS, p_gas, T_cell);
        const double psiG =
            gas_->first_partial_deriv(CoolProp::iDmass, CoolProp::iP, CoolProp::iHmass);

        psi[c] = (1.0 - yc[c])*((1.0 - xc[c])*psiL + xc[c]*psiV) + yc[c]*psiG;
    }

    psi_.correctBoundaryConditions();
}


Foam::tmp<Foam::volScalarField>
Foam::CoolPropModelCalc::equilibriumQuality(const volScalarField& h) const
{
    return min(scalar(1), max(scalar(0),
        (h - hL_)/stabilise(hV_ - hL_, dimensionedScalar("s", dimEnergy/dimMass, SMALL))
    ));
}


Foam::tmp<Foam::volScalarField>
Foam::CoolPropModelCalc::voidFraction(const volScalarField& rho) const
{
    return min(scalar(1), max(scalar(0),
        (rhoL_ - rho)/stabilise(rhoL_ - rhoV_, dimensionedScalar("s", dimDensity, SMALL))
    ));
}


Foam::tmp<Foam::volScalarField>
    Foam::CoolPropModelCalc::relaxationTime
    (
        const volScalarField& rho,
        const volScalarField& x
        ) const
{
    // void fraction
    volScalarField alphaV(this->voidFraction(rho));

    // dimensionless pressure difference
    const dimensionedScalar pCrit("pCrit", dimPressure, pCrit_);
    const dimensionedScalar pSmall("s", dimPressure, SMALL);

    volScalarField dpStar
        (
            pcritical_
                ? mag((psat_ - p_)/stabilise(pCrit - psat_, pSmall))     // high-pressure form
                : mag((psat_ - p_)/stabilise(psat_, pSmall))             // low-pressure form
            );

    // theta = theta_0 * alphaV^a * dpStar^b, clipped at theta_floor
    // (clip alphaV / dpStar away from 0 to avoid unbounded theta on pure liquid)
    auto theta_base_floor = this->getOrDefault<scalar>("theta_base_floor", 1e-15);
    volScalarField theta
    (
        theta_0_
       *pow(max(alphaV, theta_base_floor), alphaFracExp_)
       *pow(max(dpStar, theta_base_floor), pNonDimExp_)
    );

    return tmp<volScalarField>(min(max(theta, theta_floor_), theta_max_));
}


void Foam::CoolPropModelCalc::update
(
    const volScalarField& h,
    const volScalarField& rho,
    const volScalarField& x,
    const volScalarField& y,
    const volScalarField& dp
)
{
    // 1) refresh saturation/phase properties and compressibility at p_, h
    //    (update_props does not modify rho; const_cast is safe)
    update_props(h, x, y, const_cast<volScalarField&>(rho));
    update_psi(rho, y, x, h);

    // 2) equilibrium quality and relaxation time (cached for DxDt())
    xbar_  = equilibriumQuality(h);
    theta_ = relaxationTime(rho, x);

    // 3) model source term M at the current pressure
    MSave_ = modelSource(p_, h, x, rho);

    // 4) dM/dp by finite difference over the stabilised step dp.
    //    Mirrors the secant linearisation M(p^k) + dM/dp (p^{k+1}-p^k) used
    //    in pEqn.H. NOTE: this doubles the CoolProp lookups per call; switch
    //    to the BICUBIC&HEOS backend for acceptable runtime.
    volScalarField Mpert(modelSource(p_ + dp, h, x, rho));
    dMdp_ = (Mpert - MSave_)/dp;

    // 5) condensable mole fractions per phase.
    //    PLACEHOLDER: pure condensable in the liquid; Dalton split in the
    //    vapor (psat/p). Replace with a CoolProp multicomponent flash if you
    //    track dissolved/entrained gas. RECONCILE against the original.
    VapMolA_ = min
    (
        dimensionedScalar("one", dimless, 1.0),
        psat_/
            min(
                max(p_, dimensionedScalar("pmin", dimPressure, pMin_)),
                dimensionedScalar("pmax", dimPressure, pMax_) )
    );
    LiqMolA_ = dimensionedScalar("one", dimless, 1.0);
}


Foam::tmp<Foam::volScalarField>
Foam::CoolPropModelCalc::DxDt() const
{
    // relaxation of quality toward equilibrium:  (xbar - x)/theta   [1/s]
    return (xbar_ - x_)/theta_;
}


Foam::tmp<Foam::volScalarField>
Foam::CoolPropModelCalc::modelSource
(
    const volScalarField& pUse,
    const volScalarField& h,
    const volScalarField& x,
    const volScalarField& rho
) const
{
    tmp<volScalarField> tM
    (
        new volScalarField
        (
            IOobject("Mlocal", mesh_.time().timeName(), mesh_,
                     IOobject::NO_READ, IOobject::NO_WRITE),
            mesh_,
            dimensionedScalar("Mlocal", dimensionSet(0,0,-1,0,0), 0.0),
            zeroGradientFvPatchScalarField::typeName
        )
    );
    scalarField& Mc = tM.ref().primitiveFieldRef();

    const scalarField& pf = pUse.primitiveField();
    const scalarField& hf = h.primitiveField();
    const scalarField& xf = x.primitiveField();
    const scalarField& rf = rho.primitiveField();

    const scalar a      = alphaFracExp_;
    const scalar b      = pNonDimExp_;
    const scalar t0     = theta_0_.value();
    const scalar tfloor = theta_floor_.value();

    forAll(pf, c)
    {
        const scalar p = min(max(pf[c], pMin_), pMax_);

        fluid_->update(CoolProp::PQ_INPUTS, p, 0.0);
        const scalar rhoL = fluid_->rhomass();
        const scalar hLc  = fluid_->hmass();

        fluid_->update(CoolProp::PQ_INPUTS, p, 1.0);
        const scalar rhoV = fluid_->rhomass();
        const scalar hVc  = fluid_->hmass();

        const scalar h_clip = max(hf[c], hLc);
        scalar Tloc;
        if (h_clip < hVc)
        {
            Tloc = fluid_->T();   // Tsat(p) from PQ_INPUTS(p,1) above
        }
        else
        {
            fluid_->update(CoolProp::HmassP_INPUTS, h_clip, p);
            Tloc = fluid_->T();
        }
        fluid_->update(CoolProp::QT_INPUTS, 0.0, Tloc);
        const scalar psat = fluid_->p();

        const scalar xbar   = min(scalar(1), max(scalar(0), (hf[c]-hLc)/max(hVc-hLc, SMALL)));
        const scalar alphaV = min(scalar(1), max(scalar(0), (rhoL-rf[c])/max(rhoL-rhoV, SMALL)));

        const scalar dpStar =
            pcritical_
          ? mag((psat - p)/max(pCrit_ - psat, SMALL))
          : mag((psat - p)/max(psat, SMALL));

        const scalar theta =
            max(t0*pow(max(alphaV, scalar(1e-15)), a)*pow(max(dpStar, scalar(1e-15)), b), tfloor);

        // (1/rho)(d rho/d x)|_p,h = rho (1/rhoL - 1/rhoV)   [dimensionless]
        const scalar invRhoDrhoDx = rf[c]*(1.0/rhoL - 1.0/rhoV);

        Mc[c] = invRhoDrhoDx*(xbar - xf[c])/theta;   // [1/s]
    }

    tM.ref().correctBoundaryConditions();
    return tM;
}


// * * * * * * * * * * * fluidThermo / basicThermo virtuals  * * * * * * * * //

// --- density ----------------------------------------------------------

Foam::tmp<Foam::volScalarField> Foam::CoolPropModelCalc::rho() const
{
    return tmp<volScalarField>(rho_);
}

Foam::tmp<Foam::scalarField>
Foam::CoolPropModelCalc::rho(const label patchi) const
{
    return rho_.boundaryField()[patchi];
}

// --- initFromT --------------------------------------------------------
//  Fill h_ from T_ and p_ via CoolProp, mirroring heThermo::init().
//
//  Two-phase cells (0 < x < 1) require special treatment: T == Tsat(p)
//  there, so PT_INPUTS is ill-posed and hFromPT() falls back to hL(p).
//  The stored vapour quality x_ carries the actual mixture state, so the
//  correct restart enthalpy is  h = hL(p) + x*(hV(p) - hL(p)).

void Foam::CoolPropModelCalc::initFromT()
{
    // Interior cells
    const scalarField& pc = p_.primitiveField();
    const scalarField& Tc = T_.primitiveField();
    const scalarField& xc = x_.primitiveField();
    scalarField& hc = h_.primitiveFieldRef();

    forAll(pc, i)
    {
        const scalar p_clip = min(max(pc[i], pMin_), pMax_);
        const scalar xi     = xc[i];

        if (xi > 0.0 && xi < 1.0)
        {
            // Two-phase cell: reconstruct h from stored x so that the
            // post-restart state is consistent with the pre-restart hEqn.
            fluid_->update(CoolProp::PQ_INPUTS, p_clip, 0.0);
            const scalar hL = fluid_->hmass();
            fluid_->update(CoolProp::PQ_INPUTS, p_clip, 1.0);
            const scalar hV = fluid_->hmass();
            hc[i] = hL + xi * (hV - hL);
        }
        else
        {
            hc[i] = hFromPT(p_clip, Tc[i]);
        }
    }

    // Boundary patches — use operator== to set values directly,
    // bypassing the energy-type updateCoeffs (same as heThermo::init).
    volScalarField::Boundary& hBf = h_.boundaryFieldRef();
    forAll(hBf, patchi)
    {
        hBf[patchi] ==
            he
            (
                p_.boundaryField()[patchi],
                T_.boundaryField()[patchi],
                patchi
            );
    }

    // Initialise gradient/mixed energy patch gradients
    // (mirrors heThermo::heBoundaryCorrection)
    forAll(hBf, patchi)
    {
        if (isA<gradientEnergyFvPatchScalarField>(hBf[patchi]))
        {
            refCast<gradientEnergyFvPatchScalarField>(hBf[patchi]).gradient()
                = hBf[patchi].fvPatchField::snGrad();
        }
        else if (isA<mixedEnergyFvPatchScalarField>(hBf[patchi]))
        {
            refCast<mixedEnergyFvPatchScalarField>(hBf[patchi]).refGrad()
                = hBf[patchi].fvPatchField::snGrad();
        }
    }
}


// --- internal helper: h from (p, T) via CoolProp --------------------
//  In the two-phase dome (T == Tsat) PT_INPUTS is ill-posed; fall back
//  to saturated-liquid enthalpy.  initFromT() handles two-phase cells
//  separately using the stored x field, so this path is only reached for
//  single-phase cells and boundary patches.

Foam::scalar Foam::CoolPropModelCalc::hFromPT(scalar p, scalar T) const
{
    // Try PT_INPUTS first (valid for single-phase regions).
    // With BICUBIC&HEOS, update() can silently succeed inside the two-phase
    // dome and set phase() == iphase_twophase; hmass() then throws.
    // Using independent try blocks prevents throwing inside a catch block
    // (which would call std::terminate under the C++ standard).
    bool ptOK = false;
    try { fluid_->update(CoolProp::PT_INPUTS, p, T); ptOK = true; } catch (...) {}
    if (ptOK)
    {
        try
        {
            if (fluid_->phase() != CoolProp::iphase_twophase)
                return fluid_->hmass();
        }
        catch (...) {}
    }
    // Fall back to saturated-liquid enthalpy at the given pressure.
    fluid_->update(CoolProp::PQ_INPUTS, p, 0.0);
    return fluid_->hmass();
}


// --- he(p, T, ...) — called by energy BC types at every time step ----

Foam::tmp<Foam::volScalarField>
Foam::CoolPropModelCalc::he
(
    const volScalarField& p,
    const volScalarField& T
) const
{
    tmp<volScalarField> the
    (
        new volScalarField
        (
            IOobject("he", mesh_.time().timeName(), mesh_,
                     IOobject::NO_READ, IOobject::NO_WRITE),
            mesh_,
            dimEnergy/dimMass
        )
    );
    scalarField& hf = the.ref().primitiveFieldRef();
    const scalarField& pf = p.primitiveField();
    const scalarField& Tf = T.primitiveField();
    forAll(hf, i)
    {
        hf[i] = hFromPT(min(max(pf[i], pMin_), pMax_), Tf[i]);
    }
    return the;
}

Foam::tmp<Foam::scalarField>
Foam::CoolPropModelCalc::he
(
    const scalarField& p,
    const scalarField& T,
    const labelList& cells
) const
{
    // p and T are already indexed 0..cells.size()-1 (heThermo convention)
    tmp<scalarField> th(new scalarField(cells.size()));
    scalarField& h = th.ref();
    forAll(cells, i)
    {
        h[i] = hFromPT(min(max(p[i], pMin_), pMax_), T[i]);
    }
    return th;
}

Foam::tmp<Foam::scalarField>
Foam::CoolPropModelCalc::he
(
    const scalarField& p,
    const scalarField& T,
    const label /*patchi*/
) const
{
    tmp<scalarField> th(new scalarField(p.size()));
    scalarField& h = th.ref();
    forAll(p, i)
    {
        h[i] = hFromPT(min(max(p[i], pMin_), pMax_), T[i]);
    }
    return th;
}

// --- chemical enthalpy ------------------------------------------------

Foam::tmp<Foam::volScalarField> Foam::CoolPropModelCalc::hc() const
{
    return tmp<volScalarField>
    (
        new volScalarField
        (
            IOobject("hc", mesh_.time().timeName(), mesh_,
                     IOobject::NO_READ, IOobject::NO_WRITE),
            mesh_,
            dimensionedScalar("hc", dimEnergy/dimMass, 0.0)
        )
    );
}

// --- T from h (inversion) -- CoolProp update_props does this ---------

Foam::tmp<Foam::scalarField>
Foam::CoolPropModelCalc::THE
(
    const scalarField&,
    const scalarField&,
    const scalarField& T0,
    const labelList&
) const
{
    NotImplemented;
    return tmp<scalarField>(new scalarField(T0));
}

Foam::tmp<Foam::scalarField>
Foam::CoolPropModelCalc::THE
(
    const scalarField&,
    const scalarField&,
    const scalarField& T0,
    const label
) const
{
    NotImplemented;
    return tmp<scalarField>(new scalarField(T0));
}

// --- heat capacities --------------------------------------------------
//  Cp = K / alpha  (alpha = K/Cp has units [kg/m/s]; K [kg*m/s^3/K])
//  K/alpha gives [m^2/s^2/K] = [J/kg/K] as required.

Foam::tmp<Foam::volScalarField> Foam::CoolPropModelCalc::Cp() const
{
    return K_ / max(alpha_, dimensionedScalar("small", alpha_.dimensions(), SMALL));
}

Foam::tmp<Foam::scalarField>
Foam::CoolPropModelCalc::Cp
(
    const scalarField&,
    const scalarField&,
    const label patchi
) const
{
    const scalarField& a = alpha_.boundaryField()[patchi];
    const scalarField& k = K_.boundaryField()[patchi];
    return k / max(a, scalarField(a.size(), SMALL));
}

Foam::tmp<Foam::scalarField>
Foam::CoolPropModelCalc::Cp
(
    const scalarField&,
    const scalarField&,
    const labelList& cells
) const
{
    tmp<scalarField> tCp(new scalarField(cells.size()));
    scalarField& cp = tCp.ref();
    const scalarField& a = alpha_.primitiveField();
    const scalarField& k = K_.primitiveField();
    forAll(cells, i)
    {
        cp[i] = k[cells[i]] / max(a[cells[i]], SMALL);
    }
    return tCp;
}

Foam::tmp<Foam::volScalarField> Foam::CoolPropModelCalc::Cv() const
{
    return Cp();   // two-phase; treat as Cp for simplicity
}

Foam::tmp<Foam::scalarField>
Foam::CoolPropModelCalc::Cv
(
    const scalarField& p,
    const scalarField& T,
    const label patchi
) const
{
    return Cp(p, T, patchi);
}

Foam::tmp<Foam::scalarField>
Foam::CoolPropModelCalc::rhoEoS
(
    const scalarField&,
    const scalarField&,
    const labelList& cells
) const
{
    tmp<scalarField> tRho(new scalarField(cells.size()));
    scalarField& r = tRho.ref();
    const scalarField& rc = rho_.primitiveField();
    forAll(cells, i) { r[i] = rc[cells[i]]; }
    return tRho;
}

Foam::tmp<Foam::volScalarField> Foam::CoolPropModelCalc::gamma() const
{
    // gamma = Cp/Cv; treat as 1 for two-phase mixture
    return tmp<volScalarField>
    (
        new volScalarField
        (
            IOobject("gamma", mesh_.time().timeName(), mesh_,
                     IOobject::NO_READ, IOobject::NO_WRITE),
            mesh_,
            dimensionedScalar("gamma", dimless, 1.0)
        )
    );
}

Foam::tmp<Foam::scalarField>
Foam::CoolPropModelCalc::gamma
(
    const scalarField& p,
    const scalarField&,
    const label
) const
{
    return tmp<scalarField>(new scalarField(p.size(), 1.0));
}

Foam::tmp<Foam::volScalarField> Foam::CoolPropModelCalc::Cpv() const
{
    return Cp();
}

Foam::tmp<Foam::scalarField>
Foam::CoolPropModelCalc::Cpv
(
    const scalarField& p,
    const scalarField& T,
    const label patchi
) const
{
    return Cp(p, T, patchi);
}

Foam::tmp<Foam::volScalarField> Foam::CoolPropModelCalc::CpByCpv() const
{
    return tmp<volScalarField>
    (
        new volScalarField
        (
            IOobject("CpByCpv", mesh_.time().timeName(), mesh_,
                     IOobject::NO_READ, IOobject::NO_WRITE),
            mesh_,
            dimensionedScalar("CpByCpv", dimless, 1.0)
        )
    );
}

Foam::tmp<Foam::scalarField>
Foam::CoolPropModelCalc::CpByCpv
(
    const scalarField& p,
    const scalarField&,
    const label
) const
{
    return tmp<scalarField>(new scalarField(p.size(), 1.0));
}

Foam::tmp<Foam::volScalarField> Foam::CoolPropModelCalc::W() const
{
    // Approximate molecular weight: water ~18 kg/kmol
    return tmp<volScalarField>
    (
        new volScalarField
        (
            IOobject("W", mesh_.time().timeName(), mesh_,
                     IOobject::NO_READ, IOobject::NO_WRITE),
            mesh_,
            dimensionedScalar("W", dimMass/dimMoles, 18.015e-3)
        )
    );
}

// --- transport --------------------------------------------------------

Foam::tmp<Foam::volScalarField> Foam::CoolPropModelCalc::mu() const
{
    return tmp<volScalarField>(mu_);
}

Foam::tmp<Foam::scalarField>
Foam::CoolPropModelCalc::mu(const label patchi) const
{
    return mu_.boundaryField()[patchi];
}

Foam::tmp<Foam::volScalarField> Foam::CoolPropModelCalc::kappa() const
{
    return tmp<volScalarField>(K_);
}

Foam::tmp<Foam::scalarField>
Foam::CoolPropModelCalc::kappa(const label patchi) const
{
    return K_.boundaryField()[patchi];
}

Foam::tmp<Foam::volScalarField> Foam::CoolPropModelCalc::alphahe() const
{
    return tmp<volScalarField>(alpha_);
}

Foam::tmp<Foam::scalarField>
Foam::CoolPropModelCalc::alphahe(const label patchi) const
{
    return alpha_.boundaryField()[patchi];
}

Foam::tmp<Foam::volScalarField>
Foam::CoolPropModelCalc::kappaEff(const volScalarField& alphat) const
{
    // kappaEff = kappa + alphat * Cp   [W/(m*K)]
    return K_ + alphat*Cp();
}

Foam::tmp<Foam::scalarField>
Foam::CoolPropModelCalc::kappaEff
(
    const scalarField& alphat,
    const label patchi
) const
{
    const scalarField cp(Cp(scalarField(0), scalarField(0), patchi));
    return K_.boundaryField()[patchi] + alphat*cp;
}

Foam::tmp<Foam::volScalarField>
Foam::CoolPropModelCalc::alphaEff(const volScalarField& alphat) const
{
    return alpha_ + alphat;
}

Foam::tmp<Foam::scalarField>
Foam::CoolPropModelCalc::alphaEff
(
    const scalarField& alphat,
    const label patchi
) const
{
    return alpha_.boundaryField()[patchi] + alphat;
}

// --- density correction -----------------------------------------------

void Foam::CoolPropModelCalc::correctRho
(
    const volScalarField& deltaRho,
    const dimensionedScalar& rhoMin,
    const dimensionedScalar& rhoMax
)
{
    rho_ = max(min(rho_ + deltaRho, rhoMax), rhoMin);
}

void Foam::CoolPropModelCalc::correctRho(const volScalarField& deltaRho)
{
    rho_ += deltaRho;
}


// ************************************************************************* //
