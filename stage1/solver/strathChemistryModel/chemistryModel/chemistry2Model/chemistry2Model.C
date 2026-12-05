/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2016-2021 hyStrath
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of hyStrath, a derivative work of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "chemistry2Model.H"
#include "reacting2Mixture.H"
#include "UniformField.H"
#include "functionObject.H"
#include "noneq_rates.hpp"
#include <cmath>
#include <fstream>
#include <iomanip>

namespace
{
    // The RRHO300 entropy data were calibrated at this reference state.
    constexpr Foam::scalar rrhoReferenceTemperature = 300.0; // K
    constexpr Foam::scalar rrhoStandardPressure = 101325.0;   // Pa
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class CompType, class ThermoType>
Foam::chemistry2Model<CompType, ThermoType>::chemistry2Model
(
    const fvMesh& mesh
)
:
    CompType(mesh),
    ODESystem(),
    Y_(this->thermo().composition().Y()),
    reactions_
    (
        dynamic_cast<const reacting2Mixture<ThermoType>&>(this->thermo())
    ),
    specieThermo_
    (
        dynamic_cast<const reacting2Mixture<ThermoType>&>
        (
            this->thermo()
        ).speciesData()
    ),

    nSpecie_(Y_.size()),
    nReaction_(reactions_.size()),
    Treact_(CompType::template lookupOrDefault<scalar>("Treact", 0.0)),

    RR_(nSpecie_),
    RRf_(),
    RRfiir_(),
    iirIds_(),
    posNeutralSpecies_(),
    posIonisedSpecies_(),

    computeVESourceTerm_(false),
    preferentialFactor_(nSpecie_),
    simpleHarmonicOscillatorVibCutOff_
    (
        this->thermo().composition().solvedVibEqSpecies().size()
    ),
    hfoamCacheT_(-GREAT), hfoamCacheTv_(-GREAT),
    hfoamKf_(hfoam_noneq::reaction_count, 0.0),
    hfoamKr_(hfoam_noneq::reaction_count, 0.0),
    hfoamLogKc_(hfoam_noneq::reaction_count, 0.0),
    hfoamSourceTv_(mesh.nCells(), 0.0),
    hfoamTref_(rrhoReferenceTemperature), hfoamPref_(rrhoStandardPressure),
    hfoamRateMode_("nonequilibrium"), hfoamQctFit_("paperPiecewise")
{
    // create the fields for the chemistry sources
    forAll(RR_, fieldI)
    {
        RR_.set
        (
            fieldI,
            new DimensionedField<scalar, volMesh>
            (
                IOobject
                (
                    "RR_" + Y_[fieldI].name(),
                    mesh.time().timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                mesh,
                dimensionedScalar("zero", dimMass/dimVolume/dimTime, 0.0)
            )
        );
    }
    
    // create the fields for the forward chemistry sources
    if (this->CVModel_ == "CVDV")
    {
        RRf_.setSize(nSpecie_);
        
        forAll(RRf_, fieldI)
        {
            RRf_.set
            (
                fieldI,
                new DimensionedField<scalar, volMesh>
                (
                    IOobject
                    (
                        "RRfwd_" + Y_[fieldI].name(),
                        mesh.time().timeName(),
                        mesh,
                        IOobject::NO_READ,
                        IOobject::NO_WRITE
                    ),
                    mesh,
                    dimensionedScalar("zero", dimMass/dimVolume/dimTime, 0.0)
                )
            );
        }
    }
    
    // record the indices of the impact ionisation reactions in the reaction
    // list and mark the position of the neutral/ionised species involved
    forAll(reactions_, r)
    {
        const Foam::ControllingTemperatureType controllingTemp = 
            reactions_[r].controlT();
        
        if (controllingTemp == impactIonisation)
        {
            const label prevSize = iirIds_.size();
            iirIds_.resize(prevSize + 1);
            iirIds_[prevSize] = r;
            
            posNeutralSpecies_.resize(prevSize + 1);
            posIonisedSpecies_.resize(prevSize + 1);
            posNeutralSpecies_[prevSize] = reactions_[r].lhs()[0].index;
            posIonisedSpecies_[prevSize] = reactions_[r].rhs()[0].index;
        }
    }
    
    if (iirIds_.size() != 0)
    {
        RRfiir_.setSize(iirIds_.size());
        
        forAll(RRfiir_, fieldI)
        {
            RRfiir_.set
            (
                fieldI,
                new DimensionedField<scalar, volMesh>
                (
                    IOobject
                    (
                        "RRfwdiir_" + Y_[posIonisedSpecies_[fieldI]].name(),
                        mesh.time().timeName(),
                        mesh,
                        IOobject::NO_READ,
                        IOobject::NO_WRITE
                    ),
                    mesh,
                    dimensionedScalar("zero", dimMass/dimVolume/dimTime, 0.0)
                )
            );
        }
    }
    
    if (this->CVModel_ != "none")
    {
        computeVESourceTerm_ =
            this->subDict("chemistryVibrationCoupling")
                .lookupOrDefault("computeSourceTerm", true);
    }
    
    if (this->CVModel_ == "ParkTTv")
    {
        FixedList<scalar, 2> initList(0.0);
        if (this->preferentialModel_ == "constant")
        {
            initList[1] =
                readScalar
                (
                    this->subDict("chemistryVibrationCoupling")
                   .subDict(this->CVModel_ + "Coeffs")
                   .subDict("preferentialModel").lookup("constantFactor")
                );
        }
        forAll(preferentialFactor_, speciei)
        {
            if (this->preferentialModel_ == "constant")
            {
                preferentialFactor_.set
                (
                    speciei, new FixedList<scalar, 2>(initList)
                );
            }
            else if (this->preferentialModel_ == "lineFitted")
            {
                preferentialFactor_.set
                (
                    speciei,
                    new FixedList<scalar, 2>
                    (
                        this->subDict("chemistryVibrationCoupling")
                       .subDict(this->CVModel_ + "Coeffs")
                       .subDict("preferentialModel")
                       .subDict("lineFittedCoeffs").subDict("vibFactor")
                       .lookupOrDefault(Y_[speciei].name(), initList)
                    )
                );
            }
        }
    }
    else if (this->CVModel_ == "CVDV")
    {
        reciprocalUFactor_ = 1.0
            / readScalar
              (
                  this->subDict("chemistryVibrationCoupling")
                      .subDict(this->CVModel_ + "Coeffs")
                      .lookup("reciprocalU")
              );

        forAll(simpleHarmonicOscillatorVibCutOff_, mol)
        {
            // Thivet 1991, p. 2802
            simpleHarmonicOscillatorVibCutOff_.set
            (
                mol,
                new label
                (
                    this->subDict("chemistryVibrationCoupling")
                    .subDict(this->CVModel_ + "Coeffs")
                    .subDict("simpleHarmonicOscillatorVibCutOff")
                    .lookupOrDefault
                    (
                        this->thermo().composition().solvedVibEqSpecies()[mol],
                        1 + label
                            (
                                specieThermo_[mol].dissociationPotential()
                              / (
                                    specieThermo_[mol].R()
                                  * specieThermo_[mol].vibrationalList()[1]
                                )
                            )
                    )
                )
            );
        }
    }

    // This named mechanism contains parser-only legacy Keq placeholders.
    // It must never silently fall back to the native empirical Keq path.
    if (this->CVModel_ != "CVCVQCT")
    {
        forAll(reactions_, ri)
        {
            if (reactions_[ri].name().find("hfoamR") == 0)
            {
                FatalErrorIn("chemistry2Model")
                    << "The hfoamR01..hfoamR19 mechanism requires CVCVQCT; "
                    << "its legacy Keq arrays are not physical equilibrium data."
                    << exit(FatalError);
            }
        }
    }

    if (this->CVModel_ == "CVCVQCT")
    {
        hfoamValidate();
        hfoamWriteRateProbe();
    }

    Info<< "chemistry2Model: Number of species = " << nSpecie_
        << " and reactions = " << nReaction_ << endl;
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

template<class CompType, class ThermoType>
Foam::chemistry2Model<CompType, ThermoType>::~chemistry2Model()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class CompType, class ThermoType>
Foam::tmp<Foam::scalarField>
Foam::chemistry2Model<CompType, ThermoType>::omega
(
    const scalarField& c,
    const scalar T,
    const scalar Tv,
    const scalar p
) const
{
    //PRINTED = FALSE
    scalar pf, cf, pr, cr;
    label lRef, rRef;

    tmp<scalarField> tom(new scalarField(nEqns(), 0.0));
    scalarField& om = tom.ref();

    forAll(reactions_, i)
    {
        const Reaction2<ThermoType>& R = reactions_[i];

        scalar omegai = omega
        (
            R, c, T, Tv, p, pf, cf, lRef, pr, cr, rRef
        );

        forAll(R.lhs(), s)
        {
            const label si = R.lhs()[s].index;
            const scalar sl = R.lhs()[s].stoichCoeff;
            om[si] -= sl*omegai;
        }

        forAll(R.rhs(), s)
        {
            const label si = R.rhs()[s].index;
            const scalar sr = R.rhs()[s].stoichCoeff;
            om[si] += sr*omegai;
        }
    }

    return tom;
}


template<class CompType, class ThermoType>
Foam::scalar Foam::chemistry2Model<CompType, ThermoType>::omegaI
(
    const label index,
    const scalarField& c,
    const scalar T,
    const scalarList& spTv,
    const scalar p,
    scalar& pf,
    scalar& cf,
    label& lRef,
    scalar& pr,
    scalar& cr,
    label& rRef
) const
{
    // PRINTED = TRUE
    const Reaction2<ThermoType>& R = reactions_[index];
    scalar w = omega(R, c, T, spTv, p, pf, cf, lRef, pr, cr, rRef);
    return(w);
}


template<class CompType, class ThermoType>
Foam::scalar Foam::chemistry2Model<CompType, ThermoType>::omega
(
    const Reaction2<ThermoType>& R,
    const scalarField& c,
    const scalar T,
    const scalarList& spTv,
    const scalar p,
    scalar& pf,
    scalar& cf,
    label& lRef,
    scalar& pr,
    scalar& cr,
    label& rRef
) const
{
    // PRINTED = TRUE
    scalarField c2(nSpecie_, 0.0);
    for (label i = 0; i < nSpecie_; i++)
    {
        c2[i] = max(0.0, c[i]);
    }

    scalar kf = 0;
    scalar kr = 0;

    if (this->CVModel_ == "CVCVQCT")
    {
        hfoamCoefficients(R, c2, T, spTv[0], kf, kr);
    }
    else if (this->CVModel_ == "ParkTTv")
    {
        const Foam::ControllingTemperatureType
            controllingTemperature = R.controlT();
        scalar colTf = 0.0;
        scalar colTr = 0.0;

        switch(controllingTemperature)
        {
            case chargeExchange:
                colTf = T;
                colTr = T;
                break;
            case dissociation:
                // For a dissociation reaction, the first species to appear
                // on the left-hand side of the equation is the one chosen
                // for spTv[]
                colTf = pow(T, this->exponentPark_)
                    *pow(spTv[R.lhs()[0].index], 1.0-this->exponentPark_);
                colTr = T;
                break;
            case exchange:
                colTf = T;
                colTr = T;
                break;
            case impactDissociation:
                colTf = pow(T, this->exponentPark_)
                    *pow(spTv[R.lhs()[0].index], 1.0-this->exponentPark_);
                // Electron temperature
                colTr = spTv[R.rhs()[1].index];
                break;
            case impactIonisation:
                // Electron temperature
                colTf = spTv[R.rhs()[1].index];
                colTr = spTv[R.rhs()[1].index];
                break;
            case associativeIonisation:
                colTf = T;
                // Electron temperature
                colTr = spTv[R.rhs()[1].index];
                break;
            case transrotational:
                colTf = T;
                colTr = T;
                break;
            case vibrational:
                colTf = spTv[R.lhs()[0].index];
                colTr = spTv[R.lhs()[0].index];
                break;
        }

        if (this->modifiedTemperature())
        {
            kf = R.kf(p, modTemperature(colTf), c2);
            kr = R.kr(p, modTemperature(colTr), c2);
        }
        else
        {
            kf = R.kf(p, colTf, c2);
            kr = R.kr(p, colTr, c2);
        }
    }
    else if (this->CVModel_ == "CVDV")
    {
        scalar colTf = T, colTr = T;

        // The first species to appear on the left-hand side of the equation
        // is the one that undergoes dissociation
        const scalar reciprocalU = reciprocalUFactor_
            * specieThermo_[0].R()/specieThermo_[0].dissociationPotential();
        const scalar reciprocalTf = 1.0/spTv[0] - 1.0/T - reciprocalU;
        const scalar charVibTemp = specieThermo_[0].vibrationalList()[1];

        scalar sumEnergyLevelsT = 0.0;
        scalar sumEnergyLevelsTf = 0.0;
        scalar sumEnergyLevelsTv = 0.0;
        scalar sumEnergyLevelsU = 0.0;

        for(label level=0 ; level<simpleHarmonicOscillatorVibCutOff_[0]; level++)
        {
            sumEnergyLevelsT  += exp(-level*charVibTemp/T);
            sumEnergyLevelsTf += exp(-level*charVibTemp*reciprocalTf);
            sumEnergyLevelsTv += exp(-level*charVibTemp/spTv[0]);
            sumEnergyLevelsU  += exp(level*charVibTemp*reciprocalU);
        }

        const scalar CVDVCoeff = sumEnergyLevelsT*sumEnergyLevelsTf
            /(sumEnergyLevelsTv*sumEnergyLevelsU);

        if (this->modifiedTemperature())
        {
            kf = R.kf(p, modTemperature(colTf), c2)*CVDVCoeff;
            kr = R.kr(p, modTemperature(colTr), c2);
        }
        else
        {
            kf = R.kf(p, colTf, c2)*CVDVCoeff;
            kr = R.kr(p, colTr, c2);
        }
    }
    else
    {
        // Standard single-temperature formulation
        if (this->modifiedTemperature())
        {
            const scalar Tmod = modTemperature(T);
            kf = R.kf(p, Tmod, c2);
            kr = R.kr(kf, p, Tmod, c2);
        }
        else
        {
            kf = R.kf(p, T, c2);
            kr = R.kr(kf, p, T, c2);
        }
    }

    pf = 1.0;
    pr = 1.0;

    const label Nl = R.lhs().size();
    const label Nr = R.rhs().size();

    label slRef = 0;
    lRef = R.lhs()[slRef].index;

    pf = kf;
    for (label s = 1; s < Nl; s++)
    {
        const label si = R.lhs()[s].index;

        if (c[si] < c[lRef])
        {
            const scalar exp = R.lhs()[slRef].exponent;
            pf *= pow(max(0.0, c[lRef]), exp);
            lRef = si;
            slRef = s;
        }
        else
        {
            const scalar exp = R.lhs()[s].exponent;
            pf *= pow(max(0.0, c[si]), exp);
        }
    }
    cf = max(0.0, c[lRef]);

    {
        const scalar exp = R.lhs()[slRef].exponent;
        if (exp < 1.0)
        {
            if (cf > SMALL)
            {
                pf *= pow(cf, exp - 1.0);
            }
            else
            {
                pf = 0.0;
            }
        }
        else
        {
            pf *= pow(cf, exp - 1.0);
        }
    }

    label srRef = 0;
    rRef = R.rhs()[srRef].index;

    // find the matrix element and element position for the rhs
    pr = kr;
    for (label s = 1; s < Nr; s++)
    {
        const label si = R.rhs()[s].index;
        if (c[si] < c[rRef])
        {
            const scalar exp = R.rhs()[srRef].exponent;
            pr *= pow(max(0.0, c[rRef]), exp);
            rRef = si;
            srRef = s;
        }
        else
        {
            const scalar exp = R.rhs()[s].exponent;
            pr *= pow(max(0.0, c[si]), exp);
        }
    }
    cr = max(0.0, c[rRef]);

    {
        const scalar exp = R.rhs()[srRef].exponent;
        if (exp < 1.0)
        {
            if (cr>SMALL)
            {
                pr *= pow(cr, exp - 1.0);
            }
            else
            {
                pr = 0.0;
            }
        }
        else
        {
            pr *= pow(cr, exp - 1.0);
        }
    }

    return pf*cf - pr*cr;
}


template<class CompType, class ThermoType>
Foam::scalar Foam::chemistry2Model<CompType, ThermoType>::omega
(
    const Reaction2<ThermoType>& R,
    const scalarField& c,
    const scalar T,
    const scalar Tv,
    const scalar p,
    scalar& pf,
    scalar& cf,
    label& lRef,
    scalar& pr,
    scalar& cr,
    label& rRef
) const
{
    //PRINTED = FALSE
    scalarField c2(nSpecie_, 0.0);
    for (label i = 0; i < nSpecie_; i++)
    {
        c2[i] = max(0.0, c[i]);
    }

    scalar kf = 0;
    scalar kr = 0;

    if (this->CVModel_ == "CVCVQCT")
    {
        hfoamCoefficients(R, c2, T, Tv, kf, kr);
    }
    else if (this->CVModel_ == "ParkTTv")
    {
        const Foam::ControllingTemperatureType
            controllingTemperature = R.controlT();
        scalar colTf = 0.0, colTr = 0.0;

        switch(controllingTemperature)
        {
            case chargeExchange:
                colTf = T;
                colTr = T;
                break;
            case dissociation:
                colTf = pow(T, this->exponentPark_)
                    *pow(Tv, 1.0-this->exponentPark_);
                colTr = T;
                break;
            case exchange:
                colTf = T;
                colTr = T;
                break;
            case impactDissociation:
                colTf = pow(T, this->exponentPark_)
                    *pow(Tv, 1.0-this->exponentPark_);
                colTr = Tv;
                break;
            case impactIonisation:
                colTf = Tv;
                colTr = Tv;
                break;
            case associativeIonisation:
                colTf = T;
                colTr = Tv;
                break;
            case transrotational:
                colTf = T;
                colTr = T;
                break;
            case vibrational:
                colTf = Tv;
                colTr = Tv;
                break;
        }

        if (this->modifiedTemperature())
        {
            kf = R.kf(p, modTemperature(colTf), c2);
            kr = R.kr(p, modTemperature(colTr), c2);
        }
        else
        {
            kf = R.kf(p, colTf, c2);
            kr = R.kr(p, colTr, c2);
        }
    }
    else if (this->CVModel_ == "CVDV")
    {
        const scalar colTf = T;
        const scalar colTr = T;

        // The first species to appear on the left-hand side of the equation is
        // the one that undergoes dissociation
        const scalar reciprocalU = reciprocalUFactor_
            *specieThermo_[0].R()/specieThermo_[0].dissociationPotential();
        const scalar reciprocalTf = 1.0/Tv - 1.0/T - reciprocalU;
        const scalar charVibTemp = specieThermo_[0].vibrationalList()[1];
        
        scalar sumEnergyLevelsT = 0.0;
        scalar sumEnergyLevelsTf = 0.0;
        scalar sumEnergyLevelsTv = 0.0;
        scalar sumEnergyLevelsU = 0.0;

        for(label level=0 ; level<simpleHarmonicOscillatorVibCutOff_[0]; level++)
        {
            sumEnergyLevelsT  += exp(-level*charVibTemp/T);
            sumEnergyLevelsTf += exp(-level*charVibTemp*reciprocalTf);
            sumEnergyLevelsTv += exp(-level*charVibTemp/Tv);
            sumEnergyLevelsU  += exp(level*charVibTemp*reciprocalU);
        }

        const scalar CVDVCoeff = sumEnergyLevelsT*sumEnergyLevelsTf
            /(sumEnergyLevelsTv*sumEnergyLevelsU);
            
        if (this->modifiedTemperature())
        {
            kf = R.kf(p, modTemperature(colTf), c2)*CVDVCoeff;
            kr = R.kr(p, modTemperature(colTr), c2);
        }
        else
        {
            kf = R.kf(p, colTf, c2)*CVDVCoeff;
            kr = R.kr(p, colTr, c2);
        }
    }
    else
    {
        // Standard single-temperature formulation
        if (this->modifiedTemperature())
        {
            scalar Tmod = modTemperature(T);
            kf = R.kf(p, Tmod, c2);
            kr = R.kr(kf, p, Tmod, c2);
        }
        else
        {
            kf = R.kf(p, T, c2);
            kr = R.kr(kf, p, T, c2);
        }
    }

    pf = 1.0;
    pr = 1.0;

    const label Nl = R.lhs().size();
    const label Nr = R.rhs().size();

    label slRef = 0;
    lRef = R.lhs()[slRef].index;

    pf = kf;
    for (label s = 1; s < Nl; s++)
    {
        const label si = R.lhs()[s].index;

        if (c[si] < c[lRef])
        {
            const scalar exp = R.lhs()[slRef].exponent;
            pf *= pow(max(0.0, c[lRef]), exp);
            lRef = si;
            slRef = s;
        }
        else
        {
            const scalar exp = R.lhs()[s].exponent;
            pf *= pow(max(0.0, c[si]), exp);
        }
    }
    cf = max(0.0, c[lRef]);

    {
        const scalar exp = R.lhs()[slRef].exponent;
        if (exp < 1.0)
        {
            if (cf > SMALL)
            {
                pf *= pow(cf, exp - 1.0);
            }
            else
            {
                pf = 0.0;
            }
        }
        else
        {
            pf *= pow(cf, exp - 1.0);
        }
    }

    label srRef = 0;
    rRef = R.rhs()[srRef].index;

    // find the matrix element and element position for the rhs
    pr = kr;
    for (label s = 1; s < Nr; s++)
    {
        const label si = R.rhs()[s].index;
        if (c[si] < c[rRef])
        {
            const scalar exp = R.rhs()[srRef].exponent;
            pr *= pow(max(0.0, c[rRef]), exp);
            rRef = si;
            srRef = s;
        }
        else
        {
            const scalar exp = R.rhs()[s].exponent;
            pr *= pow(max(0.0, c[si]), exp);
        }
    }
    cr = max(0.0, c[rRef]);

    {
        const scalar exp = R.rhs()[srRef].exponent;
        if (exp < 1.0)
        {
            if (cr>SMALL)
            {
                pr *= pow(cr, exp - 1.0);
            }
            else
            {
                pr = 0.0;
            }
        }
        else
        {
            pr *= pow(cr, exp - 1.0);
        }
    }

    return pf*cf - pr*cr;
}


template<class CompType, class ThermoType>
void Foam::chemistry2Model<CompType, ThermoType>::derivatives
(
    const scalar time,
    const scalarField &c,
    scalarField& dcdt
) const
{
    // PRINTED = FALSE
    // NB VINCENT: this function is not meant to be called
    const scalar T = c[nSpecie_];
    const scalar Tv = c[nSpecie_ + 1];
    const scalar p = c[nSpecie_ + 2];

    dcdt = omega(c, T, Tv, p); // MODIFIED VINCENT

    // constant pressure
    // dTtr/dt = ...
    scalar rho = 0.0;
    scalar cSum = 0.0;
    for (label i = 0; i < nSpecie_; i++)
    {
        const scalar W = specieThermo_[i].W();
        cSum += c[i];
        rho += W*c[i];
    }
    scalar cp = 0.0;
    for (label i=0; i<nSpecie_; i++)
    {
        //cp += c[i]*specieThermo_[i].cp(p, T); // DELETED
        cp += c[i]*specieThermo_[i].cp_t(p, T);
    }
    cp /= rho;

    scalar dT = 0.0;
    for (label i = 0; i < nSpecie_; i++)
    {
        //const scalar hi = specieThermo_[i].ha(p, T, T); // DELETED
        const scalar hi = specieThermo_[i].het(p, T);
        dT += hi*dcdt[i];
    }
    dT /= rho*cp;

    dcdt[nSpecie_] = -dT;

    // dTv/dt = ...
    dcdt[nSpecie_ + 1] = 0.0;

    // dp/dt = ...
    dcdt[nSpecie_ + 2] = 0.0;
}


template<class CompType, class ThermoType>
void Foam::chemistry2Model<CompType, ThermoType>::jacobian
(
    const scalar t,
    const scalarField& c,
    scalarField& dcdt,
    scalarSquareMatrix& dfdc
) const
{
    // PRINTED = FALSE
    // NB VINCENT: this function is not meant to be called
    const scalar T = c[nSpecie_];
    const scalar Tv = c[nSpecie_ + 1];
    const scalar p = c[nSpecie_ + 2];

    scalarField c2(nSpecie_, 0.0);
    forAll(c2, i)
    {
        c2[i] = max(c[i], 0.0);
    }

    for (label i=0; i<nEqns(); i++)
    {
        for (label j=0; j<nEqns(); j++)
        {
            dfdc[i][j] = 0.0;
        }
    }

    // length of the first argument must be nSpecie()
    dcdt = omega(c2, T, Tv, p);

    forAll(reactions_, ri)
    {
        const Reaction2<ThermoType>& R = reactions_[ri];

        const scalar kf0 = R.kf(p, T, c2);
        const scalar kr0 = R.kr(p, T, c2);

        forAll(R.lhs(), j)
        {
            const label sj = R.lhs()[j].index;
            scalar kf = kf0;
            forAll(R.lhs(), i)
            {
                const label si = R.lhs()[i].index;
                const scalar el = R.lhs()[i].exponent;
                if (i == j)
                {
                    if (el < 1.0)
                    {
                        if (c2[si] > SMALL)
                        {
                            kf *= el*pow(c2[si] + VSMALL, el - 1.0);
                        }
                        else
                        {
                            kf = 0.0;
                        }
                    }
                    else
                    {
                        kf *= el*pow(c2[si], el - 1.0);
                    }
                }
                else
                {
                    kf *= pow(c2[si], el);
                }
            }

            forAll(R.lhs(), i)
            {
                const label si = R.lhs()[i].index;
                const scalar sl = R.lhs()[i].stoichCoeff;
                dfdc[si][sj] -= sl*kf;
            }
            forAll(R.rhs(), i)
            {
                const label si = R.rhs()[i].index;
                const scalar sr = R.rhs()[i].stoichCoeff;
                dfdc[si][sj] += sr*kf;
            }
        }

        forAll(R.rhs(), j)
        {
            const label sj = R.rhs()[j].index;
            scalar kr = kr0;
            forAll(R.rhs(), i)
            {
                const label si = R.rhs()[i].index;
                const scalar er = R.rhs()[i].exponent;
                if (i == j)
                {
                    if (er < 1.0)
                    {
                        if (c2[si] > SMALL)
                        {
                            kr *= er*pow(c2[si] + VSMALL, er - 1.0);
                        }
                        else
                        {
                            kr = 0.0;
                        }
                    }
                    else
                    {
                        kr *= er*pow(c2[si], er - 1.0);
                    }
                }
                else
                {
                    kr *= pow(c2[si], er);
                }
            }

            forAll(R.lhs(), i)
            {
                const label si = R.lhs()[i].index;
                const scalar sl = R.lhs()[i].stoichCoeff;
                dfdc[si][sj] += sl*kr;
            }
            forAll(R.rhs(), i)
            {
                const label si = R.rhs()[i].index;
                const scalar sr = R.rhs()[i].stoichCoeff;
                dfdc[si][sj] -= sr*kr;
            }
        }
    }

    // Calculate the dcdT elements numerically
    const scalar delta = 1.0e-3;
    const scalarField dcdT0(omega(c2, T - delta, Tv - delta, p));
    const scalarField dcdT1(omega(c2, T + delta, Tv - delta, p));

    for (label i = 0; i < nEqns(); i++)
    {
        dfdc[i][nSpecie()] = 0.5*(dcdT1[i] - dcdT0[i])/delta;
    }

}


template<class CompType, class ThermoType>
Foam::tmp<Foam::volScalarField>
Foam::chemistry2Model<CompType, ThermoType>::tc() const
{
    //PRINTED = FALSE
    scalar pf, cf, pr, cr;
    label lRef, rRef;

    const volScalarField rho
    (
        IOobject
        (
            "rho",
            this->time().timeName(),
            this->mesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            false
        ),
        this->thermo().rho()
    );

    tmp<volScalarField> ttc
    (
        new volScalarField
        (
            IOobject
            (
                "tc",
                this->time().timeName(),
                this->mesh(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            this->mesh(),
            dimensionedScalar("zero", dimTime, SMALL),
            zeroGradientFvPatchScalarField::typeName
        )
    );

    scalarField& tc = ttc.ref();
    const scalarField& T = this->thermo().T();
    const scalarField& Tv = this->thermo().Tv();
    const scalarField& p = this->thermo().p();

    const label nReaction = reactions_.size();

    if (this->chemistry_)
    {
        forAll(rho, celli)
        {
            scalar rhoi = rho[celli];
            scalar Ti = T[celli];
            scalar Tvi = Tv[celli];
            scalar pi = p[celli];
            scalarField c(nSpecie_);
            scalar cSum = 0.0;

            for (label i=0; i<nSpecie_; i++)
            {
                scalar Yi = Y_[i][celli];
                c[i] = rhoi*Yi/specieThermo_[i].W();
                cSum += c[i];
            }

            forAll(reactions_, i)
            {
                const Reaction2<ThermoType>& R = reactions_[i];

                omega(R, c, Ti, Tvi, pi, pf, cf, lRef, pr, cr, rRef);

                forAll(R.rhs(), s)
                {
                    scalar sr = R.rhs()[s].stoichCoeff;
                    tc[celli] += sr*pf*cf;
                }
            }
            tc[celli] = nReaction*cSum/tc[celli];
        }
    }


    ttc.ref().correctBoundaryConditions();

    return ttc;
}


template<class CompType, class ThermoType>
Foam::tmp<Foam::volScalarField>
Foam::chemistry2Model<CompType, ThermoType>::Sh() const
{
    tmp<volScalarField> tSh
    (
        new volScalarField
        (
            IOobject
            (
                "Sh",
                this->mesh_.time().timeName(),
                this->mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                false
            ),
            this->mesh_,
            dimensionedScalar("zero", dimEnergy/dimTime/dimVolume, 0.0),
            zeroGradientFvPatchScalarField::typeName
        )
    );

    if (this->chemistry_)
    {
        scalarField& Sh = tSh.ref();

        forAll(Y_, i)
        {
            forAll(Sh, cellI)
            {
                const scalar hi = specieThermo_[i].Hc();
                Sh[cellI] -= hi*RR_[i][cellI];
            }
        }
    }

    return tSh;
}


template<class CompType, class ThermoType>
Foam::tmp<Foam::volScalarField>
Foam::chemistry2Model<CompType, ThermoType>::Scv() const
{
    tmp<volScalarField> tScv
    (
        new volScalarField
        (
            IOobject
            (
                "Scv",
                this->mesh_.time().timeName(),
                this->mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                false
            ),
            this->mesh_,
            dimensionedScalar("zero", dimEnergy/dimTime/dimVolume, 0.0),
            zeroGradientFvPatchScalarField::typeName
        )
    );

    if (this->chemistry() and computeVESourceTerm_)
    {
        scalarField& Scv = tScv.ref();

        const scalarField& TtCells = this->thermo().T();
        const scalarField& pCells = this->thermo().p();
        
        if (this->CVModel_ == "ParkTTv" or this->CVModel_ == "CVCVQCT")
        {
            // Term #9 in Eq. (16)
            // In: NASA-TM-101528 (Gupta, Yos, Thompson: Feb. 1989)
            // Document ID: 19890011822
            // A review of reaction rates and thermodynamic and transport 
            // properties for the 11-species air model for chemical and
            // thermal nonequilibrium calculations to 30000 K
                
            if (this->ScvModel_ == "preferential")
            {
                forAll(this->thermo().composition().molecules(), moli)
                {
                    const label i =
                        this->thermo().composition().moleculeIds(moli);
                    
                    const scalarField& TvCells =
                        this->thermo().composition().Tv()[i];
                    
                    const scalar dissociationPotential =
                        specieThermo_[i].dissociationPotential();

                    forAll(Scv, cellI)
                    {
                        Scv[cellI] +=
                            (
                                dissociationPotential
                              * (
                                    preferentialFactor_[i][0]*TtCells[cellI]
                                  + preferentialFactor_[i][1]
                                )
                              + specieThermo_[i].HEel
                                (
                                    pCells[cellI],
                                    TvCells[cellI]
                                )
                            ) * RR_[i][cellI];
                    }
                }
            }
            else if (this->ScvModel_ == "nonPreferential")
            {
                forAll(this->thermo().composition().molecules(), moli)
                {
                    const label i =
                        this->thermo().composition().moleculeIds(moli);
                        
                    forAll(Scv, cellI)
                    {
                        const scalarField& TvCells =
                            this->thermo().composition().Tv()[i];
                        
                        const scalar Dprime =
                            specieThermo_[i].HEvel
                            (
                                pCells[cellI],
                                (this->CVModel_ == "CVCVQCT" ? hfoamSourceTv_[cellI] : TvCells[cellI])
                            );
                        Scv[cellI] += Dprime*RR_[i][cellI];
                    }
                }
            }
        }
        else if (this->CVModel_ == "CVDV")
        {
            forAll(this->thermo().composition().molecules(), moli)
            {
                const label i =
                    this->thermo().composition().moleculeIds(moli);
                
                const scalarField& TvCells =
                    this->thermo().composition().Tv()[i];
                        
                const scalar speciesR = specieThermo_[i].R();
                const scalar charVibTemp =
                    specieThermo_[i].vibrationalList()[1];
                const label cutoffValue = simpleHarmonicOscillatorVibCutOff_[i];
                const scalar reciprocalU = reciprocalUFactor_*speciesR
                    /specieThermo_[i].dissociationPotential();

                forAll(Scv, cellI)
                {
                    scalar sumEnergyEnergyLevelsTf = 0.0;
                    scalar sumEnergyEnergyLevelsU = 0.0;
                    scalar sumEnergyLevelsTf = 0.0;
                    scalar sumEnergyLevelsU = 0.0;

                    const scalar reciprocalTf = 1.0/TvCells[cellI]
                        - 1.0/TtCells[cellI] - reciprocalU;

                    for(label level=0 ; level<cutoffValue; level++)
                    {
                        sumEnergyEnergyLevelsTf +=
                            level*speciesR*charVibTemp
                          * exp(-level*charVibTemp*reciprocalTf);

                        sumEnergyEnergyLevelsU +=
                            level*speciesR*charVibTemp
                          * exp(level*charVibTemp*reciprocalU);

                        sumEnergyLevelsTf +=
                            exp(-level*charVibTemp*reciprocalTf);
                        sumEnergyLevelsU += exp(level*charVibTemp*reciprocalU);
                    }

                    Scv[cellI] +=
                        sumEnergyEnergyLevelsTf/sumEnergyLevelsTf*RRf_[i][cellI]
                      + sumEnergyEnergyLevelsU/sumEnergyLevelsU
                            *(RR_[i][cellI] - RRf_[i][cellI]);
                }
            }
        }
    }

    return tScv;
}


template<class CompType, class ThermoType>
Foam::tmp<Foam::volScalarField>
Foam::chemistry2Model<CompType, ThermoType>::Scv(const label i) const
{
    tmp<volScalarField> tScv
    (
        new volScalarField
        (
            IOobject
            (
                "Scv_" + Y_[i].name(),
                this->mesh_.time().timeName(),
                this->mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                false
            ),
            this->mesh_,
            dimensionedScalar("zero", dimEnergy/dimTime/dimVolume, 0.0),
            zeroGradientFvPatchScalarField::typeName
        )
    );

    if
    (
        this->chemistry()
    and computeVESourceTerm_
    and this->thermo().composition().isMolecule(i)
    )
    {
        scalarField& Scv = tScv.ref();

        const scalarField& TtCells = this->thermo().T();
        const scalarField& TvCells = this->thermo().composition().Tv()[i];
        const scalarField& pCells = this->thermo().p();

        if (this->CVModel_ == "ParkTTv" or this->CVModel_ == "CVCVQCT")
        {
            if (this->ScvModel_ == "preferential")
            {
                const scalar dissociationPotential =
                    specieThermo_[i].dissociationPotential();

                forAll(Scv, cellI)
                {
                    Scv[cellI] =
                        (
                            dissociationPotential
                          * (
                                preferentialFactor_[i][0]*TtCells[cellI]
                              + preferentialFactor_[i][1]
                            )
                          + specieThermo_[i].HEel(pCells[cellI], TvCells[cellI])
                        )
                        * RR_[i][cellI];
                }
            }
            else if (this->ScvModel_ == "nonPreferential")
            {
                forAll(Scv, cellI)
                {
                    const scalar Dprime =
                        specieThermo_[i].HEvel(pCells[cellI], (this->CVModel_ == "CVCVQCT" ? hfoamSourceTv_[cellI] : TvCells[cellI]));
                    Scv[cellI] = Dprime*RR_[i][cellI];
                }
            }
        }
        else if (this->CVModel_ == "CVDV")
        {
            const scalar speciesR = specieThermo_[i].R();
            const scalar charVibTemp = specieThermo_[i].vibrationalList()[1];
            const label cutoffValue = simpleHarmonicOscillatorVibCutOff_[i];
            const scalar reciprocalU = reciprocalUFactor_*speciesR
                /specieThermo_[i].dissociationPotential();

            forAll(Scv, cellI)
            {
                scalar sumEnergyEnergyLevelsTf = 0.0;
                scalar sumEnergyEnergyLevelsU = 0.0;
                scalar sumEnergyLevelsTf = 0.0;
                scalar sumEnergyLevelsU = 0.0;

                const scalar reciprocalTf = 1.0/TvCells[cellI]
                    - 1.0/TtCells[cellI] - reciprocalU;

                for(label level=0 ; level<cutoffValue; level++)
                {
                    sumEnergyEnergyLevelsTf += (level*speciesR*charVibTemp)
                        * exp(-level*charVibTemp*reciprocalTf);

                    sumEnergyEnergyLevelsU += (level*speciesR*charVibTemp)
                        * exp(level*charVibTemp*reciprocalU);

                    sumEnergyLevelsTf += exp(-level*charVibTemp*reciprocalTf);
                    sumEnergyLevelsU += exp(level*charVibTemp*reciprocalU);
                }

                Scv[cellI] =
                    sumEnergyEnergyLevelsTf/sumEnergyLevelsTf*RRf_[i][cellI]
                  + sumEnergyEnergyLevelsU/sumEnergyLevelsU
                        *(RR_[i][cellI] - RRf_[i][cellI]);
            }
        }
    }

    return tScv;
}


template<class CompType, class ThermoType>
Foam::tmp<Foam::volScalarField>
Foam::chemistry2Model<CompType, ThermoType>::Siir() const
{
    tmp<volScalarField> tSiir
    (
        new volScalarField
        (
            IOobject
            (
                "Siir",
                this->mesh_.time().timeName(),
                this->mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                false
            ),
            this->mesh_,
            dimensionedScalar("zero", dimEnergy/dimTime/dimVolume, 0.0),
            zeroGradientFvPatchScalarField::typeName
        )
    );

    if (iirIds_.size() != 0)
    {
        scalarField& Siir = tSiir.ref();
        
        forAll(iirIds_, iir)
        {
            const label speciei = posIonisedSpecies_[iir];
            const label specien = posNeutralSpecies_[iir];
            
            const scalar Wion = this->thermo().composition().W(speciei)*1.0e-3;
            
            forAll(Siir, celli)
            {
                Siir[celli] += -RRfiir_[iir][celli]*Wion
                    *specieThermo_[specien].iHat();
            }
        }
    }

    return tSiir;
}


template<class CompType, class ThermoType>
Foam::tmp<Foam::volScalarField>
Foam::chemistry2Model<CompType, ThermoType>::Siir(const label i) const
{
    tmp<volScalarField> tSiir
    (
        new volScalarField
        (
            IOobject
            (
                "Siir_" + Y_[i].name(),
                this->mesh_.time().timeName(),
                this->mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                false
            ),
            this->mesh_,
            dimensionedScalar("zero", dimEnergy/dimTime/dimVolume, 0.0),
            zeroGradientFvPatchScalarField::typeName
        )
    );

    if (iirIds_.size() != 0)
    {
        scalarField& Siir = tSiir.ref();
        
        forAll(iirIds_, iir)
        {
            const label speciei = posIonisedSpecies_[iir];
            
            if (speciei == i)
            {
                const label specien = posNeutralSpecies_[iir];
            
                const scalar Wion = 
                    this->thermo().composition().W(speciei)*1.0e-3;
                
                forAll(Siir, celli)
                {
                    Siir[celli] = RRfiir_[iir][celli]*Wion
                        *specieThermo_[specien].iHat();
                }
                
                return tSiir;
            }
        }
    }

    return tSiir;
}


template<class CompType, class ThermoType>
Foam::tmp<Foam::volScalarField>
Foam::chemistry2Model<CompType, ThermoType>::dQ() const
{
    // Please always display cell values of dQ in Paraview
    tmp<volScalarField> tdQ
    (
        new volScalarField
        (
            IOobject
            (
                "dQ",
                this->mesh_.time().timeName(),
                this->mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                false
            ),
            this->mesh_,
            dimensionedScalar("dQ", dimEnergy/dimTime, 0.0),
            zeroGradientFvPatchScalarField::typeName
        )
    );

    if (this->chemistry())
    {
        volScalarField& dQ = tdQ.ref();
        dQ.ref() = this->mesh_.V()*Sh()();
    }

    return tdQ;
}


template<class CompType, class ThermoType>
Foam::label Foam::chemistry2Model<CompType, ThermoType>::nEqns() const
{
    // nEqns = number of species + temperature_tr + temperature_v + pressure
    return nSpecie_ + 2 + 1;
}


template<class CompType, class ThermoType>
Foam::tmp<Foam::DimensionedField<Foam::scalar, Foam::volMesh> >
Foam::chemistry2Model<CompType, ThermoType>::calculateRR
(
    const label reactionI,
    const label specieI
) const
{
    //PRINTED = FALSE
    scalar pf, cf, pr, cr;
    label lRef, rRef;

    const volScalarField rho
    (
        IOobject
        (
            "rho",
            this->time().timeName(),
            this->mesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            false
        ),
        this->thermo().rho()
    );

    tmp<DimensionedField<scalar, volMesh> > tRR
    (
        new DimensionedField<scalar, volMesh>
        (
            IOobject
            (
                "RR",
                this->mesh().time().timeName(),
                this->mesh(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            this->mesh(),
            dimensionedScalar("zero", dimMass/dimVolume/dimTime, 0.0)
        )
    );

    DimensionedField<scalar, volMesh>& RR = tRR.ref();

    const scalarField& T = this->thermo().T();
    List<scalarField> spTv(nSpecie_);
    forAll (spTv, speciei)
    {
        spTv[speciei] = this->thermo().composition().Tv()[speciei];
    }
    const scalarField& p = this->thermo().p();

    forAll(rho, celli)
    {
        const scalar rhoi = rho[celli];
        const scalar Ti = T[celli];
        scalarList spTvi(nSpecie_);
        forAll (spTv, speciei)
        {
            spTvi[speciei] = spTv[speciei][celli];
        }
        const scalar pi = p[celli];

        scalarField c(nSpecie_, 0.0);
        for (label i=0; i<nSpecie_; i++)
        {
            const scalar Yi = Y_[i][celli];
            c[i] = rhoi*Yi/specieThermo_[i].W();
        }

        const scalar w = omegaI
        (
            reactionI,
            c,
            Ti,
            spTvi,
            pi,
            pf,
            cf,
            lRef,
            pr,
            cr,
            rRef
        );

        RR[celli] = w*specieThermo_[specieI].W();

    }

    return tRR;
}


template<class CompType, class ThermoType>
void Foam::chemistry2Model<CompType, ThermoType>::calculate()
{
    //PRINTED = FALSE
    if (!this->chemistry_)
    {
        return;
    }

    const volScalarField rho
    (
        IOobject
        (
            "rho",
            this->time().timeName(),
            this->mesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            false
        ),
        this->thermo().rho()
    );

    const scalarField& T = this->thermo().T();
    const scalarField& Tv = this->thermo().Tv(); // NOT ALWAYS UPDATED - CAREFUL
    const scalarField& p = this->thermo().p();

    forAll(rho, celli)
    {
        const scalar rhoi = rho[celli];
        const scalar Ti = T[celli];
        const scalar Tvi = Tv[celli];
        if (this->CVModel_ == "CVCVQCT") hfoamSourceTv_[celli] = Tvi;
        const scalar pi = p[celli];
        scalarField c(nSpecie_, 0.0);
        for (label i=0; i<nSpecie_; i++)
        {
            const scalar Yi = Y_[i][celli];
            c[i] = rhoi*Yi/specieThermo_[i].W();
        }

        const scalarField dcdt(omega(c, Ti, Tvi, pi));

        for (label i=0; i<nSpecie_; i++)
        {
            RR_[i][celli] = dcdt[i]*specieThermo_[i].W();
        }
    }
}


template<class CompType, class ThermoType>
template<class DeltaTType>
Foam::scalar Foam::chemistry2Model<CompType, ThermoType>::solve
(
    const DeltaTType& deltaT
)
{
    // PRINTED = TRUE, WITH OR WITHOUT CHEMISTRY
    CompType::correct();

    scalar deltaTMin = GREAT;

    if (!this->chemistry_)
    {
        return deltaTMin;
    }

    const volScalarField rho
    (
        IOobject
        (
            "rho",
            this->time().timeName(),
            this->mesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            false
        ),
        this->thermo().rho()
    );

    const scalarField& T = this->thermo().T();
    List<scalarField> spTv(nSpecie_);
    forAll (spTv, speciei)
    {
        spTv[speciei] = this->thermo().composition().Tv()[speciei];
    }
    const scalarField& p = this->thermo().p();

    scalarField c(nSpecie_);
    scalarField c0(nSpecie_);
    scalarField cfwd(nSpecie_);
    scalarField cfwdiir(nSpecie_);
    
    forAll(rho, celli)
    {
        scalar Ti = T[celli];
        if (this->CVModel_ == "CVCVQCT") hfoamSourceTv_[celli] = spTv[0][celli];

        if (Ti > Treact_)
        {
            const scalar rhoi = rho[celli];
            scalar pi = p[celli];

            List<scalar> spTvi(nSpecie_);
            forAll (spTv, speciei)
            {
                spTvi[speciei] = spTv[speciei][celli];
            }

            for (label i=0; i<nSpecie_; i++)
            {
                c[i] = rhoi*Y_[i][celli]/specieThermo_[i].W();
                c0[i] = c[i];
            }
            
            cfwd = c;
            cfwdiir = c;
            
            // Initialise time progress
            scalar timeLeft = deltaT[celli];

            // Calculate the chemical source terms
            while (timeLeft > SMALL)
            {
                scalar dt = timeLeft;
                
                if (this->CVModel_ == "CVDV" and iirIds_.size() != 0)
                {
                    this->solve
                    (
                        c,
                        cfwd,
                        cfwdiir,
                        iirIds_,
                        Ti,
                        spTvi,
                        pi,
                        dt,
                        this->deltaTChem_[celli]
                    );
                }
                else if (this->CVModel_ == "CVDV")
                {
                    this->solve
                    (
                        c,
                        cfwd,
                        Ti,
                        spTvi,
                        pi,
                        dt,
                        this->deltaTChem_[celli]
                    );
                }
                else if (iirIds_.size() != 0)
                {
                    this->solve
                    (
                        c,
                        cfwdiir,
                        iirIds_,
                        Ti,
                        spTvi,
                        pi,
                        dt,
                        this->deltaTChem_[celli]
                    );
                }
                else
                {
                    this->solve
                    (
                        c,
                        Ti,
                        spTvi,
                        pi,
                        dt,
                        this->deltaTChem_[celli]
                    );
                }

                timeLeft -= dt;
            }

            deltaTMin = min(this->deltaTChem_[celli], deltaTMin);

            for (label i=0; i<nSpecie_; i++)
            {
                // units of RR_: [kg/m3/s]
                RR_[i][celli] =
                    (c[i] - c0[i])*specieThermo_[i].W()/deltaT[celli];
                
                if (this->CVModel_ == "CVDV")
                {
                    // units of RRf_: [kg/m3/s]
                    RRf_[i][celli] = (cfwd[i] - c0[i])
                        *specieThermo_[i].W()/deltaT[celli];
                }
            }
            
            forAll(iirIds_, iir)
            {
                // units of RRfiir_: [mol/m3/s]
                label i = posIonisedSpecies_[iir];
                RRfiir_[iir][celli] = (cfwdiir[i] - c0[i])*1.0e3/deltaT[celli];
            }
        }
        else
        {
            for (label i=0; i<nSpecie_; i++)
            {
                RR_[i][celli] = 0.0;
                
                if (this->CVModel_ == "CVDV")
                {
                    RRf_[i][celli] = 0.0;
                }
            }
            
            forAll(iirIds_, iir)
            {
                RRfiir_[iir][celli] = 0.0;
            }
        }
    }
    
    return deltaTMin;
}


template<class CompType, class ThermoType>
Foam::scalar Foam::chemistry2Model<CompType, ThermoType>::solve
(
    const scalar deltaT
)
{
    // PRINTED = TRUE, this function is used at first

    // Don't allow the time-step to change more than a factor of 2
    return min
    (
        this->solve<UniformField<scalar> >(UniformField<scalar>(deltaT)),
        2*deltaT
    );
}


template<class CompType, class ThermoType>
Foam::scalar Foam::chemistry2Model<CompType, ThermoType>::solve
(
    const scalarField& deltaT
)
{
    // PRINTED = FALSE
    return this->solve<scalarField>(deltaT);
}


template<class CompType, class ThermoType>
void Foam::chemistry2Model<CompType, ThermoType>::solve
(
    scalarField &c,
    scalar& T,
    List<scalar>& spTv,
    scalar& p,
    scalar& deltaT,
    scalar& subDeltaT
) const
{
    notImplemented
    (
        "chemistry2Model::solve"
        "("
            "scalarField&, "
            "scalar&, "
            "List<scalar>&, "
            "scalar&, "
            "scalar&, "
            "scalar& "
        ") const"
    );
}


template<class CompType, class ThermoType>
void Foam::chemistry2Model<CompType, ThermoType>::solve
(
    scalarField& c,
    scalarField& cfwd,
    scalar& T,
    List<scalar>& spTv,
    scalar& p,
    scalar& deltaT,
    scalar& subDeltaT
) const
{
    notImplemented
    (
        "chemistry2Model::solve"
        "("
            "scalarField&, "
            "scalarField&, "
            "scalar&, "
            "List<scalar>&, "
            "scalar&, "
            "scalar&, "
            "scalar& "
        ") const"
    );
}


template<class CompType, class ThermoType>
void Foam::chemistry2Model<CompType, ThermoType>::solve
(
    scalarField& c,
    scalarField& cfwdiir,
    labelList& iirIds,
    scalar& T,
    List<scalar>& spTv,
    scalar& p,
    scalar& deltaT,
    scalar& subDeltaT
) const
{
    notImplemented
    (
        "chemistry2Model::solve"
        "("
            "scalarField&, "
            "scalarField&, "
            "labelList&, "
            "scalar&, "
            "List<scalar>&, "
            "scalar&, "
            "scalar&, "
            "scalar& "
        ") const"
    );
}


template<class CompType, class ThermoType>
void Foam::chemistry2Model<CompType, ThermoType>::solve
(
    scalarField& c,
    scalarField& cfwd,
    scalarField& cfwdiir,
    labelList& iirIds,
    scalar& T,
    List<scalar>& spTv,
    scalar& p,
    scalar& deltaT,
    scalar& subDeltaT
) const
{
    notImplemented
    (
        "chemistry2Model::solve"
        "("
            "scalarField&, "
            "scalarField&, "
            "scalarField&, "
            "labelList&, "
            "scalar&, "
            "List<scalar>&, "
            "scalar&, "
            "scalar&, "
            "scalar& "
        ") const"
    );
}


// hfoam CVCVQCT: opt-in, 9-species/19-reaction common-Tv model.
// Compute ln(Kc) from the stoichiometric sum of RRHO species Gibbs energies
// and the concentration conversion at standard pressure.
template<class CompType, class ThermoType>
void Foam::chemistry2Model<CompType, ThermoType>::hfoamValidate()
{
    const dictionary& opts = this->subDict("chemistryVibrationCoupling")
        .subDict("CVCVQCTCoeffs");
    hfoamRateMode_ = opts.lookupOrDefault<word>("rateMode", "nonequilibrium");
    hfoamQctFit_ = opts.lookupOrDefault<word>("qctFit", "paperPiecewise");
    this->ScvModel_ = opts.lookupOrDefault<word>("sourceTermModel", "nonPreferential");

    // Read the old keys for compatibility and check the model's reference state.
    const scalar requestedTemperature =
        opts.lookupOrDefault<scalar>("referenceTemperature", hfoamTref_);
    const scalar requestedPressure =
        opts.lookupOrDefault<scalar>("standardPressure", hfoamPref_);
    if (requestedTemperature != hfoamTref_ || requestedPressure != hfoamPref_)
    {
        FatalErrorIn("hfoamValidate")
            << "RRHO300 uses a fixed reference state of " << hfoamTref_
            << " K and " << hfoamPref_ << " Pa. Check the RRHO300 tables."
            << exit(FatalError);
    }
    const dictionary& td = this->thermo();
    const word solver(this->subDict("chemistryType").lookup("chemistrySolver"));
    if (nSpecie_ != hfoam_noneq::species_count
      || nReaction_ != hfoam_noneq::reaction_count
      || solver != "Euler2Implicit"
      || !td.lookupOrDefault<Switch>("downgradeToSingleTv", false)
      || td.lookupOrDefault<Switch>("downgradeToSingleTemperature", false)
      || word(opts.lookup("thermoModel")) != "RRHO300"
      || this->ScvModel_ != "nonPreferential"
      || (hfoamRateMode_ != "nonequilibrium" && hfoamRateMode_ != "thermal")
      || (hfoamQctFit_ != "paperPiecewise" && hfoamQctFit_ != "broadFit")
      || this->modifiedTemperature())
    {
        FatalErrorIn("hfoamValidate")
            << "CVCVQCT requires the generated 9/19 RRHO300 chemistry, common Tv, "
            << "Euler2Implicit, nonPreferential source, no modifiedTemperature; "
            << "rateMode=nonequilibrium|thermal; qctFit=paperPiecewise|broadFit"
            << exit(FatalError);
    }
    for (label i = 0; i < nSpecie_; ++i)
    {
        const word expected(hfoam_noneq::species_name(
            static_cast<hfoam_noneq::Species>(i)));
        const auto& a=specieThermo_[i].decoupledCvCoeffs();
        if (Y_[i].name()!=expected || a[3]!=0 || a[4]!=0
          || (a[2]!=0 && a[2]!=1) || a[6]<=0)
        {
            FatalErrorIn("hfoamValidate")
                << "Wrong species order or uncalibrated RRHO data for "
                << expected << exit(FatalError);
        }
    }
    for (label ri = 0; ri < nReaction_; ++ri)
    {
        const auto& core=hfoam_noneq::reaction(ri+1);
        const auto& r=reactions_[ri];
        scalarList lhs(nSpecie_, 0.0), rhs(nSpecie_, 0.0);
        forAll(r.lhs(),s)
        {
            const auto& v=r.lhs()[s]; lhs[v.index]+=v.stoichCoeff;
            if (mag(v.exponent-v.stoichCoeff)>SMALL)
                FatalErrorIn("hfoamValidate") << "Nonmass-action exponent" << exit(FatalError);
        }
        forAll(r.rhs(),s)
        {
            const auto& v=r.rhs()[s]; rhs[v.index]+=v.stoichCoeff;
            if (mag(v.exponent-v.stoichCoeff)>SMALL)
                FatalErrorIn("hfoamValidate") << "Nonmass-action exponent" << exit(FatalError);
        }
        scalar mass=0;
        for (label i = 0; i < nSpecie_; ++i)
        {
            if (lhs[i]!=core.reactants[i] || rhs[i]!=core.products[i])
                FatalErrorIn("hfoamValidate") << "Reaction order/stoichiometry mismatch at " << ri+1 << exit(FatalError);
            mass+=(rhs[i]-lhs[i])*specieThermo_[i].W();
        }
        if (mag(mass)>1e-10)
            FatalErrorIn("hfoamValidate") << "Inconsistent molecular weights at reaction " << ri+1 << exit(FatalError);
    }
    Info<< "HFOAM_CVCVQCT_ENABLED rates=" << hfoamRateMode_
        << " qctFit=" << hfoamQctFit_ << " thermo=RRHO300"
        << " source=nonPreferential Rkmol="
        << specieThermo_[0].R()*specieThermo_[0].W() << endl;
}


template<class CompType, class ThermoType>
void Foam::chemistry2Model<CompType, ThermoType>::hfoamRefreshRates
(const scalar T, const scalar Tv) const
{
    const scalar rateTv=hfoamRateMode_=="thermal" ? T : Tv;
    if (T==hfoamCacheT_ && rateTv==hfoamCacheTv_) return;
    if (!(T>0 && rateTv>0))
        FatalErrorIn("hfoamRefreshRates") << "Nonpositive rate temperature" << exit(FatalError);
    long double gRT[hfoam_noneq::species_count];
    for (label i = 0; i < nSpecie_; ++i)
    {
        const auto& a=specieThermo_[i].decoupledCvCoeffs();
        const auto& v=specieThermo_[i].vibrationalList();
        const long double cpTr=a[0]+a[1]+1;
        long double evR=0, svR=0, svRefR=0;
        if (a[2]!=0)
        {
            for(label m=0;m+1<v.size();m+=2)
            {
                const long double theta=v[m+1], deg=v[m];
                const long double x=theta/T, xr=theta/hfoamTref_;
                if (!(theta>0))
                    FatalErrorIn("hfoamRefreshRates") << "Invalid oscillator" << exit(FatalError);
                const long double b=std::exp(-x), br=std::exp(-xr);
                evR+=deg*theta*b/(-std::expm1(-x));
                svR+=deg*(x*b/(-std::expm1(-x))-std::log(-std::expm1(-x)));
                svRefR+=deg*(xr*br/(-std::expm1(-xr))-std::log(-std::expm1(-xr)));
            }
        }
        const long double hRT=cpTr+(evR+a[5])/T;
        const long double sR=a[6]+cpTr*std::log(T/hfoamTref_)+svR-svRefR;
        gRT[i]=hRT-sR;
    }
    const long double Rkmol=specieThermo_[0].R()*specieThermo_[0].W();
    const auto fit=hfoamQctFit_=="broadFit" ? hfoam_noneq::QctFit::BroadFit
        : hfoam_noneq::QctFit::PaperPiecewise;
    for (label ri = 0; ri < nReaction_; ++ri)
    {
        const auto& r=hfoam_noneq::reaction(ri+1);
        long double dg=0; int dn=0;
        for (label i = 0; i < nSpecie_; ++i)
        {
            const int nu=r.products[i]-r.reactants[i];
            dg+=nu*gRT[i]; dn+=nu;
        }
        const long double lk=-dg+dn*std::log(hfoamPref_/(Rkmol*T));
        const long double lft=hfoam_noneq::thermal_forward_log_coefficient(ri+1,T,hfoam_noneq::Units::SiKmol);
        const auto kf=hfoam_noneq::exponentiate(hfoam_noneq::forward_log_coefficient(ri+1,T,rateTv,hfoam_noneq::Units::SiKmol,fit));
        const auto kr=hfoam_noneq::exponentiate(lft-lk+hfoam_noneq::backward_log_efficiency(ri+1,T,rateTv));
        if (kf.range==hfoam_noneq::Range::Overflow || kr.range==hfoam_noneq::Range::Overflow)
            FatalErrorIn("hfoamRefreshRates") << "Unrepresentable rate at reaction " << ri+1 << " T=" << T << " Tv=" << rateTv << exit(FatalError);
        hfoamKf_[ri]=kf.value; hfoamKr_[ri]=kr.value; hfoamLogKc_[ri]=lk;
    }
    hfoamCacheT_=T; hfoamCacheTv_=rateTv;
}


template<class CompType, class ThermoType>
void Foam::chemistry2Model<CompType, ThermoType>::hfoamCoefficients
(const Reaction2<ThermoType>& R, const scalarField& c,
 const scalar T, const scalar Tv, scalar& kf, scalar& kr) const
{
    label ri=-1;
    forAll(reactions_,i) if (&R==&reactions_[i]) {ri=i;break;}
    if (ri<0) FatalErrorIn("hfoamCoefficients") << "Unknown reaction" << exit(FatalError);
    hfoamRefreshRates(T,Tv);
    scalar M=1;
    if(hfoam_noneq::reaction(ri+1).third_body)
    {
        M=0;
        for (label i = 0; i < nSpecie_; ++i) M+=max(c[i],scalar(0))*hfoam_noneq::third_body_efficiency(ri+1,i);
    }
    kf=hfoamKf_[ri]*M;
    kr=hfoamKr_[ri]*M;
}


template<class CompType, class ThermoType>
void Foam::chemistry2Model<CompType, ThermoType>::hfoamWriteRateProbe() const
{
    // The probe uses synthetic conditions and is only run on request.
    if (functionObject::postProcess)
    {
        return;
    }

    const dictionary& opts =
        this->subDict("chemistryVibrationCoupling").subDict("CVCVQCTCoeffs");
    if (!opts.lookupOrDefault<Switch>("writeRateAudit", false))
    {
        return;
    }

    const fileName path = this->mesh_.time().path()/"hfoam_rate_audit.csv";
    std::ofstream out(path.c_str());
    if (!out)
    {
        FatalErrorIn("hfoamWriteRateProbe")
            << "Cannot write " << path << exit(FatalError);
    }
    out << std::setprecision(17);
    out << "reaction,Tt,Tv,Rkmol,kf_without_M,kb_without_M,logKc,M,"
        << "qf,qb,solver_progress,core_progress\n";

    const scalar probeConcentrations[hfoam_noneq::species_count] =
    {
        .001, 1e-5, .0005, 1e-5, 2e-5, .0002, 1e-6, 1e-6, .00188
    };
    const scalar probeTemperatures[] = {600, 1000, 1600, 3000};
    const scalar tvToTRatios[] = {.4, .5, 1, 1.2, 1.5};

    scalarField c(nSpecie_);
    hfoam_noneq::KmolPerM3 concentrations;
    forAll(c, i)
    {
        c[i] = probeConcentrations[i];
        concentrations.values[i] = c[i];
    }

    const auto fit = hfoamQctFit_ == "broadFit"
        ? hfoam_noneq::QctFit::BroadFit : hfoam_noneq::QctFit::PaperPiecewise;

    for (const scalar T : probeTemperatures)
    {
        for (const scalar ratio : tvToTRatios)
        {
            const scalar Tv = T*ratio;
            const scalarList speciesTv(nSpecie_, Tv);
            const scalar rateTv = hfoamRateMode_ == "thermal" ? T : Tv;

            for (label ri = 0; ri < nReaction_; ++ri)
            {
                scalar pf, cf, pr, cr;
                label lf, lr;
                const scalar rate =
                    omegaI(ri, c, T, speciesTv, hfoamPref_, pf, cf, lf, pr, cr, lr);
                const label reactionNumber = ri + 1;
                scalar thirdBody = 1;

                if (hfoam_noneq::reaction(reactionNumber).third_body)
                {
                    thirdBody = 0;
                    forAll(c, i)
                    {
                        thirdBody += c[i]*
                            hfoam_noneq::third_body_efficiency(reactionNumber, i);
                    }
                }

                const long double thermalReverse =
                    hfoam_noneq::thermal_forward_log_coefficient
                    (reactionNumber, T, hfoam_noneq::Units::SiKmol)
                    - hfoamLogKc_[ri];
                const auto direct = hfoam_noneq::reaction_progress_kmol
                (reactionNumber, T, rateTv, concentrations, {thermalReverse}, fit)
                    .as_double();

                out << reactionNumber << ',' << T << ',' << Tv << ','
                    << specieThermo_[0].R()*specieThermo_[0].W() << ','
                    << hfoamKf_[ri] << ',' << hfoamKr_[ri] << ','
                    << hfoamLogKc_[ri] << ',' << thirdBody << ','
                    << pf*cf << ',' << pr*cr << ',' << rate << ','
                    << direct.value << '\n';
            }
        }
    }
    Info<< "HFOAM_RATE_AUDIT " << path << endl;
}

// ************************************************************************* //
