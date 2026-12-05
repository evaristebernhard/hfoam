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

#include "LandauTellerVT.H"

// * * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * //

template<class ThermoType>
void Foam::LandauTellerVT<ThermoType>::updateCoefficients()
{
    const dimensionedScalar zero =
        dimensionedScalar("zero", dimless/dimTime, 0.0);
        
    const dimensionedScalar invtSMALL =
        dimensionedScalar("SMALL", dimless/dimTime, Foam::SMALL);
    
    const label electronId = this->thermo_.composition().electronId();
    
    tmp<volScalarField> tXe
    (
        new volScalarField
        (
            IOobject
            (
                "Xe",
                mesh_.time().timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                false
            ),
            mesh_,
            dimensionedScalar("zero", dimless, 0.0)
        )
    );
    
    if (electronId != -1)
    {
        volScalarField& XeCells = tXe.ref();
        XeCells = thermo_.composition().X(electronId);
    }
    
    tmp<volScalarField> tSumWeightedReciprocalRelaxTimes
    (
        new volScalarField
        (
            IOobject
            (
                "sumWeightedReciprocalRelaxTimes",
                mesh_.time().timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                false
            ),
            mesh_,
            dimensionedScalar("zero", dimless/dimTime, 0.0)
        )
    );
    
    volScalarField& sumWeightedReciprocalRelaxTimes =
        tSumWeightedReciprocalRelaxTimes.ref();
    
    tauVTijModel_().update();
    
    forAll(molecules(), moli)
    {
        sumWeightedReciprocalRelaxTimes = zero;
        
        //- The contribution of free-electrons is not included
        //  In: G. V. Candler and I. Nompelis.
        //  "Computational Fluid Dynamics for Atmospheric Entry"
        //  RTO-AVT-VKI Lecture Series 2009-AVT-162, Eq. 2.47, p. 15, 2009
        forAll(thermo_.composition().heavySpecies(), j)
        {
            const label speciej = thermo_.composition().heavySpeciesIds(j);
            
            const volScalarField& Xj = thermo_.composition().X(speciej);

            sumWeightedReciprocalRelaxTimes += Xj/tauVTij(moli, speciej);
        }

        tauVT_[moli] =
            (1.0 - tXe.ref())/(sumWeightedReciprocalRelaxTimes + invtSMALL)
          + tauVTijModel_().tauVTcorr(moli);
    }


    /*forAll(molecules(), moli) // ABORTIVE WORK
    {
        forAll(tauVTmode_[moli], mi)
        {
            sumWeightedReciprocalRelaxTimes = zero;
            
            forAll(thermo_.composition().heavySpecies(), j)
            {
                const label speciej = thermo_.composition().heavySpeciesIds(j);
                
                const volScalarField& Xj = thermo_.composition().X(speciej);
                
                forAll(tauVTmode_[speciej], mj)
                {
                    sumWeightedReciprocalRelaxTimes +=
                        Xj / tauVTij(moli,speciej); // EDIT
                }
            }
            
            tauVTmode_[moli][mi] = 
                (1.0 - tXe.ref())/(sumWeightedReciprocalRelaxTimes + invtSMALL);
        }
    }*/
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class ThermoType>
Foam::LandauTellerVT<ThermoType>::LandauTellerVT
(
    rho2ReactionThermo& thermo,
    const compressibleTurbulenceModel& turbulence
)
:
    relaxationTimeModel(thermo, turbulence),

    speciesThermo_
    (
        dynamic_cast<const multi2ComponentMixture<ThermoType>&>
            (this->thermo_).speciesData()
    )
{
    tauVT_.setSize(molecules().size());
    initialiseWuVT();
    //tauVTmode_.setSize(molecules().size()); // ABORTIVE WORK

    forAll(tauVT_, moli)
    {
        tauVT_.set
        (
            moli,
            new volScalarField
            (
                IOobject
                (
                    "tauVT_" + molecules()[moli],
                    mesh_.time().timeName(),
                    mesh_,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                mesh_,
                dimensionedScalar("tauVT", dimTime, 0.0)
            )
        );
    }

    /*forAll(tauVTmode_, moli)  // ABORTIVE WORK
    {
        tauVTmode_.set
        (
            moli,
            new PtrList<volScalarField>
            (
                thermo_.composition().noVibrationalTemp(moli)
            )
        );
    }

    forAll(tauVTmode_, moli)
    {
        forAll(tauVTmode_[moli], vibMode)
        {
            tauVTmode_[moli].set
            (
                vibMode,
                new volScalarField
                (
                    IOobject
                    (
                        "tauVT_" + molecules()[moli] + "." + word(vibMode+1),
                        mesh_.time().timeName(),
                        mesh_,
                        IOobject::NO_READ,
                        IOobject::NO_WRITE
                    ),
                    mesh_,
                    dimensionedScalar("tauVT", dimTime, 0.0)
                )
            );
        }
    }*/
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

template<class ThermoType>
void Foam::LandauTellerVT<ThermoType>::correct()
{
    if (wuEnabled_)
    {
        correctWuVT();
        return;
    }
    updateCoefficients();

    const volScalarField& p = thermo_.p();
    const volScalarField& T = thermo_.T();

    const scalarField& pCells = p.internalField();
    const scalarField& TCells = T.internalField();

    // Term #6 in Eq. (16)
    // In: NASA-TM-101528 (Gupta, Yos, Thompson: Feb. 1989)
    // Document ID: 19890011822
    // A review of reaction rates and thermodynamic and transport 
    // properties for the 11-species air model for chemical and thermal
    // nonequilibrium calculations to 30000 K
    
    forAll(molecules(), moli)
    {
        const label speciei = thermo_.composition().moleculeIds(moli);
        
        const volScalarField& pD = thermo_.composition().pD(speciei);
        const volScalarField& ev = thermo_.composition().hev(speciei);
        const volScalarField& tauVT = this->tauVT_[moli];
        volScalarField& QVT = this->QVT_[moli];

        const scalarField& pDCells = pD.internalField();
        const scalarField& evCells = ev.internalField();
        const scalarField& tauVTCells = tauVT.internalField();
        scalarField& QVTCells = QVT.primitiveFieldRef();

        forAll(QVTCells, celli)
        {
            const scalar evZCelli =
                thermo_.composition().HEv
                (
                    speciei,
                    pCells[celli],
                    TCells[celli]
                );

            QVTCells[celli] = pDCells[celli] / tauVTCells[celli]
                *(evZCelli - evCells[celli]);
        }

        /*forAll(QVTmode_[moli], vibMode) // ABORTIVE WORK
        {
            const volScalarField& hvmode =
                thermo_.composition().hev_mode(speciei, vibMode);
            const scalarField& hvmodeCells = hvmode.internalField();
            const scalarField& tauVTmodeCells =
                this->tauVTmode_[moli][vibMode].internalField();
            scalarField& QVTmodeCells =
                this->QVTmode_[moli][vibMode].primitiveFieldRef();

            forAll(QVTmodeCells, celli) 
            {
                scalar hvZmodeCells =
                    thermo_.composition().HEv_mode
                    (
                        speciei,
                        vibMode,
                        pCells[celli],
                        TCells[celli]
                    );
                    
                QVTmodeCells[celli] = pDCells[celli] / tauVTmodeCells[celli]
                    *(hvZmodeCells - hvmodeCells[celli]);
            }
        }*/
    }
}


template<class ThermoType>
bool Foam::LandauTellerVT<ThermoType>::read()
{
    if (regIOobject::read())
    {
        return true;
    }
    else
    {
        return false;
    }
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// HFOAM_WU2025_MODE_RESOLVED_VT
// These methods are inserted into an isolated copy of LandauTellerVT.C.
// Only the explicit Wu switch activates them. The original model is retained.
template<class ThermoType>
void Foam::LandauTellerVT<ThermoType>::initialiseWuVT()
{
    wuEnabled_ = this->lookupOrDefault<Switch>("wu2025ModeResolvedVT", false);
    if (!wuEnabled_) return;
    if (!thermo_.downgradeSingleTv() || thermo_.composition().electronId() != -1)
    {
        FatalErrorInFunction
            << "Wu VT requires the neutral single-Tv model" << exit(FatalError);
    }
    const labelList waterModes(this->lookup("wu2025H2OPhysicalModes"));
    if (waterModes.size() != 3)
    {
        FatalErrorInFunction << "Three physical H2O modes are required" << exit(FatalError);
    }
    bool seen[4] = {false,false,false,false};
    forAll(waterModes,m)
    {
        const label modeId = waterModes[m];
        if (modeId < 1 || modeId > 3 || seen[modeId])
        {
            FatalErrorInFunction << "H2O physical modes must be a permutation of 1 2 3"
                << exit(FatalError);
        }
        seen[modeId] = true;
    }
    wuSpecies_.resize(species().size());
    forAll(species(),s)
    {
        hfoam_wu_vt::Species& sp = wuSpecies_[s];
        sp.name = species()[s].c_str();
        sp.mass = speciesThermo_[s].W(); // kg/kmol, not W(s) which returns kg/mol
        const auto& vib = speciesThermo_[s].vibrationalList();
        if (vib.size()%2 != 0)
        {
            FatalErrorInFunction << "Odd vibrational coefficient count for " << species()[s]
                << exit(FatalError);
        }
        for(label k=0;k<vib.size();k+=2)
        {
            if (vib[k] == 0 && vib[k+1] == 0) continue; // atomic (0 0) entries
            if (!(vib[k] > 0) || !(vib[k+1] > 0))
            {
                FatalErrorInFunction << "Invalid harmonic mode for " << species()[s]
                    << exit(FatalError);
            }
            hfoam_wu_vt::Mode mode;
            mode.degeneracy = vib[k];
            mode.theta = vib[k+1];
            mode.skrebkov_mode = 1;
            if (sp.name == "H2O")
            {
                if (vib.size() != 6)
                {
                    FatalErrorInFunction << "Wu H2O model requires three modes"
                        << exit(FatalError);
                }
                mode.skrebkov_mode = waterModes[k/2];
                // Distinguish the bending mode from the two stretching modes.
                // Their numerical theta values remain those of the active thermo.
                if ((mode.skrebkov_mode == 2 && !(mode.theta > 1500 && mode.theta < 3000))
                    || (mode.skrebkov_mode != 2 && !(mode.theta > 4000 && mode.theta < 6500)))
                {
                    FatalErrorInFunction << "Physical H2O mode order disagrees with vibrationalList"
                        << exit(FatalError);
                }
            }
            sp.modes.push_back(mode);
        }
    }
    wuPairRates_ = hfoam_wu_vt::cache_pairs(wuSpecies_);
    Info << "HFOAM_WU2025_VT_ENABLED modeResolved=yes SkrebkovPairs=H2_O2_OH_H2O"
         << " otherPairs=MillikanWhite pressureUnit=atm implementation=cachedPairs" << nl;
    wuAuditRows_ = 0;
    wuAuditMaxRows_ = this->lookupOrDefault<label>("wu2025VTAuditRows", 0);
    if (wuAuditMaxRows_ > 0)
    {
        const fileName auditPath = mesh_.time().path()/"wu_vt_source_audit.csv";
        std::ifstream existing(auditPath.c_str());
        const bool needsHeader = !existing.good() || existing.peek() == std::ifstream::traits_type::eof();
        wuAudit_.open(auditPath.c_str(),std::ios::out|std::ios::app);
        if (!wuAudit_)
        {
            FatalErrorInFunction << "Cannot open Wu VT source audit " << auditPath
                << exit(FatalError);
        }
        wuAudit_ << std::setprecision(17);
        if (needsHeader)
        {
            wuAudit_ << "time,cell,species,p_Pa,T_K,Tv_K,rho_s_kg_m3,QVT_W_m3";
            forAll(species(),j) wuAudit_ << ",X_" << species()[j].c_str();
            wuAudit_ << '\n';
        }
    }
}

template<class ThermoType>
void Foam::LandauTellerVT<ThermoType>::correctWuVT()
{
    const scalarField& pCells = thermo_.p().internalField();
    const scalarField& TCells = thermo_.T().internalField();
    std::vector<long double> X(species().size(),0);
    forAll(pCells,celli)
    {
        if (!(TCells[celli] > 0) || !(pCells[celli] > 0)
            || !std::isfinite(TCells[celli]) || !std::isfinite(pCells[celli]))
        {
            FatalErrorInFunction << "Invalid thermodynamic state in Wu VT at cell " << celli
                << exit(FatalError);
        }
        const long double Tm13=std::pow(static_cast<long double>(TCells[celli]),-1.0L/3.0L);
        const long double p_atm=static_cast<long double>(pCells[celli])/101325.0L;
        long double sumX = 0;
        forAll(species(),j)
        {
            X[j] = thermo_.composition().X(j)[celli];
            if (!(X[j] >= 0) || !std::isfinite(X[j]))
            {
                FatalErrorInFunction << "Invalid mole fraction in Wu VT at cell " << celli
                    << exit(FatalError);
            }
            sumX += X[j];
        }
        if (!(sumX > 0))
        {
            FatalErrorInFunction << "No heavy-particle mole fraction at cell " << celli
                << exit(FatalError);
        }
        forAll(species(),j) X[j] /= sumX;
        forAll(molecules(),moli)
        {
            const label s = thermo_.composition().moleculeIds(moli);
            const hfoam_wu_vt::Species& sp = wuSpecies_[s];
            const scalar Tv = thermo_.composition().Tv(s)[celli];
            const scalar p = pCells[celli];
            const scalar T = TCells[celli];
            long double qPerMass = 0, deltaEnergy = 0;
            long double totalCv = 0, weightedCvRate = 0;
            for (std::size_t m=0;m<sp.modes.size();++m)
            {
                long double inverseTau = 0;
                forAll(species(),j)
                {
                    if (X[j] != 0)
                        inverseTau += X[j]*hfoam_wu_vt::inverse_pair_tau_cached
                            (wuPairRates_[s][m][j],Tm13,p_atm);
                }
                // Native mass-specific energy guarantees the same R and modes
                // as the energy equation. HEv_mode is J/kg.
                const scalar de = T == Tv ? 0 : speciesThermo_[s].HEv_mode(m,p,T)
                                - speciesThermo_[s].HEv_mode(m,p,Tv);
                qPerMass += de*inverseTau;
                deltaEnergy += de;
                if (T == Tv)
                {
                    const scalar cv = speciesThermo_[s].Cv_v_mode(m,p,T);
                    totalCv += cv;
                    weightedCvRate += cv*inverseTau;
                }
            }
            const scalar rho_s = thermo_.composition().pD(s)[celli];
            const long double source = rho_s*qPerMass;
            if (!std::isfinite(source))
            {
                FatalErrorInFunction << "Nonfinite Wu VT source at cell " << celli
                    << exit(FatalError);
            }
            QVT_[moli].primitiveFieldRef()[celli] = scalar(source);
            if (wuAuditRows_ < wuAuditMaxRows_)
            {
                wuAudit_ << mesh_.time().value() << ',' << celli << ',' << species()[s].c_str()
                         << ',' << p << ',' << T << ',' << Tv << ',' << rho_s << ',' << scalar(source);
                forAll(species(),j) wuAudit_ << ',' << scalar(X[j]);
                wuAudit_ << '\n';
                ++wuAuditRows_;
            }
            // Diagnostic equivalent relaxation time only; the source above
            // always uses the mode-by-mode sum, including exact equilibrium.
            long double tau = 0;
            if (qPerMass != 0) tau = deltaEnergy/qPerMass;
            else if (weightedCvRate > 0) tau = totalCv/weightedCvRate;
            tauVT_[moli].primitiveFieldRef()[celli] = scalar(tau);
        }
    }
    if (wuAudit_.is_open()) wuAudit_.flush();
}

