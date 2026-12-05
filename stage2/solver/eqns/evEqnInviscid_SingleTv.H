
// --- Solve vibrational energy equation, INVISCID
thermalRelaxModelVT().correct();
volScalarField QVT = thermalRelaxModelVT().QVT();
volScalarField hfoamQCV("QCV", reaction->Scv());

if (containsElectrons)
{
    thermalRelaxModelHE().correct();
    QVT += thermalRelaxModelHE().QHE();
}

fvScalarMatrix rhoEvInviscid
(
    fvm::ddt(rhoEv)
  + fvc::div(phiEvk[0])
  - QVT
  - hfoamQCV
);

if (containsElectrons)
{
    rhoEvInviscid += thermo.pe()*fvc::div(U) - reaction->Siir();
}

rhoEvInviscid.solve
(
    mesh.solver("rhoEv")
);

ev.correctBoundaryConditions();
rhoEv.boundaryFieldRef() = rho.boundaryField()*ev.boundaryField();

ev = rhoEv/rho;


// Optional exact source snapshots, actually used by this vibrational-energy stage.
if (runTime.outputTime() && runTime.controlDict().lookupOrDefault<Switch>("writeSourceFields", false))
{
    QVT.write();
    hfoamQCV.write();
}
