enum class RefinementIndicator
{
    ExistingField,
    DensityGradient,
    PressureGradient,
    MachGradient
};

RefinementIndicator refinementIndicator = RefinementIndicator::ExistingField;
autoPtr<volScalarField> derivedRefinementField;
label refineInterval = 0;

// The adaptive mesh can use an existing field or a derived gradient.
if (mesh.type() == "dynamicRefineFvMesh")
{
    const IOdictionary dynamicMeshDict
    (
        IOobject
        (
            "dynamicMeshDict",
            runTime.constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        )
    );
    const dictionary& refinement =
        dynamicMeshDict.subDict("dynamicRefineFvMeshCoeffs");
    const word fieldName(refinement.lookup("field"));
    refineInterval = readLabel(refinement.lookup("refineInterval"));

    if (fieldName == "normalisedDensityGradient")
    {
        refinementIndicator = RefinementIndicator::DensityGradient;
    }
    else if (fieldName == "normalisedPressureGradient")
    {
        refinementIndicator = RefinementIndicator::PressureGradient;
    }
    else if (fieldName == "MachGradient")
    {
        refinementIndicator = RefinementIndicator::MachGradient;
    }

    if (refinementIndicator != RefinementIndicator::ExistingField)
    {
        derivedRefinementField.reset
        (
            new volScalarField
            (
                IOobject
                (
                    fieldName,
                    runTime.timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                mesh,
                dimensionedScalar(fieldName, dimless/dimLength, 0.0)
            )
        );
    }
}
