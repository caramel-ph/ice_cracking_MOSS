const IOdictionary thermalProperties
(
    IOobject
    (
        "thermalProperties", runTime.constant(), mesh, IOobject::MUST_READ
    )
);

const IOdictionary mechanicalProperties
(
    IOobject
    (
        "mechanicalProperties", runTime.constant(), mesh, IOobject::MUST_READ
    )
);

const auto rho = readScalar("rho", dimDensity, thermalProperties);
const auto Cp = readScalar
(
    "Cp", dimEnergy/dimMass/dimTemperature, thermalProperties
);
const auto kappa = readScalar
(
    "kappa", dimPower/dimLength/dimTemperature, thermalProperties
);
const auto alpha = readScalar
(
    "alpha", dimless/dimTemperature, thermalProperties
);
const auto TRef = readScalar("TRef", dimTemperature, thermalProperties);
const auto Tm = readScalar("Tm", dimTemperature, thermalProperties);
const auto stopTemperature = readScalar
(
    "stopTemperature", dimTemperature, thermalProperties
);

const auto E = readScalar("E", dimPressure, mechanicalProperties);
const scalar nu = readScalar("nu", dimless, mechanicalProperties).value();
const auto ell = readScalar("ell", dimLength, mechanicalProperties);
const scalar residualStiffness = readScalar
(
    "residualStiffness", dimless, mechanicalProperties
).value();
const auto GcScale = readScalar
(
    "GcScale", dimEnergy/dimArea, mechanicalProperties
);
const auto GcA = readScalar("GcA", dimless, mechanicalProperties);
const auto GcB = readScalar("GcB", dimless, mechanicalProperties);
const auto temperatureUnit = readScalar
(
    "temperatureUnit", dimTemperature, mechanicalProperties
);

const dimensionedScalar mu("mu", E/(2*(1 + nu)));
const dimensionedScalar lambda("lambda", nu*E/((1 + nu)*(1 - 2*nu)));

if
(
    rho.value() <= 0 || Cp.value() <= 0 || kappa.value() <= 0
 || E.value() <= 0 || nu < 0 || nu >= 0.5 || ell.value() <= 0
 || residualStiffness <= 0 || residualStiffness >= 1
 || GcScale.value() <= 0 || temperatureUnit.value() <= 0 || GcB.value() == 0
 || stopTemperature.value() <= TRef.value()
)
{
    FatalErrorInFunction << "Invalid ice properties." << exit(FatalError);
}

const scalar gcZeroTemperature =
    Tm.value() - temperatureUnit.value()*Foam::exp(-GcA.value()/GcB.value());
if (stopTemperature.value() >= gcZeroTemperature)
{
    FatalErrorInFunction
        << "stopTemperature must be below the first zero of Gc at "
        << gcZeroTemperature << " K."
        << exit(FatalError);
}

volScalarField T
(
    IOobject("T", runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::AUTO_WRITE),
    mesh
);
volVectorField D
(
    IOobject("D", runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::AUTO_WRITE),
    mesh
);
volScalarField d
(
    IOobject("d", runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::AUTO_WRITE),
    mesh
);

// Allocate both displacement time levels before advancing time.
D.oldTime().oldTime();
T.oldTime();

const label heatedPatch = mesh.boundaryMesh().findPatchID("heated");
if (heatedPatch < 0)
{
    FatalErrorInFunction << "Missing heated patch." << exit(FatalError);
}
auto& heatedTemperature = T.boundaryFieldRef()[heatedPatch];
if (heatedTemperature.type() == fixedGradientFvPatchScalarField::typeName)
{
    const auto heatFlux = readScalar
    (
        "heatFlux", dimPower/dimArea, thermalProperties
    );
    refCast<fixedGradientFvPatchScalarField>(heatedTemperature).gradient() =
        heatFlux.value()/kappa.value();
}

volScalarField thermalStrain("thermalStrain", alpha*(T - TRef));
volScalarField Gc
(
    IOobject("Gc", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::AUTO_WRITE),
    mesh,
    dimensionedScalar("initialGc", dimEnergy/dimArea, 0)
);
volSymmTensorField sigma
(
    IOobject("sigma", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::AUTO_WRITE),
    mesh,
    dimensionedSymmTensor("zero", dimPressure, Zero)
);
volScalarField sigma1
(
    IOobject("sigma1", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::AUTO_WRITE),
    mesh,
    dimensionedScalar("zero", dimPressure, 0),
    "zeroGradient"
);
volScalarField psiPlus
(
    IOobject("psiPlus", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::AUTO_WRITE),
    mesh,
    dimensionedScalar("zero", dimPressure, 0)
);
