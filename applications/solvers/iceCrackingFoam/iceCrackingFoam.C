/*---------------------------------------------------------------------------*\
Application
    iceCrackingFoam

Description
    Transient heat conduction, small-strain momentum balance and irreversible
    AT1 phase-field fracture for a traction-free ice solid.
\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "fixedGradientFvPatchFields.H"
#include "syncTools.H"

using namespace Foam;

namespace
{

dimensionedScalar readScalar
(
    const word& name,
    const dimensionSet& dimensions,
    const dictionary& dict
)
{
    return dimensionedScalar(name, dimensions, dict);
}


symmTensor elasticStrain
(
    const tensor& gradD,
    const scalar thermalStrain
)
{
    return symm(gradD) - thermalStrain*symmTensor::I;
}


scalar tensileEnergy
(
    const symmTensor& strain,
    const scalar lambda,
    const scalar mu
)
{
    const scalar scale = max(mag(strain), VSMALL);
    const vector principal = scale*eigenValues(strain/scale);
    const vector positive
    (
        max(principal.x(), scalar(0)),
        max(principal.y(), scalar(0)),
        max(principal.z(), scalar(0))
    );

    return 0.5*lambda*sqr(max(tr(strain), scalar(0))) + mu*magSqr(positive);
}


symmTensor elasticStress
(
    const symmTensor& strain,
    const scalar d,
    const scalar lambda,
    const scalar mu,
    const scalar residualStiffness
)
{
    const scalar trace = tr(strain);
    const symmTensor stress = 2*mu*strain + lambda*trace*symmTensor::I;
    if (d <= SMALL)
    {
        return stress;
    }

    const scalar scale = max(mag(strain), VSMALL);
    const symmTensor scaledStrain = strain/scale;
    const vector scaledPrincipal = eigenValues(scaledStrain);
    const vector principal = scale*scaledPrincipal;
    const tensor directions = eigenVectors(scaledStrain, scaledPrincipal);
    const symmTensor tensileStress =
        lambda*max(trace, scalar(0))*symmTensor::I
      + 2*mu*
        (
            max(principal.x(), scalar(0))*sqr(directions.x())
          + max(principal.y(), scalar(0))*sqr(directions.y())
          + max(principal.z(), scalar(0))*sqr(directions.z())
        );

    const scalar degradation = (1 - residualStiffness)*sqr(1 - d);
    return stress + (degradation + residualStiffness - 1)*tensileStress;
}


template<class GeoField, class Evaluate>
void evaluateField(GeoField& field, const Evaluate& evaluate)
{
    forAll(field, i)
    {
        field[i] = evaluate(i, -1);
    }
    auto& boundary = field.boundaryFieldRef();
    forAll(boundary, patchi)
    {
        forAll(boundary[patchi], i)
        {
            boundary[patchi][i] = evaluate(i, patchi);
        }
    }
}


template<class GeoField>
auto fieldValue(const GeoField& field, const label i, const label patchi)
{
    return patchi < 0 ? field[i] : field.boundaryField()[patchi][i];
}


vectorField solveDisplacement
(
    volVectorField& D,
    const volScalarField& thermalStrain,
    const volScalarField& d,
    const dimensionedScalar& rho,
    const dimensionedScalar& lambda,
    const dimensionedScalar& mu,
    const scalar residualStiffness
)
{
    const fvMesh& mesh = D.mesh();
    const scalar shear = mu.value();
    const dimensionedScalar stiffness("iceStiffness", lambda + 2*mu);
    const scalar normalStiffness = stiffness.value();

    // Recover the boundary normal displacement derivative from zero traction.
    // The tangential derivatives come from the current cell gradient.
    const volTensorField gradBefore(fvc::grad(D));
    auto& displacementBoundary = D.boundaryFieldRef();
    forAll(displacementBoundary, patchi)
    {
        auto& patchD = displacementBoundary[patchi];
        if (patchD.coupled())
        {
            continue;
        }

        auto& fixedGradient = refCast<fixedGradientFvPatchVectorField>(patchD);
        auto& normalGradient = fixedGradient.gradient();
        const vectorField normals(patchD.patch().nf());
        const auto& patchGrad = gradBefore.boundaryField()[patchi];
        const auto& patchThermalStrain = thermalStrain.boundaryField()[patchi];
        const auto& patchDamage = d.boundaryField()[patchi];

        forAll(normalGradient, i)
        {
            const vector& n = normals[i];
            const vector traction = n & elasticStress
            (
                elasticStrain(patchGrad[i], patchThermalStrain[i]),
                patchDamage[i], lambda.value(), shear, residualStiffness
            );
            const vector normalTraction = (traction & n)*n;
            normalGradient[i] -=
                (traction - normalTraction)/shear
              + normalTraction/normalStiffness;
        }
    }
    D.correctBoundaryConditions();

    const surfaceVectorField n(mesh.Sf()/mesh.magSf());
    const surfaceVectorField normalGradient(fvc::snGrad(D));
    surfaceTensorField faceGradient(fvc::interpolate(fvc::grad(D)));
    faceGradient += n*(normalGradient - (n & faceGradient));

    const surfaceScalarField faceThermalStrain(fvc::interpolate(thermalStrain));
    const surfaceScalarField faceDamage(fvc::interpolate(d));
    surfaceVectorField force
    (
        IOobject("tractionForce", D.time().timeName(), mesh),
        mesh,
        dimensionedVector("zero", dimForce, Zero)
    );

    const auto calculateForce = [&](const label i, const label patchi)
    {
        return fieldValue(mesh.Sf(), i, patchi) & elasticStress
        (
            elasticStrain
            (
                fieldValue(faceGradient, i, patchi),
                fieldValue(faceThermalStrain, i, patchi)
            ),
            fieldValue(faceDamage, i, patchi),
            lambda.value(), shear, residualStiffness
        );
    };

    forAll(force, i)
    {
        force[i] = calculateForce(i, -1);
    }
    auto& forceBoundary = force.boundaryFieldRef();
    forAll(forceBoundary, patchi)
    {
        if (D.boundaryField()[patchi].coupled())
        {
            forAll(forceBoundary[patchi], i)
            {
                forceBoundary[patchi][i] = calculateForce(i, patchi);
            }
        }
    }

    // The explicit correction cancels the auxiliary implicit boundary flux.
    // The physical traction flux is exactly zero on every external face.
    vectorField previous(D.primitiveField());
    fvVectorMatrix equation
    (
        fvm::d2dt2(rho, D)
     ==
        fvm::laplacian(stiffness, D)
      + fvc::div(force - stiffness*mesh.magSf()*normalGradient)
    );
    equation.solve();

    return D.primitiveField() - previous;
}


void constrainDamage
(
    fvScalarMatrix& equation,
    const labelUList& activeCells,
    const UList<scalar>& activeValues
)
{
    equation.setValues(activeCells, activeValues);
    if (!Pstream::parRun())
    {
        return;
    }

    const fvMesh& mesh = equation.psi().mesh();
    scalarField fixedDamage(mesh.nCells(), -1);
    forAll(activeCells, i)
    {
        fixedDamage[activeCells[i]] = activeValues[i];
    }
    const auto neighbourDamage = syncTools::swapBoundaryCellList
    (
        mesh, fixedDamage
    );

    // Eliminate a constrained neighbour on the remote side of a processor
    // face, just as setValues eliminates it across an internal face.
    const auto& patches = mesh.boundary();
    forAll(patches, patchi)
    {
        const fvPatch& patch = patches[patchi];
        if (!patch.coupled())
        {
            continue;
        }

        const label offset = patch.start() - mesh.nInternalFaces();
        const labelUList& cells = patch.faceCells();
        scalarField& coefficients = equation.boundaryCoeffs()[patchi];
        forAll(cells, facei)
        {
            const label celli = cells[facei];
            const scalar remoteValue = neighbourDamage[offset + facei];
            if (fixedDamage[celli] < 0 && remoteValue >= 0)
            {
                equation.source()[celli] += coefficients[facei]*remoteValue;
                coefficients[facei] = 0;
            }
        }
    }
}


tmp<scalarField> damageResidual(const fvScalarMatrix& equation)
{
    if (!Pstream::parRun())
    {
        return equation.residual();
    }

    // Use the matrix action so coupled-face contributions enter only once.
    // The action is (A*d - b) per unit volume.
    const auto action = equation & equation.psi();
    return -action().primitiveField()*equation.psi().mesh().V();
}


scalar solveDamage
(
    volScalarField& d,
    const volScalarField& Gc,
    const volScalarField& psiPlus,
    const scalarField& lowerBound,
    const dimensionedScalar& ell,
    const scalar residualStiffness,
    const scalar tolerance
)
{
    const scalarField previous(d.primitiveField());
    const volScalarField driving(2*(1 - residualStiffness)*psiPlus);
    const volScalarField threshold(3*Gc/(8*ell));
    const volScalarField diffusivity("damageDiffusivity", 3*Gc*ell/4);

    constexpr label maxIterations = 100;
    scalar projectedError = GREAT;
    for (label iteration = 0; iteration <= maxIterations; ++iteration)
    {
        fvScalarMatrix equation
        (
            fvm::Sp(driving, d) - fvm::laplacian(diffusivity, d)
         == driving - threshold
        );
        const scalarField residual(damageResidual(equation));
        const scalarField diagonal(equation.D());

        DynamicList<label> activeCells;
        DynamicList<scalar> activeValues;
        scalar error = 0;
        forAll(d, celli)
        {
            const scalar trial = d[celli] + residual[celli]/diagonal[celli];
            const scalar projected =
                min(max(trial, lowerBound[celli]), scalar(1));
            error = max(error, mag(projected - d[celli]));

            if (trial <= lowerBound[celli] || trial >= 1)
            {
                activeCells.append(celli);
                activeValues.append(projected);
            }
        }

        projectedError = returnReduce(error, maxOp<scalar>());
        if (projectedError <= tolerance)
        {
            return gMax(mag(d.primitiveField() - previous));
        }
        if (iteration == maxIterations)
        {
            break;
        }

        constrainDamage(equation, activeCells, activeValues);
        // Applying the active bounds can already satisfy the reduced system.
        const scalarField constrainedResidual(damageResidual(equation));
        if (gMax(mag(constrainedResidual/diagonal)) > tolerance)
        {
            equation.solve();
        }

        forAll(d, celli)
        {
            d[celli] = min(max(d[celli], lowerBound[celli]), scalar(1));
        }
        d.correctBoundaryConditions();
    }

    FatalErrorInFunction
        << "The AT1 active set did not converge at t = "
        << d.time().timeName() << " s after " << maxIterations
        << " iterations. Maximum projected residual: " << projectedError
        << ", tolerance: " << tolerance << '.' << exit(FatalError);
    return 0;
}

} // End anonymous namespace


int main(int argc, char *argv[])
{
    argList::addNote("Thermal cracking of a free ice solid with AT1 fracture.");
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"
    #include "createFields.H"

    const dictionary& controls = mesh.solutionDict().subDict("iceCracking");
    const label nCorrectors = controls.get<label>("nCorrectors");
    const scalar displacementTolerance =
        controls.get<scalar>("displacementTolerance");
    const scalar damageTolerance = controls.get<scalar>("damageTolerance");
    const scalar damageRelaxationMax =
        controls.getOrDefault<scalar>("damageRelaxationMax", 1);
    const bool accelerateDamage = damageRelaxationMax > 1;

    while (runTime.loop())
    {
        Info<< "Time = " << runTime.timeName() << nl << endl;

        // Evaluate time-dependent patch temperatures at the new time level.
        T.correctBoundaryConditions();
        solve(rho*Cp*fvm::ddt(T) - fvm::laplacian(kappa, T));
        const scalar hotFace = gMax(T.boundaryField()[heatedPatch]);
        scalar maxTemperature = max(T.primitiveField());
        for (const auto& patchTemperature : T.boundaryField())
        {
            maxTemperature = max(maxTemperature, max(patchTemperature));
        }
        reduce(maxTemperature, maxOp<scalar>());

        if (maxTemperature >= gcZeroTemperature)
        {
            FatalErrorInFunction
                << "Maximum temperature " << maxTemperature
                << " K reached the first zero of Gc at " << gcZeroTemperature
                << " K or higher. Keep prescribed wall temperatures below "
                << "stopTemperature and resolve the cutoff with deltaT."
                << exit(FatalError);
        }

        thermalStrain = alpha*(T - TRef);
        Gc = GcScale*sqr(GcA + GcB*log(mag(T - Tm)/temperatureUnit));

        const scalarField lowerBound(d.primitiveField());
        label corrector = 0;
        scalar displacementChange = GREAT;
        scalar damageChange = GREAT;
        scalar relaxation = 1;
        vectorField previousCorrection;
        scalar damageRelaxation = 1;
        scalarField previousDamageCorrection;

        for (; corrector < nCorrectors; ++corrector)
        {
            const vectorField correction(solveDisplacement
            (
                D, thermalStrain, d, rho, lambda, mu, residualStiffness
            ));
            displacementChange = gMax(mag(correction));

            if (displacementChange > displacementTolerance)
            {
                // Aitken relaxation accelerates the segregated elastic solve.
                if (!previousCorrection.empty())
                {
                    const vectorField change(correction - previousCorrection);
                    const scalar denominator = gSum(magSqr(change));
                    if (denominator > VSMALL)
                    {
                        relaxation = min
                        (
                            max
                            (
                                -relaxation*gSum(previousCorrection & change)
                               /denominator,
                                scalar(0.5)
                            ),
                            scalar(3)
                        );
                    }
                }
                D.primitiveFieldRef() += (relaxation - 1)*correction;
                D.correctBoundaryConditions();
                previousCorrection = correction;
                continue;
            }

            const volTensorField gradD(fvc::grad(D));
            forAll(psiPlus, celli)
            {
                psiPlus[celli] = tensileEnergy
                (
                    elasticStrain(gradD[celli], thermalStrain[celli]),
                    lambda.value(), mu.value()
                );
            }
            scalarField previousDamage;
            if (accelerateDamage)
            {
                previousDamage = d.primitiveField();
            }
            damageChange = solveDamage
            (
                d, Gc, psiPlus, lowerBound, ell, residualStiffness,
                damageTolerance
            );

            if (damageChange <= damageTolerance)
            {
                break;
            }

            if (accelerateDamage)
            {
                // Apply Aitken acceleration after testing the unrelaxed update.
                const scalarField damageCorrection
                (
                    d.primitiveField() - previousDamage
                );
                if (!previousDamageCorrection.empty())
                {
                    const scalarField change
                    (
                        damageCorrection - previousDamageCorrection
                    );
                    const scalar denominator = gSum(magSqr(change));
                    if (denominator > VSMALL)
                    {
                        damageRelaxation = min
                        (
                            max
                            (
                                -damageRelaxation
                               *gSum(previousDamageCorrection*change)/denominator,
                                scalar(0.5)
                            ),
                            damageRelaxationMax
                        );
                    }
                }
                forAll(d, celli)
                {
                    d[celli] = min
                    (
                        max
                        (
                            previousDamage[celli]
                          + damageRelaxation*damageCorrection[celli],
                            lowerBound[celli]
                        ),
                        scalar(1)
                    );
                }
                d.correctBoundaryConditions();
                previousDamageCorrection = damageCorrection;
            }

            previousCorrection.clear();
            relaxation = 1;
        }

        if (corrector == nCorrectors)
        {
            FatalErrorInFunction
                << "Staggered iterations did not converge at t = "
                << runTime.timeName() << " s: displacement change "
                << displacementChange << " m, damage change " << damageChange
                << exit(FatalError);
        }

        const volTensorField gradD(fvc::grad(D));
        evaluateField
        (
            sigma,
            [&](const label i, const label patchi)
            {
                return elasticStress
                (
                    elasticStrain
                    (
                        fieldValue(gradD, i, patchi),
                        fieldValue(thermalStrain, i, patchi)
                    ),
                    fieldValue(d, i, patchi),
                    lambda.value(), mu.value(), residualStiffness
                );
            }
        );
        forAll(sigma1, celli)
        {
            sigma1[celli] = eigenValues(sigma[celli]).z();
        }
        sigma1.correctBoundaryConditions();

        const scalar meanTemperature = gSum(T.primitiveField()*mesh.V())
            /gSum(mesh.V());
        Info<< "Correctors: " << corrector + 1 << nl
            << "T_hot [K] = " << hotFace
            << ", T_mean [K] = " << meanTemperature
            << ", T_max [K] = " << maxTemperature << nl
            << "Gc_min [J/m2] = " << gMin(Gc.primitiveField())
            << ", sigma1_max [Pa] = " << gMax(sigma1.primitiveField())
            << ", d_max = " << gMax(d.primitiveField()) << nl << endl;

        if (maxTemperature >= stopTemperature.value())
        {
            Info<< "Reached the solid-model temperature cutoff."
                << nl << endl;
            runTime.writeNow();
            break;
        }

        runTime.write();
        runTime.printExecutionTime(Info);
    }

    Info<< "End" << endl;
    return 0;
}
