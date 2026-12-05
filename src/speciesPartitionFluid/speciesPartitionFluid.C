/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | multiSpeciesRegionFoam
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2026
     \\/     M anipulation  |
\*---------------------------------------------------------------------------*/

#include "speciesPartitionFluid.H"
#include "fvm.H"
#include "fvc.H"
#include "reverseLinear.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace solvers
{
    defineTypeNameAndDebug(speciesPartitionFluid, 0);
    addToRunTimeSelectionTable(solver, speciesPartitionFluid, fvMesh);
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::solvers::speciesPartitionFluid::speciesPartitionFluid(fvMesh& mesh)
:
    incompressibleFluid(mesh),
    names_
    (
        IOdictionary
        (
            IOobject
            (
                "speciesPartitionProperties",
                runTime.constant(),
                mesh,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            )
        ).lookup<wordList>("species")
    ),
    g_(names_.size()),
    invK_(names_.size()),
    GammaF_(names_.size())
{
    forAll(names_, i)
    {
        const word& n = names_[i];

        g_.set
        (
            i,
            new volScalarField
            (
                IOobject
                (
                    n,
                    runTime.name(),
                    mesh,
                    IOobject::MUST_READ,
                    IOobject::AUTO_WRITE
                ),
                mesh
            )
        );

        const volScalarField K
        (
            IOobject
            (
                "K_" + n,
                runTime.name(),
                mesh,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            ),
            mesh
        );

        const volScalarField D
        (
            IOobject
            (
                "D_" + n,
                runTime.name(),
                mesh,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            ),
            mesh
        );

        if (min(K).value() <= 0)
        {
            FatalErrorInFunction
                << "Partition coefficient field K_" << n
                << " must be strictly positive" << exit(FatalError);
        }

        invK_.set(i, new volScalarField("invK_" + n, 1.0/K));
        // 1/Gamma_f = (d_P/d) /Gamma_P + (d_N/d) /Gamma_N  (series resistance);
        // reverseLinear weights are d_P/d for the owner value.
        const volScalarField rGamma("rGamma_" + n, K/D);
        GammaF_.set
        (
            i,
            new surfaceScalarField
            (
                "GammaF_" + n,
                1.0/reverseLinear<scalar>(mesh).interpolate(rGamma)
            )
        );

        Info<< "speciesPartitionFluid: species " << n
            << "  K range [" << min(K).value() << ", " << max(K).value()
            << "]  D range [" << min(D).value() << ", " << max(D).value()
            << "]" << endl;
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::solvers::speciesPartitionFluid::~speciesPartitionFluid()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::solvers::speciesPartitionFluid::thermophysicalPredictor()
{
    forAll(g_, i)
    {
        volScalarField& g = g_[i];
        const volScalarField& invK = invK_[i];

        // Phase-scaled volumetric flux: phi/K is exact on every face that
        // carries flow (K is uniform within each phase; interfaces carry no
        // convective flux).
        const surfaceScalarField phiK("phiK", phi*fvc::interpolate(invK));

        while (pimple.correctNonOrthogonal())
        {
            fvScalarMatrix gEqn
            (
                fvm::ddt(invK, g)
              + fvm::div(phiK, g)
              - fvm::laplacian(GammaF_[i], g)
            );

            gEqn.relax();
            fvConstraints().constrain(gEqn);
            gEqn.solve();
            fvConstraints().constrain(g);
        }
    }
}


void Foam::solvers::speciesPartitionFluid::postSolve()
{
    incompressibleFluid::postSolve();

    if (runTime.writeTime())
    {
        forAll(g_, i)
        {
            volScalarField C("C_" + names_[i], g_[i]*invK_[i]);
            C.write();
        }
    }
}


// ************************************************************************* //
