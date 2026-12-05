/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | multiSpeciesRegionFoam
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2026
     \\/     M anipulation  |
-------------------------------------------------------------------------------
\*---------------------------------------------------------------------------*/

#include "speciesSolid.H"
#include "fvmDdt.H"
#include "fvmLaplacian.H"
#include "fvmDiv.H"
#include "fvc.H"
#include "volFields.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace solvers
{
    defineTypeNameAndDebug(speciesSolid, 0);
    addToRunTimeSelectionTable(solver, speciesSolid, fvMesh);
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::solvers::speciesSolid::speciesSolid(fvMesh& mesh)
:
    solid(mesh),
    species_(mesh, T_)       // T_ is the protected solidThermo temperature ref
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::solvers::speciesSolid::~speciesSolid()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::solvers::speciesSolid::thermophysicalPredictor()
{
    // --- Thermal fields (from solid base) ---
    volScalarField& e   = thermo_.he();
    const volScalarField& rho = thermo_.rho();

    // --- Species field ---

    while (pimple.correctNonOrthogonal())
    {
        // 1. Thermal energy equation (same as solid::thermophysicalPredictor)
        fvScalarMatrix eEqn
        (
            fvm::ddt(rho, e)
          + thermophysicalTransport->divq(e)
         ==
            fvModels().source(rho, e)
        );

        // Add thermal advection when velocity field is registered.
        // Uses the face mass flux rho_f * phi_vol so that fvm::div(rhoPhi,e)
        // has units [kg/s * J/kg / m³ = W/m³] matching fvm::ddt(rho,e).
        if (mesh_.foundObject<volVectorField>("U"))
        {
            const volVectorField& Utherm =
                mesh_.lookupObject<volVectorField>("U");
            eEqn += fvm::div(fvc::interpolate(rho) * fvc::flux(Utherm), e);
        }

        eEqn.relax();
        fvConstraints().constrain(eEqn);
        eEqn.solve();
        fvConstraints().constrain(e);
        thermo_.correct();

        // 2. Refresh diffusivity with the updated temperature
        species_.correctProperties();

        // 3. Species transport equation:
        //    dC/dt + div(U,C) = div(D(T)*grad(C)) - trap.sink() + source
        // The convection term is included only when a velocity field U is
        // registered on the mesh (fluid regions in the counterflow HX case).
        // Solid regions carry no U field and remain pure-diffusion.
        for (label speciesi = 0; speciesi < species_.size(); speciesi++)
        {
            speciesModel& sp = species_[speciesi];
            volScalarField& C = sp.C();

            fvScalarMatrix CEqn
            (
                fvm::ddt(C)
              - fvm::laplacian(sp.D(), C)
             ==
              - sp.trap().sink()
            );

            if (mesh_.foundObject<volVectorField>("U"))
            {
                const volVectorField& U =
                    mesh_.lookupObject<volVectorField>("U");
                CEqn += fvm::div(fvc::flux(U), C);
            }

            // Add uniform volumetric source [mol/m³/s] * V [m³] → [mol/s per cell].
            // DimensionedField<scalar,volMesh> inherits from Field<scalar>, so the
            // static_cast gives us the underlying scalarField without using the
            // private OldTimeField::field() accessor.
            CEqn.source() +=
                static_cast<const scalarField&>(mesh_.V())
                * sp.source().value();

            CEqn.relax();
            fvConstraints().constrain(CEqn);
            CEqn.solve();
            fvConstraints().constrain(C);
        }
    }

    // 4. Advance trapping ODEs once per PIMPLE outer corrector
    //    using the converged mobile concentration and temperature
    for (label speciesi = 0; speciesi < species_.size(); speciesi++)
    {
        species_[speciesi].trap().update(species_[speciesi].C(), T_);
    }
}


// ************************************************************************* //
