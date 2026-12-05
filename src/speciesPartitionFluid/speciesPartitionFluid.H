/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | multiSpeciesRegionFoam
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2026
     \\/     M anipulation  |
-------------------------------------------------------------------------------
Class
    Foam::solvers::speciesPartitionFluid

Description
    Monolithic (single-region) conjugate transport of dilute volatile species
    through liquid | gas-filled porous membrane | liquid systems, e.g. hollow-
    fibre osmotic distillation or membrane contactors.

    Each species is solved for its gas-equivalent concentration g, which is
    continuous across every phase boundary at local equilibrium:

        liquid:   C = g / K      (K = dimensionless Henry partition C_gas/C_liq)
        membrane: C = g          (K = 1 in the gas-filled pores)

    so that, with spatially varying fields K(x) and D(x),

        d(g/K)/dt + div(phi g/K) - div((D/K) grad g) = 0

    is a single scalar equation over all phases. Henry equilibrium and flux
    continuity at the interfaces are satisfied implicitly by the discretisation
    (face D/K is the distance-weighted harmonic mean, i.e. the exact series
    resistance of the two half cells), so no partitioned inter-region iteration is required.
    This removes the slow convergence of explicitly coupled mixed boundary
    conditions when the interface resistances on both sides are comparable.

    Inherits incompressibleFluid; with PIMPLE { flow no; } a prescribed,
    divergence-free velocity field is used (fully developed flow).

    Input
        constant/speciesPartitionProperties:  species (a b c);
        0/<name>     gas-equivalent concentration g   [mol/m3]
        0/K_<name>   partition coefficient field K     [-]
        0/D_<name>   diffusivity field D               [m2/s]
    Output
        <name> (g) and C_<name> = g/K (phase concentration) at write times.

SourceFiles
    speciesPartitionFluid.C

\*---------------------------------------------------------------------------*/

#ifndef speciesPartitionFluid_H
#define speciesPartitionFluid_H

#include "incompressibleFluid.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace solvers
{

class speciesPartitionFluid
:
    public incompressibleFluid
{
    // Private Data

        //- Species names
        wordList names_;

        //- Gas-equivalent concentrations
        PtrList<volScalarField> g_;

        //- 1/K fields
        PtrList<volScalarField> invK_;

        //- Face D/K: series (harmonic, distance-weighted) resistance of the
        //  two half cells, exact across phase boundaries
        PtrList<surfaceScalarField> GammaF_;


public:

    //- Runtime type information
    TypeName("speciesPartitionFluid");


    // Constructors

        //- Construct from region mesh
        speciesPartitionFluid(fvMesh& mesh);

        //- Disallow default bitwise copy construction
        speciesPartitionFluid(const speciesPartitionFluid&) = delete;


    //- Destructor
    virtual ~speciesPartitionFluid();


    // Member Functions

        //- Solve the species equations
        virtual void thermophysicalPredictor();

        //- Write phase concentrations at write times
        virtual void postSolve();


    // Member Operators

        //- Disallow default bitwise assignment
        void operator=(const speciesPartitionFluid&) = delete;
};


} // End namespace solvers
} // End namespace Foam

#endif

// ************************************************************************* //
