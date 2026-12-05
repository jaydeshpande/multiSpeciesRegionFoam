/*---------------------------------------------------------------------------*\
  multiSpeciesRegionFoam
\*---------------------------------------------------------------------------*/

#include "multiSpeciesModel.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * //

Foam::multiSpeciesModel::multiSpeciesModel
(
    const fvMesh& mesh,
    const volScalarField& T
)
:
    properties_
    (
        IOobject
        (
            "speciesProperties",
            mesh.time().constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    ),
    species_()
{
    if (properties_.found("speciesList"))
    {
        const wordList names(properties_.lookup("speciesList"));

        if (names.empty())
        {
            FatalIOErrorInFunction(properties_)
                << "speciesList is empty in region " << mesh.name()
                << exit(FatalIOError);
        }

        species_.setSize(names.size());

        forAll(names, i)
        {
            species_.set
            (
                i,
                new speciesModel
                (
                    mesh,
                    T,
                    names[i],
                    properties_.subDict(names[i])
                )
            );
        }
    }
    else
    {
        const word name(properties_.lookup("species"));

        species_.setSize(1);
        species_.set(0, new speciesModel(mesh, T, name, properties_));
    }

    Info<< "Region " << mesh.name() << ": " << species_.size()
        << " transported species" << nl << endl;
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::multiSpeciesModel::correctProperties()
{
    forAll(species_, i)
    {
        species_[i].correctProperties();
    }
}


// ************************************************************************* //
