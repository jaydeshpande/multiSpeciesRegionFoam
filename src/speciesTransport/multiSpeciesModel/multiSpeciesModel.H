/*---------------------------------------------------------------------------*\
  multiSpeciesRegionFoam

Class
    Foam::multiSpeciesModel

Description
    Owns the region's constant/speciesProperties dictionary and the list of
    transported species. Two input formats are accepted.

    Single species (original format, unchanged):
    \verbatim
        species         C_H2;
        D               { X0 [0 2 -1 0 0 0 0] 1e-9; Ea 0; }
        trappingModel   { type noTrapping; }
    \endverbatim

    Several species in one region (new):
    \verbatim
        speciesList     (C_EtOH C_IAA);
        C_EtOH
        {
            D           { X0 [0 2 -1 0 0 0 0] 9.5e-10; Ea 0; }
            // trappingModel optional, defaults to noTrapping
        }
        C_IAA
        {
            D           { X0 [0 2 -1 0 0 0 0] 5.1e-10; Ea 0; }
        }
    \endverbatim

    Each name is the name of the concentration field and of its diffusivity
    field D_<name>, so coupled boundary conditions work per species exactly
    as in the single-species case. Species are passive and solved one after
    another with the same velocity and temperature fields.

SourceFiles
    multiSpeciesModel.C

\*---------------------------------------------------------------------------*/

#ifndef multiSpeciesModel_H
#define multiSpeciesModel_H

#include "speciesModel.H"
#include "PtrList.H"
#include "IOdictionary.H"

namespace Foam
{

class multiSpeciesModel
{
    // Private data

        //- The region's speciesProperties dictionary
        IOdictionary properties_;

        //- Transported species
        PtrList<speciesModel> species_;


public:

    // Constructors

        multiSpeciesModel(const fvMesh& mesh, const volScalarField& T);

        multiSpeciesModel(const multiSpeciesModel&) = delete;
        void operator=(const multiSpeciesModel&) = delete;


    // Access

        label size() const { return species_.size(); }

        speciesModel& operator[](const label i) { return species_[i]; }
        const speciesModel& operator[](const label i) const
        {
            return species_[i];
        }


    // Member Functions

        //- Refresh temperature-dependent properties of every species
        void correctProperties();
};

} // End namespace Foam

#endif

// ************************************************************************* //
