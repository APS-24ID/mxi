// A reference structure for mxi symmetry: which of the lattice's indexings
// matches the model's |F_calc|^2 (Graeme, 27 November) -- for cases with an
// indexing ambiguity, several crystals or structures aligned from the outset.
#pragma once

#include <cstddef>
#include <string>
#include <vector>

#include "geometry.hh"
#include "symmetry.hh"

namespace mxi {

//: One indexing: a rotation of the Miller indices, h -> apply(rotation, h),
//: and how well the data so indexed agree with the model.
struct ReferenceIndexing {
  Rotation rotation{};
  std::string text; //: "h,k,l", "k,h,-l"
  double cc = 0.0;  //: intensities against |F_calc|^2, each per shell
};

struct ReferenceResult {
  std::string space_group; //: the model's, Hermann-Mauguin
  std::string point_group; //: the model's
  UnitCell cell{};         //: the model's
  std::size_t atoms = 0;
  std::size_t reflections = 0; //: compared
  double d_max = 0.0, d_min = 0.0;
  //: Every distinct indexing -- the lattice's rotations, two taken as one
  //: where the data's space group (with Friedel's law) cannot tell them
  //: apart -- the best first. The identity among them.
  std::vector<ReferenceIndexing> indexings;
};

//: Reads the model (PDB, or mmCIF if the name ends .cif or .mmcif), checks its
//: cell is the data's (edges within 3 per cent, angles within 2 degrees --
//: else throws), and correlates the merged intensities, under each of the
//: lattice's indexings, with the model's |F_calc|^2 -- IT92 form factors, by
//: direct summation -- over up to `sample` reflections between 20 A and
//: `d_min` (not finer than the data's), each set normalised by its mean in
//: ten shells of equal count.
ReferenceResult compare_with_reference(
    const std::string &path, const UnitCell &data_cell,
    const std::string &data_group, const std::vector<Miller> &hkl,
    const std::vector<double> &intensity, const std::vector<double> &d,
    double d_min = 2.5, std::size_t sample = 4000);

//: The point group of a space group named in Hermann-Mauguin, as gemmi
//: gives it ("6", "4/mmm" and the like).
std::string point_group_of(const std::string &space_group);

//: The change of basis that reindexes as `rotation` maps Miller indices.
ChangeOfBasis change_of_basis(const Rotation &rotation);

} // namespace mxi
