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
//: direct summation -- over up to `sample` reflections from `d_max` to `d_min`
//: (not finer than the data's), each set normalised by its mean in ten shells
//: of equal count. The intensities are best given normalised already for
//: their anisotropy, as mxi symmetry's normalise does (laue.hh): the model's
//: |F_calc|^2 has none, and the shells remove only what is isotropic. 10 to
//: 3 A by default: finer, the cell's differences and the B factors decide the
//: agreement, coarser the bulk solvent the model lacks (Graeme's twenty A71
//: crystals against 9FGO, 28 November: CC 0.28 to 0.75 with c and B, the
//: indexing decided alike).
ReferenceResult compare_with_reference(
    const std::string &path, const UnitCell &data_cell,
    const std::string &data_group, const std::vector<Miller> &hkl,
    const std::vector<double> &intensity, const std::vector<double> &d,
    double d_min = 3.0, double d_max = 10.0, std::size_t sample = 4000);

//: How many standard errors the best indexing's CC exceeds the next one's
//: by: the difference over sqrt(2 / n), n the reflections compared --
//: conservative, the two CCs treated as independent. Zero for one indexing.
double reference_margin_sigmas(const ReferenceResult &r);

//: The point group of a space group named in Hermann-Mauguin, as gemmi
//: gives it ("6", "4/mmm" and the like).
std::string point_group_of(const std::string &space_group);

//: The change of basis that reindexes as `rotation` maps Miller indices.
ChangeOfBasis change_of_basis(const Rotation &rotation);

} // namespace mxi
