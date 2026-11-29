#include "reference_model.hh"

#include <gemmi/cif.hpp>
#include <gemmi/it92.hpp>
#include <gemmi/mmcif.hpp>
#include <gemmi/modify.hpp>
#include <gemmi/pdb.hpp>
#include <gemmi/sfcalc.hpp>
#include <gemmi/symmetry.hpp>

#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include <stdexcept>

#include "portable_random.hh"

namespace mxi {

namespace {

bool ends_with(const std::string &s, const std::string &tail) {
  return s.size() >= tail.size() &&
         s.compare(s.size() - tail.size(), tail.size(), tail) == 0;
}

gemmi::Structure read_model(const std::string &path) {
  if (ends_with(path, ".cif") || ends_with(path, ".mmcif"))
    return gemmi::make_structure(gemmi::cif::read_file(path));
  return gemmi::read_pdb_file(path);
}

// "h,k,l" for a rotation of the indices: each new index in terms of the old.
std::string describe_indices(const Rotation &r) {
  const char axis[3] = {'h', 'k', 'l'};
  std::string out;
  for (std::size_t j = 0; j < 3; ++j) {
    std::string term;
    for (std::size_t i = 0; i < 3; ++i) {
      const std::int32_t c = r[i * 3 + j];
      if (c == 0)
        continue;
      if (c < 0)
        term += '-';
      else if (!term.empty())
        term += '+';
      if (std::abs(c) != 1)
        term += std::to_string(std::abs(c));
      term += axis[i];
    }
    out += (j ? "," : "") + (term.empty() ? std::string("0") : term);
  }
  return out;
}

// Fewer non-zero entries, then fewer negative ones.
bool simpler(const Rotation &a, const Rotation &b) {
  const auto count = [](const Rotation &r, bool negative) {
    int n = 0;
    for (std::int32_t v : r)
      n += negative ? (v < 0) : (v != 0);
    return n;
  };
  if (count(a, false) != count(b, false))
    return count(a, false) < count(b, false);
  return count(a, true) < count(b, true);
}

// Each value over the mean of its shell: ten shells of equal count in 1/d^2.
std::vector<double> per_shell(const std::vector<double> &v,
                              const std::vector<double> &d) {
  std::vector<std::size_t> order(v.size());
  std::iota(order.begin(), order.end(), std::size_t{0});
  std::sort(order.begin(), order.end(),
            [&](std::size_t a, std::size_t b) { return d[a] > d[b]; });
  std::vector<double> out(v.size(), 0.0);
  const std::size_t shells = 10, n = v.size();
  for (std::size_t s = 0; s < shells; ++s) {
    const std::size_t lo = n * s / shells, hi = n * (s + 1) / shells;
    double mean = 0.0;
    for (std::size_t k = lo; k < hi; ++k)
      mean += v[order[k]];
    mean = hi > lo ? mean / static_cast<double>(hi - lo) : 1.0;
    for (std::size_t k = lo; k < hi; ++k)
      out[order[k]] = mean != 0.0 ? v[order[k]] / mean : 0.0;
  }
  return out;
}

double pearson(const std::vector<double> &a, const std::vector<double> &b) {
  const double n = static_cast<double>(a.size());
  double ma = 0, mb = 0;
  for (std::size_t k = 0; k < a.size(); ++k) {
    ma += a[k] / n;
    mb += b[k] / n;
  }
  double sab = 0, saa = 0, sbb = 0;
  for (std::size_t k = 0; k < a.size(); ++k) {
    sab += (a[k] - ma) * (b[k] - mb);
    saa += (a[k] - ma) * (a[k] - ma);
    sbb += (b[k] - mb) * (b[k] - mb);
  }
  return saa > 0 && sbb > 0 ? sab / std::sqrt(saa * sbb) : 0.0;
}

} // namespace

std::string point_group_of(const std::string &space_group) {
  const gemmi::SpaceGroup *sg = gemmi::find_spacegroup_by_name(space_group);
  if (!sg)
    throw std::runtime_error("space group '" + space_group + "' not known");
  return sg->point_group_hm();
}

ChangeOfBasis change_of_basis(const Rotation &rotation) {
  // ChangeOfBasis::apply and apply(Rotation, Miller) share one convention,
  // h'_j = sum_i m[3i + j] h_i: the same nine numbers reindex alike
  // (tests/test_reference_model.cc checks it end to end).
  ChangeOfBasis cb;
  for (std::size_t k = 0; k < 9; ++k)
    cb.M.m[k] = static_cast<double>(rotation[k]);
  return cb;
}

ReferenceResult compare_with_reference(
    const std::string &path, const UnitCell &data_cell,
    const std::string &data_group, const std::vector<Miller> &hkl,
    const std::vector<double> &intensity, const std::vector<double> &d,
    double d_min, double d_max, std::size_t sample) {
  gemmi::Structure st = read_model(path);
  if (st.models.empty())
    throw std::runtime_error("the reference " + path + " has no model");
  gemmi::remove_hydrogens(st);
  ReferenceResult out;
  out.space_group = st.spacegroup_hm;
  const gemmi::SpaceGroup *msg = st.find_spacegroup();
  if (!msg)
    throw std::runtime_error("the reference " + path +
                             " has no space group gemmi knows: '" +
                             st.spacegroup_hm + "'");
  out.space_group = msg->hm;
  out.point_group = msg->point_group_hm();
  out.cell = UnitCell{st.cell.a,     st.cell.b,    st.cell.c,
                      st.cell.alpha, st.cell.beta, st.cell.gamma};
  for (const gemmi::Chain &c : st.models[0].chains)
    for (const gemmi::Residue &r : c.residues)
      out.atoms += r.atoms.size();
  const double edges = std::max({std::fabs(out.cell.a / data_cell.a - 1.0),
                                 std::fabs(out.cell.b / data_cell.b - 1.0),
                                 std::fabs(out.cell.c / data_cell.c - 1.0)});
  const double angles = std::max({std::fabs(out.cell.alpha - data_cell.alpha),
                                  std::fabs(out.cell.beta - data_cell.beta),
                                  std::fabs(out.cell.gamma - data_cell.gamma)});
  if (edges > 0.03 || angles > 2.0) {
    char why[320];
    std::snprintf(why, sizeof why,
                  "the reference's cell (%.3f %.3f %.3f A, %.2f %.2f %.2f "
                  "deg) is not the data's in this setting (%.3f %.3f %.3f A, "
                  "%.2f %.2f %.2f deg)",
                  out.cell.a, out.cell.b, out.cell.c, out.cell.alpha,
                  out.cell.beta, out.cell.gamma, data_cell.a, data_cell.b,
                  data_cell.c, data_cell.alpha, data_cell.beta,
                  data_cell.gamma);
    throw std::runtime_error(why);
  }

  // The reflections to compare: d_max to d_min (not finer than the data's),
  // a sample of them, drawn the same on every platform.
  const double finest = std::max(d_min, *std::min_element(d.begin(), d.end()));
  std::vector<std::size_t> rows;
  for (std::size_t k = 0; k < hkl.size(); ++k)
    if (d[k] <= d_max && d[k] >= finest)
      rows.push_back(k);
  if (rows.size() < 100)
    throw std::runtime_error(
        "too few reflections between " + std::to_string(d_max) + " A and " +
        std::to_string(finest) + " A to compare with the reference");
  std::mt19937 rng(20261127);
  portable_shuffle(rows.begin(), rows.end(), rng);
  if (rows.size() > sample)
    rows.resize(sample);
  out.reflections = rows.size();
  out.d_max = 0.0;
  out.d_min = 1e9;
  std::vector<double> dd, ii;
  for (std::size_t k : rows) {
    dd.push_back(d[k]);
    ii.push_back(intensity[k]);
    out.d_max = std::max(out.d_max, d[k]);
    out.d_min = std::min(out.d_min, d[k]);
  }
  const std::vector<double> data = per_shell(ii, dd);

  // The candidates: the lattice's rotations, one of each class the data's
  // group (with Friedel's law) leaves indistinguishable -- told apart by
  // where they take a few general indices in its asymmetric unit.
  const gemmi::SpaceGroup *dsg = gemmi::find_spacegroup_by_name(data_group);
  if (!dsg)
    throw std::runtime_error("space group '" + data_group + "' not known");
  const gemmi::GroupOps ops = dsg->operations();
  const gemmi::ReciprocalAsu asu(dsg);
  const std::vector<Miller> probes = {{1, 2, 3}, {3, 1, 7}, {5, 2, 11}};
  std::vector<Rotation> lattice = lattice_symmetry(data_cell, 3.0);
  const Rotation identity{1, 0, 0, 0, 1, 0, 0, 0, 1};
  lattice.insert(lattice.begin(), identity); // first, so it represents its own
  std::map<std::vector<std::int32_t>, std::size_t> seen;
  std::vector<Rotation> candidates;
  for (const Rotation &r : lattice) {
    std::vector<std::int32_t> key;
    for (const Miller &p : probes) {
      const Miller m = apply(r, p);
      const auto a = asu.to_asu(gemmi::Op::Miller{m[0], m[1], m[2]}, ops).first;
      key.insert(key.end(), {a[0], a[1], a[2]});
    }
    // Each class by its simplest member -- fewest terms, then fewest signs:
    // k,h,-l rather than -h-k,k,-l, which index the data alike.
    const auto [at, fresh] = seen.emplace(key, candidates.size());
    if (fresh)
      candidates.push_back(r);
    else if (simpler(r, candidates[at->second]))
      candidates[at->second] = r;
  }

  gemmi::StructureFactorCalculator<gemmi::IT92<double>> calc(st.cell);
  for (const Rotation &r : candidates) {
    std::vector<double> fc2;
    fc2.reserve(rows.size());
    for (std::size_t k : rows) {
      const Miller m = apply(r, hkl[k]);
      fc2.push_back(std::norm(
          calc.calculate_sf_from_model(st.models[0], {m[0], m[1], m[2]})));
    }
    ReferenceIndexing x;
    x.rotation = r;
    x.text = describe_indices(r);
    x.cc = pearson(data, per_shell(fc2, dd));
    out.indexings.push_back(x);
  }
  std::stable_sort(out.indexings.begin(), out.indexings.end(),
                   [](const ReferenceIndexing &a, const ReferenceIndexing &b) {
                     return a.cc > b.cc;
                   });
  return out;
}

double reference_margin_sigmas(const ReferenceResult &r) {
  if (r.indexings.size() < 2 || r.reflections == 0)
    return 0.0;
  return (r.indexings[0].cc - r.indexings[1].cc) /
         std::sqrt(2.0 / static_cast<double>(r.reflections));
}

} // namespace mxi
