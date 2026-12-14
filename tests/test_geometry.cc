// Geometry and prediction, tested against closed forms and against each other.
//
// The strongest test here is the round trip: predict a reflection from a known
// crystal, take the predicted detector position and scan angle, map it back
// into reciprocal space through the same geometry, and require that it lands
// on A h to within a tiny tolerance. That exercises the whole forward and
// reverse chain -- panel intersection, Ewald solution, goniometer rotation,
// scan angle -- and any sign error in one of them that is not exactly
// cancelled by a matching error in its inverse shows up immediately.
//
// What it cannot catch is a sign error that IS exactly cancelled, which is
// what a wrong convention shared between the forward and reverse maps looks
// like. Only a real .expt can catch that. See docs/conventions.md.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <string>
#include <tuple>
#include <vector>

#include "../src/geometry.hh"
#include "../src/linalg.hh"
#include "../src/predict.hh"
#include "check.hh"

namespace mxi {

namespace {

constexpr double kPi = 3.14159265358979323846;

// Insulin-like: cubic, a = 78 A, on a 4148 x 4362 detector at 200 mm.
Experiment insulin(double cell = 78.0) {
  Experiment e;
  e.beam.direction = {0.0, 0.0, 1.0};
  e.beam.wavelength = 0.9537;

  Panel p;
  p.name = "panel0";
  p.fast = {1.0, 0.0, 0.0};
  p.slow = {0.0, -1.0, 0.0};
  p.pixel_size[0] = p.pixel_size[1] = 0.075;
  p.image_size[0] = 4148;
  p.image_size[1] = 4362;
  // Beam centre near the middle of the panel, and the panel at NEGATIVE z.
  // dxtbx stores the beam direction pointing back towards the source, so with
  // direction +z the beam propagates towards -z and the detector must be
  // there. The first version of this fixture put the panel at +z, which was
  // consistent only with the wrong sign of s0 and so predicted nothing once
  // the sign was corrected. A geometry fixture that cannot diffract is a
  // silent test, not a failing one -- hence the count assertions below.
  p.origin = {-0.075 * 2074.0, 0.075 * 2181.0, -200.0};
  e.detector.panels.push_back(p);

  e.goniometer.axis = {1.0, 0.0, 0.0};
  e.scan.first_image = 1;
  e.scan.last_image = 600;
  e.scan.osc_start = 0.0;
  e.scan.osc_width = 0.1;

  e.crystal = Crystal::from_real_space({cell, 0.0, 0.0}, {0.0, cell, 0.0},
                                       {0.0, 0.0, cell});
  return e;
}

// A crystal in a general orientation, so that nothing is accidentally
// diagonal. A cubic cell aligned with the axes will pass an inverse-transpose
// bug; this will not.
Crystal tilted_crystal(double cell = 78.0) {
  const Mat3 r = rotation({0.3, -0.5, 0.81}, 0.7);
  return Crystal::from_real_space(r * Vec3{cell, 0.0, 0.0},
                                  r * Vec3{0.0, cell, 0.0},
                                  r * Vec3{0.0, 0.0, cell});
}

} // namespace

// --------------------------------------------------------------------------
// linear algebra
// --------------------------------------------------------------------------

TEST(mat3_inverse_round_trips) {
  const Mat3 m{1.0, 2.0, 3.0, 0.0, 1.0, 4.0, 5.0, 6.0, 0.0};
  const Mat3 p = m * m.inverse();
  for (std::size_t i = 0; i < 3; ++i) {
    for (std::size_t j = 0; j < 3; ++j) {
      check::close(p(i, j), i == j ? 1.0 : 0.0, 1e-12, "m * m^-1");
    }
  }
}

TEST(mat3_inverse_flags_a_singular_matrix) {
  const Mat3 singular{1, 2, 3, 2, 4, 6, 7, 8, 9};
  bool ok = true;
  singular.inverse(&ok);
  check::is_true(!ok, "singular matrix must be reported, not inverted");
}

TEST(rotation_is_orthogonal_and_has_the_right_angle) {
  const Vec3 axis{0.2, 0.9, -0.3};
  for (double angle : {0.0, 0.1, 1.0, 2.5, kPi - 1e-6}) {
    const Mat3 r = rotation(axis, angle);
    check::close(r.determinant(), 1.0, 1e-12, "det of a rotation");
    check::close(rotation_angle(r), angle, 1e-9, "recovered rotation angle");
    // Its own transpose must be its inverse.
    const Mat3 p = r * r.transpose();
    check::close(p(0, 0) + p(1, 1) + p(2, 2), 3.0, 1e-12, "R R^T = I");
  }
}

TEST(rotation_leaves_its_axis_alone) {
  const Vec3 axis = Vec3{1.0, 2.0, -3.0}.normalized();
  const Vec3 turned = rotation(axis, 1.234) * axis;
  check::close((turned - axis).norm(), 0.0, 1e-12, "axis is fixed");
}

TEST(rotation_is_right_handed) {
  // A quarter turn about z must take x to y, not to -y. This is the test that
  // fails if the sign convention in Rodrigues' formula is flipped, and every
  // downstream angle would then be negated.
  const Vec3 turned =
      rotation({0.0, 0.0, 1.0}, kPi / 2.0) * Vec3{1.0, 0.0, 0.0};
  check::close(turned.x, 0.0, 1e-12, "x component");
  check::close(turned.y, 1.0, 1e-12, "y component");
}

TEST(spd_solver_recovers_a_known_solution) {
  // A = L L^T for a known L, so the system is positive definite by
  // construction and the answer is exact rather than fitted.
  double a[9] = {4, 2, 1, 2, 5, 3, 1, 3, 6};
  const double x[3] = {1.0, -2.0, 3.0};
  double b[3] = {a[0] * x[0] + a[1] * x[1] + a[2] * x[2],
                 a[3] * x[0] + a[4] * x[1] + a[5] * x[2],
                 a[6] * x[0] + a[7] * x[1] + a[8] * x[2]};
  check::is_true(solve_spd(a, b, 3), "factorisation should succeed");
  for (std::int32_t i = 0; i < 3; ++i)
    check::close(b[i], x[i], 1e-12, "solution");
}

TEST(spd_solver_refuses_an_indefinite_matrix) {
  double a[4] = {1, 2, 2, 1}; // eigenvalues 3 and -1
  double b[2] = {1, 1};
  check::is_true(!solve_spd(a, b, 2), "indefinite matrix must be refused");
}

// --------------------------------------------------------------------------
// crystal
// --------------------------------------------------------------------------

TEST(setting_matrix_is_the_inverse_not_the_inverse_transpose) {
  // A triclinic cell, where the two differ. On a cubic cell both are diagonal
  // and the wrong one passes, which is why this cell is deliberately nasty.
  const Crystal c = Crystal::from_real_space({10.0, 0.0, 0.0}, {3.0, 20.0, 0.0},
                                             {1.0, 2.0, 30.0});
  const Mat3 real =
      Mat3::from_rows({10.0, 0.0, 0.0}, {3.0, 20.0, 0.0}, {1.0, 2.0, 30.0});
  const Mat3 p = real * c.A;
  for (std::size_t i = 0; i < 3; ++i) {
    for (std::size_t j = 0; j < 3; ++j) {
      check::close(p(i, j), i == j ? 1.0 : 0.0, 1e-12, "real . A = I");
    }
  }
}

TEST(cell_parameters_come_back_from_the_setting_matrix) {
  const Crystal c = Crystal::from_real_space({10.0, 0.0, 0.0}, {3.0, 20.0, 0.0},
                                             {1.0, 2.0, 30.0});
  const UnitCell u = c.cell();
  check::close(u.a, 10.0, 1e-10, "a");
  check::close(u.b, std::sqrt(9.0 + 400.0), 1e-10, "b");
  check::close(u.c, std::sqrt(1.0 + 4.0 + 900.0), 1e-10, "c");
  // Volume from the parameters must match the determinant of the real matrix.
  check::close(u.volume(), std::abs(c.A.inverse().determinant()), 1e-6,
               "volume");
}

TEST(cell_survives_a_general_rotation) {
  const UnitCell u = tilted_crystal().cell();
  check::close(u.a, 78.0, 1e-10, "a");
  check::close(u.alpha, 90.0, 1e-10, "alpha");
  check::close(u.gamma, 90.0, 1e-10, "gamma");
}

TEST(d_spacing_of_a_known_reflection) {
  const Crystal c = Crystal::from_real_space({78.0, 0.0, 0.0}, {0.0, 78.0, 0.0},
                                             {0.0, 0.0, 78.0});
  check::close(c.d_spacing(1, 0, 0), 78.0, 1e-10, "d(100)");
  check::close(c.d_spacing(2, 0, 0), 39.0, 1e-10, "d(200)");
  check::close(c.d_spacing(1, 1, 0), 78.0 / std::sqrt(2.0), 1e-10, "d(110)");
}

// --------------------------------------------------------------------------
// detector
// --------------------------------------------------------------------------

TEST(panel_lab_coordinate_and_intersection_are_inverses) {
  const Experiment e = insulin();
  const Panel &p = e.detector[0];
  for (double x : {0.0, 1.5, 2074.0, 4147.0}) {
    for (double y : {0.0, 900.25, 2181.0, 4361.0}) {
      const Vec3 lab = p.lab_coord_px(x, y);
      const auto back = p.intersect(lab.normalized() / e.beam.wavelength);
      check::is_true(back.has_value(), "ray from a panel point must hit it");
      check::close(back->first, x, 1e-9, "fast");
      check::close(back->second, y, 1e-9, "slow");
    }
  }
}

TEST(panel_accepts_a_ray_on_its_exact_corner) {
  // Solved in millimetres and divided back into pixels, the exact corner comes
  // out at -4e-13 rather than zero. Rejecting it loses reflections predicted on
  // an edge, and on a tiled detector loses rays that strike a seam.
  const Experiment e = insulin();
  const Panel &p = e.detector[0];
  const auto corner = p.intersect(p.lab_coord_px(0.0, 0.0).normalized());
  check::is_true(corner.has_value(), "the exact corner must be on the panel");
  check::close(corner->first, 0.0, 1e-9, "fast at the corner");
  check::close(corner->second, 0.0, 1e-9, "slow at the corner");
}

TEST(panel_rejects_rays_that_miss_or_go_backwards) {
  const Experiment e = insulin();
  const Panel &p = e.detector[0];
  // Straight back towards the source, away from the panel.
  check::is_true(!p.intersect(Vec3{0.0, 0.0, 1.0}).has_value(),
                 "backward ray must not hit");
  // Just past the far edge, which must still be rejected: the tolerance is a
  // nanopixel, not a licence to widen the panel.
  check::is_true(
      !p.intersect(p.lab_coord_mm(4148.5 * 0.075, 100.0 * 0.075).normalized())
           .has_value(),
      "a ray past the last pixel must not hit");
  // A ray that would hit the plane far outside the panel bounds.
  const Vec3 far = p.lab_coord_mm(-500.0 * 0.075, -500.0 * 0.075);
  check::is_true(!p.intersect(far.normalized()).has_value(),
                 "ray outside the panel must not hit");
  // Parallel to the panel.
  check::is_true(!p.intersect(p.fast).has_value(), "parallel ray must not hit");
}

// --------------------------------------------------------------------------
// scan
// --------------------------------------------------------------------------

TEST(scan_angle_and_z_are_inverses) {
  Scan s;
  s.first_image = 1;
  s.last_image = 600;
  s.osc_start = 12.5;
  s.osc_width = 0.1;
  for (double z : {0.0, 0.5, 1.0, 300.0, 599.99}) {
    check::close(s.z_from_phi(s.phi_from_z(z)), z, 1e-9, "z round trip");
  }
  check::close(Scan::degrees(s.phi_from_z(0.0)), 12.5, 1e-12, "start angle");
  check::close(Scan::degrees(s.phi_from_z(600.0)), 72.5, 1e-12, "end angle");
}

TEST(scan_z_offset_is_visible_not_hidden) {
  // The known DIALS wrinkle: z is anchored to image number one, so a scan
  // starting at image 0 is out by one image unless z_offset says otherwise.
  // The point of this test is that the choice is a parameter and not a
  // silently baked-in constant.
  Scan s;
  s.first_image = 0;
  s.osc_start = 0.0;
  s.osc_width = 0.1;
  check::close(Scan::degrees(s.phi_from_z(10.0)), 1.0, 1e-12, "DIALS default");
  s.z_offset = -1.0;
  check::close(Scan::degrees(s.phi_from_z(10.0)), 1.1, 1e-12, "offset applied");
}

// --------------------------------------------------------------------------
// prediction
// --------------------------------------------------------------------------

TEST(a_point_beyond_the_ewald_diameter_never_diffracts) {
  const Experiment e = insulin();
  const double limit = 2.0 / e.beam.wavelength;
  const Intersections none =
      ewald_intersections(e, Vec3{limit * 1.1, 0.0, 0.0});
  check::is_true(!none.any, "beyond 2/lambda there is no solution");
}

TEST(ewald_solutions_actually_lie_on_the_sphere) {
  // The direct check of the mathematics: at each returned angle, the rotated
  // point plus s0 must have length exactly 1/lambda.
  Experiment e = insulin();
  e.crystal = tilted_crystal();
  const double radius = e.beam.s0().norm();
  std::int32_t tested = 0;
  for (std::int32_t h = -6; h <= 6; ++h) {
    for (std::int32_t k = -6; k <= 6; ++k) {
      for (std::int32_t l = -6; l <= 6; ++l) {
        if (!h && !k && !l)
          continue;
        const Vec3 r0 =
            e.crystal->A * Vec3{static_cast<double>(h), static_cast<double>(k),
                                static_cast<double>(l)};
        const Intersections x = ewald_intersections(e, r0);
        if (!x.any)
          continue;
        for (std::int32_t i = 0; i < 2; ++i) {
          const Vec3 s1 = e.beam.s0() + e.goniometer.rotation_at(x.phi[i]) * r0;
          check::close(s1.norm(), radius, 1e-12 * radius,
                       "on the Ewald sphere");
          ++tested;
        }
      }
    }
  }
  check::is_true(tested > 100, "the test should have found solutions to check");
}

TEST(the_two_solutions_are_one_entering_and_one_exiting) {
  Experiment e = insulin();
  e.crystal = tilted_crystal();
  std::int32_t checked = 0;
  for (std::int32_t h = -5; h <= 5; ++h) {
    for (std::int32_t k = -5; k <= 5; ++k) {
      for (std::int32_t l = -5; l <= 5; ++l) {
        if (!h && !k && !l)
          continue;
        const Vec3 r0 =
            e.crystal->A * Vec3{static_cast<double>(h), static_cast<double>(k),
                                static_cast<double>(l)};
        const Intersections x = ewald_intersections(e, r0);
        if (!x.any)
          continue;
        // A grazing intersection has both roots coincident and is allowed to
        // give the same flag twice; anything else must give one of each.
        if (std::abs(x.phi[0] - x.phi[1]) < 1e-6)
          continue;
        check::is_true(x.entering[0] != x.entering[1],
                       "one root entering, one exiting");
        ++checked;
      }
    }
  }
  check::is_true(checked > 50, "should have checked a decent number");
}

TEST(prediction_round_trips_through_reciprocal_space) {
  // The central test. Predict, then invert the whole chain and require the
  // recovered reciprocal lattice point to be A h again.
  Experiment e = insulin();
  e.crystal = tilted_crystal();
  PredictOptions options;
  options.d_min = 3.0;
  const std::vector<Prediction> predictions = predict(e, options);
  check::is_true(predictions.size() > 500,
                 "a 60 degree sweep of insulin to 3 A should give plenty");

  double worst = 0.0;
  for (const Prediction &p : predictions) {
    const Vec3 expected =
        e.crystal->A * Vec3{static_cast<double>(p.h), static_cast<double>(p.k),
                            static_cast<double>(p.l)};
    const Vec3 recovered =
        reciprocal_lattice_point(e, p.panel, p.px_fast, p.px_slow, p.z);
    worst = std::fmax(worst, (recovered - expected).norm());
  }
  // In reciprocal Angstrom; the reciprocal cell edge is 1/78, so this is one
  // part in 10^8 of a lattice spacing.
  check::close(worst, 0.0, 1e-10, "worst round trip error");
}

TEST(predictions_land_inside_the_scan_and_the_detector) {
  Experiment e = insulin();
  e.crystal = tilted_crystal();
  PredictOptions options;
  options.d_min = 2.5;
  for (const Prediction &p : predict(e, options)) {
    check::is_true(p.z >= -1e-9 && p.z <= 600.0 + 1e-9, "z inside the scan");
    check::is_true(p.px_fast >= 0.0 && p.px_fast < 4148.0, "x on the panel");
    check::is_true(p.px_slow >= 0.0 && p.px_slow < 4362.0, "y on the panel");
  }
}

TEST(predictions_respect_the_resolution_limit) {
  Experiment e = insulin();
  e.crystal = tilted_crystal();
  PredictOptions options;
  options.d_min = 4.0;
  for (const Prediction &p : predict(e, options)) {
    const double d = e.crystal->d_spacing(p.h, p.k, p.l);
    check::is_true(d >= 4.0 - 1e-9, "no reflection beyond d_min");
  }
}

TEST(a_finer_resolution_limit_predicts_strictly_more) {
  Experiment e = insulin();
  e.crystal = tilted_crystal();
  PredictOptions coarse, fine;
  coarse.d_min = 4.0;
  fine.d_min = 3.0;
  check::is_true(predict(e, fine).size() > predict(e, coarse).size(),
                 "higher resolution must predict more reflections");
}

TEST(index_bounds_cover_the_requested_resolution) {
  const Crystal c = tilted_crystal();
  const std::array<std::int32_t, 3> bounds = index_bounds(c, 3.0, 500);
  // 78 / 3 = 26, plus the rounding margin.
  for (std::int32_t b : bounds)
    check::is_true(b >= 26 && b <= 30, "bound near 78/d_min");
  // Nothing inside the resolution shell may fall outside the box.
  for (std::int32_t h = -40; h <= 40; ++h) {
    for (std::int32_t k = -40; k <= 40; ++k) {
      for (std::int32_t l = -40; l <= 40; ++l) {
        if (!h && !k && !l)
          continue;
        if (c.d_spacing(h, k, l) < 3.0)
          continue;
        check::is_true(std::abs(h) <= bounds[0] && std::abs(k) <= bounds[1] &&
                           std::abs(l) <= bounds[2],
                       "a reflection inside d_min fell outside the index box");
      }
    }
  }
}

TEST(predict_indices_agrees_with_the_full_enumeration) {
  Experiment e = insulin();
  e.crystal = tilted_crystal();
  PredictOptions options;
  options.d_min = 5.0;
  const std::vector<Prediction> all = predict(e, options);

  std::vector<std::array<std::int32_t, 3>> asked;
  for (const Prediction &p : all)
    asked.push_back({p.h, p.k, p.l});
  const std::vector<Prediction> some = predict_indices(e, asked, options);
  check::is_true(some.size() >= all.size(),
                 "asking for the same indices must find at least as many");
}

TEST(a_crystal_free_experiment_predicts_nothing) {
  Experiment e = insulin();
  e.crystal.reset();
  check::equal(static_cast<std::int64_t>(predict(e).size()), 0,
               "no crystal, no predictions");
}

// --------------------------------------------------------------------------
// the scan-varying interpolation
// --------------------------------------------------------------------------

TEST(the_spline_passes_through_the_end_control_points) {
  // Clamping is the reason the ends mean something. In the interior a control
  // point is a coefficient, not the value of the model there, so the two ends
  // are the only places the curve can be pinned by inspection.
  Crystal c;
  c.A = Mat3::identity();
  for (std::int32_t i = 0; i < 5; ++i) {
    c.A_points.push_back(Mat3::identity() * (1.0 + 0.1 * i));
  }
  check::close(c.A_at(0.0).m[0], 1.0, 1e-12, "first control point");
  check::close(c.A_at(1.0).m[0], 1.4, 1e-12, "last control point");
}

TEST(identical_control_points_give_a_constant_curve) {
  // The B-spline weights sum to one at every parameter value. Without that, a
  // scan-varying refinement of a genuinely static crystal would drift, and it
  // would drift by an amount that depended on where in the scan you looked.
  Crystal c;
  c.A_points.assign(6, Mat3{1, 2, 3, 4, 5, 6, 7, 8, 9});
  for (double t = 0.0; t <= 1.0; t += 0.037) {
    for (std::size_t k = 0; k < 9; ++k) {
      check::close(c.A_at(t).m[k], static_cast<double>(k + 1), 1e-12,
                   "constant everywhere");
    }
  }
}

TEST(the_spline_is_smooth_where_linear_interpolation_was_not) {
  // The point of the change. Sample the second derivative either side of an
  // interior control point: for a cubic B-spline it is continuous, for linear
  // interpolation the FIRST derivative already jumps.
  Crystal c;
  for (std::int32_t i = 0; i < 6; ++i) {
    const double x = static_cast<double>(i);
    Mat3 m = Mat3::identity();
    m.m[0] = x * x; // a curve with genuine curvature
    c.A_points.push_back(m);
  }
  const auto value = [&](double t) { return c.A_at(t).m[0]; };
  const double h = 1e-4;
  // Interior control point of six sits at roughly t = 0.43 in the padded
  // parameterisation; the exact position does not matter, only that the
  // derivative is continuous across it.
  for (double t : {0.25, 0.43, 0.57, 0.75}) {
    const double left =
        (value(t - h) - 2 * value(t - 2 * h) + value(t - 3 * h)) / (h * h);
    const double right =
        (value(t + 3 * h) - 2 * value(t + 2 * h) + value(t + h)) / (h * h);
    check::close(left, right, 0.05 * std::fmax(1.0, std::abs(left)),
                 "second derivative continuous");
  }
}

TEST(the_spline_does_not_extrapolate_beyond_the_scan) {
  Crystal c;
  for (std::int32_t i = 0; i < 4; ++i) {
    Mat3 m = Mat3::identity();
    m.m[0] = 1.0 + i;
    c.A_points.push_back(m);
  }
  // A cubic extrapolates far more violently than a line, so the clamp matters
  // more here than it did before.
  check::close(c.A_at(-0.5).m[0], c.A_at(0.0).m[0], 1e-12, "before the scan");
  check::close(c.A_at(1.7).m[0], c.A_at(1.0).m[0], 1e-12, "after the scan");
}

TEST(the_spline_stays_within_the_range_of_its_control_points) {
  // A cubic can overshoot. A B-spline cannot: every point on the curve is a
  // convex combination of four control points, all weights being non-negative.
  // That is what makes it safe to refine without restraints.
  Crystal c;
  const double values[6] = {0.0, 1.0, 0.0, 1.0, 0.0, 1.0};
  for (double v : values) {
    Mat3 m = Mat3::identity();
    m.m[0] = v;
    c.A_points.push_back(m);
  }
  double low = 1e30, high = -1e30;
  for (double t = 0.0; t <= 1.0; t += 0.001) {
    low = std::fmin(low, c.A_at(t).m[0]);
    high = std::fmax(high, c.A_at(t).m[0]);
  }
  check::is_true(low >= -1e-12, "no undershoot below the control points");
  check::is_true(high <= 1.0 + 1e-12, "no overshoot above them");
}

namespace {

//: Whether two prediction lists are the same, every field of every prediction.
std::string first_difference(const std::vector<Prediction> &a,
                             const std::vector<Prediction> &b) {
  if (a.size() != b.size())
    return std::to_string(a.size()) + " predictions against " +
           std::to_string(b.size());
  for (std::size_t i = 0; i < a.size(); ++i) {
    const Prediction &p = a[i], &q = b[i];
    if (p.h != q.h || p.k != q.k || p.l != q.l || p.entering != q.entering ||
        p.panel != q.panel || p.phi != q.phi || p.px_fast != q.px_fast ||
        p.px_slow != q.px_slow || p.z != q.z || p.s1.x != q.s1.x ||
        p.s1.y != q.s1.y || p.s1.z != q.s1.z)
      return "prediction " + std::to_string(i) + " differs";
  }
  return "";
}

std::string pruned_against_full(const Experiment &e) {
  PredictOptions full, pruned;
  full.prune = false;
  full.threads = pruned.threads = 1;
  const std::vector<Prediction> a = predict(e, full), b = predict(e, pruned);
  if (a.empty())
    return "nothing predicted: a silent test";
  return first_difference(a, b);
}

} // namespace

TEST(pruning_predicts_exactly_what_the_full_search_does) {
  // The prunes skip lattice points the detector cannot reach and crossings the
  // scan cannot, before the work of predicting them. They must change nothing,
  // so each geometry that could catch them out is predicted both ways and the
  // lists compared field by field.
  {
    Experiment e = insulin();
    const std::string d = pruned_against_full(e);
    check::is_true(d.empty(), "a static crystal, 60 degrees: " + d);
  }
  {
    Experiment e = insulin();
    e.scan.osc_start = -30.0; // through zero
    const std::string d = pruned_against_full(e);
    check::is_true(d.empty(), "a scan through zero: " + d);
  }
  {
    Experiment e = insulin(120.0);
    e.scan.last_image =
        4000; // 400 degrees: more than a turn, nothing outside it
    const std::string d = pruned_against_full(e);
    check::is_true(d.empty(), "a scan of more than a turn: " + d);
  }
  {
    Experiment e = insulin();
    e.scan.osc_start = 90.0;
    e.scan.osc_width = -0.1; // backwards
    const std::string d = pruned_against_full(e);
    check::is_true(d.empty(), "a scan run backwards: " + d);
  }
  {
    Experiment e = insulin();
    e.detector.panels[0].origin.x -=
        120.0; // the beam near one edge: higher resolution there
    const std::string d = pruned_against_full(e);
    check::is_true(d.empty(), "an offset detector: " + d);
  }
  {
    // A crystal that turns three degrees over the scan, six times the real
    // sweep's drift: the scan-varying setting through five control points.
    Experiment e = insulin();
    const Mat3 A = e.crystal->A;
    const Vec3 tilt = Vec3{0.3, 1.0, 0.2}.normalized();
    for (std::int32_t i = 0; i < 5; ++i)
      e.crystal->A_points.push_back(
          rotation(tilt, (3.0 * i / 4.0) * 3.14159265358979 / 180.0) * A);
    const std::string d = pruned_against_full(e);
    check::is_true(d.empty(), "a crystal turning three degrees: " + d);
  }
}

namespace {

//: What padding the scan adds, against the predictions without it: empty if
//: the padded list, cut back to the scan, is the unpadded list field by field,
//: and every prediction it adds is centred outside the scan and within the
//: padding; otherwise what is wrong. `added` counts those it adds.
std::string padding_against_none(const Experiment &e, double degrees,
                                 std::size_t *added) {
  PredictOptions none, padded;
  none.threads = padded.threads = 1;
  padded.padding = degrees;
  const std::vector<Prediction> a = predict(e, none), b = predict(e, padded);
  if (a.empty())
    return "nothing predicted: a silent test";
  const double reach = degrees / std::fabs(e.scan.osc_width) + 1e-9;
  std::vector<Prediction> inside;
  *added = 0;
  for (const Prediction &p : b) {
    if (p.z >= e.scan.z_first() && p.z <= e.scan.z_last()) {
      inside.push_back(p);
      continue;
    }
    ++*added;
    if (p.z < e.scan.z_first() - reach || p.z > e.scan.z_last() + reach)
      return "a prediction at z " + std::to_string(p.z) +
             ", beyond the padding";
  }
  const std::string d = first_difference(a, inside);
  return d.empty() ? "" : "inside the scan, " + d;
}

} // namespace

TEST(padding_adds_the_crossings_just_outside_the_scan_and_nothing_else) {
  // A reflection centred a little before the first image has its tail on it,
  // a partial to measure, and was not predicted. Padding the scan predicts it;
  // it must not move, add or lose anything inside the scan, which is what
  // every completeness figure and every keyed join counts.
  const auto check_one = [](const Experiment &e, const std::string &what) {
    std::size_t added = 0;
    const std::string d = padding_against_none(e, 1.0, &added);
    check::is_true(d.empty(), what + ": " + d);
    check::is_true(added > 0, what + ": the padding predicted nothing");
  };
  {
    Experiment e = insulin();
    e.crystal = tilted_crystal();
    check_one(e, "a static crystal, 60 degrees");
  }
  {
    Experiment e = insulin();
    e.scan.osc_start = -30.0;
    check_one(e, "a scan through zero");
  }
  {
    Experiment e = insulin();
    e.scan.osc_start = 90.0;
    e.scan.osc_width = -0.1;
    check_one(e, "a scan run backwards");
  }
  {
    Experiment e = insulin(120.0);
    e.scan.last_image = 4000;
    check_one(e, "a scan of more than a turn");
  }
  {
    Experiment e = insulin();
    e.scan.last_image = 3595; // 359.5 degrees: the paddings overlap
    check_one(e, "a scan half a degree short of a turn");
  }
  {
    Experiment e = insulin();
    const Mat3 A = e.crystal->A;
    const Vec3 tilt = Vec3{0.3, 1.0, 0.2}.normalized();
    for (std::int32_t i = 0; i < 5; ++i)
      e.crystal->A_points.push_back(
          rotation(tilt, (3.0 * i / 4.0) * 3.14159265358979 / 180.0) * A);
    check_one(e, "a crystal turning three degrees");
  }
}

TEST(the_padding_predicts_what_a_longer_scan_would_have) {
  // Independently of how the padding is done: for a static crystal, the
  // crossings in the padding are the ones a scan a degree longer at each end
  // predicts there, the same reflections at the same angles -- at the start
  // of a scan of several turns too, where the crossing just before the start
  // is a turn away from the one the search finds first.
  using Key =
      std::tuple<std::int32_t, std::int32_t, std::int32_t, bool, std::int64_t>;
  // The angle to a millionth of a degree, as the join's last field.
  const auto key = [](const Prediction &p) {
    return Key{p.h, p.k, p.l, p.entering,
               std::llround(p.phi * 180.0 / 3.14159265358979 * 1e6)};
  };
  const auto check_one = [&](const Experiment &e, const std::string &what) {
    Experiment longer = e;
    const double width = e.scan.osc_width;
    longer.scan.osc_start -= width > 0.0 ? 1.0 : -1.0;
    longer.scan.last_image +=
        static_cast<std::int64_t>(std::lround(2.0 / std::fabs(width)));
    PredictOptions padded, none;
    padded.padding = 1.0;
    padded.threads = none.threads = 1;
    std::vector<Key> a, b;
    for (const Prediction &p : predict(e, padded))
      a.push_back(key(p));
    for (const Prediction &p : predict(longer, none))
      b.push_back(key(p));
    std::sort(a.begin(), a.end());
    std::sort(b.begin(), b.end());
    check::is_true(a.size() > 500, what + ": enough predictions");
    check::equal(static_cast<std::int64_t>(a.size()),
                 static_cast<std::int64_t>(b.size()),
                 what + ": as many predictions");
    check::is_true(a == b, what + ": the same reflections at the same angles");
  };
  {
    Experiment e = insulin();
    e.crystal = tilted_crystal();
    check_one(e, "60 degrees");
  }
  {
    Experiment e = insulin();
    e.crystal = tilted_crystal();
    e.scan.osc_start = -30.0;
    check_one(e, "a scan through zero");
  }
  {
    Experiment e = insulin();
    e.crystal = tilted_crystal();
    e.scan.osc_start = 90.0;
    e.scan.osc_width = -0.1;
    check_one(e, "a scan run backwards");
  }
  {
    Experiment e = insulin(120.0);
    e.crystal = tilted_crystal(120.0);
    e.scan.last_image = 4000;
    check_one(e, "a scan of more than a turn");
  }
  {
    Experiment e = insulin();
    e.crystal = tilted_crystal();
    e.scan.last_image = 3595;
    check_one(e, "a scan half a degree short of a turn");
  }
}

TEST(a_crossing_is_predicted_once_a_turn_with_a_crystal_that_moves) {
  // A reflection crosses the sphere once a turn on each side. build() used to
  // wrap an angle outside the scan back into it, and with a scan-varying
  // crystal the next turn's crossing, converged a little past the end of the
  // scan, came back into the first turn beside the first turn's own: on 400
  // degrees with the crystal turning 3, 1032 of 279830 here (22580 of 6.7
  // million with a 120 A cell to the edge of the detector). And on a scan
  // just short of a turn, a crossing just past the end -- found with the
  // crystal from the end -- was put at the start, where with the crystal from
  // the start it does not cross. Neither happens with a static crystal, where
  // the turns are exactly a turn apart.
  const auto twice = [](const Experiment &e) {
    PredictOptions o;
    o.d_min = 2.5;
    o.threads = 1;
    std::vector<Prediction> v = predict(e, o);
    std::sort(v.begin(), v.end(), [](const Prediction &a, const Prediction &b) {
      return std::tie(a.h, a.k, a.l, a.entering, a.phi) <
             std::tie(b.h, b.k, b.l, b.entering, b.phi);
    });
    std::size_t n = 0;
    for (std::size_t i = 1; i < v.size(); ++i) {
      const Prediction &a = v[i - 1], &b = v[i];
      if (a.h == b.h && a.k == b.k && a.l == b.l && a.entering == b.entering &&
          b.phi - a.phi < 3.14159265358979)
        ++n;
    }
    return std::make_pair(n, v.size());
  };
  const auto moving = [](Experiment e, double degrees) {
    const Mat3 A = e.crystal->A;
    const Vec3 tilt = Vec3{0.3, 1.0, 0.2}.normalized();
    for (std::int32_t i = 0; i < 5; ++i)
      e.crystal->A_points.push_back(
          rotation(tilt, (degrees * i / 4.0) * 3.14159265358979 / 180.0) * A);
    return e;
  };
  {
    Experiment e = insulin();
    e.crystal = tilted_crystal();
    e.scan.last_image = 4000;
    const auto [n, all] = twice(moving(e, 3.0));
    check::is_true(all > 100000, "400 degrees: enough predictions");
    check::equal(static_cast<std::int64_t>(n), 0,
                 "400 degrees, the crystal turning 3: a crossing twice a turn");
  }
  {
    Experiment e = insulin();
    e.crystal = tilted_crystal();
    e.scan.last_image = 3595;
    Experiment start = moving(e, 1.0);
    PredictOptions o;
    o.d_min = 2.5;
    o.threads = 1;
    std::size_t wrong = 0;
    std::size_t all = 0;
    for (const Prediction &p : predict(start, o)) {
      // On the sphere with the crystal at its own image: one of the crossings
      // of setting(z) h is the prediction's angle, to the iteration's
      // convergence -- three passes, which leaves a ten-thousandth of a degree
      // typically and 0.04 at worst here, near the axis. The crossing from the
      // end, put at the start, missed by up to 24.6 degrees, 175 of them by
      // more than a tenth.
      const Vec3 h{static_cast<double>(p.h), static_cast<double>(p.k),
                   static_cast<double>(p.l)};
      const Intersections x =
          ewald_intersections(start, start.setting_at(p.z) * h);
      double miss = HUGE_VAL;
      for (std::int32_t i = 0; x.any && i < 2; ++i)
        miss = std::fmin(miss, std::fabs(std::remainder(
                                   x.phi[i] - p.phi, 2.0 * 3.14159265358979)));
      ++all;
      if (!(miss < 0.1 * 3.14159265358979 / 180.0))
        ++wrong;
    }
    check::is_true(all > 100000, "359.5 degrees: enough predictions");
    check::equal(static_cast<std::int64_t>(wrong), 0,
                 "359.5 degrees: a crossing from the end put at the start");
  }
}

TEST(padding_is_pruned_as_exactly_as_the_scan) {
  // The prune skips crossings too far outside the scan to be reached; with
  // padding, too far outside the padding. Still nothing it skips may be one
  // the full search would have kept.
  Experiment e = insulin();
  const Mat3 A = e.crystal->A;
  const Vec3 tilt = Vec3{0.3, 1.0, 0.2}.normalized();
  for (std::int32_t i = 0; i < 5; ++i)
    e.crystal->A_points.push_back(
        rotation(tilt, (3.0 * i / 4.0) * 3.14159265358979 / 180.0) * A);
  PredictOptions full, pruned;
  full.prune = false;
  full.threads = pruned.threads = 1;
  full.padding = pruned.padding = 6.1;
  const std::vector<Prediction> a = predict(e, full), b = predict(e, pruned);
  check::is_true(!a.empty(), "something predicted");
  const std::string d = first_difference(a, b);
  check::is_true(d.empty(), "padded 6.1 degrees: " + d);
}

} // namespace mxi

namespace mxi {

TEST(a_scan_from_image_151_starts_its_angles_at_frame_150) {
  // dxtbx: angle(z) = osc[0] + (z + 1 - image_range[0]) * width, z the frame's
  // array index. A scan from image 151 begins at frame 150 at its osc_start;
  // anchoring z to image one instead put every angle 15 degrees on, which no
  // scan from image one could show.
  std::vector<double> osc(150);
  for (std::size_t i = 0; i < osc.size(); ++i)
    osc[i] = 15.0 + 0.1 * static_cast<double>(i);
  const Scan s = Scan::from_oscillation(osc, 151, 300);
  check::close(s.z_offset, 150.0, 0.0, "the offset is the first image's index");
  check::close(Scan::degrees(s.phi_from_z(150.0)), 15.0, 1e-12, "frame 150");
  check::close(Scan::degrees(s.phi_from_z(225.0)), 22.5, 1e-12, "mid-scan");
  check::close(s.z_from_phi(Scan::radians(22.5)), 225.0, 1e-9, "and back");
  check::close(Scan::degrees(s.phi_start()), 15.0, 1e-12, "the start");
  check::close(Scan::degrees(s.phi_end()), 30.0, 1e-12, "the end");
  check::close(s.z_first(), 150.0, 0.0, "the first frame");
  check::close(s.z_last(), 300.0, 0.0, "one past the last");
  check::close(s.fraction(150.0), 0.0, 0.0, "a scan-varying model's start");
  check::close(s.fraction(300.0), 1.0, 1e-12, "and its end");

  // From image one, nothing moves.
  std::vector<double> from_one(300);
  for (std::size_t i = 0; i < from_one.size(); ++i)
    from_one[i] = 0.1 * static_cast<double>(i);
  const Scan one = Scan::from_oscillation(from_one, 1, 300);
  check::close(one.z_offset, 0.0, 0.0, "from image one, no offset");
  check::close(Scan::degrees(one.phi_from_z(150.0)), 15.0, 1e-12, "frame 150");
}

} // namespace mxi
