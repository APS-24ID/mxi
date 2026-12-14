// Shoeboxes built from the profile model, for looking at against the images.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

#include "../src/integrate.hh"
#include "../src/mask.hh"
#include "../src/predict.hh"
#include "check.hh"

namespace mxi {

namespace {

Experiment masking_experiment() {
  Experiment e;
  e.beam.direction = {0.0, 0.0, 1.0};
  e.beam.wavelength = 0.9537;
  Panel p;
  p.fast = {1.0, 0.0, 0.0};
  p.slow = {0.0, -1.0, 0.0};
  p.pixel_size[0] = p.pixel_size[1] = 0.075;
  p.image_size[0] = 2068;
  p.image_size[1] = 2162;
  p.origin = {-0.075 * 1034, 0.075 * 1081, -170.0};
  e.detector.panels.push_back(p);
  e.goniometer.axis = {1.0, 0.0, 0.0};
  e.scan.first_image = 1;
  e.scan.last_image = 400;
  e.scan.osc_start = 0.0;
  e.scan.osc_width = 0.1;
  const Mat3 r = rotation({0.3, -0.5, 0.81}, 0.7);
  e.crystal = Crystal::from_real_space(r * Vec3{78, 0, 0}, r * Vec3{0, 78, 0},
                                       r * Vec3{0, 0, 78});
  return e;
}

//: A box that hugs the foreground, for the tests that are about the region
//: rather than about the rim.
MaskOptions options_for(double n_sigma = 3.0) {
  MaskOptions o;
  o.n_sigma = n_sigma;
  o.box_scale = 1.0; // no rim, so the box is the region
  o.sigma_d = 0.031;
  o.sigma_m = 0.098;
  // These tests are about Kabsch's box rule and the ellipsoid against it;
  // DIALS's, the default since 1.3.3, has its own below.
  o.shape = RegionShape::kBox;
  return o;
}

} // namespace

TEST(the_box_encloses_the_region_and_not_much_more) {
  // The bounding box has to contain every voxel the mask will call foreground
  // and no whole plane of voxels that it will not, or the box is either
  // clipping the region or padding it.
  const Experiment e = masking_experiment();
  PredictOptions po;
  po.d_min = 2.0;
  const std::vector<Prediction> predictions = predict(e, po);
  check::is_true(predictions.size() > 100, "enough predictions");

  // With the rim, which is what the pipeline uses: the assertions below are
  // about the rim existing and the foreground sitting inside it.
  MaskOptions options = options_for();
  options.box_scale = 1.9;
  std::size_t checked = 0;
  for (const Prediction &p : predictions) {
    Shoebox box;
    if (!build_shoebox(e, p, options, &box))
      continue;
    if (++checked > 200)
      break;

    // Every foreground voxel is inside the box by construction; the real
    // question is whether the outermost planes are empty, which would mean the
    // box is bigger than it needs to be.
    bool edge_has_foreground = false;
    for (std::int32_t z = 0; z < box.nz(); ++z) {
      for (std::int32_t y = 0; y < box.ny(); ++y) {
        for (std::int32_t x = 0; x < box.nx(); ++x) {
          if ((box.mask[box.at(x, y, z)] & shoebox_mask::kForeground) == 0)
            continue;
          // Fast and slow only. The rim is on the detector; in the rotation
          // direction the box follows the foreground exactly, because DIALS'
          // image extents already agreed and widening them would break what
          // is right to fix what is not. So foreground on the first or last
          // image is expected and is not an error.
          if (x == 0 || y == 0 || x == box.nx() - 1 || y == box.ny() - 1) {
            edge_has_foreground = true;
          }
        }
      }
    }
    // Foreground reaching the edge is fine and expected; foreground OUTSIDE
    // would show as a box too small, which cannot happen here, so what this
    // pins is that a box is not wildly padded: at least a tenth of it is
    // foreground.
    std::size_t foreground = 0;
    for (std::uint8_t m : box.mask) {
      if (m & shoebox_mask::kForeground)
        ++foreground;
    }
    check::is_true(foreground > 0, "a box always contains its own reflection");
    // The box is deliberately wider than the foreground, because the
    // background estimate needs background pixels and there are none in a box
    // that is only the peak. DIALS' boxes are 13 per cent foreground on real
    // data. What must hold is that the foreground is inside the box and does
    // not reach its edge, or the rim is not a rim.
    check::is_true(!edge_has_foreground,
                   "the foreground does not reach the fast or slow edge, so "
                   "there is a rim of background to estimate from");
    check::is_true(foreground * 100 >= box.size(),
                   "and the box is not absurdly larger than the region");
  }
  check::is_true(checked > 50, "enough boxes built");
}

TEST(every_voxel_is_valid_and_either_foreground_or_background) {
  // The viewer reads these codes. A voxel marked neither, or marked invalid,
  // would be drawn as a bad pixel over a perfectly good image.
  const Experiment e = masking_experiment();
  PredictOptions po;
  po.d_min = 2.5;
  const std::vector<Prediction> predictions = predict(e, po);
  const MaskOptions options = options_for();
  std::size_t checked = 0;
  for (const Prediction &p : predictions) {
    Shoebox box;
    if (!build_shoebox(e, p, options, &box))
      continue;
    if (++checked > 50)
      break;
    for (std::uint8_t m : box.mask) {
      check::is_true((m & shoebox_mask::kValid) != 0, "valid");
      const bool foreground = (m & shoebox_mask::kForeground) != 0;
      const bool background = (m & shoebox_mask::kBackground) != 0;
      check::is_true(foreground != background, "exactly one of the two");
    }
    for (float v : box.data)
      check::close(v, 0.0, 0.0, "no invented counts");
    for (float v : box.background)
      check::close(v, 0.0, 0.0, "nor background");
  }
  check::is_true(checked > 10, "enough boxes");
}

// zero_pixels false, as integration asks, which writes every voxel from the
// frames: the same box -- its bounds, its mask, its background -- its values
// sized and not cleared (shoebox.hh, Voxels). Ferritin's 6.2 million boxes
// had some 160 GB of zeros written, twice, for nothing (13 November).
TEST(a_box_built_for_filling_is_the_same_box_its_values_uncleared) {
  const Experiment e = masking_experiment();
  PredictOptions po;
  po.d_min = 2.5;
  const std::vector<Prediction> predictions = predict(e, po);
  const MaskOptions options = options_for();
  std::size_t checked = 0;
  for (const Prediction &p : predictions) {
    Shoebox cleared, uncleared;
    BoxRejection why_cleared = BoxRejection::kNone,
                 why_uncleared = BoxRejection::kNone;
    const bool built = build_shoebox(e, p, options, &cleared, &why_cleared);
    const bool built_uncleared =
        build_shoebox(e, p, options, &uncleared, &why_uncleared, false);
    check::is_true(built == built_uncleared, "built alike");
    if (!built)
      continue;
    if (++checked > 50)
      break;
    for (std::int32_t i = 0; i < 6; ++i)
      check::is_true(cleared.bbox[i] == uncleared.bbox[i], "the same bounds");
    check::is_true(cleared.mask == uncleared.mask, "the same mask");
    check::is_true(cleared.background == uncleared.background,
                   "the same background");
    check::is_true(uncleared.data.size() == cleared.data.size(),
                   "values for every voxel");
  }
  check::is_true(checked > 10, "enough boxes");
  // Voxels: assign sets every value, resize keeps those there and leaves
  // the new ones uncleared -- written over here, then read.
  Voxels v;
  v.assign(4, 2.5f);
  v.resize(8);
  for (std::size_t i = 0; i < 4; ++i)
    check::close(v[i], 2.5, 0.0, "assign set, resize kept");
  for (std::size_t i = 4; i < 8; ++i)
    v[i] = static_cast<float>(i);
  check::close(v[7], 7.0, 0.0, "the new written");
}

TEST(a_wider_region_gives_a_bigger_box) {
  // The box follows n_sigma. If it did not, the picture would show the same
  // thing whatever was asked for, which is the sort of bug that survives
  // because the output always looks plausible.
  const Experiment e = masking_experiment();
  PredictOptions po;
  po.d_min = 2.5;
  const std::vector<Prediction> predictions = predict(e, po);
  std::size_t compared = 0;
  for (const Prediction &p : predictions) {
    Shoebox narrow, wide;
    if (!build_shoebox(e, p, options_for(1.0), &narrow))
      continue;
    if (!build_shoebox(e, p, options_for(3.0), &wide))
      continue;
    if (++compared > 50)
      break;
    check::is_true(wide.size() > narrow.size(),
                   "three sigma is bigger than one");
    // And the narrow region is contained in the wide one.
    check::is_true(wide.bbox[0] <= narrow.bbox[0], "in fast");
    check::is_true(wide.bbox[1] >= narrow.bbox[1], "both ways");
    check::is_true(wide.bbox[4] <= narrow.bbox[4], "and in images");
  }
  check::is_true(compared > 10, "enough compared");
}

TEST(a_reflection_near_the_rotation_axis_is_refused) {
  // Its region in rotation is sigma_M over zeta, which diverges: the box would
  // swallow the scan. Refused rather than allocated.
  const Experiment e = masking_experiment();
  PredictOptions po;
  po.d_min = 2.0;
  const std::vector<Prediction> predictions = predict(e, po);
  MaskOptions options = options_for();
  options.min_zeta = 0.5; // a severe cut, so some are certainly refused

  std::size_t built = 0, refused = 0;
  for (const Prediction &p : predictions) {
    Shoebox box;
    if (build_shoebox(e, p, options, &box)) {
      ++built;
      const KabschFrame frame = kabsch_frame(e, p.s1);
      check::is_true(std::fabs(frame.zeta) >= options.min_zeta,
                     "nothing below the cut was built");
    } else {
      ++refused;
    }
  }
  check::is_true(built > 0, "some were built");
  check::is_true(refused > 0, "and some refused");
}

TEST(the_ellipsoid_is_inside_the_box_and_is_pi_over_six_of_it) {
  // The box is each coordinate separately within n sigma; the ellipsoid is the
  // surface the Gaussian is constant on. The ellipsoid is inscribed in the
  // box, so every voxel it marks the box marks too, and its volume is pi/6 of
  // the box's -- a little over half.
  //
  // At the corner of the box all three coordinates are at n sigma at once, so
  // a three-dimensional Gaussian is at exp(-3 n^2 / 2) there: 1.4e-6 of its
  // peak at n = 3. There are eight such corners and they hold nothing.
  const Experiment e = masking_experiment();
  PredictOptions po;
  po.d_min = 2.0;
  const std::vector<Prediction> predictions = predict(e, po);

  MaskOptions box_options = options_for();
  MaskOptions ellipsoid_options = options_for();
  ellipsoid_options.shape = RegionShape::kEllipsoid;

  std::size_t in_box = 0, in_ellipsoid = 0, compared = 0;
  for (const Prediction &p : predictions) {
    Shoebox as_box, as_ellipsoid;
    if (!build_shoebox(e, p, box_options, &as_box))
      continue;
    if (!build_shoebox(e, p, ellipsoid_options, &as_ellipsoid))
      continue;
    if (++compared > 300)
      break;

    // Same bounding box either way: the ellipsoid is inscribed, so it does not
    // need a smaller one and must not get a different one, or the two pictures
    // would not be comparable.
    for (std::int32_t k = 0; k < 6; ++k) {
      check::equal(static_cast<std::int64_t>(as_ellipsoid.bbox[k]),
                   static_cast<std::int64_t>(as_box.bbox[k]), "same box");
    }
    for (std::size_t i = 0; i < as_box.mask.size(); ++i) {
      const bool b = (as_box.mask[i] & shoebox_mask::kForeground) != 0;
      const bool l = (as_ellipsoid.mask[i] & shoebox_mask::kForeground) != 0;
      check::is_true(!l || b, "every ellipsoid voxel is a box voxel");
      if (b)
        ++in_box;
      if (l)
        ++in_ellipsoid;
    }
  }
  check::is_true(compared > 100, "enough compared");
  const double ratio =
      static_cast<double>(in_ellipsoid) / static_cast<double>(in_box);
  // pi/6 = 0.5236. Measured at 0.546 on real insulin, the difference being
  // that a voxel is in or out as a whole and the boxes are only a dozen
  // pixels across.
  check::close(ratio, 0.5236, 0.06, "and its share is pi over six");
}

TEST(the_region_is_an_ellipsoid_in_sigmas_not_in_degrees) {
  // eps1 and eps2 are measured against sigma_D and eps3 against sigma_M, which
  // differ by a factor of four here. An ellipsoid built in degrees rather than
  // in sigmas would be a sphere in the wrong space: far too generous in the
  // narrow direction and far too mean in the wide one.
  const Experiment e = masking_experiment();
  PredictOptions po;
  po.d_min = 2.0;
  const std::vector<Prediction> predictions = predict(e, po);
  MaskOptions options = options_for();
  options.shape = RegionShape::kEllipsoid;

  for (const Prediction &p : predictions) {
    Shoebox box;
    if (!build_shoebox(e, p, options, &box))
      continue;
    const KabschFrame frame = kabsch_frame(e, p.s1);
    const Panel &panel = e.detector[p.panel];
    const double width = Scan::radians(e.scan.osc_width);
    // Every marked voxel must satisfy the ellipsoid in sigmas.
    for (std::int32_t z = 0; z < box.nz(); ++z) {
      const double image = static_cast<double>(box.bbox[4] + z) + 0.5;
      const double phi = Scan::radians(e.scan.osc_start) +
                         (image - static_cast<double>(e.scan.z_offset)) * width;
      for (std::int32_t y = 0; y < box.ny(); ++y) {
        for (std::int32_t x = 0; x < box.nx(); ++x) {
          if ((box.mask[box.at(x, y, z)] & shoebox_mask::kForeground) == 0)
            continue;
          const Epsilon eps = epsilon_of(
              e, frame, panel, static_cast<double>(box.bbox[0] + x) + 0.5,
              static_cast<double>(box.bbox[2] + y) + 0.5, phi, p.phi);
          const double u1 = eps.e1 / options.sigma_d;
          const double u2 = eps.e2 / options.sigma_d;
          const double u3 = eps.e3 / options.sigma_m;
          check::is_true(u1 * u1 + u2 * u2 + u3 * u3 <=
                             options.n_sigma * options.n_sigma + 1e-9,
                         "inside the ellipsoid in sigmas");
        }
      }
    }
    return; // one reflection is enough to pin the arithmetic
  }
  check::is_true(false, "no reflection was built");
}

TEST(dials_foreground_is_one_face_on_every_image_and_judged_at_corners) {
  // DIALS's rule (gaussian_rs MaskCalculator3D, as dxi reproduces it), the
  // default since 1.3.3: a circle in eps1 and eps2, a pixel foreground when
  // its nearest CORNER is inside, the same on every image of the box. So:
  // each image's foreground is the first's; and it holds the circle judged
  // at pixel centres -- the ellipsoid's foreground on its fullest image, the
  // box being the same -- with more besides.
  const Experiment e = masking_experiment();
  PredictOptions po;
  po.d_min = 2.5;
  const std::vector<Prediction> predictions = predict(e, po);
  MaskOptions dials = options_for();
  dials.shape = RegionShape::kDials;
  MaskOptions ellipsoid = options_for();
  ellipsoid.shape = RegionShape::kEllipsoid;
  std::size_t checked = 0, more = 0, dials_total = 0, centres_total = 0;
  for (const Prediction &p : predictions) {
    Shoebox d, el;
    if (!build_shoebox(e, p, dials, &d) || !build_shoebox(e, p, ellipsoid, &el))
      continue;
    if (++checked > 60)
      break;
    const std::int32_t nx = d.nx(), ny = d.ny(), nz = d.nz();
    const auto fg = [](const Shoebox &b, std::int32_t x, std::int32_t y,
                       std::int32_t z) {
      return (b.mask[b.at(x, y, z)] & shoebox_mask::kForeground) != 0;
    };
    // The same face on every image.
    bool same = true;
    for (std::int32_t z = 1; z < nz; ++z)
      for (std::int32_t y = 0; y < ny; ++y)
        for (std::int32_t x = 0; x < nx; ++x)
          same = same && fg(d, x, y, z) == fg(d, x, y, 0);
    check::is_true(same, "one face on every image");
    // The ellipsoid's fullest image: the circle judged at centres.
    std::int32_t best = 0;
    std::size_t best_n = 0;
    for (std::int32_t z = 0; z < nz; ++z) {
      std::size_t n = 0;
      for (std::int32_t y = 0; y < ny; ++y)
        for (std::int32_t x = 0; x < nx; ++x)
          n += fg(el, x, y, z);
      if (n > best_n)
        best_n = n, best = z;
    }
    std::size_t face = 0;
    bool holds = true;
    for (std::int32_t y = 0; y < ny; ++y)
      for (std::int32_t x = 0; x < nx; ++x) {
        face += fg(d, x, y, 0);
        holds = holds && (!fg(el, x, y, best) || fg(d, x, y, 0));
      }
    check::is_true(holds, "the centres' circle inside the corners'");
    more += face > best_n;
    dials_total += face;
    centres_total += best_n;
  }
  check::is_true(checked > 10, "enough boxes");
  check::is_true(more > checked / 2, "the corners reach further, mostly");
  check::is_true(dials_total > centres_total, "and in all");
}

TEST(a_refused_box_says_which_reason) {
  // Half the predictions of a ten rotation sweep produced no shoebox and there
  // was no way to tell whether that was the detector, the rotation axis or a
  // bug. Each reason is now counted, and each is reachable: a test that only
  // checked the common one would leave the others as untested strings.
  const Experiment e = masking_experiment();
  MaskOptions options = options_for();

  // A panel that does not exist.
  {
    PredictOptions po;
    po.d_min = 3.0;
    const std::vector<Prediction> predictions = predict(e, po);
    check::is_true(!predictions.empty(), "something was predicted");
    Prediction p = predictions.front();
    p.panel = 7;
    Shoebox box;
    BoxRejection why = BoxRejection::kNone;
    check::is_true(!build_shoebox(e, p, options, &box, &why), "refused");
    check::is_true(why == BoxRejection::kNoPanel,
                   "because there is no panel 7");
  }

  // Near the rotation axis: zeta small, so the region in rotation diverges.
  {
    PredictOptions po;
    po.d_min = 2.0;
    const std::vector<Prediction> predictions = predict(e, po);
    MaskOptions severe = options;
    severe.min_zeta = 0.99; // so that almost everything is below it
    std::size_t small_zeta = 0;
    for (const Prediction &p : predictions) {
      Shoebox box;
      BoxRejection why = BoxRejection::kNone;
      if (!build_shoebox(e, p, severe, &box, &why) &&
          why == BoxRejection::kSmallZeta) {
        ++small_zeta;
      }
    }
    check::is_true(small_zeta > 0, "the zeta cut is reported as itself");
  }

  // A box wider in rotation than the limit allows.
  {
    PredictOptions po;
    po.d_min = 2.0;
    const std::vector<Prediction> predictions = predict(e, po);
    MaskOptions narrow = options;
    narrow.max_images = 1;
    std::size_t too_many = 0;
    for (const Prediction &p : predictions) {
      Shoebox box;
      BoxRejection why = BoxRejection::kNone;
      if (!build_shoebox(e, p, narrow, &box, &why) &&
          why == BoxRejection::kTooManyImages) {
        ++too_many;
      }
    }
    check::is_true(too_many > 0, "the image span limit is reported as itself");
  }

  // And a box that is built says nothing was wrong.
  {
    PredictOptions po;
    po.d_min = 2.5;
    for (const Prediction &p : predict(e, po)) {
      Shoebox box;
      BoxRejection why = BoxRejection::kTooManyImages;
      if (build_shoebox(e, p, options, &box, &why)) {
        check::is_true(why == BoxRejection::kNone, "a kept box has no reason");
        return;
      }
    }
    check::is_true(false, "nothing was built at all");
  }
}

} // namespace mxi

namespace mxi {

TEST(a_neighbours_foreground_is_marked_overlapped_and_nothing_else) {
  // mark_overlapped: the voxels of one box inside another reflection's
  // foreground -- exactly those its own mask makes foreground, where the two
  // boxes meet -- marked Overlapped, every other bit as it was; and a
  // reflection whose box does not meet it changes nothing.
  const Experiment e = masking_experiment();
  PredictOptions po;
  po.d_min = 2.5;
  const std::vector<Prediction> predictions = predict(e, po);
  const MaskOptions options = options_for();
  std::size_t tried = 0;
  for (const Prediction &p : predictions) {
    Shoebox box;
    if (!build_shoebox(e, p, options, &box))
      continue;
    // A neighbour half a foreground away in rotation.
    Prediction q = p;
    q.phi += Scan::radians(options.n_sigma * options.sigma_m) /
             std::max(std::fabs(kabsch_frame(e, p.s1).zeta), 0.1);
    q.z += (q.phi - p.phi) / Scan::radians(e.scan.osc_width);
    Shoebox own;
    if (!build_shoebox(e, q, options, &own))
      continue;
    const std::vector<std::uint8_t> before = box.mask;
    mark_overlapped(e, q, options, own.bbox, &box);
    std::size_t marked = 0;
    for (std::int32_t z = box.bbox[4]; z < box.bbox[5]; ++z)
      for (std::int32_t y = box.bbox[2]; y < box.bbox[3]; ++y)
        for (std::int32_t x = box.bbox[0]; x < box.bbox[1]; ++x) {
          const std::size_t i =
              box.at(x - box.bbox[0], y - box.bbox[2], z - box.bbox[4]);
          const bool in_own = x >= own.bbox[0] && x < own.bbox[1] &&
                              y >= own.bbox[2] && y < own.bbox[3] &&
                              z >= own.bbox[4] && z < own.bbox[5];
          const bool fg =
              in_own && (own.mask[own.at(x - own.bbox[0], y - own.bbox[2],
                                         z - own.bbox[4])] &
                         shoebox_mask::kForeground) != 0;
          check::is_true(
              ((box.mask[i] & shoebox_mask::kOverlapped) != 0) == fg,
              "Overlapped exactly where the neighbour's foreground is");
          check::is_true((box.mask[i] & ~shoebox_mask::kOverlapped) ==
                             before[i],
                         "and nothing else changed");
          marked += fg ? 1 : 0;
        }
    check::is_true(marked > 0, "the two meet");
    // A reflection far away: nothing.
    Prediction far = p;
    far.px_fast += 500.0;
    const std::vector<std::uint8_t> kept = box.mask;
    std::int32_t far_bbox[6];
    for (std::int32_t k = 0; k < 6; ++k)
      far_bbox[k] = own.bbox[k] + (k < 2 ? 500 : 0);
    mark_overlapped(e, far, options, far_bbox, &box);
    check::is_true(box.mask == kept, "a box it does not meet: unchanged");
    if (++tried == 20)
      break;
  }
  check::is_true(tried == 20, "enough pairs");
}

TEST(the_padding_reaches_every_box_that_reaches_the_scan) {
  // prediction_padding is how far past the scan's ends integration predicts:
  // far enough that every reflection whose box reaches back into the scan is
  // predicted, which is what the partials on the first and last images need.
  // Predicted twenty degrees out, every box that reaches the scan must be
  // centred within it; and those that do reach are cut to the scan, partials.
  const Experiment e = masking_experiment();
  MaskOptions options = options_for();
  options.box_scale = 1.9;
  const double pad = prediction_padding(options, e.scan);
  check::close(pad, 3.0 * 0.098 / 0.05 + 0.1, 1e-12,
               "n_sigma sigma_m over the smallest zeta, and an image");
  MaskOptions few = options;
  few.max_images = 20;
  check::close(prediction_padding(few, e.scan), 1.1, 1e-12,
               "no more than half of max_images, and an image");

  PredictOptions wide;
  wide.d_min = 2.0;
  wide.padding = 20.0;
  const double reach = pad / e.scan.osc_width;
  std::size_t reached = 0, beyond = 0, first_image = 0;
  for (const Prediction &p : predict(e, wide)) {
    if (p.z >= e.scan.z_first() && p.z <= e.scan.z_last())
      continue;
    std::int32_t bbox[6];
    if (!integration_bbox(e, p, options, bbox))
      continue;
    ++reached;
    if (p.z < e.scan.z_first() - reach || p.z > e.scan.z_last() + reach)
      ++beyond;
    check::is_true(bbox[4] >= 0 && bbox[5] <= 400, "the box cut to the scan");
    const double zeta = kabsch_frame(e, p.s1).zeta;
    const double part =
        partiality(e.scan, p.phi, zeta, options.sigma_m, bbox[4], bbox[5]);
    check::is_true(part > 0.0 && part < 0.5,
                   "centred outside its box: less than half recorded");
    if (p.z < 0.0 && p.z > -1.0 && bbox[4] == 0)
      ++first_image;
  }
  check::is_true(reached > 20, "partials centred outside the scan");
  check::equal(static_cast<std::int64_t>(beyond), 0,
               "boxes reaching the scan from beyond the padding");
  check::is_true(first_image > 0, "one centred in the image before the first");
}

} // namespace mxi
