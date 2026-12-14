// Shoeboxes built from the profile model, for looking at.
//
// Given sigma_D and sigma_M, the integration region of a reflection is
//
//     |eps1| <= n sigma_D,  |eps2| <= n sigma_D,  |eps3| <= n sigma_M
//
// in the frame of section 2.3. That is a region in Kabsch space; a shoebox is
// a box in pixels and images. This turns one into the other: the bounding box
// that encloses the region, and a mask saying which voxels inside the box are
// actually inside the region.
//
// The pixel values are left at zero. Nothing here has read an image, and a
// shoebox with invented counts in it would be worse than an empty one -- the
// point is to see WHERE the model says the signal is, against the real image
// in a viewer that draws both.

#pragma once

#include <cstddef>
#include <vector>

#include "predict.hh"
#include "profile_model.hh"
#include "shoebox.hh"

namespace mxi {

//: What "within n sigma" means for a three-dimensional Gaussian.
enum class RegionShape {
  //: |eps1| <= n sigma_D and |eps2| <= n sigma_D and |eps3| <= n sigma_M,
  //: at the pixel's centre. What Kabsch section 3.1 writes for the
  //: reflection mask, and mxi's default until 1.3.3. Not DIALS's, as had been
  //: said here:
  //: dxi's reproduction of DIALS (22 November) shows DIALS's rule is kDials's,
  //: and with it mxi's foreground is 15 to 19 per cent larger on ins10_1,
  //: summation 1 to 3 per cent higher, the background lower.
  kBox,
  //: (eps1/sigma_D)^2 + (eps2/sigma_D)^2 + (eps3/sigma_M)^2 <= n^2. The
  //: surface on which the model's density is actually constant.
  kEllipsoid,
  //: DIALS's, as dxi reproduces it (gaussian_rs MaskCalculator3D): the circle
  //: (eps1^2 + eps2^2) <= (n sigma_D)^2, judged at a pixel's NEAREST CORNER,
  //: on every image of the box -- no limit in eps3 beyond the box's own. The
  //: default (Graeme, 22 November): with it mxi's integration of DIALS's own
  //: models agrees with DIALS's within 1 per cent, the background no longer
  //: high nor summation low; the price some 5 per cent in I/sigma, a larger
  //: foreground carrying more background noise.
  kDials,
};

struct MaskOptions {
  //: How many sigmas the FOREGROUND region spans, in each direction.
  double n_sigma = 3.0;
  //: How much wider the box is than the foreground region, on the detector.
  //:
  //: A box that is only the foreground has no background in it, and the
  //: background is where the background estimate comes from. DIALS' boxes are
  //: measurement boxes in Leslie's sense: foreground plus a rim, and the rim is
  //: most of the volume. Measured on 4018 reflections of insulin against a
  //: DIALS `integrated.refl`: foreground 462 voxels, background 3094, and
  //: their sum is the whole box for every row.
  //:
  //: DIALS's box is the square of half-width n sigma_b times 2 in eps1 and
  //: eps2, its corners' pixels rounded outwards (BBoxCalculator3D, sigma_b
  //: multiplier 2, as dxi reproduces it). 1.9 had been measured, not derived,
  //: matching DIALS's widths on one run (September); on DIALS's own models of
  //: ins10_1 it made boxes a pixel narrower in x and y. 2.0: the boxes DIALS's
  //: for 99.9 per cent of reflections, summation equal to DIALS's to one part
  //: in ten million (22 November).
  double box_scale = 2.0;
  //: The box is a region in which each coordinate is separately within n
  //: sigma; the ellipsoid is the one on which the Gaussian is constant. They
  //: are not the same set, and the difference is not small: the ellipsoid is
  //: pi/6 of the box, a little over half.
  //:
  //: At the corner of the box all three coordinates are at n sigma at once,
  //: so a three-dimensional Gaussian is at exp(-3 n^2 / 2) there -- 1.4e-6 of
  //: its peak at n = 3. That corner is pure background, and there are eight of
  //: them. The box is the larger region and captures slightly more of the
  //: density, 0.9919 against 0.9707, but it buys that with volume that holds
  //: essentially nothing.
  RegionShape shape = RegionShape::kDials;
  double sigma_d = 0.0; //: degrees
  double sigma_m = 0.0; //: degrees
  //: Reflections whose zeta is smaller than this are skipped: their region in
  //: rotation is sigma_M / |zeta|, which diverges, and the box would swallow
  //: the whole scan.
  double min_zeta = 0.05;
  //: A box wider than this many images is refused rather than allocated. A
  //: mistake in zeta or sigma_M turns into gigabytes of empty shoebox
  //: otherwise, and the first sign of it should not be the machine swapping.
  std::int32_t max_images = 200;
};

//: Why a reflection got no box. Counted rather than guessed: on a ten rotation
//: sweep half the predictions produced no shoebox and there was no way to tell
//: which of these it was.
enum class BoxRejection {
  kNone,
  kNoPanel,        //: the prediction names a panel that is not there
  kNoFrame,        //: s1 and s0 are parallel, so there is no Kabsch frame
  kSmallZeta,      //: too near the rotation axis; the box would span the scan
  kNoIntersection, //: a corner of the region misses the detector plane
  kTooManyImages,  //: wider in rotation than any reflection should be
  kOffDetector,    //: clipped away entirely by the panel or the scan
};

const char *describe(BoxRejection why);

//: The bounding box of a reflection's integration region, half open, clipped
//: to the panel and the scan. Returns false if it does not intersect them.
bool integration_bbox(const Experiment &e, const Prediction &p,
                      const MaskOptions &options, std::int32_t bbox[6],
                      BoxRejection *why = nullptr);

//: How far beyond either end of the scan, in degrees, a reflection's centre
//: can lie with its box, as integration_bbox makes it, still reaching back
//: in: the rotation half-width of the widest box it keeps -- n_sigma sigma_m
//: over the smallest |zeta| it allows, and no more than half of max_images --
//: and an image more for the box's rounding out to whole images. What to give
//: PredictOptions::padding, so that the partials at the scan's ends are
//: predicted.
double prediction_padding(const MaskOptions &options, const Scan &scan);

//: A shoebox for that box, with the mask marking which voxels are inside the
//: region: Valid | Foreground inside, Valid | Background outside. Background
//: zero; values zero too, unless zero_pixels is false -- for a caller about to
//: write every one, as integration does from the frames (every voxel of a box
//: lies on a frame of the scan and on the panel: integration_bbox clamps it),
//: when they are left as they were (Voxels).
bool build_shoebox(const Experiment &e, const Prediction &p,
                   const MaskOptions &options, Shoebox *box,
                   BoxRejection *why = nullptr, bool zero_pixels = true);

//: Marks Overlapped every voxel of `box` inside the foreground of a neighbour
//: q -- under q's experiment and q's profile model, which for a reflection of
//: another lattice are not the box's own -- given q's bounding box. As DIALS's
//: 3d_threaded integrator masks a reflection's neighbours: the background then
//: leaves those voxels out, and the foreground keeps them but is flagged.
void mark_overlapped(const Experiment &e, const Prediction &q,
                     const MaskOptions &options, const std::int32_t q_bbox[6],
                     Shoebox *box);

//: Whether two reflections' foregrounds share a voxel -- each under its own
//: experiment and profile model, by the region test build_shoebox and
//: mark_overlapped use: the reflections mxi integrate --fit-overlaps fits
//: together.
bool foregrounds_meet(const Experiment &ea, const Prediction &a,
                      const MaskOptions &oa, const std::int32_t a_bbox[6],
                      const Experiment &eb, const Prediction &b,
                      const MaskOptions &ob, const std::int32_t b_bbox[6]);

} // namespace mxi
