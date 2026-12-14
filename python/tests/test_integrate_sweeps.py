"""mxi_integrate on several sweeps: each integrated alone, the tables and the
models joined.

The 300 image insulin sweep split at image 150 into two experiments -- each its
own beam, detector, goniometer, scan, image set, and crystal, the crystal being
scan-varying and so cut at its 150th point -- and the reflections given the id
of the half their frame is in. Integrated with the profile model given, each
row's id must match its frame, each sweep must have its own profile model, and a
reflection well inside either half must sum to exactly what the sweep integrated
whole gives it: summation depends on the box and the background, not on the
reference profiles, so a difference would be a sweep's geometry -- its angles
above all -- wrong. Needs MXI_INTEGRATE, MXI_POSTREFINE_EXPT and
MXI_POSTREFINE_REFL. A reflection fitted with its neighbours, as by default
since 6 November, has its sum corrected by their fitted counts, which follow
each sweep's own reference profiles: those are left out of the comparison, as
are those whose box overlaps, in the sweep whole, a box of the other half -- a
neighbour masked out of the background there, absent from the half.
"""

import copy
import json
import os
import subprocess

import numpy as np
import pytest

from mxeq import refl

BINARY = os.environ.get("MXI_INTEGRATE")
SYMMETRY = os.environ.get("MXI_SYMMETRY")
EXPT = os.environ.get("MXI_POSTREFINE_EXPT")
REFL = os.environ.get("MXI_POSTREFINE_REFL")
needs = pytest.mark.skipif(
    not (BINARY and EXPT and REFL),
    reason="set MXI_INTEGRATE, MXI_POSTREFINE_EXPT, MXI_POSTREFINE_REFL",
)
SPLIT = 150
PROFILE = ["--sigma-b", "0.0273", "--sigma-m", "0.1286", "--threads", "2"]


def split(tmp_path):
    e = json.load(open(EXPT))
    n = e["scan"][0]["image_range"][1]
    out = copy.deepcopy(e)
    for k in ("beam", "detector", "goniometer", "scan", "imageset", "crystal"):
        out[k] = [copy.deepcopy(e[k][0]), copy.deepcopy(e[k][0])]
    out["experiment"] = [
        copy.deepcopy(e["experiment"][0]),
        copy.deepcopy(e["experiment"][0]),
    ]
    for i, (lo, hi) in enumerate(((0, SPLIT), (SPLIT, n))):
        s = out["scan"][i]
        s["image_range"] = [lo + 1, hi]
        for key, values in s["properties"].items():
            if isinstance(values, list) and len(values) == n:
                s["properties"][key] = values[lo:hi]
        out["imageset"][i]["single_file_indices"] = list(range(lo, hi))
        c = out["crystal"][i]
        c["A_at_scan_points"] = c["A_at_scan_points"][lo : hi + 1]
        x = out["experiment"][i]
        for k in ("beam", "detector", "goniometer", "scan", "imageset", "crystal"):
            x[k] = i
        x["identifier"] = f"half-{i}"
    out.pop("profile", None)
    json.dump(out, open(tmp_path / "two.expt", "w"))
    t = refl.load(REFL)
    z = np.asarray(t.columns["xyzobs.px.value"], float).reshape(-1, 3)[:, 2]
    t.columns["id"] = (z >= SPLIT).astype(np.int32)
    t.types["id"] = "int"
    t.identifiers = {0: "half-0", 1: "half-1"}
    refl.write(str(tmp_path / "two.refl"), t)


def integrate(tmp_path, expt, reflections, name, *extra):
    run = subprocess.run(
        [
            BINARY,
            expt,
            reflections,
            *PROFILE,
            *extra,
            "-o",
            name + ".refl",
            "--output-expt",
            name + ".expt",
        ],
        capture_output=True,
        text=True,
        cwd=tmp_path,
    )
    assert run.returncode == 0, run.stderr + run.stdout[-2000:]
    return (
        refl.load(str(tmp_path / (name + ".refl"))),
        json.load(open(tmp_path / (name + ".expt"))),
        run.stdout,
    )


def lost_neighbours(t):
    """The reflections, keyed as compared, whose box in the whole sweep's table
    overlaps the box of a reflection in the other half."""
    hkl = np.asarray(t.columns["miller_index"]).reshape(-1, 3)
    z = np.asarray(t.columns["xyzcal.px"], float).reshape(-1, 3)[:, 2]
    bb = np.asarray(t.columns["bbox"]).reshape(-1, 6)
    first = z < SPLIT
    crossing = np.flatnonzero(
        (first & (bb[:, 5] > SPLIT)) | (~first & (bb[:, 4] < SPLIT))
    )
    touched = np.zeros(len(z), bool)
    for n in crossing:
        c = bb[n]
        overlap = (
            (bb[:, 0] < c[1])
            & (c[0] < bb[:, 1])
            & (bb[:, 2] < c[3])
            & (c[2] < bb[:, 3])
            & (bb[:, 4] < c[5])
            & (c[4] < bb[:, 5])
        )
        touched |= overlap & (first != first[n])
    return {(tuple(h), round(float(zz), 1)) for h, zz in zip(hkl[touched], z[touched])}


@needs
def test_two_sweeps_integrate_as_the_sweep_whole_does(tmp_path):
    split(tmp_path)
    whole, _, _ = integrate(tmp_path, EXPT, REFL, "whole")
    two, models, out = integrate(
        tmp_path,
        str(tmp_path / "two.expt"),
        str(tmp_path / "two.refl"),
        "two",
        "--save-profiles",
        "p.txt",
    )
    # A profile file a sweep, its index before the extension.
    assert (tmp_path / "p_0.txt").stat().st_size > 0 and (
        tmp_path / "p_1.txt"
    ).stat().st_size > 0
    assert not (tmp_path / "p.txt").exists()
    assert "Integrating 2 experiments" in out
    # Each sweep's own run says its figures, not the scratch files it writes
    # inside the program (item 77): only the whole's line names a file.
    assert ".sweep0." not in out and ".sweep1." not in out, out
    assert out.count("Integrated ") == 2, out
    assert len(models["experiment"]) == 2 and len(models["crystal"]) == 2
    assert [x["profile"] for x in models["experiment"]] == [0, 1]
    assert [x["scan"] for x in models["experiment"]] == [0, 1]
    assert two.identifiers == {0: "half-0", 1: "half-1"}
    ids = np.asarray(two.columns["id"]).ravel()
    # Each row's image set is its experiment's in the joined list, as
    # dials.image_viewer reads it -- not every sweep's spots on the first.
    imageset_ids = np.asarray(two.columns["imageset_id"]).ravel()
    for i, x in enumerate(models["experiment"]):
        assert set(imageset_ids[ids == i].tolist()) == {x["imageset"]}
    zc = np.asarray(two.columns["xyzcal.px"], float).reshape(-1, 3)[:, 2]
    # Each sweep's boxes in its own images. A reflection centred across the
    # split is a partial of both, each its own sweep's: integration predicts
    # past a scan's ends, for the partials there (docs/integration.md, "The
    # ends of the scan"), and each half is a scan. Under a half recorded.
    bb = np.asarray(two.columns["bbox"]).reshape(-1, 6)
    part = np.asarray(two.columns["partiality"], float).ravel()
    assert np.all(bb[ids == 0, 5] <= SPLIT) and np.all(bb[ids == 1, 4] >= SPLIT)
    across = ((ids == 0) & (zc > SPLIT)) | ((ids == 1) & (zc < SPLIT))
    assert across.sum() > 0 and np.all(part[across] < 0.5)
    assert not os.path.exists(
        tmp_path / "two.refl.sweep0.refl"
    )  # the parts tidied away

    # Inside either half, well away from the split and the ends: the same sum.
    def keyed(t):
        hkl = np.asarray(t.columns["miller_index"]).reshape(-1, 3)
        z = np.asarray(t.columns["xyzcal.px"], float).reshape(-1, 3)[:, 2]
        bb = np.asarray(t.columns["bbox"]).reshape(-1, 6)
        flags = np.asarray(t.columns["flags"]).astype(np.int64)
        s = np.asarray(t.columns["intensity.sum.value"], float)
        inside = (
            ((bb[:, 5] <= SPLIT - 2) | (bb[:, 4] >= SPLIT + 2))
            & (bb[:, 4] >= 2)
            & (bb[:, 5] <= 298)
        )
        good = inside & ((flags & (1 << 8)) != 0)
        # A reflection fitted with its neighbours (the default since 6
        # November) has its summed intensity corrected by their fitted counts,
        # which follow the reference profiles -- each sweep's own, learned from
        # its half -- so its sum is no longer the box's and the background's
        # alone, anywhere in the sweep. Those fitted alone still are (13
        # November: up to 1.68 apart, unfiltered).
        if "profile.fitted_together" in t.columns:
            together = np.asarray(t.columns["profile.fitted_together"]).ravel()
            good &= together == 0
        return {
            (tuple(h), round(float(zz), 1)): v
            for h, zz, v, g in zip(hkl, z, s, good)
            if g
        }

    a, b = keyed(whole), keyed(two)
    # And those whose box, integrated whole, overlaps a box of the other half:
    # a neighbour whose foreground is masked out of its background there, and
    # which split from it is not there at all. Such boxes reach back across
    # the split by as much as 21 images: on Graeme's run all 24 sums that
    # still differed, by up to 1.30, were these, their own boxes the same
    # (13 November). Only boxes that cross the split can reach the other half.
    lost = lost_neighbours(whole)
    common = sorted((set(a) & set(b)) - lost)
    assert len(common) > 0.9 * min(len(a), len(b))
    x = np.array([a[k] for k in common])
    y = np.array([b[k] for k in common])
    assert np.allclose(x, y, rtol=1e-9, atol=1e-9), np.max(np.abs(x - y))

    # Symmetry from the two pooled: the same space group as from the whole.
    if SYMMETRY:
        groups = []
        for name in ("whole", "two"):
            run = subprocess.run(
                [
                    SYMMETRY,
                    name + ".expt",
                    name + ".refl",
                    "--output-refl",
                    name + "_sym.refl",
                    "--output-expt",
                    name + "_sym.expt",
                ],
                capture_output=True,
                text=True,
                cwd=tmp_path,
            )
            assert run.returncode == 0, run.stderr
            e = json.load(open(tmp_path / (name + "_sym.expt")))
            groups.append({c["space_group_hall_symbol"] for c in e["crystal"]})
            if name == "two":
                assert "2 sweeps, pooled" in run.stdout
                assert len(e["experiment"]) == 2
        assert groups[0] == groups[1] and len(groups[1]) == 1


@needs
def test_two_sweeps_carried_through_integrate_as_without_them(tmp_path):
    # dials/dials#1029 (docs/multi-lattice.md, stage 2): each sweep's own
    # crystal-less experiment carried in front of the lattices, its unindexed
    # spots its own, as mxi_index --keep-sweeps writes them. Integrated a run
    # a sweep, the same table as without them -- the lattices' ids two on --
    # and the sweeps' experiments carried in their places, crystal-less, with
    # no reflections.
    split(tmp_path)
    e = json.load(open(tmp_path / "two.expt"))
    kept = copy.deepcopy(e)
    sweeps = []
    for i in (0, 1):
        x = copy.deepcopy(e["experiment"][i])
        x["crystal"] = None
        x["identifier"] = f"sweep-{i}"
        sweeps.append(x)
    kept["experiment"] = sweeps + e["experiment"]
    json.dump(kept, open(tmp_path / "kept.expt", "w"))
    t = refl.load(str(tmp_path / "two.refl"))
    ids = np.asarray(t.columns["id"]).copy()
    unindexed = np.all(
        np.asarray(t.columns["miller_index"]).reshape(-1, 3) == 0, axis=1
    )
    t.columns["id"] = np.where(unindexed, ids, ids + 2).astype(np.int32)
    t.identifiers = {0: "sweep-0", 1: "sweep-1", 2: "half-0", 3: "half-1"}
    refl.write(str(tmp_path / "kept.refl"), t)
    plain, _, _ = integrate(tmp_path, "two.expt", "two.refl", "plain")
    carried, expt, out = integrate(tmp_path, "kept.expt", "kept.refl", "carried")
    assert "2 sweeps" in out
    assert [x.get("crystal") is None for x in expt["experiment"]] == [
        True,
        True,
        False,
        False,
    ]
    assert [x["identifier"] for x in expt["experiment"]] == [
        "sweep-0",
        "sweep-1",
        "half-0",
        "half-1",
    ]
    assert carried.nrows == plain.nrows
    assert np.array_equal(
        np.asarray(carried.columns["id"]), np.asarray(plain.columns["id"]) + 2
    )
    for k in plain.columns:
        if k == "id":
            continue
        a, b = np.asarray(plain.columns[k]), np.asarray(carried.columns[k])
        assert np.array_equal(a, b, equal_nan=a.dtype.kind == "f"), k
