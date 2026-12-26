"""Measure two published transit predictions in a TESS Sector 110 FFI cutout."""
import argparse
from dataclasses import asdict, dataclass
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
from zipfile import ZipFile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import requests
from astropy.io import fits


URL = ("https://mast.stsci.edu/tesscut/api/v0.1/astrocut"
       "?ra=80.85983&dec=-1.32697&y=7&x=7&units=px&sector=110")


@dataclass(frozen=True)
class Prediction:
    toi: str
    epoch_btjd: float
    period_days: float
    duration_hours: float
    expected_ppm: float


# Periods and epochs from Rabtsevich's Oct 19 ExoFOP notes. Durations
# and depths from the TESS project's Nov 7 fit to Sectors 6, 32, 98.
SIGNALS = (
    Prediction("7930.02", 3998.736, 3.182785, 1.77524, 461.53),
    Prediction("7930.01", 4000.865, 11.13274, 1.52073, 910.28),
)


def download():
    response = requests.get(URL, timeout=240)
    response.raise_for_status()
    with ZipFile(BytesIO(response.content)) as archive:
        [name] = [n for n in archive.namelist() if n.endswith(".fits")]
        return archive.read(name)


def read_data(raw):
    with fits.open(BytesIO(raw), memmap=False) as hdus:
        hdr, rows = hdus[0].header, hdus[1].data
        if (hdr["SECTOR"], hdr["CAMERA"], hdr["CCD"], hdr["BJDREFI"]) != (110, 1, 2, 2457000):
            raise ValueError("Wrong sector, detector or time reference")
        if rows["FLUX"].shape[1:] != (7, 7):
            raise ValueError("Use the specified 7 by 7 TESScut file")
        keep = ((rows["QUALITY"] == 0) & np.isfinite(rows["TIME"])
                & np.isfinite(rows["FLUX"]).all(axis=(1, 2)))
        t = rows["TIME"][keep].astype(float)
        cube = rows["FLUX"][keep].astype(float)
        metadata = dict(url=URL, release=int(hdr["DATA_REL"]), total=len(rows), used=len(t),
                        cadence_seconds=float(86400 * np.median(np.diff(t))),
                        flux_bkg_all_zero=bool(np.all(rows["FLUX_BKG"] == 0)),
                        t_min=float(t.min()), t_max=float(t.max()))
    if len(t) < 100 or not np.all(np.diff(t) > 0):
        raise ValueError("Insufficient or unordered timestamps")
    # Digest of the actual inputs, excluding volatile archive metadata.
    metadata["clean_sha256"] = sha256(t.astype("<f8").tobytes() +
                                       cube.astype("<f4").tobytes()).hexdigest()
    return t, cube, metadata


def sky_estimate(cube, radius):
    row, col = np.mgrid[-3:4, -3:4]
    return cube[:, np.hypot(row, col) >= radius].mean(axis=1)


def aperture(cube, size, sky):
    edge = (7 - size) // 2
    return cube[:, edge:7-edge, edge:7-edge].sum(axis=(1, 2)) - size**2 * sky


def distance_hours(t, pred, shift=0.0):
    p = pred.period_days
    return 24 * np.abs((t - pred.epoch_btjd - shift + p/2) % p - p/2)


def measure(t, flux, pred, *, width=5.0, degree=1, shift=0.0, profiles=None):
    """Fit a local continuum, then average the fractional deficit in each box."""
    epoch = pred.epoch_btjd + shift
    p, duration = pred.period_days, pred.duration_hours
    allowed = np.ones(len(t), dtype=bool)
    for other in SIGNALS:
        if shift or other != pred:
            allowed &= distance_hours(t, other) > 0.75 * other.duration_hours
    cadence = np.median(np.diff(t)) * 24
    start = int(np.ceil((t[0] - epoch)/p))
    stop = int(np.floor((t[-1] - epoch)/p))
    events = []
    for n in range(start, stop + 1):
        mid = epoch + n*p
        lo, hi = np.searchsorted(t, [mid - width/24, mid + width/24])
        x = (t[lo:hi] - mid) * 24
        y = flux[lo:hi]
        ok = allowed[lo:hi]
        outside = ok & (abs(x) >= 0.75 * duration)
        inside = ok & (abs(x) <= duration/2)
        event = dict(cycle=n, mid_btjd=round(mid, 7), count=int(inside.sum()), ppm=None)
        events.append(event)
        sides = min((outside & (x < 0)).sum(), (outside & (x > 0)).sum())
        if inside.sum()*cadence < duration/2 or sides*cadence < 0.75:
            continue
        design = np.vander(x, degree + 1)
        for _ in range(3):
            model = design @ np.linalg.lstsq(design[outside], y[outside], rcond=None)[0]
            res = y - model
            center = np.median(res[outside])
            scale = 1.4826 * np.median(abs(res[outside] - center))
            outside &= abs(res - center) <= 4.5 * scale
        if outside.sum() <= degree + 1:
            continue
        model = design @ np.linalg.lstsq(design[outside], y[outside], rcond=None)[0]
        deficit = 1e6 * (1 - y/model)
        event["ppm"] = float(deficit[inside].mean())
        if profiles is not None:
            # Display only retained baseline samples and the entire protected center.
            show = outside | (ok & (abs(x) < 0.75 * duration))
            profiles.append((x[show], -deficit[show]))
    return events


def valid_depths(events):
    return np.asarray([e["ppm"] for e in events if e["ppm"] is not None])


def sideband_check(t, cube):
    """A stress test for unflagged outliers in the baseline of A's second event."""
    row, col = np.mgrid[-3:4, -3:4]
    sky = np.median(cube[:, np.hypot(row, col) >= 3], axis=1)
    flux = aperture(cube, 3, sky)
    pred = SIGNALS[0]
    hours = abs(t - (pred.epoch_btjd + 110*pred.period_days))*24
    inside = hours < pred.duration_hours/2
    outside = (hours >= pred.duration_hours) & (hours <= 4)
    ppm = 1e6 * (flux / np.median(flux[hours <= 4]) - 1)
    worst = np.flatnonzero(outside)[np.argsort(ppm[outside])[:2]]
    return dict(mean_ppm=float(ppm[outside].mean() - ppm[inside].mean()),
                median_ppm=float(np.median(ppm[outside]) - np.median(ppm[inside])),
                lowest_two_btjd=t[worst].tolist(), lowest_two_ppm=ppm[worst].tolist())


def phase_controls(t, flux, pred, depths):
    """Matched event counts, real cadence gaps and local baseline noise."""
    null, injected, medians, injected_medians = [], [], [], []
    d = pred.duration_hours
    # Step through trial phases at ten-minute intervals. Neighbors are correlated.
    for shift in np.arange(2*d/24, pred.period_days - 2*d/24, 10/1440):
        ds = valid_depths(measure(t, flux, pred, shift=shift))
        if len(ds) != len(depths):
            continue
        null.append(ds.mean())
        medians.append(np.median(ds))
        distance = distance_hours(t, pred, shift)
        profile = np.clip((d/2 - distance)/(0.10*d), 0, 1)
        test_flux = flux * (1 - pred.expected_ppm * 1e-6 * profile)
        recover = valid_depths(measure(t, test_flux, pred, shift=shift))
        injected.append(recover.mean())
        injected_medians.append(np.median(recover))
    null = np.asarray(null)
    injected = np.asarray(injected)
    medians = np.asarray(medians)
    injected_medians = np.asarray(injected_medians)
    if len(null) < 10:
        raise ValueError("Too few matched phase controls")
    q99 = float(np.quantile(null, 0.99))
    robust_q99 = float(np.quantile(medians, 0.99))
    result = dict(count=len(null), mean_ppm=float(null.mean()), std_ppm=float(null.std()),
                  min_ppm=float(null.min()), max_ppm=float(null.max()), q99_ppm=q99,
                  at_least_observed=int((null >= depths.mean()).sum()),
                  injected_median_increment_ppm=float(np.median(injected - null)),
                  injected_fraction_above_q99=float((injected > q99).mean()),
                  median_stat_min_ppm=float(medians.min()),
                  median_stat_max_ppm=float(medians.max()),
                  median_stat_q99_ppm=robust_q99,
                  median_stat_at_least_observed=int((medians >= np.median(depths)).sum()),
                  median_stat_injected_fraction_above_q99=float((injected_medians > robust_q99).mean()))
    return result, medians


def analyze(t, cube, pred):
    sky = sky_estimate(cube, 3.6)
    flux = aperture(cube, 5, sky)
    profiles = []
    events = measure(t, flux, pred, profiles=profiles)
    depths = valid_depths(events)
    if len(depths) < 2:
        raise ValueError("Need at least two covered events")
    loo = (depths.sum() - depths) / (len(depths) - 1)

    def estimate(values, **kwargs):
        return float(valid_depths(measure(t, values, pred, **kwargs)).mean())

    controls, medians = phase_controls(t, flux, pred, depths)
    result = dict(prediction=asdict(pred), events=events, mean_ppm=float(depths.mean()),
                  median_ppm=float(np.median(depths)),
                  leave_one_out_ppm=[float(loo.min()), float(loo.max())],
                  aperture_ppm={str(a): estimate(aperture(cube, a, sky)) for a in (3, 5, 7)},
                  sky_radius_ppm={str(r): estimate(aperture(cube, 5, sky_estimate(cube, r)))
                                  for r in (3.0, 3.6, 4.0)},
                  linear_window_ppm={str(w): estimate(flux, width=w) for w in (4, 5, 6)},
                  quadratic_ppm=estimate(flux, degree=2),
                  raw_no_sky_ppm=estimate(aperture(cube, 5, 0)),
                  controls=controls)
    return result, profiles, medians


def draw(runs, path):
    plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.edgecolor": "#b7c2ca", "text.color": "#142838",
                         "axes.labelcolor": "#334d60", "xtick.color": "#405468",
                         "ytick.color": "#405468"})
    fig, axes = plt.subplots(2, 2, figsize=(12.4, 7.55),
                             gridspec_kw={"height_ratios": [1.5, 1]})
    fig.subplots_adjust(left=.09, right=.975, bottom=.145, top=.78, wspace=.235, hspace=.54)
    fig.text(.09, .929, "TIC 4206066   /   TESS SECTOR 110", fontsize=11, color="#49647a", weight="bold")
    fig.text(.09, .865, "Two dips in brightness at the predicted transit times", fontsize=21, weight="bold")
    for j, ((result, profiles, medians), color) in enumerate(zip(runs, ("#007672", "#b94726"))):
        pred = SIGNALS[j]
        top, bottom = axes[:, j]
        top.set_title(f"TOI-{pred.toi}    ·    {pred.period_days:.4f} days    ·    {len(profiles)} events",
                      loc="left", fontsize=13, weight="bold", color=color, pad=10)
        x = np.concatenate([p[0] for p in profiles])
        y = np.concatenate([p[1] for p in profiles])
        centers = np.arange(-2.9, 3.0, .2)
        vals = [y[(x >= c-.1) & (x < c+.1)] for c in centers]
        means = [v.mean() for v in vals]
        errs = [v.std(ddof=1)/np.sqrt(len(v)) for v in vals]
        half = pred.duration_hours/2
        top.axvspan(-half, half, color=color, alpha=.08)
        top.axhline(0, color="#8e9ba4", ls="--", lw=.9)
        top.errorbar(centers, means, yerr=errs, fmt="o", ms=4.5, color=color, lw=1.1)
        top.set(xlim=(-3, 3), xlabel="Hours from predicted midpoint", ylabel="Relative flux (ppm)")
        obs = result["median_ppm"]
        bottom.hist(medians, bins=26, color="#9db0c1", edgecolor="white", linewidth=.7)
        bottom.axvline(obs, color=color, lw=2)
        bottom.set_xlim(medians.min() - 40, max(obs, medians.max()) * 1.13)
        bottom.text(obs, .85, f"{obs:,.0f} ppm   ", transform=bottom.get_xaxis_transform(),
                    color=color, weight="bold", ha="right", va="center")
        bottom.set(xlabel="Median event depth (ppm)", ylabel="Phase shifts")
    fig.text(.09, .065, "Top   Shading marks the predicted transit. Points show 12-minute means with within-bin standard errors.",
             fontsize=10, color="#405468")
    fig.text(.09, .038, "Bottom   Gray bars show overlapping phase controls. Colored lines mark the measured depths. Neither signal establishes a planet.",
             fontsize=10, color="#405468")
    fig.savefig(path, dpi=165)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fits", type=Path, help="Use a local copy of the specified MAST FITS cutout")
    parser.add_argument("--output", type=Path, default=Path("."))
    parser.add_argument("--verify", type=Path, help="Compare clean inputs, depths and controls to a saved result")
    args = parser.parse_args()
    reference = json.loads(args.verify.read_text(encoding="utf-8")) if args.verify else None
    t, cube, metadata = read_data(args.fits.read_bytes() if args.fits else download())
    runs = [analyze(t, cube, pred) for pred in SIGNALS]
    report = {"data": metadata, "sideband_check": sideband_check(t, cube),
              "signals": [run[0] for run in runs]}
    if reference is not None:
        if metadata["clean_sha256"] != reference["data"]["clean_sha256"]:
            raise ValueError("The selected data differ from the saved run")
        for current, old in zip(report["signals"], reference["signals"], strict=True):
            np.testing.assert_allclose(valid_depths(current["events"]), valid_depths(old["events"]), atol=0.01)
            np.testing.assert_allclose(current["mean_ppm"], old["mean_ppm"], atol=0.01)
            np.testing.assert_allclose(current["median_ppm"], old["median_ppm"], atol=0.01)
            for key, value in old["controls"].items():
                np.testing.assert_allclose(current["controls"][key], value, atol=1e-5)
        print("Verified selected cadences, individual and mean depths, phase controls and injections.")
    args.output.mkdir(parents=True, exist_ok=True)
    draw(runs, args.output / "transits.png")
    text = json.dumps(report, indent=2, allow_nan=False)
    (args.output / "tic4206066-results.json").write_text(text + "\n", encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
