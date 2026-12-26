# Did the predicted dimming of TIC 4206066 recur?

**Yes, in the available Sector 110 images.** Each of seven covered windows for the 3.18-day signal and three for the 11.13-day signal showed a drop in brightness. The median depths were **447 and 1,295 parts per million (ppm)**. The second dip is deeper than the earlier 910 ppm estimate. Its precise depth merits a check against the two-minute photometry.

This exploratory analysis tests the timing predictions for two previously reported candidates. It establishes neither a planetary origin nor which star is dimming. It does not execute [Pavel Rabtsevich's registered two-minute test](https://doi.org/10.5281/zenodo.23175179). The independent measurements here use full-frame images sampled about every 200 seconds.

![Two phase-folded light curves with the predicted transit windows shaded, above histograms of median depths at alternative phases](transits.png)

## Predictions and coverage

The epochs and periods came from [Rabtsevich's October 19, 2026 observing notes](https://exofop.ipac.caltech.edu/tess/edit_obsnotes.php?id=4206066). The durations and prior depths came from the [TESS project's November 7 fit](https://exofop.ipac.caltech.edu/tess/target.php?id=4206066&json) to sectors 6, 32 and 98. Neither timing nor duration was optimized on Sector 110. Times are in BTJD, the barycentric Julian date on the TDB scale minus 2,457,000.

| Signal | TOI | Epoch (BTJD) | Period (days) | Duration (h) | Earlier depth (ppm) | Measured depths in time order (ppm) |
|---|---|---:|---:|---:|---:|---|
| A | 7930.02 | 3998.736 | 3.182785 | 1.77524 | 462 | 237, 540, 519, 447, gap, 378, 429, 539 |
| B | 7930.01 | 4000.865 | 11.13274 | 1.52073 | 910 | 1,342, 1,271, 1,295 |

The good observations span BTJD 4345.50258 to 4370.67277. The author's protocol anticipates nine A windows. Eight centers fell in the observed span. The one at 4358.390705 had zero usable points and the next after the eight, 4371.121845, fell outside the data. The three B events contain 21, 26 and 25 usable in-transit samples.

## Extraction and checks

1. From [NASA TESS Sector 110 at MAST](https://archive.stsci.edu/tess/bulk_downloads/bulk_downloads_ffi-tp-lc-dv.html), use the [7 × 7 TESScut file](https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra=80.85983&dec=-1.32697&y=7&x=7&units=px&sector=110) at RA 80.85983°, Dec −1.32697°, camera 1, CCD 2, release 148. Keep the 9,114 of 10,602 rows with zero quality flags and finite time and flux. Use the supplied frame timestamps without a further target-specific correction. This is a test of windows, with no claim to minute-level timing.
2. The archived background column contains only zeros. Initially, summing the central 5 × 5 pixels without estimating the sky produced unstable mean depths of 616 and 5,100 ppm. The mean of 12 corner pixels at radius ≥3.6 pixels varied between 159 and 427 electrons per second per pixel. Subtracting this estimate per pixel at each cadence was an exploratory correction.
3. For each predicted midpoint, fit a line to the surrounding five hours on each side. Exclude ±0.75 transit durations around both signals, then clip the baseline residuals three times at 4.5 scaled median absolute deviations. Require at least 45 minutes of baseline data on each side before clipping and half the nominal transit coverage. Keep all usable in-transit points. Measure the mean fractional deficit from the fitted line within half a transit duration on either side of the center.
4. Average depths with equal event weights. Check the sensitivity to dropping individual events and changing the extraction. The median across events was added after extreme points appeared in the phase controls. The plot shows that robustness check. The 12-minute bins pool individual measurements and omit rejected baseline samples. Error bars show within-bin scatter divided by the square root of the sample count and exclude correlated noise.

| Mean depth check, in ppm | A | B |
|---|---:|---:|
| Central 5 × 5 pixels | 441 | 1,302 |
| Drop one event at a time | 425–475 | 1,283–1,318 |
| Central 3 × 3 or 7 × 7 pixels | 397–467 | 1,267–1,321 |
| Change sky radius to 3 or 4 pixels | 364–491 | 1,272–1,382 |
| Linear baseline over ±4 or ±6 hours | 422–433 | 1,312–1,321 |
| Quadratic baseline over ±5 hours | 430 | 1,328 |

**Why clipping matters.** Two unflagged samples at BTJD 4348.755087 and 4348.757401 fell about 28% and 7% below the local 3 × 3 aperture flux. They occur in the baseline before A's second event. With a median outer-ring sky estimate and baseline from one duration to four hours on each side, a simple mean comparison gives −4,606 ppm, while medians give +504 ppm. The fitted, clipped baseline gives +540 ppm with the main aperture. This sensitivity shows why zero quality flags alone are insufficient.

## Can other phases produce the same dips?

Shift the predicted centers together through one period in 10-minute steps, staying at least two durations from the original phase. Mask both actual prediction windows and retain shifts with the same number of usable events. Neighboring trials overlap. Counts are descriptive and cannot be read as independent false-alarm probabilities.

| Control statistic | A | B |
|---|---:|---:|
| Shifts with mean at least as deep as observed | 11 / 59 | 9 / 286 |
| Shifts with median at least as deep as observed | 0 / 59 | 0 / 286 |
| Deepest shifted median (ppm) | 249 | 584 |
| Observed median (ppm) | 447 | 1,295 |

Extreme dips near BTJD 4360.28 and 4358.91 inflated multiple overlapping control means. The medians provide evidence for recurrence across events, although the choice of this statistic was exploratory.

As a sensitivity check, inject trapezoidal dips into the extracted flux at those same control phases with the earlier depths, fixed durations and 10% ingress and egress. The median increment in the mean depth was 414 ppm for A and 831 ppm for B. Using the corresponding unmodified control distribution's 99th percentile as a threshold, only 17% and 3% of injections cleared it using the mean, compared with 98% and 100% using the median. This checks extraction of a fixed signal in the observed noise. It does not model blending, unknown transit timing variations, or pixel-level systematics.

## Reproduce

Use Python 3.11 or newer in a clean environment. The command downloads the cutout into memory, compares the selected times and pixel values, depths and control results with [the saved run](tic4206066-results.json), and writes a fresh plot and JSON into the output directory.

```sh
python -m pip install numpy astropy matplotlib requests
python tic4206066.py --verify tic4206066-results.json --output replay
```

For offline use, extract the FITS file from the linked TESScut ZIP and pass its path with `--fits`. The script hashes the selected timestamps and flux values, so new archive processing or different source pixels will trigger a mismatch even if file names agree.

This work uses data collected by the NASA TESS mission, funded through the NASA Explorer Program, and made available by the Mikulski Archive for Space Telescopes. Cutouts were produced with [TESScut](https://mast.stsci.edu/tesscut/) using [Brasseur et al. (2019)](https://ui.adsabs.harvard.edu/abs/2019ascl.soft05007B/abstract). The candidate discovery and original interpretation belong to [Rabtsevich (2026)](https://doi.org/10.5281/zenodo.22967456).
