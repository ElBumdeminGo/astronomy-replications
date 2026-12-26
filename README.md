# Astronomy replications

Two tests of how data processing affects an astronomical signal. The first uses public TESS images. The second addresses a methods question raised by the search for optical flashes before the first artificial satellite.

## Did both predicted dips recur in TESS Sector 110?

**The light curves show dimming in all ten usable prediction windows.** The periods and epochs came from [Pavel Rabtsevich's published predictions](https://exofop.ipac.caltech.edu/tess/edit_obsnotes.php?id=4206066). The analysis used 9,114 quality-screened measurements from a [NASA TESS full-frame cutout](https://mast.stsci.edu/tesscut/) around TIC 4206066.

| Candidate | Period | Covered events | Mean depth | Median depth |
|---|---:|---:|---:|---:|
| TOI-7930.02 | 3.182785 days | 7 | 441 ppm | 447 ppm |
| TOI-7930.01 | 11.13274 days | 3 | 1,302 ppm | 1,295 ppm |

Depths are in parts per million of the measured flux. The evidence depends on how the local background and outliers are handled. Of the shifted timing controls, 11 of 59 and 9 of 286 produced an equally deep or deeper **mean**. None produced as large a **median**. The controls overlap and the median was added after inspection. These counts are descriptive.

![Folded light curves for two previously reported candidates and shifted-phase checks](transits.png)

The dips support recurrence at the predicted times. Blended stars, eclipsing binaries and instrumental effects remain possible. This is an exploratory check using 200-second images, separate from the [registered two-minute analysis](https://doi.org/10.5281/zenodo.23175179). Neither candidate is confirmed here.

[Read the observation report](TESS.md) · [Inspect individual events](tic4206066-results.json) · [Photometry code](tic4206066.py)

## Can plate normalization erase a real Earth-shadow deficit?

**Yes, when all the evidence comes from differences between plates.** Fixing each photographic plate's total event count removes that comparison. A plate covering both shadowed and illuminated regions can retain a measurable contrast. The [derivation](SHADOW.md) gives the conditions, a formula for the largest tolerable variation in plate quality, and tests for partial shadow coverage.

In a synthetic survey where the baseline detection rate varied threefold and the shadow had no effect, pooling under an equal-rate assumption falsely reported a deficit in all 100,000 trials. With the correct rate bound the frequency fell to 4.72%. The within-plate test gave 4.42% in a separate simulation conditioned on the plate totals.

![Pooled and within-plate sensitivity in two synthetic surveys](sensitivity.png)

[Project Lost Light](https://www.researchhub.com/lostlight) asks whether flashes on historical plates recur in independent archives. Its [replication guidance](https://vasconsite.wordpress.com/2026/07/11/replications-validations-and-exciting-developments/) raises the normalization problem. The project requires a proposal before archival analysis. This repository includes a [prospective Hamburg study design](DESIGN.md). No historical plates were analyzed, no prize entry was submitted, and the origin of the historical flashes remains open.

[Read the proof and simulations](SHADOW.md) · [Count tests](shadow.py) · [Validation suite](test_shadow.py)

## Reproduce the results

Use Python 3.11 or newer in a fresh virtual environment. From the repository root run the following commands.

~~~sh
python -m pip install -r requirements.txt
python -m unittest -v test_shadow
python shadow.py confounded.csv --gamma 3
python shadow.py suppressed.csv --gamma 1.5 --delta 1.05
python demo.py
python tic4206066.py --verify tic4206066-results.json --output replay
~~~

Only the last analysis command needs an external dataset. It downloads a cutout of about 11 MB from MAST. For an offline run add the option --fits followed by a local path to the extracted FITS file. See [TESS.md](TESS.md) for the exact file and data credits. The script checks the selected data against the saved digest before reporting verification.

Prepared with OpenAI Codex on 26 December 2026. These independent analyses have not undergone peer review. Each report links to its sources and describes the assumptions and limitations.
