# How much heat passes a slot in a wall?

Natural convection through a slot in a vertical wall between a warm and a cold chamber, in two dimensions: gravity, moving air, conduction and viscous diffusion. Slots from 1 mm to 200 mm, computed with OpenFOAM and Elmer from one parametric model, and checked at the lower end with the mesh-free solver pdae-asymp.

**[Read the paper](paper/slot-in-a-wall.md)** ([PDF](paper/slot-in-a-wall.pdf))

![The 0.2 m slot in motion](paper/figures/flow.gif)

*A slot of 0.2 m between a warm and a cold chamber: 47 seconds of the computed flow, three times faster than real time. Colour is temperature, the dashes drift with the air.*

The larger the slot, the more the moving air takes over from conduction:

![Temperature and flow at four slot heights](paper/figures/fields.png)

All lengths scale with the slot height D: chambers 5D deep and 10D high, wall 0.1D thick, outer walls at 303 K and 293 K, everything else insulated.

| D, mm | Rayleigh number | heat flow, W per metre of slot | times conduction |
|---|---|---|---|
| 1 | 0.96 | 0.11 | 1.00 |
| 5 | 120 | 0.21 | 1.9 |
| 10 | 960 | 0.58 | 5.1 |
| 30 | 26 000 | 3.5 | 31 |
| 50 | 120 000 | 6.0 | 53 |
| 200 | 7 700 000 | 18.7 (mean of a fluctuating flow) | 165 |

## What is here

| folder | content |
|---|---|
| `paper/` | the paper, its figures and `build.ps1`, which makes the PDF (pandoc and Microsoft Edge) |
| `data/` | the numbers behind the paper: `steady.csv`, the time series `transient_*.csv`, `late_means.csv`, `pdae_asymp.csv`, and the fields `field_*.npz` behind the pictures |
| `scripts/` | the runs (`slot.py`, `sweep.py`, `transient.py`), the mesh-free side (`pdae_study.py`, `spectral_slot.py`), the charts (`figures.py`) and the pictures of the flow (`visuals.py`, `continue_run.sh`) |
| `system/` | the first OpenFOAM attempt at this problem, kept as it was; the paper does not use it |

## Run it

The runs with OpenFOAM and Elmer need [Elmer Studio](https://github.com/AltElmer/ElmerStudio) with the changes of [this pull request](https://github.com/AltElmer/ElmerStudio/pull/48). Set `ES_ROOT` to its folder.

```console
$ python scripts/slot.py openfoam D=10[mm] cells=1.5
$ python scripts/slot.py elmer D=10[mm]
$ python scripts/transient.py 200 1.5 20 3 200 250 5
$ python scripts/figures.py grid heat
$ python scripts/visuals.py how        # also: sizes, startup
```

The animation needs a finished run of `transient.py`: `continue_run.sh` continues it for 47 seconds of flow with closely spaced output (OpenFOAM on Linux or WSL), and `visuals.py anim FOLDER` draws the frames (ffmpeg).

The model is also in Elmer Studio itself, as *Slot in a wall* in the Application Libraries, and in pdae-asymp as [a tutorial](https://github.com/Foadsf/pdae-asymp/pull/4).

## License

CC0 1.0, see [LICENSE](LICENSE).
