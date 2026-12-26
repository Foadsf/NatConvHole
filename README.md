# How much heat passes a slot in a wall?

Natural convection through a slot in a vertical wall between a warm and a cold chamber, in two dimensions: gravity, moving air, conduction and viscous diffusion. Slots from 1 mm to 200 mm, computed with OpenFOAM and Elmer from one parametric model, and checked at the lower end with the mesh-free solver pdae-asymp.

**[Read the paper](paper/slot-in-a-wall.md)** ([PDF](paper/slot-in-a-wall.pdf))

![Temperature and streamlines at four slot heights](paper/figures/fields.png)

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
| `data/` | the numbers behind the paper: `steady.csv`, the time series `transient_*.csv`, `late_means.csv`, `pdae_asymp.csv`, and the fields of the first figure |
| `scripts/` | the runs (`slot.py`, `sweep.py`, `transient.py`), the mesh-free side (`pdae_study.py`, `spectral_slot.py`) and `figures.py` |
| `system/` | the first OpenFOAM attempt at this problem, kept as it was; the paper does not use it |

## Run it

The runs with OpenFOAM and Elmer need [Elmer Studio](https://github.com/AltElmer/ElmerStudio) with the changes of [this pull request](https://github.com/AltElmer/ElmerStudio/pull/48). Set `ES_ROOT` to its folder.

```console
$ python scripts/slot.py openfoam D=10[mm] cells=1.5
$ python scripts/slot.py elmer D=10[mm]
$ python scripts/transient.py 200 1.5 20 3 200 250 5
$ python scripts/figures.py fields grid heat history
```

The model is also in Elmer Studio itself, as *Slot in a wall* in the Application Libraries, and in pdae-asymp as [a tutorial](https://github.com/Foadsf/pdae-asymp/pull/4).

## License

CC0 1.0, see [LICENSE](LICENSE).
