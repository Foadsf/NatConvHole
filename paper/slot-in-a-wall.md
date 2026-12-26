# How much heat passes a slot in a wall?

*Natural convection between a warm and a cold chamber, in two dimensions, with OpenFOAM, Elmer and pdae-asymp*

Foad S. Farimani, December 2026

## Summary

An insulated wall separates warm air from cold air. It has a slot. Warm air leaves through the upper half of the slot, cold air returns through the lower half. This paper computes the heat that passes, in two dimensions, for slots from 1 mm to 200 mm high. OpenFOAM (finite volumes) covers the whole range, Elmer (finite elements) the slots up to 20 mm. A third program, pdae-asymp (polynomials without a mesh), only checks weak flow in a simplified shape, against a reference of its own. The three share no code.

With all lengths in proportion to the slot height $D$ and a temperature difference of 10 K:

* Up to about 2 mm the air hardly matters. The heat is conducted, 0.11 W per metre of slot.
* At 5 mm convection has nearly doubled the heat. At 10 mm it is five times conduction, at 30 mm about thirty times.
* At 50 mm the heat flow is 6.0 W per metre, about fifty times conduction. The flow needs four and a half minutes to settle.
* For the case that started this work, a slot of 0.2 m in a room of 2 m × 2 m, the heat flow keeps fluctuating around 18.7 W per metre. The slot could pass six times as much. What limits the heat is the air layer on the two outer walls.

At 10 mm OpenFOAM and Elmer are 2 % apart on the finest grid. Extrapolated to vanishing cells they agree within 0.5 %. Elmer covers slots up to 20 mm; the results for larger ones come from OpenFOAM alone. Both programs were driven by the same parametric model in Elmer Studio, which had to be extended and repaired first; the repairs are listed in section 7.

![Temperature and flow at four slot heights](figures/fields.png)

*Temperature and flow at four slot heights, OpenFOAM, drawn at the same size because all lengths scale with D. The first three are steady, the last is a moment of a fluctuating flow. The numbers are the heat per metre of slot.*

![The 0.2 m slot in motion](figures/flow.gif)

*The 0.2 m slot in motion: 47 seconds of the computed flow on the finest grid, shown three times faster than real time. Colour is temperature, the dashes drift with the air. How strongly the flow swings still depends on the grid (section 6).*

## 1. The problem

![How the heat travels](figures/how.png)

*How the heat travels: the flow through the 0.2 m slot, averaged over seven minutes. Colour is temperature, the fine lines follow the air. Air rises along the warm wall (1), collects under the ceiling (2) and leaves through the upper half of the slot (3). On the other side it cools and sinks along the cold wall (4), collects on the floor (5) and returns through the lower half (6). The arrows show the mean speed in the slot, up to 0.10 m/s.*

Two chambers, each $5D$ deep and $10D$ high, are joined by a horizontal slot of height $D$ in the middle of a wall that is $0.1D$ thick. The outer vertical walls are held at 303 K and 293 K. The top, the bottom and the wall with the slot are insulated. All walls stop the air. The model is two-dimensional: the slot is infinitely long in the third direction, and heat flows are per metre of slot.

The air has the properties at 298 K: viscosity 1.846·10⁻⁵ Pa·s, conductivity $k$ = 0.0262 W/(m·K), Prandtl number 0.708, density 1.1847 kg/m³ and thermal expansion $\beta$ = 1/298 K⁻¹.

### Equations

The four mechanisms are gravity acting on density differences, viscous diffusion of momentum, transport of heat with the air, and conduction. In the Boussinesq approximation:

$$\nabla\cdot\mathbf u = 0$$

$$\rho\left(\frac{\partial\mathbf u}{\partial t} + \mathbf u\cdot\nabla\mathbf u\right) = -\nabla p + \mu\nabla^2\mathbf u - \rho\beta(T-T_0) \mathbf g$$

$$\rho c_p\left(\frac{\partial T}{\partial t} + \mathbf u\cdot\nabla T\right) = k\nabla^2 T$$

The heat that passes the slot has an advected and a conducted part,

$$Q = \int_{slot}\rho c_p u (T-T_0) dy  -  \int_{slot} k \frac{\partial T}{\partial x} dy .$$

In a steady state it equals the heat that leaves the warm wall and the heat that enters the cold wall. The results below are given as $Q/(k \Delta T)$, a pure number. One unit is 0.262 W/m.

With the proportions fixed, only one parameter is left besides the Prandtl number, the Rayleigh number

$$Ra_D = \frac{g \beta \Delta T D^3}{\nu \alpha} = 9.6\cdot 10^8\ \mathrm{m^{-3}}\cdot D^3 .$$

It is 1 at $D$ = 1 mm, 960 at 10 mm and 7.7·10⁶ at 200 mm. With the height of the chamber in place of $D$ it is a thousand times larger.

## 2. What is known without a computer

**Small slots: conduction.** For an infinitely thin wall the conducted heat follows from a conformal map:

$$\frac{Q_0}{k \Delta T} = \frac{1}{2W/H + \frac{2}{\pi}\ln\frac{1}{\sin(\pi D/2H)}}$$

$W$ is the depth and $H$ the height of a chamber. Here this is 0.4585. A wall of finite thickness lets a little less through.

**Large slots: Bernoulli.** Warm and cold air at rest on the two sides differ in pressure in proportion to the distance from the middle of the slot. Without friction the air reaches the speed $\sqrt{2g\beta \delta T |y|}$. Integrated over half the slot, with a discharge coefficient $C_d$:

$$Q_{slot} = \frac{C_d}{3} \rho c_p \delta T \sqrt{g\beta \delta T}D^{3/2}$$

This is the classical inviscid theory of openings in partitions, which goes back to Brown and Solvason [1]. Nansteel and Greif [3] measured a related case, a box with a partition that leaves a gap. $\delta T$ is the difference between the air on the two sides, not between the outer walls.

**The outer walls.** The heat must also cross a layer of air on each outer wall. For a laminar layer on a wall of height $H$ with the difference $\delta T_w$ the usual estimate is $Q_{wall} = 0.52 k \delta T_w Ra_{H,w}^{1/4}$.

These three resistances lie in series: $\delta T + 2 \delta T_w = \Delta T$. With $C_d$ = 0.6, a customary value, and nothing fitted, this gives the dashed line in the figure of section 5. It ignores that the air in the chambers becomes layered, so it can only be a guide. It does say one thing clearly. At $D$ = 200 mm the slot would pass 122 W/m if the full 10 K were present across it. The layers on the outer walls allow only a fraction of that: the estimate is 12.5 W/m.

## 3. The three programs

**OpenFOAM** v2606 solves the problem with `buoyantBoussinesqSimpleFoam` (steady) and `buoyantBoussinesqPimpleFoam` (time dependent), on a graded grid of rectangles.

**Elmer** 26.2 (a build of 14 December 2026) solves it with linear stabilised finite elements, on the same grid. Flow and temperature are solved in turn until neither changes.

Both are driven from **Elmer Studio** by one parametric model, `slot_convection`. The slot height, the proportions, the temperature difference and the grid are parameters, and the solver is a setting.

**pdae-asymp** has no mesh. It represents the unknowns by polynomials over the whole domain. The edges of a thin wall are singular in $x$ and $y$, but not in the elliptic coordinates $x + iy = \tfrac{D}{2}\sinh(\xi + i\eta)$. In these the two chambers become one rectangle. The price is a different shape: the wall is infinitely thin and the outer walls are half-ellipses. This model is therefore compared with a reference for its own shape, a separate collocation program (`spectral_slot.py`), and not with the other two.

### Reading the heat flow

The heat flow at a wall can be read in two ways: from the slope of the computed temperature, or from the balance of the discrete equations (the reactions in finite elements, the face fluxes in finite volumes). Only the second balances. In a test with a known heat source on a coarse grid it gave 1.0000 of the heat with OpenFOAM and 1.0003 with Elmer, and the slope gave 0.82 and 0.97. The balance is therefore used here. It is still only as good as the grid. In this problem the symmetry makes the heat out of the warm wall equal to the heat into the cold wall on any grid, however coarse. That the two agree proves nothing. The heat that passes the slot is an independent check, and the data report it for every run. It is integrated from interpolated values and is less accurate: on the standard grid it differs from the wall value by up to 6 % with Elmer and up to 5 % with OpenFOAM.

## 4. Checks

### Heated square cavity

Air between a warm and a cold wall, against the values of de Vahl Davis [2]:

| Ra | quantity | reference | Elmer | OpenFOAM |
|---|---|---|---|---|
| 10⁴ | heat flow | 2.243 | 2.2433 | 2.2427 |
| 10⁴ | largest horizontal velocity | 16.178 | 16.232 | 16.021 |
| 10⁵ | heat flow | 4.519 | 4.5186 | 4.5294 |
| 10⁵ | largest horizontal velocity | 34.73 | 34.857 | 34.817 |

### The slot without gravity

Only conduction is left. The heat flow on three grids, each twice as fine as the one before:

| | coarse | standard | fine | extrapolated |
|---|---|---|---|---|
| Elmer | 0.4361 | 0.4346 | 0.4341 | 0.4338 |
| OpenFOAM | 0.4283 | 0.4319 | 0.4331 | 0.4340 |

At the four corners of the slot the heat flux is infinite, and for such corners theory predicts that the error falls with the power 4/3 of the cell size and not with its square. The extrapolation uses this power. The computed values fall with the powers 1.6 and 1.5. The two results differ by 0.04 %, and both lie below the 0.4585 of the infinitely thin wall, as they must.

### Refining the grid at 10 mm

![Heat flow at D = 10 mm (Ra = 960) on finer and finer grids](figures/grid.png)

*Heat flow at D = 10 mm (Ra = 960) on finer and finer grids.*

The two programs start on opposite sides and approach each other.

| | 1/2 | 1 | 3/2 | 2 | extrapolated |
|---|---|---|---|---|---|
| cells | 1956 | 7824 | 17 604 | 31 296 | |
| Elmer | 2.102 | 2.174 | 2.190 | 2.196 | 2.204 |
| OpenFOAM | 2.325 | 2.273 | 2.251 | 2.240 | 2.207 |

The top row is the refinement in each direction. On the finest grid the programs are still 2 % apart. The three finest grids show how the error falls: with the power 1.8 of the cell size for Elmer and only 1.0 for OpenFOAM. Extrapolated with these powers the two differ by 0.1 %. With the theoretical power 4/3 for both they differ by 0.4 %. The heat flow at 10 mm is therefore 2.21 ± 0.01, and a result on the standard grid is about 1.5 % too low with Elmer and 3 % too high with OpenFOAM.

### pdae-asymp

Chambers of radius $2D$, polynomials of degree 28 in each direction (24 at Ra = 100), against the collocation reference:

| Ra | conducted | carried by the air | together | reference |
|---|---|---|---|---|
| 0 | 0.76125 | 0 | 0.76125 | 0.76125 (exact) |
| 10 | 0.76134 | 0.00028 | 0.76162 | 0.76162 |
| 30 | 0.76204 | 0.00254 | 0.76459 | 0.76459 |
| 100 | 0.76965 | 0.02815 | 0.79781 | 0.79779 |
| 300 | 0.81391 | 0.23810 | 1.05199 | 1.05208 |

At small Rayleigh numbers the heat carried by the air grows with $Ra^2$, as symmetry demands: the flow is proportional to $Ra$, and so is the disturbance of the temperature that it creates. In chambers of radius $5D$ the error is 0.1 % at Ra = 30, and at Ra = 100 the method no longer converges at this degree. It serves here as a check at the lower end, not as a tool for the whole range.

## 5. Heat flow and slot size

![Heat flow and slot height](figures/heat.png)

*Heat flow and slot height for a difference of 10 K; both axes are logarithmic. Each point is from the finest grid of that case. Dashed: conduction alone, and the estimate of section 2. To get $Q/(k \Delta T)$, divide by 0.262 W/m.*

Heat flow $Q/(k \Delta T)$. The standard grid has 7824 cells, the finer one 17 604.

| D, mm | Ra | Elmer, standard | OpenFOAM, standard | OpenFOAM, finer | W per metre | times conduction |
|---|---|---|---|---|---|---|
| 1 | 0.96 | 0.435 | 0.432 | | 0.11 | 1.00 |
| 2 | 7.7 | 0.451 | 0.448 | | 0.12 | 1.04 |
| 5 | 120 | 0.813 | 0.813 | | 0.21 | 1.9 |
| 10 | 960 | 2.174 | 2.273 | 2.251 | 0.58 | 5.1 |
| 20 | 7 700 | 7.96 (in time) | 8.13 | 8.11 | 2.1 | 19 |
| 30 | 26 000 | steady solver fails | 13.56 | 13.51 | 3.5 | 31 |
| 50 | 120 000 | | 22.9 (in time) | | 6.0 | 53 |
| 200 | 7 700 000 | | 71.4 (in time) | 71.4 (in time) | 18.7 | 165 |

The watts are means of the two programs up to 5 mm, the extrapolated value at 10 mm, and the finest OpenFOAM grid above that. From 30 mm on they rest on OpenFOAM alone. The finer run at 30 mm was stopped at residuals of 1.3·10⁻⁷, just above the target of 10⁻⁷.

There are three regimes. Below 2 mm the air circulates, but so slowly that it carries almost nothing. Between 5 and 20 mm the circulation takes over, and the heat rises fastest: 2.7 times from 5 to 10 mm, 3.6 times from 10 to 20 mm. Above that the warm air collects under the ceiling of each chamber and the cold air on the floor, the outer walls keep only a thin moving layer, and the rise becomes slower.

## 6. The slot of 0.2 m

![From still air to exchange](figures/history.png)

*From still air to exchange. Top: temperature and flow at 200 mm at four moments. Below: the heat flow over time, with those moments marked. Colours as in the figures before.*

The run starts with still air at 298 K everywhere. Times are counted in free-fall times $\sqrt{D/(g\beta\Delta T)}$, roughly the time in which a parcel of warm air rises by the height of the slot. At first the outer walls only warm and cool their own chamber. After some 100 free-fall times at 50 mm, and 200 at 200 mm, the warm air has filled its chamber from the ceiling down to the slot, and the exchange begins. At 50 mm the flow then settles to a steady state, after some 700 free-fall times. At 200 mm it does not. On the finest grid the heat through the slot swings between 7 and 30 W/m, while the walls, behind a large store of air, hardly notice.

The means below are taken from 450 free-fall times on, up to 1000 on the finest grid and 800 on the others. These grids are finer near the outer walls than those of the smaller slots: the first cell measures 2.6 mm on the finest one, and the moving layer of air is about 8 mm thick. Only OpenFOAM was used here, so this case has no second program behind it.

| cells | $Q/(k \Delta T)$ at the walls | W per metre | through the slot | its fluctuation (standard deviation) |
|---|---|---|---|---|
| 4512 | 71.7 | 18.8 | 17.5 | 1.8 |
| 7824 | 71.4 | 18.7 | 18.2 | 2.8 |
| 17 568 | 71.4 | 18.7 | 18.4 | 5.5 |

The heat flow at the walls is the same on all three grids within 0.5 %. The strength of the fluctuations is not. It still grows from grid to grid, so the size of the swings should not be taken from these runs.

On the finest grid each wall passes 18.7 W/m and the slot 18.4 ± 0.5 W/m (the uncertainty of the mean), so the heat balance closes. About 4.6 litres of air per second and metre of slot flow each way. At that rate the air of a chamber is replaced once in seven minutes.

**Why it is more than the estimate.** The estimate of section 2 treats each chamber as evenly mixed and gives 12.5 W/m. The computed chambers are in two layers, with the slot between them. On the warm side the air above the slot is on average 3.6 K warmer than the mean temperature. The air below the slot is 1.4 K *colder* than it, because the cold air from the other side spreads over the floor. The lower half of the warm wall therefore faces a difference of 6.4 K instead of 4 K. With the wall formula applied to the two halves one by one, the result is about 16 W/m. The rest is within what such a formula can promise.

**What limits it.** With the full 10 K across it the slot would pass 122 W/m. In the computed flow the two streams that pass each other in the slot differ by only 3.4 K on average, and most of the 10 K is spent in the layers on the outer walls. By the same estimate, a slot without any resistance would raise the heat flow from 12.5 to 17 W/m, by about a third.

## 7. What had to be repaired

The work was meant to use existing software as it was. These faults stood in the way. All are corrected in the branch linked below, with tests.

* **No reference for the pressure.** In a closed flow the pressure is only determined up to a constant. Elmer Studio did not fix it, so the matrix was singular and the solution drifted until it overflowed.
* **No damping between flow and heat.** Warmer air rises and the flow cools it. Solved in turn without damping, the two swing between two states for ever. The change per iteration stayed at 11 %. Damped by half, it falls below 10⁻⁶.
* **The constant for gravity was ignored.** A model could set it, and the solver got 9.80665 regardless.
* **No conservative heat flux at walls.** Only the slope of the temperature was available.
* **No buoyancy with OpenFOAM.** Flow and heat could be solved one at a time only.

One limit remains. Above a Rayleigh number of about 10⁶ with the chamber height, Elmer's steady iteration does not settle at any damping, although the steady flow exists. Stepping in time does reach it. At 20 mm the heat flow then settles at 7.80 on a coarse grid and 7.96 on the standard one, against 8.18 and 8.13 from OpenFOAM's steady solver.

## 8. Limits

* Two dimensions. A round or square hole of the same height is a different problem, and flows at 0.2 m would break up in the third direction.
* No radiation. Between black surfaces at these temperatures it carries about 6 W/m² per kelvin. Through an open slot of 0.2 m that is up to 12 W per metre, of the same order as the heat carried by the air.
* No turbulence model. The time-dependent runs resolve what the grid resolves.
* Constant properties. At 10 K they vary by about 3 %.
* The proportions are fixed. For other depths and heights use the parameters of the model.

## 9. Reproduce

* Data: [`data/`](https://github.com/Foadsf/NatConvHole/tree/main/data). Scripts: [`scripts/`](https://github.com/Foadsf/NatConvHole/tree/main/scripts).
* Elmer Studio: the example *Slot in a wall* of the Application Libraries, in [this pull request](https://github.com/AltElmer/ElmerStudio/pull/48).
* pdae-asymp: the tutorial [Heat through a slot in a wall](https://github.com/Foadsf/pdae-asymp/pull/4).

```console
$ python scripts/slot.py openfoam D=10[mm] cells=1.5
$ python scripts/slot.py elmer D=10[mm]
$ python scripts/transient.py 200 1.5 20 3 200 250 5
$ python scripts/spectral_slot.py --R 2 --Ra 0,10,100,300 --n 28
$ python scripts/pdae_study.py 2 2:100:24 2:300:28
$ python scripts/figures.py grid heat
$ python scripts/visuals.py how
```

## References

1. W. G. Brown and K. R. Solvason, *Natural convection through rectangular openings in partitions — 1: Vertical partitions*, Int. J. Heat Mass Transfer 5 (1962) 859–868.
2. G. de Vahl Davis, *Natural convection of air in a square cavity: a bench mark numerical solution*, Int. J. Numer. Methods Fluids 3 (1983) 249–264.
3. M. W. Nansteel and R. Greif, *Natural convection in undivided and partially divided rectangular enclosures*, J. Heat Transfer 103 (1981) 623–629.
