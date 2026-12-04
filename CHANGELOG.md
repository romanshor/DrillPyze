# Changelog

## 1.2.1 (2026-12-04)

Bug fixes (physics spec revision 6).

- **Standpipe pressure diverged when the string went down by about one hydraulic cell** (30 m by default) with the pumps on, whether tripping in or drilling. The hydraulics placed the drillstring by its fixed length, so its top dropped below surface as the bit went down. The top bore cell lost its pipe, its volume went to zero, and its pressure, with the standpipe pressure, blew up (1e19 Pa after about 33 m). The annulus above the string's top was also treated as open hole. The top string section now reaches surface, as it already did in the thermal model. SPP now stays within a few bar while lowering or hoisting the string, and while drilling a long stand. Hoisting was not affected.
- **Short energy windows.** The hydraulic and solids-control terms of `Simulation.energy()` advance at each hydraulics tick (about 1 s). Differences over 1 s windows could catch 0, 1 or 2 ticks, so `pump_drive`, `shakers` and `centrifuge` occasionally came out doubled for one window. `energy()` now carries these terms forward to the present time at the last tick's rates; long-window means are unchanged. The energy panel already did this, and now uses `energy()` directly.
- New regression tests: lowering and hoisting the string by twice the hydraulic cell length with the pumps on, and smooth energy differences over sub-second windows.

## 1.2.0 (2026-11-29)

Adds the solids-control equipment and the cuttings lag to the energy accounting. The mechanics, hydraulics and temperatures are unchanged, so every case gives the same results as in 1.1.0 apart from the new energy terms.

**Solids control and cuttings lag in the energy accounting** (physics spec revision 5; derivation §11.5–11.6).

- **Cuttings transport.** The thermal model carries the cuttings up the annulus in its own cells, with the drift-flux velocity C₀·Q/A less the settling velocity along the hole (Clift–Gauvin drag, 3 mm cuttings and C₀ = 1.0 by default). Each cell is integrated exactly, so mass is conserved and a pulse arrives at the bottoms-up lag on average. Cuttings the mud cannot lift wait where they are. New thermal fields `cuttings_diameter` and `cuttings_c0`; `cuttings_out`, `cuttings_in_hole` and `cuttings_lag` in the thermal state. The solids-control equipment sees the cuttings when they reach surface (as drilled without the thermal model).
- **Decanting centrifuges.** The bowl drive supplies ρQ(Ωr_pond)² to spin the feed up, plus the solids at the bowl radius. The conveyor drags the fines up the beach against friction in the centrifugal field. Both drives also have idle power. Defaults are one 14 in centrifuge at 3200 rpm, fed 150 gpm: 43 kW for Well A. New `centrifuge_*` fields in `parameters.energy`; `centrifuge_idle`, `centrifuge_bowl` and `centrifuge_conveyor` in `Simulation.energy()`; `centrifuge` in `DrillPyze.energy.flows`.
- **Energy panel.** *Centrifuge* is a second solids-control input to the Sankey diagram. A *Solids control* tile sums the shakers and centrifuge, and a *Cuttings at the shakers* tile shows the rate, the bottoms-up lag and the cuttings in the annulus.

**Shale shakers in the energy accounting**.
- As many shakers run as the return flow needs (3 in service, 500 gpm each, by default). Each running shaker draws its empty-deck power (4 kW). The mud and cuttings on the decks add, at most, the kinetic energy of the deck's vibration they lose every cycle: ½(Gg/ω)²f per kg on the decks, at 6.5 G and 30 Hz by default. The decks hold the returns for 3 s and the cuttings, drilled at the ROP, for 15 s.
- New fields in `parameters.energy` and in the case panel's *Energy* section; `EnergyParameters.shaker_power`; `shakers_idle` and `shakers_load` in `Simulation.energy()`, and `shakers` in `DrillPyze.energy.flows`.
- Energy panel: *Shale shakers* is an input to the Sankey diagram, flowing to *Shaker motors and baskets* and *Vibrating mud and cuttings* (*Shaker losses* on a phone). A tile shows how many shakers run, and the power-over-time plot has a shaker series.
- For Well A, two of the three shakers run at 528 gpm: 8.0 kW with empty decks, plus 0.2 kW for the load.

## 1.1.0 (2026-11-18)

Adds energy accounting to the Python model and DrillPyze Lite (physics spec revision 4; derivation §11): where the power goes, in real time, and how much a hybrid rig could recover by regenerative braking. The accumulators change no state, so every case gives the same results as in 1.0.0.

**Energy accounting.**
- Every time step accumulates the work of the top-drive motor (driving and braking), the power into the string at surface, the hook (hoisting and braking), gravity on the moving string, the bit (torsional and axial), the mud motor, and the losses to wall friction and damping (from the kinetic energy each implicit sub-step removes). The balances close to the scheme's numerical dissipation, about 0.6 % for Well A.
- The hydraulics split the standpipe pressure into surface lines, friction inside the string, the mud motor, the bit nozzles, friction in the annulus and the remainder (`WellboreHydraulics.loss_split`); each times the flow is a power.
- `Simulation.energy()` returns the cumulative energies (J) and the energy stored in the string and the top drive; `DrillPyze.energy.flows(e0, e1)` gives mean powers between two snapshots, with rock destruction, the motor's losses, the pump drive, braking and the recoverable part.
- New case section `parameters.energy` (`EnergyParameters`): pump efficiency and regeneration efficiency, 0.9 each by default, editable under *Energy* in the case panel.
- `examples/tripping_energy.py`: tripping Well A to 2500 m brakes 255 kWh, of which 230 kWh is recoverable at 90 %; the trip out lifts 280 kWh.

**Simulator** (Python UI and DrillPyze Lite).
- An energy panel under the drilling log: a Sankey diagram from the Mud Pumps, top drive, drawworks and gravity to Rock Destruction, Frictional Losses inside the string, Frictional Losses in the Annulus, the nozzles, wall friction, damping and recoverable braking, with the mud motor branching off the mud circulation; summary tiles (MSE, recoverable braking, energy since the start in kWh); and power over the same span as the log.
- 1, 10 or 60 s means; *Everything* or the drillstring alone; kW in SI, hp in field units.
- On a phone the losses are grouped so every label fits, and demo mode has a fourth page, *Energy*.

## 1.0.0 (2026-11-16)

First stable release, archived on Zenodo: https://doi.org/10.5281/zenodo.24289880. Since 1.0.0a1 it adds a mud motor (physics spec revision 3), a phone layout and a full-screen demo mode for the simulator, anonymous visit counts on the hosted DrillPyze Lite, and documentation fixes. Cases without a motor give the same results as in 1.0.0a1.

**Mud motor** (physics spec revision 3; derivation §6.4; Python model and DrillPyze Lite).
- An optional positive-displacement motor between the string and the bit, after Nguyen et al. (2017, AADE-17-NTCE-026). Well A defaults to no motor; ticking *Mud motor in the BHA* adds a generic 6¾" 7/8-lobe motor (0.28 rev/gal) whose values can be edited.
- **Speed:** motor constant (rev/gal) × flow, with optional slip at the rated differential and bypass flow.
- **Torque:** T = K_T (Δp − Δp₀) with K_T = η / (2π k_n), so the differential reads the bit torque.
- **Stall:** above the stall differential the bit stops, the motor passes its stall torque, and SPP jumps; picking up clears it.
- **Reactive torque and toolface:** the bit torque acts back on the string, so while sliding the toolface turns left as WOB rises.
- **Hydraulics:** the motor differential is in series with the bit nozzles, so it adds to SPP but not to BHP.
- **Driller's display:**
  - a *BHA: Mud motor / No motor* flag in the status strip and a *Motor* badge on the rotary dial;
  - a toolface dial with motor rpm, differential pressure, a stall warning, and ⟲ / ⟳ buttons that orient the toolface 15° while sliding;
  - an off-bottom pressure marker on the standpipe dial.
- **Drilling log:** motor Δp on the hydraulics track and toolface on the downhole track.
- New outputs: `omega_motor`, `dp_motor`, `motor_stalled` and `toolface` in `Simulation.latest()`; `omega_motor`, `dp_motor` and `stator_angle` in the recorded channels.

**Documentation.**
- README references now include Wang et al. (2023) (drift-flux temperature and hydraulic transients), the *Introduction to Drilling Engineering* hydraulics chapter, Detournay & Defourny (1992), Richard, Germay & Detournay (2007) and Caicedo, Calhoun & Ewy (2005).
- Fixed the typesetting of equation (5.2) in the model derivation ("\tag not allowed in split environment").

**Simulator UI on phones** (shared by the Python UI and DrillPyze Lite).
- The inputs fold away behind an *Inputs* button under a compact header, and *Apply* returns to the simulator.
- Transport, rig status and the driller's display are laid out for a narrow screen; the page scrolls over the dials, and set points still drag.
- The along-string views show one at a time, picked with tabs.
- The drilling log shows two tracks at a time; change them with the arrows or by swiping.
- No plot spills past the screen edge, and plots no longer capture the page's scrolling.

**Demo mode.** *Demo* in the transport bar, or a link ending in `#demo`, goes full screen (where the browser allows):
- The driller's display fills the first page, scaled to fit any screen.
- The along-string views and the log are further pages: swipe up or left, scroll, use the arrow keys, or tap *Dials · String · Log*.
- A slim bar keeps Play, the clock and the simulation speed in reach.
- Esc or × exits.

**Visit counts for DrillPyze Lite.**
- The hosted site counts anonymous visits with GoatCounter, which uses no cookies, and says so under the title.
- It also counts a few events: first Play, run-ahead, demo mode, a new case and a results download.
- The Python UI is unchanged. `lite/build_site.py --no-analytics` leaves the counter out.

## 1.0.0a1 — 1.0 alpha (2026-11-13)

First alpha of DrillPyze 1.0.

**Coupled model.** A real-time model of coupled axial–torsional drillstring dynamics:
- soft-string friction along the well path (coupled or decoupled);
- three bit models (Coulomb, cutting, regenerative);
- fluid and material damping up to 10 Hz;
- top-drive controllers (stiff, SoftTorque, Z-Torque, custom) and a PI autodriller;
- ramped set points;
- circulating hydraulics (steady losses and a drift-flux transient model);
- a wellbore temperature model;
- rock strength at the bit.

**Simulator UI.**
- A driller's display with draggable set points.
- Pason-style log tracks with clock time, shared scales and per-curve limits.
- Along-string views.
- A case editor.
- SI and field units.

**DrillPyze Lite.** The same simulator running entirely in a web browser
(`lite/`), built from the physics specification in `docs/spec`.

**Documentation.** Sphinx API reference, the model derivations and the
verification cases.
