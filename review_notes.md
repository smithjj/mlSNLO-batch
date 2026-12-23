# Review notes: mlSNLO-batch example scripts

Reviewed at commit `65711c3`. No example scripts were modified (`Msquared_class.m` was fixed later, see the end).

**Method and limits.** MATLAB and mlSNLO were not available, so no script was run. Findings come from reading the code and helpfiles, hand estimates, and a few independent Python models (plane-wave or on-axis coupled-wave equations, textbook Sellmeier fits). Those models are not mlSNLO: use their numbers for size and trend only. Anything depending on mlSNLO internals is marked **(check)**.

## Fix first

**Follow-up:** items 2, 3, 4 and 6 have since been fixed. `propagate_demag` passed a MATLAB test against an analytic Gaussian (max field error 3.55e-14); the other fixes have not been run. Testing item 4 also found that `propagate_demag` returned the wrong output phase (missing a factor of `demag`), and item 6 also needed the beam-quality arrays saved; both are fixed. The entries below describe commit `65711c3`.

| # | Script | Problem |
|---|--------|---------|
| 1 | `example_custom_fields_pw_mix_sp.m` | Input field is `sqrt(power)/2`, not V/m. About 1e5 too small (2.2e3 vs 2.5e8 V/m per wave), so essentially no SHG unless mlSNLO rescales it **(check)**. |
| 2 | `example_script_opg_vary_deltak.m` | Stops at `keyboard;` (line 77). Plots red1 spectra under a "Blue wave" label. |
| 3 | `example_custom_input_fields_2d_mix_lp_cw.m` | "Conversion efficiency" is blue out / red out (line 167), not blue out / red in. |
| 4 | `propagate_freespace_class.m` | `propagate_demag` will fail with a size mismatch for even grids, including the default 64×64. No example calls it. |
| 5 | `example_simple_freespace_propagate.m` | Beam grows 0.6%, so the before and after plots look the same. |
| 6 | `..._shg_and_thg_generation_with_propagation.m` | Saves `thg_results<time>.mat` but reloads `thg_results.mat`, which it never writes. |
| 7 | `example_script_2d_mix_sp_custom_pulse_profile.m`, `_2.m` | Blue group index 1.774 looks like a typo for about 1.700 (BBO). |
| 8 | `example_script_2d_mix_lp_multisegment.m` | All four segments have the same deff and Δk, though the point is to show they can differ. |

## Plane-wave and utility-function scripts

### example_script_qmix.m
- Inputs sensible (CLBO, 532 nm SHG).
- Lines 174 and 185 use `cellfun` with scalar output. They fail if any temperature has no phase match, or (line 185) more than one, although the script says it handles variable numbers.
- `temperature = 353` is overwritten unused. CLBO is uniaxial, so "in the YZ plane" means nothing.

### back_compat_example_script_qmix.m
- Calls `g_snlo_qmix_func`; other scripts use the `snlo_` prefix. Fine if that is the old name **(check)**.

### example_script_bmix.m
- Inputs sensible. A Sellmeier check finds type II phase matching for 1500 + 1500 → 750 nm in LBO.
- Quadrant-to-deff column mapping is consistent with the comments.
- Comment says the crystal selector is an index; the docs table says string. One comment is unfinished ("In order to use these"). The result of the `deff` call is not used (the plot reads `bmix.dat`).

### example_script_focus.m
- Waists of 10–50 µm and distances of 0.05–1 mm are reasonable.
- The loop varies `focus_dist`, while comments and axis label say face-to-focus. The comments on lines 12–13 appear swapped **(check which field Focus uses)**.

### example_script_gvm.m
- Sensible (BBO, 532 → 825 + 1498 nm). "Group velocities" are group indices. Typo "pummp".

### example_script_ncpm.m
- Sets `ncpm_currentCrystal`, but the comments require an integer `ncpm_currentCrystalPopupValue`, and the lookup is commented out (and uses an undefined `ncpm_crystal`) **(check which the function reads)**.
- The 5700 nm target is past LiNbO3's practical transparency (about 5 µm), even though it is close to phase matchable.
- Input wavelengths `[1200,200]` bear no relation to the 1600/5700 nm targets.
- `interp1` runs over two concatenated curve sets and can fail on repeated x values. `T_target` can be NaN with no check.

### example_script_opoangles.m
- `[650,1200,532]` does not conserve energy (probably only the pump is used **(check)**).
- Comment says "pump, reddest, bluest"; the order elsewhere is red1, red2, blue. The pump-tilt loop comments say "temperatures".
- `ColorOrder`/`LineStyleOrder` are set after the first plot.

### example_script_qpm.m
- `[752,900,3000]` does not conserve energy (900 and 3000 nm give 692 nm), and "pump, bluest, reddest" does not match the documented order **(check how QPM uses them)**.
- QPM help says the period is specified at room temperature; say what "period vs temperature" represents.

### example_script_ref_ind.m
- Inputs fine. The output-text lookup is fragile, and `output_string` is never displayed.

### example_script_pw_mix_lp.m
- **Demonstrates its claim.** My model: red2 fluence rises from 8.6e3 to 3.7e4 J/m² as red1 loss goes from 0 to about 0.7 /mm, then falls slowly.
- The sweep reaches 1.5 /mm, which is not "small" absorption; 0–0.7 /mm shows the effect.
- Comments say "short pulses" and "input blue energy" (copied text). Variable `input` shadows a MATLAB function.

### example_script_pw_mix_sp.m
- Energies and walk-off make a reasonable saturation demo.
- Group indices 1.60/1.61 are below the phase index 1.654. Only the difference matters, but it gives 33 fs/mm; BBO is about 85 fs/mm.
- Header describes "2d model for long pulses in intracavity mixing"; a loop comment mentions `pw_mix_lp`.
- Uses `pw_mix_sp_beam_diameters`; the docs table has the singular **(check)**.

### example_script_pw_mix_bb.m
- Sensible (about 15% conversion by estimate; 15 repeats with error bars is good).
- Treats the time column as ns; other PW scripts treat it as seconds **(check; the output format is undocumented)**.
- Comment says "call 2D-MIX-SP".

### example_script_pw_cav_lp.m
- Inputs reasonable.
- `left_energy_pwr(3)` is overwritten. The right mirror is R = 1 for all waves while the left is 0.5 for red1 only; say if the double pass is intended.
- `max_model_time` is documented as used only when all durations are zero, but the pump is pulsed. The docs table is inconsistent on the length of `right_energy_pwr`.

### example_script_pw_opo_bb.m
- Plausible for showing loss of seeding as Δk moves; the transition could not be verified without running.
- Duration comment says ps, units are ns. `inputs.deltak = 0` is overwritten.

### example_script_pw_opo_sp.m
- Sensible (1200 + 2400 nm from 800 nm, delay sweep 60–67 fs).
- `fftshift` is applied to one column only **(check against the file format)**.

### example_custom_fields_pw_mix_sp.m
- **Field amplitude (item 1).** Use `E = sqrt(2*I/(c*eps0*n))`, with `I` in W/m². Splitting power between red1 and red2 needs `/sqrt(2)`, not `/2`.
- Peak irradiance omits `sqrt(pi/(4*log(2)))`, so energy is 6.4% high. `fundamental_peak_fluence` is wrong (unused).
- 15 mm of BBO with 50 fs pulses gives 1.28 ps of walk-off in a ±300 fs window: expect wrap-around. Shorten the crystal or widen the window.
- Comment says `input_field`; code uses `input_fields`.
- Reads `output.out_fluence`, but the documented variable in that file is `pw_mix_s_s` **(check)**.
- Group indices and GDD here match my BBO calculation.

## 2D-mix-LP scripts

### example_script_2d_mix_lp.m
- Good demo: by estimate spans a few percent to near-full conversion.
- x axis is in J, y in mJ.

### example_script_2d_mix_lp_cw.m
- Consistent: the diameters and curvature give a 25 µm **FWHM** waist at mid-crystal (21 µm 1/e² radius). Say "FWHM".
- Up to 1 kW cw at that size is about 1e8 W/cm²: fine numerically, hard on a real crystal.

### example_script_2d_mix_lp_vary_deltak.m
- Sensible. Only Δk ≤ 0 is run and then mirrored, which is fine for these symmetric inputs. Δk units are rad/mm, not radians.

### example_script_2d_mix_lp_multisegment.m
- Shows only alternating walk-off: `segment_deff` and `segment_deltak` are uniform (item 8). The header's own example `2.01 -2.01 2.01 -1.5`, `0 2 -1 0.5` would exercise the feature.
- 30 kW cw in a 40 µm beam is over 1 GW/cm²: unrealistic as cw.

### example_2d_mix_lp_shg_and_thg_generation.m
- Inputs sensible. The `sqrt(0.5)*(red1+red2)` recombination conserves energy for identical fields.
- `rmfield(thg_problem,'input_fields')` discards its result, so the large fields are still saved (also in the other two LP cascades).
- All three waves use one index and the same deff in both stages: a schematic crystal, worth saying so.
- Header's version requirement ("does not work prior to 75.2.0") should be confirmed **(check)**.

### example_script_2d_mix_lp_shg_and_thg_generation.m
- Near duplicate of the script above.
- Sets the THG blue input to `0*field`; the other version's comment says the model errors on an all-zero field and uses `1e-30*` **(likely bug)**.

### example_2d_mix_lp_shg_and_thg_generation_with_propagation.m
- 1.25 m gives visible diffraction (about 16% growth at 1064 nm), so the propagation matters. Comment says 1 m.
- Reload bug (item 6). Results text mixes mJ and µJ ("1.5 mJ with 870 mJ output"), and its "0.1 to 20 mJ" does not match the sweep.
- In the test block, input/output names are reversed and the values are never reported.

### example_custom_input_fields_2d_mix_lp_cw.m
- Good physics: 35 µm FWHM (30 µm radius) at mid-crystal is the Boyd–Kleinman optimum for 26 mm. Say "FWHM".
- Efficiency definition (item 3).
- Comment gives n2 in cm²/W; docs give m²/W for 2D-LP **(check)**.

### example_custom_input_fields_2d_mix_lp_pulsed.m
- Efficiency is computed correctly here.
- `3.5e-9` is passed to a field expecting ns (ignored with custom fields, but wrong). Waist is at 18.6 mm of 26 mm. Top energy is deeply saturated.

### example_custom_input_fields_2d_mix_lp_cw_and_pulse_mixed.m
- Waists are consistent.
- Header is copied from an SHG script; this is SFG 1000 + 500 → 333 nm.
- Durations are in s, not ns. `1*size(t_vec)` is meaningless (unused). Blue 1 µm diameter is under one grid cell (harmless at negligible amplitude).
- red2 field is 2D while the others are 3D **(check this is supported)**.

## 2D-mix-SP scripts

### example_script_2d_mix_sp_custom_pulse_profile.m and _2.m
- **Group index (item 7).** With 1.774 walk-off is 333 fs/mm (5.8 ps over 17.5 mm). BBO gives 85 fs/mm (index about 1.700). Blue GDD 192 also differs from BBO's 129 fs²/mm.
- Δk of ±0.1 /mm shows only the central part of the tuning curve (my model: blue falls about 25–40%). Use about ±0.5.
- The "custom" profile is the same Gaussian the built-in inputs produce, so nothing custom is shown. A sech² (coefficient 0) or a chirp would.
- The two scripts pass `pulse_profiles` in different formats (struct vs complex nt×3 array). `_2`'s header describes the struct **(check both are accepted)**.
- Δk comment says ±0.25 with 15 points; code is ±0.1 with 11.
- With `calculate_curves = false`, both depend on variables left in the workspace.

### example_script_2d_mix_sp_multisegment.m
- ΓL is about 12, so conversion is deeply saturated; 56 mrad walk-off and 312 fs/mm group mismatch also act on 100 fs, 50 µm pulses.
- Segment differences barely show: my on-axis model (no spatial walk-off) gives 86 nJ blue with the listed values and 90 nJ with uniform deff 11, Δk 0.
- Lower the energy and make the contrasts larger. LiNbO3-like indices with birefringent walk-off are not a real material.

### example_script_2d_mix_sp_vary_deltak.m
- Sensible; ±15 /mm over 0.5 mm covers the tuning curve. deff 30 pm/V is high (PPLN is about 14–17).

### example_script_2d_mix_sp_vary_deltak_2.m
- Sensible. Normalizing each spectrum hides how efficiency changes with Δk; say so or plot both.

### example_2d_mix_sp_shg_and_thg_generation.m
- Energy range spans weak to strong conversion.
- **Material data are reused from 1550 → 775 nm** for 1064 → 532 → 354.7 nm (indices 2.142/2.184, group indices 2.1875/2.2811). For LiNbO3 the real 1064/532 mismatch is several times larger, and it absorbs near 355 nm. Either label the crystal as fictitious or use matching data.

### example_2d_mix_sp_shg_and_thg_generation_wprop.m
- Propagation is 35 mm with a Rayleigh range of about 1.5 m, so it has no visible effect. About 1 m would.
- Header still says "without propagation". THG beam diameters are ignored with custom fields.

### example_custom_input_fields_2d_mix_sp.m
- Energy sweep (1e-10 to 3e-8 J) nicely spans undepleted to saturated.
- Reds are delayed +1 ps in a ±3 ps window while blue lags further; a negative delay centres things better.
- Comment says the sweep spans 4× (it is 6×); "red1" comments are repeated; a referenced test script does not exist. deff 30 pm/V is high.

### example_custom_input_fields_2d_mix_sp_LGmodes.m
- Claim holds: by my overlap estimate the effective irradiance is about 1.86× the Gaussian's.
- Line 96 passes `d*sqrt(log(2))` to `lg_calc` as the 1/e² radius; for an intensity FWHM `d` it is `d/sqrt(2*log(2))`. The actual FWHM comes out about 2% small.

## Cavity and OPG scripts

### example_script_2d_cav_lp.m
- **Very good demo.** The C–R phase 1.646 rad equals the cavity's Gouy phase, and the 138 µm beam matches the cavity mode.
- Header says PW-OPO-BB; it is 2D-CAV-LP.

### example_script_2d_cav_lp_multisegment.m
- Alternating deff with these Δk values leaves about 30% of the uniform-crystal effective d·L (17.7 of 60 pm/V·mm, one pass). State whether that is intended.
- Whether the signal builds up visibly in 20 ns could not be determined; confirm the plot is not just seed light.
- Loads `2d_cav_lp_outputl.mat`; the output notes call it `outputl.mat` **(check)**.

### example_script_opg.m
- Pump of 4–20 nJ plausibly spans threshold to saturation; five repeats per energy is right for noise-seeded runs.
- No header, comments or plot, so what it demonstrates is not stated. `blue_spectra` is collected but not saved.

### example_script_opg_vary_deltak.m
- `keyboard;` and wrong label (item 2); header describes 2D-mix-SP SHG.
- 0.3 ps grid is too short for 100 fs pulses with 156 fs walk-off; `nt = 1024` then gives a 0.3 fs step. About 2 ps with `nt = 1024` is more suitable (±256 THz); this and `nz = 100` have since been set in both OPG batch scripts. A MATLAB run also showed sharp spectral peaks at 302·√n THz: these fit numerical phase matching at the z step (GDD 104 fs²/mm, `nz = 30`), not physics. `example_script_opg_vary_pump_energy.m` uses the same step and a ±853 THz range, so expect the same there.
- An earlier version of these notes predicted little visible tuning. That was wrong: with the new settings, a MATLAB run shows the side peaks gone and the signal spectrum widening steadily from Δk = -15 to +15 /mm (about ±50 to ±100 THz). Curves are single noise-seeded shots and each is normalized.
- Idler spectra are loaded and never plotted. No `clear inputs`.

### example_script_opg_vary_pump_energy.m
- Same short time window.
- Comment says 100 nJ–5 µJ; code is 1–60 µJ. The top is about 2e11 W/cm², likely beyond damage.
- One shot per energy; average several, as `example_script_opg.m` does. Comments mention phase mismatch and 2D-mix-SP.

### example_custom_input_fields_opg.m
- Wavelengths conserve energy.
- deff 30 pm/V is far high for an index of 1.63. A 0.3 ps grid is tight.
- The red2 "dump" scales the field by 1e-9 and energy by 1e-9 (should be 1e-18); harmless. Header says 2D-mix-SP.

## Free-space propagation

### example_simple_freespace_propagate.m
- Rayleigh range is 142 mm, distance 15 mm (item 5). Use about 0.3 m, or a 50 µm beam, and enlarge the grid to suit.
- `simple_freespace_propagate.m` handles even grid sizes only.

### propagate_freespace_class.m
- `propagate` looks correct. `propagate_demag` has the even-grid size error (item 4), and its odd-`Ny` branch uses `dx` for `dy`.

## Repository documentation
- README links `example_prop_2d_mix_lp_shg_and_thg_generation.m`; the file is `example_2d_mix_lp_shg_and_thg_generation_with_propagation.m`.
- README links `mlSNLO_function_input_data_structures.md`; the file is `docs/inputs_all_functions.md`.

## Msquared_class.m (added later)

**Update:** the two `z0` items below were then fixed in the class. All `z0` outputs are now signed, positive with the sample plane downstream of the focus. Checked in MATLAB (run by the repository owner) with the sample plane at +15 and -15 mm: `z0x`, `z0x2` and `pulse_z0x` matched the true value to 0.001 mm, M² 1.0000. The y outputs `z0y`, `z0y2` and `pulse_z0y` were checked at -15 mm. Line numbers below refer to commit `65711c3`.

No script in the repository calls this class. The `z0` formulas were ported to Python and tested on ideal Gaussian beams (50 µm waist, 1 µm wavelength, sample plane at ±5 and ±15 mm).

- **`pulse_z0x`, `pulse_z0y` are wrong** (lines 192–193). They use the 3-element per-pass arrays `Rx`, `wxsquared_fl`, `wkxsquared_fl`, so each returns three numbers. At a true +15 mm the port gives [14.88, 0.54, 0.0009] mm. Only the first is near, and it ignores the curvature corrections. Use:
  - `z0x = k0^2*wxsquared_fl(1)/(Rx_corrected*wkxsquared_fl(1));`
  - `z0y = k0^2*wysquared_fl(1)/(Ry_corrected*wkysquared_fl(1));`
- **Three sign conventions** for true z = distance of the sample plane downstream of the focus: `pulse_z0x` gives +z, `z0x2` (lines 417–418) gives -z, and `z0x` (lines 419–420) gives |z|, so it cannot say which side the focus is on. Magnitudes of `z0x` and `z0x2` are correct. Pick one signed convention and document it.
- Vector `xgrid`/`ygrid` do not work, although lines 242 and 65 try to support them: they end in `keyboard` or an indexing error (by reading).
- With `power_threshold > 0`, `flattened_Exyz` is not padded back to the full third dimension, unlike the other results.
