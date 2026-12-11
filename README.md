# stormworks-hybrid-vtol

Flight control for the SV-1 Leviathan, a hybrid VTOL for Stormworks: Build and
Rescue, written entirely in microcontroller Lua. The craft is amphibious
(underwater and moon capable) and has a three-stage power system:

- three glitched water jets: attitude trim, fine translation, the only
  authority in vacuum, and the cruise thrust;
- a middle jet engine driving two collective/cyclic-pitch lift props (primary
  lift and all three attitude axes) plus a clutched propulsion fan;
- two side jets ("pods") on robotic pivots at the tail: lift-centroid trim in
  the hover, boost thrust in cruise.

Engine management is external; the flight control commands RPS setpoints
only. Hover, take-off, position hold and the transition to plane mode are
flown.

Everything runs inside the game's constraints: one Lua script block per
microcontroller, 32 number + 32 bool channels per composite bus, 60 ticks per
second, and one tick of delay per logic block hop.

## System overview

```
seat, levers, panel      terrain sensors (position, legs, look-ahead laser)
        |                        |
        v                        v
  input-processor -- sticks, tilt state, climb-rate setpoint, mode bools
        |            (writes the FCS bus; the physics sensor fills nums 1-13)
        v
  hybrid-fcs ------- INDI rate loops, allocation, mixer
        |
        v
  water-jet trims, deflectors, collective / cyclic, fan, boost valve,
  pod pivots and pod RPS
```

The two scripts are one build and are always pasted together.

## The flight control (`src/hybrid-fcs.lua`)

- Attitude is an angle loop (P, with D on the measurement) on a critically
  damped reference model, feeding rate references to incremental nonlinear
  dynamic inversion (INDI) on every axis. The 5.5-tick actuator dead time sits
  inside the loop: it predicts the rate once everything already commanded has
  landed and adds a share of the acceleration still missing.
- The authority each loop books is the fitted craft, per unit command: rotor
  thrust goes as collective x |collective| and grows with airspeed, the jet
  pitch pattern is the same at every speed, the cyclic is weak.
- Pitch goes to the jets inside an angle-of-attack envelope; what they cannot
  take spills to the cyclic. Yaw is a rear deflector couple, solved by
  bisection on the measured yaw curve.
- Postures and modes: the hover flies velocity loops with a stick-to-attitude
  law; plane posture flies rate-command datums; agility gives body-rate
  command on every axis with an AoA floor at speed; zero-g holds the velocity
  vector while the pilot turns the craft freely, and burns along an axis the
  tilt lever sets.
- The pods trim tail lift in the hover, switch to 1000 RPS in cruise, and
  their pivots move apart as a roll actuator while they push. The pivot trim
  for the pods' pitch moment is timed to the measured thrust delay.

## The input processor (`src/input-processor.lua`)

The stage between the pilot and the flight control, and the flight control's
mode layer (the FCS script is at its size limit): the stick ramp, the tilt
state and its automatic brake, the position-hold decision, the climb-rate
setpoint (altitude hold, autoland, ground hover, remote and seat altitude
latches, the gear-down flare), autopilot, heading hold, terrain avoidance and
the pilot-loss ladder. Its output is laid out as the FCS bus, so it wires
straight in.

## System identification

- **ID builds.** `src/hybrid-fcs-id.lua` and `src/input-processor-id.lua`
  replace the pair for one recorded flight. A virtual pilot flies a fixed 92 s
  program through the real input processor (hover, transition, plane flight,
  pods on and off, agility, zero-g, brakes) with random sticks and levers
  inside each segment, while the FCS copy injects random steps on twelve
  actuator groups on top of its own laws. The seed comes from the ticks before
  enable and is recorded in the clock channel. Pushing W/S or A/D past half
  hands the craft back to the pilot.
- **Fitting.** `tools/fit_*.py` regress the plant's gains and lags from the
  telemetry CSVs: both sides high-passed at 0.5 s so trim and slow
  disturbances drop out, actuators taken 5.5 ticks old, every coefficient with
  a standard error. `fit_plant.py` fits the whole recording archive and scores
  each term by leave-one-flight-out R^2.
- **Simulation.** `sim/plant.lua` replays the fitted model: it runs the FCS
  and input processor scripts in a sandbox, closes the loop around them, and
  logs every tick. Every number of the model comes from the generated tables
  in `sim/`; terms the data could not pin down are exposed as per-run scale
  factors.

```
python tools/fit_id4.py data/data.csv all     # read an ID flight
python tools/fit_plant.py                      # refit the archive, write sim/plant_fit.lua
```

```lua
local plant = dofile("sim/plant.lua")
local log = plant.run{script = "src/hybrid-fcs.lua", ticks = 1800,
                      pilot = function(t, s) return {tilt = 1} end}
```

The tools need Python 3 with numpy; the simulator needs Lua 5.3 or later.
Recordings are CSV files with one column per labelled channel (each script's
header lists its labels) and are not part of the repository.

## Conventions

- World frame: x east, y up, z north, metres. Body frame: x right, y up,
  z forward. +roll is left side down.
- Angles at IO boundaries are turns (1.0 = 360 degrees); trig is in radians.
  Gravity is 30 m/s^2.
- Scripts use globals by design. The in-game limit is 8192 characters per
  script; deployment goes through an external minifier, so the sources stay
  readable and commented.

Each script's header documents its full I/O contract.

## Files

| Path | What it is |
| --- | --- |
| `src/hybrid-fcs.lua` | the flight control |
| `src/input-processor.lua` | pilot stage and mode layer, paired with the flight control |
| `src/hybrid-fcs-id.lua` | identification build of the flight control (actuator excitation) |
| `src/input-processor-id.lua` | identification build of the input processor (virtual pilot) |
| `tools/flightdata.py` | recording loader: columns, units, the mixer inverted |
| `tools/fit_plant.py` | fits the plant from the recording archive, writes `sim/plant_fit.lua` |
| `tools/fit_jets.py` | front against rear jets and the rotors, pitch and lift |
| `tools/fit_id.py` | fits an identification flight, writes `sim/plant_id.lua` |
| `tools/fit_id2.py` | the AoA x collective identification block, writes `sim/plant_id2.lua` |
| `tools/fit_id3.py` | compares FCS candidates flown in one identification program |
| `tools/fit_id4.py` | reads a flight of the current identification build |
| `sim/plant.lua` | the fitted model and the closed loop around the scripts |
| `sim/plant_fit.lua` | generated: archive fit |
| `sim/plant_id.lua` | generated: identification-flight fit |
| `sim/plant_id2.lua` | generated: AoA x collective fit |
| `sim/plant_id4.lua` | pod and pivot terms from the current identification build |
