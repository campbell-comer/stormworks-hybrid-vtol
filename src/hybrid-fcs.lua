--[[
SV-1 Leviathan: hybrid VTOL flight control (Stormworks: Build and Rescue microcontroller Lua)

One Lua block: one composite in, one composite out. Every tunable is a hardcoded global (no MC
properties), so the pasted script shows the values that fly. No sensor filtering; the only lerps
are setpoint slews.

This script and src/input-processor.lua are one build: paste them together, never one alone. The
input processor owns the mode layer: the tilt state and its brake, the position-hold decision, the
climb-rate setpoint with every altitude hold, the ground regime.

FRAMES  World x east, y up, z north. Body x right, y up, z forward. Physics-sensor velocity
(in 7-9) is body-frame; angular velocity (in 10-12) is world-frame turns/s. +roll = left side
down. Angles are turns at the IO boundary.

INPUT numbers   1-3 position | 4-6 Euler (rad) | 7-9 body velocity | 10-12 world angular
  velocity | 13 abs speed | 14 gear height | 16-17 rear legs | 18 tilt lever | 19-20 slope
  matching (pitch, roll targets, turns: 0 outside GND+) | 21 A/D roll | 22 W/S pitch | 23 yaw
  | 24 U/D lift | 25 thrust lever | 26 planeCmd (the tilt state) | 27 heading datum | 28 AP speed
  | 29 climb-rate setpoint | 30 free | 31-32 agility pitch /
  roll rate (turns/s)
INPUT bools     1 enable | 2 autoland | 3 zero-g | 4 agility | 5 AP | 7 ground regime | 8 advanced
  terrain regime | 9 abandoned | 10 submerged | 11 on ground | 12 gear up | 13 heading hold
  | 14 auto-level | 15 dock | 16 remote | 20 heavy lift | 21 brake | 22 position hold | 23 a leg
  above 10 m | 24 trim observer may learn
OUTPUT numbers  1-3 jet trims F/RL/RR | 4-5 front deflectors | 6-7 rear-L deflectors | 8-9
  rear-R deflectors | 10-11 collective L/R | 12-13 cyclic | 14 boost valve | 15 rotor clutch
  | 16 fan throttle | 17-18 pod pivot | 19-20 pod clutch | 21 pod RPS setpoint | 22-25, 30
  rates and rate references | 26-29 speeds and attitude | 31 liftDemand | 32 planeCmd
OUTPUT bools    1-7 state flags (read by the displays) | 8-15 stick directions |
  16-31 input bools 1-16 echoed | 32 never written (the telemetry logger's start trigger)

LAYOUT  aliases and vectors, tunables, helpers (PID, INDI, REFM, YG, DATUM), state, then
onTick straight through: 1 Sense, 2 Modes, 2.5 Guidance, 3 Stage 1, 4 Power, 5 Mixer.
They are sections, not functions: they share the globals.

---------------------------------------------------------------------------
Telemetry channel labels (logger MC: 32 numbers and bools 1-31; bool 32 is its start trigger)
---------------------------------------------------------------------------
  Record Nums Up to Ch: 32 / Record Bools Up to Ch: 31
  Num labels:
     1 tF / 2 tRL / 3 tRR / 4 fdefL /
     5 fdefR / 6 rLdefL / 7 rLdefR / 8 rRdefL /
     9 rRdefR / 10 colL / 11 colR / 12 cycL /
     13 cycR / 14 boostValve / 15 rotorClutch / 16 fanThr /
     17 pivotL / 18 pivotR / 19 podClutchL / 20 podClutchR /
     21 podSP / 22 rollRate / 23 pitchRate / 24 yawRate /
     25 pitchRef / 26 vertSpd / 27 horizSpd / 28 ptch /
     29 roll / 30 rollRef / 31 liftDemand / 32 planeCmd
  Bool labels:
     1 fanOn / 2 air / 3 gndReg / 4 zeroG /
     5 adv / 6 onGnd / 7 posHold / 8 stkD /
     9 stkW / 10 stkYawR / 11 stkUp / 12 stkA /
     13 stkS / 14 stkYawL / 15 stkDn / 16 inEnable /
     17 inAlnd / 18 inZg / 19 inAgl / 20 inAp /
     21 inAlt / 22 inGnd / 23 inAdv / 24 inAbandon /
     25 inSub / 26 inOnGnd / 27 inGearUp / 28 inHdg /
     29 inLevel / 30 inDock / 31 inRemote
---------------------------------------------------------------------------
]]

-- ==========================================================================
-- IO and math aliases
-- ==========================================================================
gN, gB = input.getNumber, input.getBool
sN, sB = output.setNumber, output.setBool
TAU = math.pi * 2
abs, min, max, sqrt = math.abs, math.min, math.max, math.sqrt
sin, cos, atan, tan = math.sin, math.cos, math.atan, math.tan
GRAV = 30                         -- the game's gravity, m/s^2
function clamp(v, lo, hi) return v < lo and lo or v > hi and hi or v end
function lerp(a, b, t)    return a + (b - a) * t end
-- the hover stick's share of its tilt: all of it until the speed v along the stick is within hovBand
-- of s x lim, none at s x lim, never the other way; with a lever up (fwdW) the plain stick again
function STK(s, v, lim)
    g = s < 0 and -1 or 1
    return lerp(g * clamp(g * (s * lim - v) / hovBand, 0, abs(s)), s, fwdW)
end

-- ==========================================================================
-- Vectors: plain {x, y, z} tables. `axes` = the three body unit axes in world coordinates
-- ==========================================================================
function vec3(x, y, z)   return {x = x, y = y, z = z} end
function vecAdd(a, b)    return vec3(a.x + b.x, a.y + b.y, a.z + b.z) end
function vecSub(a, b)    return vec3(a.x - b.x, a.y - b.y, a.z - b.z) end
function vecScale(a, s)  return vec3(a.x * s, a.y * s, a.z * s) end
function vecDot(a, b)    return a.x * b.x + a.y * b.y + a.z * b.z end
-- per-component clamp (the position hold limits each world axis on its own)
function vecClamp(a, lim)
    return vec3(clamp(a.x, -lim, lim),
                clamp(a.y, -lim, lim),
                clamp(a.z, -lim, lim))
end
-- body axes in world coordinates from the physics sensor's Euler angles
function axesFromEuler(ex, ey, ez)
    cx, sx = cos(ex), sin(ex)
    cy, sy = cos(ey), sin(ey)
    cz, sz = cos(ez), sin(ez)
    return {
        r   = vec3(cy*cz,              cy*sz,              -sy),
        up  = vec3(-cx*sz + sx*sy*cz,  cx*cz + sx*sy*sz,   sx*cy),
        fwd = vec3(sx*sz + cx*sy*cz,  -sx*cz + cx*sy*sz,   cx*cy)
    }
end
function vecToBody(v, ax)
    return vec3(vecDot(v, ax.r), vecDot(v, ax.up), vecDot(v, ax.fwd))
end
-- elevation of a unit axis above the horizontal, turns
function tiltOf(a) return atan(a.y, sqrt(a.x*a.x + a.z*a.z)) / TAU end

-- ==========================================================================
-- Tunables
-- ==========================================================================
-- outer attitude: angle P, D on the measurement -> rate reference
attKp          = 5
attKdP = 45
-- reference model: natural frequency rad/s, acceleration slew turns/s^2 per tick, delay ticks
refW   = 6
refJ   = 0.1
refD   = 6
-- INDI: iLam = share of the missing acceleration added per pass; iKw, zKw = rate-loop
-- bandwidth /s. Booked authority = the fitted craft (tools/fit_plant.py), turns/s^2 per unit
-- command:
iLam   = 0.65
iKw    = 6.3
zKw    = 5.2
rollBC = 750 / 360                -- roll per unit rollOut, x |collective| (rotor thrust ~ col x |col|)
rollB0 = 226 / 360                --   + the rear jet trims (452 per unit x mixRollRear): thrust-independent
pJetB  = 1870 / 360               -- pitch, the jet pattern: the same at every speed and thrust
pCycB  = -100 / 360               -- pitch, the cyclic: weak, and no stronger with speed (moved alone:
                                  -- -196 in the hover, -78 at 250 m/s)
rollBV = 181 / 360                -- roll, + x (1 - planeCmd) x (V/100)^2
-- trim for a commanded rate, per m/s of airspeed: at speed the airframe resists turning (its
-- static stability in pitch, its damping in roll), so holding a rate takes a standing moment
-- (at 340 m/s, 41 deg/s of pitch puts the jets on their envelope and 125 deg/s of roll the
-- differential on its stop). Fed forward from the pilot's rate, never from a loop's own
-- reference, so the loops do not have to find it one dead time at a time
pTrimK = 0.11
pLagK  = 0.00023                  -- per tick per m/s: the flight path follows the nose at 0.014 x V per second
rTrimK = 0.018
yawB   = 455 / 360                -- yaw per unit rear couple, deflector below yawKnee
yawBK  = 915 / 360                --   + above yawKnee (one curve for hover and plane)
yawKnee = 0.6
zK     = 43                       -- heave: rotor thrust = zK x collective x |collective|, m/s^2
zKV    = 0.17                     --   x (1 + zKV x (V/100)^2): it grows with airspeed (2x at 215 m/s)
-- (the airborne collective floor is set at liftDemand: 0.3, and -1 in zero-g only. Negative
-- collective pushes the craft down, which a steep zero-g attitude needs; outside zero-g a loop
-- crossing zero collective at speed limit-cycled between the stops.)
zJetB  = -100                     -- m/s^2 per unit jetP: the jet pitch pattern also heaves
rollOutMax = 0.5 / 0.3            -- rollOut at the differential-collective stop
diffColK   = -0.3                 -- differential collective per unit rollOut (negative is measured)
diffColMax = 0.5                  -- and its stop: 1.0 / 0.0 at the plane-posture collective
mixRollRear = 0.5                 -- rear jet trim differential per unit rollOut
-- yaw stick: turns/s at full stick = yawStickK x yawSpK (hover) or x yawSpKPlane; setpoint slew
yawStickK, yawSpK   = 0.5, 0.3
yawSpKPlane         = 0.1
yawSlew             = 0.01
-- hover velocity loops: forward, strafe; stick demand m/s limits; deflector per unit output.
-- The hover is slow on purpose: with the thrust and tilt levers at 0 a held stick flies to
-- fwdVHi / strVHi and no faster (a faster hover dash puts the height in the hull's hands, not
-- the collective's). The stick's tilt fades to level over the last hovBand m/s (STK); the
-- deflector loop holds the rest. Speed is the thrust lever's.
fwdKp, fwdKd        = 0.1, 0.5
fwdVLo, fwdVHi      = 5, 20
strKp, strKd        = 0.2, 2
strVLo, strVHi      = 5, 20
hovBand             = 10
mixFwd, mixStrRear       = 0.01, 0.003
jetFwdK                  = 0.715  -- rear common travel at full thrust (= the null: full lever reaches 0)
boostValveMax            = 0.05   -- boost jet valve when open (the jet is on/off whatever the value)
boostOnLever             = 0.8    -- thrust lever at which the boost opens (a detent)
defNeutralR                                = 0.715  -- rear common that nulls fore/aft force (measured)
-- pilot: hover attitude at full stick (turns), on-gear scale and its ramp back, deadband
stickTilt  = 0.04
gndStickK = 0.15
gndStickRamp = 0.015
stickDead  = 0.05
-- plane-mode datums: wash per tick in the hover, bank stop, |pitch| + |bank| stop (turns)
trimWashK  = 0.02
trimMaxR   = 0.12
tiltSum    = 0.17
-- (agility and zero-g fly the body-rate setpoints the input processor sends on in 31-32: slewed,
-- and led while they move)
rollRateK    = 1.5                -- plane-mode bank datum rate / pitch datum rate
yawLatK      = 0.0033             -- agility at speed, yaw key held: yaw rate (turns/s) per m/s of sideways speed, nose into the wind
-- the speed plane posture needs, m/s (planeCmd itself, with its slews, is the input processor's)
planeSpdMin = 70
-- pitch datum: stop (turns), setpoint slew, lead allowed at full tilt, stick rate (turns/s)
planeTilt   = 0.125
planeSlew   = 0.0015
pitchLeadMax = 0.01
planePRate  = 0.09
-- modes: dock authority, heavy-lift climb scale, dock slew, heading hold, autoland, altitude
-- latch, remote
dockK        = 0.35
heavyK       = 3
dockSlew     = 0.01
hdgK         = 1.5
hdgRateMax   = 0.08
rmtSpd       = 15
rmtYawK      = 0.5
coordVMin  = 25                   -- turn coordination: speed floor m/s
-- position hold: tilt per unit velocity-loop output and its cap, authority by mode, fade-in
velTiltK   = 0.12
velTiltMax = 0.04
posStdK    = 0.5
posDockK   = 0.25
posRamp    = 0.01
-- fore/aft trim observer on the rear common: rate, clamp
defTrimK    = 0.00002
defTrimMax  = 0.35
attSlew    = 0.004                -- attitude setpoint slew, turns/tick
-- vertical: plane-mode collective, climb rate m/s, setpoint slew m/s per tick, error clamp
hoverFF = 0.60
maxClimbRate = 5
vzSlew  = 0.2
vzErrMax = 2
-- jet pitch pattern: AoA envelope nose down / up x clamp((V/aoaVref)^2, aoaScaleMin, 1);
-- share of pitch in the hover (all of it in plane posture). The front trim gets -1/2 of the
-- pattern (moved alone it does nothing; the rear pair is the pitch actuator)
jetAoaDn    = 0.40
-- (nose down in zero-g the travel is 0.6, set at jLo. Agility flies jetAoaDn again: at 0.60
-- the jets ask for all the restoring moment the airframe has nose down, ~105 deg/s^2 per
-- (V/100)^2 from AoA -10 deg on, and the craft tumbled at 350 m/s)
jetAoaUp    = 0.75
-- the agility AoA floor: above aoaSpd m/s the nose-down rate stops at what holds the AoA at the
-- floor: the flight path's own rate (pitch rate - the AoA's rate) + aoaK /s x the AoA error.
-- Its rate term brakes an AoA swing before it gets there: an S-then-W entry at 355 m/s that
-- otherwise reached -17 deg and tumbled bottomed at -1.6 deg. The floor goes from aoaFloorLo (to
-- 200 m/s) to aoaFloorHi (from 350), turns; a flat -4 cost W half its rate at 263 m/s in the
-- model, where the jets' own envelope already stops the AoA near -6 in the game.
-- 3 deg past the floor the jets get their whole nose-up travel (the nose-up envelope guards
-- against too much AoA nose up, not this)
aoaFloorLo, aoaFloorHi, aoaK, aoaSpd = -7 / 360, -4 / 360, 4, 120
aoaVref     = 350
aoaScaleMin = 0.25
jetHoverW   = 0.9
thrBrakeMax = 0.5                 -- thrOut while the automatic brake is on
-- thrust lever by tilt state: the share of it the jets get in hover posture (to tilt 0.5), growing
-- to all of it at full tilt. Hover posture runs out of collective both ways near 110 m/s = about
-- 1 g of thrust = 0.07 of the jets' travel. The fan joins with the tilt only: on its own
-- controller 1.2% of throttle is already ~90 m/s^2 (0.03 of it flew 150 m/s at tilt 0)
thrHov      = 0.07
-- zero-g (decoupled flight): burn acceleration m/s^2 at lever 0, x (1 + zgBurn x thrust lever);
-- m/s the held vector may lead the craft. Forces on the craft's own axes, from the fit:
-- fore/aft thrust of both rear jets per turn/s^2 of the yaw curve; the rear strafe differential's
-- sideways force (m/s^2 per unit) and yaw (turns/s^2 per unit); the differential the couple can cancel
zgAcc, zgBurn, zgLead = 10, 5, 10
-- zero-g holds its vector along craft-up and to the right with a plain P law (zKw) plus that
-- axis's share of gravity (forward keeps its loop on the rear common): zJet0 = what the jets lift
-- along craft-up standing still, m/s^2; rollBZ = roll per unit rollOut, booked flat (measured
-- 540-920 deg/s^2 whatever the collective, ~980 at -0.5..-0.2). Booked at the top of what was
-- measured: a loop that books too much is slow, one that books too little cycles
zJet0, rollBZ = 16.4, 900 / 360
jetThrK, strLatB, strYawB, strMax = 159, 600, -5338 / 360, 0.06
-- pods: hover thrust model and tail-lift trim, RPS limits, cruise switch, grip
podThrK      = 0.0065
podLift0     = 0.25
podTrimSpd   = 8
podLiftK     = 0.003
podRpsSlew   = 0.05
podRpsHoverMin = 4
podRpsHoverMax = 12
podRpsCruise = 1000
podOnLever   = 0.9
podGripSlew  = 0.02
podFreePc    = 0.5
podGripHold  = 120
vMinBlend = 20                    -- speed where the achieved-speed weight starts, m/s
-- pod pivot: trim per unit cruise thrust, hover angle, caps near the ground, clearance ramp, slew
pivotFF      = 0.025
pivotHover   = 0.8
pivotMaxGnd  = 0.45
pivotGndUp   = 0.15
pivotClrLo, pivotClrHi = 1.5, 4
pivotSlew    = 0.02
-- the pods' thrust comes podDOn ticks after the RPS setpoint switches on and goes podDOff ticks after
-- it switches off (their jolt starts 14 / 11 ticks after the output), and the pivots act 6.5 ticks
-- after theirs: so the pivot's trim for the pods' moment switches 8 / 5 ticks after the setpoint,
-- and lands with the moment it trims (switched with the setpoint it kicked the pitch to 80-90 deg/s)
podDOn, podDOff = 8, 5
-- the pod pivots apart are a roll actuator while the pods' thrust is on (-35,200 deg/s^2 per unit,
-- booked pivRB turns/s^2): pivK of differential per unit rollOut, 0.004 at its stop, the range
-- they have been flown in (at 361 m/s agility roll 184 -> 209 deg/s in the model, still 197 with
-- half the authority)
pivRB, pivK = 35200 / 360, 0.0024
jetSlew      = 0.01               -- rear common slew per tick
-- submerged (unmeasured)
subFF     = 0.8
subSpdMax = 15
-- position hold outer loop, on-ground height, capture speed
posKp     = 0.6
maxPosVel = 2
gndAvgH    = 0.8
posCaptSpd = 2

-- ==========================================================================
-- Helpers
-- ==========================================================================
-- PD with the derivative on the measurement; inactive -> 0 and re-seeded
pidE = {}
function PID(id, kp, kd, sp, pv, active)
    if not active then pidE[id] = pv; return 0 end
    e = sp - pv
    d = (pidE[id] or pv) - pv
    pidE[id] = pv
    return kp * e + kd * d
end
-- INDI with the dead time inside. r = the last 4 rates, h = the last 8 booked commands (in
-- acceleration units, newest first). dot = acceleration over the last 3 ticks; base = the
-- command that caused it (6-8 ticks old: 5.5 ticks of dead time); pred = the rate once
-- everything already commanded has landed. Airborne (m 2): the old command + iLam of the
-- acceleration still missing. On the gear (m 1): P on the rate error. Off (m 0): nothing.
-- tr = a trim the pilot's command is known to need (airborne only): it goes out at once, on top
-- of the incremental part, and iPush takes it back out of what is booked, so the loop only
-- ever sees and corrects what the trim did not cover.
iR, iH, iT = {}, {}, {}
function INDI(k, rate, ref, kw, m, ff, tr)
    iR[k] = iR[k] or {rate, rate, rate, rate}
    iH[k] = iH[k] or {0, 0, 0, 0, 0, 0, 0, 0}
    r, h = iR[k], iH[k]
    table.insert(r, 1, rate)
    r[5] = nil
    dot  = (r[1] - r[4]) * 20
    base = (h[6] + h[7] + h[8]) / 3
    pred = rate + (6 * dot + h[1] + h[2] + h[3] + h[4] + h[5] + h[6] - 6 * base) / 60
    iT[k] = m > 1 and tr or 0
    return iT[k] + (m > 1 and base + iLam * ((ff or 0) + kw * (ref - pred) - dot) or m * kw * (ref - rate))
end
-- reference model (critically damped, rate capped): returns the model refD ticks ago, its
-- rate, and its acceleration slewed at refJ, for the feed-forwards
rmV, rmF, rmH = {}, {}, {}
function REFM(k, tgt, vmax)
    h, v = rmH[k] or {0, 0, 0, 0, 0, 0, 0}, rmV[k] or 0
    rmH[k] = h
    vN = clamp(v + (refW * refW * (tgt - h[1]) - 2 * refW * v) / 60, -vmax, vmax)
    rmV[k] = vN
    table.insert(h, 1, h[1] + vN / 60)
    h[8] = nil
    rmF[k] = (rmF[k] or 0) + clamp((vN - v) * 60 - (rmF[k] or 0), -refJ, refJ)
    return h[refD + 1], vN, rmF[k]
end
-- yaw moment of one rear jet at deflector d, x2: a couple r at common c makes
-- (YG(c + r) - YG(c - r)) / 2
-- a reference model's 7-tick history, all at x
function SEED(x) return {x, x, x, x, x, x, x} end
function YG(d) return d * yawB + yawBK * max(0, d - yawKnee) end
-- rear deflector common for a fore/aft thrust F (m/s^2): the same curve, inverted
function defFor(F)
    y = YG(defNeutralR) - F / jetThrK
    d = (y + yawBK * yawKnee) / (yawB + yawBK)
    return clamp(d < yawKnee and y / yawB or d, 0, 1)
end
-- rate-command datum: the stick moves x at planePRate x planeCmd, stopped at +-lim, washed.
-- Returns the datum and its rate (0 at the stop and in every trimFree state)
function DATUM(x, stk, lim)
    stk = trimFree and 0 or planePRate * stk * planeCmd
    x = clamp(x + stk / 60, -lim, lim)
    return lerp(x, 0, trimWash), abs(x) < lim and stk or 0
end
-- book what an axis actually delivered
function iPush(k, v)
    table.insert(iH[k], 1, v - iT[k])
    iH[k][9] = nil
end

-- ==========================================================================
-- Persistent state
-- ==========================================================================
zgVel     = vec3(0,0,0)
holdPos   = vec3(0,0,0)
prevZg    = false
rearPivot = 0
defCs     = defNeutralR
podGrip   = 0
podOffT   = 0
rpsSide   = 0
podLift   = podLift0
rpsHovS   = 6
fwdOut, strOut = 0, 0
defTrimR  = 0
prevFwdSpd = 0
rotorClutch = 0
pitchHold = 0
rollTrim  = 0
gndK      = 1
dockScale = 1
pitchSPs  = 0
yawSP     = 0
pFF       = 0
planeCmd  = 0
colCmd    = 0.6
posAuth   = 0
vzRamp    = 0
jF        = 0
podT, podTr = 0, 0

function onTick()

    -- ==========================================================================
    -- 1 Sense
    -- ==========================================================================
    axes    = axesFromEuler(gN(4), gN(5), gN(6))
    roll    = tiltOf(axes.r)
    pitch   = tiltOf(axes.fwd)
    bodyRate  = vecToBody(vec3(gN(10), gN(11), gN(12)), axes)
    pitchRate = -bodyRate.x
    yawRate   =  bodyRate.y
    rollRate  =  bodyRate.z
    -- velocity at the CoM (the sensor sits 4.5 m ahead)
    vBody = vec3(gN(7) - yawRate * TAU * 4.5, gN(8) - pitchRate * TAU * 4.5, gN(9))
    -- the angle of attack (turns, nose above the flow +) and its rate, exact from the body velocity
    aoa  = atan(-vBody.y, max(vBody.z, 1)) / TAU
    aoaD = (aoa - (aoaP or aoa)) * 60
    aoaP = aoa
    absSpd  = gN(13)
    vWorld   = vecAdd(vecAdd(vecScale(axes.r, vBody.x), vecScale(axes.up, vBody.y)),
                      vecScale(axes.fwd, vBody.z))
    vertSpd  = vWorld.y
    horizSpd = sqrt(max(0, vecDot(vBody, vBody) - vertSpd*vertSpd))
    -- achieved-speed weight 0..1, on the airspeed: the horizontal speed is 0 in a vertical dive,
    -- and on it a straight-down dive at 350 m/s took the collective out of its plane-posture band
    -- into the climb-rate loop, to +1, and tumbled the craft
    spdW     = clamp((absSpd - vMinBlend) / (planeSpdMin - vMinBlend), 0, 1)
    -- heading frame (level axes along the nose): the holds measure here
    hdgFwd = vec3(axes.fwd.x, 0, axes.fwd.z)
    hdgFwd = vecScale(hdgFwd, 1 / max(sqrt(vecDot(hdgFwd, hdgFwd)), 0.05))
    hdgRt  = vec3(hdgFwd.z, 0, -hdgFwd.x)
    fwdSpdH, strSpdH = vecDot(vWorld, hdgFwd), vecDot(vWorld, hdgRt)
    hRL, hRR = gN(16), gN(17)
    gearH = gN(14)

    -- ==========================================================================
    -- 2 Modes
    -- ==========================================================================
    enable    = gB(1)
    zgActive  = gB(3)
    agility   = gB(4) or zgActive
    abandon   = gB(9)
    submerged = gB(10)
    gearUp    = gB(12)
    level     = gB(14)
    dock      = gB(15) or not gearUp
    rmtVel = gB(16) and enable
    dockScale = dockScale + clamp((dock and dockK or 1) - dockScale, -dockSlew, dockSlew)
    -- stick authority shrinks on the gear and ramps back after lift-off
    gndK    = onGround and gndStickK or min(1, gndK + gndStickRamp)
    climbNow = maxClimbRate * (gB(20) and heavyK or 1)
    pos = vec3(gN(1), gN(2), gN(3))
    onGround = gB(11)
    apOn   = gB(5)
    tiltLev  = clamp(gN(18), 0, 1)
    cmdStr, cmdFwd  = gN(21), gN(22)
    cmdYaw, cmdClimb = gN(23), gN(24)
    thrCmd   = clamp(gN(25), 0, 1)
    stkFwd   = clamp(cmdFwd, -1, 1)
    stkStr   = clamp(cmdStr, -1, 1)
    stkClimb = clamp(cmdClimb, -1, 1)
    -- the tilt state and its brake come from the input processor (it follows the tilt lever, never
    -- below what the speed still holds up)
    planeCmd = gN(26)
    -- ... and only while the craft moves forward: otherwise a hard brake leaves the tilt state
    -- behind, pushes the craft backwards, and the tilt state then holds on the backwards speed
    brake = gB(21) and fwdSpdH > 0
    hovW  = 1 - planeCmd
    -- how far forward flight has been asked for. The tilt lever counts at once, not as the tilt
    -- state follows it: the hover's speed hold must not brake a craft that is being tilted to fly
    fwdW  = max(planeCmd, tiltLev, thrCmd)
    -- Zero-g: the craft keeps its velocity vector while the pilot turns it freely (the agility
    -- law: rate command on every axis, no stops, no levelling). The vector latches on engage and
    -- again when a burn is released. A burn (U/D) moves it along the axis the tilt lever sets
    -- (craft-up at 0, the nose at 1) at the thrust lever's power; it may lead the craft by zgLead
    -- at most, so nothing runs away from what the airframe can do. zgE = the vector's error on
    -- the craft's own axes. Forward: an INDI loop on the rear common (the jets' curve is known, and
    -- the yaw couple's cost in thrust has to be found by a loop). Right and up: that axis's share of
    -- gravity plus zKw x its error, on the rear strafe differential and on the collective (signed).
    -- No loop is closed around the rotors, and the pitch and roll laws are the same at every tilt
    -- (loops there fought each other around zero collective, worse toward the hover).
    if zgActive and (not prevZg or zgB and stkClimb == 0) then zgVel = vWorld end
    zgB = stkClimb ~= 0
    prevZg  = zgActive
    if zgActive then
        bAx   = vecAdd(vecScale(axes.up, 1 - tiltLev), vecScale(axes.fwd, tiltLev))
        zgVel = vecAdd(zgVel, vecScale(bAx, stkClimb * zgAcc * (1 + zgBurn * thrCmd)
                                            / 60 / sqrt(vecDot(bAx, bAx))))
        zgVel = vecAdd(vWorld, vecClamp(vecSub(zgVel, vWorld), zgLead))
    end
    zgE = vecToBody(vecSub(zgVel, vWorld), axes)
    -- position hold (sticks released in hover posture: decided by the input processor)
    posHold = gB(22)
    if not ((abandon or posHold) and horizSpd < posCaptSpd) then holdPos = pos end
    holdVel  = vecClamp(vecScale(vecSub(holdPos, pos), posKp), maxPosVel)

    -- ==========================================================================
    -- 2.5 Guidance: attitude setpoints
    -- ==========================================================================
    manual   = not abandon
    trimFree  = posHold or level or agility or not manual or rmtVel
    rLR     = abs(stkStr) >= stickDead and stkStr or 0
    pStk    = clamp(stkClimb - stkFwd, -1, 1)
    pUD     = abs(pStk) >= stickDead and pStk or 0
    trimWash  = trimWashK * ((trimFree or brake and pUD == 0 and rLR == 0)
                             and 1 or hovW)
    -- plane-mode datums; the bank stop yields to pitch. While the stick is held the pitch datum
    -- may lead the nose by pitchLeadMax only (the nose stops where it is let go); hands off it stays
    pitchHold, pDatumV = DATUM(pitchHold, pUD, planeTilt)
    if planeCmd >= 1 and pUD ~= 0 then
        pitchHold = clamp(pitchHold, pitch - pitchLeadMax, pitch + pitchLeadMax)
    end
    rollTrim, rDatumV = DATUM(rollTrim, -rollRateK * rLR, clamp(tiltSum - abs(pitchHold), 0, trimMaxR))
    tiltCmd   = rmtVel and 0 or stickTilt * dockScale * gndK
    -- hover stick attitude fades out with planeCmd as the datums fade in; auto-level = stick ->
    -- attitude with the same combined stop
    pitchTgt  = manual and (-tiltCmd * STK(stkFwd, fwdSpdH, fwdVHi) * hovW
                            + (level and planeTilt * pStk * planeCmd or pitchHold)) or 0
    rollPilot = manual and (level and -clamp(tiltSum - abs(pitchTgt), 0,
                                             lerp(tiltCmd, planeTilt, planeCmd)) * stkStr
                            or -tiltCmd * STK(stkStr, strSpdH, strVHi) * hovW + rollTrim) or 0
    rollTgt   = rollPilot
    -- the hold's velocity error tilts the craft
    posAuth = posHold and min(1, posAuth + posRamp) or 0
    -- ... not at speed (spdW): nose up at 55-80 m/s the hull carried the craft up at 13 m/s with
    -- the collective on its floor and down held. There the jets do the braking alone
    holdK   = posHold and posAuth * (dock and posDockK or posStdK) * (1 - spdW) or 1
    if posHold or rmtVel then
        pitchTgt  = pitchTgt - clamp(velTiltK * holdK * fwdOut,
                                     -velTiltMax * holdK, velTiltMax * holdK)
        rollTgt   = rollTgt  - clamp(velTiltK * holdK * strOut,
                                     -velTiltMax * holdK, velTiltMax * holdK)
    end
    -- fore/aft trim observer (hover, W/S centred: in bool 24)
    if gB(24) then
        defTrimR = clamp(defTrimR + defTrimK * clamp((vBody.z - prevFwdSpd) * 60 + GRAV * sin(pitch * TAU), -20, 20),
                         -defTrimMax, defTrimMax)
    end
    prevFwdSpd = vBody.z
    -- GND+ slope matching (0 outside it)
    pitchTgt = pitchTgt + gN(19)
    rollTgt  = rollTgt  + gN(20)
    -- setpoint shaping: slew, reference model, rate and acceleration feed-forward
    -- leaving agility / zero-g the attitude laws start from where the craft is: their reference
    -- model tracked level the whole time, and from 45 deg the law snapped back at 160-183 deg/s
    -- and overshot. From the attitude it returns at the reference model's own rate, no overshoot
    if aglWas and not agility then
        rmH.p, rmH.r, rmV.p, rmV.r, rmF.p, rmF.r, pitchSPs = SEED(pitch), SEED(roll), 0, 0, 0, 0, pitch
    end
    aglWas = agility
    pSlew    = lerp(attSlew, planeSlew, planeCmd)
    pitchSPs = pitchSPs + clamp(pitchTgt - pitchSPs, -pSlew, pSlew)
    pM, pRV, pRA      = REFM("p", pitchTgt, pSlew * 60)
    rollSPt, rRV, rRA = REFM("r", rollTgt + rDatumV / refW, attSlew * 60)
    pitchSPt = lerp(pM, pitchSPs, planeCmd)

    -- ==========================================================================
    -- 3 Stage 1
    -- ==========================================================================
    -- agility: body-rate setpoints, shaped by the input processor
    aglP, aglR = gN(31), gN(32)
    -- angle loops -> rate references
    attPSP = PID("pa", attKp, attKdP, pitchSPt, pitch, enable and not agility)
    attRSP = PID("ra", attKp, attKdP, rollSPt, roll, enable and not agility)
    pitchRef = agility and aglP or attPSP + lerp(pRV, pDatumV, planeCmd) * (1 + attKdP / 60)
    -- the AoA floor (agility, not zero-g, above aoaSpd: below it the AoA from the body velocity means
    -- nothing; a slow climb reads as a steep negative AoA): on the reference only; the rate trim
    -- stays the pilot's
    aoaOn = agility and not zgActive and absSpd > aoaSpd
    aoaFloor = lerp(aoaFloorLo, aoaFloorHi, clamp((absSpd - 200) / 150, 0, 1))
    if aoaOn then
        pitchRef = max(pitchRef, pitchRate - aoaD + aoaK * (aoaFloor - aoa))
    end
    rollRef  = agility and aglR or attRSP + rRV * (1 + attKdP / 60)
    -- INDI: zM = off / on the gear / airborne, for every loop. "On the gear" ends when the climb
    -- setpoint asks the craft off it, not 0.8 m up: flown through that first 0.8 m the on-gear law
    -- (a plain P on the rate, all of pitch on the cyclic at half its real authority) rang at 3 Hz
    -- and grew (+3.2, -6.6, +12 deg/s in pitch in the first 0.4 s of a lift-off)
    fly     = not (onGround or gearH < gndAvgH) or vzRamp > 0.5 or fly and vzRamp > 0
    zM      = enable and (fly and 2 or 1) or 0
    -- the jets' AoA envelope, and inside it the pitch trim for the pilot's rate: it has to build as
    -- the angle of attack does (a time constant of 1 / (pLagK x V)), or the nose is thrown at the
    -- new angle of attack and thrown back on release
    aoaScale = max(clamp((absSpd / aoaVref)^2, aoaScaleMin, 1), zgActive and 1 or hovW)
    jLo, jHi = -(zgActive and 0.6 or jetAoaDn) * aoaScale, aoaOn and aoa < aoaFloor - 0.008 and 1 or jetAoaUp * aoaScale
    pFF     = zM > 1 and not zgActive and clamp(pFF + (pTrimK * absSpd * (agility and aglP or pDatumV) - pFF) * min(1, pLagK * absSpd),
                               pJetB * jLo, pJetB * jHi) or 0
    vP      = INDI("p", pitchRate, pitchRef, iKw, zM, agility and 0 or pRA * hovW, pFF)
    -- INDI roll: booked authority follows the collective
    V2      = (absSpd / 100) ^ 2
    pivB    = pivRB * pivK * podTr                      -- the pod pivots' roll, while the pods push
    rollBn  = zgActive and rollBZ or rollBC * abs(colCmd) + rollB0 + rollBV * hovW * V2 + pivB
    rollOut = clamp(INDI("r", rollRate, rollRef, iKw, zM, agility and 0 or rRA, rTrimK * absSpd * (agility and aglR or rDatumV))
                    / rollBn, -rollOutMax, rollOutMax)
    jetW = zgActive and 1 or planeCmd + (onGround and not fly and 0 or jetHoverW * hovW)  -- the jets' share of pitch
    -- yaw: stick + turn coordination on the pilot's bank + heading hold
    -- agility (not zero-g, which flies sideways on purpose): at speed, while the yaw key is held,
    -- the nose is turned into the wind at yawLatK x the sideways speed, so the key asks for a few
    -- degrees of sideslip, not for 54 deg/s the airframe cannot fly at 370 m/s (that spirals).
    -- Only with the key: rolling at an angle of attack makes sideways speed too, and the term
    -- would then yaw the craft at ~27 deg/s through every rolling pull
    yawW   = min(planeCmd, spdW ^ 2)
    yawTgt = yawStickK * cmdYaw * (rmtVel and rmtYawK or 1)
             * lerp(yawSpK, yawSpKPlane, agility and 0 or yawW)
             + (zgActive and 0 or agility and yawLatK * vBody.x * yawW * abs(cmdYaw)
                or -GRAV * tan(clamp(rollPilot, -0.2, 0.2) * TAU) / max(horizSpd, coordVMin) / TAU)
             + (gB(13) and clamp(hdgK * ((gN(27) - atan(axes.fwd.x, axes.fwd.z) / TAU + 0.5) % 1 - 0.5), -hdgRateMax, hdgRateMax) or 0)
    yawSP  = yawSP + clamp(yawTgt - yawSP, -yawSlew, yawSlew)
    vY = INDI("y", yawRate, yawSP, iKw, zM)
    -- velocity loops (heading frame)
    fwdSP = (abandon or posHold) and vecDot(holdVel, hdgFwd)
            or (apOn and gN(28)
            or (rmtVel and stkFwd * rmtSpd
            or (cmdFwd * clamp(absSpd * 2, fwdVLo, fwdVHi) * (1 - fwdW)
                + fwdSpdH * fwdW)))
    strSP = (abandon or posHold) and vecDot(holdVel, hdgRt)
            or (rmtVel and stkStr * rmtSpd
            or cmdStr * clamp(absSpd * 2, strVLo, strVHi))
    if submerged then
        fwdSP = clamp(fwdSP, -subSpdMax, subSpdMax)
        strSP = clamp(strSP, -subSpdMax, subSpdMax)
    end
    fwdOut = PID("fwd", fwdKp, fwdKd, fwdSP, fwdSpdH, enable)
    strOut = PID("str", strKp, strKd, strSP, strSpdH, enable)

    -- ==========================================================================
    -- 4 Power
    -- ==========================================================================
    -- the climb-rate setpoint (in 29: the stick, every altitude hold and latch, never below 0 on
    -- the gear: the input processor's). Held at 0 until the rotor clutch is in: with U held before
    -- enable the collective sat at 0.78 on a closing clutch, and the rotors bit at 6 g (17 m/s of
    -- climb in 7 ticks, nose up)
    vzSP = rotorClutch < 1 and 0 or vzRamp + clamp(gN(29) - vzRamp, -vzSlew, vzSlew)
    vzRamp = vzSP
    vzCmd = clamp(vzSP, vertSpd - vzErrMax, vertSpd + vzErrMax)
    -- the collective hands over to the wings across tilt 0.5 -> 1
    planeW     = clamp(2 * planeCmd - 1, 0, 1)
    vertW      = zgActive and 0 or min(planeW, spdW)
    -- pitch allocation: the jets inside their AoA envelope; what they cannot take spills to the cyclic
    jetPDem    = jetW * vP / pJetB
    jetP       = clamp(jetPDem, jLo, jHi)
    pitchSpill = (jetPDem - jetP) * pJetB
    -- heave: rotor thrust = zK x collective x |collective|, inverted. Zero-g: no loop, the craft-up
    -- share of gravity + zKw x the vector's error there, less what the jets lift standing; and an
    -- inverse that is a straight line below half collective (finite through zero). The jet pattern's
    -- heave (zJetB, -97 m/s^2 per unit rear trim measured) is fed forward through a slew, jF,
    -- 0.05 per tick, in every mode: cancelling it at once steps the collective on every pitch input,
    -- and a stepped rotor overshoots 2-6x four ticks later (4-5 g jolts in zero-g, where no loop is
    -- behind it). In the hover the pattern never moves that fast
    vZ         = INDI("z", vertSpd, vzCmd, zKw, zM)
                 + (zM == 1 and zK * ((submerged and subFF or hoverFF)
                                      * (onGround and clamp(vzSP / max(climbNow, 0.1), 0, 1) or 1)) ^ 2 or 0)
    zKn        = zK * (1 + zKV * V2)
    jF         = jF + clamp(jetP - jF, -0.05, 0.05)
    x          = ((zgActive and GRAV * axes.up.y + zKw * zgE.y - zJet0 or vZ) - zJetB * jF) / zKn
    liftDemand = (x < 0 and -1 or 1) * sqrt(abs(x))
    if zgActive and abs(x) < 0.25 then liftDemand = 2 * x end
    -- (no direct lift here: a nose-down rate command pulling this band's collective down to -1
    -- fails at speed, where at 245 m/s the rotors at negative collective pitch the nose up as hard
    -- as the jets on their envelope push it down, and W does nothing at all)
    liftDemand = clamp(liftDemand, lerp(zM > 1 and (zgActive and -1 or 0.3) or 0, hoverFF, vertW),
                       lerp(1, hoverFF, vertW))
    -- roll differential first, then the common pulled in to fit
    rollCol = clamp(diffColK * rollOut, -diffColMax, diffColMax)
    colCmd  = clamp(enable and liftDemand or 0, abs(rollCol) - 1, 1 - abs(rollCol))
    cL, cR  = colCmd + rollCol, colCmd - rollCol
    -- booked per rotor: thrust = zK x c x |c| each, roll from their difference
    iPush("r", zgActive and rollBZ * rollOut
               or -rollBC / 1.2 * (cL * abs(cL) - cR * abs(cR)) + (rollB0 + rollBV * hovW * V2 + pivB) * rollOut)
    cycPitch = enable and clamp(((1 - jetW) * vP + pitchSpill) / pCycB, -1, 1) or 0
    iPush("p", pJetB * jetP + pCycB * cycPitch)
    iPush("z", zKn * (cL * abs(cL) + cR * abs(cR)) / 2 + zJetB * jetP)
    -- thrust: the lever scaled by what the tilt state may have (thrL), or the speed floor, or the
    -- brake, on the jets; the fan (and the boost detent on it) comes in with the tilt alone
    thrL     = thrCmd * max(thrHov, planeW ^ 2)
    thrFloor = clamp((planeSpdMin * planeW - fwdSpdH) / 300, 0, planeW / 16)
    thrOut  = brake and -thrBrakeMax or enable and not gB(2) and not zgActive and max(thrL, thrFloor) or 0
    fanThr = thrOut > 0 and thrCmd * planeW ^ 2 or 0
    boostValve = fanThr >= boostOnLever and boostValveMax or 0
    -- pods: pivot cap near the ground, hover tail-lift trim on the standing cyclic, cruise switch, grip
    pivotCap = lerp(gearUp and pivotGndUp or pivotMaxGnd, pivotHover,
                    clamp((min(hRL, hRR) - pivotClrLo)
                          / (pivotClrHi - pivotClrLo), 0, 1))
    -- (not in agility or zero-g: there the cyclic carries rate commands, and in zero-g the trim
    -- ran from 6.6 to 9.3 RPS before a pod shook the craft at 5.5 Hz in plane posture)
    if enable and not onGround and planeCmd < 0.05 and podGrip >= 1 and not agility
       and pivotCap >= pivotHover and horizSpd < podTrimSpd then
        podLift = clamp(podLift + podLiftK * cycPitch, 0,
                        podThrK * podRpsHoverMax ^ 2)
    end
    rpsHovS = rpsHovS + clamp(clamp(sqrt(podLift / sin(pivotHover * TAU / 4) / podThrK), podRpsHoverMin, podRpsHoverMax)
                              - rpsHovS, -podRpsSlew, podRpsSlew)
    -- podTr: the pods' thrust as the pivots will meet it (the setpoint's state, podDOn / podDOff late)
    podOn  = rpsSide > 500                  -- (the hover trim, 4-12, moves: compare with the cruise)
    podT   = podOn == podWas and podT + 1 or 0
    podWas = podOn
    podTr  = podT >= (podOn and podDOn or podDOff) and (podOn and 1 or 0) or podTr
    rearPivotSP = enable
                  and clamp(lerp(min(math.asin(min(1, podLift / max(podThrK * rpsHovS ^ 2, 0.001))) / (TAU / 4), pivotHover),
                                 0, planeCmd), 0, pivotCap)
                      - pivotFF * planeCmd * podTr
                  or 0
    rearPivot   = rearPivot + clamp(rearPivotSP - rearPivot, -pivotSlew, pivotSlew)
    podReq  = thrCmd >= podOnLever and thrOut > 0 and planeCmd >= 1
    rpsSide = rpsHovS + (podRpsCruise - rpsHovS)
              * ((podReq and podGrip >= 1) and 1 or 0)
    podOffT = rpsSide > rpsHovS and 0 or podOffT + 1
    podGrip = min((enable and not onGround and (planeCmd < podFreePc
                   or podReq or podOffT < podGripHold)) and 1 or 0,
                  podGrip + podGripSlew)

    -- ==========================================================================
    -- 5 Mixer
    -- ==========================================================================
    sN(1, -jetP / 2)
    sN(2, clamp(mixRollRear*rollOut + jetP, -1, 1))
    sN(3, clamp(-mixRollRear*rollOut + jetP, -1, 1))
    frontF   = max(thrOut, 0)
    sN(4, frontF)
    sN(5, frontF)
    -- rear common: null + trim - hover speed loop - thrust + brake, slewed
    fA      = INDI("f", -zgE.z, 0, zKw, zgActive and zM or 0)
    defC    = zgActive and zM > 1 and defFor(fA)
              or clamp(defNeutralR + defTrimR - mixFwd*fwdOut - jetFwdK*frontF
                       - (1 - defNeutralR)*min(thrOut, 0), 0, 1)
    defCs   = defCs + clamp(defC - defCs, -jetSlew, jetSlew)
    -- yaw couple: solve YG for the wanted moment by bisection; the common moves to keep it two-sided
    -- wanted rear strafe differential; its yaw moment is added to what the couple must deliver
    strD = clamp(zgActive and (GRAV * axes.r.y + zKw * zgE.x) / strLatB or mixStrRear * strOut, -strMax, strMax)
           * (zgActive and 1 or 1 - max(planeCmd, spdW))
    yLo, yHi = -0.5, 0.5
    for i = 1, 16 do
        rearYaw = (yLo + yHi) / 2
        defC    = clamp(defCs, abs(rearYaw), 1 - abs(rearYaw))
        if YG(defC + rearYaw) - YG(defC - rearYaw) < 2 * (vY - strYawB * strD) then
            yLo = rearYaw else yHi = rearYaw end
    end
    defRL   = defC - rearYaw
    defRR   = defC + rearYaw
    strHead = min(defRL, defRR, 1 - defRL, 1 - defRR)
    strR    = clamp(strD, -strHead, strHead)
    iPush("y", (YG(defRR) - YG(defRL)) / 2 + strYawB * strR)
    -- (zero-g forward loop) booked on the common alone: what the couple takes from the thrust is then
    -- a disturbance the loop removes. Booked in every mode, so the loop starts from the thrust the
    -- craft has when zero-g is switched on
    iPush("f", jetThrK * (YG(defNeutralR) - YG(defCs)))
    sN(6, defRL + strR)
    sN(7, defRL - strR)
    sN(8, defRR + strR)
    sN(9, defRR - strR)
    sN(10, cL)
    sN(11, cR)
    sN(12, cycPitch)
    sN(13, cycPitch)
    sN(14, boostValve)
    rotorClutch = rotorClutch
                  + clamp((enable and 1 or 0) - rotorClutch, -0.02, 0.02)
    sN(15, rotorClutch)
    sN(16, fanThr)
    -- the pod pivots apart for roll (their mean, and with it the thrust line, is untouched)
    pivR = zgActive and 0 or -pivK * podTr * rollOut
    sN(17, rearPivot + pivR)
    sN(18, rearPivot - pivR)
    podCl = podGrip > 0.001 and 0.5 + 0.5 * podGrip or 0
    sN(19, podCl)
    sN(20, podCl)
    sN(21, rpsSide)
    -- telemetry
    sN(22, rollRate)
    sN(23, pitchRate)
    sN(24, yawRate)
    sN(25, pitchRef)
    sN(30, rollRef)
    sN(26, vertSpd); sN(27, horizSpd)
    sN(28, pitch);   sN(29, roll)
    sN(31, liftDemand); sN(32, planeCmd)
    sB(1, fanThr > 0)
    sB(2, gB(23))
    sB(3, gB(7))
    sB(4, zgActive)
    sB(5, gB(8))
    sB(6, onGround)
    sB(7, abandon or posHold)
    -- pilot and mode telemetry: sticks pushed + / -, input bools 1-16
    for i = 21, 24 do sB(i - 13, gN(i) > 0); sB(i - 9, gN(i) < 0) end
    for i = 1, 16 do sB(i + 15, gB(i)) end
end
