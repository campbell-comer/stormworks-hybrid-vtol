---@diagnostic disable: undefined-global

--[[
SV-1 input processor: the fly-by-wire stage between the pilot and the FCS (Stormworks: Build
and Rescue vehicle microcontroller). It and src/hybrid-fcs.lua are one build.

It owns the pilot-side automatics: autopilot (waypoint -> heading + speed), altitude hold,
heading-hold selection, the FCS's mode layer (tilt state, brake, position hold, climb-rate
setpoint, ground regime), and terrain avoidance, which only modifies the pilot's commands:
  * a CA climb floor on the U/D axis (hover: climb rate; plane mode: pitch-up rate; the same
    axis means "up" in both), and
  * a cap on W (forward) as the forward score rises.
It never touches an actuator; the FCS stays the only thing that flies.

The output is laid out as the FCS bus: nums 14-32 and bools 1-24 sit on the FCS's own
channels, so this composite is the FCS bus base and only the physics sensor (nums 1-13) is
written on top of it. Every FCS bool passes through here, so the panel bools are wired once.

INPUT (bus base = the terrain-fusion MC's output, nums 1-20 + 31-32 / bools 1-7 in place;
this script's own channels follow straight on):
  nums  1-3 position | 4 gearH | 14 aeroK | 15-17 raw legs |
             18 clearAhead | 19 slopeAhead | 20 sideSlope | 31 fwdScore |
             32 finalScore (all terrain fusion; this script derives no
             terrain geometry of its own)
        21 seat A/D (roll)   22 seat W/S (pitch)  23 arrows L/R (yaw)
        24 arrows U/D (lift) 25 thrust lever      26 tilt lever (0 hover .. 1 plane)
        27 AP waypoint east (m)  28 AP waypoint north (m)
        29 ALT target (m)        30 HDG bug (turns)
  bools 1 submerged (from terrain fusion)
        8 FCS enable | 9 autoland | 10 zero-g button | 11 agility |
        12 AP button | 13 ALT button | 14 seat occupied | 15 CA arm (unwired =
        terrain avoidance off) | 16 player in cockpit | 17 gear up |
        18 HDG button | 19 auto-level | 20 automation disconnect (held: AP,
        ALT, HDG and CA all stand down) | 21 gear contact | 22 pods ready
        (pod controller) | 23 GND | 24 GND+ | 25 dock |
        26 heavy lift | 27 remote; 21-27
        pass through to the FCS
OUTPUT (= the FCS bus, wired straight into the FCS)
  nums  1-13 empty: the FCS's own physics-sensor write fills them
        14 gearH (passed through: FCS on-ground test)
        15-17 raw legs, passed through
        18 tilt    = the tilt lever 0..1 with its detents (the FCS's burn axis in
                     zero-g and its "forward flight asked for" weight)
        19-20 GND+ slope matching: the slope ahead and to the side, turns, within
                     +-maxMatchTilt, as pitch and roll target offsets; 0 outside GND+
        21-24 processed sticks A/D, W/S (both ramped in the hover, stkRamp), yaw, U/D
        25 thrust lever
        26 planeCmd = the tilt state 0..1. It follows the tilt lever (detents:
                     >= 0.9 is 1, <= 0.05 is 0) at planeRateUp / planeRate per tick,
                     never below what the speed still holds up
        27 hdgSP   heading-hold datum, turns (AP bearing or the bug)
        28 apFwd   AP forward speed demand, m/s
        29 vzSP    the climb-rate setpoint, m/s: the U/D stick, or ALT /
                     autoland / ground hover / remote, or abandon's height hold, or
                     the seat altitude latch; never below 0 on the gear
        30 spd     ground speed from the position, m/s (telemetry only: the FCS does not read
                   in 30)
        31 aglP     agility / zero-g pitch-rate setpoint, turns/s, led while it
        32 aglR     moves; and the roll-rate setpoint
  bools (FCS bool order) 1 FCS enable | 2 autoland | 3 zero-g active
        (button or auto) | 4 agility (effective: auto-level / remote
        veto applied) | 5 apOn | 6 altOn | 7 ground regime | 8 advanced-terrain
        regime (7 / 8: enabled, off the gear, under 400 m) | 9 abandoned
        (pilot-loss ladder) | 10 submerged | 11 on ground | 12 gear up | 13 hdgOn |
        14 auto-level | 15 dock | 16 remote | 17 gear contact |
        18 pods ready | 19 CA active (telemetry, HUD) | 20 heavy lift |
        21 brake (tilt lever below the tilt state) | 22 position hold (sticks
        released in hover posture, or autoland) | 23 a leg above 10 m (the
        HUD's airborne flag) | 24 the fore/aft trim observer may learn

No MC properties. Every tunable is a literal below.

---------------------------------------------------------------------------
Telemetry channel labels
---------------------------------------------------------------------------
  Record Nums Up to Ch: 32 / Record Bools Up to Ch: 24
  Num labels:
     14 gearH / 15 legF / 16 legRL / 17 legRR /
     18 tilt / 19 matchP / 20 matchR / 21 cmdStr /
     22 cmdFwd / 23 cmdYaw / 24 cmdClimb / 25 lever /
     26 planeCmd / 27 hdgSP / 28 apFwd / 29 vzSP /
     30 spd / 31 aglP / 32 aglR
  Bool labels:
     1 enable / 2 alnd / 3 zgActive / 4 agility /
     5 apOn / 6 altOn / 7 gndReg / 8 advReg /
     9 abandon / 10 submerged / 11 onGround / 12 gearUp /
     13 hdgOn / 14 level / 15 dock / 16 remote /
     17 contact / 18 podsReady / 19 caOn / 20 heavy /
     21 brake / 22 posHold / 23 anyHigh / 24 fwdLearn
---------------------------------------------------------------------------
]]

gN, gB = input.getNumber, input.getBool
sN, sB = output.setNumber, output.setBool
TAU = math.pi * 2
abs, min, max, sqrt, atan, tan = math.abs, math.min, math.max, math.sqrt, math.atan, math.tan
function clamp(v, lo, hi) return v < lo and lo or v > hi and hi or v end

-- =========================================================
-- Tunables
-- =========================================================
stickDead = 0.05   -- = the FCS's stickDead (displaced-stick test)
gndAvgH   = 0.8    -- = the FCS's: gear down + gearH below this = on ground
-- autopilot
apSpd     = 60     -- m/s cruise demand
apSlow    = 0.3    -- m/s per m of distance: tapers the speed on approach
apArrive  = 15     -- m: inside this the AP hands over to the position hold
-- altitude hold: m/s of climb per m of error, and its limit (also the seat and remote
-- altitude latches)
altKp     = 0.3
altVMax   = 5
-- autoland, ground hover and the remote latch all reach the FCS as the altitude-hold climb
-- rate (out 29 with bool 6), so the FCS holds no code for them.
-- Autoland: descent rate = clamp(gear height x alndK, alndVMin, alndVMax)
alndK, alndVMin, alndVMax = 0.25, 0.4, 4
-- ground hover (GND / GND+): hold the height above the ground that the craft had when GND came
-- on or U/D was last released, never under rideMin + rideK x speed, measured to the lower
-- of the ground below and the ground where the look-ahead laser lands, with
-- the terrain's slope fed forward as a climb rate. The collective flies it
-- (hover posture, any speed that posture reaches with the thrust lever).
rideMin, rideK = 4, 0.25       -- m, and m per m/s of ground speed
gndKp          = 1             -- m/s of climb per m of height error
gndVUp, gndVDn = 30, 6         -- m/s limits (climb / descend)
-- ground hover's nose: nose down on W the hull pushes the craft down (-20 m/s^2 per
-- (V/100)^2 at 13 deg) and the collective has nothing left: at 85-90 m/s full
-- collective climbs 6 m/s, and a 35 m cliff seen 3 s out is not cleared. So while the craft climbs
-- slower than the law asks, by more than gndNoseLo, the W stick is capped: 0 (level) at gndNoseLo
-- + gndNoseSpan, full S (nose up, which lifts and brakes) at twice the span. Hover posture only
gndNoseLo, gndNoseSpan = 2, 3  -- m/s of missing climb rate; m/s per unit of stick
gndNoseBack = 0.005            -- per tick: how fast W comes back (3.3 s for all of it)
gndCap, gndVz = 1, 0
gndH, gndPrev, rmtAlt, rmtPrev, trk = 0, false, 0, false, 0
-- terrain avoidance (armed by in bool 15)
caK       = 1      -- U/D floor at finalScore 1 (1 = full stick: 5 m/s climb
                   -- in hover, planePRate 32.4 deg/s pitch-up in plane mode);
                   -- the floor is -1 (no limit) at score 0
caFwdK    = 1      -- W cap = 1 - caFwdK x fwdScore
caSpd     = 20     -- m/s of ground speed at which the climb floor is whole. In a hover it
                   -- is not there: with it, down held with the gear up stopped the craft
                   -- 3.8 m up (the ground score's half), waiting there for the gear
-- stick ramp: with the seat at 100% sensitivity A/D and W/S are keys, 0 or +-1, so every
-- tap would be a full +-14.4 deg hover bank or pitch (a reversal swung 29 deg at 75 deg/s).
-- They move toward the key at stkRamp per tick: a short tap is a
-- small correction, a hold reaches full authority in 0.3 s. A setpoint
-- shaping of the pilot's command, not a sensor filter. It belongs to the
-- hover's stick = attitude law only: where the stick is a rate (plane
-- posture, agility, zero-g) a tap is already a small correction and the
-- ramp would be 0.3 s of lag, so it fades out with the tilt lever and is off in
-- agility and zero-g.
stkRamp   = 1 / 18
-- agility / zero-g rate setpoints: the sticks as body rates (turns/s at full
-- stick), slewed per tick. U/D adds pitch with the tilt lever (in zero-g
-- it is the burn instead). While a setpoint is moving it is sent aglLead
-- ticks ahead of itself: the FCS rate loop answers a setpoint over ~10 ticks,
-- and the lead is what starts a rotation at once and stops it when the key
-- is released (without it the nose travelled on 20-50 deg after a release).
aglPitchRate, aglRollRate, aglSlew = 0.35, 0.6, 0.06
aglLead = 6
aglP, aglR = 0, 0
-- the FCS's mode layer lives here because the FCS is at its size limit. Everything below
-- reaches the FCS one tick later, exactly as the sticks and mode bools it is computed from
-- do; only the speed and the height it uses are a tick older than the FCS's own, and they
-- come from the position (so they are the sensor's, 4.5 m ahead of the centre of mass: the
-- seat latch's stopping distance is the one place that shows).
--   tilt state: slew down / up per tick, the speed band that still holds plane posture up
planeRate, planeRateUp   = 0.02, 0.006
vMinBlend, planeSpdMin   = 20, 70
--   position hold: capture speed, velocity per metre, its cap (abandon's height hold here)
posCaptSpd, posKp, maxPosVel = 2, 0.6, 2
--   climb: m/s at full U/D (x heavyK in heavy lift), dock's descent scale and its slew, the seat
--   latch's stopping distance (the FCS's vzSlew), GND+ slope matching limit, airborne leg height
maxClimbRate, heavyK     = 5, 3
dockK, dockSlew          = 0.35, 0.01
--   gear down: every descent slower (gearK: full down is 2.0 m/s), and the flare below
gearK                    = 0.4
learnSpd                 = 5
--   gear down: the descent is a flare, no faster than flareK x the height over the ground (or the
--   sea), never held under flareV (a flat scale on every descent would crawl at 1.75 m/s all
--   the way down)
flareK, flareV           = 0.7, 1.75
vzSlew                   = 0.2
maxMatchTilt             = 0.04
legHiThresh              = 10
planeCmd, holdY, dockScale, seatAlt, prevSeatAH = 0, 0, 1, 0, false
vE, vN, vU, dtk = 0, 0, 0, 0
rampStr, rampFwd = 0, 0

function onTick()
    -- -----------------------------------------------------
    -- Inputs
    -- -----------------------------------------------------
    gearH       = gN(4)     -- terrain fusion's gear height (lowest leg, vertical)
    fwdScore    = gN(31)
    finalScore  = gN(32)
    aeroK       = gN(14)
    posX, posY, posZ = gN(1), gN(2), gN(3)
    cmdStr, cmdFwd, cmdYaw, cmdClimb = gN(21), gN(22), gN(23), gN(24)
    lever  = gN(25)
    -- tilt lever with detents: the top tenth is full plane, the bottom twentieth is hover
    -- (a lever resting at 0.96 never brings planeCmd to 1, and the pods and the pitch leash
    -- engage at full tilt only). The two tests are also the 0..1 clamp.
    tilt   = gN(26)
    tilt   = tilt >= 0.9 and 1 or tilt > 0.05 and tilt or 0
    wpE, wpN, altTgt, hdgTgt = gN(27), gN(28), gN(29), gN(30)
    submerged = gB(1)
    enable  = gB(8)
    alnd    = gB(9)
    zgBtn   = gB(10)
    apBtn   = gB(12)
    altBtn  = gB(13)
    seatOcc = gB(14)
    caArm   = gB(15)
    playerIn = gB(16)
    gearUp  = gB(17)
    hdgBtn  = gB(18)
    level   = gB(19)
    discon  = gB(20)   -- automation disconnect, held
    contact = gB(21)   -- gear weight-on-wheels
    podsRdy = gB(22)   -- pod controller (passed through)
    gndOn   = gB(23)   -- GND   (passed through)
    gndAdv  = gB(24)   -- GND+  (passed through)
    dock    = gB(25)   -- dock  (passed through)
    heavy   = gB(26)   -- heavy lift (main panel; passed through)
    rmtOn   = gB(27)   -- remote (last on the panel chain)
    -- the FCS's effective agility (auto-level outranks it, remote refuses it)
    agility = gB(11) and not level and not rmtOn

    -- ground velocity from the position (exact: the difference since the last new sample) and the
    -- track it flies. A sample that does not arrive (the same position twice, then a double step)
    -- is waited for: about once a second the speed would otherwise read 0 and then twice itself
    -- for a tick each, and every law on it would jump. Three ticks without a change = standing still.
    -- (lastX / lastY / lastZ start empty: the first tick's velocity is 0, not the distance from
    -- the map's origin. The seat latch and the tilt state read it)
    dtk = dtk + 1
    if posX ~= lastX or posZ ~= lastZ or posY ~= lastY or dtk > 2 then
        vE, vN, vU = (posX - (lastX or posX)) * 60 / dtk, (posZ - (lastZ or posZ)) * 60 / dtk, (posY - (lastY or posY)) * 60 / dtk
        lastX, lastZ, lastY, dtk = posX, posZ, posY, 0
    end
    spd = sqrt(vE * vE + vN * vN)
    if spd > 2 then trk = atan(vE, vN) / TAU end

    -- -----------------------------------------------------
    -- Terrain avoidance: modifies the pilot's commands only
    -- -----------------------------------------------------
    -- Off on the gear, in autoland (it is landing on purpose) and in
    -- agility (the pilot asked for no automatics). The climb floor is a
    -- max(), so the pilot can always climb harder and can never push the
    -- craft down into what the score sees; the W cap only ever takes
    -- forward demand away (S, the brake, is never touched).
    -- The floor runs from -1 (full down stick allowed) at score 0 to caK
    -- at score 1, so the permitted descent shrinks as the score rises and
    -- reaches zero at score 0.5. (A floor of caK x score would be 0 with
    -- nothing seen, and max(stick, 0) would make descent impossible
    -- whenever the gear is up.)
    -- The floor fades out below caSpd of ground speed: it is there to keep a
    -- moving craft off what is ahead, not to hold a hovering one off the ground it is landing on.
    -- And it stands down while ground hover is on: that law owns the height there, and a floor
    -- pushing the U/D axis out of its deadband would switch it off (5 m/s of climb for its 30).
    caOn    = caArm and enable and gearUp and not alnd and not agility
              and not discon and not (gndOn and gearH < 400)
    caClimb = caOn and (caK + 1) * finalScore * min(1, spd / caSpd) - 1 or -1
    caFwd   = caOn and 1 - caFwdK * fwdScore or 1
    if caOn then
        cmdClimb = max(cmdClimb, caClimb)
        cmdFwd   = min(cmdFwd, caFwd)
    end
    -- ground hover's nose: the climb rate the FCS is flying to (gndVz) against the one the craft has
    gndCap = gndPrev and not agility and planeCmd < 0.5
             and min(1, gndCap + gndNoseBack, max(0, 1 - (gndVz - vU - gndNoseLo) / gndNoseSpan)) or 1
    cmdFwd = min(cmdFwd, gndCap)
    ramp    = (agility or zgBtn) and 1 or stkRamp + (1 - stkRamp) * tilt
    rampStr = rampStr + clamp(cmdStr - rampStr, -ramp, ramp)
    rampFwd = rampFwd + clamp(cmdFwd - rampFwd, -ramp, ramp)

    -- -----------------------------------------------------
    -- Pilot-loss ladder. The only copy: the FCS reads zgActive / abandon /
    -- onGround (and agility) from out bools 3 / 9 / 11 / 4 instead of
    -- recomputing them (FCS size).
    -- -----------------------------------------------------
    onGround = not gearUp and (contact or gearH < gndAvgH)
    zgAuto   = not seatOcc and playerIn and not onGround and not rmtOn
    abandon  = enable and not seatOcc and not playerIn
               and not onGround and not rmtOn
    zgActive = enable and (zgBtn or zgAuto) and not abandon

    -- -----------------------------------------------------
    -- Autopilot: bearing -> heading datum, distance-tapered speed,
    -- hands over to the position hold inside apArrive
    -- -----------------------------------------------------
    apE, apNo = wpE - posX, wpN - posZ
    apDist = sqrt(apE * apE + apNo * apNo)
    apOn   = enable and apBtn and not alnd and not agility and not discon
             and not zgActive and not abandon and apDist > apArrive
    apBrg  = atan(apE, apNo) / TAU
    apFwd  = min(apSpd, apDist * apSlow)

    -- heading hold selection: engages only with the yaw stick centred;
    -- the AP borrows it and points it at the waypoint
    hdgOn = enable and (hdgBtn or apOn) and not agility and not discon
            and abs(cmdYaw) < stickDead
    -- VEC (main panel): a bug of 2 = prograde, the nose on the track; 3 = retrograde, against it
    hdgSP = apOn and apBrg or hdgTgt >= 2 and trk + (hdgTgt - 2) / 2 or hdgTgt

    -- altitude hold: stands down while U/D is displaced, including by
    -- the CA floor, which then owns the climb
    altOn = enable and altBtn and not alnd and not discon
            and abs(cmdClimb) < stickDead
    altVz = clamp((altTgt - posY) * altKp, -altVMax, altVMax)
    free  = enable and not zgActive and not abandon and not alnd and not onGround
            and abs(cmdClimb) < stickDead
    -- remote: the altitude latches while the climb stick is centred
    rmtHold = free and rmtOn
    if rmtHold and not rmtPrev then rmtAlt = posY end
    rmtPrev = rmtHold
    if rmtHold then altOn, altVz = true, clamp((rmtAlt - posY) * altKp, -altVMax, altVMax) end
    -- ground hover: 18 = height over the look-ahead hit, 19 = slope ahead (turns)
    hEff = min(gearH, gN(18))
    hvr  = free and gndOn and not discon and gearH < 400
    if hvr and not gndPrev then gndH = hEff end
    gndPrev = hvr
    if hvr then
        altOn = true
        altVz = clamp((max(gndH, rideMin + rideK * spd) - hEff) * gndKp
                      + spd * tan(gN(19) * TAU), -gndVDn, gndVUp)
    end
    -- the FCS slews its climb setpoint at vzSlew per tick: the same here, for the W cap (against
    -- the raw demand a one-tick jump in it took W away for three seconds)
    gndVz = hvr and gndVz + clamp(altVz - gndVz, -vzSlew, vzSlew) or vU
    if enable and alnd and not onGround then
        altOn, altVz = true, -clamp(gearH * alndK, alndVMin, alndVMax)
    end

    -- -----------------------------------------------------
    -- The FCS's mode layer: the same laws, on what this script sends the FCS:
    -- rampStr / rampFwd are its sticks, tilt its tilt lever, agl its agility
    -- -----------------------------------------------------
    -- tilt state: planeCmd follows the tilt lever, never below what the speed still holds up;
    -- a lever below it = the automatic brake
    rmtVel = rmtOn and enable
    if alnd or rmtVel or abandon then
        planeCmd = max(0, planeCmd - planeRate)
    elseif tilt >= planeCmd then
        planeCmd = min(tilt, planeCmd + planeRateUp)
    else
        planeCmd = max(tilt, planeCmd - planeRate,
                       min(planeCmd, clamp((spd - vMinBlend) / (planeSpdMin - vMinBlend), 0, 1)))
    end
    brake = enable and not alnd and not zgActive and tilt < planeCmd - 0.02
    -- how far forward flight has been asked for (the tilt lever counts at once), and what waits on it
    fwdW  = max(planeCmd, tilt, clamp(lever, 0, 1))
    agl   = agility or zgActive
    posHold = enable and not onGround and not abandon and not agl and not apOn
              and (alnd or (abs(rampFwd) < stickDead and abs(rampStr) < stickDead and fwdW < 0.05))
    -- ... and only standing still (learnSpd): at speed what it measures is drag, and it would trim
    -- the jets forward against it until S could not stop the craft
    fwdLearn = enable and not onGround and not agl and not apOn
               and fwdW < 0.05 and abs(rampFwd) < stickDead and spd < learnSpd
    groundReg = enable and gndOn and not onGround and gearH < 400
    advReg    = groundReg and gndAdv
    -- climb-rate setpoint: abandon's height hold (the vertical part of the FCS's position hold),
    -- else the U/D stick (gentler down in dock); ALT / autoland / ground hover / remote over it;
    -- the seat altitude latch when nothing else holds and U/D is released (it latches where the
    -- craft will have stopped); with the gear down the flare; never below 0 on the gear
    if not ((abandon or posHold) and spd < posCaptSpd) then holdY = posY end
    dockScale = dockScale + clamp((dock and dockK or gearUp and 1 or gearK) - dockScale, -dockSlew, dockSlew)
    vzSP = abandon and clamp((holdY - posY) * posKp, -maxPosVel, maxPosVel)
           or cmdClimb * maxClimbRate * (heavy and heavyK or 1) * (1 - planeCmd)
              * (cmdClimb < 0 and dockScale or 1)
    if altOn then vzSP = altVz end
    seatAH = enable and not zgActive and not abandon and not alnd and not onGround
             and not groundReg and not rmtVel and not altOn and abs(cmdClimb) < stickDead
             and not (planeCmd >= 0.5
                      and abs(clamp(clamp(cmdClimb, -1, 1) - clamp(rampFwd, -1, 1), -1, 1)) >= stickDead)
    if seatAH and not prevSeatAH then seatAlt = posY + vU * abs(vU) / (120 * vzSlew) end
    prevSeatAH = seatAH
    if seatAH then vzSP = clamp((seatAlt - posY) * altKp, -altVMax, altVMax) end
    if not gearUp then vzSP = max(vzSP, -max(flareV, flareK * min(gearH, posY))) end
    if onGround then vzSP = max(vzSP, 0) end

    -- -----------------------------------------------------
    -- Output
    -- -----------------------------------------------------
    sN(14, gearH)                        -- gear height -> FCS in 14
    for i = 15, 17 do sN(i, gN(i)) end  -- legs through to the FCS
    sN(18, tilt)
    for i = 19, 20 do                   -- GND+ slope matching
        sN(i, advReg and clamp(gN(i), -maxMatchTilt, maxMatchTilt) or 0)
    end
    sN(21, rampStr); sN(22, rampFwd)    -- stick ramp
    sN(23, cmdYaw);  sN(24, cmdClimb)
    -- ground hover's cap takes the thrust lever away with W (it is 1 outside ground hover and
    -- from tilt 0.5 up): the hover's stick is slow, and speed there is the lever's
    sN(25, lever * gndCap); sN(26, planeCmd)
    sN(27, hdgSP);   sN(28, apFwd);   sN(29, vzSP)
    -- (the U/D + W/S sum is clamped to one stick's worth: unclamped, W + down asked for 252 deg/s
    -- nose down, and at 350 m/s the craft departed and the loop then held the tumble at that rate)
    aglDP = clamp(aglPitchRate * clamp((zgActive and 0 or clamp(cmdClimb, -1, 1) * tilt) - rampFwd, -1, 1) - aglP, -aglSlew, aglSlew)
    aglDR = clamp(-aglRollRate * rampStr - aglR, -aglSlew, aglSlew)
    aglP, aglR = aglP + aglDP, aglR + aglDR
    sN(30, spd)
    sN(31, aglP + aglLead * aglDP); sN(32, aglR + aglLead * aglDR)
    -- the whole FCS bool bus, in FCS order (panel bools pass straight
    -- through; 3/4/5/6/9/11/13 are this script's results)
    sB(1, enable);   sB(2, alnd);     sB(3, zgActive); sB(4, agility)
    sB(5, apOn);     sB(6, altOn);    sB(7, groundReg); sB(8, advReg)
    sB(9, abandon);  sB(10, submerged); sB(11, onGround); sB(12, gearUp)
    sB(13, hdgOn);   sB(14, level);   sB(15, dock);    sB(16, rmtOn)
    sB(17, contact); sB(18, podsRdy); sB(19, caOn); sB(20, heavy)
    sB(21, brake);   sB(22, posHold)
    sB(23, gN(15) > legHiThresh or gN(16) > legHiThresh or gN(17) > legHiThresh)
    sB(24, fwdLearn)
end
