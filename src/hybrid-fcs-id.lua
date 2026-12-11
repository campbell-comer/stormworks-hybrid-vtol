--[[
SV-1 Leviathan: automatic identification build, flight-control half (Stormworks: Build and Rescue
microcontroller Lua)

For one recorded flight, in place of src/hybrid-fcs.lua, together with src/input-processor-id.lua
in place of the input processor (and the terrain-fusion MC as it is: it passes the attitude on to
the virtual pilot). Never the everyday build.

What it is: src/hybrid-fcs.lua's own laws, every one (sense, modes, zero-g, position hold, the trim
observer, guidance, the AoA floor, INDI, allocation, mixer), with the modes this flight does not use
cut out (remote, HDG / AP, autoland, auto-level, abandon, submerged, GND+ slope matching) and the
pods' hover trim held fixed. The virtual pilot is in src/input-processor-id.lua: it flies the
program through the real input processor (sticks, levers, buttons) and tells this script, on the
bus, when to excite (in 28) and the program clock (in 30). This script adds:
  Excitation: twelve actuator groups, each its own random steps (length 4-30 ticks, drawn
    independently), on top of what the laws command, wherever in 28 says so (x eG; eG = 0 is the
    proof against the main build): 1 front jet trim | 2 rear trims together | 3 rear trims apart |
    4 collective (slewed 0.03 per tick to a level held 0.9-1.3 s: +-0.25 about the law in hover
    posture and zero-g, never under the 0.3 floor outside zero-g; -1..0.75 in plane posture) |
    5 collective apart | 6 cyclic | 7 rear deflector couple | 8 rear strafe differential | 9 rear
    deflector common | 10 cyclic L against R | 11 pod pivots L against R | 12 pod pivots
    together (sized for the pods at 1000 RPS, where 0.05 was more pitch than the jets). While the
    excitation holds the collective below the plane posture's band, roll is booked flat (rollBZ,
    as in zero-g) and the cyclic is not used (its moment reverses with the rotors' thrust).
  Telemetry, in place of the HUD's: body velocity at the CoM, the pitch-rate reference, the
    program clock with the run's seed, and in bools which way up, the modes, the stick directions.
  The seed: this script's random numbers start from the ticks between spawn and the enable, so
    every flight excites differently (the virtual pilot's seed is on out 31, in the clock).

Analysis: tools/fit_id4.py.

INPUT    as src/hybrid-fcs.lua, plus in 28 the excitation scale (0 / 1) and in 30 the virtual pilot's
         clock (seed x 10000 + program tick), both from src/input-processor-id.lua
OUTPUT numbers  1-21 the actuators, as the main build | 22-24 body rates | 25-27 body velocity at
  the CoM (right, up, forward) | 28-29 nose and right-wing elevation (turns) | 30 pitch-rate
  reference (turns/s) | 31 idClk = seed x 10000 + program tick | 32 planeCmd
OUTPUT bools    1 agility | 2 inverted (craft-up below the horizon: with 28-29 the whole gravity
  vector) | 3 brake | 4 zero-g | 5 the AoA floor active | 6 on ground | 7 position hold | 8-15
  sticks pushed + / - (as the main build) | 16 excitation on | 17 fly | 18 heavy lift | 19 the pods
  ramped (the virtual pilot's p segments)

---------------------------------------------------------------------------
Telemetry channel labels
---------------------------------------------------------------------------
  Record Nums Up to Ch: 32 / Record Bools Up to Ch: 19
  Num labels:
     1 tF / 2 tRL / 3 tRR / 4 fdefL /
     5 fdefR / 6 rLdefL / 7 rLdefR / 8 rRdefL /
     9 rRdefR / 10 colL / 11 colR / 12 cycL /
     13 cycR / 14 boostValve / 15 rotorClutch / 16 fanThr /
     17 pivotL / 18 pivotR / 19 podClutchL / 20 podClutchR /
     21 podSP / 22 rollRate / 23 pitchRate / 24 yawRate /
     25 latSpd / 26 upSpd / 27 fwdSpd / 28 ptch /
     29 roll / 30 pitchRef / 31 idClk / 32 planeCmd
  Bool labels:
     1 inAgl / 2 inv / 3 brake / 4 zeroG /
     5 aoaOn / 6 onGnd / 7 posHold / 8 stkD /
     9 stkW / 10 stkYawR / 11 stkUp / 12 stkA /
     13 stkS / 14 stkYawL / 15 stkDn / 16 exc /
     17 fly / 18 heavy / 19 podRamp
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
-- the hover stick's share of its tilt (the main build's STK)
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
function vecClamp(a, lim)
    return vec3(clamp(a.x, -lim, lim),
                clamp(a.y, -lim, lim),
                clamp(a.z, -lim, lim))
end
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
function tiltOf(a) return atan(a.y, sqrt(a.x*a.x + a.z*a.z)) / TAU end

-- ==========================================================================
-- Tunables (the main build's, every one this script still uses; reasons in src/hybrid-fcs.lua)
-- ==========================================================================
attKp          = 5
attKdP = 45
refW   = 6
refJ   = 0.1
refD   = 6
iLam   = 0.65
iKw    = 6.3
zKw    = 5.2
rollBC = 750 / 360
rollB0 = 226 / 360
pJetB  = 1870 / 360
pCycB  = -100 / 360
rollBV = 181 / 360
pTrimK = 0.11
pLagK  = 0.00023
rTrimK = 0.018
yawB   = 455 / 360
yawBK  = 915 / 360
yawKnee = 0.6
zK     = 43
zKV    = 0.17
zJetB  = -100
rollOutMax = 0.5 / 0.3
diffColK   = -0.3
diffColMax = 0.5
mixRollRear = 0.5
yawStickK, yawSpK   = 0.5, 0.3
yawSpKPlane         = 0.1
yawSlew             = 0.01
fwdKp, fwdKd        = 0.1, 0.5
fwdVLo, fwdVHi      = 5, 20
strKp, strKd        = 0.2, 2
strVLo, strVHi      = 5, 20
hovBand             = 10
mixFwd, mixStrRear       = 0.01, 0.003
jetFwdK                  = 0.715
boostValveMax            = 0.05
boostOnLever             = 0.8
defNeutralR                                = 0.715
stickTilt  = 0.04
gndStickK = 0.15
gndStickRamp = 0.015
stickDead  = 0.05
trimWashK  = 0.02
trimMaxR   = 0.12
tiltSum    = 0.17
rollRateK    = 1.5
yawLatK      = 0.0033
planeSpdMin = 70
planeTilt   = 0.125
planeSlew   = 0.0015
pitchLeadMax = 0.01
planePRate  = 0.09
dockK        = 0.35
heavyK       = 3
dockSlew     = 0.01
coordVMin  = 25
velTiltK   = 0.12
velTiltMax = 0.04
posStdK    = 0.5
posDockK   = 0.25
posRamp    = 0.01
defTrimK    = 0.00002
defTrimMax  = 0.35
attSlew    = 0.004
hoverFF = 0.60
maxClimbRate = 5
vzSlew  = 0.2
vzErrMax = 2
jetAoaDn    = 0.40
jetAoaUp    = 0.75
aoaFloorLo, aoaFloorHi, aoaK, aoaSpd = -7 / 360, -4 / 360, 4, 120
aoaVref     = 350
aoaScaleMin = 0.25
jetHoverW   = 0.9
thrBrakeMax = 0.5
thrHov      = 0.07
zgAcc, zgBurn, zgLead = 10, 5, 10
zJet0, rollBZ = 16.4, 900 / 360
jetThrK, strLatB, strYawB, strMax = 159, 600, -5338 / 360, 0.06
podRpsCruise = 1000
podOnLever   = 0.9
podGripSlew  = 0.02
podFreePc    = 0.5
podGripHold  = 120
vMinBlend = 20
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
jetSlew      = 0.01
posKp     = 0.6
maxPosVel = 2
gndAvgH    = 0.8
posCaptSpd = 2
rpsHovS    = 6.3593               -- the pods' hover trim, fixed (the main build learns it)

-- identification: eG = 0 switches the excitation off (the proof against the main build); eA = step
-- size per group, actuator units (the collective's: see its line in 4 Power). The pod pivots' are
-- sized for the pods at 1000 RPS (the archive's fit: -23,480 deg/s^2 of pitch per unit pivot there,
-- so 0.004 = ~94); at the hover's 4-12 RPS they do next to nothing. +-0.012 apart (1.5x the range
-- the FCS's roll use reaches, 0.004) and +-0.008 together
eG = 1
eA = {0.12, 0.08, 0.15, 1, 0.1, 0.5, 0.08, 0.02, 0.05, 0.3, 0.012, 0.008}
-- (ID: with in 27 set the pods' RPS setpoint is slewed podRamp per tick, not stepped)
podRamp = 10

-- ==========================================================================
-- Helpers (the main build's)
-- ==========================================================================
pidE = {}
function PID(id, kp, kd, sp, pv, active)
    if not active then pidE[id] = pv; return 0 end
    e = sp - pv
    d = (pidE[id] or pv) - pv
    pidE[id] = pv
    return kp * e + kd * d
end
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
-- a reference model's 7-tick history, all at x
function SEED(x) return {x, x, x, x, x, x, x} end
function YG(d) return d * yawB + yawBK * max(0, d - yawKnee) end
function defFor(F)
    y = YG(defNeutralR) - F / jetThrK
    d = (y + yawBK * yawKnee) / (yawB + yawBK)
    return clamp(d < yawKnee and y / yawB or d, 0, 1)
end
function DATUM(x, stk, lim)
    stk = trimFree and 0 or planePRate * stk * planeCmd
    x = clamp(x + stk / 60, -lim, lim)
    return lerp(x, 0, trimWash), abs(x) < lim and stk or 0
end
function iPush(k, v)
    table.insert(iH[k], 1, v - iT[k])
    iH[k][9] = nil
end
-- identification: own random numbers; while disabled the seed counts the ticks, so each flight's
-- excitation starts somewhere else
rs = 1
function R() rs = (rs * 9301 + 49297) % 233280; return rs / 233280 end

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
colX      = 0
eV, eT = {}, {}
for i = 1, 12 do eV[i], eT[i] = 0, 0 end

function onTick()

    -- ==========================================================================
    -- 1 Sense (the main build's)
    -- ==========================================================================
    axes    = axesFromEuler(gN(4), gN(5), gN(6))
    roll    = tiltOf(axes.r)
    pitch   = tiltOf(axes.fwd)
    bodyRate  = vecToBody(vec3(gN(10), gN(11), gN(12)), axes)
    pitchRate = -bodyRate.x
    yawRate   =  bodyRate.y
    rollRate  =  bodyRate.z
    vBody = vec3(gN(7) - yawRate * TAU * 4.5, gN(8) - pitchRate * TAU * 4.5, gN(9))
    aoa  = atan(-vBody.y, max(vBody.z, 1)) / TAU
    aoaD = (aoa - (aoaP or aoa)) * 60
    aoaP = aoa
    absSpd  = gN(13)
    vWorld   = vecAdd(vecAdd(vecScale(axes.r, vBody.x), vecScale(axes.up, vBody.y)),
                      vecScale(axes.fwd, vBody.z))
    vertSpd  = vWorld.y
    horizSpd = sqrt(max(0, vecDot(vBody, vBody) - vertSpd*vertSpd))
    spdW     = clamp((absSpd - vMinBlend) / (planeSpdMin - vMinBlend), 0, 1)
    hdgFwd = vec3(axes.fwd.x, 0, axes.fwd.z)
    hdgFwd = vecScale(hdgFwd, 1 / max(sqrt(vecDot(hdgFwd, hdgFwd)), 0.05))
    hdgRt  = vec3(hdgFwd.z, 0, -hdgFwd.x)
    fwdSpdH, strSpdH = vecDot(vWorld, hdgFwd), vecDot(vWorld, hdgRt)
    hRL, hRR = gN(16), gN(17)
    gearH = gN(14)

    -- ==========================================================================
    -- 2 Modes (the main build's, without remote, HDG / AP, autoland, auto-level, abandon, submerged)
    -- ==========================================================================
    enable    = gB(1)
    zgActive  = gB(3)
    agility   = gB(4) or zgActive
    gearUp    = gB(12)
    dock      = gB(15) or not gearUp
    dockScale = dockScale + clamp((dock and dockK or 1) - dockScale, -dockSlew, dockSlew)
    gndK    = onGround and gndStickK or min(1, gndK + gndStickRamp)
    climbNow = maxClimbRate * (gB(20) and heavyK or 1)
    pos = vec3(gN(1), gN(2), gN(3))
    onGround = gB(11)
    tiltLev  = clamp(gN(18), 0, 1)
    cmdStr, cmdFwd  = gN(21), gN(22)
    cmdYaw, cmdClimb = gN(23), gN(24)
    thrCmd   = clamp(gN(25), 0, 1)
    stkFwd   = clamp(cmdFwd, -1, 1)
    stkStr   = clamp(cmdStr, -1, 1)
    stkClimb = clamp(cmdClimb, -1, 1)
    planeCmd = gN(26)
    brake = gB(21) and fwdSpdH > 0
    hovW  = 1 - planeCmd
    fwdW  = max(planeCmd, tiltLev, thrCmd)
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
    posHold = gB(22)
    if not (posHold and horizSpd < posCaptSpd) then holdPos = pos end
    holdVel  = vecClamp(vecScale(vecSub(holdPos, pos), posKp), maxPosVel)

    -- ==========================================================================
    -- 2.5 Guidance: attitude setpoints
    -- ==========================================================================
    trimFree  = posHold or agility
    rLR     = abs(stkStr) >= stickDead and stkStr or 0
    pStk    = clamp(stkClimb - stkFwd, -1, 1)
    pUD     = abs(pStk) >= stickDead and pStk or 0
    trimWash  = trimWashK * ((trimFree or brake and pUD == 0 and rLR == 0)
                             and 1 or hovW)
    pitchHold, pDatumV = DATUM(pitchHold, pUD, planeTilt)
    if planeCmd >= 1 and pUD ~= 0 then
        pitchHold = clamp(pitchHold, pitch - pitchLeadMax, pitch + pitchLeadMax)
    end
    rollTrim, rDatumV = DATUM(rollTrim, -rollRateK * rLR, clamp(tiltSum - abs(pitchHold), 0, trimMaxR))
    tiltCmd   = stickTilt * dockScale * gndK
    pitchTgt  = -tiltCmd * STK(stkFwd, fwdSpdH, fwdVHi) * hovW + pitchHold
    rollPilot = -tiltCmd * STK(stkStr, strSpdH, strVHi) * hovW + rollTrim
    rollTgt   = rollPilot
    posAuth = posHold and min(1, posAuth + posRamp) or 0
    holdK   = posHold and posAuth * (dock and posDockK or posStdK) * (1 - spdW) or 1
    if posHold then
        pitchTgt  = pitchTgt - clamp(velTiltK * holdK * fwdOut,
                                     -velTiltMax * holdK, velTiltMax * holdK)
        rollTgt   = rollTgt  - clamp(velTiltK * holdK * strOut,
                                     -velTiltMax * holdK, velTiltMax * holdK)
    end
    if gB(24) then
        defTrimR = clamp(defTrimR + defTrimK * clamp((vBody.z - prevFwdSpd) * 60 + GRAV * sin(pitch * TAU), -20, 20),
                         -defTrimMax, defTrimMax)
    end
    prevFwdSpd = vBody.z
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
    aglP, aglR = gN(31), gN(32)
    attPSP = PID("pa", attKp, attKdP, pitchSPt, pitch, enable and not agility)
    attRSP = PID("ra", attKp, attKdP, rollSPt, roll, enable and not agility)
    pitchRef = agility and aglP or attPSP + lerp(pRV, pDatumV, planeCmd) * (1 + attKdP / 60)
    aoaOn = agility and not zgActive and absSpd > aoaSpd
    aoaFloor = lerp(aoaFloorLo, aoaFloorHi, clamp((absSpd - 200) / 150, 0, 1))
    if aoaOn then
        pitchRef = max(pitchRef, pitchRate - aoaD + aoaK * (aoaFloor - aoa))
    end
    rollRef  = agility and aglR or attRSP + rRV * (1 + attKdP / 60)
    fly     = not (onGround or gearH < gndAvgH) or vzRamp > 0.5 or fly and vzRamp > 0
    zM      = enable and (fly and 2 or 1) or 0
    aoaScale = max(clamp((absSpd / aoaVref)^2, aoaScaleMin, 1), zgActive and 1 or hovW)
    jLo, jHi = -(zgActive and 0.6 or jetAoaDn) * aoaScale, aoaOn and aoa < aoaFloor - 0.008 and 1 or jetAoaUp * aoaScale
    pFF     = zM > 1 and not zgActive and clamp(pFF + (pTrimK * absSpd * (agility and aglP or pDatumV) - pFF) * min(1, pLagK * absSpd),
                               pJetB * jLo, pJetB * jHi) or 0
    vP      = INDI("p", pitchRate, pitchRef, iKw, zM, agility and 0 or pRA * hovW, pFF)
    V2      = (absSpd / 100) ^ 2
    -- ID: roll booked flat (rollBZ) in zero-g and while the excitation holds the collective low
    -- (under 0.25: only the excitation takes it there outside zero-g)
    rF      = zgActive or colX < 0 and colCmd < 0.25
    pivB    = pivRB * pivK * podTr                      -- the pod pivots' roll, while the pods push
    rollBn  = rF and rollBZ or rollBC * abs(colCmd) + rollB0 + rollBV * hovW * V2 + pivB
    rollOut = clamp(INDI("r", rollRate, rollRef, iKw, zM, agility and 0 or rRA, rTrimK * absSpd * (agility and aglR or rDatumV))
                    / rollBn, -rollOutMax, rollOutMax)
    jetW = zgActive and 1 or planeCmd + (onGround and not fly and 0 or jetHoverW * hovW)
    yawW   = min(planeCmd, spdW ^ 2)
    yawTgt = yawStickK * cmdYaw * lerp(yawSpK, yawSpKPlane, agility and 0 or yawW)
             + (zgActive and 0 or agility and yawLatK * vBody.x * yawW * abs(cmdYaw)
                or -GRAV * tan(clamp(rollPilot, -0.2, 0.2) * TAU) / max(horizSpd, coordVMin) / TAU)
    yawSP  = yawSP + clamp(yawTgt - yawSP, -yawSlew, yawSlew)
    vY = INDI("y", yawRate, yawSP, iKw, zM)
    fwdSP = posHold and vecDot(holdVel, hdgFwd)
            or (cmdFwd * clamp(absSpd * 2, fwdVLo, fwdVHi) * (1 - fwdW) + fwdSpdH * fwdW)
    strSP = posHold and vecDot(holdVel, hdgRt) or cmdStr * clamp(absSpd * 2, strVLo, strVHi)
    fwdOut = PID("fwd", fwdKp, fwdKd, fwdSP, fwdSpdH, enable)
    strOut = PID("str", strKp, strKd, strSP, strSpdH, enable)

    -- ==========================================================================
    -- ID: the excitation. The scale comes from the virtual pilot (in 28); a group redraws when its
    -- time is up, and at once wherever the scale is 0 (so a clean segment starts clean)
    -- ==========================================================================
    rs = enable and rs or (rs + 1) % 233280
    eK = gN(28) * eG
    for i = 1, 12 do
        eT[i] = eT[i] - 1
        if eT[i] < 0 or eK == 0 then
            eT[i] = 4 + 26 * R() + (i == 4 and 50 or 0)
            eV[i] = (2 * R() - 1) * eA[i] * eK
        end
    end

    -- ==========================================================================
    -- 4 Power
    -- ==========================================================================
    vzSP = rotorClutch < 1 and 0 or vzRamp + clamp(gN(29) - vzRamp, -vzSlew, vzSlew)
    vzRamp = vzSP
    vzCmd = clamp(vzSP, vertSpd - vzErrMax, vertSpd + vzErrMax)
    planeW     = clamp(2 * planeCmd - 1, 0, 1)
    vertW      = zgActive and 0 or min(planeW, spdW)
    jetPDem    = jetW * vP / pJetB
    jetP       = clamp(jetPDem, jLo, jHi)
    pitchSpill = (jetPDem - jetP) * pJetB
    vZ         = INDI("z", vertSpd, vzCmd, zKw, zM)
                 + (zM == 1 and zK * (hoverFF * (onGround and clamp(vzSP / max(climbNow, 0.1), 0, 1) or 1)) ^ 2 or 0)
    zKn        = zK * (1 + zKV * V2)
    jF         = jF + clamp(jetP - jF, -0.05, 0.05)
    x          = ((zgActive and GRAV * axes.up.y + zKw * zgE.y - zJet0 or vZ) - zJetB * jF) / zKn
    liftDemand = (x < 0 and -1 or 1) * sqrt(abs(x))
    if zgActive and abs(x) < 0.25 then liftDemand = 2 * x end
    liftDemand = clamp(liftDemand, lerp(zM > 1 and (zgActive and -1 or 0.3) or 0, hoverFF, vertW),
                       lerp(1, hoverFF, vertW))
    -- ID: the collective's excitation, slewed (a stepped rotor overshoots) to a level held
    -- 0.9-1.3 s: +-0.25 about the law in hover posture and zero-g, -1..0.75 in plane posture; never
    -- past the floor (0.3 outside zero-g) or the ceiling, and never moving the law's own value
    -- where that is already outside them (on the gear)
    colX = colX + clamp(eV[4] * lerp(0.25, 0.9, vertW) - 0.7 * vertW * eK - colX, -0.03, 0.03)
    liftDemand = clamp(liftDemand + colX, min(liftDemand, lerp(zgActive and -1 or 0.3, -1, vertW)),
                       max(liftDemand, lerp(1, 0.75, vertW)))
    rollCol = clamp(diffColK * rollOut + eV[5], -diffColMax, diffColMax)
    colCmd  = clamp(enable and liftDemand or 0, abs(rollCol) - 1, 1 - abs(rollCol))
    cL, cR  = colCmd + rollCol, colCmd - rollCol
    iPush("r", rF and rollBZ * rollOut
               or -rollBC / 1.2 * (cL * abs(cL) - cR * abs(cR)) + (rollB0 + rollBV * hovW * V2 + pivB) * rollOut)
    -- (ID: no cyclic from the laws while the collective is held low: it reverses with the thrust)
    cycPitch = enable and not rF and clamp(((1 - jetW) * vP + pitchSpill) / pCycB, -1, 1) or 0
    iPush("p", pJetB * jetP + pCycB * cycPitch)
    iPush("z", zKn * (cL * abs(cL) + cR * abs(cR)) / 2 + zJetB * jetP)
    thrL     = thrCmd * max(thrHov, planeW ^ 2)
    thrFloor = clamp((planeSpdMin * planeW - fwdSpdH) / 300, 0, planeW / 16)
    thrOut  = brake and -thrBrakeMax or enable and not zgActive and max(thrL, thrFloor) or 0
    fanThr = thrOut > 0 and thrCmd * planeW ^ 2 or 0
    boostValve = fanThr >= boostOnLever and boostValveMax or 0
    pivotCap = lerp(gearUp and pivotGndUp or pivotMaxGnd, pivotHover,
                    clamp((min(hRL, hRR) - pivotClrLo)
                          / (pivotClrHi - pivotClrLo), 0, 1))
    -- podTr: the pods' thrust as the pivots will meet it (the setpoint's state, podDOn / podDOff late)
    podOn  = rpsSide > 500                  -- (the hover trim, 4-12, moves: compare with the cruise)
    podT   = podOn == podWas and podT + 1 or 0
    podWas = podOn
    podTr  = podT >= (podOn and podDOn or podDOff) and (podOn and 1 or 0) or podTr
    rearPivotSP = enable
                  and clamp(lerp(pivotHover, 0, planeCmd), 0, pivotCap)
                      - pivotFF * planeCmd * (podRp and (rpsSide / podRpsCruise) ^ 2 or podTr)
                  or 0
    rearPivot   = rearPivot + clamp(rearPivotSP - rearPivot, -pivotSlew, pivotSlew)
    podReq  = thrCmd >= podOnLever and thrOut > 0 and planeCmd >= 1
    rpsT    = rpsHovS + (podRpsCruise - rpsHovS)
              * ((podReq and podGrip >= 1) and 1 or 0)
    -- ID: the pods ramped (in 27, the virtual pilot's p segments): the setpoint slews, and the pivot's
    -- trim follows the slewed setpoint itself, not the delayed podTr
    podRp   = gN(27) > 0.5 and eG > 0
    rpsSide = podRp and rpsSide + clamp(rpsT - rpsSide, -podRamp, podRamp) or rpsT
    podOffT = rpsSide > rpsHovS and 0 or podOffT + 1
    podGrip = min((enable and not onGround and (planeCmd < podFreePc
                   or podReq or podOffT < podGripHold)) and 1 or 0,
                  podGrip + podGripSlew)

    -- ==========================================================================
    -- 5 Mixer (ID: the excitation goes on here; front and rear trims, the two cyclics and the two pod
    -- pivots move apart)
    -- ==========================================================================
    sN(1, clamp(-jetP / 2 + eV[1], -1, 1))
    sN(2, clamp(mixRollRear*rollOut + jetP + eV[2] + eV[3], -1, 1))
    sN(3, clamp(-mixRollRear*rollOut + jetP + eV[2] - eV[3], -1, 1))
    frontF   = max(thrOut, 0)
    sN(4, frontF)
    sN(5, frontF)
    fA      = INDI("f", -zgE.z, 0, zKw, zgActive and zM or 0)
    defC    = zgActive and zM > 1 and defFor(fA)
              or clamp(defNeutralR + defTrimR - mixFwd*fwdOut - jetFwdK*frontF
                       - (1 - defNeutralR)*min(thrOut, 0), 0, 1)
    defCs   = defCs + clamp(defC - defCs, -jetSlew, jetSlew)
    strD = clamp(zgActive and (GRAV * axes.r.y + zKw * zgE.x) / strLatB or mixStrRear * strOut, -strMax, strMax)
           * (zgActive and 1 or 1 - max(planeCmd, spdW))
    yLo, yHi = -0.5, 0.5
    for i = 1, 16 do
        rearYaw = (yLo + yHi) / 2
        defC    = clamp(defCs, abs(rearYaw), 1 - abs(rearYaw))
        if YG(defC + rearYaw) - YG(defC - rearYaw) < 2 * (vY - strYawB * strD) then
            yLo = rearYaw else yHi = rearYaw end
    end
    defRL   = clamp(defC - rearYaw - eV[7] + eV[9], 0, 1)
    defRR   = clamp(defC + rearYaw + eV[7] + eV[9], 0, 1)
    strHead = min(defRL, defRR, 1 - defRL, 1 - defRR)
    strR    = clamp(strD + eV[8], -strHead, strHead)
    iPush("y", (YG(defRR) - YG(defRL)) / 2 + strYawB * strR)
    iPush("f", jetThrK * (YG(defNeutralR) - YG(defCs)))
    sN(6, defRL + strR)
    sN(7, defRL - strR)
    sN(8, defRR + strR)
    sN(9, defRR - strR)
    sN(10, cL)
    sN(11, cR)
    sN(12, clamp(cycPitch + eV[6] + eV[10], -1, 1))
    sN(13, clamp(cycPitch + eV[6] - eV[10], -1, 1))
    sN(14, boostValve)
    rotorClutch = rotorClutch
                  + clamp((enable and 1 or 0) - rotorClutch, -0.02, 0.02)
    sN(15, rotorClutch)
    sN(16, fanThr)
    pivR = zgActive and 0 or -pivK * podTr * rollOut
    sN(17, rearPivot + pivR + eV[12] + eV[11])
    sN(18, rearPivot - pivR + eV[12] - eV[11])
    podCl = podGrip > 0.001 and 0.5 + 0.5 * podGrip or 0
    sN(19, podCl)
    sN(20, podCl)
    sN(21, rpsSide)
    -- ID telemetry
    sN(22, rollRate)
    sN(23, pitchRate)
    sN(24, yawRate)
    sN(25, vBody.x); sN(26, vBody.y); sN(27, vBody.z)
    sN(28, pitch);   sN(29, roll)
    sN(30, pitchRef); sN(31, gN(30)); sN(32, planeCmd)
    sB(1, agility)
    sB(2, axes.up.y < 0)
    sB(3, brake)
    sB(4, zgActive)
    sB(5, aoaOn)
    sB(6, onGround)
    sB(7, posHold)
    for i = 21, 24 do sB(i - 13, gN(i) > 0); sB(i - 9, gN(i) < 0) end
    sB(16, eK > 0)
    sB(17, fly)
    sB(18, gB(20))
    sB(19, podRp)
end
