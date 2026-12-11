-- plant.lua -- the SV-1 as a fitted model, and the loop closed around an FCS script.
--
-- Stormworks: Build and Rescue. A PC-side stand-in for the craft: it runs the in-game
-- flight-control Lua script offline against a model of how the craft answers its actuators.
--
-- Every number of the model comes from a fit; nothing here is hand-tuned:
--   sim/plant_fit.lua   tools/fit_plant.py, from the recording archive
--   sim/plant_id.lua    tools/fit_id.py --model, from an identification flight (the flow
--                       direction measured, every actuator moved alone)
--   sim/plant_id2.lua   tools/fit_id2.py --model, from the AoA x collective identification
--                       flight: the cyclic x the rotors' thrust and the collective held at speed,
--                       replacing plant_id.lua's cyclic (its held lift and nose-down readings were
--                       tried and the replay rejected both, so those stay plant_id.lua's)
--   sim/plant_id4.lua   tools/fit_id4.py, from a flight of the identification build in src/: the
--                       pods' shaft speed after a switch (14 / 11 ticks of nothing from the
--                       output, then fast: M.pods), the pod pivots L against R as a roll term
--                       (k.proll scales it) and the pivots a tick later than the rest
-- Tried and rejected by the replay: stage speed-limit stiffness about the model's own steady
-- speed, rotor lift falling with speed, a stronger negative collective. What the fits could not
-- pin down is listed under "weak" below and can be scaled per run (cfg.k) to see whether a
-- result depends on it.
--
-- From the identification flights (they replace the archive's terms):
--   * the airframe's pitch moment nose down against the flow angle, a table on top of the
--     archive's slow terms: the restoring moment flattens from -6 deg, and below -12 deg, in
--     plane posture, sits the cliff the craft tumbled over once at 350 m/s (M.pitchAero).
--     k.cliff = degrees the cliff sits earlier, k.stat scales the whole moment. Nose up it is
--     still the archive's straight line
--   * lift along craft-up against the flow angle over -90..90 deg, a table (k.lift scales it)
--   * the rotors: steady thrust, negative collective at ~0.8 of positive, growth with speed in
--     every posture (a held reading falling with speed was rejected by the replay), 5 ticks like
--     every actuator, and the bump 3 ticks after the first response to a step, growing with the
--     step (M.felt; k.rburst scales it: hover taps read about twice what the fitted law gives, so
--     judge a law at 2 as well). Their pitch moment: plant_id2.lua's, below
--   * the rear trims' lift: in hover posture (the archive) and below 70 m/s in any posture; none in
--     plane posture from 130 m/s
--   * strafe side force, side force and yaw against sideslip (the cyclic: plant_id2.lua's, below)
--
--   local plant = dofile("sim/plant.lua")
--   local log = plant.run{script = "src/hybrid-fcs.lua", ticks = 1800,
--                         pilot = function(t, s) return {tilt = 1} end}
--
-- M.accel(a, s) is the model itself (actuators + state -> accelerations); the
-- closed loop (M.run) and a replay against recordings both call it, so the model
-- that is validated is the model that is flown.
--
-- Weak (the archive moves these together, so only their sum is known):
--   * the split of forward thrust between boost and pods above ~200 m/s
--   * the fan on its own controller (+ front jets): a table at the three throttle settings flown
--     (to 0.06, 0.28, full), linear between; its split from boost and pods at full lever is held
--   * the pitch moment beyond -13 deg (one tumble) and beyond +15 deg (held flat: not flown)
--   * flying backwards: the lift table is used mirrored, the pitch moment is left out
--   * sideways flow at low speed: an old stand-in
--   * air density with altitude: not modelled (no altitude channel)
--   * the rotors away from the hover's 0.4-0.9 of collective. Fitted there as thrust = k x col x
--     |col|; around zero and below it (zero-g) the roll axis reads nearer linear in
--     collective, and the thrust falls when the craft moves along its own up-axis. Neither can be
--     fitted (no body velocity is recorded), so they are knobs: k.rlin = c0 in thrust ~ c x (|c| +
--     c0) / (1 + c0) (0 = the fit, 5 = near linear), k.inflow = m/s^2 lost per m/s along craft-up,
--     k.rjet scales the jet trims' roll (452 per unit in the hover ID windows, ~1000 in zero-g)
--   * the rotors under a large collective step or on a closing clutch (see k.rburst above); the
--     rear trims' lift between 70 and 130 m/s (k.jheave scales it)
--   * under water (rotors and fans cut): not modelled
-- Frames: world x east, y up, z north; body x right, y up, z forward. Body
-- rates are stored as the FCS reads them: q nose up, r nose right, p left
-- side down, in rad/s.

local M = {}
local TAU, RAD = math.pi * 2, math.pi / 180
local here = (arg and arg[0] or ""):match("^(.*)[/\\][^/\\]*$") or "sim"
local F = dofile((M_DIR or here) .. "/plant_fit.lua")
local I = dofile((M_DIR or here) .. "/plant_id.lua")
local I2 = dofile((M_DIR or here) .. "/plant_id2.lua")          -- the AoA x collective ID flight
local I4 = dofile((M_DIR or here) .. "/plant_id4.lua")          -- the pods and pivots, from the ID build in src/
M.fit, M.id, M.id2, M.id4 = F, I, I2, I4
-- PLANT_TWEAK="I2.cycShape = -350; F.pitch.jetR = 1700": a what-if on the model itself (Lua, sees I, I2, I4 and F)
if os.getenv("PLANT_TWEAK") then assert(load(os.getenv("PLANT_TWEAK"), "tweak", "t", {I = I, I2 = I2, I4 = I4, F = F, math = math, ipairs = ipairs}))() end
local NULL = 0.715

local function v3(x, y, z) return {x = x, y = y, z = z} end
local function add(a, b) return v3(a.x + b.x, a.y + b.y, a.z + b.z) end
local function sc(a, s) return v3(a.x * s, a.y * s, a.z * s) end
local function dot(a, b) return a.x * b.x + a.y * b.y + a.z * b.z end
local function cross(a, b) return v3(a.y*b.z - a.z*b.y, a.z*b.x - a.x*b.z, a.x*b.y - a.y*b.x) end
local function norm(a) return sc(a, 1 / math.sqrt(dot(a, a))) end
local function clamp(v, lo, hi) return v < lo and lo or v > hi and hi or v end
local function toWorld(v, ax) return add(add(sc(ax.r, v.x), sc(ax.up, v.y)), sc(ax.fwd, v.z)) end
local function toBody(v, ax) return v3(dot(v, ax.r), dot(v, ax.up), dot(v, ax.fwd)) end
local function hinge(d, k) return math.max(0, d - k) end
-- a table {{x, y}, ...} read at x: straight lines between the points, held flat past the ends
local function interp(T, x)
    if x <= T[1][1] then return T[1][2] end
    for i = 2, #T do
        if x <= T[i][1] then
            local a, b = T[i - 1], T[i]
            return a[2] + (b[2] - a[2]) * (x - a[1]) / (b[1] - a[1])
        end
    end
    return T[#T][2]
end
M.v3, M.clamp = v3, clamp

-- The physical actuators from one output snapshot (32 numbers).
function M.actuators(o)
    local function c1(i) return clamp(o[i] or 0, -1, 1) end
    local function c01(i) return clamp(o[i] or 0, 0, 1) end
    return {
        jetR = (c1(2) + c1(3)) / 2, jetRd = (c1(2) - c1(3)) / 2,
        col = (c1(10) + c1(11)) / 2, cold = (c1(10) - c1(11)) / 2, colL = c1(10), colR = c1(11),
        cyc = (c1(12) + c1(13)) / 2, cycd = (c1(12) - c1(13)) / 2,
        dRL = (c01(6) + c01(7)) / 2, dRR = (c01(8) + c01(9)) / 2,
        strR = ((c01(6) - c01(7)) + (c01(8) - c01(9))) / 4,
        front = (c01(4) + c01(5)) / 2, strF = (c01(4) - c01(5)) / 2,
        valve = o[14] or 0, fan = c01(16), pivot = ((o[17] or 0) + (o[18] or o[17] or 0)) / 2,
        pivD = ((o[17] or 0) - (o[18] or o[17] or 0)) / 2,
        grip = (o[19] or 0) >= 0.999 and 1 or 0, podSP = o[21] or 0,
    }
end

-- The airframe's pitch moment per (V/100)^2, deg/s^2, at flow angle ang (deg, nose-down negative),
-- on top of the archive's slow terms. Nose up: the archive's straight line from the ID table's
-- value at 0. Nose down to -12 deg: the ID flight's calm table (the restoring moment flattens).
-- Below it, in plane posture: the cliff of the one tumble (hover posture has flown -14 deg at
-- 100 m/s without one, so there the table is held flat). k.cliff = degrees earlier.
-- (A held reading with the moment stopping at -3 deg was tried: the replay scored pitch worse on
-- 38 of 40 recordings with it, its own flight 0.84 -> 0.80; this table stays.)
local CLIFF = {}
for _, pt in ipairs(I.pitchCliff) do CLIFF[#CLIFF + 1] = pt end
CLIFF[#CLIFF + 1] = I.pitchM[1]
function M.pitchAero(ang, hov, k)
    if ang >= 0 then return I.pitchM[#I.pitchM][2] + F.pitchSlow["V2*aoa"] * math.min(ang, 25) end
    local a = ang - (k and k.cliff or 0) * clamp((-ang - 4) / 4, 0, 1)
    local calm = interp(I.pitchM, a)
    if a < I.pitchM[1][1] then calm = calm + (1 - hov) * (interp(CLIFF, a) - calm) end
    return calm
end

-- One rear jet's fore/aft thrust at deflector d (m/s^2 of craft acceleration).
function M.jet(d)
    local s = F.jets.s
    return -(s[1] * (d - NULL) + s[2] * (hinge(d, 0.6) - (NULL - 0.6)) + s[3] * (hinge(d, 0.7) - (NULL - 0.7)))
end

-- One rotor's thrust shape at collective c (1 at c = 1): c x |c| as fitted, or with k.rlin = c0 a
-- law with a slope at zero, c x (|c| + c0) / (1 + c0). k.neg scales what a negative collective gives.
function M.rotor(c, k)
    local c0 = k and k.rlin or 0
    return c * (math.abs(c) + c0) / (1 + c0) * (c < 0 and (k and k.neg or I.rotorNeg) or 1)
end
-- The rotors' thrust shape as the craft feels it at tick t: the mean of both rotors 5 ticks ago,
-- plus the bump: a share of what changed between 11 and 8 ticks ago (3 ticks, 3 ticks after the
-- first response). I.rotorBurst of the step always (the ID flight's hover block; the heave loop has
-- always been steady on it). More, by I.rotorBurstBig per unit of step, where a big bump was seen:
-- at speed (the ID flight's isolated 0.6 steps at ~250 m/s: 1.45; scaled in with V / 250) and
-- when the thrust goes through zero inside those 3 ticks (taps in the hover: ~3).
-- k.rburst scales the bump. outs(i) = the output snapshot of tick i (or nil); V = airspeed, m/s.
function M.felt(outs, t, k, V)
    local function u(i)
        local o = outs(i)
        if not o then return 0 end
        return (M.rotor(clamp(o[10] or 0, -1, 1), k) + M.rotor(clamp(o[11] or 0, -1, 1), k)) / 2
    end
    local a, b = u(t - 8), u(t - 11)
    local d = a - b
    local big = math.max(a * b < 0 and 1 or 0, clamp((V or 0) / 250, 0, 1))
    return u(t - 5) + (k and k.rburst or 1) * d * (I.rotorBurst + I.rotorBurstBig * math.abs(d) * big)
end

-- The model. a = actuators as the craft feels them now (already delayed; a.thr6
-- = the rotors' mean collective x |collective| one tick older), plus the slow stage states a.boost (0/1),
-- a.rps (pod shaft RPS), a.fanT (fan thrust state 0..1). s = {vb = body
-- velocity, p, q, r, hov (1 - the FCS's planeCmd, the fit's posture proxy)}.
-- k = optional per-term scale factors. Returns angular accelerations (rad/s^2)
-- and the specific force in body axes (m/s^2, gravity not included).
-- From plant_id2.lua:
--   The cyclic tilts the rotors' thrust, so its pitch moment follows the thrust and reverses with
--   it: I2.cycFlat + I2.cycShape x c|c| (the two rotors' mean, raw), deg/s^2 per unit cyclic.
--   (Read flat it looked slower with speed: -196 hover, -78 at speed; an apparent "+480 rotor
--   moment" at collective -1 was this cyclic on its nose-down stop.)
--   The collective held at speed, beyond the cyclic: I2.colPitch(V) per unit collective away from
--   the plane posture's 0.6, per (V/100)^2, plane posture only (it was measured there): nose up
--   with less collective at 150 m/s, nothing at 250, nose down at 350. k.rpitch scales it.
--   The rotors' lift stays plant_id.lua's law. A held reading (per unit thrust shape 53 / 38 / 15
--   at 150 / 250 / 350 m/s, falling with speed) was tried and the replay rejected it on both ID
--   flights (lift R^2 0.81 -> 0.57, 0.73 -> 0.68; a flat 50: 0.74, 0.71); the estimator had
--   read the model's own simulated run 30% off at top speed.
function M.accel(a, s, k)
    k = k or {}
    local vb = s.vb
    local V = math.sqrt(dot(vb, vb))
    local V1, V2 = V / 100, (V / 100) ^ 2
    local vf = vb.z
    local ang = math.atan(-vb.y, math.max(math.abs(vf), 1)) / RAD                  -- flow off the nose in the pitch plane, -90..90 deg
    local al = clamp(ang, -25, 25)                                                 -- angle of attack, deg (as returned)
    local be = clamp(math.atan(vb.x, math.max(math.abs(vf), 1)) / RAD, -25, 25)    -- sideslip, deg
    local Vf2 = vf > 0 and (vf / 100) ^ 2 or 0                                      -- aero terms: forward flight
    local Vp2 = (vb.y ^ 2 + vf ^ 2) / 1e4                                           -- speed in the pitch plane
    local w = clamp((vf - 40) / 80, 0, 1)                                           -- 0 in the hover, 1 from 120 m/s
    local cycK = I2.cycFlat + I2.cycShape * (a.colL * math.abs(a.colL) + a.colR * math.abs(a.colR)) / 2
    local aft = clamp((NULL - (a.dRL + a.dRR) / 2) / NULL, 0, 1)
    local pods = (a.rps / 1000) ^ 2
    local R, Pt, Yw = F.roll, F.pitch, F.yaw
    local dd = a.dRR - a.dRL
    -- rotation, deg/s^2
    -- rotor thrust goes as collective x |collective| per rotor, so the roll moment is the thrust
    -- difference (= cold x col x 4 while both rotors push the same way)
    local pA = (k.roll or 1) * (R["cold*col"] / 4 * (M.rotor(a.colL, k) - M.rotor(a.colR, k))
                                + R["cold*hov*V2"] * s.hov * V2 * a.cold
                                + (k.rjet or 1) * R.jetRd * a.jetRd + R.strR * a.strR)
               + F.rollSlow["1"] + F.beta.roll * Vf2 * be
               + (k.proll or 1) * I4.pivRoll * (a.pivD or 0) * pods                -- the pods' pivots apart (plant_id4.lua)
    local qA = (k.pjet or k.pitch or 1) * Pt.jetR * a.jetR
               + (k.pcyc or k.pitch or 1) * cycK * a.cyc
               + F.pitchSlow["1"] + F.pitchSlow.aft * aft
               + F.pitchSlow.lever * a.front + F.pitchSlow.boost * a.boost
               + (F.pitchSlow["cruise pods"] + F.pitchSlow["pods*pivot"] * a.pivot) * pods
               + (vf > 0 and (k.stat or 1) * M.pitchAero(ang, s.noCliff and 1 or s.hov, k) * Vp2 or 0)
               + (k.rpitch or 1) * interp(I2.colPitch, V) * (a.col - 0.6) * Vf2 * (1 - s.hov)
    local rA = (k.yaw or 1) * (Yw.dDef * dd + Yw["dDef>0.6"] * (hinge(a.dRR, 0.6) - hinge(a.dRL, 0.6))
                               + Yw["dDef>0.7"] * (hinge(a.dRR, 0.7) - hinge(a.dRL, 0.7))
                               + Yw.strR * a.strR + Yw["cycd*col"] * a.cycd * a.col)
               + F.yawSlow["1"] + I.yawSlip * Vf2 * be
    pA = pA * RAD + F.rollSlow["V*p"] * RAD * V1 * s.p
    qA = qA * RAD + F.pitchSlow["V*q"] * RAD * V1 * s.q
    rA = rA * RAD + F.yawSlow["V*r"] * RAD * V1 * s.r
    -- forces, m/s^2, body axes
    local hovPods = (a.grip > 0 and a.rps < 30) and (a.rps / 10) ^ 2 * math.sin(a.pivot * TAU / 4) or 0
    local up = F.hover["1"] + (k.rotor or 1) * I.rotorSteady * (1 + I.rotorGrow * V2) * a.thr6
               + F.hover["hover pods"] * hovPods
               + (F.hover.vz - (k.inflow or 0)) * vb.y * (1 - w)
               + (k.jheave or 1) * I.rearHeave * math.max(s.hov, clamp((130 - V) / 60, 0, 1)) * a.jetR
               + (k.lift or 1) * interp(I.liftT, ang) * Vp2
               + F.lift["cruise pods"] * pods
    local fwd = M.thrust(a, s, k, V1, vf)
    -- at speed in plane posture each thrust stage is a speed limit: the model's own force law has
    -- the right steady speed (V_eq, where it is zero) and too soft a slope about it; the stages
    -- close the gap at stiffUp / stiffDn per second more (0 in plant_id4.lua: rejected by the replay)
    local wS = clamp((vf - I4.stiffV0) / 50, 0, 1) * clamp(1 - s.hov * 20, 0, 1)
    if wS > 0 and (k.stiff or 1) > 0 then
        local lo, hi = 50, 700
        for _ = 1, 24 do
            local m = (lo + hi) / 2
            if M.thrust(a, s, k, m / 100, m) > 0 then lo = m else hi = m end
        end
        local veq = (lo + hi) / 2
        -- (only about an equilibrium at speed: in a brake or at a low lever there is none to hold)
        if veq > I4.stiffVmin then
            fwd = fwd + (k.stiff or 1) * wS * clamp((veq > vf and I4.stiffUp or I4.stiffDn) * (veq - vf), -I4.stiffMax, I4.stiffMax)
        end
    end
    -- sideways: the rear strafe differential (+600 m/s^2 per unit, one ID run with lateral speed;
    -- the front differential measures zero) and a side drag that is not fitted
    local side = I.strafeSide * a.strR + I.sideSlip * Vf2 * be * w - (k.side or 1) * 0.5 * vb.x * math.min(V1, 2) * (1 - w)
    return pA, qA, rA, v3(side, up, fwd), al, be
end

-- The craft's forward force from its stages and its drag at airspeed V1 x 100, forward speed vf.
function M.thrust(a, s, k, V1, vf)
    local g = F.forward
    local pods = (a.rps / 1000) ^ 2
    return (k.jets or 1) * (M.jet(a.dRL) + M.jet(a.dRR))
           + (k.fan or 1) * (s.fanOwn and M.fanForce(a.fanT, V1) or g.lever * a.front)
           + (k.boost or 1) * a.boost * (g.boost + g["boost*V"] * math.min(V1, g.boostKnee))
           + (k.pods or 1) * g.pods * pods * math.cos(a.pivot * TAU / 4)
           - (k.drag or 1) * g.drag * V1 * vf / 100
           - ((a.grip > 0 and a.rps < 30) and g.windmill * V1 * vf / 100 or 0)
end

-- The pods' shaft speed, one tick on. st = {rps, cmd, eff, cnt}; a = the actuators as felt (age
-- `age` ticks). After a switch of the setpoint nothing happens for podOnDelay / podOffDelay
-- ticks from the output, then the shaft follows at podSlew RPS per tick. (I4.podSlew = 8 with
-- both delays 5 gives the simpler law: 8 RPS per tick from the switch.)
function M.pods(st, a, age)
    local cmd = a.grip > 0 and a.podSP or 0
    if cmd ~= st.cmd then st.cmd, st.cnt = cmd, 0 end
    st.cnt = st.cnt + 1
    st.eff = st.eff or cmd
    if st.cnt >= (cmd > st.eff and I4.podOnDelay or I4.podOffDelay) - age then st.eff = cmd end
    local tgt = a.grip > 0 and st.eff or st.rps * 0.98
    st.rps = st.rps + clamp(tgt - st.rps, -I4.podSlew, I4.podSlew)
    return st.rps
end

-- The fan on its own controller: its state is its throttle through a first-order spool-up lag,
-- and its thrust (with the front jets, m/s^2) comes from the table of the throttle settings flown
-- (forward.fan = {{throttle, a, b}, ...}: a + b x V/100), linear between and below the first.
function M.fan(a, fanT)
    return fanT + (a.fan - fanT) / F.forward.fanTau
end
function M.fanForce(th, V1)
    local T = F.forward.fan
    local function at(i) return T[i][2] + T[i][3] * V1 end
    if th <= T[1][1] then return at(1) * th / T[1][1] end
    for i = 2, #T do
        if th <= T[i][1] then return at(i - 1) + (at(i) - at(i - 1)) * (th - T[i - 1][1]) / (T[i][1] - T[i - 1][1]) end
    end
    return at(#T)
end

-- ---------------------------------------------------------------- the FCS in a sandbox
function M.load(path)
    local IN, INB, OUT, OUTB = {}, {}, {}, {}
    local env = {math = math, table = table, string = string, pairs = pairs, ipairs = ipairs,
                 type = type, tostring = tostring, tonumber = tonumber, select = select, next = next,
                 print = function() end}
    env.input = {getNumber = function(i) return IN[i] or 0 end, getBool = function(i) return INB[i] or false end}
    env.output = {setNumber = function(i, v) OUT[i] = v end, setBool = function(i, v) OUTB[i] = v end}
    env.property = {getNumber = function() return 0 end, getBool = function() return false end,
                    getText = function() return "" end}
    assert(loadfile(path, "t", env))()
    return {env = env, IN = IN, INB = INB, OUT = OUT, OUTB = OUTB}
end

-- Euler angles for a set of axes (the inverse of the script's axesFromEuler).
local function euler(ax)
    return math.atan(ax.up.z, ax.fwd.z), math.asin(clamp(-ax.r.z, -1, 1)), math.atan(ax.r.y, ax.r.x)
end
local function tilt(a) return math.atan(a.y, math.sqrt(a.x * a.x + a.z * a.z)) end

-- cfg.script may be "fcs.lua+input-processor.lua": the input processor then runs in front of the
-- flight control, which reads its outputs one tick later (the bus, as in the game). Without the
-- "+", src/hybrid-fcs.lua is paired with src/input-processor.lua (they are one build); any
-- other script (an older FCS, the ID build) is fed the FCS bus directly, with a stand-in for the
-- input processor's setpoints on in 31-32. pilot()'s B = {...} stays in FCS-bus
-- numbering either way (3 zero-g, 4 agility, 2 autoland, 5 AP, 6 ALT, 7 GND, 8 GND+, 13 HDG,
-- 14 level, 15 dock, 16 remote, 20 heavy); with an input processor they are its buttons.
-- cfg: script (path), ticks, pilot(t, st) -> {str, fwd, yaw, climb, lever, tilt, B = {bools}},
--      alt0 (m; 0 = on the gear), speed0 (m/s forward), hdg0 (turns), ground(x, z) -> terrain
--      height (default flat 0), fanOwn (bool: fan on its
--      own controller; false = the older pod-controller governor), k = {term = scale}, enableAt, gearUpAt,
--      tune = function(env) (set script globals before the first tick), hook = function(t, S, st)
function M.run(cfg)
    local fcsPath, ipPath = cfg.script:match("^(.-)%+(.+)$")
    fcsPath = fcsPath or cfg.script
    if not ipPath and fcsPath:match("src[/\\]hybrid%-fcs%.lua$") then
        ipPath = fcsPath:gsub("hybrid%-fcs%.lua$", "input-processor.lua")
    end
    local S = M.load(fcsPath)
    local P = ipPath and M.load(ipPath)          -- the input processor, and what it wrote last tick
    local busN, busB = {}, {}
    -- with a terrain (cfg.ground) a terrain-fusion script (cfg.tf) runs in front of the input
    -- processor: its forward laser is ray-cast against the terrain along the gimbal it commanded,
    -- and the input processor reads its outputs one tick later
    local T = (P and cfg.ground) and M.load(cfg.tf or "src/terrain-fusion.lua")
    local tfN = {}
    local lastPos
    if cfg.tuneIP and P then cfg.tuneIP(P.env) end                -- globals of the other two scripts
    if cfg.tuneTF and T then cfg.tuneTF(T.env) end
    if cfg.tune then cfg.tune(S.env) end
    local IN, INB, OUT, OUTB = S.IN, S.INB, S.OUT, S.OUTB
    local h0 = (cfg.hdg0 or 0) * TAU
    local ax = {r = v3(math.cos(h0), 0, -math.sin(h0)), up = v3(0, 1, 0), fwd = v3(math.sin(h0), 0, math.cos(h0))}
    local pos = v3(0, cfg.alt0 or 0, 0)
    local vel = sc(ax.fwd, cfg.speed0 or 0)
    local p, q, r = 0, 0, 0
    local onGnd = (cfg.alt0 or 0) <= 0
    local hist, log = {}, {}
    local valveT, rps, fanT = 1e9, 0, 0          -- ticks since the boost valve was open; pod RPS; fan state
    local podSt = {rps = 0, cmd = 0, cnt = 0}
    local agl = {p = 0, r = 0}
    local zero = {}
    for i = 1, 32 do zero[i] = 0 end
    zero[6], zero[7], zero[8], zero[9] = NULL, NULL, NULL, NULL
    for t = 1, cfg.ticks do
        -- sensors -> script inputs
        local ex, ey, ez = euler(ax)
        local wb = v3(-q, r, p)                                   -- body rate vector, rad/s
        local vb = toBody(vel, ax)
        local vs = add(vb, cross(wb, v3(0, 0, 4.5)))               -- the sensor sits 4.5 m ahead of the CoM
        local ww = sc(toWorld(wb, ax), 1 / TAU)
        for i = 1, 32 do IN[i], INB[i] = 0, false end
        IN[1], IN[2], IN[3] = pos.x, pos.y, pos.z
        IN[4], IN[5], IN[6] = ex, ey, ez
        IN[7], IN[8], IN[9] = vs.x, vs.y, vs.z
        IN[10], IN[11], IN[12] = ww.x, ww.y, ww.z
        IN[13] = math.sqrt(dot(vs, vs))
        -- terrain: cfg.ground(x, z) = ground height. The look-ahead is terrain fusion's steep
        -- forward laser (31.5 deg below the horizon: it lands 1.63 heights ahead)
        local gnd = cfg.ground and cfg.ground(pos.x, pos.z) or 0
        local h = math.max(pos.y - gnd, 0)
        IN[14] = h < 400 and h or 500
        IN[15], IN[16], IN[17], IN[18] = IN[14], IN[14], IN[14], 500
        if cfg.ground and h < 400 then
            -- the beam goes from 31.5 deg down in the hover to 4.5 deg at speed (20..70 m/s)
            local hs = math.sqrt(vel.x ^ 2 + vel.z ^ 2)
            local dep = (31.5 - 27 * clamp((hs - 20) / 50, 0, 1)) * RAD
            local d = h / math.tan(dep)
            local hf = norm(v3(ax.fwd.x, 0, ax.fwd.z))
            local ahead = cfg.ground(pos.x + hf.x * d, pos.z + hf.z * d)
            IN[18] = pos.y - ahead
            IN[19] = math.atan(ahead - gnd, d) / TAU            -- slope ahead, turns
        end
        local st = {t = t, pos = pos, vel = vel, vb = vb, ax = ax, p = p, q = q, r = r, env = S.env, IN = IN,
                    pitch = tilt(ax.fwd), roll = tilt(ax.r), onGnd = onGnd, OUT = OUT}
        local c = cfg.pilot and cfg.pilot(t, st) or {}
        IN[21], IN[22], IN[23], IN[24] = c.str or 0, c.fwd or 0, c.yaw or 0, c.climb or 0
        -- the input processor's agility / zero-g rate setpoints (in 31-32), for runs without it in the
        -- loop: the same law and numbers as src/input-processor.lua (a run with it overrides via c.N)
        local zg = c.B and c.B[3]
        local dp = clamp(0.35 * ((zg and 0 or clamp(c.climb or 0, -1, 1) * (c.tilt or 0)) - clamp(c.fwd or 0, -1, 1)) - agl.p, -0.06, 0.06)
        local dr = clamp(-0.6 * clamp(c.str or 0, -1, 1) - agl.r, -0.06, 0.06)
        agl.p, agl.r = agl.p + dp, agl.r + dr
        IN[31], IN[32] = agl.p + 6 * dp, agl.r + 6 * dr           -- aglLead
        IN[25], IN[26] = c.lever or 0, c.tilt or 0
        INB[1] = t >= (cfg.enableAt or 1)
        INB[12] = cfg.gearUpAt ~= nil and t >= cfg.gearUpAt
        INB[17] = onGnd
        INB[11] = not INB[12] and (onGnd or IN[14] < 0.8)
        for b, v in pairs(c.B or {}) do INB[b] = v end
        for i, v in pairs(c.N or {}) do IN[i] = v end
        if P then
            -- the input processor's own inputs (its header): position, terrain, sticks, buttons
            local n, b, B = P.IN, P.INB, c.B or {}
            for i = 1, 32 do n[i], b[i] = 0, false end
            n[1], n[2], n[3], n[4], n[14] = pos.x, pos.y, pos.z, IN[14], 1
            n[10], n[11], n[12] = ex, ey, ez                      -- terrain fusion passes the Euler angles on
            n[15], n[16], n[17], n[18], n[19] = IN[15], IN[16], IN[17], IN[18], IN[19] or 0
            n[21], n[22], n[23], n[24], n[25], n[26] = IN[21], IN[22], IN[23], IN[24], IN[25], IN[26]
            n[29], n[30] = c.altTgt or 0, c.hdgBug or 0
            b[8], b[9], b[10], b[11], b[12], b[13] = INB[1], B[2], B[3], B[4], B[5], B[6]
            b[14], b[16], b[17], b[18], b[19] = c.seat ~= false, c.player ~= false, INB[12], B[13], B[14]
            b[21], b[22], b[23], b[24], b[25], b[26], b[27] = onGnd, true, B[7], B[8], B[15], B[20], B[16]
            b[15] = c.ca or false                                 -- terrain avoidance armed
            -- cfg.posHiccup = N: every N ticks the input processor gets the position of the tick before
            -- (what a once-a-second glitch on its position input would do to its velocity)
            if cfg.posHiccup and t % cfg.posHiccup == 0 and lastPos then n[1], n[2], n[3] = lastPos[1], lastPos[2], lastPos[3] end
            lastPos = {n[1], n[2], n[3]}
            if T then
                if tfN[4] then
                    n[4], n[14], n[31], n[32] = tfN[4], tfN[14], tfN[31], tfN[32]
                    for i = 15, 20 do n[i] = tfN[i] end
                    n[5], n[6], n[7] = tfN[5], tfN[6], tfN[7]
                end
                local tn, tb = T.IN, T.INB
                for i = 1, 32 do tn[i], tb[i] = 0, false end
                tn[1], tn[2], tn[3], tn[4], tn[5], tn[6] = pos.x, pos.y, pos.z, ex, ey, ez
                tn[7], tn[8], tn[9], tn[13], tn[23] = vs.x, vs.y, vs.z, IN[13], 1
                local leg = math.min(h / math.max(ax.up.y, 0.1), 500)       -- the legs look along body-down
                tn[15], tn[16], tn[17], tn[19], tn[20] = leg, leg, leg, 4000, 4000
                -- the beam, from the gimbal command of the tick before (as the script books it)
                -- cfg.beamBias (deg): the real beam lower than the script books it (a mounting or gimbal error)
                local el, az = (T.env.gimP or -0.7) * TAU / 8 - (cfg.beamBias or 0) * RAD, (T.env.gimY or 0) * TAU / 8
                local bm = toWorld(v3(-math.sin(az) * math.cos(el), math.sin(el), math.cos(az) * math.cos(el)), ax)
                local d = 2.5
                tn[18] = 4000
                while d < 4000 do
                    if pos.y + bm.y * d <= cfg.ground(pos.x + bm.x * d, pos.z + bm.z * d) then tn[18] = d; break end
                    d = d + (d < 300 and 0.5 or 4)
                end
                tb[2] = B[8] or false
                T.env.onTick()
                for i = 1, 32 do tfN[i] = T.OUT[i] or 0 end
            end
            -- the flight control reads the bus the input processor wrote one tick ago
            for i = 14, 32 do IN[i] = busN[i] or 0 end
            for i = 1, 32 do INB[i] = busB[i] or false end
            P.env.onTick()
            for i = 1, 32 do busN[i], busB[i] = P.OUT[i] or 0, P.OUTB[i] or false end
        end
        S.env.onTick()
        local snap = {}
        for i = 1, 32 do snap[i] = OUT[i] or 0 end
        hist[t] = snap
        -- the craft feels the outputs written 5 ticks ago; the rotors' lift with its bump (M.felt)
        local a = M.actuators(hist[t - 5] or zero)
        a.thr6 = M.felt(function(i) return hist[i] end, t, cfg.k, math.sqrt(dot(vel, vel)))
        valveT = a.valve > 0.0004 and 0 or valveT + 1
        a.boost = (valveT < 90 and (log.boostOn or 0) >= 7) and 1 or 0
        log.boostOn = valveT < 90 and (log.boostOn or 0) + 1 or 0
        local pv = M.actuators(hist[t - I4.pivotDelay] or zero)          -- the pivots answer a tick later
        a.pivot, a.pivD = pv.pivot, pv.pivD
        rps = M.pods(podSt, a, 5)                                         -- the pods: dead time, then fast
        fanT = M.fan(a, fanT)
        a.rps, a.fanT = rps, fanT
        local hov = 1 - (S.env.planeCmd or 0)
        local pA, qA, rA, f, al, be = M.accel(a, {vb = vb, p = p, q = q, r = r, hov = hov, fanOwn = cfg.fanOwn ~= false}, cfg.k)
        local acc = toWorld(f, ax)
        acc.y = acc.y - 30
        if onGnd then
            p, q, r = 0, 0, 0
            -- cfg.liftKick (deg/s): the pitch rate the craft leaves the gear with (it rocks on it)
            if acc.y > 0.5 then onGnd = false; q = (cfg.liftKick or 0) * RAD end
            vel = v3(vel.x * 0.9, math.max(0, vel.y + acc.y / 60), vel.z * 0.9)
        else
            p, q, r = p + pA / 60, q + qA / 60, r + rA / 60
            vel = add(vel, sc(acc, 1 / 60))
        end
        local wr = sc(toWorld(v3(-q, r, p), ax), 1 / 60)
        ax.r = add(ax.r, cross(wr, ax.r))
        ax.fwd = norm(add(ax.fwd, cross(wr, ax.fwd)))
        ax.up = norm(cross(ax.fwd, ax.r))
        ax.r = norm(cross(ax.up, ax.fwd))
        pos = add(pos, sc(vel, 1 / 60))
        if pos.y <= gnd and not onGnd and t > 5 then
            pos.y, onGnd = gnd, true
            log.touched = log.touched or t
            vel.y = math.max(vel.y, 0)
            local hd = math.atan(ax.fwd.x, ax.fwd.z)
            ax = {r = v3(math.cos(hd), 0, -math.sin(hd)), up = v3(0, 1, 0), fwd = v3(math.sin(hd), 0, math.cos(hd))}
        end
        local e = S.env
        log[t] = {t = t, pitch = tilt(ax.fwd) / RAD, roll = tilt(ax.r) / RAD, hdg = math.atan(ax.fwd.x, ax.fwd.z) / RAD,
                  p = p / RAD, q = q / RAD, r = r / RAD, vz = vel.y, alt = pos.y, x = pos.x, z = pos.z,
                  V = math.sqrt(dot(vel, vel)), hs = math.sqrt(vel.x ^ 2 + vel.z ^ 2), vf = vb.z, vlat = vb.x,
                  aoa = al, beta = be, ffwd = f.z, fup = f.y, plane = e.planeCmd or 0, onGnd = onGnd,
                  out = snap, a = a, boost = a.boost, rps = rps}
        log[t].ipE, log[t].tfE = P and P.env, T and T.env        -- the other scripts' globals, for a hook
        log[t].P = P                                              -- and the input processor's sandbox (IN / OUT)
        if cfg.hook then cfg.hook(t, S, log[t]) end
        if pos.y ~= pos.y or math.abs(p) > 30 or math.abs(q) > 30 or math.abs(r) > 30 then
            log.diverged = t
            break
        end
    end
    return log, S
end

return M
