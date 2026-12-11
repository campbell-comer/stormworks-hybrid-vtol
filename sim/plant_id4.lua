-- Terms from one flight of the identification build in src/, read by tools/fit_id4.py; kept by hand.
-- Stormworks sandbox VTOL; fitted response of the craft from one in-game identification flight
-- (6000 samples).
-- Every term is switchable through PLANT_TWEAK ("I4.pivRoll = 0" etc.) so the replay can judge it.
return {
    -- the pod pivots L against R, with the pods at 1000 RPS: deg/s^2 of roll per unit (fit_id4 coll:
    -- -35,200 +- 4,100, 2.6 s at 340 m/s; the model had none). The pivots act one tick later than the
    -- rest (6.5 ticks: pivotDelay is the sim's snapshot age, the others' is 5)
    pivRoll = -35200,
    pivotDelay = 6,
    -- the pods' shaft speed after a switch of their RPS setpoint: nothing for podOnDelay / podOffDelay
    -- ticks after the output (the forward jolts begin at +14 / +11-13 in all eight switches
    -- recorded), then podSlew RPS per tick
    podOnDelay = 14, podOffDelay = 11, podSlew = 200,
    -- each thrust stage is a speed limit at speed: steady speeds 244-249 (fan alone, climbing 21 or 39
    -- deg alike), ~263 (boost), 340-349 (pods), and after a pod switch the speed closes the gap at
    -- +460..+630 / -790..-880 m/s^2. The model's own force law has the right steady speeds and a
    -- slope of ~2 /s about them; this adds stiff (V_eq - V), V_eq = where the model's own forward
    -- force is zero, in plane posture from stiffV0 (full from stiffV0 + 50) m/s forward.
    -- Rejected by the replay (forward R^2 on its own flight 0.03 -> -4.1, the archive's mean 0.30 -> -3.4): the
    -- model's own steady speeds are not good enough to be stiff about. Kept at 0; the forward axis needs
    -- its own refit against the stage speeds
    stiffUp = 0, stiffDn = 0, stiffV0 = 150, stiffVmin = 200, stiffMax = 700,
}
