// Power and flight model for the 7-inch search drone. Pure functions, no DOM.
// Units: SI (N, m, s, A, V, W) unless the name says otherwise.

export const PROP = { D: 0.1778, Ct: 0.11, Cp: 0.05 };          // 7x4-ish static coefficients (n in rev/s)
export const MOTOR = { KV: 1300, Rm: 0.055, I0: 0.8 };           // 2806.5-2807 1300 KV
export const ESC_EFF = 0.95;
export const CDA = 0.02;                                         // drag area, m^2 (body + arms + motors)
export const G = 9.81;

export const BATTERIES = {
  lipo3000: { label: '6S LiPo 3000 mAh', mAh: 3000, g: 470, R: 0.025, chem: 'lipo', maxA: 120 },
  lipo4000: { label: '6S LiPo 4000 mAh', mAh: 4000, g: 610, R: 0.020, chem: 'lipo', maxA: 160 },
  lipo5000: { label: '6S LiPo 5000 mAh', mAh: 5000, g: 750, R: 0.016, chem: 'lipo', maxA: 200 },
  liion8000: { label: '6S2P Li-ion 8000 mAh (21700)', mAh: 8000, g: 840, R: 0.045, chem: 'liion', maxA: 60 },
  liion9000: { label: '6S2P Li-ion 9000 mAh (Molicel P45B)', mAh: 9000, g: 880, R: 0.036, chem: 'liion', maxA: 90 },
};

// resting voltage per cell vs state of charge (0..1)
const OCV = {
  lipo: [3.27, 3.61, 3.69, 3.71, 3.73, 3.75, 3.77, 3.79, 3.80, 3.82, 3.84, 3.85, 3.87, 3.91, 3.95, 3.98, 4.02, 4.08, 4.11, 4.15, 4.20],
  liion: [3.00, 3.15, 3.30, 3.38, 3.45, 3.50, 3.55, 3.59, 3.63, 3.66, 3.70, 3.74, 3.78, 3.83, 3.87, 3.92, 3.96, 4.01, 4.06, 4.13, 4.20],
};
export function ocvCell(chem, soc) {
  const t = OCV[chem], x = Math.max(0, Math.min(1, soc)) * (t.length - 1), i = Math.min(t.length - 2, Math.floor(x));
  return t[i] + (t[i + 1] - t[i]) * (x - i);
}

export const MASS_ITEMS = [
  ['Printed frame (PETG)', 308], ['Screws, nuts, standoffs', 25], ['Motors x4', 220], ['Propellers x4', 48],
  ['4-in-1 ESC', 18], ['Flight controller', 9], ['Raspberry Pi 5', 47], ['Camera Module 3', 4], ['GPS + compass', 12],
  ['Receiver + antenna', 4], ['5 V regulator (BEC)', 8], ['Capacitor', 6], ['Wires, XT60', 35], ['Straps, pad', 15],
];
export const HAILO_G = 30, FPV_G = 24;

export function airDensity(tempC) { return 101325 / (287.05 * (tempC + 273.15)); }

// Motor + prop operating point for a static-equivalent thrust T (N) per motor
export function motorAt(T, rho) {
  const { D, Ct, Cp } = PROP, { KV, Rm, I0 } = MOTOR;
  const n = Math.sqrt(Math.max(T, 0) / (Ct * rho * D ** 4));       // rev/s
  const Pshaft = Cp * rho * n ** 3 * D ** 5;
  const Q = n > 0 ? Pshaft / (2 * Math.PI * n) : 0;
  const Kt = 60 / (2 * Math.PI * KV);
  const Im = Q / Kt + I0;
  const Vm = n * 60 / KV + Im * Rm;
  return { n, rpm: n * 60, Pshaft, Q, Im, Vm, Pel: Vm * Im };
}
// Largest thrust per motor at bus voltage V (duty limited to 98 %)
export function maxThrust(V, rho) {
  let lo = 0, hi = 80;
  for (let k = 0; k < 40; k++) { const mid = (lo + hi) / 2; if (motorAt(mid, rho).Vm < 0.98 * V) lo = mid; else hi = mid; }
  return lo;
}

// Rotor power needed (W, total) for weight W (N) at airspeed va and climb rate vc, as a static-equivalent thrust per motor.
export function requiredThrustEq(Wn, va, vc, rho) {
  const A = 4 * Math.PI * (PROP.D / 2) ** 2;
  const Dg = 0.5 * rho * CDA * va * va;
  const T = Math.hypot(Wn, Dg);
  const vh = Math.sqrt(T / (2 * rho * A));
  // induced velocity with forward speed (Glauert), then climb (momentum theory)
  let vi = vh; for (let k = 0; k < 30; k++) vi = vh * vh / Math.sqrt(va * va + vi * vi);
  const Pind = T * (vc / 2 + Math.sqrt((vc / 2) ** 2 + vi * vi));
  const P = Pind + Dg * va;
  const Phover = T * vh;
  const Teq = T * Math.pow(P / Phover, 2 / 3);                   // static thrust with the same ideal power
  return { T, Teq: Teq / 4, tilt: Math.atan2(Dg, Wn) * 180 / Math.PI };
}

export function massBudget(cfg) {
  const b = BATTERIES[cfg.battery];
  let g = (cfg.massItems || MASS_ITEMS).reduce((s, x) => s + x[1], 0) + b.g;
  if (cfg.hailo) g += HAILO_G;
  if (cfg.fpv) g += FPV_G;
  return g;
}

// Electronics on the battery side (W) and their 5 V branch currents
export function electronics(cfg, piOn) {
  const fc5 = 0.20, rx5 = 0.10, gps5 = 0.07, cam5 = cfg.fpv ? 0.15 : 0, vtxW = cfg.fpv ? 3.5 : 0;
  const servoW = cfg.servoW || 0, thermalW = piOn ? (cfg.thermalW || 0) : 0;
  const fcRailW = 5 * (fc5 + rx5 + gps5 + cam5) / 0.85 + vtxW / 0.9 + servoW / 0.85;
  const piW = piOn ? (cfg.hailo ? 5.0 + 2.5 : 7.5) + 0.4 + thermalW : 0;   // Pi 5 (+ Hailo) + camera (+ thermal camera over USB)
  const piA5 = piW / 5.1;
  return { fcRailW, piW, becInW: piW / 0.9, rx5, gps5, cam5, piA5, camA33: piOn ? 0.4 / 3.3 : 0, vtxA: cfg.fpv ? vtxW / 9 : 0,
    servo5: servoW / 5, thermal5: thermalW / 5 };
}

// Solve the electrical state for one instant. thrustEq = per-motor static-equivalent thrust (N), or 'max'
export function electricalState(cfg, soc, thrustEq, piOn, motorsOn, rho, tempC) {
  const b = BATTERIES[cfg.battery];
  const coldR = tempC >= 20 ? 1 : 1 + (20 - tempC) * 0.04;
  const R = b.R * coldR + 0.004;                                  // pack + XT60 + lead
  const ocv = 6 * ocvCell(b.chem, soc);
  const el = electronics(cfg, piOn);
  const Pfix = el.fcRailW + el.becInW;
  // V = ocv - R P / V  ->  V^2 - ocv V + P R = 0 (upper root)
  const busV = P => { const d = ocv * ocv - 4 * P * R; return d > 0 ? (ocv + Math.sqrt(d)) / 2 : NaN; };
  let V = ocv, m = null, Tm = 0, sat = false;
  if (motorsOn && thrustEq !== 'max') {
    m = motorAt(thrustEq, rho); Tm = thrustEq;
    V = busV(Pfix + 4 * m.Pel / ESC_EFF);
    if (!(V > 0) || maxThrust(V, rho) < thrustEq) sat = true;
  } else if (!motorsOn) V = busV(Pfix);
  if (motorsOn && (thrustEq === 'max' || sat)) {
    // saturated: find the bus voltage where the motors at full duty draw exactly what the battery can give
    let lo = ocv * 0.5, hi = ocv;
    for (let k = 0; k < 32; k++) {
      const Vt = (lo + hi) / 2, mt = motorAt(maxThrust(Vt, rho), rho);
      const Vres = ocv - R * (Pfix + 4 * mt.Pel / ESC_EFF) / Vt;
      if (Vres > Vt) lo = Vt; else hi = Vt;
    }
    V = lo; Tm = maxThrust(V, rho); m = motorAt(Tm, rho); sat = true;
  }
  const Pmot = m ? 4 * m.Pel / ESC_EFF : 0;
  const I = (Pmot + el.fcRailW + el.becInW) / V;
  const Imot = Pmot / V;
  return {
    V, ocv, I, R, sat, thrust: Tm, motor: m,
    branch: {
      battery: I, motorsDC: Imot, motorDC: Imot / 4,
      phaseRms: m ? m.Im * Math.sqrt(2 / 3) : 0, phasePeak: m ? m.Im : 0, rpm: m ? m.rpm : 0, duty: m ? m.Vm / V : 0,
      fcVbat: el.fcRailW / V, becIn: el.becInW / V, pi5v: el.piA5, rx5: el.rx5, gps5: el.gps5, cam33: el.camA33,
      fpvCam5: el.cam5, vtx: el.vtxA, servo5: el.servo5, thermal5: el.thermal5,
      capRipple: Imot * 0.25,
    },
    P: { motors: Pmot, fc: el.fcRailW, pi: el.becInW, total: V * I },
  };
}

// ---------------------------------------------------------------- mission
export const DEFAULTS = {
  battery: 'lipo3000', hailo: true, fpv: false, tempC: 5, wind: 4, alt: 30, speed: 5, radius: 150, reserve: 30,
  rtlSpeed: 8, burst: true, spacing: 40,
};

function lawnmower(R, spacing) {
  // square of side 2R centred on home, legs along x, start at the near corner
  const pts = [[0, 0], [-R, -R]];
  let y = -R, dir = 1;
  while (y <= R + 1e-6) { pts.push([dir * R, y]); y += spacing; if (y <= R + 1e-6) pts.push([dir * R, y]); dir = -dir; pts.push([dir * R, Math.min(y, R)]); }
  return pts;
}

export function simulate(cfg) {
  const b = BATTERIES[cfg.battery];
  const rho = airDensity(cfg.tempC);
  const capFactor = cfg.tempC >= 20 ? 1 : Math.max(0.6, 1 - (20 - cfg.tempC) * 0.01);
  const capAh = b.mAh / 1000 * capFactor;
  const mass = massBudget(cfg) / 1000, Wn = mass * G;
  const dt = 0.5;
  const out = { t: [], V: [], I: [], soc: [], Imot: [], Ipi: [], Ifc: [], alt: [], phase: [], x: [], y: [], thrust: [], rpm: [], states: [] };
  let t = 0, used = 0, soc = 1, alt = 0, x = 0, y = 0, phase = 'pre', phaseT = 0;
  const path = lawnmower(cfg.radius, cfg.spacing); let seg = 1;
  const events = [];
  let rtlAt = null, searchStart = null, maxI = 0, minV = 99, energy = 0, tooWindy = false, sat = false;
  const push = (s, ph) => {
    out.t.push(t); out.V.push(s.V); out.I.push(s.I); out.soc.push(soc); out.Imot.push(s.branch.motorsDC);
    out.Ipi.push(s.branch.becIn); out.Ifc.push(s.branch.fcVbat); out.alt.push(alt); out.phase.push(ph); out.x.push(x); out.y.push(y);
    out.thrust.push(s.thrust); out.rpm.push(s.branch.rpm); out.states.push(s);
  };
  const step = (thrustEq, piOn, motorsOn, ph) => {
    const s = electricalState(cfg, soc, thrustEq, piOn, motorsOn, rho, cfg.tempC);
    used += s.I * dt / 3600; soc = Math.max(0, 1 - used / capAh); energy += s.V * s.I * dt / 3600;
    if (motorsOn) { maxI = Math.max(maxI, s.I); minV = Math.min(minV, s.V); if (s.sat && thrustEq !== 'max') sat = true; }
    push(s, ph); t += dt;
    return s;
  };
  // airspeed in the search pattern, per heading (ground speed fixed): average over the 4 headings
  const legPower = (gs, wind, vc) => {
    const heads = [[gs + wind], [Math.abs(gs - wind)], [Math.hypot(gs, wind)], [Math.hypot(gs, wind)]];
    const r = heads.map(([va]) => requiredThrustEq(Wn, va, vc, rho));
    return { Teq: r.reduce((s, q) => s + q.Teq, 0) / 4, tilt: Math.max(...r.map(q => q.tilt)) };
  };
  // 1. power on, Pi boots
  for (let k = 0; k < 20; k++) step(0, true, false, 'Power on');
  events.push([t, 'Arm']);
  // 2. idle spin-up
  for (let k = 0; k < 4; k++) step(0.25, true, true, 'Idle');
  // 3. takeoff
  events.push([t, 'Takeoff']);
  const climb = 2.5;
  while (alt < cfg.alt) { const r = requiredThrustEq(Wn, cfg.wind, climb, rho); step(r.Teq * 1.02, true, true, 'Climb'); alt = Math.min(cfg.alt, alt + climb * dt); }
  // 4. optional full-throttle burst
  if (cfg.burst) { events.push([t, 'Full throttle']); for (let k = 0; k < 6; k++) step('max', true, true, 'Full throttle'); }
  // 5. search
  events.push([t, 'Search']); searchStart = t;
  const lp = legPower(cfg.speed, cfg.wind, 0);
  if (lp.tilt > 35) tooWindy = true;
  let distFlown = 0;
  while (true) {
    const remaining = 1 - used / capAh;
    if (remaining * 100 <= cfg.reserve) break;
    if (t > 3600 * 2) break;
    step(lp.Teq, true, true, 'Search');
    // move along the pattern
    let d = cfg.speed * dt; distFlown += d;
    while (d > 0 && seg < path.length) {
      const [tx, ty] = path[seg]; const dx = tx - x, dy = ty - y, L = Math.hypot(dx, dy);
      if (L <= d) { x = tx; y = ty; d -= L; seg++; } else { x += dx / L * d; y += dy / L * d; d = 0; }
    }
    if (seg >= path.length) seg = 1;    // repeat the pattern
  }
  rtlAt = t; events.push([t, 'Low battery: return home']);
  // 6. return home into a headwind (worst case)
  const rt = requiredThrustEq(Wn, cfg.rtlSpeed + cfg.wind, 0, rho);
  const home0 = Math.hypot(x, y);
  while (Math.hypot(x, y) > 0.5) {
    step(rt.Teq, true, true, 'Return');
    const L = Math.hypot(x, y), d = Math.min(L, cfg.rtlSpeed * dt); x -= x / L * d; y -= y / L * d;
  }
  // 7. descend + land (1.5 m/s to 10 m, then 0.5 m/s)
  events.push([t, 'Land']);
  while (alt > 0) {
    const vd = alt > 10 ? 1.5 : 0.5;
    const r = requiredThrustEq(Wn, cfg.wind, 0, rho);
    step(r.Teq * (alt > 10 ? 0.93 : 0.97), true, true, 'Land'); alt = Math.max(0, alt - vd * dt);
  }
  events.push([t, 'Disarm']);
  for (let k = 0; k < 6; k++) step(0, true, false, 'Landed');
  const flight = rtlAt - out.t[out.phase.indexOf('Climb')] + (t - rtlAt - 3);
  const hover = electricalState(cfg, 0.6, requiredThrustEq(Wn, 0, 0, rho).Teq, true, true, rho, cfg.tempC);
  const full = electricalState(cfg, 0.9, 'max', true, true, rho, cfg.tempC);
  const tmax = full.thrust;
  return {
    out, events, mass: mass * 1000, rho, capAh,
    summary: {
      flightMin: (t - 3 - out.t[out.phase.indexOf('Idle')]) / 60, searchMin: (rtlAt - searchStart) / 60,
      endSoc: soc, maxI, minV, energyWh: energy, homeDist: home0, distKm: distFlown / 1000,
      hoverA: hover.I, hoverRpm: hover.branch.rpm, hoverThrottle: hover.branch.duty, twr: 4 * tmax / Wn, tmax,
      tooWindy, sat, maxA: b.maxA, tilt: lp.tilt, fullA: full.I, fullV: full.V,
    },
  };
}
