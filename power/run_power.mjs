// Runs the power model for the drone and writes results.json (all scenarios used in the README).
//   node run_power.mjs
import { writeFileSync } from 'fs';
import { simulate, electricalState, requiredThrustEq, airDensity, DEFAULTS, BATTERIES, G } from './power_model.mjs';

const MASS_ITEMS = [
  ['Printed frame (PETG + TPU feet and latch)', 441], ['Screws, nuts, standoffs', 30], ['Motors x4', 220], ['Propellers x4', 48],
  ['SpeedyBee 55 A 4-in-1 ESC', 14], ['SpeedyBee F405 V4 flight controller', 9], ['Raspberry Pi 5 + Active Cooler', 67],
  ['Camera Module 3 Wide', 4], ['Topdon TC001 thermal camera', 30], ['Tilt servo (metal gear)', 12], ['GPS + compass (M10Q-5883)', 12],
  ['Receiver + antenna', 4], ['5 V regulator (Pololu)', 3], ['Capacitor', 6], ['Wires, XT60, USB cable', 45], ['Backup strap', 8],
  ['Clip-on strobe', 15],
];
const BASE = { ...DEFAULTS, battery: 'liion9000', hailo: false, fpv: false, burst: false, speed: 6, radius: 200,
  thermalW: 0.35, servoW: 0.4, tempC: 5, wind: 4, alt: 30, reserve: 30, massItems: MASS_ITEMS };
const r1 = x => Math.round(x * 10) / 10, r2 = x => Math.round(x * 100) / 100;
const run = over => simulate({ ...BASE, ...over });

// 1) one full search flight
const base = run({});
const o = base.out, every = 4;                    // 2 s resolution is plenty for the plots
const timeline = { t: [], V: [], I: [], soc: [], Imot: [], Ipi: [], Ifc: [], alt: [], phase: [] };
for (let i = 0; i < o.t.length; i += every) for (const k of Object.keys(timeline)) timeline[k].push(typeof o[k][i] === 'number' ? Math.round(o[k][i] * 1e4) / 1e4 : o[k][i]);
const S = base.summary;

// 2) temperature and wind sweeps
const temps = [], winds = [];
for (let T = -15; T <= 25; T += 5) { const s = run({ tempC: T }); temps.push({ tempC: T, flightMin: r1(s.summary.flightMin), searchMin: r1(s.summary.searchMin), usableAh: r2(s.capAh) }); }
for (let w = 0; w <= 15; w += 1) { const s = run({ wind: w }); winds.push({ wind: w, flightMin: r1(s.summary.flightMin), searchMin: r1(s.summary.searchMin), tilt: r1(s.summary.tilt), tooWindy: s.summary.tooWindy }); }

// 3) batteries
const batteries = Object.entries(BATTERIES).map(([id, b]) => {
  const s = run({ battery: id });
  return { id, label: b.label, g: b.g, mAh: b.mAh, massG: Math.round(s.mass), flightMin: r1(s.summary.flightMin), searchMin: r1(s.summary.searchMin),
           maxA: r1(s.summary.maxI), ratedA: b.maxA, twr: r2(s.summary.twr) };
});

// 4) where the power goes (battery at 60 %)
const rho = airDensity(BASE.tempC), Wn = base.mass / 1000 * G;
const at = (Teq) => { const s = electricalState(BASE, 0.6, Teq, true, true, rho, BASE.tempC); return { total: r1(s.P.total), motors: r1(s.P.motors), pi: r1(s.P.pi), fc: r1(s.P.fc), current: r1(s.I), voltage: r1(s.V) }; };
const power = {
  hover: at(requiredThrustEq(Wn, 0, 0, rho).Teq),
  search_6ms_4ms_wind: at(requiredThrustEq(Wn, Math.hypot(6, 4), 0, rho).Teq),
  full_throttle: (() => { const s = electricalState(BASE, 0.9, 'max', true, true, rho, BASE.tempC); return { total: r1(s.P.total), motors: r1(s.P.motors), current: r1(s.I), voltage: r1(s.V) }; })(),
};

const res = {
  config: { battery: BATTERIES[BASE.battery].label, tempC: BASE.tempC, windMs: BASE.wind, searchAltM: BASE.alt, searchSpeedMs: BASE.speed,
            searchAreaM: `${2 * BASE.radius} x ${2 * BASE.radius}`, returnHomeAtPercent: BASE.reserve },
  summary: { massG: Math.round(base.mass), flightMin: r1(S.flightMin), searchMin: r1(S.searchMin), distKm: r2(S.distKm), energyWh: r1(S.energyWh),
             hoverA: r1(S.hoverA), hoverRpm: Math.round(S.hoverRpm), hoverThrottle: r2(S.hoverThrottle), twr: r2(S.twr), maxA: r1(S.maxI), minV: r2(S.minV),
             usableAh: r2(base.capAh), endSocPercent: Math.round(S.endSoc * 100) },
  events: base.events.map(([t, e]) => [r1(t), e]),
  power, temps, winds, batteries,
  mass: [...MASS_ITEMS, ['Battery: ' + BATTERIES[BASE.battery].label, BATTERIES[BASE.battery].g]],
  timeline,
};
writeFileSync('results.json', JSON.stringify(res, null, 1));
console.log(JSON.stringify({ summary: res.summary, power, temps, winds: winds.filter(w => w.wind % 3 === 0), batteries }, null, 1));
