"""Monostatic radar cross section of the drone by physical optics (PO).

sigma = 4 pi / lambda^2 * | sum_t  G_t  (n_t . s)  I_t |^2,    I_t = integral over triangle t of exp(j 2k s.r) dA

* s  = unit vector from the drone towards the radar, k = 2 pi / lambda
* I_t is evaluated exactly for each flat triangle (closed form), so big CAD facets are fine at any frequency
* only faces that face the radar (n.s > 0) and are not hidden behind a metal part count (ray cast with Embree)
* G_t = reflection amplitude of the material: metal 1, printed plastic = a 2 mm dielectric wall (frequency
  dependent), mixed parts (GPS, servo, strobe) an estimate. Plastic is see-through to radar, so it never hides
  anything behind it.

Writes rcs.bin (float32 complex fields per group / elevation / azimuth / band) and rcs.json (layout, per-part
statistics) into the drone's output folder.

  python3 rcs.py test           checks against the flat plate and sphere formulas
  python3 rcs.py                computes the drone (reads the parts made by source/build_drone.py)
"""
import json, math, os, sys, time
import numpy as np
import trimesh
from trimesh.ray.ray_pyembree import RayMeshIntersector

C0 = 299792458.0
BUILD = os.environ.get("DRONE_BUILD", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "build"))
BANDS = [("L", 1.3e9), ("S", 3.0e9), ("X", 10.0e9), ("Ku", 16.0e9), ("Ka", 35.0e9), ("W", 77.0e9)]
ELS = [0, 5, 15, 30, 60]            # radar this many degrees below the drone (looking up at it)
AZ_STEP = 1                        # degrees; 0 = radar in front of the nose, 90 = on the drone's left
EPS_R, TAN_D, WALL = 2.7, 0.01, 0.002     # printed PETG/PLA: permittivity, loss tangent, wall thickness


def slab_gamma(f):
    """Normal-incidence reflection amplitude of a lossy dielectric wall (thickness WALL) in air."""
    er = EPS_R * (1 - 1j * TAN_D)
    n = np.sqrt(er)
    g0 = (1 - n) / (1 + n)
    d = 2 * math.pi * f / C0 * n * WALL
    e = np.exp(-2j * d)
    return g0 * (1 - e) / (1 - g0 * g0 * e)


# material per part: ('metal', amplitude) or ('plastic', None)
def material(name):
    plastic = ("arm_", "leg_", "foot_", "lower_plate", "upper_plate", "canopy", "gps_pod", "gps_mast", "pod_mount",
               "camera_pod", "camera_cradle", "battery_tray", "battery_latch", "battery_pad", "strap", "prop_")
    if name.startswith(plastic):
        return ("plastic", None)
    partial = {"gps": 0.6, "servo": 0.5, "strobe": 0.4, "capacitor": 0.8}
    if name in partial:
        return ("metal", partial[name])
    return ("metal", 1.0)      # motors, battery cells, PCBs with ground planes, cameras, connectors, standoffs, wires


GROUPS = {   # what the viewer can switch on and off
    "frame": "Printed frame", "props": "Propellers", "motors": "Motors", "battery": "Battery + XT60",
    "electronics": "Electronics (FC, ESC, Pi, GPS, receiver)", "pod": "Camera pod (cameras, servo)",
    "wires": "Wires", "fpv": "FPV add-on",
}


def group_of(name):
    if name.startswith("prop_"): return "props"
    if name.startswith("motor_"): return "motors"
    if name in ("battery", "xt60"): return "battery"
    if name in ("fpv_cam", "vtx", "vtx_antenna"): return "fpv"
    if name in ("camera", "thermal_cam", "servo", "camera_cradle", "camera_pod"): return "pod"
    if material(name)[0] == "plastic": return "frame"
    return "electronics"


def tube(pts, r, sections=8):
    """Wire as a chain of cylinders (metres)."""
    ms = []
    for a, b in zip(pts[:-1], pts[1:]):
        if np.linalg.norm(b - a) < 1e-5:
            continue
        ms.append(trimesh.creation.cylinder(radius=r, segment=[a, b], sections=sections))
    return trimesh.util.concatenate(ms) if ms else None


class Model:
    """All triangles of the drone with their part index, material and group."""
    def __init__(self, parts):                     # parts: list of (name, trimesh in metres, group)
        V, F, P = [], [], []
        off = 0
        self.names, self.groups = [], []
        for i, (name, m, g) in enumerate(parts):
            V.append(m.vertices); F.append(m.faces + off); P.append(np.full(len(m.faces), i)); off += len(m.vertices)
            self.names.append(name); self.groups.append(g)
        self.V = np.vstack(V); self.F = np.vstack(F); self.part = np.concatenate(P)
        tri = self.V[self.F]                        # (T,3,3)
        cr = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
        A2 = np.linalg.norm(cr, axis=1)
        keep = A2 > 1e-14
        self.tri, self.part = tri[keep], self.part[keep]
        self.n = cr[keep] / A2[keep, None]
        self.A = A2[keep] / 2
        self.cen = self.tri.mean(axis=1)
        kinds = [material(nm) for nm in self.names]
        self.is_plastic = np.array([k[0] == "plastic" for k in kinds])[self.part]
        self.amp_metal = np.array([k[1] or 0.0 for k in kinds])[self.part]
        occ = [i for i, k in enumerate(kinds) if k[0] == "metal" and k[1] >= 0.5 and not self.names[i].startswith("wire")]
        om = trimesh.util.concatenate([parts[i][1] for i in occ])
        self.occ = RayMeshIntersector(om)
        self.gidx = {g: k for k, g in enumerate(GROUPS)}

    def fields(self, s, freqs):
        """Complex PO field per part for direction s, all bands. Returns (n_parts, n_freqs) complex."""
        c = self.n @ s
        lit = np.nonzero(c > 1e-6)[0]
        orig = self.cen[lit] + s * 2e-4
        hidden = self.occ.intersects_any(orig, np.repeat(s[None], len(lit), axis=0))
        idx = lit[~hidden]
        tri, A, cc, part = self.tri[idx], self.A[idx], c[idx], self.part[idx]
        proj = tri @ s                                       # (t,3) distance along s
        out = np.zeros((len(self.names), len(freqs)), complex)
        for fi, f in enumerate(freqs):
            k2 = 2 * (2 * math.pi * f / C0)
            a = proj * k2
            a = a - a[:, :1]                                 # relative phases (stability); common phase kept below
            base = proj[:, 0] * k2
            d01, d02 = a[:, 1].copy(), a[:, 2].copy()
            j1 = np.abs(d01) < 1e-3; d01[j1] += 1.7e-3
            j2 = (np.abs(d02) < 1e-3) | (np.abs(d02 - d01) < 1e-3); d02[j2] += 2.9e-3
            d12 = d02 - d01
            # -2A [ 1/(d01 d02) * ... ] with a0 = 0, a1 = d01, a2 = d02
            S = 1 / ((-d01) * (-d02)) + np.exp(1j * d01) / (d01 * (-d12)) + np.exp(1j * d02) / (d02 * d12)
            I = -2 * A * S * np.exp(1j * base)
            gam = np.where(self.is_plastic[idx], slab_gamma(f), self.amp_metal[idx])
            e = gam * cc * I
            out[:, fi] = np.bincount(part, e.real, len(self.names)) + 1j * np.bincount(part, e.imag, len(self.names))
        return out


def sigma(E, f):
    lam = C0 / f
    return 4 * math.pi / lam ** 2 * np.abs(E) ** 2


def direction(el, az):
    e, a = math.radians(el), math.radians(az)
    return np.array([math.cos(e) * math.cos(a), math.cos(e) * math.sin(a), -math.sin(e)])


# ------------------------------------------------------------------ checks against exact results
def test():
    f = 10e9; lam = C0 / f
    # flat metal plate 0.1 x 0.1 m, normal along +x: sigma = 4 pi A^2 / lambda^2 at normal incidence
    plate = trimesh.creation.box(extents=[1e-4, 0.1, 0.1])
    mdl = Model([("plate", plate, "electronics")])
    E = mdl.fields(direction(0, 0), [f]).sum(axis=0)
    exact = 4 * math.pi * 0.01 ** 2 / lam ** 2
    print(f"plate normal:   PO {sigma(E, f)[0]:.4f} m2   exact {exact:.4f} m2")
    # 10 deg off normal in the plate's plane: sinc^2 pattern, sigma = exact * (sin(x)/x)^2 * cos^2, x = k L sin(th)
    th = math.radians(10); x = 2 * math.pi / lam * 0.1 * math.sin(th)
    E = mdl.fields(direction(0, 10), [f]).sum(axis=0)
    print(f"plate 10 deg:   PO {sigma(E, f)[0]:.5f} m2   exact {exact * (math.sin(x) / x) ** 2 * math.cos(th) ** 2:.5f} m2")
    # metal sphere r = 0.1 m: optical region sigma -> pi r^2
    sph = trimesh.creation.icosphere(subdivisions=6, radius=0.1)
    mdl = Model([("sphere", sph, "electronics")])
    vals = [sigma(mdl.fields(direction(el, az), [f]).sum(axis=0), f)[0] for el, az in [(0, 0), (20, 33), (45, 100)]]
    print(f"sphere r=0.1:   PO {', '.join(f'{v:.4f}' for v in vals)} m2   exact {math.pi * 0.01:.4f} m2")
    # shadowing: a plate hidden behind a bigger metal plate adds nothing
    big = trimesh.creation.box(extents=[1e-4, 0.2, 0.2]); big.apply_translation([0.05, 0, 0])
    mdl = Model([("front", big, "electronics"), ("hidden", plate, "electronics")])
    E = mdl.fields(direction(0, 0), [f])
    print(f"hidden plate:   {sigma(E[1], f)[0]:.2e} m2 (should be 0)")
    for name, fq in BANDS:
        print(f"  plastic wall reflection at {name:2s} {fq / 1e9:5.1f} GHz: |G| = {abs(slab_gamma(fq)):.3f}  ({20 * math.log10(abs(slab_gamma(fq))):.1f} dB)")


# ------------------------------------------------------------------ the drones
def li_ion_cells(box):
    """6S2P pack of 21700 cells (2 long x 3 across x 2 high), axis along x, filling the CAD box (mm)."""
    lo, hi = box.bounds
    L = (hi[0] - lo[0] - 4) / 2; r = min((hi[1] - lo[1] - 2) / 6, (hi[2] - lo[2] - 2) / 4)
    cells = []
    for ix in range(2):
        x0 = lo[0] + 2 + ix * L
        for iy in (-1, 0, 1):
            for iz in range(2):
                y = (lo[1] + hi[1]) / 2 + iy * 2 * r
                z = lo[2] + 1 + r + iz * 2 * r
                cells.append(trimesh.creation.cylinder(radius=r, segment=[[x0 + 0.5, y, z], [x0 + L - 0.5, y, z]], sections=48))
    return trimesh.util.concatenate(cells)


def load_drone(tilt=None):
    base = BUILD
    vd = json.load(open(f"{base}/viewer_data.json"))
    parts = []
    H = np.array([101.0, 0.0, -25.0]); pod = {"camera_cradle", "camera", "thermal_cam"}
    for fn in sorted(os.listdir(f"{base}/tmp_asm")):
        name = fn[:-4]
        m = trimesh.load(f"{base}/tmp_asm/{fn}")
        if tilt is not None and name in pod and tilt != 45:
            R = trimesh.transformations.rotation_matrix(math.radians(tilt - 45), [0, 1, 0], H)
            m.apply_transform(R)
        if name == "battery":
            m = li_ion_cells(m)        # 12 round 21700 cells under the wrap, not a flat metal box
        m.apply_scale(0.001)
        parts.append((name, m, group_of(name)))
    for c in vd["wires"]:
        ws = c["wires"] if isinstance(c["wires"], list) else eval(c["wires"])
        for k, w in enumerate(ws):
            t = tube(np.array(w["pts"]) / 1000.0, max(w["r"], 0.4) / 1000.0)
            if t is not None:
                parts.append((f"wire:{c['id']}:{k}", t, "fpv" if c.get("group") == "fpv" else "wires"))
    return parts


def run():
    tilts = [30, 45, 90]                     # camera pod angle
    freqs = [f for _, f in BANDS]
    outdir = BUILD
    azs = list(range(0, 360, AZ_STEP))
    meta = {"bands": [{"name": n, "ghz": f / 1e9} for n, f in BANDS], "els": ELS, "az_step": AZ_STEP,
            "groups": [{"id": g, "label": l} for g, l in GROUPS.items()], "tilts": tilts,
            "layout": "float32 [tilt][group][el][az][band][re,im]; sigma = 4 pi / lambda^2 |sum of chosen groups|^2",
            "parts": {}, "materials": {"plastic_eps_r": EPS_R, "plastic_tan_d": TAN_D, "plastic_wall_mm": WALL * 1000}}
    blobs = []
    for tilt in tilts:
        t0 = time.time()
        parts = load_drone(tilt)
        mdl = Model(parts)
        G = len(GROUPS)
        Eg = np.zeros((G, len(ELS), len(azs), len(freqs)), np.complex64)
        part_pow = np.zeros((len(mdl.names), len(ELS), len(freqs)))
        gi = np.array([mdl.gidx[g] for g in mdl.groups])
        for ei, el in enumerate(ELS):
            for ai, az in enumerate(azs):
                E = mdl.fields(direction(el, az), freqs)              # (parts, freqs)
                for g in range(G):
                    Eg[g, ei, ai] = E[gi == g].sum(axis=0)
                part_pow[:, ei] += np.abs(E) ** 2
        part_pow /= len(azs)
        blobs.append(np.stack([Eg.real, Eg.imag], -1).astype(np.float32))
        if tilt in (None, 45):     # per-part averages (for colouring the 3D model) at the default tilt
            lam2 = np.array([(C0 / f) ** 2 for f in freqs])
            agg = {}
            for i, nm in enumerate(mdl.names):
                key = "wires" if nm.startswith("wire:") and mdl.groups[i] == "wires" else ("fpv_wires" if nm.startswith("wire:") else nm)
                agg.setdefault(key, {"group": mdl.groups[i], "s": np.zeros((len(ELS), len(freqs)))})
                agg[key]["s"] += 4 * math.pi / lam2 * part_pow[i]
            meta["parts"] = {k: {"group": v["group"], "mean_m2": np.round(v["s"], 8).tolist()} for k, v in agg.items()}
            meta["tris"] = int(len(mdl.A))
        print(f"tilt {tilt}: {len(mdl.A)} triangles, {time.time() - t0:.0f} s", flush=True)
    data = np.stack(blobs)
    data.tofile(f"{outdir}/rcs.bin")
    meta["shape"] = list(data.shape)
    json.dump(meta, open(f"{outdir}/rcs.json", "w"))
    # quick summary
    for tI, tilt in enumerate(tilts):
        E = data[tI, ..., 0] + 1j * data[tI, ..., 1]
        Et = E.sum(axis=0)
        for bi, (n, f) in enumerate(BANDS):
            s = sigma(Et[..., bi], f)
            print(f"  tilt {tilt} {n:2s}: mean {10 * np.log10(s.mean()):6.1f} dBsm  median {10 * np.log10(np.median(s)):6.1f} dBsm"
                  f"  (el 0: {10 * np.log10(s[0].mean()):6.1f}, el 30: {10 * np.log10(s[3].mean()):6.1f})")


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "test":
        test()
    else:
        run()
