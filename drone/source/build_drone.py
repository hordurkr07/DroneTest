"""Thermal drone: 3D-printed 7-inch quad frame with
- tilting camera pod (Camera Module 3 Wide + Topdon TC001 thermal core) on a servo, 30-90 degrees down
- slide-in 6S2P Li-ion battery tray with a TPU latch and a backup strap
- taller PETG landing legs with TPU foot pads
- GPS on a 55 mm mast, rain lips over the canopy vents, strobe
Coordinates (mm): +X forward (nose), +Y left, +Z up. Origin = centre of the lower plate's underside.
"""
import json, math, os
import numpy as np
import cadquery as cq
from shapely.geometry import Polygon, Point, LineString, box as sbox
from shapely.ops import unary_union
from shapely import affinity
import arm_analysis as AA

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "build")   # generated files go here
for d in ("stl_print", "step", "tmp_asm"):
    os.makedirs(f"{OUT}/{d}", exist_ok=True)

# ---------------------------------------------------------------- parameters
Z0 = 4.0
ZU0, ZU1 = 24.0, 28.0
R_MOTOR = 165.0
ARMS = {"FL": 50.0, "FR": -50.0, "RL": 130.0, "RR": -130.0}
MOTOR_NO = {"FR": 1, "RL": 2, "FL": 3, "RR": 4}
SPIN = {1: "CCW", 2: "CCW", 3: "CW", 4: "CW"}
U_ROOT, U_CLAMP = 38.0, 72.0
ARM_BOLTS = [(46, 9.5), (46, -9.5), (65, 9.5), (65, -9.5)]
LEG_SCREWS = [(108, 7.0), (122, -7.0)]
POD_R, POD_TOP = 18.0, 18.0
PROF = AA.make_prof(hw0=15.0, hw1=8.5, top0=24.0, top1=18.0, shape=1.8)
PLATE_A, PLATE_B = 95.0, 48.0
CAN_Z0, CAN_Z1, CAN_T = 28.0, 70.0, 1.2
CAN_BASE = (93.0, 93.0, 46.0)
CAN_TOP = (72.0, 78.0, 32.0)
BOSSES = [(44, 18), (44, -18), (-56, 11), (-56, -11)]
PI_HOLES = [(35, 24.5), (35, -24.5), (-23, 24.5), (-23, -24.5)]
STACK = 15.25
POD_SCREWS = [(80.0, 9.0), (80.0, -9.0), (89.0, 9.0), (89.0, -9.0)]
RIB_SLOT = (80.0, -17.0, 85.0, -8.0)
USB_SLOT = (80.0, 8.0, 85.0, 17.0)
GPS_X = -60.0
MAST_H = 55.0
ZG = CAN_Z1 + MAST_H                     # GPS pod base on top of the mast
M3, NUT_AF = 3.4, 5.7
CABLE_SLOTS = [(77.0, 15.0, 83.0, 24.0), (77.0, -24.0, 83.0, -15.0)]   # pod cables: flange + lower plate, behind the cradle sweep

# tilting pod
TILT0 = 45.0                             # tilt the model is built at (viewer rotates the cradle 30-90)
TILT_MIN, TILT_MAX = 30.0, 90.0
H = np.array([101.0, 0.0, -25.0])        # hinge axis point (axis along +Y)
YH = np.array([0.0, 1.0, 0.0])


def DE(tilt):
    t = math.radians(tilt)
    return np.array([math.cos(t), 0, -math.sin(t)]), np.array([math.sin(t), 0, math.cos(t)])


D, E_ = DE(TILT0)
FL_Z0 = -3.5                             # pod flange underside
CHEEK_Y = (31.5, 34.5)

# battery tray (6S2P 21700 Li-ion, 148 x 68 x 45 mm, about 880 g)
BL, BW, BH = 148.0, 68.0, 45.0
BATT_X = -6.0                            # battery centre (set from the balance check)
B_X0, B_X1 = BATT_X - BL / 2, BATT_X + BL / 2
B_Z1 = -4.5
B_Z0 = B_Z1 - BH
T_TOP = 4.0                              # tray top plate (screwed under the lower plate)
WALL = 2.5
TR_X0, TR_X1 = B_X0 - 2.0, B_X1 + 3.0    # tray from the open rear to the front stop
TR_Y = BW / 2 + 0.5 + WALL               # tray outer half-width
TR_FLOOR = (B_Z0 - 2.5, B_Z0 - 0.5)
TRAY_SCREWS = [(60.0, 0.0), (-60.0, 0.0), (0.0, 22.0), (0.0, -22.0)]
STRAP_SLOT_X = (-5.25, 5.25)
STRAP_SLOT_Y = (39.0, 41.5)

# legs
FOOT_Z = -71.0                           # PETG foot underside; TPU pad adds 5 mm below
PAD_Z = FOOT_Z - 5.0


def can_dims(z):
    t = (z - CAN_Z0) / (CAN_Z1 - CAN_Z0)
    return tuple(b + (tp - b) * t for b, tp in zip(CAN_BASE, CAN_TOP))


def can_inside(p, margin):
    x, y, z = p
    if z > CAN_Z1 - CAN_T - margin:
        return False
    af, ar, b = can_dims(z)
    a, n = (af, 2.0) if x >= 0 else (ar, 2.6)
    a_in, b_in = a - CAN_T - margin, b - CAN_T - margin
    return (abs(x) / a_in) ** n + (abs(y) / b_in) ** 2.2 <= 1.0


# ---------------------------------------------------------------- helpers
def W(shape):
    return cq.Workplane("XY").newObject([shape])


def box(x0, x1, y0, y1, z0, z1):
    return cq.Workplane("XY").box(x1 - x0, y1 - y0, z1 - z0, centered=False).translate((x0, y0, z0))


def cylz(x, y, z0, z1, d):
    return cq.Workplane("XY").workplane(offset=z0).center(x, y).circle(d / 2).extrude(z1 - z0)


def cyl(p, direction, length, d):
    return W(cq.Solid.makeCylinder(d / 2, length, cq.Vector(*[float(c) for c in p]), cq.Vector(*[float(c) for c in direction])))


def hexz(x, y, z0, z1, af=NUT_AF):
    return cq.Workplane("XY").workplane(offset=z0).center(x, y).polygon(6, af / math.cos(math.radians(30))).extrude(z1 - z0)


def rotz(w, th):
    return w.rotate((0, 0, 0), (0, 0, 1), th)


def rot2(x, y, th):
    t = math.radians(th)
    return x * math.cos(t) - y * math.sin(t), x * math.sin(t) + y * math.cos(t)


def rot3(p, th):
    x, y = rot2(p[0], p[1], th)
    return [x, y, p[2]]


def union_all(items):
    out = items[0]
    for it in items[1:]:
        out = out.union(it)
    return out


def cut_all(base, items):
    for it in items:
        base = base.cut(it)
    return base


def sh_extrude(poly, z0, z1):
    poly = poly.simplify(0.05)
    pts = list(poly.exterior.coords)[:-1]
    return cq.Workplane("XY").workplane(offset=z0).polyline(pts).close().extrude(z1 - z0)


def sh_pieces(g):
    if g.is_empty:
        return []
    return list(g.geoms) if hasattr(g, "geoms") else [g]


def superellipse(af, ar, b, n_f=2.0, n_r=2.6, N=72):
    pts = []
    for i in range(N):
        t = 2 * math.pi * i / N
        c, s = math.cos(t), math.sin(t)
        a, n = (af, n_f) if c >= 0 else (ar, n_r)
        x = a * math.copysign(abs(c) ** (2 / n), c)
        y = b * math.copysign(abs(s) ** (2 / 2.2), s)
        pts.append((x, y))
    return pts


def pod_point(s, e, y, tilt=TILT0):
    d, e_ = DE(tilt)
    return H + s * d + e * e_ + y * YH


def obox(s, e, y, ds, de, dy, tilt=TILT0):
    """box aligned with the camera axes: ds along the view axis, de along the board 'up', dy sideways; centre (s, e, y)"""
    c = pod_point(s, e, y, tilt)
    return cq.Workplane("XY").box(ds, dy, de).rotate((0, 0, 0), (0, 1, 0), tilt).translate(tuple(c.tolist()))


SNAPS = {}


def add_snap(name, pts):
    SNAPS.setdefault(name, []).extend([[round(float(c), 3) for c in p] for p in pts])


# ---------------------------------------------------------------- 2D outlines
def arm_pad(th, u0=U_ROOT - 4, u1=U_CLAMP + 2, hw=16.5):
    p = sbox(u0, -hw, u1, hw)
    return affinity.rotate(p, th, origin=(0, 0))


plate_poly = Point(0, 0).buffer(1, quad_segs=48)
plate_poly = affinity.scale(plate_poly, PLATE_A, PLATE_B)
plate_poly = unary_union([plate_poly] + [arm_pad(th) for th in ARMS.values()])
plate_poly = plate_poly.buffer(8, quad_segs=12).buffer(-8, quad_segs=12).buffer(-3, quad_segs=8).buffer(3, quad_segs=8)
can_base_poly = Polygon(superellipse(*CAN_BASE))
pads_all = unary_union([arm_pad(th, hw=17.5) for th in ARMS.values()])


def ribs(width=6.0):
    ls = []
    for ang in [0, 90, 180, 270] + list(ARMS.values()):
        x, y = rot2(200, 0, ang)
        ls.append(LineString([(0, 0), (x, y)]).buffer(width / 2))
    return unary_union(ls)


def lighten(region, keepouts, min_area=110):
    cut = region.difference(unary_union(keepouts))
    out = []
    for p in sh_pieces(cut):
        q = p.buffer(-2.5, quad_segs=6).buffer(2.5, quad_segs=6)
        for r in sh_pieces(q):
            if r.area >= min_area and r.geom_type == "Polygon":
                out.append(r)
    return out


arm_bolt_xy = []
for th in ARMS.values():
    for (u, v) in ARM_BOLTS:
        arm_bolt_xy.append(rot2(u, v, th))
COMP_TAPE = {"bec": (28, 44, 6, 14), "receiver": (-54, -34, -6, 6), "vtx": (30, 46, -16, 0)}

# ---------------------------------------------------------------- lower plate (tray screws + strap slots)
low = sh_extrude(plate_poly, 0, Z0)
holes = []
for x, y in arm_bolt_xy:
    holes.append(cylz(x, y, -1, Z0 + 1, M3))
add_snap("lower_plate", [[x, y, 0] for x, y in arm_bolt_xy] + [[x, y, Z0] for x, y in arm_bolt_xy])
stack_pts = [(sx * STACK, sy * STACK) for sx in (-1, 1) for sy in (-1, 1)]
for x, y in stack_pts:
    holes.append(cylz(x, y, -1, Z0 + 1, M3))
add_snap("lower_plate", [[x, y, Z0] for x, y in stack_pts])
slot_polys = []
for s in (-1, 1):
    sp = sbox(STRAP_SLOT_X[0], s * STRAP_SLOT_Y[0], STRAP_SLOT_X[1], s * STRAP_SLOT_Y[1]).buffer(0.6, quad_segs=4)
    slot_polys.append(sp)
    holes.append(sh_extrude(sp, -1, Z0 + 1))
for x, y in TRAY_SCREWS + POD_SCREWS:
    holes += [cylz(x, y, -1, Z0 + 1, M3), hexz(x, y, Z0 - 2.5, Z0 + 1)]
for sl in CABLE_SLOTS:
    holes.append(sh_extrude(sbox(*sl).buffer(1.0, quad_segs=4), -1, Z0 + 1))
add_snap("lower_plate", [[x, y, Z0] for x, y in TRAY_SCREWS + POD_SCREWS] + [[x, y, 0] for x, y in TRAY_SCREWS + POD_SCREWS])
keep = [pads_all.buffer(1), ribs()] + [Point(x, y).buffer(5.5) for x, y in stack_pts + TRAY_SCREWS]
keep += [sp.buffer(4) for sp in slot_polys]
keep += [sbox(a, c, b, d).buffer(1) for (a, b, c, d) in COMP_TAPE.values()]
keep += [sbox(74, -14, 97, 14)] + [sbox(*sl).buffer(4) for sl in CABLE_SLOTS]
for p in lighten(plate_poly.buffer(-6), keep):
    holes.append(sh_extrude(p, -1, Z0 + 1))
low = cut_all(low, holes)

# ---------------------------------------------------------------- upper plate (adds a USB slot for the thermal camera)
up = sh_extrude(plate_poly, ZU0, ZU1)
fc_win = sbox(-20, -20, 20, 20).buffer(-6).buffer(6)
holes = [sh_extrude(fc_win, ZU0 - 1, ZU1 + 1)]
for x, y in arm_bolt_xy:
    holes += [cylz(x, y, ZU0 - 1, ZU1 + 1, M3), hexz(x, y, ZU1 - 2.5, ZU1 + 1)]
add_snap("upper_plate", [[x, y, ZU1] for x, y in arm_bolt_xy])
for x, y in BOSSES:
    holes += [cylz(x, y, ZU0 - 1, ZU1 + 1, M3), hexz(x, y, ZU0 - 1, ZU0 + 2.5)]
slots2 = [sbox(*RIB_SLOT).buffer(0.8, quad_segs=4), sbox(*USB_SLOT).buffer(0.8, quad_segs=4)]
for sl in slots2:
    holes.append(sh_extrude(sl, ZU0 - 1, ZU1 + 1))
for x, y in PI_HOLES:
    holes.append(cylz(x, y, ZU0 - 1, ZU1 + 1, 2.7))
add_snap("upper_plate", [[x, y, ZU1] for x, y in BOSSES + PI_HOLES])
seat = can_base_poly.buffer(1).difference(can_base_poly.buffer(-7))
keep = [pads_all.buffer(1), ribs(), seat, fc_win.buffer(5)] + [sl.buffer(4) for sl in slots2]
keep += [Point(x, y).buffer(5.5) for x, y in BOSSES + PI_HOLES]
for p in lighten(plate_poly.buffer(-5), keep):
    holes.append(sh_extrude(p, ZU0 - 1, ZU1 + 1))
up = cut_all(up, holes)


# ---------------------------------------------------------------- arm
def rr_section(u, hw, z0, z1, r, n=5):
    pts = []
    centers = [(hw - r, z0 + r, -90), (hw - r, z1 - r, 0), (-hw + r, z1 - r, 90), (-hw + r, z0 + r, 180)]
    for (cv, cz, a0) in centers:
        for k in range(n + 1):
            a = math.radians(a0 + 90 * k / n)
            pts.append(cq.Vector(u, cv + r * math.cos(a), cz + r * math.sin(a)))
    return cq.Wire.makePolygon(pts, close=True)


stations = [U_ROOT] + list(np.arange(U_CLAMP, 160.01, 4.0))
secs = []
for u in stations:
    hw, top, r = PROF(u)
    secs.append(rr_section(u, hw, Z0, top, r))
arm = W(cq.Solid.makeLoft(secs, True))
pod = (cq.Workplane("XY").workplane(offset=Z0).center(R_MOTOR, 0).circle(POD_R).extrude(POD_TOP - Z0)
       .edges(">Z").fillet(2.5).edges("<Z").fillet(1.0))
arm = arm.union(pod)
holes = []
arm_snaps = []
for (u, v) in ARM_BOLTS:
    holes.append(cylz(u, v, -1, 30, M3))
    arm_snaps += [[u, v, Z0], [u, v, PROF(u)[1]]]
holes.append(box(U_ROOT - 4, R_MOTOR, -4, 4, 6, 11))
holes.append(cylz(R_MOTOR, 0, -1, 30, 12))
arm_snaps.append([R_MOTOR, 0, POD_TOP])
for s in (8.0, 9.5):
    for sx in (-1, 1):
        for sy in (-1, 1):
            holes.append(cylz(R_MOTOR + sx * s, sy * s, -1, 30, 3.2))
            holes.append(cylz(R_MOTOR + sx * s, sy * s, -1, POD_TOP - 4, 6.2))
            arm_snaps.append([R_MOTOR + sx * s, sy * s, POD_TOP])
for (u, v) in LEG_SCREWS:
    top = PROF(u)[1]
    holes.append(cylz(u, v, -1, 30, M3))
    holes.append(cylz(u, v, top - 3, 30, 6.2))
    arm_snaps += [[u, v, top - 3], [u, v, Z0]]
arm_local = cut_all(arm, holes)


# ---------------------------------------------------------------- leg: taller, 10 mm PETG blade, TPU foot pad
def bez(p0, p1, p2, n=14):
    t = np.linspace(0, 1, n)[:, None]
    p0, p1, p2 = map(np.array, (p0, p1, p2))
    return ((1 - t) ** 2 * p0 + 2 * (1 - t) * t * p1 + t ** 2 * p2).tolist()


shoe = box(100, 130, -12, 12, 0, Z0).edges("|Z").fillet(4)
outline = [(101, 2.5), (129, 2.5)] + bez((129, 2.5), (138, -32), (149, FOOT_Z + 8))[1:] + [(149, FOOT_Z + 6), (124, FOOT_Z + 6)] \
    + bez((125, FOOT_Z + 8), (108, -30), (101, 2.5))[1:-1]
blade = cq.Workplane("XZ").polyline([tuple(p) for p in outline]).close().extrude(5, both=True)
foot = (cq.Workplane("YZ").workplane(offset=121).polyline([(-5, FOOT_Z + 10), (5, FOOT_Z + 10), (8, FOOT_Z + 6), (8, FOOT_Z),
                                                           (-8, FOOT_Z), (-8, FOOT_Z + 6)]).close().extrude(32))
leg = union_all([shoe, blade, foot])
leg_snaps = []
for (u, v) in LEG_SCREWS:
    leg = leg.cut(cylz(u, v, -1, Z0 + 1, M3)).cut(hexz(u, v, -0.5, 2.5))
    leg_snaps += [[u, v, Z0], [u, v, 0]]
leg_local = leg
pad = box(120, 154, -9.5, 9.5, PAD_Z, FOOT_Z + 4).edges("|X").fillet(3)
pad = pad.cut(box(121, 153, -8.2, 8.2, FOOT_Z, FOOT_Z + 5))
foot_local = pad


# ---------------------------------------------------------------- canopy (rain lips over the side vents)
def se_wire(z, dims, inset=0.0):
    af, ar, b = dims
    pts = superellipse(af - inset, ar - inset, b - inset, N=64)
    edge = cq.Edge.makeSpline([cq.Vector(x, y, z) for x, y in pts], periodic=True)
    return cq.Wire.assembleEdges([edge])


def wall_y(x, z):
    af, ar, b = can_dims(z)
    a, n = (af, 2.0) if x >= 0 else (ar, 2.6)
    return b * max(0.0, 1 - (abs(x) / a) ** n) ** (1 / 2.2)


outer = W(cq.Solid.makeLoft([se_wire(CAN_Z0, CAN_BASE), se_wire(CAN_Z1, CAN_TOP)], False))
zi0, zi1 = CAN_Z0 - 2, CAN_Z1 - CAN_T
inner = W(cq.Solid.makeLoft([se_wire(zi0, can_dims(zi0), CAN_T), se_wire(zi1, can_dims(zi1), CAN_T)], False))
canopy = outer.cut(inner)
bosses = union_all([cylz(x, y, CAN_Z0, CAN_Z1 - 0.5, 8) for x, y in BOSSES]).intersect(outer)
canopy = canopy.union(bosses)
VENTS = (-30, -18, -6, 6, 18)
lips = []
for x in VENTS:
    for s in (-1, 1):
        yw = wall_y(x, 60.0)
        y0, y1 = (yw - 2.0, yw + 4.0) if s > 0 else (-yw - 4.0, -yw + 2.0)
        lips.append(box(x - 4, x + 4, y0, y1, 59.0, 61.0))
canopy = canopy.union(union_all(lips))
holes = []
for x, y in BOSSES:
    holes += [cylz(x, y, CAN_Z0 - 1, CAN_Z1 + 1, M3), cylz(x, y, CAN_Z1 - 2.5, CAN_Z1 + 1, 6.5)]
for x in (GPS_X - 10, GPS_X + 10):
    holes.append(cylz(x, 0, CAN_Z0, CAN_Z1 + 1, M3))
holes.append(cylz(GPS_X, 0, CAN_Z0, CAN_Z1 + 1, 9))
add_snap("canopy", [[x, y, CAN_Z1 - 2.5] for x, y in BOSSES] + [[x, 0, CAN_Z1] for x in (GPS_X - 10, GPS_X + 10)])
for x in VENTS:
    for s in (-1, 1):
        y0, y1 = (24, 60) if s > 0 else (-60, -24)
        holes.append(box(x - 2, x + 2, y0, y1, 42, 58))
canopy = cut_all(canopy, holes)


# ---------------------------------------------------------------- GPS mast + GPS pod on top
def rsq_wire(cx, z, half, r, n=6):
    pts = []
    for (sx, sy, a0) in ((1, -1, -90), (1, 1, 0), (-1, 1, 90), (-1, -1, 180)):
        for k in range(n + 1):
            a = math.radians(a0 + 90 * k / n)
            pts.append(cq.Vector(cx + sx * (half - r) + r * math.cos(a), sy * (half - r) + r * math.sin(a), z))
    return cq.Wire.makePolygon(pts, close=True)


mast = W(cq.Solid.makeLoft([rsq_wire(GPS_X, CAN_Z1, 17, 9), rsq_wire(GPS_X, CAN_Z1 + 5, 14, 7)], False))
mast = mast.union(cylz(GPS_X, 0, CAN_Z1 + 4, ZG - 3, 14))
mast = mast.union(W(cq.Solid.makeLoft([rsq_wire(GPS_X, ZG - 5, 10, 6), rsq_wire(GPS_X, ZG, 15, 8)], False)))
mast = cut_all(mast, [cylz(GPS_X, 0, CAN_Z1 - 1, ZG + 1, 8.5)] +
               [cylz(x, 0, CAN_Z1 - 1, CAN_Z1 + 6, M3) for x in (GPS_X - 10, GPS_X + 10)] +
               [cylz(x, 0, CAN_Z1 + 2.5, CAN_Z1 + 6, 6.4) for x in (GPS_X - 10, GPS_X + 10)] +
               [cylz(x, 0, ZG - 6, ZG + 1, 2.7) for x in (GPS_X - 10, GPS_X + 10)])
add_snap("gps_mast", [[x, 0, CAN_Z1 + 2.5] for x in (GPS_X - 10, GPS_X + 10)] + [[x, 0, ZG] for x in (GPS_X - 10, GPS_X + 10)])
gps_pod = W(cq.Solid.makeLoft([rsq_wire(GPS_X, ZG, 15, 8), rsq_wire(GPS_X, ZG + 11, 15, 8)], False))
gps_pod = gps_pod.cut(box(GPS_X - 12.8, GPS_X + 12.8, -12.8, 12.8, ZG + 8, ZG + 12).edges("|Z").fillet(1.5))
gps_pod = cut_all(gps_pod, [cylz(GPS_X, 0, ZG - 1, ZG + 12, 8.5)] +
                  [cylz(x, 0, ZG - 1, ZG + 12, M3) for x in (GPS_X - 10, GPS_X + 10)])
add_snap("gps_pod", [[x, 0, ZG + 8] for x in (GPS_X - 10, GPS_X + 10)] + [[GPS_X, 0, ZG + 8]])

# ---------------------------------------------------------------- tilting camera pod: fixed mount (flange + cheeks)
flange = box(75, 114, -CHEEK_Y[1], CHEEK_Y[1], FL_Z0, 0).edges("|Z").fillet(4)
cheek_xz = [(84, FL_Z0 + 0.5), (114, FL_Z0 + 0.5), (121, -12), (121, -38), (94, -38), (86, -22)]
cheeks = []
for s in (-1, 1):
    y0, y1 = (CHEEK_Y[0], CHEEK_Y[1]) if s > 0 else (-CHEEK_Y[1], -CHEEK_Y[0])
    ck = cq.Workplane("XZ").polyline(cheek_xz).close().extrude(-(y1 - y0)).translate((0, y0, 0))
    cheeks.append(ck)
pod_mount = union_all([flange] + cheeks)
holes = []
for x, y in POD_SCREWS:
    holes += [cylz(x, y, FL_Z0 - 1, 1, M3), cylz(x, y, FL_Z0 - 1, FL_Z0 + 1.8, 6.4)]
for sl in CABLE_SLOTS:
    holes.append(sh_extrude(sbox(*sl).buffer(1.0, quad_segs=4), FL_Z0 - 1, 1))
holes.append(cyl((H + np.array([0, CHEEK_Y[0] - 1, 0])).tolist(), YH.tolist(), 5, 7.2))          # servo spline (left)
holes.append(cyl((H + np.array([0, -CHEEK_Y[1] - 1, 0])).tolist(), YH.tolist(), 5, 3.4))         # M3 pivot pin (right)
for dx in (-10.5, 10.5):                                                                           # servo ear screws
    holes.append(cyl((H + np.array([dx + 5.5, CHEEK_Y[0] - 1, 0])).tolist(), YH.tolist(), 5, 2.2))
pod_mount = cut_all(pod_mount, holes)
add_snap("pod_mount", [[x, y, FL_Z0] for x, y in POD_SCREWS] + [(H + np.array([0, s * CHEEK_Y[1], 0])).tolist() for s in (-1, 1)])

# ---------------------------------------------------------------- tilting camera pod: cradle (rotates about H)
RGB_Y, TH_Y = -14.0, 14.5
parts_c = [obox(-9.75, 0, 0, 2.5, 28, 62)]                                     # back plate
for s in (-1, 1):
    parts_c.append(obox(-2.5, 0, s * 29.75, 17, 28, 2.5))                      # side plates (hinge plates)
    parts_c.append(cyl((H + np.array([0, s * 28.5 if s > 0 else -31, 0])).tolist(), YH.tolist(), 2.5, 13))   # hinge bosses
parts_c.append(obox(3.75, 13.0, TH_Y, 24.5, 2.0, 27))                         # thermal clamp top + rain hood
parts_c.append(obox(-3.25, -13.0, TH_Y, 10.5, 2.0, 27))                       # thermal clamp bottom
rgb_holes = []
for a in (-6.25, 6.25):
    for yy in (-10.5, 10.5):
        P = pod_point(-8.5, a, RGB_Y + yy)
        parts_c.append(cyl(P.tolist(), D.tolist(), 3.5, 4.8))                   # standoffs to the camera board
        rgb_holes.append(P)
cradle = union_all(parts_c)
holes = [obox(-9.75, 0, TH_Y, 4, 9, 13)]                                       # USB-C plug opening behind the thermal core
for P in rgb_holes:
    holes.append(cyl((P - 4 * D).tolist(), D.tolist(), 9, 1.8))
for s in (-1, 1):
    holes.append(cyl((H + np.array([0, -32 if s < 0 else 27, 0])).tolist(), YH.tolist(), 6, 3.0))
cradle = cut_all(cradle, holes)
add_snap("camera_cradle", [P.tolist() for P in rgb_holes] + [(H + np.array([0, s * 31, 0])).tolist() for s in (-1, 1)])

# ---------------------------------------------------------------- battery tray (slide in from the back) + TPU latch
tray = box(TR_X0, TR_X1, -TR_Y, TR_Y, -T_TOP, 0)                                                  # top plate
tray = tray.union(box(-100, TR_X0 + 1, -53, -30, -T_TOP, 0))                                     # XT60 holder arm
for s in (-1, 1):
    y0, y1 = (TR_Y - WALL, TR_Y) if s > 0 else (-TR_Y, -TR_Y + WALL)
    tray = tray.union(box(TR_X0, TR_X1, y0, y1, TR_FLOOR[0], 0))                                 # side walls
tray = tray.union(box(TR_X1 - WALL, TR_X1, -TR_Y, TR_Y, TR_FLOOR[0], 0))                         # front stop
tray = tray.union(box(TR_X0 - 8, TR_X1, -TR_Y, TR_Y, TR_FLOOR[0], TR_FLOOR[1]).cut(
    box(TR_X0 - 9, TR_X1 - 12, -14, 14, TR_FLOOR[0] - 1, TR_FLOOR[1] + 1)).cut(
    box(TR_X0 + 12, TR_X1 - 12, -TR_Y + 7, -16, TR_FLOOR[0] - 1, TR_FLOOR[1] + 1)).cut(
    box(TR_X0 + 12, TR_X1 - 12, 16, TR_Y - 7, TR_FLOOR[0] - 1, TR_FLOOR[1] + 1)))                # floor with windows
tray = tray.union(box(TR_X0 - 8, TR_X0, -14, 14, TR_FLOOR[0], TR_FLOOR[1]))                    # latch seat
# lighten the top plate and the side walls
top_poly = sbox(TR_X0 + 6, -TR_Y + 6, TR_X1 - 6, TR_Y - 6)
keep_t = [Point(x, y).buffer(7) for x, y in TRAY_SCREWS] + [LineString([(TR_X0, 0), (TR_X1, 0)]).buffer(4),
          LineString([(0, -TR_Y), (0, TR_Y)]).buffer(4)]
for p_ in lighten(top_poly, keep_t, min_area=200):
    tray = tray.cut(sh_extrude(p_, -T_TOP - 1, 1))
nwin = 4
span = (TR_X1 - 8) - (TR_X0 + 8)
for k in range(nwin):
    xa = TR_X0 + 8 + k * span / nwin + 4
    xb = TR_X0 + 8 + (k + 1) * span / nwin - 4
    win = box(xa, xb, -TR_Y - 1, TR_Y + 1, TR_FLOOR[1] + 7, -T_TOP - 7).edges("|Y").fillet(3)
    tray = tray.cut(win)
cage = box(-100, -82, -53, -36, -14, -T_TOP).cut(box(-98.5, -83.5, -51.5, -37.5, -15, -T_TOP - 1))
tray = tray.union(cage)
holes = [cylz(-91, -44.5, -T_TOP - 2, 1, 14)]
for x, y in TRAY_SCREWS:
    holes += [cylz(x, y, -T_TOP - 1, 1, M3), cylz(x, y, -T_TOP - 1, -T_TOP + 2.2, 6.2)]
for yy in (-7, 7):
    holes.append(cylz(TR_X0 - 4, yy, TR_FLOOR[0] - 1, TR_FLOOR[1] + 1, M3))
tray = cut_all(tray, holes)
add_snap("battery_tray", [[x, y, 0] for x, y in TRAY_SCREWS] + [[x, y, -T_TOP] for x, y in TRAY_SCREWS])
latch = union_all([box(TR_X0 - 8, TR_X0 - 1, -12, 12, TR_FLOOR[1], TR_FLOOR[1] + 2.5),
                   box(B_X0 - 4, B_X0 - 0.7, -12, 12, TR_FLOOR[1] + 2.5, TR_FLOOR[1] + 15),
                   box(TR_X0 - 8, B_X0 - 4, -12, 12, TR_FLOOR[1] + 12.5, TR_FLOOR[1] + 15)])
latch = cut_all(latch, [cylz(TR_X0 - 4, yy, TR_FLOOR[1] - 1, TR_FLOOR[1] + 3.5, M3) for yy in (-7, 7)])
add_snap("battery_latch", [[TR_X0 - 4, yy, TR_FLOOR[1] + 2.5] for yy in (-7, 7)])

# ---------------------------------------------------------------- assembly of printed parts
parts = {"lower_plate": low, "upper_plate": up, "canopy": canopy, "gps_mast": mast, "gps_pod": gps_pod,
         "pod_mount": pod_mount, "camera_cradle": cradle, "battery_tray": tray, "battery_latch": latch}
part_base = {k: k for k in parts}
for name, th in ARMS.items():
    parts["arm_" + name] = rotz(arm_local, th)
    part_base["arm_" + name] = "arm"
    add_snap("arm_" + name, [rot3(p, th) for p in arm_snaps])
    parts["leg_" + name] = rotz(leg_local, th)
    part_base["leg_" + name] = "leg"
    add_snap("leg_" + name, [rot3(p, th) for p in leg_snaps])
    parts["foot_" + name] = rotz(foot_local, th)
    part_base["foot_" + name] = "foot"
TILT_PRINTED = ["camera_cradle"]

# ---------------------------------------------------------------- bought parts (reference geometry)
refs = {}


def ref(name, w, label, group="parts", color="#4a4f57", cat=None, mass=0.0):
    refs[name] = dict(w=w, label=label, group=group, color=color, cat=cat or name, mass=mass)


for name, th in ARMS.items():
    mx, my = rot2(R_MOTOR, 0, th)
    n = MOTOR_NO[name]
    ref(f"motor_{name}", cylz(mx, my, POD_TOP, POD_TOP + 20, 33).union(cylz(mx, my, POD_TOP + 20, POD_TOP + 26, 5)),
        f"Motor {n} ({'front' if name[0]=='F' else 'rear'}-{'left' if name[1]=='L' else 'right'}, spins {SPIN[n]})",
        color="#9aa1a9", cat="motor", mass=55)
    ref(f"prop_{name}", cylz(mx, my, POD_TOP + 24, POD_TOP + 25, 178), "7-inch propeller", group="props",
        color="#9fd0ff", cat="prop", mass=12)
for (x, y) in stack_pts:
    ref(f"standoff_{x:+.0f}_{y:+.0f}", cylz(x, y, Z0, ZU0, 5.2), "Stack standoffs + rubber grommets", color="#c2c7cc",
        cat="standoff", mass=1)
ref("esc", box(-18, 18, -18, 18, 8, 13), "SpeedyBee BLHeli_S 55 A 4-in-1 ESC (stack)", color="#1f6f4a", mass=14)
ref("fc", box(-18, 18, -18, 18, 17, 22), "SpeedyBee F405 V4 flight controller, ArduPilot (stack)", color="#1d5fa8", mass=9)
ref("bec", box(28, 44, 6, 14, 4, 8), "Pololu D36V28F5 5 V regulator for the Pi", color="#7a4fb0", mass=3)
ref("receiver", box(-54, -34, -6, 6, 4, 9), "RadioMaster RP1 V2 ExpressLRS receiver", color="#b0503f", mass=2)
ref("capacitor", cyl((-20, -14, 12), (-1, 0, 0), 20, 10), "Low-ESR capacitor 35 V 1000 uF (comes with the stack)", color="#20242a",
    mass=6)
ref("battery", box(B_X0, B_X1, -BW / 2, BW / 2, B_Z0, B_Z1), "6S2P Li-ion pack, Molicel P45B, 9000 mAh (about 880 g)",
    color="#2f5fb0", mass=880)
sw = union_all([box(STRAP_SLOT_X[0] + 0.5, STRAP_SLOT_X[1] - 0.5, -STRAP_SLOT_Y[1] + 0.6, STRAP_SLOT_Y[1] - 0.6, Z0, Z0 + 1.5),
                box(STRAP_SLOT_X[0] + 0.5, STRAP_SLOT_X[1] - 0.5, STRAP_SLOT_Y[0] + 0.4, STRAP_SLOT_Y[0] + 1.9, TR_FLOOR[0] - 1.5, Z0 + 1.5),
                box(STRAP_SLOT_X[0] + 0.5, STRAP_SLOT_X[1] - 0.5, -STRAP_SLOT_Y[0] - 1.9, -STRAP_SLOT_Y[0] - 0.4, TR_FLOOR[0] - 1.5, Z0 + 1.5),
                box(STRAP_SLOT_X[0] + 0.5, STRAP_SLOT_X[1] - 0.5, -STRAP_SLOT_Y[0] - 1.9, STRAP_SLOT_Y[0] + 1.9, TR_FLOOR[0] - 1.5, TR_FLOOR[0])])
ref("strap", sw, "Backup battery strap, 10 mm (the TPU latch is the main lock)", color="#d24a3a", mass=8)
ref("xt60", box(-98, -84, -51, -38, -40, -5), "XT60 pair: drone lead held in the tray, battery plugs in from below",
    color="#e3c533", mass=10)
ref("pi_board", box(-46.5, 38.5, -28, 28, 36, 37.6), "Raspberry Pi 5 (4 GB) + Active Cooler", color="#2d8a4e", cat="pi", mass=40)
ref("pi_ports", box(-48.5, -27.5, -26, 26, 37.6, 53.6), "Raspberry Pi 5 (4 GB) + Active Cooler", color="#b8bec5", cat="pi", mass=7)
ref("pi_cooler", box(-22, 14, -24, 16, 37.6, 46.6), "Raspberry Pi 5 (4 GB) + Active Cooler", color="#5d6670", cat="pi", mass=20)
for (x, y) in PI_HOLES:
    ref(f"pi_standoff_{x:+.0f}_{y:+.0f}", cylz(x, y, ZU1, 36, 5), "M2.5 x 8 mm standoffs for the Pi", color="#c9a24a",
        cat="pi_standoff", mass=1)
PIN1_X = 38.5 - 7.1
HDR_TOP = 46.0
ref("pi_header", box(PIN1_X - 2.54 * 19 - 1.27, PIN1_X + 1.27, 22.5, 27.0, 37.6, HDR_TOP), "Pi GPIO header (power + MAVLink wires plug on here)",
    color="#202020", cat="header")
# cameras in the cradle (built at TILT0)
cam = obox(-4.5, 0, RGB_Y, 1, 24, 25).union(cyl(pod_point(-4, 0, RGB_Y).tolist(), D.tolist(), 10, 8.5))
ref("camera", cam, "Pi Camera Module 3 Wide (colour), in the tilting pod", color="#2d8a4e", mass=4)
th_cam = obox(0.5, 0, TH_Y, 18, 24, 26).union(cyl(pod_point(9.5, 0, TH_Y).tolist(), D.tolist(), 4, 10))
ref("thermal_cam", th_cam, "Topdon TC001 thermal camera (256x192, radiometric), USB-C to the Pi", color="#e07b39", mass=20)
TILT_REFS = ["camera", "thermal_cam"]
servo = box(H[0] - 5.5, H[0] + 17.5, CHEEK_Y[1], CHEEK_Y[1] + 12, H[2] - 11.25, H[2] + 11.25)
servo = servo.union(box(H[0] - 10.5, H[0] + 22.5, CHEEK_Y[1], CHEEK_Y[1] + 2.5, H[2] - 1.5, H[2] + 1.5))
ref("servo", servo, "Sealed metal-gear micro servo: tilts the pod 30-90 degrees (ArduPilot mount tilt)", color="#3d3f8f", mass=12)
ref("gps", box(GPS_X - 12.5, GPS_X + 12.5, -12.5, 12.5, ZG + 8, ZG + 16), "Matek M10Q-5883 GPS + compass, on the mast",
    color="#cfd3d8", mass=12)
ref("strobe", cylz(45, 0, CAN_Z1, CAN_Z1 + 4, 16).union(cylz(45, 0, CAN_Z1 + 4, CAN_Z1 + 10, 12)),
    "Clip-on anti-collision strobe (own battery, no wiring)", color="#f2f2f2", mass=15)
for s in (-1, 1):
    ref(f"rx_antenna_{s}", cyl((-97, 0, 10), (-9, s * 22, -8), math.sqrt(81 + 484 + 64), 1.8),
        "ExpressLRS T-antenna", color="#e8e8e8", cat="rx_antenna", mass=1)
# FPV add-on
ref("fpv_cam", box(72, 91, -9.5, 9.5, 4.5, 23.5), "FPV camera, 19 mm (add-on)", group="fpv", color="#3a3a3a", mass=8)
ref("vtx", box(30, 46, -16, 0, 4, 10), "Analog video transmitter (add-on)", group="fpv", color="#8a6d1f", mass=8)
va = np.array([0, -0.8, -0.6])
ref("vtx_antenna", cyl((5, -49, 14), va.tolist(), 38, 8), "5.8 GHz antenna (add-on)", group="fpv", color="#cc5522", mass=8)

# ---------------------------------------------------------------- wiring
RED, BLK, YEL, GRN, BLU, WHT, ORG, GRY, BRN = "#e53935", "#1b1b1b", "#fdd835", "#43a047", "#1e88e5", "#f5f5f5", "#fb8c00", "#9e9e9e", "#6d4c41"
CONN = []


def conn(cid, step, group, title, frm, to, path, wires, note="", tilt_n=0):
    CONN.append(dict(id=cid, step=step, group=group, title=title, frm=frm, to=to, path=path, wires=wires, note=note, tilt_n=tilt_n))


def wire(name, color, r=0.55, off=(0, 0, 0), start=None, end=None):
    return dict(name=name, color=color, r=r, off=list(off), start=start, end=end)


def L(p):
    return [round(float(c), 2) for c in p]


for name, th in ARMS.items():
    n = MOTOR_NO[name]
    sx = 1 if math.cos(math.radians(th)) > 0 else -1
    sy = 1 if math.sin(math.radians(th)) > 0 else -1
    local = [[R_MOTOR, 0, POD_TOP], [R_MOTOR, 0, 13], [R_MOTOR - 7, 0, 8.5], [U_ROOT, 0, 8.5], [31, 0, 9.5]]
    path = [rot3(p, th) for p in local] + [[sx * 12, sy * 19.5, 13.8], [sx * 9, sy * 16.5, 13.2]]
    perp = rot3([0, 1, 0], th)
    ws = [wire(f"phase {k+1}", c, 0.75, off=[perp[0] * (k - 1) * 1.8, perp[1] * (k - 1) * 1.8, 0],
               end=[sx * (6 + 3 * k), sy * 16.5, 13.2]) for k, c in enumerate(("#5a5a5a", "#3b3b3b", "#777777"))]
    conn(f"motor_{name}", 1, "parts", f"Motor {n} to ESC",
         f"Motor {n} ({'front' if name[0]=='F' else 'rear'}-{'left' if name[1]=='L' else 'right'})",
         f"ESC motor pads M{n}", path, ws,
         note="Thread the 3 motor wires through the tunnel inside the arm BEFORE bolting the arm on. "
              "Any order of the 3 wires works; if the motor spins the wrong way, reverse it in ArduPilot or swap two wires.")
XT = np.array([-91.0, -44.5])
conn("battery_lead", 2, "parts", "Battery lead to ESC", "XT60 in the tray holder (12 AWG lead)", "ESC battery pads",
     [[-15, 0, 13.6], [-22, 0, 16], [-58, -6, 17], [-72, -26, 12], [-88, -40, 4], [XT[0], XT[1], -2], [XT[0], XT[1], -6]],
     [wire("+ (red)", RED, 1.15, off=[2.5, 2.5, 0], start=[-15, 5, 13.2], end=[XT[0] + 2.5, XT[1] + 2.5, -6]),
      wire("- (black)", BLK, 1.15, off=[-2.5, -2.5, 0], start=[-15, -5, 13.2], end=[XT[0] - 2.5, XT[1] - 2.5, -6])],
     note="Solder the XT60 lead to the big + and - pads on the ESC, then run it down behind the plates into the holder at the back right of the battery tray. Red to +, black to -.")
conn("capacitor", 2, "parts", "Capacitor across battery pads", "Capacitor", "ESC battery pads",
     [[-15, 0, 13.8], [-18, -8, 13.8], [-19.5, -12, 12.5], [-20, -14, 12]],
     [wire("+ leg", RED, 0.5, off=[0, 1.6, 0], start=[-15, 5, 13.2], end=[-20, -12.5, 12]),
      wire("- leg (stripe)", BLK, 0.5, off=[0, -1.6, 0], start=[-15, -5, 13.2], end=[-20, -15.5, 12])],
     note="Absorbs voltage spikes on 6S. Mind the polarity: the striped side is minus.")
conn("esc_fc", 3, "parts", "ESC to flight controller", "ESC 8-pin connector", "FC ESC connector",
     [[18, 0, 11], [21.5, 0, 12], [21.5, 0, 18.5], [18, 0, 19.5]],
     [wire("VBAT / GND / current / telemetry / M1-M4 signals", c, 0.45, off=[0, (k - 1.5) * 1.0, 0])
      for k, c in enumerate((RED, BLK, YEL, WHT))],
     note="Plug-in cable that comes with the SpeedyBee stack. It powers the flight controller and carries the 4 motor signals.")
conn("receiver", 4, "parts", "Receiver to flight controller", "ExpressLRS receiver", "FC UART (RC input)",
     [[-17, -8, 22.3], [-21, -8, 20], [-30, -3, 11], [-34, 0, 7]],
     [wire(n_, c, 0.45, off=[0, (k - 1.5) * 1.3, 0]) for k, (n_, c) in
      enumerate((("5 V", RED), ("GND", BLK), ("RX TX -> FC RX", YEL), ("RX RX <- FC TX", GRN)))],
     note="TX goes to RX and RX to TX. For MAVLink telemetry over ELRS, set the receiver's serial protocol to MAVLink and that UART to MAVLink 2.")
conn("rx_antenna", 4, "parts", "Receiver antenna", "ExpressLRS receiver", "T-antenna at the tail",
     [[-54, 0, 7], [-75, 0, 10], [-97, 0, 10]], [wire("coax", "#d9d9d9", 0.7)],
     note="Keep the antenna tips away from the Pi and its USB cables, pointing out the back.")
conn("gps", 5, "parts", "GPS + compass to flight controller", "M10 GPS (top of the mast)", "FC UART (GPS) + I2C",
     [[-17, 10, 22.3], [-17, 10, 24], [-17, 10, 29], [-22, 10, 31], [-44, 6, 32], [-52, 0, 38], [-57, 0, 56],
      [GPS_X, 0, 66], [GPS_X, 0, 74], [GPS_X, 0, ZG - 10], [GPS_X, 0, ZG + 8]],
     [wire(n_, c, 0.4, off=[0, (k - 2.5) * 0.85, 0]) for k, (n_, c) in
      enumerate((("5 V", RED), ("GND", BLK), ("GPS TX -> FC RX", YEL), ("GPS RX <- FC TX", GRN), ("SDA (compass)", BLU),
                 ("SCL (compass)", WHT)))],
     note="Runs up behind the Pi, through the canopy and up inside the mast. The mast keeps the GPS 5-10 cm away from the Pi's USB noise. Arrow on the GPS points forward.")
conn("bec_in", 6, "parts", "Pi power regulator input", "ESC battery pads", "Regulator input (6S)",
     [[-15, 0, 14.8], [-20, 10, 14.5], [-20, 22, 11], [0, 23, 11], [20, 22, 11], [25, 13, 8], [28, 10, 6]],
     [wire("+ (battery)", RED, 0.6, off=[0, 0, 0.7], start=[-15, 5, 13.2], end=[28, 8.5, 6]),
      wire("- (battery)", BLK, 0.6, off=[0, 0, -0.7], start=[-15, -5, 13.2], end=[28, 11.5, 6])],
     note="The Pi needs its own clean 5 V supply. Do not power it from the flight controller.")
conn("bec_out", 7, "parts", "Regulator 5 V to Raspberry Pi", "Regulator 5 V output", "Pi GPIO pin 4 (5 V) and pin 6 (GND)",
     [[44, 10, 6], [47, 10, 12], [30, 17, 16], [20, 17, 22], [18.5, 12, 23.5], [18.5, 12, 29], [22, 31, 34], [25, 31, 42], [27, 28, 46.5],
      [27.6, 25.8, HDR_TOP]],
     [wire("5 V -> pin 4", RED, 0.6, off=[0, 0, 0.7], start=[44, 8.5, 6], end=[PIN1_X - 2.54, 25.77, HDR_TOP]),
      wire("GND -> pin 6", BLK, 0.6, off=[0, 0, -0.7], start=[44, 11.5, 6], end=[PIN1_X - 2 * 2.54, 25.77, HDR_TOP])],
     note="Set and check the regulator output (5.0-5.1 V) before connecting the Pi.")
conn("fc_pi", 8, "parts", "Flight controller to Raspberry Pi (MAVLink)", "FC UART (telemetry)",
     "Pi GPIO pins 8, 10, 14",
     [[8, 17, 22.3], [10, 17, 25], [12, 17, 30], [16, 31, 34], [19, 31, 42], [21, 28, 46.5], [21.5, 25.8, HDR_TOP]],
     [wire("FC TX -> Pi RX (pin 10)", YEL, 0.4, off=[0, 0, 0.8], end=[PIN1_X - 4 * 2.54, 25.77, HDR_TOP]),
      wire("FC RX <- Pi TX (pin 8)", GRN, 0.4, off=[0, 0, 0], end=[PIN1_X - 3 * 2.54, 25.77, HDR_TOP]),
      wire("GND -> pin 14", BLK, 0.4, off=[0, 0, -0.8], end=[PIN1_X - 6 * 2.54, 25.77, HDR_TOP])],
     note="This is how your Python code talks to the drone: it reads position and attitude, sends detections and asks for the pod angle. In ArduPilot set the UART to MAVLink 2 (SERIALx_PROTOCOL = 2).")
# cameras: the first tilt_n points of each path sit on the cradle and rotate with it
cradle_rib = [pod_point(-4.5, -12.5, RGB_Y), pod_point(-6.5, -15.5, RGB_Y), pod_point(-12, -14.5, RGB_Y), pod_point(-13, -5, RGB_Y),
              pod_point(-13, 0, RGB_Y - 4)]
rib_fixed = [[84.0, -20, -9], [80, -19.5, -2], [80, -19.5, 4], [81, -15, 14], [82.5, -12.5, 20], [82.5, -12.5, 26], [82.5, -12.5, 30],
             [70, -12, 32], [50, -11, 33], [41.5, -11, 35], [41.5, -11, 39.5], [36, -11, 39.2], [33, -11, 38.6]]
conn("camera", 9, "parts", "Colour camera ribbon to Raspberry Pi", "Camera Module 3 Wide (tilting pod)", "Pi 5 camera connector",
     [L(p) for p in cradle_rib] + rib_fixed, [wire("ribbon (22-pin to 15-pin), 30 cm", "#efe6d0", 1.4)], tilt_n=len(cradle_rib),
     note="Leave a soft loop of ribbon behind the pod so it bends gently when the pod tilts; it then goes up through the right slot in the pod flange, between the plates and through the slot in the upper plate. A worn ribbon is the most likely failure here, so check it now and then.")
cradle_usb = [pod_point(-8.5, 0, TH_Y), pod_point(-12, 0, TH_Y), pod_point(-13.5, 0, TH_Y + 6), pod_point(-13, 0, 22)]
usb_fixed = [[84.0, 20, -9], [80, 19.5, -2], [80, 19.5, 4], [81, 15, 14], [82.5, 12.5, 20], [82.5, 12.5, 26], [80, 14, 31], [62, 30, 33],
             [30, 33, 38], [-10, 33, 40], [-40, 31, 43], [-51, 29, 46], [-50.5, 12, 46], [-50, 6, 46], [-49, 4, 46]]
conn("thermal_usb", 10, "parts", "Thermal camera USB to Raspberry Pi", "Topdon TC001 (USB-C)", "Pi 5 USB 2.0 port (black)",
     [L(p) for p in cradle_usb] + usb_fixed, [wire("thin USB-C to USB-A cable", "#2b2b2b", 1.5)], tilt_n=len(cradle_usb),
     note="Use a black USB 2.0 port, not a blue USB 3 port: USB 3 noise can knock out the GPS and the 2.4 GHz radio link. "
          "A thin, flexible cable with a soft loop at the pod lets it tilt freely. The camera draws about 0.35 W from the Pi.")
srv_top = [H[0] + 14, CHEEK_Y[1] + 6, H[2] + 11.5]
conn("servo", 11, "parts", "Tilt servo to flight controller", "Pod tilt servo", "FC 5 V + spare PWM output (mount tilt)",
     [srv_top, [112, 37, -6], [104, 36.5, 0], [100, 36, 6], [88, 28, 11], [70, 15, 12], [50, 14, 13], [30, 13, 15], [20, 12, 18.5],
      [16, 12, 19.6]],
     [wire(n_, c, 0.4, off=[0, 0, (k - 1) * 0.85]) for k, (n_, c) in enumerate((("GND", BRN), ("5 V", RED), ("signal", ORG)))],
     note="In ArduPilot set the servo output to 'Mount1 Tilt' (SERVOx_FUNCTION = 7) and MNT1_TYPE = 1 (servo). "
          "Missions and the Pi then set the angle; the mechanical stop keeps it between 30 and 90 degrees so the props never get in view.")
conn("battery_plug", 12, "parts", "Battery (plug in last)", "Battery", "XT60 under the holder",
     [[B_X0 - 0.5, -27, -14], [B_X0 - 6, -30, -30], [XT[0], -36, -46], [XT[0], XT[1], -46], [XT[0], XT[1], -40]],
     [wire("+", RED, 1.15, off=[0, 2.5, 0], end=[XT[0] + 2.5, XT[1], -40]), wire("-", BLK, 1.15, off=[0, -2.5, 0], end=[XT[0] - 2.5, XT[1], -40])],
     note="Slide the pack in from the back until the TPU latch clicks, plug in last, then add the backup strap. Props off on the bench.")
conn("fpv_cam", 13, "fpv", "FPV camera to flight controller (add-on)", "FPV camera", "FC camera pads (OSD)",
     [[72, 0, 14], [60, 3, 16], [30, 3, 17], [21, 4, 19], [18, 5, 19.5]],
     [wire(n_, c, 0.4, off=[0, (k - 1) * 1.2, 0]) for k, (n_, c) in enumerate((("5 V", RED), ("GND", BLK), ("video", ORG)))],
     note="Video goes through the flight controller so ArduPilot can draw the on-screen display.")
conn("fc_vtx", 14, "fpv", "Flight controller to video transmitter (add-on)", "FC VTX pads", "Video transmitter",
     [[8, -16.5, 22.3], [10, -21, 20], [14, -22, 16], [26, -14, 11], [30, -10, 7]],
     [wire(n_, c, 0.45, off=[0, (k - 1) * 1.2, 0]) for k, (n_, c) in enumerate((("VTX power", RED), ("GND", BLK), ("video", ORG)))],
     note="Check the voltage your VTX accepts before powering it.")
conn("vtx_antenna", 14, "fpv", "VTX antenna (add-on)", "Video transmitter", "Antenna on the right side",
     [[34, -16, 7], [26, -24, 10], [15, -36, 12], [6, -46, 14], [5, -49, 14]], [wire("coax", "#d9d9d9", 0.7)],
     note="Never power the VTX without its antenna attached.")


def chaikin(pts, it=2, keep=0):
    pts = np.array(pts, float)
    for _ in range(it):
        out = [pts[0]]
        for a, b in zip(pts[:-1], pts[1:]):
            out += [0.75 * a + 0.25 * b, 0.25 * a + 0.75 * b]
        out.append(pts[-1])
        pts = np.array(out)
    return pts


for c in CONN:
    for w_ in c["wires"]:
        p = np.array(c["path"], float) + np.array(w_["off"])
        if w_["start"] is not None:
            p[0] = w_["start"]
        if w_["end"] is not None:
            p[-1] = w_["end"]
        if c["tilt_n"]:
            # keep the raw points: the viewer rotates the first tilt_n about the hinge, then smooths
            w_["pts"] = np.round(p, 2).tolist()
            w_["raw"] = True
        else:
            w_["pts"] = np.round(chaikin(p), 2).tolist()

# ---------------------------------------------------------------- exports + checks
import trimesh


def export_stl(w, path, tol=0.05, ang=0.2):
    cq.exporters.export(w, path, tolerance=tol, angularTolerance=ang)


def bbox_norm(w):
    bb = w.val().BoundingBox()
    return w.translate((-(bb.xmin + bb.xmax) / 2, -(bb.ymin + bb.ymax) / 2, -bb.zmin))


PRINT = {
    "lower_plate": (low, lambda w: w, 1, "PETG", "Flat on the bed, nut pockets up. No supports."),
    "upper_plate": (up, lambda w: w, 1, "PETG", "Flat on the bed, nut pockets facing up. No supports."),
    "arm": (arm_local, lambda w: w, 4, "PETG", "Flat side down. 4 walls, 15% gyroid. The wire tunnel bridges fine."),
    "leg": (leg_local, lambda w: w.rotate((0, 0, 0), (1, 0, 0), 90), 4, "PETG",
            "On its side (blade flat on the bed) so the layers run along the blade: much stronger when it bends sideways. 4 walls."),
    "foot": (foot_local, lambda w: w.rotate((0, 0, 0), (1, 0, 0), 180), 4, "TPU 95A",
             "TPU, sole on the bed, 3 walls, 20% infill. Pushes onto the leg's foot; a drop of glue keeps it there."),
    "canopy": (canopy, lambda w: w.rotate((0, 0, 0), (1, 0, 0), 180), 1, "PETG",
               "Upside down (flat top on the bed). The rain lips need small supports, or print them as tree supports."),
    "gps_mast": (mast, lambda w: w, 1, "PETG", "Base on the bed, 4 walls. No supports."),
    "gps_pod": (gps_pod, lambda w: w, 1, "PETG", "Base on the bed."),
    "pod_mount": (pod_mount, lambda w: w.rotate((0, 0, 0), (1, 0, 0), 180), 1, "PETG",
                  "Flange flat on the bed, cheeks pointing up. No supports."),
    "camera_cradle": (cradle, lambda w: w.rotate((0, 0, 0), (0, 1, 0), -TILT0), 1, "PETG",
                      "Back plate flat on the bed, side plates up. The rain hood needs a small support."),
    "battery_tray": (tray, lambda w: w.rotate((0, 0, 0), (1, 0, 0), 180), 1, "PETG",
                     "Top plate on the bed, walls up (upside down). 4 walls. The XT60 holder needs a small support."),
    "battery_latch": (latch, lambda w: w, 1, "TPU 95A", "TPU, flat base on the bed. The tongue flexes so the pack clicks in."),
}
report = {"parts": {}}
RHO = {"PETG": 1.27e-3, "TPU 95A": 1.21e-3}


def est_mass(m, mat):
    shell = min(m.volume, m.area * 1.1)
    return RHO[mat] * (shell + 0.15 * (m.volume - shell))


for n, (w, xf, q, mat, note) in PRINT.items():
    wp = bbox_norm(xf(w))
    path = f"{OUT}/stl_print/{n}.stl"
    export_stl(wp, path)
    cq.exporters.export(wp, f"{OUT}/step/{n}.step")
    m = trimesh.load(path)
    report["parts"][n] = dict(qty=q, watertight=bool(m.is_watertight), volume_cm3=round(m.volume / 1000, 2),
                              mass_g=round(est_mass(m, mat), 1), size_mm=[round(float(x), 1) for x in m.extents], note=note, mat=mat)
report["printed_total_g"] = round(sum(p["mass_g"] * p["qty"] for p in report["parts"].values()), 1)

res = {}
for lbl, E in (("PETG", 2000.0), ("PETG-CF", 3500.0)):
    AA.E = E
    r = AA.analyse(PROF)
    res[lbl] = {k: round(float(v), 2) for k, v in r.items()}
report["arm_analysis"] = res

# assembly-space meshes
asm_mesh = {}


def to_mesh(name, w):
    p = f"{OUT}/tmp_asm/{name}.stl"
    export_stl(w, p, 0.1, 0.3)
    m = trimesh.load(p)
    asm_mesh[name] = m
    return m


for n, w in parts.items():
    to_mesh(n, w)
for n, r in refs.items():
    to_mesh(n, r["w"])

# balance: centre of gravity in plan view (motors are symmetric about the origin)
tot, mom = 0.0, np.zeros(3)
for n, w in parts.items():
    base = part_base[n]
    m_g = report["parts"][base]["mass_g"]
    c = asm_mesh[n].center_mass if asm_mesh[n].is_watertight else asm_mesh[n].centroid
    tot += m_g; mom += m_g * c
for n, r in refs.items():
    if r["group"] == "fpv":
        continue
    tot += r["mass"]; mom += r["mass"] * asm_mesh[n].centroid
wire_g, wire_c = 40.0, np.array([-20.0, 0, 8.0])
tot += wire_g; mom += wire_g * wire_c
cg = mom / tot
report["mass_total_g"] = round(tot, 0)
report["cg_mm"] = cg.round(1).tolist()

# overlaps (cradle at the build tilt)
skip = {("rx_antenna_-1", "rx_antenna_1")}
overlaps = []
names = [n for n in asm_mesh if not n.startswith("prop_")]
allw = {**parts, **{k: v["w"] for k, v in refs.items()}}
for i, a in enumerate(names):
    for b in names[i + 1:]:
        if (a, b) in skip or (b, a) in skip:
            continue
        if ("standoff" in a and b in ("esc", "fc")) or ("standoff" in b and a in ("esc", "fc")):
            continue
        if {a, b} <= {"pi_board", "pi_ports", "pi_cooler", "pi_header"}:
            continue
        ba, bb_ = asm_mesh[a].bounds, asm_mesh[b].bounds
        if np.any(ba[1] < bb_[0]) or np.any(bb_[1] < ba[0]):
            continue
        try:
            vi = allw[a].intersect(allw[b]).val().Volume()
        except Exception:
            vi = -1
        if vi > 0.5 or vi < 0:
            try:
                bbi = allw[a].intersect(allw[b]).val().BoundingBox()
                loc = [round(bbi.xmin, 1), round(bbi.ymin, 1), round(bbi.zmin, 1), round(bbi.xmax, 1), round(bbi.ymax, 1), round(bbi.zmax, 1)]
            except Exception:
                loc = None
            overlaps.append([a, b, round(vi, 2), loc])
report["overlaps"] = overlaps

# tilt sweep: cradle + cameras against everything else, every 5 degrees
movers = TILT_PRINTED + TILT_REFS
others = [n for n in names if n not in movers]
sweep = []
for tilt in np.arange(TILT_MIN, TILT_MAX + 0.1, 5.0):
    dth = tilt - TILT0
    for mv in movers:
        wm = allw[mv].rotate(tuple(H.tolist()), tuple((H + YH).tolist()), dth)
        bm = wm.val().BoundingBox()
        for o in others:
            bo = asm_mesh[o].bounds
            if bm.xmax < bo[0][0] or bo[1][0] < bm.xmin or bm.ymax < bo[0][1] or bo[1][1] < bm.ymin or bm.zmax < bo[0][2] or bo[1][2] < bm.zmin:
                continue
            try:
                vi = wm.intersect(allw[o]).val().Volume()
            except Exception:
                vi = -1
            if vi > 0.3 or vi < 0:
                sweep.append([float(tilt), mv, o, round(vi, 2)])
report["tilt_sweep_hits"] = sweep

# wire collisions (skip 2.5 mm at each end; tilt wires checked at the build tilt)
hits = []
for c in CONN:
    for w_ in c["wires"]:
        pts = np.array(chaikin(w_["pts"]) if w_.get("raw") else w_["pts"])
        seg = []
        for a, b in zip(pts[:-1], pts[1:]):
            n = max(int(np.linalg.norm(b - a) / 0.8), 1)
            seg += [a + (b - a) * t for t in np.linspace(0, 1, n, endpoint=False)]
        seg = np.array(seg + [pts[-1]])
        dist0 = np.linalg.norm(seg - pts[0], axis=1)
        dist1 = np.linalg.norm(seg - pts[-1], axis=1)
        seg = seg[(dist0 > 2.5) & (dist1 > 2.5)]
        if len(seg) == 0:
            continue
        for mn, m in asm_mesh.items():
            if mn.startswith("prop_"):
                continue
            lo, hi = m.bounds
            sel = np.all((seg > lo - 0.1) & (seg < hi + 0.1), axis=1)
            if not sel.any():
                continue
            inside = m.contains(seg[sel])
            if inside.any():
                hits.append([c["id"], w_["name"], mn, int(inside.sum()), seg[sel][inside][0].round(1).tolist()])
report["wire_hits"] = hits

# geometry summary
allv = np.vstack([m.vertices for n, m in asm_mesh.items() if not n.startswith("prop_")])
report["height_mm"] = round(float(allv[:, 2].max() - allv[:, 2].min()), 1)
report["lowest_z"] = round(float(allv[:, 2].min()), 1)
report["battery_bottom_z"] = round(TR_FLOOR[0], 1)
pod_low = []
for tilt in (TILT_MIN, 45.0, TILT_MAX):
    lo = min(allw[mv].rotate(tuple(H.tolist()), tuple((H + YH).tolist()), (tilt - TILT0)).val().BoundingBox().zmin for mv in movers)
    pod_low.append([tilt, round(lo, 1)])
report["pod_lowest_z"] = pod_low
report["ground_clearance_battery_mm"] = round(TR_FLOOR[0] - PAD_Z, 1)
report["ground_clearance_pod_mm"] = round(min(p[1] for p in pod_low) - PAD_Z, 1)
fp = []
for name, th in ARMS.items():
    fp.append(rot2(137, 0, th))
report["foot_radius_mm"] = 137.0
report["foot_z"] = PAD_Z

# ---------------------------------------------------------------- viewer data
def tess(w, tol=0.12, ang=0.25):
    v, t = w.val().tessellate(tol, ang)
    return [[round(p.x, 2), round(p.y, 2), round(p.z, 2)] for p in v], [list(f) for f in t]


viewer = {"printed": [], "refs": [], "wires": [], "info": {}}
for n, w in parts.items():
    v, t = tess(w)
    base = part_base[n]
    if base in ("arm", "leg", "foot"):
        th = ARMS[n.split("_")[1]]
        ux, uy = rot2(1, 0, th)
        ex = [ux * 1.1, uy * 1.1, {"arm": 0.0, "leg": -0.9, "foot": -1.5}[base]]
    else:
        ex = {"lower_plate": [0, 0, -0.5], "upper_plate": [0, 0, 0.45], "canopy": [0, 0, 1.5], "gps_mast": [0, 0, 2.1],
              "gps_pod": [0, 0, 2.8], "pod_mount": [0.6, 0, -0.6], "camera_cradle": [1.1, 0, -1.2],
              "battery_tray": [0, 0, -1.4], "battery_latch": [-0.9, 0, -2.0]}[n]
    viewer["printed"].append(dict(name=n, base=base, v=v, t=t, explode=ex, snaps=SNAPS.get(n, []), tilt=n in TILT_PRINTED))
for n, r in refs.items():
    v, t = tess(r["w"], 0.2, 0.35)
    viewer["refs"].append(dict(name=n, label=r["label"], group=r["group"], color=r["color"], cat=r["cat"], v=v, t=t,
                               tilt=n in TILT_REFS))
for c in CONN:
    viewer["wires"].append(dict(id=c["id"], step=c["step"], group=c["group"], title=c["title"], frm=c["frm"], to=c["to"],
                                note=c["note"], tilt_n=c["tilt_n"],
                                wires=[dict(name=w_["name"], color=w_["color"], r=w_["r"], pts=w_["pts"], raw=bool(w_.get("raw")))
                                       for w_ in c["wires"]]))
PARTDEF = {
    "lower_plate": ["Lower plate", "#4a90d9", "#2a2e34"],
    "upper_plate": ["Upper plate", "#6aa9e9", "#2a2e34"],
    "arm": ["Arm", "#e8913a", "#31363d"],
    "leg": ["Landing leg (PETG)", "#58b368", "#3a414a"],
    "foot": ["Foot pad (TPU)", "#2fbf9f", "#d9652b"],
    "canopy": ["Canopy with rain lips", "#9b7fd1", "#3a414a"],
    "gps_mast": ["GPS mast", "#c9b13f", "#3a414a"],
    "gps_pod": ["GPS pod", "#d9c34a", "#3a414a"],
    "pod_mount": ["Pod mount (flange + cheeks)", "#e0607e", "#2a2e34"],
    "camera_cradle": ["Camera cradle (tilts 30-90°)", "#f08aa6", "#31363d"],
    "battery_tray": ["Battery tray", "#5fb7c9", "#2a2e34"],
    "battery_latch": ["Battery latch (TPU)", "#a8e05f", "#d9652b"],
}
viewer["info"] = {"parts": report["parts"], "printed_total_g": report["printed_total_g"], "arm": report["arm_analysis"],
                  "partdef": PARTDEF, "order": list(PARTDEF.keys()),
                  "tilt": {"pivot": H.tolist(), "axis": [0, 1, 0], "deg0": TILT0, "min": TILT_MIN, "max": TILT_MAX},
                  "mass_total_g": report["mass_total_g"], "cg_mm": report["cg_mm"], "height_mm": report["height_mm"]}
json.dump(viewer, open(f"{OUT}/viewer_data.json", "w"), separators=(",", ":"))
json.dump(report, open(f"{OUT}/report.json", "w"), indent=1)
print(json.dumps({k: v for k, v in report.items() if k not in ("parts",)}, indent=1))
for n, p in report["parts"].items():
    print(n, p["qty"], p["mat"], p["watertight"], p["mass_g"], p["size_mm"])
