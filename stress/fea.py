"""3D finite element analysis of the printed arm and landing leg.

Method: voxel mesh (1 mm cubes, 8-node hexahedra) of the real CAD part.
Printed structure: voxels on the surface = solid PETG walls/skins, interior voxels = 15% gyroid infill
(stiffness fraction 0.08). Linear elastic, small deflection. Results are computed for unit loads and
combined in the browser (linear superposition). Stress does not depend on E for a fixed wall/infill ratio,
so PETG and PETG-CF share the stress fields; deflections scale with 1/E.
"""
import json, math, base64, time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla
import trimesh, pyamg
from scipy.spatial import cKDTree

E_REF = 2000.0          # MPa (PETG), used for the stored displacements and frequencies
NU = 0.38
RHO = 1.27e-9           # tonne/mm^3 (PETG) -> consistent units N, mm, s, tonne
INFILL_E, INFILL_RHO = 0.08, 0.15
PITCH = 1.0
import os
OUT = os.environ.get("FEA_OUT", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "build"))   # made by source/build_drone.py


# ------------------------------------------------------------------ element
def hex_matrices(h, nu):
    g = 1 / math.sqrt(3)
    nat = np.array([[-1, -1, -1], [1, -1, -1], [1, 1, -1], [-1, 1, -1], [-1, -1, 1], [1, -1, 1], [1, 1, 1], [-1, 1, 1]], float)
    lam = nu / ((1 + nu) * (1 - 2 * nu)); mu = 1 / (2 * (1 + nu))
    D = np.zeros((6, 6)); D[:3, :3] = lam; D[np.arange(3), np.arange(3)] += 2 * mu; D[3:, 3:] = np.eye(3) * mu

    def B_at(xi):
        dN = np.zeros((8, 3))
        for a in range(8):
            s = nat[a]
            dN[a] = [s[0] * (1 + s[1] * xi[1]) * (1 + s[2] * xi[2]), s[1] * (1 + s[0] * xi[0]) * (1 + s[2] * xi[2]),
                     s[2] * (1 + s[0] * xi[0]) * (1 + s[1] * xi[1])]
        dN = dN / 8 * (2 / h)
        B = np.zeros((6, 24))
        for a in range(8):
            x, y, z = dN[a]
            B[0, 3 * a] = x; B[1, 3 * a + 1] = y; B[2, 3 * a + 2] = z
            B[3, 3 * a] = y; B[3, 3 * a + 1] = x        # gamma_xy
            B[4, 3 * a + 1] = z; B[4, 3 * a + 2] = y    # gamma_yz
            B[5, 3 * a] = z; B[5, 3 * a + 2] = x        # gamma_zx
        return B
    K = np.zeros((24, 24)); detJ = (h / 2) ** 3
    for i in (-g, g):
        for j in (-g, g):
            for k in (-g, g):
                B = B_at((i, j, k)); K += B.T @ D @ B * detJ
    Mc = np.zeros((24, 24))     # consistent mass, unit density
    for i in (-g, g):
        for j in (-g, g):
            for k in (-g, g):
                N = np.array([(1 + s[0] * i) * (1 + s[1] * j) * (1 + s[2] * k) / 8 for s in nat])
                for a in range(8):
                    for b in range(8):
                        Mc[3 * a:3 * a + 3, 3 * b:3 * b + 3] += np.eye(3) * N[a] * N[b] * detJ
    return K, D @ B_at((0, 0, 0)), Mc, nat


KE, SB, ME, NAT = hex_matrices(PITCH, NU)


class Model:
    def __init__(self, mesh, name):
        t0 = time.time()
        self.name = name
        vg = mesh.voxelized(PITCH).fill()
        idx = vg.sparse_indices
        centers = vg.points
        occ = vg.matrix
        pad = np.pad(occ, 1)
        i, j, k = idx.T + 1
        nb_empty = (~pad[i - 1, j, k]) | (~pad[i + 1, j, k]) | (~pad[i, j - 1, k]) | (~pad[i, j + 1, k]) | (~pad[i, j, k - 1]) | (~pad[i, j, k + 1])
        self.shell = nb_empty
        self.Erel = np.where(nb_empty, 1.0, INFILL_E)
        self.rhorel = np.where(nb_empty, 1.0, INFILL_RHO)
        nx, ny, nz = occ.shape
        # global node ids of each element's 8 corners
        corner = ((NAT + 1) / 2).astype(int)
        gid = np.stack([(idx[:, 0] + c[0]) + (nx + 1) * ((idx[:, 1] + c[1]) + (ny + 1) * (idx[:, 2] + c[2])) for c in corner], 1)
        uniq, inv = np.unique(gid, return_inverse=True)
        self.conn = inv.reshape(gid.shape)
        self.nn = len(uniq)
        self.nodes = np.zeros((self.nn, 3))
        for a, c in enumerate(NAT):
            self.nodes[self.conn[:, a]] = centers + c * PITCH / 2
        self.centers = centers
        ne = len(idx)
        dofs = (self.conn[:, :, None] * 3 + np.arange(3)).reshape(ne, 24)
        self.dofs = dofs
        rows = np.repeat(dofs, 24, axis=1).ravel(); cols = np.tile(dofs, 24).ravel()
        self.K = sp.csr_matrix(((KE.ravel()[None, :] * self.Erel[:, None] * E_REF).ravel(), (rows, cols)),
                               shape=(3 * self.nn, 3 * self.nn))
        self.M = sp.csr_matrix(((ME.ravel()[None, :] * self.rhorel[:, None] * RHO).ravel(), (rows, cols)),
                               shape=(3 * self.nn, 3 * self.nn))
        # nodes that touch a shell element (surface nodes for display)
        self.surf_nodes = np.unique(self.conn[self.shell])
        print(f"{name}: {ne} voxels ({self.shell.sum()} skin), {self.nn} nodes, {3*self.nn} dof, mass "
              f"{self.M.sum()/3*1e6:.1f} g, built in {time.time()-t0:.1f}s")

    # --- rigid-body coupling of a node set (for motor mass and loads)
    def rigid_T(self, nodes_sel, ref):
        """6 x 3n map from node displacements to rigid (t, theta) at point ref (least squares)."""
        r = self.nodes[nodes_sel] - ref
        n = len(nodes_sel)
        A = np.zeros((3, 3))
        for ri in r:
            A += (ri @ ri) * np.eye(3) - np.outer(ri, ri)
        Ai = np.linalg.inv(A)
        T = np.zeros((6, 3 * n))
        for a, ri in enumerate(r):
            T[:3, 3 * a:3 * a + 3] = np.eye(3) / n
            rx = np.array([[0, -ri[2], ri[1]], [ri[2], 0, -ri[0]], [-ri[1], ri[0], 0]])
            T[3:, 3 * a:3 * a + 3] = Ai @ rx          # theta = A^-1 sum r x u
        return T

    def setup(self, fixed_nodes):
        fixed = np.zeros(3 * self.nn, bool)
        for d in range(3):
            fixed[3 * fixed_nodes + d] = True
        self.free = np.where(~fixed)[0]
        self.Kf = self.K[self.free][:, self.free].tocsr()
        B = np.zeros((3 * self.nn, 6))
        X = self.nodes
        B[0::3, 0] = 1; B[1::3, 1] = 1; B[2::3, 2] = 1
        B[0::3, 3] = -X[:, 1]; B[1::3, 3] = X[:, 0]
        B[1::3, 4] = -X[:, 2]; B[2::3, 4] = X[:, 1]
        B[2::3, 5] = -X[:, 0]; B[0::3, 5] = X[:, 2]
        t0 = time.time()
        self.ml = pyamg.smoothed_aggregation_solver(self.Kf, B=B[self.free], max_coarse=500)
        print(f"  AMG setup {time.time()-t0:.1f}s, levels {len(self.ml.levels)}")

    def solve(self, f):
        t0 = time.time()
        res = []
        x = self.ml.solve(f[self.free], tol=1e-9, accel="cg", maxiter=400, residuals=res)
        u = np.zeros(3 * self.nn); u[self.free] = x
        print(f"  solve {time.time()-t0:.1f}s, {len(res)} it, rel res {res[-1]/res[0]:.1e}")
        return u

    def elem_stress(self, u):
        ue = u[self.dofs]                                      # ne x 24
        s = (ue @ SB.T) * (self.Erel[:, None] * E_REF)         # ne x 6  [xx yy zz xy yz zx]
        return s

    def nodal_stress(self, s):
        """average skin-element stresses onto the nodes they touch"""
        acc = np.zeros((self.nn, 6)); cnt = np.zeros(self.nn)
        sh = self.shell
        for a in range(8):
            np.add.at(acc, self.conn[sh, a], s[sh]); np.add.at(cnt, self.conn[sh, a], 1)
        cnt[cnt == 0] = 1
        return acc / cnt[:, None]


def von_mises(s):
    xx, yy, zz, xy, yz, zx = s.T
    return np.sqrt(0.5 * ((xx - yy) ** 2 + (yy - zz) ** 2 + (zz - xx) ** 2) + 3 * (xy ** 2 + yz ** 2 + zx ** 2))


def rot_mesh(m, th):
    m = m.copy(); m.apply_transform(trimesh.transformations.rotation_matrix(math.radians(-th), [0, 0, 1])); return m


def q16(a):
    a = np.asarray(a, np.float32)
    sc = float(np.abs(a).max()) or 1.0
    q = np.round(a / sc * 32767).astype(np.int16)
    return dict(scale=sc, b64=base64.b64encode(q.tobytes()).decode(), shape=list(a.shape))


def display_mesh(m, max_edge):
    v, f = trimesh.remesh.subdivide_to_size(m.vertices, m.faces, max_edge=max_edge)
    dm = trimesh.Trimesh(v, f, process=True)
    dm.merge_vertices()
    return dm


# ================================================================== ARM
R_MOTOR, POD_TOP, Z0, U_CLAMP = 165.0, 18.0, 4.0, 72.0
arm_cad = rot_mesh(trimesh.load(f"{OUT}/tmp_asm/arm_FL.stl"), 50.0)
arm = Model(arm_cad, "arm")
N = arm.nodes
root = (N[:, 0] <= U_CLAMP + 1e-6) & ((N[:, 2] <= Z0 + 0.6) | (N[:, 2] >= 24.0 - 0.6))
arm.setup(np.where(root)[0])
# motor: rigid body on the pod top (motor base 33 mm)
att = np.where((N[:, 2] >= POD_TOP - 0.6) & (np.hypot(N[:, 0] - R_MOTOR, N[:, 1]) <= 16.6))[0]
cen = N[att].mean(0)
Tm = arm.rigid_T(att, cen)
m_mot, m_prop = 55e-6, 12e-6          # tonne
z_mot, z_prop = POD_TOP + 10, POD_TOP + 24.5
m_rb = m_mot + m_prop
zc = (m_mot * z_mot + m_prop * z_prop) / m_rb
com = np.array([R_MOTOR, 0, zc])
Ixx = m_mot * (3 * 16.5 ** 2 + 20 ** 2) / 12 + m_mot * (z_mot - zc) ** 2 + m_prop * 89 ** 2 / 4 + m_prop * (z_prop - zc) ** 2
Izz = m_mot * 16.5 ** 2 / 2 + m_prop * 89 ** 2 / 3
Mrb = np.diag([m_rb, m_rb, m_rb, Ixx, Ixx, Izz])
d = com - cen
G = np.eye(6); G[:3, 3:] = -np.array([[0, -d[2], d[1]], [d[2], 0, -d[0]], [-d[1], d[0], 0]])   # v_com = t + theta x d
Madd = Tm.T @ G.T @ Mrb @ G @ Tm
adofs = (att[:, None] * 3 + np.arange(3)).ravel()
ri_, ci_ = np.meshgrid(adofs, adofs, indexing="ij")
arm.M = (arm.M + sp.csr_matrix((Madd.ravel(), (ri_.ravel(), ci_.ravel())), shape=arm.M.shape)).tocsr()


def rb_force(Tsel, sel, F, Mo, point, ref):
    """nodal forces equivalent to force F at point plus moment Mo, through the rigid coupling"""
    r = point - ref
    gen = np.concatenate([F, Mo + np.cross(r, F)])
    f = np.zeros(3 * arm.nn if Tsel is Tm else 0)
    return gen


def apply_gen(model, T, sel, gen):
    f = np.zeros(3 * model.nn)
    f[(sel[:, None] * 3 + np.arange(3)).ravel()] = T.T @ gen
    return f


cases = {}
cases["Fz"] = apply_gen(arm, Tm, att, np.concatenate([[0, 0, 1.0], np.cross(com - cen, [0, 0, 1.0])]))          # 1 N thrust
cases["Fy"] = apply_gen(arm, Tm, att, np.concatenate([[0, 1.0, 0], np.cross(com - cen, [0, 1.0, 0])]))          # 1 N side hit at motor
cases["Mz"] = apply_gen(arm, Tm, att, np.array([0, 0, 0, 0, 0, 1000.0]))                                     # 1 N m yaw torque
legpad = np.where((N[:, 2] <= Z0 + 0.4) & (N[:, 0] >= 100) & (N[:, 0] <= 130) & (np.abs(N[:, 1]) <= 12))[0]
fl = np.zeros(3 * arm.nn); fl[3 * legpad + 2] = 1.0 / len(legpad)
cases["Fleg"] = fl                                                                                            # 1 N up from the leg
arm_res = {}
for k, f in cases.items():
    u = arm.solve(f)
    s = arm.elem_stress(u)
    arm_res[k] = dict(u=u, s=s, sn=arm.nodal_stress(s), tip=(Tm @ u[adofs]), pad=u.reshape(-1, 3)[legpad].mean(0))
    vm = von_mises(s[arm.shell])
    print(f"  arm {k}: motor disp {np.round(arm_res[k]['tip'][:3], 4)} mm, max skin vM {vm.max():.3f}, 99.5% {np.percentile(vm, 99.5):.3f} MPa")

# modes
t0 = time.time()
Kf, Mf = arm.Kf, arm.M[arm.free][:, arm.free].tocsr()
opinv = sla.LinearOperator(Kf.shape, matvec=lambda b: arm.ml.solve(b, tol=1e-11, accel="cg", maxiter=600))
vals, vecs = sla.eigsh(Kf, k=5, M=Mf, sigma=0, which="LM", OPinv=opinv, tol=1e-8)
freqs = np.sqrt(np.abs(vals)) / (2 * math.pi)       # N/mm/tonne -> 1/s^2 consistent (N = tonne mm/s^2)
order = np.argsort(freqs)
modes = []
for o in order:
    u = np.zeros(3 * arm.nn); u[arm.free] = vecs[:, o]
    rb = Tm @ u[adofs]
    tr = np.abs(rb[:3]); rot = np.abs(rb[3:]) * 30
    kind = ["along the arm", "sideways (in plane)", "up-down bending", "twist (roll about the arm)", "nodding", "yaw"][int(np.argmax(np.concatenate([tr, rot])))]
    modes.append(dict(f=float(freqs[o]), kind=kind, u=u))
print(f"  modes {time.time()-t0:.1f}s:", [(round(m['f'], 1), m['kind']) for m in modes])

# ================================================================== LEG
leg_cad = rot_mesh(trimesh.load(f"{OUT}/tmp_asm/leg_FL.stl"), 50.0)
leg = Model(leg_cad, "leg")
N2 = leg.nodes
leg.setup(np.where(N2[:, 2] >= Z0 - 0.6)[0])            # shoe screwed flat to the arm underside
foot = np.where(N2[:, 2] <= N2[:, 2].min() + 0.6)[0]
leg_res = {}
for k, vec in (("Fz", [0, 0, 1.0]), ("Fy", [0, 1.0, 0]), ("Fx", [1.0, 0, 0])):
    f = np.zeros(3 * leg.nn)
    for dd in range(3):
        f[3 * foot + dd] = vec[dd] / len(foot)
    u = leg.solve(f)
    s = leg.elem_stress(u)
    leg_res[k] = dict(u=u, s=s, sn=leg.nodal_stress(s), foot=u.reshape(-1, 3)[foot].mean(0))
    vm = von_mises(s[leg.shell])
    print(f"  leg {k}: foot disp {np.round(leg_res[k]['foot'], 4)} mm/N, max skin vM {vm.max():.3f} MPa/N")
k_leg_z = 1.0 / leg_res["Fz"]["foot"][2]

# ================================================================== display meshes + mapping
def pack(model, res, dm, mode_list=None):
    tree = cKDTree(model.nodes[model.surf_nodes])
    _, nn_ = tree.query(dm.vertices)
    nodes = model.surf_nodes[nn_]
    out = dict(v=np.round(dm.vertices, 2).tolist(), t=dm.faces.tolist(), cases={})
    for k, r in res.items():
        U = r["u"].reshape(-1, 3)[nodes]
        out["cases"][k] = dict(s=q16(r["sn"][nodes]), u=q16(U))
    if mode_list:
        out["modes"] = []
        for m in mode_list:
            U = m["u"].reshape(-1, 3)[nodes]
            U = U / np.abs(U).max()
            out["modes"].append(dict(f=round(m["f"], 1), kind=m["kind"], u=q16(U)))
    return out


arm_dm = display_mesh(arm_cad, 8.0)
leg_dm = display_mesh(leg_cad, 3.5)
print("display verts arm", len(arm_dm.vertices), "leg", len(leg_dm.vertices))

# beam model comparison
import arm_analysis as AA
prof = AA.make_prof(hw0=15.0, hw1=8.5, top0=24.0, top1=18.0, shape=1.8)
AA.E = 2000.0
beam = AA.analyse(prof)

sim = dict(
    arm=pack(arm, arm_res, arm_dm, modes[:3]),
    leg=pack(leg, leg_res, leg_dm),
    info=dict(
        E_ref=E_REF, pitch=PITCH,
        arm_motor_disp_per_N=arm_res["Fz"]["tip"][2], arm_side_disp_per_N=arm_res["Fy"]["tip"][1],
        leg_kz_N_per_mm=k_leg_z, arm_kz_at_leg_N_per_mm=1 / arm_res["Fleg"]["pad"][2], leg_ky_N_per_mm=1 / leg_res["Fy"]["foot"][1],
        arm_voxels=int(len(arm.centers)), leg_voxels=int(len(leg.centers)),
        arm_mass_g=float(arm.M.sum() / 3 * 1e6 - m_rb * 1e6), leg_mass_g=float(leg.M.sum() / 3 * 1e6),
        beam_f_bend=beam["f_bend"], beam_f_tors=beam["f_tors"], beam_tip_per_N=beam["tip_defl_max"] / 24.5,
        prop_torque_per_thrust_m=0.05 * 0.1778 / (2 * math.pi * 0.11),
        **(lambda r: dict(foot_r=r.get("foot_radius_mm", 131.0), foot_z=r.get("foot_z", -57.0)))(
            json.load(open(f"{OUT}/report.json")) if os.path.exists(f"{OUT}/report.json") else {}),
    ),
)
json.dump(sim, open(f"{OUT}/sim_stress.json", "w"), separators=(",", ":"))
print(json.dumps(sim["info"], indent=1))
print("modes:", [(m["f"], m["kind"]) for m in sim["arm"]["modes"]])
