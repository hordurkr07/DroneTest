"""Beam model of the tapered printed arm, printed flat (3 walls, 5 top/bottom layers, 15% infill).
Clamp at u = U_CLAMP (inside the plates); motor at u = R_MOTOR.
"""
import math
import numpy as np

E = 2000.0          # N/mm^2, printed PETG along the extrusion direction
NU = 0.38
RHO = 1.27e-3       # g/mm^3
T_SIDE, T_TB = 1.2, 1.0
INFILL = 0.15
INFILL_E = 0.08     # effective stiffness fraction of 15% gyroid
Z0 = 4.0


def section(hw, top, r):
    w, h = 2 * hw, top - Z0
    wi, hi = w - 2 * T_SIDE, h - 2 * T_TB
    corner = (4 - math.pi) * r * r
    A_out = w * h - corner
    A_in = max(wi * hi - (4 - math.pi) * max(r - 1, 0) ** 2, 0)
    I_shell = (w * h ** 3 - wi * hi ** 3) / 12 * (1 - 0.6 * corner / (w * h))
    I = I_shell + INFILL_E * wi * hi ** 3 / 12
    m_per_mm = RHO * ((A_out - A_in) + INFILL * A_in)
    Am = (w - T_SIDE) * (h - T_TB)
    per = 2 * ((w - T_SIDE) + (h - T_TB))
    J = 4 * Am ** 2 * min(T_SIDE, T_TB) / per
    return dict(I=I, m=m_per_mm, J=J, c=h / 2, w=w, h=h)


def analyse(prof, u_clamp=72.0, r_motor=165.0, n=40, m_motor=55.0, m_prop=12.0, m_pod=7.0,
            thrust_max=24.5):
    """prof(u) -> (hw, top, r)"""
    xs = np.linspace(u_clamp, r_motor, n + 1)
    ndof = 2 * (n + 1)
    K = np.zeros((ndof, ndof)); M = np.zeros((ndof, ndof))
    mass_free = 0.0
    for e in range(n):
        L = xs[e + 1] - xs[e]
        um = 0.5 * (xs[e] + xs[e + 1])
        s = section(*prof(um))
        EI = E * s["I"]
        k = EI / L ** 3 * np.array([[12, 6 * L, -12, 6 * L], [6 * L, 4 * L * L, -6 * L, 2 * L * L],
                                    [-12, -6 * L, 12, -6 * L], [6 * L, 2 * L * L, -6 * L, 4 * L * L]])
        mu = s["m"] * 1e-3  # kg/mm
        mm = mu * L / 420 * np.array([[156, 22 * L, 54, -13 * L], [22 * L, 4 * L * L, 13 * L, -3 * L * L],
                                       [54, 13 * L, 156, -22 * L], [-13 * L, -3 * L * L, -22 * L, 4 * L * L]])
        mass_free += s["m"] * L
        idx = [2 * e, 2 * e + 1, 2 * e + 2, 2 * e + 3]
        for a in range(4):
            for b in range(4):
                K[idx[a], idx[b]] += k[a, b]
                M[idx[a], idx[b]] += mm[a, b]
    tip = 2 * n
    M[tip, tip] += (m_motor + m_prop + m_pod) * 1e-3
    # motor/prop rotary inertia about the bending axis (pitching of the motor)
    M[tip + 1, tip + 1] += (m_motor * (3 * 16.5 ** 2 + 20 ** 2) / 12 + m_prop * 89 ** 2 / 4) * 1e-3
    Kr, Mr = K[2:, 2:], M[2:, 2:]  # clamp
    # units: K in N/mm, M in kg -> w^2 in N/(mm kg) = 1000 1/s^2
    ev = np.linalg.eigvals(np.linalg.solve(Mr, Kr))
    ev = np.sort(np.real(ev[np.real(ev) > 0]))
    f_bend = math.sqrt(ev[0] * 1000) / (2 * math.pi)
    # static: tip deflection under thrust, stress at clamp
    F = np.zeros(ndof - 2); F[tip - 2] = thrust_max
    d = np.linalg.solve(Kr, F)
    s0 = section(*prof(u_clamp + 0.5))
    Mb = thrust_max * (r_motor - u_clamp)
    sigma_root = Mb * s0["c"] / s0["I"]
    # stress peak along span
    sig = []
    for u in np.linspace(u_clamp, r_motor - 20, 30):
        s = section(*prof(u))
        sig.append(thrust_max * (r_motor - u) * s["c"] / s["I"])
    # torsion: motor + prop rolling about the arm axis
    G = E / (2 * (1 + NU))
    flex = 0.0
    for e in range(n):
        L = xs[e + 1] - xs[e]
        s = section(*prof(0.5 * (xs[e] + xs[e + 1])))
        flex += L / (G * s["J"])
    kt = 1 / flex  # N mm / rad
    zc = 9.0
    I_t = (m_motor * ((3 * 16.5 ** 2 + 20 ** 2) / 12 + (14 + 10 - zc) ** 2)
           + m_prop * (89 ** 2 / 4 + (38.5 - zc) ** 2)) * 1e-3 * 1e-6  # kg m^2
    f_tors = math.sqrt(kt * 1e-3 / I_t) / (2 * math.pi)
    return dict(f_bend=f_bend, f_tors=f_tors, tip_defl_max=d[tip - 2], tip_defl_hover=d[tip - 2] * 3.0 / thrust_max,
                sigma_root=sigma_root, sigma_max=max(sig + [sigma_root]), mass_free_g=mass_free)


def make_prof(hw0=15.0, hw1=8.5, top0=24.0, top1=14.0, u_flat=72.0, u_end=150.0, u_tip=160.0, shape=1.0):
    def prof(u):
        if u <= u_flat:
            t = 0.0
        else:
            t = min((u - u_flat) / (u_end - u_flat), 1.0)
        tt = 0.5 - 0.5 * math.cos(math.pi * t ** shape)
        top = top0 + (top1 - top0) * tt
        hw = hw0 + (hw1 - hw0) * min(max((u - u_flat) / (u_tip - u_flat), 0), 1)
        r = min(5.0, (top - Z0) / 2.6)
        return hw, top, r
    return prof


if __name__ == "__main__":
    print("candidate                      f_bend  f_tors  sigma  tipdefl  mass(free span)")
    for name, kw in [("A slim  (hw 15->8.5, 20->10)", {}),
                     ("B taller tip (top1 16)", dict(top1=16)),
                     ("C late taper (shape 1.6)", dict(shape=1.6)),
                     ("D wide (hw 17->10)", dict(hw0=17, hw1=10)),
                     ("E taller+late", dict(top1=16, shape=1.6)),
                     ("F taller+late+wide", dict(top1=16, shape=1.6, hw0=16, hw1=9.5))]:
        r = analyse(make_prof(**kw))
        print(f"{name:30s} {r['f_bend']:6.0f}  {r['f_tors']:6.0f}  {r['sigma_max']:5.1f}  {r['tip_defl_max']:6.2f}  {r['mass_free_g']:5.1f}")
