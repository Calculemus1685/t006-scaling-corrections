"""Radiation of electrons in inelastic electron-proton scattering, formulas of the SLAC reports.

Elastic tail: SLAC-PUB-1528 (Stein et al. 1975), Appendix I, sections A to G (one-photon formula of Tsai, target straggling,
soft photons, radiation from the proton). Inelastic part: the same appendix, section I (peaking approximation, equivalent radiators).
`inelastic_exact` integrates the one-photon formula over the final mass instead and is used only to test the peaking approximation.
Units: GeV, steradian, picobarn. q2 is written as Q2 > 0.
"""
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import gamma, spence

ALPHA = 1 / 137.03604
ME, MP, MPI = 0.000511, 0.938256, 0.13957
HC2 = 3.8937937e8                      # pb GeV^2
EULER = 0.5772
B = 1.357
WTH = MP + MPI                         # threshold for one pion
H = np.array([1.0007, 1.01807, 1.05584, 0.836380, 0.6864584, 0.672830])
ETA_Z = np.log(1440.0) / np.log(183.0)
FORM = "squared"                       # P belongs to G_E^2 (Miller, SLAC-129, Fig. A.2) or to G_E ("linear", SLAC-PUB-1528, page 34)


def poly(q2):
    q = np.minimum(np.sqrt(q2), 5.5)
    out = 0.0
    for i in range(6):
        t = H[i]
        for j in range(6):
            if j != i:
                t = t * (q - j) / (i - j)
        out = out + t
    return out


def form_factors(q2, form=None):
    """G_E^2 and G_M^2."""
    form = form or FORM
    d2 = (1 + q2 / 0.71) ** -4
    p = {"squared": poly, "linear": lambda q: poly(q) ** 2, "dipole": lambda q: 1.0}[form](q2)
    return p * d2, 2.7927 ** 2 * p * d2


def w_elastic(q2, form=None):
    ge2, gm2 = form_factors(q2, form)
    tau = q2 / (4 * MP ** 2)
    return tau * gm2, (ge2 + tau * gm2) / (1 + tau)       # W1, W2


def s2(theta):
    return np.sin(np.radians(theta) / 2) ** 2


def mott(e, theta):
    s = s2(theta)
    return HC2 * ALPHA ** 2 * (1 - s) / (4 * e ** 2 * s ** 2)


def sigma_elastic(e, theta, form=None):
    s = s2(theta)
    ep = e / (1 + 2 * e / MP * s)
    w1, w2 = w_elastic(4 * e * ep * s, form)
    return mott(e, theta) * ep / e * (w2 + 2 * s / (1 - s) * w1)


def vertex(q2, es, ep, theta, bt):
    """F tilde: vertex, vacuum polarisation, soft-photon normalisation."""
    return (1 + EULER * bt + 2 * ALPHA / np.pi * (-14 / 9 + 13 / 12 * np.log(q2 / ME ** 2))
            - ALPHA / (2 * np.pi) * np.log(es / ep) ** 2
            + ALPHA / np.pi * (np.pi ** 2 / 6 - spence(1 - (1 - s2(theta)))))


def phi(v):
    return 1 - v + 0.75 * v * v


def t_equiv(q2):
    return ALPHA / np.pi * (np.log(q2 / ME ** 2) - 1) / B


def xi(tb, ta):
    return np.pi * ME / (2 * ALPHA) * (ta + tb) / ((1 + ETA_Z) * np.log(183.0))


def _angles(peaks, n=8):
    """Nodes in theta_k, dense around the directions of the two electrons (width m/E)."""
    x, w = leggauss(n)
    pts = [0.0, np.pi]
    for p in peaks:
        d = np.concatenate([[0], np.geomspace(1e-6, 3.2, 34)])
        pts += list(p + d) + list(p - d)
    pts = np.unique(np.clip(pts, 0, np.pi))
    pts = pts[np.concatenate([[True], np.diff(pts) > 1e-13])]
    a, b = pts[:-1, None], pts[1:, None]
    return ((a + b) / 2 + (b - a) / 2 * x).ravel(), ((b - a) / 2 * w).ravel()


def one_photon(es, ep, theta, mf2, w12, bt=0.0, corrected=True, nodes=False):
    """Cross-section for one hard photon, final hadronic mass^2 mf2 (scalar or 1-d array). w12(Q2, mf2) -> W1, W2 (elastic normalisation)."""
    mf2 = np.atleast_1d(np.asarray(mf2, float))[:, None]
    s, p = np.sqrt(es ** 2 - ME ** 2), np.sqrt(ep ** 2 - ME ** 2)
    sh = s2(theta)
    ct = 1 - 2 * sh
    sp = es * ep - s * p * ct
    u0 = es + MP - ep
    u2 = 2 * ME ** 2 + MP ** 2 - 2 * sp + 2 * MP * (es - ep)
    u = np.sqrt(u0 ** 2 - u2)
    st = np.sqrt(1 - ct ** 2)
    thp = np.arctan2(s * st, s * ct - p)            # angles to u
    ths = np.arctan2(p * st, s - p * ct)
    tk, wk = _angles((thp, ths))
    ck = np.cos(tk)
    den = u0 - u * ck
    om = 0.5 * (u2 - mf2) / den
    q2 = 2 * ME ** 2 - 2 * sp - 2 * om * (es - ep) + 2 * om * u * ck       # negative
    a = om * (ep - p * np.cos(thp) * ck)
    a1 = om * (es - s * np.cos(ths) * ck)
    ex = (lambda e, k, th: (ME ** 2 / (e + k) + 2 * k * np.sin((tk - th) / 2) ** 2) * (ME ** 2 / (e + k) + 2 * k * np.sin((tk + th) / 2) ** 2))
    x, y = om * np.sqrt(ex(ep, p, thp)), om * np.sqrt(ex(es, s, ths))
    nxy = (a + a1) / (x * y * (x + y))              # nu (1/x - 1/y) without the removable singularity
    m2 = ME ** 2
    w1, w2 = w12(-q2, mf2)
    if corrected:
        f = vertex(-q2, es, ep, theta, bt)
        w1, w2 = w1 * f, w2 * f
    t2 = (-a * m2 / x ** 3 * (2 * es * (ep + om) + q2 / 2) - a1 * m2 / y ** 3 * (2 * ep * (es - om) + q2 / 2) - 2
          + 2 * nxy * (m2 * (sp - om ** 2) + sp * (2 * es * ep - sp + om * (es - ep)))
          + (2 * (es * ep + es * om + ep ** 2) + q2 / 2 - sp - m2) / x - (2 * (es * ep - ep * om + es ** 2) + q2 / 2 - sp - m2) / y)
    t1 = ((a / x ** 3 + a1 / y ** 3) * m2 * (2 * m2 + q2) + 4 + 4 * nxy * sp * (sp - 2 * m2) + (1 / x - 1 / y) * (2 * sp + 2 * m2 - q2))
    g = 2 * MP * om / (q2 ** 2 * den) * (w2 * t2 + w1 * t1)
    each = HC2 * ALPHA ** 3 / (2 * np.pi) * ep / es * g * np.sin(tk) * wk
    return (-q2, om, each) if nodes else each.sum(1)


def proton_radiation(es, ep, theta):
    """R_t: soft radiation from all four charged lines over that from the electron lines, at the kinematics after radiation before scattering."""
    e1 = ep / (1 - 2 * ep / MP * s2(theta))
    q2 = 4 * e1 * ep * s2(theta)
    dots = {(0, 2): q2 / 2 + ME ** 2, (0, 1): e1 * MP, (1, 2): ep * MP, (1, 3): MP ** 2 + q2 / 2, (0, 3): ep * MP, (2, 3): e1 * MP}
    # lines: 0 incoming electron, 1 target, 2 outgoing electron, 3 recoil; s.pf = p.t and p.pf = s.t for elastic scattering
    m = [ME, MP, ME, MP]
    z, th = [-1, 1, -1, 1], [1, 1, -1, -1]

    def eta_coth(i, j):
        c = dots[(i, j)] / (m[i] * m[j])
        e = np.arccosh(c)
        return e / np.tanh(e)
    tot = 4.0 + sum(2 * z[i] * z[j] * th[i] * th[j] * eta_coth(i, j) for i, j in dots)
    el = 2.0 - 2 * eta_coth(0, 2)
    return tot / el


def elastic_tail(es, ep, theta, tb, ta, form=None, peak=False, rt=True, soft=True):
    """Radiative tail of the elastic peak at one point, pb/GeV/sr."""
    s = s2(theta)
    ws = es - ep / (1 - 2 * ep / MP * s)
    wp = es / (1 + 2 * es / MP * s) - ep
    if wp <= 0:
        return 0.0
    bt = B * (ta + tb)

    def tilde(e):
        epe = e / (1 + 2 * e / MP * s)
        return sigma_elastic(e, theta, form) * vertex(4 * e * epe * s, es, ep, theta, bt)
    jac = (MP + 2 * (es - ws) * s) / (MP - 2 * ep * s)
    x = xi(tb, ta)
    vs, vp = ws / es, wp / (ep + wp)
    strag = (jac * tilde(es - ws) * (B * tb / ws * phi(vs) + x / (2 * ws ** 2)) + tilde(es) * (B * ta / wp * phi(vp) + x / (2 * wp ** 2)))
    tr = t_equiv(4 * es * ep * s)
    if peak:
        q1, q0 = 4 * (es - ws) * ep * s, 4 * es * (ep + wp) * s
        hard = jac * tilde(es - ws) * B * t_equiv(q1) * phi(vs) / ws + tilde(es) * B * t_equiv(q0) * phi(vp) / wp
    else:
        hard = one_photon(es, ep, theta, MP ** 2, lambda q, m: w_elastic(q, form), bt)[0] * (proton_radiation(es, ep, theta) if rt else 1.0)
    f = vs ** (B * (tb + tr)) * vp ** (B * (ta + tr)) if soft else 1.0
    return float((hard + strag) * f)


_X, _W = leggauss(12)


def _log_nodes(lo, hi, panels):
    e = np.linspace(np.log(lo), np.log(hi), panels + 1)
    a, b = e[:-1, None], e[1:, None]
    w = np.exp(((a + b) / 2 + (b - a) / 2 * _X).ravel())
    return w, ((b - a) / 2 * _W).ravel() * w


def limits(es, ep, theta):
    """Lowest beam energy and highest scattered energy that can still make one pion."""
    s = s2(theta)
    d = MPI + MPI ** 2 / (2 * MP)
    return (ep + d) / (1 - 2 * ep / MP * s), (es - d) / (1 + 2 * es / MP * s)


def radiate(sig, es, ep, theta, tb, ta, de=0.005, cuts=(0.25,), panels=22, parts=False, nodes=None):
    """Inelastic cross-section with radiation. sig(Es, Ep) is the assumed cross-section at this angle, array arguments.

    Returns total; with parts=True also the soft term and the integrals above each photon energy in `cuts`.
    """
    s = s2(theta)
    r = (MP + 2 * es * s) / (MP - 2 * ep * s)
    bt = B * (ta + tb)
    tr = t_equiv(4 * es * ep * s)
    b1, b2 = B * (tb + tr), B * (ta + tr)
    x = xi(tb, ta)

    def tilde(a, b):
        a, b = np.broadcast_arrays(np.asarray(a, float), np.asarray(b, float))
        return sig(a, b) * vertex(4 * a * b * s, a, b, theta, bt)
    soft = (r * de / es) ** b1 * (de / ep) ** b2 * (1 - x / de / (1 - bt - 2 * B * tr)) * float(tilde(es, ep))
    e_min, e_max = limits(es, ep, theta)
    before = after = 0.0
    if nodes is not None:                      # with sig = 1 everywhere: weight of the cross-section at each point of the integrals
        nodes.append((np.array([es]), np.array([ep]), np.array([soft]), np.zeros(1)))
    hard = {c: 0.0 for c in cuts}
    if es - e_min > r * de:
        w, dw = _log_nodes(r * de, es - e_min, panels)
        f = tilde(es - w, ep) * (w / (ep * r)) ** b2 * (w / es) ** b1 * (b1 / w * phi(w / es) + x / (2 * w * w)) * dw
        before = f.sum()
        if nodes is not None:
            nodes.append((es - w, np.full(w.size, ep), f, w))
        for c in cuts:
            hard[c] += f[w > c].sum()
    if e_max - ep > de:
        w, dw = _log_nodes(de, e_max - ep, panels)
        f = tilde(es, ep + w) * (w / (ep + w)) ** b2 * (w * r / es) ** b1 * (b2 / w * phi(w / (ep + w)) + x / (2 * w * w)) * dw
        after = f.sum()
        if nodes is not None:
            nodes.append((np.full(w.size, es), ep + w, f, w))
        for c in cuts:
            hard[c] += f[w > c].sum()
    tot = soft + before + after
    return (tot, soft, before, after, hard) if parts else tot


def radiate_miller(sig, es, ep, theta, tb, ta, de=0.005, cuts=(0.25,), panels=22, parts=False, frac=1 / 3, nodes=None):
    """The same in the form of Miller, SLAC-129, Appendix A.V, equations 5 to 10: other hard-photon shape, soft photons limited to E/3."""
    s = s2(theta)
    eta, etap = 1 + 2 * es * s / MP, 1 / (1 - 2 * ep * s / MP)
    r = eta * etap
    bt = B * (ta + tb)
    half = B * t_equiv(4 * es * ep * s)
    b1, b2 = half + B * tb, half + B * ta

    def tilde(a, b):
        a, b = np.broadcast_arrays(np.asarray(a, float), np.asarray(b, float))
        return sig(a, b) * (1 + 2 * ALPHA / np.pi * (13 / 12 * np.log(4 * a * b * s / ME ** 2) - 14 / 9)) / gamma(1 + bt)

    def shape(v):
        return (1 - v) - 0.2 * v + 0.7 * v * v
    soft = (r * de / es) ** b1 * (de / ep) ** b2 * float(tilde(es, ep))
    e_min, e_max = limits(es, ep, theta)
    before = after = 0.0
    if nodes is not None:                      # with sig = 1 everywhere: weight of the cross-section at each point of the integrals
        nodes.append((np.array([es]), np.array([ep]), np.array([soft]), np.zeros(1)))
    hard = {c: 0.0 for c in cuts}
    if es - e_min > r * de:
        w, dw = _log_nodes(r * de, es - e_min, panels)
        v = w / es
        f = tilde(es - w, ep) * (half * shape(v) + B * tb * phi(v)) / w * (np.minimum(frac * es, w) / es) ** b1 * (np.minimum(frac * ep, w / r) / ep) ** b2 * dw
        before = f.sum()
        if nodes is not None:
            nodes.append((es - w, np.full(w.size, ep), f, w))
        for c in cuts:
            hard[c] += f[w > c].sum()
    if e_max - ep > de:
        w, dw = _log_nodes(de, e_max - ep, panels)
        v = w / (ep + w)
        f = tilde(es, ep + w) * (half * shape(v) + B * ta * phi(v)) / w * (np.minimum(frac * es, w * r) / es) ** b1 * (np.minimum(frac * ep, w) / ep) ** b2 * dw
        after = f.sum()
        if nodes is not None:
            nodes.append((np.full(w.size, es), ep + w, f, w))
        for c in cuts:
            hard[c] += f[w > c].sum()
    tot = soft + before + after
    return (tot, soft, before, after, hard) if parts else tot


def inelastic_exact(w12, es, ep, theta, dm=0.02, n=40):
    """Internal one-photon tail of the continuum: final masses from threshold to W - dm. w12(Q2, M2) -> W1, W2 per GeV of nu.

    Elastic normalisation of `one_photon` is W_el = 2 MP * integral W dM^2/(2 MP)^2 ..., i.e. W dnu at fixed Q2 with dnu = dM2/(2 MP).
    """
    s = s2(theta)
    wmax = np.sqrt(MP ** 2 + 2 * MP * (es - ep) - 4 * es * ep * s)
    x, wt = leggauss(n)
    lo, hi = np.log(dm), np.log(wmax - WTH)
    k = np.exp((lo + hi) / 2 + (hi - lo) / 2 * x)          # wmax - M
    m = wmax - k
    jac = wt * (hi - lo) / 2 * k * 2 * m / (2 * MP)
    return float((one_photon(es, ep, theta, m ** 2, w12, corrected=False) * jac).sum())


def full_minus_peaking(f2, es, ep, theta, tb, ta, r=0.18, dm=0.02, n=40, frac=1 / 3, cuts=()):
    """What the full integral over photon direction adds to the two peaking integrals of `radiate_miller`, for F2 = f2(Q2, W).

    Same soft-photon factor and vertex correction as there. Needed for cross-sections that fall with Q2: photons then come mostly
    from low Q2, which the peaking approximation leaves out (results/check_peaking.json). For each value in `cuts` also the
    full (not the peaked) internal hard part of final masses reached by photons above that energy before the scattering.
    """
    s = s2(theta)
    eta, etap = 1 + 2 * es * s / MP, 1 / (1 - 2 * ep * s / MP)
    q0, _, w2 = kinematics(es, ep, theta)
    wmax = np.sqrt(w2)
    if wmax - dm <= WTH + 1e-3:
        return 0.0
    x, wt = leggauss(n)
    lo, hi = np.log(dm), np.log(wmax - WTH)
    k = np.exp((lo + hi) / 2 + (hi - lo) / 2 * x)
    m = wmax - k
    dmass = wt * (hi - lo) / 2 * k

    def w12(q2, m2):
        nu = (m2 - MP ** 2 + q2) / (2 * MP)
        w = f2(q2, np.sqrt(m2)) / nu
        return w * (1 + nu ** 2 / q2) / (1 + r), w

    def sig(a, b):
        q2, _, ww = kinematics(a, b, theta)
        return f2(q2, np.sqrt(ww)) * sigma_over_f2(a, b, theta, r)

    def shape(v):
        return 1 - 1.2 * v + 0.7 * v * v
    half = B * t_equiv(q0)
    e = (m ** 2 - MP ** 2) / (2 * MP)
    ws, wp = es - (ep + e) * etap, (es - e) / eta - ep
    exact = one_photon(es, ep, theta, m ** 2, w12, corrected=False) * m / MP
    peaked = half * (sig(es - ws, ep) * shape(ws / es) / ws * m / MP * etap + sig(es, ep + wp) * shape(wp / (ep + wp)) / wp * m / MP / eta)
    bt = B * (ta + tb)
    soft = (np.minimum(frac * es, ws) / es) ** (half + B * tb) * (np.minimum(frac * ep, wp) / ep) ** (half + B * ta)
    vert = (1 + 2 * ALPHA / np.pi * (13 / 12 * np.log(q0 / ME ** 2) - 14 / 9)) / gamma(1 + bt)
    return float(((exact - peaked) * soft * vert * dmass).sum())


# kinematics and structure functions -----------------------------------------------------------------

def kinematics(e, ep, theta):
    q2 = 4 * e * ep * s2(theta)
    nu = e - ep
    w2 = MP ** 2 + 2 * MP * nu - q2
    return q2, nu, w2


def eprime(e, w, theta):
    return (MP ** 2 + 2 * MP * e - w ** 2) / (2 * MP + 4 * e * s2(theta))


def sigma_over_f2(e, ep, theta, r=0.18):
    """Cross-section for F2 = 1."""
    s = s2(theta)
    q2, nu, _ = kinematics(e, ep, theta)
    return mott(e, theta) / nu * (1 + 2 * s / (1 - s) * (1 + nu ** 2 / q2) / (1 + r))
