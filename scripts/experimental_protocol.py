"""
E13 -- The space-glide walk as an ordinary sequence of coins and partial shifts.
E14 -- Detecting a wall with a mode in each gap in a short experiment.

E13a  Glide-free form. With Gamma = T_1 (1 x sigma_x) and site-dependent coins,
          Gamma F^dag Gamma^-1 = C'_alpha(x-1) S_dn C'_beta(x-1) S_up,
          C' = sigma_x C^dag sigma_x   (C' = C for real coins),
      so that
          U = C'_alpha(x-1) S_dn C'_beta(x-1) S_up S_dn C_beta(x) S_up C_alpha(x):
      four partial shifts and four coin layers per step, no glide operation.
      Checked on rings with random real and random SU(2) coin profiles.
E13b  For real coins U = R(alpha(x-1)) M R(alpha(x)), hence
          R(alpha) U R(alpha)^-1 = R(alpha(x) + alpha(x-1)) M,
      and alpha(x) + alpha(x-1) = alpha_A + alpha_B at every bulk site: the
      staggering alpha_A - alpha_B is a local real gauge. Checked: Bloch
      spectra at (aA, aB, bA, bB) and (abar, abar, bA, bB) coincide; the
      real-space identity holds for random profiles. For beta_A = beta_B the
      gauge-fixed walk U_s = R(abar) M R(abar) is chiral, sigma_x U_s
      sigma_x = U_s^dag; for beta_A != beta_B it is not (deviation
      proportional to |sin delta_beta|).
E14a  The designed wall: classes, gaps, bound states (the only eigenvalues of
      the wall walk inside the common bulk gaps are +1 and -1), overlaps of
      the launch state with the two modes.
E14b  Return-amplitude averages S_0(T), S_pi(T) of A(t) = <psi0|U^t|psi0>
      for the wall and for controls with the same left domain and launch:
      no wall, and 100 clean walls each with only a pi mode, only a 0 mode,
      or none. The decisive quantity is min(S_0, S_pi).
E14c  Intensity only: probability P(t) at the launch site and even-odd
      contrast D(T) = |P(T) - P(T-1) + P(T-2) - P(T-3)| / 2, for the wall
      and the same controls.
E14d  The fast (glide-free) simulation agrees with the explicit
      construction U = Gamma F^dag Gamma^-1 F of the library.
E14e  Coin errors: Gaussian errors on every coin angle (keep K) and random
      phases diag(1, e^{i phi}) after every coin (break K), fixed in time
      (static) or redrawn at every step (dynamic); 1000 realisations out to
      T = 12, compared with the largest min(S_0, S_pi) of the controls.
E14f  S_0, S_pi at short times for the A|C wall of Table I with the
      single-site launch of check E6 (small overlaps: slow).
E14g  How common are clean walls? Random sharp (0,0)|(1,1) walls: the wall
      rule (odd numbers of 0 and pi modes) and the fraction binding states
      other than the two protected modes.

Bound states on a ring: the seam is a second wall, so 0 and pi are twofold
degenerate up to tunnelling; eigenvectors come from the complex Schur form
and each near-degenerate cluster is rotated to the states localised at one
wall (see bound_states).

Outputs: figures/fig5_detection.png, printed data blocks.
"""

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
FIGURES = ROOT / "figures"

import numpy as np
from scipy.linalg import schur
from figstyle import plt, C1, C2, C3, INK, INK2, RULE
from spaceglide_walker import (PI, rot, sx, gamma_real, shift_up_real,
                               shift_dn_real, U_profile, batched_U,
                               closed_form_z2, gap_resolved_z2, wall_ring,
                               decay_rate)

rng = np.random.default_rng(2026)
deg = np.radians


# ------------------------------------------------------------------ helpers
def coin(psi, th):
    """Real rotation R(th) = exp(-i th sigma_y / 2) on every site."""
    c, s = np.cos(th / 2), np.sin(th / 2)
    return np.stack([c * psi[..., 0] - s * psi[..., 1],
                     s * psi[..., 0] + c * psi[..., 1]], axis=-1)


def phase(psi, ph):
    """diag(1, e^{i ph}) on every site (breaks K unless ph = 0, pi)."""
    return np.stack([psi[..., 0], np.exp(1j * ph) * psi[..., 1]], axis=-1)


def s_up(p):
    return np.stack([np.roll(p[..., 0], 1, -1), p[..., 1]], axis=-1)


def s_dn(p):
    return np.stack([p[..., 0], np.roll(p[..., 1], -1, -1)], axis=-1)


def step(psi, th, ph=None):
    """One step of the glide-free form,
        U = R(th[3]) S_dn R(th[2]) S_up S_dn R(th[1]) S_up R(th[0]),
    with th = (alpha(x), beta(x), beta(x-1), alpha(x-1)) for the ideal walk.
    ph: optional four phase layers, each applied after its coin."""
    psi = coin(psi, th[0])
    if ph is not None:
        psi = phase(psi, ph[0])
    psi = coin(s_up(psi), th[1])
    if ph is not None:
        psi = phase(psi, ph[1])
    psi = coin(s_up(s_dn(psi)), th[2])
    if ph is not None:
        psi = phase(psi, ph[2])
    psi = coin(s_dn(psi), th[3])
    if ph is not None:
        psi = phase(psi, ph[3])
    return psi


def layers(al, be):
    """The four ideal coin layers (alpha(x), beta(x), beta(x-1), alpha(x-1))."""
    return np.stack([al, be, np.roll(be, 1, -1), np.roll(al, 1, -1)])


def profile(pL, pR, NS):
    """Coin-angle profiles on a ring of NS sites: left domain pL on sites
    0..NS/2-1, right domain pR on NS/2..NS-1; site x is on sublattice x % 2.
    The wall studied lies between sites NS/2 - 1 and NS/2; the seam carries
    the opposite wall, NS/2 sites away."""
    pL, pR = np.asarray(pL, float), np.asarray(pR, float)
    i = np.arange(NS) % 2
    right = np.arange(NS) >= NS // 2
    pick = lambda p, j: np.where(i == 0, p[..., None, j], p[..., None, j + 1])
    return (np.where(right, pick(pR, 0), pick(pL, 0)),
            np.where(right, pick(pR, 2), pick(pL, 2)))


def run(al, be, site, chi, T, err=None):
    """Evolve the single-site launch |NS/2 + site, chi> for T steps.
    Returns P(t) at the launch site, the return amplitude
    A(t) = <psi0|U^t|psi0>, and all site probabilities, for t = 0..T.
    err: None, or t -> (angle errors (4, ..., NS), phases (4, ..., NS) or None)."""
    NS = al.shape[-1]
    assert 2 * T < NS // 2 - 2, "light cone reaches the opposite wall"
    shape = np.broadcast_shapes(al.shape, be.shape)
    psi = np.zeros(shape + (2,), dtype=complex)
    x0 = NS // 2 + site
    psi[..., x0, 0], psi[..., x0, 1] = chi
    th0 = layers(al, be)
    P, A = [np.sum(np.abs(psi) ** 2, -1)], [np.ones(shape[:-1], complex)]
    for t in range(T):
        if err is None:
            psi = step(psi, th0)
        else:
            dth, ph = err(t)
            psi = step(psi, th0 + dth, ph)
        P.append(np.sum(np.abs(psi) ** 2, -1))
        A.append(chi[0] * psi[..., x0, 0] + chi[1] * psi[..., x0, 1])
    P = np.stack(P)
    return P[..., x0], np.stack(A), P


def s_values(A, T):
    """S_0(T) = |mean_{t<=T} A(t)|, S_pi(T) = |mean_{t<=T} (-1)^t A(t)|."""
    sgn = (-1.0) ** np.arange(1, T + 1)
    a = A[1:T + 1]
    return (np.abs(a.mean(0)),
            np.abs((sgn.reshape((-1,) + (1,) * (a.ndim - 1)) * a).mean(0)))


def contrast(Pt, T):
    """Even-odd contrast over the four steps ending at T."""
    return np.abs(Pt[T] - Pt[T - 1] + Pt[T - 2] - Pt[T - 3]) / 2


def classes(p):
    p = np.asarray(p, float)
    X = np.cos((p[..., 0] + p[..., 1]) / 2) * np.cos((p[..., 2] - p[..., 3]) / 2)
    Y = np.cos((p[..., 2] + p[..., 3]) / 2)
    return (X > Y).astype(int), (X > -Y).astype(int), X, Y


def bulk_bands(p, nk=1001):
    ks = np.linspace(0, 2 * PI, nk, endpoint=False)
    return np.angle(np.linalg.eigvals(batched_U(ks, tuple(p)))).ravel()


def bloch_gaps(p, nk=64):
    eps = np.abs(bulk_bands(p, nk))
    return eps.min(), (PI - eps).min()


TOL = 1e-4   # 0 and pi modes of the two walls of a ring split by tunnelling
             # (up to ~1e-5 on 160 sites); other bound states are far away


def bound_states(pL, pR, NS=240, tol=TOL):
    """Eigenpairs of the wall walk on a ring whose quasi-energy lies in the
    common gap of both bulk spectra (more than 0.01 from every band) and
    which carry more than half of their weight within NS/4 sites of the
    central wall. The seam of the ring is a second wall, so 0 and pi are
    (numerically) twofold degenerate. An orthonormal eigenbasis comes from
    the complex Schur form (diagonal for a unitary matrix); each cluster of
    eigenvalues closer than tol is then rotated to diagonalise the weight
    near the central wall, so every vector sits on one wall or the other."""
    al, be = profile(pL, pR, NS)
    Tm, Z = schur(U_profile(al, be).real.astype(complex), output="complex")
    eps = np.angle(np.diag(Tm))
    bands = np.concatenate([bulk_bands(pL), bulk_bands(pR)])
    dist = np.abs(np.angle(np.exp(1j * (eps[:, None] - bands[None, :])))).min(1)
    near = np.repeat(np.abs(np.arange(NS) - NS // 2) <= NS // 4, 2).astype(float)
    clusters = []
    for j in np.flatnonzero(dist > 0.01):
        for c in clusters:
            if abs(np.angle(np.exp(1j * (eps[j] - eps[c[0]])))) < tol:
                c.append(j)
                break
        else:
            clusters.append([j])
    out_e, out_v = [], []
    for c in clusters:
        Q = Z[:, c]
        w, v = np.linalg.eigh(Q.conj().T @ (near[:, None] * Q))
        for wi, vi in zip(w, v.T):
            if wi > 0.5:
                out_e.append(eps[c[0]])
                out_v.append(Q @ vi)
    return np.array(out_e), np.array(out_v).T.reshape(2 * NS, -1)


def mode_content(pL, pR, NS=240):
    """Bound states at the central wall classified as 'pi', '0' or 'other'."""
    e, _ = bound_states(pL, pR, NS)
    kinds = []
    for x in e:
        if abs(x) < TOL:
            kinds.append("0")
        elif PI - abs(x) < TOL:
            kinds.append("pi")
        else:
            kinds.append("other")
    return sorted(kinds)


def real_modes(pL, pR, NS=240):
    """Real normalised 0 mode and pi mode of a clean (1,1) wall."""
    e, V = bound_states(pL, pR, NS)
    out = {}
    for j, x in enumerate(e):
        v = V[:, j] * np.exp(-1j * np.angle(V[np.argmax(np.abs(V[:, j])), j]))
        assert np.abs(v.imag).max() < 1e-8
        out["0" if abs(x) < 1 else "pi"] = (v.real / np.linalg.norm(v.real)).reshape(NS, 2)
    return out["0"], out["pi"]


def q3(v):
    return np.quantile(v, (0.1, 0.5, 0.9), axis=-1)


# ================================================================== E13a
print("E13a -- glide-free form of U = Gamma F^dag Gamma^-1 F")
Ns = 40
Gm, Su, Sd = gamma_real(Ns), shift_up_real(Ns), shift_dn_real(Ns)


def blockdiag(cs):
    M = np.zeros((2 * len(cs), 2 * len(cs)), complex)
    for x, c in enumerate(cs):
        M[2 * x:2 * x + 2, 2 * x:2 * x + 2] = c
    return M


def su2(v):
    v = v / np.linalg.norm(v)
    return np.array([[v[0] + 1j * v[1], v[2] + 1j * v[3]],
                     [-v[2] + 1j * v[3], v[0] - 1j * v[1]]])


worst = {"real": 0.0, "SU(2)": 0.0}
for trial in range(20):
    for kind in worst:
        if kind == "real":
            ca = [rot(a) for a in rng.uniform(-2 * PI, 2 * PI, Ns)]
            cb = [rot(b) for b in rng.uniform(-2 * PI, 2 * PI, Ns)]
        else:
            ca = [su2(rng.normal(size=4)) for _ in range(Ns)]
            cb = [su2(rng.normal(size=4)) for _ in range(Ns)]
        Ca, Cb = blockdiag(ca), blockdiag(cb)
        F = Sd @ Cb @ Su @ Ca
        U = Gm @ F.conj().T @ Gm.conj().T @ F
        prime = [sx @ c.conj().T @ sx for c in ca], [sx @ c.conj().T @ sx for c in cb]
        if kind == "real":
            assert np.abs(np.array(prime[0]) - np.array(ca)).max() < 1e-15
        Ca1 = blockdiag(prime[0][-1:] + prime[0][:-1])       # site x gets c(x-1)
        Cb1 = blockdiag(prime[1][-1:] + prime[1][:-1])
        U_free = Ca1 @ Sd @ Cb1 @ Su @ Sd @ Cb @ Su @ Ca
        worst[kind] = max(worst[kind], np.abs(U - U_free).max())
print(f"  20 random coin profiles each, ring of {Ns} sites: max |U - U_free| = "
      f"{worst['real']:.1e} (real coins), {worst['SU(2)']:.1e} (SU(2) coins)")
S_cond = np.zeros((2 * Ns, 2 * Ns))
for x in range(Ns):
    S_cond[2 * ((x + 1) % Ns), 2 * x] = 1             # up: x -> x + 1
    S_cond[2 * ((x - 1) % Ns) + 1, 2 * x + 1] = 1     # down: x -> x - 1
print(f"  S_up and S_dn commute ({np.abs(Su @ Sd - Sd @ Su).max():.1e}), and "
      f"S_up S_dn is the conditional shift (up +1, down -1): "
      f"{np.abs(Su @ Sd - S_cond).max():.1e}")

# ================================================================== E13b
print("\nE13b -- only alpha_A + alpha_B matters in the bulk")
worst_spec, worst_id = 0.0, 0.0
ks = np.linspace(0, 2 * PI, 33)
for trial in range(200):
    p = rng.uniform(-PI, PI, 4)
    ab = (p[0] + p[1]) / 2
    e1 = np.sort(np.angle(np.linalg.eigvals(batched_U(ks, tuple(p)))), axis=1)
    e2 = np.sort(np.angle(np.linalg.eigvals(
        batched_U(ks, (ab, ab, p[2], p[3])))), axis=1)
    worst_spec = max(worst_spec, np.abs(np.exp(1j * e1) - np.exp(1j * e2)).max())
for trial in range(10):
    al, be = rng.uniform(-PI, PI, Ns), rng.uniform(-PI, PI, Ns)
    U = U_profile(al, be).real
    Ra = blockdiag([rot(a) for a in al])
    Rsig = blockdiag([rot(a) for a in al + np.roll(al, 1)])
    M = (Sd @ blockdiag([rot(b) for b in np.roll(be, 1)]) @ Su @ Sd
         @ blockdiag([rot(b) for b in be]) @ Su)
    worst_id = max(worst_id, np.abs(Ra @ U @ Ra.T - Rsig @ M).max())
print(f"  Bloch spectra at (aA, aB, bA, bB) and (abar, abar, bA, bB): "
      f"max difference {worst_spec:.1e} over 200 random points")
print(f"  R(alpha) U R(alpha)^-1 = R(alpha(x) + alpha(x-1)) M for random "
      f"profiles: {worst_id:.1e}")
# Staggered beta is what removes the ordinary chiral symmetry. A separate
# random stream keeps every later draw (E14) unchanged.
rng_c = np.random.default_rng(13)
Sx = blockdiag([sx] * Ns)
dev_eq, dev_neq = [], []
for trial in range(50):
    ab, bA, bB = rng_c.uniform(-PI, PI, 3)
    Rb = blockdiag([rot(ab)] * Ns)
    for be, out in ((np.full(Ns, bA), dev_eq),
                    (np.where(np.arange(Ns) % 2 == 0, bA, bB), dev_neq)):
        M = (Sd @ blockdiag([rot(b) for b in np.roll(be, 1)]) @ Su @ Sd
             @ blockdiag([rot(b) for b in be]) @ Su)
        Us = Rb @ M @ Rb
        out.append(np.abs(Sx @ Us @ Sx - Us.conj().T).max()
                   / (1.0 if out is dev_eq else abs(np.sin((bA - bB) / 2))))
print(f"  U_s = R(abar) M R(abar), 50 random points: sigma_x U_s sigma_x = U_s^dag "
      f"to {max(dev_eq):.1e} for beta_A = beta_B; for beta_A != beta_B the "
      f"deviation divided by |sin delta_beta| lies between {min(dev_neq):.2f} "
      f"and {max(dev_neq):.2f}")

# ================================================================== E14a
PL_DEG, PR_DEG = (153, 99, -134, -61), (-160, 35, -71, -116)
SITE, CHI_DEG = -1, 153
pL, pR = deg(np.array(PL_DEG, float)), deg(np.array(PR_DEG, float))
chi = np.array([np.cos(deg(CHI_DEG)), np.sin(deg(CHI_DEG))])
print("\nE14a -- designed wall; angles (alpha_A, alpha_B, beta_A, beta_B) in degrees")
for lab, p, pd in (("left ", pL, PL_DEG), ("right", pR, PR_DEG)):
    r = gap_resolved_z2(tuple(p))
    assert (r["zeta0"], r["zetapi"]) == closed_form_z2(tuple(p))[:2]
    print(f"  {lab} {pd}: class ({r['zeta0']},{r['zetapi']}), gaps "
          f"({r['gap0']:.3f}, {r['gappi']:.3f}), localisation lengths "
          f"(1/kappa_0, 1/kappa_pi) = ({1 / decay_rate(tuple(p), '0'):.2f}, "
          f"{1 / decay_rate(tuple(p), 'pi'):.2f}) cells; "
          f"alpha_A + alpha_B = {(pd[0] + pd[1] + 180) % 360 - 180} deg, "
          f"delta_beta = {(pd[2] - pd[3]) / 2:.1f} deg")
for NS in (240, 400):
    kinds = mode_content(pL, pR, NS)
    print(f"  ring of {NS} sites: states bound to the wall (inside the common "
          f"bulk gaps): {kinds}")
    assert kinds == ["0", "pi"]
m0, mp = real_modes(pL, pR, 240)
x0 = 120 + SITE
c0, cp = m0[x0] @ chi, mp[x0] @ chi
Dinf = 4 * abs(c0 * cp * (m0[x0] @ mp[x0]))
print(f"  launch: site {SITE:+d} from the wall, real coin state at "
      f"{CHI_DEG} deg; overlaps |c_0|^2 = {c0 ** 2:.3f}, |c_pi|^2 = {cp ** 2:.3f}")
print(f"  predicted T -> infinity: S_0 -> {c0 ** 2:.3f}, S_pi -> {cp ** 2:.3f}, "
      f"intensity contrast D -> 4|c_0 c_pi m_0(x0).m_pi(x0)| = {Dinf:.3f}")

# ================================================================== E14d
print("\nE14d -- glide-free simulation vs explicit Gamma F^dag Gamma^-1 F")
NS, T = 200, 45
al, be = profile(pL, pR, NS)
_, A_fast, Pfull = run(al, be, SITE, chi, T)
U = U_profile(al, be)
psi0 = np.zeros(2 * NS, complex)
psi0[2 * (NS // 2 + SITE):2 * (NS // 2 + SITE) + 2] = chi
psi, errP, errA = psi0.copy(), 0.0, 0.0
for t in range(1, T + 1):
    psi = U @ psi
    errP = max(errP, np.abs((np.abs(psi.reshape(NS, 2)) ** 2).sum(1) - Pfull[t]).max())
    errA = max(errA, abs(np.vdot(psi0, psi) - A_fast[t]))
print(f"  over {T} steps: site probabilities agree to {errP:.1e}, return "
      f"amplitudes to {errA:.1e}")
NSL = 420
_, A_long, _ = run(*profile(pL, pR, NSL), SITE, chi, 100)
s0l, spl = s_values(A_long, 100)
print(f"  T = 100: S_0 = {s0l:.3f}, S_pi = {spl:.3f} (predicted {c0 ** 2:.3f}, "
      f"{cp ** 2:.3f})")

# ================================================================== E14b/c
print("\nE14b -- return-amplitude averages; wall vs controls (same left domain "
      "and launch)")
NS, TMAX = 80, 16
Pw, Aw, _ = run(*profile(pL, pR, NS), SITE, chi, TMAX)
PuL, AuL, _ = run(*profile(pL, pL, NS), SITE, chi, TMAX)
PuR, AuR, _ = run(*profile(pR, pR, NS), SITE, chi, TMAX)
pool = rng.uniform(-PI, PI, (60000, 4))
z0, zp, X, Y = classes(pool)
deep = np.minimum(np.abs(X - Y), np.abs(X + Y)) > 0.2
controls = {}
for name, tgt, want in (("pi only", (0, 1), ["pi"]),
                        ("0 only", (1, 0), ["0"]),
                        ("none", (0, 0), [])):
    keep = []
    for q in pool[deep & (z0 == tgt[0]) & (zp == tgt[1])]:
        if min(bloch_gaps(q, 48)) < 0.25:
            continue
        if mode_content(pL, q, NS=160) == want:
            keep.append(q)
        if len(keep) == 100:
            break
    keep = np.array(keep)
    P, A, _ = run(*profile(np.broadcast_to(pL, keep.shape), keep, NS),
                  SITE, chi, TMAX)
    controls[name] = (P, A, keep)
    print(f"  clean walls '{name}' (right domain of class {tgt}): {len(keep)}")
Ts = np.arange(2, TMAX + 1)
print("  S_0(T), S_pi(T):  wall | no wall (L, R) | median [90%] over clean "
      "pi-only, 0-only, no-mode walls")
for TT in (2, 4, 6, 8, 10, 12, 16):
    s = f"   T={TT:2d}  ({s_values(Aw, TT)[0]:.3f}, {s_values(Aw, TT)[1]:.3f})"
    for A in (AuL, AuR):
        s += f" | ({s_values(A, TT)[0]:.3f}, {s_values(A, TT)[1]:.3f})"
    for name in ("pi only", "0 only", "none"):
        a0, ap = s_values(controls[name][1], TT)
        s += (f" | ({np.median(a0):.3f} [{np.quantile(a0, .9):.3f}], "
              f"{np.median(ap):.3f} [{np.quantile(ap, .9):.3f}])")
    print(s)
print("  both signals at once, m(T) = min(S_0, S_pi):  wall | no wall (L, R) | "
      "90% and max over each control class (number of controls with m >= wall)")
for TT in range(4, TMAX + 1):
    mw = min(s_values(Aw, TT))
    s = (f"   T={TT:2d}  {mw:.3f} | {min(s_values(AuL, TT)):.3f} "
         f"{min(s_values(AuR, TT)):.3f}")
    for name in ("pi only", "0 only", "none"):
        m = np.minimum(*s_values(controls[name][1], TT))
        s += f" | {np.quantile(m, .9):.3f} {m.max():.3f} ({int((m >= mw).sum())})"
    print(s)

print("\nE14c -- intensity only: P(t) at the launch site and contrast D(T)")
print("  P(t), t = 1..12")
for lab, P in (("wall", Pw), ("no wall, L", PuL), ("no wall, R", PuR)):
    print(f"    {lab:11s}" + " ".join(f"{v:.3f}" for v in P[1:13]))
print("  D(T):  wall | no wall (L, R) | median [90%] max (number >= wall) over "
      "clean pi-only, 0-only, no-mode walls")
for TT in (5, 6, 7, 8, 10, 12, 16):
    dw = contrast(Pw, TT)
    s = f"   T={TT:2d}  {dw:.3f} | {contrast(PuL, TT):.3f} {contrast(PuR, TT):.3f}"
    for name in ("pi only", "0 only", "none"):
        d = contrast(controls[name][0], TT)
        s += (f" | {np.median(d):.3f} [{np.quantile(d, .9):.3f}] {d.max():.3f} "
              f"({int((d >= dw).sum())})")
    print(s)
print("  controls with D >= wall at T = 10 or 12: class, right domain (deg), "
      "its gaps (Delta_0, Delta_pi)")
for name in ("pi only", "0 only", "none"):
    d = np.maximum(contrast(controls[name][0], 10) - contrast(Pw, 10),
                   contrast(controls[name][0], 12) - contrast(Pw, 12))
    for q in controls[name][2][d >= 0]:
        print(f"    {name:8s} {np.degrees(q).round(0)}  gaps "
              f"{np.round(bloch_gaps(q, 2001), 3)}")
gl = np.array([min(bloch_gaps(q, 2001)[1], bloch_gaps(pL, 2001)[1])
               for q in controls["0 only"][2]])
print(f"  for comparison, smaller pi gap of the two domains over all 0-only "
      f"controls: median {np.median(gl):.3f}, 10% {np.quantile(gl, .1):.3f}")

# ================================================================== E14e
print("\nE14e -- coin errors, 1000 realisations: median [10%, 90%]")
NS, K = 60, 1000
al, be = profile(pL, pR, NS)
al, be = np.broadcast_to(al, (K, NS)), np.broadcast_to(be, (K, NS))


def error_model(dth, dph, dynamic):
    dth, dph = deg(dth), deg(dph)
    fixed = (dth * rng.normal(size=(4, K, NS)),
             dph * rng.normal(size=(4, K, NS)) if dph else None)

    def f(t):
        if not dynamic:
            return fixed
        return (dth * rng.normal(size=(4, K, NS)),
                dph * rng.normal(size=(4, K, NS)) if dph else None)
    return f


TE = 12
m_ctrl = {TT: max(np.minimum(*s_values(controls[n][1], TT)).max() for n in controls)
          for TT in (6, 8, 12)}
print("  largest min(S_0, S_pi) over the 300 control walls: "
      + ", ".join(f"{m_ctrl[TT]:.3f} (T={TT})" for TT in (6, 8, 12)))
robust = {}
for lab, dth, dph, dyn in (("angles 5 deg, static", 5, 0, False),
                           ("angles 5 deg, dynamic", 5, 0, True),
                           ("phases 5 deg, static", 0, 5, False),
                           ("phases 5 deg, dynamic", 0, 5, True),
                           ("both 5 deg, dynamic", 5, 5, True),
                           ("both 10 deg, dynamic", 10, 10, True)):
    P, A, _ = run(al, be, SITE, chi, TE, err=error_model(dth, dph, dyn))
    robust[lab] = (P, A)
    out = []
    for TT in (6, 8, 12):
        a0, ap = s_values(A, TT)
        q0, qp, qd = q3(a0), q3(ap), q3(contrast(P, TT))
        beat = (np.minimum(a0, ap) > m_ctrl[TT]).mean()
        out.append(f"T={TT:2d}: S_0 {q0[1]:.3f} [{q0[0]:.3f}, {q0[2]:.3f}], "
                   f"S_pi {qp[1]:.3f} [{qp[0]:.3f}, {qp[2]:.3f}], "
                   f"D {qd[1]:.3f} [{qd[0]:.3f}, {qd[2]:.3f}]; "
                   f"min(S_0, S_pi) above every control wall: {100 * beat:.1f}%")
    print(f"  {lab:21s} " + "\n  " + " " * 22 + ("\n  " + " " * 22).join(out))

# ================================================================== E14f
print("\nE14f -- S_0, S_pi at short times, A|C wall of Table I, launch of E6")
BETA = (-1.24, -1.39)
REP_A = (2.094395102393195, 2.7227136331111534) + BETA
REP_C = (2.8274333882308134, -1.0995574287564276) + BETA
REP_C2 = (0.6, 0.9) + BETA
Nc = 60
U_t = wall_ring(Nc, REP_A, REP_C, w=3)
U_c = wall_ring(Nc, REP_C, REP_C2, w=3)
Nsr = 2 * Nc
wall_site = 2 * (Nc // 4)
Tm, V = schur(np.asarray(U_t, complex), output="complex")
eps = -np.angle(np.diag(Tm))
xs = np.arange(Nsr)
dwall = np.minimum(np.abs(xs - wall_site), Nsr - np.abs(xs - wall_site))
mask = np.repeat((dwall <= 24).astype(float), 2)
wts = []
for dist in (np.abs(eps), PI - np.abs(eps)):
    idx = np.argsort(dist)[:2]
    Q = V[:, idx]                                       # orthonormal Schur vectors
    wv, vv = np.linalg.eigh(Q.conj().T @ (mask[:, None] * Q))
    wts.append(np.abs(Q @ vv[:, -1]) ** 2)
best = int(np.argmax(np.minimum(*wts)))
print(f"  launch of E6: site {best // 2}, coin {'up' if best % 2 == 0 else 'down'}"
      f"; overlaps {wts[0][best]:.3f} (0 mode), {wts[1][best]:.3f} (pi mode)")
Tlist = (5, 10, 20, 50, 100, 200)
for lab, U in (("A|C wall ", U_t), ("C|C' wall", U_c)):
    psi0 = np.zeros(2 * Nsr, complex)
    psi0[best] = 1
    psi, a0, ap, sgn, rows = psi0.copy(), 0j, 0j, 1.0, []
    for t in range(1, max(Tlist) + 1):
        psi = U @ psi
        sgn = -sgn
        amp = np.vdot(psi0, psi)
        a0 += amp
        ap += sgn * amp
        if t in Tlist:
            rows.append((abs(a0) / t, abs(ap) / t))
    print(f"  {lab}  T = " + ", ".join(str(t) for t in Tlist))
    print("     S_0  " + "  ".join(f"{r[0]:.3f}" for r in rows))
    print("     S_pi " + "  ".join(f"{r[1]:.3f}" for r in rows))

# ================================================================== E14g
print("\nE14g -- random sharp (0,0)|(1,1) walls: how many are clean?")
L_pool = pool[deep & (z0 == 0) & (zp == 0)]
R_pool = pool[deep & (z0 == 1) & (zp == 1)]
n_ok, n_one, n_clean, extra = 0, 0, 0, []
for qL, qR in zip(L_pool, R_pool):
    if min(bloch_gaps(qL, 48)) < 0.25 or min(bloch_gaps(qR, 48)) < 0.25:
        continue
    kinds = mode_content(qL, qR, NS=160)
    n_ok += 1
    # the wall rule: an odd number of modes at 0 and at pi
    assert kinds.count("0") % 2 == 1 and kinds.count("pi") % 2 == 1, kinds
    n_one += kinds.count("0") == 1 and kinds.count("pi") == 1
    n_clean += kinds == ["0", "pi"]
    extra.append(kinds.count("other"))
    if n_ok == 300:
        break
extra = np.array(extra)
print(f"  {n_ok} walls with both gaps above 0.25 on both sides: all bind an odd "
      f"number of 0 modes and of pi modes ({n_one} exactly one of each); "
      f"{n_clean} bind nothing else; numbers of further bound states among the "
      f"others: {dict(zip(*np.unique(extra[extra > 0], return_counts=True)))}")

# ================================================================== figure
fig, axes = plt.subplots(2, 2, figsize=(7.0, 4.9), constrained_layout=True)
ax_a, ax_b, ax_c, ax_d = axes.ravel()
names = (("pi only", C2, r"$\pi$ mode only"), ("0 only", C3, r"$0$ mode only"),
         ("none", INK2, "no mode"))
rb = robust["both 5 deg, dynamic"][1]
Te = np.arange(2, TE + 1)
for ax, j, title in ((ax_a, 0, r"(a) $S_0(T)$"), (ax_b, 1, r"(b) $S_\pi(T)$")):
    for name, col, lab in names:
        vals = np.array([s_values(controls[name][1], TT)[j] for TT in Ts])
        qq = q3(vals)
        ax.fill_between(Ts, qq[0], qq[2], color=col, alpha=0.15, lw=0)
        ax.plot(Ts, qq[1], color=col, lw=1.0, label=lab)
    for A in (AuL, AuR):
        ax.plot(Ts, [s_values(A, TT)[j] for TT in Ts], ":", color=INK, lw=0.9)
    qe = np.array([q3(s_values(rb, TT)[j]) for TT in Te])
    ax.fill_between(Te, qe[:, 0], qe[:, 2], color=C1, alpha=0.3, lw=0)
    ax.plot(Ts, [s_values(Aw, TT)[j] for TT in Ts], "-o", color=C1, ms=3,
            lw=1.3, label=r"$0$ and $\pi$ modes")
    ax.axhline([c0 ** 2, cp ** 2][j], color=C1, lw=0.7, ls="--")
    ax.set_ylim(0, 0.6)
    ax.set_title(title, loc="left")
ax_a.plot([], [], ":", color=INK, lw=0.9, label="no wall")
ax_a.legend(loc="upper right", fontsize=7, handlelength=1.5, ncol=2)
for name, col, lab in names:
    vals = np.array([np.minimum(*s_values(controls[name][1], TT)) for TT in Ts])
    qq = q3(vals)
    ax_c.fill_between(Ts, qq[0], qq[2], color=col, alpha=0.15, lw=0)
    ax_c.plot(Ts, qq[1], color=col, lw=1.0)
mx = [max(np.minimum(*s_values(controls[n][1], TT)).max() for n in controls)
      for TT in Ts]
ax_c.plot(Ts, mx, "--", color=INK, lw=0.8, label="largest of 300 control walls")
for A in (AuL, AuR):
    ax_c.plot(Ts, [min(s_values(A, TT)) for TT in Ts], ":", color=INK, lw=0.9)
qe = np.array([q3(np.minimum(*s_values(rb, TT))) for TT in Te])
ax_c.fill_between(Te, qe[:, 0], qe[:, 2], color=C1, alpha=0.3, lw=0,
                  label=r"wall, $5^\circ$ errors")
ax_c.plot(Ts, [min(s_values(Aw, TT)) for TT in Ts], "-o", color=C1, ms=3, lw=1.3)
ax_c.set_ylim(0, 0.3)
ax_c.set_title(r"(c) $\min(S_0, S_\pi)$", loc="left")
ax_c.legend(loc="upper right", fontsize=7, handlelength=1.5)
for ax in (ax_a, ax_b, ax_c):
    ax.set_xlabel(r"steps $T$")
    ax.set_xlim(1.5, TMAX + 0.5)
    ax.set_xticks(range(2, TMAX + 1, 2))
t = np.arange(1, 13)
ax_d.plot(t, Pw[1:13], "-o", color=C1, ms=3, lw=1.3, label="wall")
ax_d.plot(t, PuL[1:13], ":^", color=INK, ms=2.5, lw=0.9, label="no wall")
ax_d.set_xlabel(r"step $t$")
ax_d.set_xlim(0.5, 12.5)
ax_d.set_xticks(range(2, 13, 2))
ax_d.set_ylim(0, 0.65)
ax_d.set_title(r"(d) $P(t)$ at the launch site", loc="left")
ax_d.legend(loc="upper right", fontsize=7, handlelength=1.5)
FIGURES.mkdir(exist_ok=True)
fig.savefig(FIGURES / "fig5_detection.png")
print("\nwrote", FIGURES / "fig5_detection.png")
