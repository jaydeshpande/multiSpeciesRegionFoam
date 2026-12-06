"""shellfe.py - shell-side transport in a hollow-fibre bundle, resolved over the whole cross-section.

Study C3 of the CFD plan: how much of the shell side of a parallel-flow module actually works?

Physics (laminar, axially fully developed flow; axial diffusion neglected, Pe > 1e4):
    flow     : -mu lap(w) = G  in the shell liquid,  w = 0 on fibres and the shell wall
    species  :  w dC/dz = D lap(C)
               -D dC/dn = h (C - C*)  on each fibre (membrane + lumen film + partition, liquid basis)
                dC/dn = 0             on the shell wall (and on the outer edge of a Happel cell)
The species equation is parabolic in z, so it is marched from the inlet (implicit Euler, step
doubling) on one 2-D mesh. P1 finite elements on a Delaunay mesh from `triangle`; fibres are
holes bounded by polygons.

Geometries:
    happel(ro, phi)                        single fibre in its free-surface cell (verification)
    bundle(n, ro, R, mode, seed, gap)      n fibres inside a shell of radius R:
                                           'random' (random sequential addition) or 'hex'
The uniform-strip outlet ratio  a = (C_out - C*) / (C_in - C*)  is the per-pass result.
"""
import math
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import triangle as tr


# ----------------------------------------------------------------------------- geometry
def _circle(xc, yc, r, nseg, start=0):
    t = 2 * math.pi * np.arange(nseg) / nseg
    pts = np.c_[xc + r * np.cos(t), yc + r * np.sin(t)]
    seg = np.c_[np.arange(nseg), (np.arange(nseg) + 1) % nseg] + start
    return pts, seg


def happel(ro, phi):
    return {"kind": "happel", "ro": ro, "rH": ro / math.sqrt(phi), "centres": np.zeros((1, 2)), "R": ro / math.sqrt(phi)}


def bundle(n, ro, R, mode="random", seed=0, gap=2e-6, max_tries=4000000):
    """n fibre centres inside a shell of radius R (fibres stay gap/2 clear of the wall and gap apart)."""
    rng = np.random.default_rng(seed)
    if mode == "hex":
        # hexagonal lattice with the spacing that fills the shell at this fibre count
        phi_shell = n * ro ** 2 / R ** 2
        s = ro * math.sqrt(2 * math.pi / (math.sqrt(3) * phi_shell))
        m = int(R / s) + 3
        pts = [(i * s + (j % 2) * s / 2, j * s * math.sqrt(3) / 2) for i in range(-m, m + 1) for j in range(-m, m + 1)]
        pts = np.array(pts)
        pts = pts[np.hypot(pts[:, 0], pts[:, 1]) <= R - ro - gap / 2]
        pts = pts[np.argsort(np.hypot(pts[:, 0], pts[:, 1]))][:n]
        return {"kind": "bundle", "ro": ro, "R": R, "centres": pts, "mode": mode, "seed": seed}
    # random sequential addition with a cell list
    dmin = 2 * ro + gap
    cell = dmin
    grid = {}
    pts = []
    tries = 0
    rmax = R - ro - gap / 2
    while len(pts) < n:
        tries += 1
        if tries > max_tries:
            raise RuntimeError("RSA jammed at %d of %d fibres" % (len(pts), n))
        rr = rmax * math.sqrt(rng.random()); th = 2 * math.pi * rng.random()
        x, y = rr * math.cos(th), rr * math.sin(th)
        ci, cj = int(math.floor(x / cell)), int(math.floor(y / cell))
        ok = True
        for di in (-1, 0, 1):
            for dj in (-1, 0, 1):
                for (px, py) in grid.get((ci + di, cj + dj), ()):
                    if (px - x) ** 2 + (py - y) ** 2 < dmin ** 2:
                        ok = False; break
                if not ok: break
            if not ok: break
        if ok:
            pts.append((x, y)); grid.setdefault((ci, cj), []).append((x, y))
    return {"kind": "bundle", "ro": ro, "R": R, "centres": np.array(pts), "mode": mode, "seed": seed, "tries": tries}


def mesh(geo, nseg=16, hmax=None, quality=28):
    """Triangulate the shell liquid. Returns dict with nodes, triangles, boundary edges and tags
    (tag = fibre index >= 0, -1 shell wall / Happel edge)."""
    ro, c = geo["ro"], geo["centres"]
    P, S, M, H = [], [], [], []
    n0 = 0
    nouter = max(64, int(2 * math.pi * geo["R"] / (2 * math.pi * ro / nseg)))
    p, s = _circle(0.0, 0.0, geo["R"], nouter); P.append(p); S.append(s); M.append(np.full(len(s), 1)); n0 += len(p)
    r_eq = ro * math.sqrt(2 * math.pi / (nseg * math.sin(2 * math.pi / nseg)))  # polygon with the circle's area
    for i, (x, y) in enumerate(c):
        p, s = _circle(x, y, r_eq, nseg, n0); P.append(p); S.append(s); M.append(np.full(len(s), i + 2)); H.append((x, y)); n0 += len(p)
    A = {"vertices": np.vstack(P), "segments": np.vstack(S), "segment_markers": np.concatenate(M)[:, None], "holes": np.array(H)}
    if hmax is None:
        hmax = 2 * math.pi * ro / nseg
    # triangle works best in O(1) coordinates: scale to the fibre radius
    sc = 1.0 / ro
    A2 = {k: (v * sc if k in ("vertices", "holes") else v) for k, v in A.items()}
    opts = "pq%dQa%.10f" % (quality, (hmax * sc) ** 2 * math.sqrt(3) / 4)   # triangle reads no exponent
    T = tr.triangulate(A2, opts)
    X = T["vertices"] / sc
    tri = T["triangles"]
    seg = T["segments"]; mk = T["segment_markers"].ravel()
    tag = np.where(mk == 1, -1, mk - 2)
    return {"X": X, "tri": tri, "bseg": seg, "btag": tag, "geo": geo}


# ----------------------------------------------------------------------------- P1 assembly
def assemble(m):
    X, T = m["X"], m["tri"]
    x, y = X[T, 0], X[T, 1]
    b = np.c_[y[:, 1] - y[:, 2], y[:, 2] - y[:, 0], y[:, 0] - y[:, 1]]
    c = np.c_[x[:, 2] - x[:, 1], x[:, 0] - x[:, 2], x[:, 1] - x[:, 0]]
    area = 0.5 * (b[:, 0] * c[:, 1] - b[:, 1] * c[:, 0])
    if np.any(area <= 0):
        raise ValueError("inverted triangles")
    n = len(X)
    I = np.repeat(T, 3, axis=1).ravel(); J = np.tile(T, 3).ravel()
    Ke = (b[:, :, None] * b[:, None, :] + c[:, :, None] * c[:, None, :]) / (4 * area[:, None, None])
    K = sp.csr_matrix((Ke.ravel(), (I, J)), shape=(n, n))
    Me = area[:, None, None] * (np.ones((3, 3)) + np.eye(3)) / 12.0
    M = sp.csr_matrix((Me.ravel(), (I, J)), shape=(n, n))
    m.update(K=K, M=M, area=area, n=n)
    # fibre boundary edges: 1-D mass matrix
    fe = m["bseg"][m["btag"] >= 0]
    L = np.hypot(*(X[fe[:, 0]] - X[fe[:, 1]]).T)
    Ib = np.c_[fe[:, 0], fe[:, 0], fe[:, 1], fe[:, 1]].ravel(); Jb = np.c_[fe[:, 0], fe[:, 1], fe[:, 0], fe[:, 1]].ravel()
    Bv = (L[:, None] * np.array([2, 1, 1, 2]) / 6.0).ravel()
    m["B"] = sp.csr_matrix((Bv, (Ib, Jb)), shape=(n, n))
    m["fibre_len"] = L.sum()
    m["wall_nodes"] = np.unique(m["bseg"][m["btag"] >= 0].ravel()) if m["geo"]["kind"] == "happel" else \
        np.unique(m["bseg"].ravel())
    m["fibre_nodes"] = np.unique(fe.ravel())
    return m


def weighted_mass(m, w):
    """int w phi_i phi_j with w linear on each triangle (exact)."""
    T, area = m["tri"], m["area"]
    wt = w[T]
    s = wt.sum(axis=1)
    Me = np.empty((len(T), 3, 3))
    for i in range(3):
        for j in range(3):
            if i == j:
                Me[:, i, j] = area * (s + 2 * wt[:, i]) / 30.0
            else:
                Me[:, i, j] = area * (s + wt[:, i] + wt[:, j]) / 60.0
    I = np.repeat(T, 3, axis=1).ravel(); J = np.tile(T, 3).ravel()
    return sp.csr_matrix((Me.ravel(), (I, J)), shape=(m["n"], m["n"]))


def flow(m):
    """Velocity shape for unit pressure gradient / viscosity: -lap(w) = 1, w = 0 on no-slip nodes.
    Happel cell: free outer edge (natural). Bundle: shell wall is no-slip too."""
    n = m["n"]
    f = m["M"] @ np.ones(n)
    fixed = m["wall_nodes"]
    free = np.setdiff1d(np.arange(n), fixed)
    w = np.zeros(n)
    w[free] = spla.spsolve(m["K"][free][:, free].tocsc(), f[free])
    m["w_shape"] = w
    m["q_shape"] = float(np.ones(n) @ (m["M"] @ w))          # flow per unit (G/mu)
    m["void"] = m["area"].sum()
    return w


def march(m, Q, D, h, L, nz=200, z0frac=1e-4, return_profile=False):
    """Mixing-cup outlet ratio a = theta_out/theta_in for a uniform inlet, Robin wall to zero.
    Q flow through the domain [m3/s], D diffusivity, h wall conductance [m/s] (liquid basis),
    L length. Implicit Euler with geometric step growth (nz steps in total)."""
    w = m["w_shape"] * Q / m["q_shape"]
    Mw = weighted_mass(m, w)
    A0 = D * m["K"] + h * m["B"]
    # steps: start at L*1e-6, double until L/nz, then uniform L/nz (few distinct sizes -> few factorizations)
    dzmax = L / nz
    dzq = []
    dz = min(L * z0frac, dzmax)
    while dz < dzmax and sum(dzq) + dz < L:
        dzq.append(dz); dz *= 2
    rest = L - sum(dzq)
    nu = max(1, int(math.ceil(rest / dzmax)))
    dzq += [rest / nu] * nu
    dz0 = dzq[0]
    th = np.ones(m["n"])
    flux_w = np.ones(m["n"]) @ Mw
    cup = [1.0]; zs = [0.0]
    lu, lu_dz = None, None
    z = 0.0
    for dz in dzq:
        if lu is None or abs(dz / lu_dz - 1) > 1e-9:      # step sizes only grow: keep one factorization
            lu = None
            lu, lu_dz = spla.splu((Mw / dz + A0).tocsc()), dz
        th = lu.solve(Mw @ th / dz)
        z += dz
        if return_profile:
            cup.append(float(flux_w @ th) / float(flux_w @ np.ones(m["n"]))); zs.append(z)
    a = float(flux_w @ th) / float(flux_w @ np.ones(m["n"]))
    if return_profile:
        return a, np.array(zs), np.array(cup), th
    return a


# ----------------------------------------------------------------------------- coupling to the process model
def robin(d, comp, abv_w, abv_s, mm=1.0):
    """Wall conductance h [m/s] (wine-liquid basis, per outer area) for everything except the
    shell film: membrane (dusty gas x mm), lumen film and the partition step, from rom.films.
    Also returns the wine-side diffusivity, the wine partition coefficient and the remaining
    resistance (inner-area basis) and the ROM's ideal shell-film resistance."""
    import od_model as om, odcfd, rom
    Kw, Ks, Rt, sh = rom.films(d, comp, abv_w, abv_s, eta_s=1.0, eta_l=1.0, mm=mm)
    R_rest = Rt * (1 - sh[0])
    T = d["T"]; spc = odcfd.sp_of(comp); g = om.gL_from_abv(abv_w)
    Dw = om.D_liquid(spc, T, om.mu_wine(T, g))
    return {"h": Kw / R_rest * d["r_i"] / d["r_o"], "D": Dw, "Kw": Kw, "R_rest": R_rest, "R_shell_ideal": Rt * sh[0]}


def eta_equiv(d, a_fe, rb):
    """Shell-film efficiency eta that makes the reduced model (uniform strip) reproduce a_fe."""
    qw = d["Q_w"] / d["n_fib"]
    Ai = 2 * math.pi * d["r_i"] * d["L"]
    ntu = -math.log(a_fe)
    Rt_eff = rb["Kw"] * Ai / (qw * ntu)
    R_sh = Rt_eff - rb["R_rest"]
    return rb["R_shell_ideal"] / R_sh if R_sh > 0 else float("inf")


def a_rom_uniform(d, rb, eta=1.0):
    qw = d["Q_w"] / d["n_fib"]
    Ai = 2 * math.pi * d["r_i"] * d["L"]
    return math.exp(-rb["Kw"] * Ai / (qw * (rb["R_rest"] + rb["R_shell_ideal"] / eta)))
