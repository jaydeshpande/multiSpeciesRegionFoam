#!/usr/bin/env python3
"""
ref_graetz.py - semi-analytical reference solutions for the verification cases.

Steady, fully developed laminar flow in a tube (radius R, mean velocity Um),
uniform inlet concentration c0, axial diffusion neglected (Pe_R >= 370 in all
verification cases, so the axial-diffusion correction is O(Pe^-2)):

    u(r) dc/dx = D (1/r) d/dr (r dc/dr),   dc/dr(0) = 0,
    wall:  c(R) = 0                       (V1, Dirichlet / classic Graetz)
           -D dc/dr(R) = h c(R)           (V2, Robin through a partitioning membrane)
    with h = K D_m / (R ln(Ro/R))  (steady radial diffusion through the membrane
    annulus, membrane-side concentration = K * liquid concentration, c=0 at Ro).

The radial operator is discretised with second-order finite volumes on N cells;
the generalised symmetric eigenproblem A v = lambda M v (M = u r dr) gives the
exact solution in x: c(x) = V exp(-Lambda x) V^T M c0. Results are computed on
two radial grids (N and 2N) and Richardson-extrapolated, so the reference error
is far below the CFD error being measured.
"""
import numpy as np
from scipy.linalg import eigh


def operator(R, Um, D, N, h=None):
    edges = np.linspace(0.0, R, N + 1)
    rc = 0.5 * (edges[1:] + edges[:-1])
    dr = np.diff(edges)
    u = 2.0 * Um * (1.0 - (rc / R) ** 2)
    # exact cell-averaged weight of u*r over each cell: int u r dr
    def F(r):
        return 2.0 * Um * (r ** 2 / 2.0 - r ** 4 / (4.0 * R ** 2))
    M = F(edges[1:]) - F(edges[:-1])
    A = np.zeros((N, N))
    for i in range(N - 1):
        k = D * edges[i + 1] / (rc[i + 1] - rc[i])
        A[i, i] += k
        A[i + 1, i + 1] += k
        A[i, i + 1] -= k
        A[i + 1, i] -= k
    # wall face
    dw = R - rc[-1]
    if h is None:
        A[-1, -1] += D * R / dw                      # c_wall = 0
    else:
        A[-1, -1] += R / (dw / D + 1.0 / h)          # series: half cell + Robin
    return rc, M, A


def cupmix(x, R, Um, D, N=800, h=None):
    rc, M, A = operator(R, Um, D, N, h)
    lam, V = eigh(A, np.diag(M))                     # V^T M V = I
    a = V.T @ (M * np.ones(N))                       # projection of c0 = 1
    w = V.T @ M                                      # flow-weighted sums
    x = np.atleast_1d(x)
    E = np.exp(-np.outer(x, lam))
    return (E * (a * w)).sum(axis=1) / M.sum()


def cupmix_ref(x, R, Um, D, h=None, N=800):
    c1 = cupmix(x, R, Um, D, N, h)
    c2 = cupmix(x, R, Um, D, 2 * N, h)
    return c2 + (c2 - c1) / 3.0, np.max(np.abs(c2 - c1) / np.maximum(c2, 1e-300))


def h_membrane(K, Dm, R, Ro):
    return K * Dm / (R * np.log(Ro / R))


if __name__ == "__main__":
    R, Ro, Um, L = 110e-6, 150e-6, 0.01, 0.10
    xs = np.array([0.01, 0.025, 0.05, 0.1])
    # sanity: fully developed Sherwood number for Dirichlet wall -> 3.6568
    D = 1e-9
    c = cupmix(np.array([0.3, 0.31]), R, Um, D, 1600)
    k = -np.log(c[1] / c[0]) / 0.01 * Um * R / 2.0
    print("Sh_inf (Dirichlet) =", k * 2 * R / D, " (exact 3.6568)")
    # Robin limit check: Bi -> small gives c_m = exp(-2 h x/(R Um))
    h = 1e-9
    c = cupmix(xs, R, Um, 1e-9, 800, h)
    print("Robin small-Bi:", c, np.exp(-2 * h * xs / (R * Um)))
    for D in (1e-9, 3e-10, 3e-9):
        ref, err = cupmix_ref(xs, R, Um, D)
        print("V1 D=%g" % D, ref, "grid diff", err)
    for K in (1e-4, 1e-3, 1e-2):
        h = h_membrane(K, 5e-7, R, Ro)
        ref, err = cupmix_ref(xs, R, Um, 1e-9, h)
        print("V2 K=%g Bi=%.3g" % (K, h * R / 1e-9), ref, "grid diff", err)


# ---------------------------------------------------------------------------
# Happel free-surface annulus (shell side): r_o <= r <= r_H, u = A(ro^2 - r^2 +
# 2 rH^2 ln(r/ro)), wall r_o: c = 0 (Dirichlet), free surface r_H: dc/dr = 0.
# ---------------------------------------------------------------------------
def happel_operator(ro, rH, Um, D, N):
    edges = np.linspace(ro, rH, N + 1)
    rc = 0.5 * (edges[1:] + edges[:-1])

    def shape(r):
        return ro ** 2 - r ** 2 + 2 * rH ** 2 * np.log(r / ro)

    # exact integral of shape(r) r dr: ro^2 r^2/2 - r^4/4 + 2 rH^2 (r^2/2 ln(r/ro) - r^2/4)
    def F(r):
        return ro ** 2 * r ** 2 / 2 - r ** 4 / 4 + 2 * rH ** 2 * (r ** 2 / 2 * np.log(r / ro) - r ** 2 / 4)
    mean_shape = (F(rH) - F(ro)) * 2 / (rH ** 2 - ro ** 2)
    A = Um / mean_shape
    M = A * (F(edges[1:]) - F(edges[:-1]))
    K = np.zeros((N, N))
    for i in range(N - 1):
        k = D * edges[i + 1] / (rc[i + 1] - rc[i])
        K[i, i] += k; K[i + 1, i + 1] += k; K[i, i + 1] -= k; K[i + 1, i] -= k
    K[0, 0] += D * ro / (rc[0] - ro)      # c(ro) = 0
    return rc, M, K


def happel_cupmix(x, ro, rH, Um, D, N=800):
    rc, M, K = happel_operator(ro, rH, Um, D, N)
    lam, V = eigh(K, np.diag(M))
    a = V.T @ (M * np.ones(N))
    w = V.T @ M
    E = np.exp(-np.outer(np.atleast_1d(x), lam))
    return (E * (a * w)).sum(axis=1) / M.sum(), lam[0]


def happel_ref(x, ro, rH, Um, D, N=800):
    c1, l1 = happel_cupmix(x, ro, rH, Um, D, N)
    c2, l2 = happel_cupmix(x, ro, rH, Um, D, 2 * N)
    return c2 + (c2 - c1) / 3.0, l2 + (l2 - l1) / 3.0, np.max(np.abs(c2 - c1) / np.maximum(c2, 1e-300))


def happel_sh_inf(ro, rH, D=1e-9, Um=1e-3):
    """Fully developed Sherwood number on the outer fibre surface, based on the
    hydraulic diameter of the Happel cell, d_h = 2 (rH^2 - ro^2)/ro."""
    _, lam, _ = happel_ref([0.0], ro, rH, Um, D)
    # dc_m/dx = -lam c_m ; flux balance: Um pi (rH^2-ro^2) lam = k 2 pi ro
    k = Um * (rH ** 2 - ro ** 2) * lam / (2 * ro)
    dh = 2 * (rH ** 2 - ro ** 2) / ro
    return k * dh / D
