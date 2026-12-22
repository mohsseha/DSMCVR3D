#!/usr/bin/env python3
"""Numerical check of the exact shortcuts proved in PROFILE.md section 7.

One cell, one step, the same random draws: the old rule (convert all weights to the
local reference, collide, convert back, rescale) against the rewritten rule (weights
stay in the global reference, the factor g is evaluated only where needed, one
exponential per evaluation, energy conservation used for the second partner, rescale
from the change of the sum). Units: most probable speed = 1. Prints the largest
relative difference of the weights; rounding level is expected."""
import math, random


def run(seed, N, rel, nb, wall):
    R = random.Random(seed)
    s = math.sqrt(.5)
    c = [[R.gauss(0, s) for _ in range(3)] for _ in range(N)]
    w = [math.exp(wall * x[0] - wall * wall / 4) for x in c]
    eps2 = (nb / (.26 * N)) ** (2 / 3)
    # local state from the five difference sums (S1-S5)
    d = [1 - x for x in w]
    n = 1 + sum(d) / N                                              # Cell.n0 over n_ref
    u = [sum(di * x[k] for di, x in zip(d, c)) / (N * n) for k in range(3)]
    dc2 = sum(di * (x[0] ** 2 + x[1] ** 2 + x[2] ** 2) for di, x in zip(d, c))
    T = -2 * sum(v * v for v in u) / 3 + 1 / n + 2 * dc2 / (3 * N * n)  # Cell.T over T_ref
    al = math.log(n) - 1.5 * math.log(T) - sum(v * v for v in u) / T    # ln g = al + be.c + ga c^2
    be = [2 * v / T for v in u]
    ga = 1 - 1 / T
    lng = lambda x: al + sum(b * v for b, v in zip(be, x)) + ga * sum(v * v for v in x)
    fm = lambda x, n, u, T: n * T ** -1.5 * math.exp(-sum((a - b) ** 2 for a, b in zip(x, u)) / T)
    pdf = lambda x: fm(x, n, u, T) / fm(x, 1, [0, 0, 0], 1)

    def collide(new):
        r, C, W = random.Random(seed + 1), [list(x) for x in c], list(w)
        MX, evals, hit = 6.0, 0, 0
        W0 = sum(W)
        dW = 0.0
        if not new:
            W = [a * pdf(x) for a, x in zip(W, C)]
        cand = int(N * MX * rel / (2 * math.sqrt(2) * 1.12838))
        k = 0
        while k < cand:
            k += 1
            i, j = r.randrange(N), r.randrange(N)
            v = math.dist(C[i], C[j])
            if new:
                Li, Lj = lng(C[i]), lng(C[j])
                gi, gj = math.exp(Li), math.exp(Lj)
                evals += 2
                wi, wj = W[i] * gi, W[j] * gj                       # local weights, computed on demand
            else:
                wi, wj = W[i], W[j]
            mw = max(1, wi, wj)
            if mw * v > MX:
                MX = 1.1 * mw * v
                cand = int(N * MX * rel / (2 * math.sqrt(2) * 1.12838))
            p = v / MX
            if r.random() < p:
                hit += 1
                avg = []
                for a in (i, j):
                    ball = [q for q in range(N) if sum((C[q][m] - C[a][m]) ** 2 for m in range(3)) < eps2]
                    if new:
                        avg.append(sum(W[q] * math.exp(lng(C[q])) for q in ball) / len(ball)); evals += len(ball)
                    else:
                        avg.append(sum(W[q] for q in ball) / len(ball))
                P = avg[0] * avg[1]
                ct = 1 - 2 * r.random(); st = math.sqrt(1 - ct * ct); ph = 2 * math.pi * r.random()
                e = (ct, st * math.cos(ph), st * math.sin(ph))
                m = [.5 * (C[i][q] + C[j][q]) for q in range(3)]
                C[i] = [m[q] + .5 * v * e[q] for q in range(3)]
                C[j] = [m[q] - .5 * v * e[q] for q in range(3)]
                if new:
                    old = W[i] + W[j]
                    G = math.exp(lng(C[i])); evals += 1
                    W[i], W[j] = P / G, P * G / (gi * gj)           # g(A')g(B') = g(A)g(B)
                    dW += W[i] + W[j] - old
                else:
                    W[i] = W[j] = P
            else:
                fi, fj = (1 - wj * p) / (1 - p), (1 - wi * p) / (1 - p)
                if new and i != j:
                    dW += W[i] * (fi - 1) + W[j] * (fj - 1)
                if i == j: assert fi == fj == 1
                W[i] *= fi; W[j] *= fj
        if not new:
            W = [a / pdf(x) for a, x in zip(W, C)]
        scale = W0 / (W0 + dW) if new else W0 / sum(W)
        return [a * scale for a in W], C, hit, evals, cand

    a, Ca, h, _, cand = collide(False)
    b, Cb, _, ev, _ = collide(True)
    assert Ca == Cb
    return max(abs(x - y) / abs(x) for x, y in zip(a, b)), h, cand, ev


if __name__ == "__main__":
    for N, rel, nb, wall in [(100, .0417, 10, .1), (400, .01, 10, .3), (400, .5, 10, .3), (100, .5, 10, .6)]:
        r = [run(s, N, rel, nb, wall) for s in range(20)]
        print(f"N={N} dt/tau={rel} wall={wall}: largest relative difference {max(x[0] for x in r):.1e}"
              f"  (per step: {sum(x[1] for x in r)/20:.1f} collisions, {sum(x[2] for x in r)/20:.0f} candidates, {sum(x[3] for x in r)/20:.0f} evaluations of g)")
