# -*- coding: utf-8 -*-
"""
AUDIT DE LA CHAINE DE LA MAJORATION (rapporteur, 16 aout).

On ne re-teste PAS "N* = m" (hunt1.py le fait). On teste les MAILLONS,
separement, pour savoir lequel porte quoi :

  (A1) h0 injectif  ==>  somme := sum_j (K_j - 1) <= m
       [doc 03 annexe A, marche 1 ; doc 10 th. 11.1 marche (1)]
  (A2) N* <= dim G(y_int) + 1                    [Theoreme A, doc 10 §11]
  (A2') dim G(y_int) = somme                     [Proposition 1, doc 10 §11]
  (A3) somme = m ("strate de normalisation") : apparait-elle jamais ?
  (A4) N* >= m                                   [lemme du cone, doc 10 §5 ter]

Consequence testee : si A1, A2 et A2' tiennent SANS exception, alors
       h0 injectif  ==>  N* <= somme + 1 <= m + 1   DETERMINISTE,
sans aucun argument de mesure et sans passer par t. La conjecture N* = m se
reduit alors exactement a exclure somme = m — ce que la marche 2 (hypersurface
de normalisation) fait pour presque tout D.

Tout en Fractions exactes, via engine.py (moteur du corpus).
"""
import sys, itertools
from fractions import Fraction as F
import numpy as np
import engine as E


def rank_exact(rows):
    A = [list(r) for r in rows]
    if not A:
        return 0
    n = len(A[0]); r = 0
    for c in range(n):
        piv = next((i for i in range(r, len(A)) if A[i][c] != 0), None)
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        pv = A[r][c]; A[r] = [x / pv for x in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [A[i][j] - f * A[r][j] for j in range(n)]
        r += 1
        if r == len(A):
            break
    return r


def analyse_fine(I):
    M, q, n = I["M"], I["q"], len(I["perms"])
    v, _ = E.value_exact(I)
    if v is None:
        return None
    Ys = E.vertices([[F(1)] * q], [F(1)],
                    [[M[p][i] for i in range(q)] for p in range(n)], [v] * n, q)
    if not Ys:
        return None
    yint = [sum(y[i] for y in Ys) / len(Ys) for i in range(q)]     # relint de Y*
    S = sorted(i for i in range(q) if yint[i] > 0)
    m = len(S)

    h = [(I["a"][i] - yint[i] * I["b"][i]) * I["c"][i] for i in range(q)]
    idx = sorted(range(q), key=lambda i: (-h[i], i))
    B = [[idx[0]]]
    for i in idx[1:]:
        (B[-1].append(i) if h[i] == h[B[-1][-1]] else B.append([i]))
    somme = sum(len(bl) - 1 for bl in B)
    max_hors_par_bloc = max(sum(1 for i in bl if i not in S) for bl in B)

    BR = [p for p in range(n)
          if all(h[I["perms"][p][t]] >= h[I["perms"][p][t + 1]] for t in range(q - 1))]
    U = [[I["PHI"][p][i] for i in range(q)] for p in BR]
    dimG = rank_exact([[U[k][i] - U[0][i] for i in range(q)] for k in range(1, len(U))])

    Nstar = None
    for kk in range(1, len(BR) + 1):
        for K in itertools.combinations(BR, kk):
            if E.vertices([[F(1)] * kk], [F(1)],
                          [[-M[p][i] for p in K] for i in range(q)], [-v] * q, kk):
                Nstar = kk; break
        if Nstar:
            break

    return dict(m=m, Nstar=Nstar, somme=somme, dimG=dimG, nBR=len(BR),
                max_hors_par_bloc=max_hors_par_bloc, blocs=B, S=S)


rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 424242)
NPI = int(sys.argv[2]) if len(sys.argv) > 2 else 100


def rq(lo, hi, den=1000):
    return F(int(rng.integers(int(lo * den), int(hi * den) + 1)), den)


def gen(kind, q):
    g = F(int(rng.integers(3, 20)), 20)
    if kind == "uniforme":
        tau = [int(rng.integers(1, 6)) for _ in range(q)]
        w = [rq(.5, 5) for _ in range(q)]; D = [rq(1, 60) for _ in range(q)]
    elif kind == "services_egaux":
        tau = list(rng.permutation(np.arange(1, q + 1)).tolist())
        w = [F(2)] * q; D = [rq(1, 60) for _ in range(q)]
    elif kind == "tau_egaux":
        tau = [2] * q; w = [rq(.5, 5) for _ in range(q)]; D = [rq(1, 60) for _ in range(q)]
    elif kind == "mises_serrees":
        tau = [int(rng.integers(1, 4)) for _ in range(q)]
        w = [rq(1.8, 2.2) for _ in range(q)]; D = [rq(28, 32) for _ in range(q)]
    elif kind == "D_bord":
        tau = [int(rng.integers(1, 6)) for _ in range(q)]
        w = [rq(.5, 5) for _ in range(q)]
        D = [F(0) if rng.random() < .5 else rq(1, 60) for _ in range(q)]
    elif kind == "gamma_extreme":
        g = (F(int(rng.integers(1, 6)), 100) if rng.random() < .5
             else F(int(rng.integers(990, 1000)), 1000))
        tau = [int(rng.integers(1, 6)) for _ in range(q)]
        w = [rq(.5, 5) for _ in range(q)]; D = [rq(1, 60) for _ in range(q)]
    else:
        return None
    return w, D, tau, g


KINDS = ["uniforme", "services_egaux", "tau_egaux", "mises_serrees", "D_bord", "gamma_extreme"]

print("=" * 92)
print("AUDIT DES MAILLONS DE LA MAJORATION — exact (Fractions), h0 injectif EXIGE")
print("=" * 92, flush=True)

tot = 0
fail = {"A1 somme<=m": 0, "A2 N*<=dimG+1": 0, "A2' dimG==somme": 0,
        "A4 N*>=m": 0, "marche1 <=1 hors/bloc": 0, "N*<=m+1": 0}
occ = {"somme==m": 0, "somme==m et N*>m": 0, "N*>m": 0}
temoins_sommeM = []

for q in (3, 4):
    for kind in KINDS:
        nk = 0
        for _ in range(NPI):
            gg = gen(kind, q)
            if gg is None:
                continue
            w, D, tau, g = gg
            try:
                I = E.instance(w, D, tau, g)
                if len(set(I["h0"])) != q:
                    continue
                r = analyse_fine(I)
            except Exception:
                continue
            if r is None or r["Nstar"] is None:
                continue
            tot += 1; nk += 1
            if not (r["somme"] <= r["m"]):
                fail["A1 somme<=m"] += 1
            if not (r["Nstar"] <= r["dimG"] + 1):
                fail["A2 N*<=dimG+1"] += 1
            if r["dimG"] != r["somme"]:
                fail["A2' dimG==somme"] += 1
            if not (r["Nstar"] >= r["m"]):
                fail["A4 N*>=m"] += 1
            if r["max_hors_par_bloc"] > 1:
                fail["marche1 <=1 hors/bloc"] += 1
            if not (r["Nstar"] <= r["m"] + 1):
                fail["N*<=m+1"] += 1
            if r["somme"] == r["m"]:
                occ["somme==m"] += 1
                if r["Nstar"] > r["m"]:
                    occ["somme==m et N*>m"] += 1
                if len(temoins_sommeM) < 3:
                    temoins_sommeM.append((q, kind, w, D, tau, g, r))
            if r["Nstar"] > r["m"]:
                occ["N*>m"] += 1
        print(f"   q={q} {kind:16s} : {nk:4d} instances exactes", flush=True)

print(f"\ninstances exactes retenues (h0 injectif) : {tot}\n")
print("MAILLONS — nombre d'ECHECS (0 = le maillon tient sur tout l'echantillon) :")
for k, vv in fail.items():
    print(f"   {k:26s} : {vv:5d}   {'OK' if vv == 0 else '*** ECHEC ***'}")
print()
for k, vv in occ.items():
    print(f"   {k:26s} : {vv:5d}")

if temoins_sommeM:
    print("\n--- temoins sur la strate de normalisation (somme == m) ---")
    for (q, kind, w, D, tau, g, r) in temoins_sommeM:
        print(f"   q={q} {kind}: m={r['m']} N*={r['Nstar']} somme={r['somme']} "
              f"dimG={r['dimG']} blocs={r['blocs']} S={r['S']}")

print()
print("=" * 92)
print("""LECTURE
   Si A1, A2 et A2' ne fautent jamais, la chaine
        h0 injectif  ==>  somme <= m  ==>  N* <= dim G + 1 = somme + 1 <= m + 1
   est DETERMINISTE : sous h0 injectif, N* <= m+1 sans argument de mesure et
   sans passer par t. C'est un enonce que le corpus n'ecrit nulle part, et qui
   est plus fort que "N* <= m+t" des que t >= 2.
   La conjecture N* = m se reduit alors a exclure somme = m, ce que la marche 2
   fait pour presque tout D. Le verrou annonce (Goldman-Tucker, t = 0) n'est
   donc PAS le verrou de la version presque partout.""")
print("=" * 92)
