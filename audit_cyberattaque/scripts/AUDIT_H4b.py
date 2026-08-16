# -*- coding: utf-8 -*-
"""
H4-b — LE DOMMAGE QUI SE PROPAGE : phi cesse d'etre une statistique exhaustive.

Le modele du corpus suppose (H4) un dommage PONCTUEL, encaisse en C_i :
    paiement(pi, i) = somme_j a_j gamma^{C_j}  -  b_i gamma^{C_i}
Tout l'edifice (egalisation b_i phi_i = mu, m, N*, lemme du cone, th. 1.4)
repose sur le fait que ce paiement ne depend de la loterie du defenseur QUE
par le vecteur d'exposition phi_i = E[gamma^{C_i}].

On relache H4 d'un cran, de la facon la plus naturelle dans le contexte
(rancongiciel) : un segment rebranche encore compromis n'abime pas que
lui-meme, il re-chiffre AUSSI le perimetre deja remis en service :
    paiement(pi, i) = somme_j a_j gamma^{C_j} - b_i gamma^{C_i}
                      - rho * somme_{j : C_j < C_i} gamma^{C_j}

CONTRE-EXEMPLE CHERCHE : deux loteries d'ordres x et x' de MEME phi, de
valeurs DIFFERENTES. Si on en trouve un, phi n'est plus exhaustive et
l'egalisation au goulot n'a plus d'objet.

ATTENTION AU PIEGE : a durees EGALES il n'y a pas de contre-exemple, car
somme_{j avant i} gamma^{C_j} ne depend alors que de la POSITION de i, donc
de gamma^{C_i} lui-meme. Il faut des durees HETEROGENES. (Premiere tentative
faite a tau = 1 : ecart nul — c'est un artefact du cas homogene.)
"""
import itertools
from fractions import Fraction as F


def dates(order, tau):
    C = {}; t = F(0)
    for s in order:
        t += tau[s]; C[s] = t
    return C


def paiement(order, i, a, b, tau, g, rho):
    C = dates(order, tau)
    svc = sum(a[j] * g ** C[j] for j in range(len(a)))
    prop = sum(g ** C[j] for j in range(len(a)) if C[j] < C[i])
    return svc - b[i] * g ** C[i] - rho * prop


def phi_mix(mix, tau, g, q):
    out = []
    for i in range(q):
        s = F(0)
        for (p, x) in mix:
            s += x * g ** dates(p, tau)[i]
        out.append(s)
    return tuple(out)


def valeur(mix, a, b, tau, g, rho, q):
    """valeur pire-cas de la loterie mix."""
    return min(sum(x * paiement(p, i, a, b, tau, g, rho) for (p, x) in mix)
               for i in range(q))


def rang_affine(pts):
    """rang de la famille des differences (Fractions)."""
    if len(pts) < 2:
        return 0
    rows = [[pts[k][i] - pts[0][i] for i in range(len(pts[0]))] for k in range(1, len(pts))]
    n = len(rows[0]); r = 0
    for c in range(n):
        piv = next((i for i in range(r, len(rows)) if rows[i][c] != 0), None)
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        pv = rows[r][c]; rows[r] = [x / pv for x in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c] != 0:
                f = rows[i][c]
                rows[i] = [rows[i][j] - f * rows[r][j] for j in range(n)]
        r += 1
    return r


def noyau_affine(U):
    """une relation somme lambda_k u^k = 0 avec somme lambda_k = 0, non triviale."""
    k = len(U); q = len(U[0])
    # systeme : q equations (coordonnees) + 1 (somme des lambda) ; inconnues lambda_1..k
    A = [[U[j][i] for j in range(k)] for i in range(q)] + [[F(1)] * k]
    # elimination de Gauss -> base du noyau
    m = len(A); piv_col = []
    Aw = [row[:] for row in A]; r = 0
    for c in range(k):
        piv = next((i for i in range(r, m) if Aw[i][c] != 0), None)
        if piv is None:
            continue
        Aw[r], Aw[piv] = Aw[piv], Aw[r]
        pv = Aw[r][c]; Aw[r] = [x / pv for x in Aw[r]]
        for i in range(m):
            if i != r and Aw[i][c] != 0:
                f = Aw[i][c]
                Aw[i] = [Aw[i][j] - f * Aw[r][j] for j in range(k)]
        piv_col.append(c); r += 1
    libres = [c for c in range(k) if c not in piv_col]
    if not libres:
        return None
    c0 = libres[0]
    lam = [F(0)] * k; lam[c0] = F(1)
    for row_idx, c in enumerate(piv_col):
        lam[c] = -Aw[row_idx][c0]
    return lam


# ------------------------------------------------------------------ instance
q = 3
g = F(4, 5)
tau = [F(1), F(2), F(3)]                 # durees HETEROGENES — le point cle
w = [F(3), F(2), F(1)]
a = [w[i] / (1 - g) for i in range(q)]
b = [a[0] + F(10), a[1] + F(25), a[2] + F(40)]
perms = list(itertools.permutations(range(q)))
U = [tuple(g ** dates(p, tau)[i] for i in range(q)) for p in perms]

print("=" * 88)
print("H4-b  DOMMAGE PROPAGE — phi est-il encore une statistique exhaustive ?")
print("=" * 88)
print(f"   q={q}  gamma={g}  tau={[str(t) for t in tau]} (HETEROGENES)")
print(f"   a = {[str(x) for x in a]}")
print(f"   b = {[str(x) for x in b]}")
print(f"   dimension affine des 6 vecteurs d'exposition u^pi : {rang_affine(U)}")

lam = noyau_affine(U)
if lam is None:
    print("   pas de relation affine — instance inutilisable")
    raise SystemExit(1)

pos = [(perms[k], lam[k]) for k in range(len(perms)) if lam[k] > 0]
neg = [(perms[k], -lam[k]) for k in range(len(perms)) if lam[k] < 0]
sp = sum(x for _, x in pos); sn = sum(x for _, x in neg)
mixA = [(p, x / sp) for p, x in pos]
mixB = [(p, x / sn) for p, x in neg]

print()
print("   Deux loteries construites sur la relation affine :")
print(f"      A = {[(p, str(x)) for p, x in mixA]}")
print(f"      B = {[(p, str(x)) for p, x in mixB]}")
pA, pB = phi_mix(mixA, tau, g, q), phi_mix(mixB, tau, g, q)
print(f"      phi(A) = {[str(x) for x in pA]}")
print(f"      phi(B) = {[str(x) for x in pB]}")
print(f"      phi IDENTIQUES (exact) ? {pA == pB}")

print()
print(f"   {'rho':>8} | {'valeur(A)':>26} | {'valeur(B)':>26} | egales ?")
print("   " + "-" * 78)
for rho in (F(0), F(1), F(7), F(50)):
    vA = valeur(mixA, a, b, tau, g, rho, q)
    vB = valeur(mixB, a, b, tau, g, rho, q)
    print(f"   {str(rho):>8} | {str(vA):>26} | {str(vB):>26} | {vA == vB}")

vA0, vB0 = valeur(mixA, a, b, tau, g, F(0), q), valeur(mixB, a, b, tau, g, F(0), q)
vA7, vB7 = valeur(mixA, a, b, tau, g, F(7), q), valeur(mixB, a, b, tau, g, F(7), q)
print()
print("=" * 88)
if pA == pB and vA0 == vB0 and vA7 != vB7:
    print("   CONTRE-EXEMPLE EXACT ETABLI.")
    print(f"   rho = 0 (H4 du corpus) : meme phi => meme valeur ({vA0}).")
    print(f"   rho = 7 (H4 relachee)  : meme phi, valeurs DIFFERENTES,")
    print(f"                            ecart exact = {vA7 - vB7} = {float(vA7-vB7):.6f}")
    print()
    print("   CONSEQUENCE. Sous H4 relachee, le paiement du defenseur n'est plus une")
    print("   fonction de phi. Or TOUT l'edifice du corpus est ecrit en phi :")
    print("   l'egalisation au goulot b_i phi_i = mu, la definition de mu, l'identite")
    print("   V = somme a_i phi_i - mu, le polytope P du theoreme 1.4, et le lemme du")
    print("   cone (qui projette (1/b_i) sur span{u^pi}). Aucun de ces enonces ne")
    print("   survit tel quel : ils ne sont pas 'a generaliser', ils n'ont plus d'objet.")
    print("   H4 n'est donc PAS une hypothese de confort — c'est la condition qui rend")
    print("   le jeu representable en dimension q au lieu de q!.")
else:
    print("   pas de contre-exemple sur cette instance.")
print("=" * 88)
