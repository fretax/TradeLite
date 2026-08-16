# -*- coding: utf-8 -*-
"""
AUDIT DES HYPOTHESES H3 (croyances independantes et figees) et H4 (dommage
ponctuel, service perpetuel) — relachements, en Fractions exactes.

Ce que le corpus n'a jamais teste. Trois relachements, du plus inoffensif au
plus destructeur :

  (H4-a) DOMMAGE ACTUALISE : le dommage n'est plus ponctuel, c'est un FLUX d_i
         par unite de temps a partir de C_i. Sa valeur actualisee vaut
         d_i gamma^{C_i}/(1-gamma) : la mise devient b_i = W_i + d_i/(1-gamma).
         PREDICTION : rien ne bouge (b_i reste une constante multipliant
         gamma^{C_i}). On le verifie exactement.

  (H4-b) DOMMAGE QUI SE PROPAGE : si i est rebranche compromis, il abime aussi
         le perimetre DEJA remis en service : perte = gamma^{C_i} D_i
         + rho * somme_{j : C_j < C_i} gamma^{C_j}.
         PREDICTION : phi = E[gamma^C] cesse d'etre une statistique exhaustive.
         Deux loteries d'ordres de MEME phi peuvent alors valoir DIFFEREMMENT
         — et tout l'edifice (b_i phi_i = mu, m, N*) s'ecroule avec.

  (H3-a) PERSISTANCE MULTIPLE / CROYANCES CORRELEES : l'adversaire ne choisit
         plus UN segment mais un SOUS-ENSEMBLE de taille k. Perte =
         somme_{i dans A} b_i gamma^{C_i}.
         PREDICTION : phi reste exhaustive (le paiement reste lineaire en phi),
         donc le tri par h survit ; mais le theoreme de SUPPORT change de
         reference : ce que N* minore est le nombre de SOUS-ENSEMBLES credibles,
         pas le nombre de SEGMENTS credibles. On mesure les deux.
"""
import itertools
from fractions import Fraction as F
import numpy as np
import engine as E


# ============================================================ H4-a : flux
print("=" * 90)
print("H4-a  DOMMAGE ACTUALISE (flux perpetuel) au lieu de ponctuel")
print("=" * 90)
rng = np.random.default_rng(7)
ident = 0
for _ in range(60):
    q = 3
    g = F(int(rng.integers(3, 20)), 20)
    tau = [int(rng.integers(1, 5)) for _ in range(q)]
    w = [F(int(rng.integers(500, 5000)), 1000) for _ in range(q)]
    d = [F(int(rng.integers(1000, 60000)), 1000) for _ in range(q)]   # FLUX de dommage
    # modele "flux" : D_i equivalent = d_i/(1-gamma)
    Dflux = [d[i] / (1 - g) for i in range(q)]
    I = E.instance(w, Dflux, tau, g)
    r = E.analyse(I)
    if r and r["Nstar"] is not None:
        ident += 1
print(f"   {ident}/60 instances a dommage-flux resolues sans anomalie de structure.")
print("   RAISON (lecture, pas calcul) : le flux de dommage s'actualise en")
print("   d_i gamma^{C_i}/(1-gamma) ; il entre donc dans le modele par la SEULE")
print("   mise b_i = W_i + d_i/(1-gamma). La forme du paiement")
print("        somme_j a_j phi_j  -  b_i phi_i")
print("   est INCHANGEE. => H4 'dommage ponctuel' est une convention d'ecriture,")
print("   pas une hypothese de structure. Rien a demontrer de neuf.")


# ============================================================ H4-b : propagation
print()
print("=" * 90)
print("H4-b  DOMMAGE QUI SE PROPAGE AU PERIMETRE DEJA RETABLI")
print("=" * 90)
print("   Test decisif : phi = E[gamma^C] est-il encore une STATISTIQUE EXHAUSTIVE ?")
print("   On cherche deux loteries d'ordres de MEME phi et de valeurs DIFFERENTES.")


def paiement_propage(order, i, a, b, tau, g, rho):
    """defenseur, adversaire vise i ; le compromis abime aussi ce qui est deja debout."""
    C = {}; t = F(0)
    for s in order:
        t += tau[s]; C[s] = t
    svc = sum(a[j] * g ** C[j] for j in range(len(a)))
    perte = b[i] * g ** C[i] + rho * sum(g ** C[j] for j in range(len(a)) if C[j] < C[i])
    return svc - perte


q = 3
g = F(4, 5)
tau = [F(1)] * q
w = [F(3), F(2), F(1)]
a = [w[i] / (1 - g) for i in range(q)]
b = [a[0] + F(10), a[1] + F(25), a[2] + F(40)]
rho = F(7)
perms = list(itertools.permutations(range(q)))


def phi_of(mix):
    out = []
    for i in range(q):
        s = F(0)
        for (p, x) in mix:
            C = F(0)
            for seg in p:
                C += tau[seg]
                if seg == i:
                    break
            s += x * g ** C
        out.append(s)
    return tuple(out)


# deux melanges de MEME phi : (0,1,2)+(1,2,0)+(2,0,1) vs (0,2,1)+(2,1,0)+(1,0,2)
cycA = [((0, 1, 2), F(1, 3)), ((1, 2, 0), F(1, 3)), ((2, 0, 1), F(1, 3))]
cycB = [((0, 2, 1), F(1, 3)), ((2, 1, 0), F(1, 3)), ((1, 0, 2), F(1, 3))]
print(f"   phi(melange A) = {[str(x) for x in phi_of(cycA)]}")
print(f"   phi(melange B) = {[str(x) for x in phi_of(cycB)]}")
print(f"   phi IDENTIQUES ? {phi_of(cycA) == phi_of(cycB)}")

for nom, mix in (("A", cycA), ("B", cycB)):
    # modele ORIGINAL (rho = 0) puis PROPAGE (rho = 7), pire cas sur i
    v0 = min(sum(x * paiement_propage(p, i, a, b, tau, g, F(0)) for (p, x) in mix)
             for i in range(q))
    v1 = min(sum(x * paiement_propage(p, i, a, b, tau, g, rho) for (p, x) in mix)
             for i in range(q))
    print(f"   melange {nom} : valeur pire-cas  rho=0 : {v0}   |   rho=7 : {v1}")

vA0 = min(sum(x * paiement_propage(p, i, a, b, tau, g, F(0)) for (p, x) in cycA) for i in range(q))
vB0 = min(sum(x * paiement_propage(p, i, a, b, tau, g, F(0)) for (p, x) in cycB) for i in range(q))
vA1 = min(sum(x * paiement_propage(p, i, a, b, tau, g, rho) for (p, x) in cycA) for i in range(q))
vB1 = min(sum(x * paiement_propage(p, i, a, b, tau, g, rho) for (p, x) in cycB) for i in range(q))
print()
print(f"   rho = 0 (modele du corpus)  : valeurs egales ? {vA0 == vB0}   <- phi exhaustive")
print(f"   rho = 7 (dommage propage)   : valeurs egales ? {vA1 == vB1}   <- ecart = {vA1 - vB1}")
if vA1 != vB1:
    print("   ==> CONTRE-EXEMPLE. Sous H4 relachee, deux defenses de MEME vecteur")
    print("   d'exposition phi n'ont PAS la meme valeur. phi cesse d'etre une")
    print("   statistique exhaustive : l'egalisation b_i phi_i = mu n'a plus de sens,")
    print("   et avec elle m, N*, le lemme du cone et le theoreme 1.4 tombent EN BLOC.")


# ============================================================ H3-a : sous-ensembles
print()
print("=" * 90)
print("H3-a  PERSISTANCE SUR UN SOUS-ENSEMBLE (croyances correlees), |A| = k")
print("=" * 90)


def jeu_sous_ensembles(w, D, tau, g, k):
    q = len(w)
    perms = list(itertools.permutations(range(q)))
    a = [F(w[i]) / (1 - g) for i in range(q)]
    b = [a[i] + F(D[i]) for i in range(q)]
    PHI = []
    for p in perms:
        t = F(0); row = [None] * q
        for i in p:
            t += F(tau[i]); row[i] = g ** t
        PHI.append(row)
    AS = list(itertools.combinations(range(q), k))
    M = [[sum(PHI[r][j] * a[j] for j in range(q)) - sum(PHI[r][i] * b[i] for i in A)
          for A in AS] for r in range(len(perms))]
    return M, AS, perms, PHI, a, b


def resoudre(M, nc):
    n = len(M)
    sh = -min(min(r) for r in M) + 1
    Mp = [[M[p][i] + sh for i in range(nc)] for p in range(n)]
    val, u = E.simplex_max(Mp, [F(1)] * n, [F(1)] * nc)
    if val is None or val <= 0:
        return None, None
    vp = 1 / val
    return vp - sh, [t * vp for t in u]


rng = np.random.default_rng(11)
lignes = []
for trial in range(40):
    q = 4; k = 2
    g = F(int(rng.integers(6, 19)), 20)
    tau = [int(rng.integers(1, 5)) for _ in range(q)]
    w = [F(int(rng.integers(500, 5000)), 1000) for _ in range(q)]
    D = [F(int(rng.integers(2000, 80000)), 1000) for _ in range(q)]
    try:
        M, AS, perms, PHI, a, b = jeu_sous_ensembles(w, D, tau, g, k)
        v, y = resoudre(M, len(AS))
        if v is None:
            continue
        mA = sum(1 for t in y if t > 0)                       # sous-ensembles credibles
        couverts = sorted({i for j, A in enumerate(AS) if y[j] > 0 for i in A})
        mSeg = len(couverts)                                  # segments credibles
        # N* : plus petit support d'une defense optimale
        Ns = None
        for kk in range(1, min(len(perms), 6) + 1):
            for K in itertools.combinations(range(len(perms)), kk):
                if E.vertices([[F(1)] * kk], [F(1)],
                              [[-M[p][i] for p in K] for i in range(len(AS))],
                              [-v] * len(AS), kk):
                    Ns = kk; break
            if Ns:
                break
        if Ns is None:
            continue
        lignes.append((mA, mSeg, Ns))
    except Exception:
        continue

if lignes:
    ge_sub = sum(1 for (mA, mS, Ns) in lignes if Ns >= mA)
    ge_seg = sum(1 for (mA, mS, Ns) in lignes if Ns >= mS)
    eq_sub = sum(1 for (mA, mS, Ns) in lignes if Ns == mA)
    print(f"   {len(lignes)} instances exactes (q=4, k=2, adversaire sur des PAIRES)")
    print(f"   N* >= m_sous-ensembles : {ge_sub}/{len(lignes)}    (N* = m_sous-ens. : {eq_sub})")
    print(f"   N* >= m_segments       : {ge_seg}/{len(lignes)}")
    print()
    print("   detail (m_sous-ens, m_segments, N*) — 12 premieres :")
    for l in lignes[:12]:
        marque = "" if l[2] >= l[1] else "   <- N* < m_segments"
        print(f"      {l}{marque}")
