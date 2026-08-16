# -*- coding: utf-8 -*-
"""
PREUVE REDIGEE DU THEOREME 1.6 (socle multiple) — et verification de son
MECANISME, pas seulement de sa conclusion.

socle.py verifie la CONCLUSION (0 echec / 956). Ici on verifie les quatre
sous-affirmations de la preuve, une par une, sur chaque echange elementaire.
Si l'une d'elles fautait, la preuve serait fausse meme avec 956 succes.

--------------------------------------------------------------------------
MODELE (valeur retardee, verbatim socle.py) :
   V(pi) = somme_i [ (1-p_i) W_i gamma^{max(C_i, max_{k in Pred(i)} C_k)}
                     - p_i D_i gamma^{C_i} ]
NOYAU COMMUN : Pred(s) = vide pour s dans S0 ; Pred(i) = S0 TOUT ENTIER
pour tout i hors S0. On note M = max_{u dans S0} C_u la date de deblocage.

THEOREME 1.6. Si g_s >= 0 pour tout s dans S0, alors « S0 d'abord (trie par h),
puis le reste (trie par h) » est exactement optimal, quels que soient les
signes des autres g_i.

PREUVE.

Phase 1 — le noyau remonte en prefixe.
Soit pi un ordre ou S0 n'est pas un prefixe. Il existe alors deux positions
adjacentes portant j hors S0 immediatement suivi de s dans S0. On les echange.
Notons t0 la date d'achevement de ce qui precede la paire, de sorte que
   avant :  C_j = t0 + tau_j,          C_s = t0 + tau_j + tau_s ;
   apres :  C_s' = t0 + tau_s = C_s - tau_j,   C_j' = C_s.
Aucune autre date ne bouge. Posons M_{-s} = max_{u dans S0, u != s} C_u,
de sorte que M = max(M_{-s}, C_s) et M' = max(M_{-s}, C_s - tau_j) <= M.

(1) Terme du socle s. Pred(s) = vide, donc sa contribution vaut g_s gamma^{C_s}.
    Delta_1 = g_s (gamma^{C_s - tau_j} - gamma^{C_s})
            = g_s gamma^{C_s - tau_j} (1 - gamma^{tau_j})  >= 0   des que g_s >= 0.

(2) Termes des dependants i hors S0, i != j. Leur C_i ne bouge pas, donc leur
    risque ne bouge pas. Leur valeur est (1-p_i) W_i gamma^{max(C_i, M)} et
    M' <= M, donc max(C_i, M') <= max(C_i, M) :
    Delta_2 >= 0, car (1-p_i) W_i > 0.

(3) Risque de j. C_j' = C_j + tau_s > C_j :
    Delta_risque = p_j D_j (gamma^{C_j} - gamma^{C_j + tau_s}) >= 0.

(4) Valeur de j — le point delicat, et le seul endroit ou « noyau COMMUN »
    est consomme. Comme j est hors S0, sa date de deblocage est M (le noyau
    TOUT ENTIER). Avant : C_j < C_s <= M, donc max(C_j, M) = M.
    Apres : max(C_j', M') = max(C_s, M'). Deux cas :
      - si M_{-s} >= C_s : M = M_{-s} = M', et max(C_s, M') = M ;
      - si M_{-s} <  C_s : M = C_s et M' <= C_s, donc max(C_s, M') = C_s = M.
    Dans les DEUX cas la date de valeur de j vaut M avant comme apres :
    Delta_valeur = 0 EXACTEMENT.
Donc Delta V = Delta_1 + Delta_2 + Delta_risque >= 0.
Chaque echange fait strictement decroitre le nombre d'inversions (couples
(j hors S0, s dans S0) avec j avant s) ; le procede s'arrete donc apres au plus
|S0| . |S0^c| echanges, sur un ordre ou S0 est un prefixe, sans jamais baisser V.

Phase 2 — a l'interieur, c'est le theoreme 1.1.
Si S0 est un prefixe, alors pour tout i hors S0 on a C_i > M, donc
max(C_i, M) = C_i et V(pi) = somme_i g_i gamma^{C_i}. Les echanges adjacents
internes a S0 et internes au complement preservent la classe « S0 prefixe » ;
l'argument d'echange du theoreme 1.1 s'y applique mot pour mot et impose le tri
par h decroissant dans chaque bloc.                                        []

--------------------------------------------------------------------------
OU LA PREUVE CASSE QUAND ON QUITTE LE NOYAU COMMUN — et cela designe
exactement les trois contre-exemples de socle.py :

  * FORET et SOUS-ENSEMBLE (bipartite) : c'est le pas (4) qui tombe. Si
    Pred(j) ne contient pas s, la date de deblocage de j vaut
    M_j = max_{u dans Pred(j)} C_u, qui peut etre < C_s. Alors
    max(C_j, M_j) = C_j et repousser j de tau_s RETARDE vraiment sa valeur :
    Delta_valeur < 0, non compense.

  * CHAINE : c'est le pas (1) qui tombe, avant meme (4). Un membre du noyau
    y a lui-meme un predecesseur (Pred(1) = {0}), donc sa contribution n'est
    pas g_s gamma^{C_s} et l'inegalite « >= 0 des que g_s >= 0 » n'a plus de
    sens.

La frontiere annoncee — « un noyau commun, tout ou rien » — est donc la
bonne, et elle est bonne pour une raison identifiable : le pas (4) exige que
TOUT dependant attende TOUT le noyau.
--------------------------------------------------------------------------
"""
import itertools
import random
import zlib
from fractions import Fraction as F


def dates(order, tau):
    C = {}; t = F(0)
    for i in order:
        t += tau[i]; C[i] = t
    return C


def V(order, tau, p, D, W, g, Pred):
    C = dates(order, tau)
    tot = F(0)
    for i in range(len(tau)):
        d = C[i]
        for k in Pred[i]:
            if C[k] > d:
                d = C[k]
        tot += (1 - p[i]) * W[i] * g ** d - p[i] * D[i] * g ** C[i]
    return tot


def tirage(rnd, q, g, S0):
    tau = [F(rnd.randint(1, 40)) for _ in range(q)]
    w = [F(rnd.randint(1, 50)) for _ in range(q)]
    p = [F(rnd.randint(2, 95), 100) for _ in range(q)]
    D = [F(rnd.randint(20, 3000)) for _ in range(q)]
    W = [w[i] / (1 - g) for i in range(q)]
    gg = [(1 - p[i]) * W[i] - p[i] * D[i] for i in range(q)]
    if any(gg[s] < 0 for s in S0):
        return None
    if all(x > 0 for x in gg):          # on EXIGE le regime a g signes
        return None
    return tau, p, D, W, gg


print("=" * 96)
print("VERIFICATION DU MECANISME DE LA PREUVE — chaque echange elementaire (j hors S0, s dans S0)")
print("=" * 96)
print("On enumere des ordres, on repere chaque paire adjacente (j hors S0, s dans S0),")
print("on l'echange, et on verifie EXACTEMENT les quatre sous-affirmations.")
print()

tot = 0
ko = {"(1) Delta_1 >= 0": 0, "(2) Delta_2 >= 0": 0, "(3) Delta_risque >= 0": 0,
      "(4) Delta_valeur(j) == 0": 0, "somme : Delta V >= 0": 0}

for (kS0, q) in ((1, 4), (2, 4), (2, 5), (3, 5)):
    S0 = list(range(kS0))
    Pred = [[] if i in S0 else list(S0) for i in range(q)]
    for gam in ('199/200', '9/10', '3/5'):
        g = F(gam)
        rnd = random.Random(zlib.crc32(f"preuve|{kS0}|{q}|{gam}".encode()) % 10**6)
        n = 0
        while n < 60:
            d = tirage(rnd, q, g, S0)
            if d is None:
                continue
            tau, p, D, W, gg = d
            n += 1
            for order in itertools.permutations(range(q)):
                for pos in range(q - 1):
                    j, s = order[pos], order[pos + 1]
                    if j in S0 or s not in S0:
                        continue
                    new = list(order)
                    new[pos], new[pos + 1] = s, j
                    new = tuple(new)
                    tot += 1

                    C = dates(order, tau); Cn = dates(new, tau)
                    M = max(C[u] for u in S0); Mn = max(Cn[u] for u in S0)

                    d1 = gg[s] * (g ** Cn[s] - g ** C[s])
                    d2 = F(0)
                    for i in range(q):
                        if i in S0 or i == j:
                            continue
                        av = max(C[i], M); ap = max(Cn[i], Mn)
                        d2 += (1 - p[i]) * W[i] * (g ** ap - g ** av)
                    drisk = p[j] * D[j] * (g ** C[j] - g ** Cn[j])
                    dval = (1 - p[j]) * W[j] * (g ** max(Cn[j], Mn) - g ** max(C[j], M))
                    dV = V(new, tau, p, D, W, g, Pred) - V(order, tau, p, D, W, g, Pred)

                    if d1 < 0:
                        ko["(1) Delta_1 >= 0"] += 1
                    if d2 < 0:
                        ko["(2) Delta_2 >= 0"] += 1
                    if drisk < 0:
                        ko["(3) Delta_risque >= 0"] += 1
                    if dval != 0:
                        ko["(4) Delta_valeur(j) == 0"] += 1
                    if dV < 0:
                        ko["somme : Delta V >= 0"] += 1
                    # la decomposition doit etre une IDENTITE
                    if d1 + d2 + drisk + dval != dV:
                        ko.setdefault("IDENTITE de decomposition", 0)
                        ko["IDENTITE de decomposition"] = ko.get("IDENTITE de decomposition", 0) + 1

print(f"   echanges elementaires testes (exact, Fractions) : {tot}")
print()
for k, vv in ko.items():
    print(f"   {k:30s} : {vv:6d} echec(s)   {'OK' if vv == 0 else '*** ECHEC ***'}")

print()
print("=" * 96)
print("CONTROLE DE LA FRONTIERE : le pas (4) tombe-t-il vraiment sur foret / bipartite ?")
print("=" * 96)


def famille(kind, q):
    if kind == 'noyau_commun':
        S0 = [0, 1]; Pred = [[] if i in (0, 1) else [0, 1] for i in range(q)]
    elif kind == 'foret':
        S0 = [0, 1]; Pred = [[], []] + [[0] if i % 2 == 0 else [1] for i in range(2, q)]
    elif kind == 'bipartite':
        S0 = [0, 1]
        Pred = [[], []] + [[0] if i % 3 == 0 else ([1] if i % 3 == 1 else [0, 1])
                           for i in range(2, q)]
    elif kind == 'chaine':
        S0 = [0, 1]; Pred = [[], [0]] + [[1] for _ in range(2, q)]
    return S0, Pred


for kind in ('noyau_commun', 'foret', 'bipartite', 'chaine'):
    q = 5
    S0, Pred = famille(kind, q)
    g = F('199/200')
    rnd = random.Random(zlib.crc32(f"front|{kind}".encode()) % 10**6)
    n = 0; viol4 = 0; violV = 0; ess = 0
    while n < 40:
        d = tirage(rnd, q, g, S0)
        if d is None:
            continue
        tau, p, D, W, gg = d
        n += 1
        for order in itertools.permutations(range(q)):
            for pos in range(q - 1):
                j, s = order[pos], order[pos + 1]
                if j in S0 or s not in S0:
                    continue
                new = list(order); new[pos], new[pos + 1] = s, j; new = tuple(new)
                ess += 1
                C = dates(order, tau); Cn = dates(new, tau)
                Mj = max([C[u] for u in Pred[j]], default=F(0))
                Mjn = max([Cn[u] for u in Pred[j]], default=F(0))
                dval = (1 - p[j]) * W[j] * (g ** max(Cn[j], Mjn) - g ** max(C[j], Mj))
                if dval != 0:
                    viol4 += 1
                if V(new, tau, p, D, W, g, Pred) < V(order, tau, p, D, W, g, Pred):
                    violV += 1
    print(f"   {kind:14s} : echanges={ess:6d} | pas (4) en defaut (Delta_valeur != 0) : "
          f"{viol4:6d} | echanges FAISANT BAISSER V : {violV:6d}")

print()
print("""   LECTURE. Sur 'noyau_commun', le pas (4) ne faute jamais et aucun echange ne
   fait baisser V : la preuve tourne. Sur 'foret' et 'bipartite', le pas (4)
   faute, et c'est exactement la ou des echanges font baisser V — la preuve ne
   casse donc pas au hasard : elle casse a l'endroit que la redaction designe.
   La frontiere « un noyau commun, tout ou rien » est la bonne, et le pas (4)
   en est la raison.""")
