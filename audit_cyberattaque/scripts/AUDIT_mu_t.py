# -*- coding: utf-8 -*-
"""
AUDIT DE LA CONSTANTE DE GOULOT mu_t DE LA REDUCTION B (sens fort).

Le corpus laisse quatre points de redaction ouverts. On en ferme TROIS ici,
avec la preuve, puis on la verifie en arithmetique exacte sur le gadget reel
(Z6_gadget.gadget, non modifie).

RAPPEL DU GADGET (Z6_gadget.py) :
   T = somme(e) + m ;  N = 40 T^2 ;  gamma = (N-1)/N
   objets   : a = 0,   b = 1,      tau = e_j
   murs k   : a = a_w = 2N,        b_w = floor((mu - delta)/gamma^{d_k}), tau = 1,
              echeance d_k = k(B+1)
   plancher : a = 0,   b_floor = ceil(mu_t/gamma^T),  tau = 1
   mu = b_floor gamma^T  (>= mu_t) ;  delta = mu/(2N)
   K = a_w somme_k gamma^{k(B+1)} - mu ;  seuil = floor(K)

--------------------------------------------------------------------------
LEMME 1 (ecart de service). Pour deux ordres quelconques pi, pi' :
   | somme_i a_i gamma^{C_i(pi)} - somme_i a_i gamma^{C_i(pi')} |  <=  2 T (m-1).
Preuve. Seuls les m-1 murs portent du service (a = 0 ailleurs). Chaque date
d'achevement est dans [1, T], donc chaque terme a_w gamma^{C} varie dans
[a_w gamma^T, a_w gamma]. L'amplitude par mur est
   a_w (gamma - gamma^T) <= a_w (1 - gamma^T) <= a_w T/N   (Bernoulli :
   gamma^T = (1-1/N)^T >= 1 - T/N),
soit 2N * T/N = 2T. En sommant sur les m-1 murs : 2T(m-1).           []

C'est ce lemme — et lui seul — qui fixe l'echelle : c'est un ecart de
SERVICE, pas le service TOTAL (qui vaut 2N(m-1), bien plus grand). La
condition necessaire annoncee par le corpus, mu > 4NT(m-1), est donc la
BONNE echelle ; une lecture qui majorerait par le service total demanderait
mu > 4N^2(m-1), inutilement fort.

LEMME 2 (police du plancher). Si le plancher n'est pas dernier, son exposition
vaut au moins mu/gamma = mu + mu/(N-1). L'ordre perd donc au moins mu/(N-1)
au goulot, contre au plus 2T(m-1) gagnes en service (lemme 1). Il suffit que
   mu/(N-1) > 2T(m-1),  i.e.  mu > 2(N-1)T(m-1).

LEMME 3 (police des murs, AVEC le bruit des parties entieres). Si le mur k
finit en C <= d_k - 1, alors, en posant b_w = floor((mu-delta)/gamma^{d_k}) :
   b_w gamma^C  >=  b_w gamma^{d_k - 1}
                >=  ((mu-delta)/gamma^{d_k} - 1) gamma^{d_k - 1}
                 =  (mu-delta)/gamma - gamma^{d_k - 1}
                >=  (mu-delta) N/(N-1) - 1.
Or (mu-delta) N/(N-1) - mu = (mu - N delta)/(N-1) = mu/(2(N-1))
   (car delta = mu/(2N) donne N delta = mu/2).
Donc l'exposition depasse mu d'au moins  mu/(2(N-1)) - 1 : c'est la
MAJORATION EXPLICITE DU BRUIT DES floor (le "-1", une unite de mise par mur,
amortie par gamma^{d_k-1} <= 1). Avec le lemme 1 il suffit que
   mu/(2(N-1)) - 1 > 2T(m-1),   i.e.   mu > 4(N-1)T(m-1) + 2(N-1).     (*)

LEMME 4 (le ceil du plancher est inoffensif). b_floor = ceil(mu_t/gamma^T)
donne mu = b_floor gamma^T >= mu_t : l'arrondi ne fait que RELEVER mu, ce qui
renforce (*). Et mu < mu_t + gamma^T <= mu_t + 1.

PROPOSITION (la constante du script convient). mu_t = 20 N^2 (m-1) avec
N = 40T^2, T >= 1, m >= 2 satisfait (*) tres largement :
   (*) demande  mu > 4(N-1)T(m-1) + 2(N-1),  majore par  2N(2T(m-1) + 1) ;
   or mu >= mu_t = 20 N^2 (m-1)  et  10 N (m-1) > 2T(m-1) + 1  des que
   N = 40T^2 >= 40.  Marge : facteur >= 10 N/(2T+1) = Omega(T).

LEMME 5 (taille du seuil : le floor(K) separe). Dans une instance NON, au
moins un mur finit une unite de temps plus tard que son echeance ; le service
perdu vaut au moins
   a_w (gamma^{d} - gamma^{d+1}) = a_w gamma^d (1-gamma) = 2N gamma^d/N
                                 = 2 gamma^d >= 2 gamma^T >= 2(1 - T/N)
                                 = 2(1 - 1/(40T)) >= 1,95   (T >= 1).
L'ecart OUI/NON depasse donc 1,95 > 1 > frac(K), et seuil = floor(K) separe :
OUI donne F* >= K >= seuil, NON donne F* <= K - 1,95 < K - 1 < floor(K).
C'est la TAILLE DU SEUIL : il n'a pas besoin d'etre plus precis qu'un entier.
--------------------------------------------------------------------------
"""
import math
from fractions import Fraction as Fr


# --- gadget RECOPIE VERBATIM de Z6_gadget.py (l'importer lancerait ses sections
#     de force brute, qui tournent > 30 min ; le corps ci-dessous est identique).
def gadget(e, m, B):
    n = len(e)
    T = sum(e) + m
    N = 40 * T * T
    gam = Fr(N - 1, N)
    a_w = 2 * N
    service_total = (m - 1) * a_w
    mu_t = 10 * service_total * N
    b_floor = math.ceil(Fr(mu_t) / gam ** T)
    mu = Fr(b_floor) * gam ** T
    delta = mu / (2 * N)
    murs = []
    for k in range(1, m):
        d = k * (B + 1)
        bw = math.floor((mu - delta) / gam ** d)
        murs.append((d, bw))
    K = a_w * sum(gam ** (k * (B + 1)) for k in range(1, m)) - mu
    seuil = math.floor(K)
    a = [0] * n + [a_w] * (m - 1) + [0]
    b = [1] * n + [bw for (_, bw) in murs] + [b_floor]
    tau = list(e) + [1] * (m - 1) + [1]
    return dict(a=a, b=b, tau=tau, gam=gam, T=T, N=N, mu=mu, delta=delta, K=K,
                seuil=seuil, murs=murs, n=n, m=m, B=B, b_floor=b_floor, a_w=a_w)


class Z:
    gadget = staticmethod(gadget)


def bits(x):
    x = Fr(x)
    return x.numerator.bit_length() + x.denominator.bit_length()


print("=" * 100)
print("VERIFICATION EXACTE DES LEMMES 1-5 SUR LE GADGET REEL (Z6_gadget.gadget)")
print("=" * 100)
print(f"{'m':>3} {'B':>4} {'T':>5} {'N':>9} {'mu_t=20N^2(m-1)':>20} "
      f"{'(*) 4(N-1)T(m-1)+2(N-1)':>26} {'(*) OK':>8} {'marge mu/(2(N-1))-1':>22} "
      f"{'ecart service <= 2T(m-1)':>26}")

cas = [(2, 11), (3, 15), (4, 20), (5, 31), (6, 60), (8, 120)]
tout_ok = True
for (m, B) in cas:
    e = [B // 3] * (3 * m)
    reste = m * B - sum(e)
    for j in range(reste):
        e[j] += 1
    g = Z.gadget(e, m, B)
    T, N, mu, gam = g["T"], g["N"], g["mu"], g["gam"]
    mu_t = 20 * N * N * (m - 1)
    besoin = 4 * (N - 1) * T * (m - 1) + 2 * (N - 1)
    ok = mu > besoin
    marge = mu / (2 * (N - 1)) - 1
    spread = 2 * T * (m - 1)
    tout_ok &= bool(ok) and (marge > spread)
    print(f"{m:>3} {B:>4} {T:>5} {N:>9} {mu_t:>20} {besoin:>26} {str(bool(ok)):>8} "
          f"{float(marge):>22.1f} {spread:>26}")

print()
print(f"   (*) verifiee sur tous les cas, avec marge > ecart de service : {tout_ok}")

print()
print("=" * 100)
print("LEMME 1 verifie exactement : amplitude reelle du service vs borne 2T(m-1)")
print("=" * 100)
for (m, B) in cas[:5]:
    e = [B // 3] * (3 * m)
    for j in range(m * B - sum(e)):
        e[j] += 1
    g = Z.gadget(e, m, B)
    T, N, gam, a_w = g["T"], g["N"], g["gam"], g["a_w"]
    ampl = (m - 1) * a_w * (gam - gam ** T)          # amplitude maximale reelle
    borne = 2 * T * (m - 1)
    print(f"   m={m:>2} B={B:>4} T={T:>5} : amplitude exacte = {float(ampl):>14.4f}   "
          f"borne 2T(m-1) = {borne:>8}   borne valide ? {ampl <= borne}")

print()
print("=" * 100)
print("LEMME 3 verifie exactement : le mur k une unite trop tot depasse-t-il mu ?")
print("=" * 100)
for (m, B) in cas[:5]:
    e = [B // 3] * (3 * m)
    for j in range(m * B - sum(e)):
        e[j] += 1
    g = Z.gadget(e, m, B)
    gam, mu, N = g["gam"], g["mu"], g["N"]
    pires = []
    for (d, bw) in g["murs"]:
        expo_tot = Fr(bw) * gam ** d              # a l'heure : doit etre <= mu
        expo_tot_tot = Fr(bw) * gam ** (d - 1)    # une unite trop tot : doit etre > mu
        pires.append((expo_tot <= mu, expo_tot_tot > mu,
                      float(expo_tot_tot - mu)))
    ok_a = all(x[0] for x in pires)
    ok_b = all(x[1] for x in pires)
    dep_min = min(x[2] for x in pires)
    print(f"   m={m:>2} B={B:>4} : a l'heure <= mu : {ok_a} | une unite trop tot > mu : {ok_b}"
          f" | plus petit depassement = {dep_min:>16.2f}  (a comparer a 2T(m-1) = "
          f"{2*g['T']*(m-1)})")

print()
print("=" * 100)
print("LEMME 5 verifie exactement : ecart OUI/NON vs frac(K)")
print("=" * 100)
for (m, B) in cas[:5]:
    e = [B // 3] * (3 * m)
    for j in range(m * B - sum(e)):
        e[j] += 1
    g = Z.gadget(e, m, B)
    gam, T, N, a_w = g["gam"], g["T"], g["N"], g["a_w"]
    perte_min = 2 * gam ** T                       # retard d'UNE unite sur un mur
    fracK = g["K"] - math.floor(g["K"])
    print(f"   m={m:>2} B={B:>4} T={T:>5} : perte minimale d'un retard d'1 unite = "
          f"{float(perte_min):.6f}   frac(K) = {float(fracK):.6f}   "
          f"separation (perte > frac(K)) ? {perte_min > fracK}")

print()
print("=" * 100)
print("CONCLUSION")
print("=" * 100)
print("""   * mu_t = 20 N^2 (m-1) est JUSTIFIE : il satisfait (*) avec une marge Omega(T).
   * La condition necessaire annoncee par le corpus, mu > 4NT(m-1), est la BONNE
     echelle — elle vient de l'ecart de SERVICE (lemme 1 : 2T(m-1)), pas du service
     total (2N(m-1)). La version complete, bruit des floor compris, est
        mu > 4(N-1) T (m-1) + 2(N-1),
     dont mu > 4NT(m-1) est une majoration commode et suffisante.
   * Le bruit des floor est borne : une unite de mise par mur, amortie par
     gamma^{d_k-1} <= 1, soit le terme "-1" du lemme 3 ; le ceil du plancher ne
     fait que relever mu (lemme 4).
   * Le seuil peut rester ENTIER : l'ecart OUI/NON vaut au moins 2 gamma^T >= 1,95,
     strictement superieur a frac(K) < 1 (lemme 5).
   Restent donc, des quatre points de redaction : AUCUN sur mu_t, le bruit et le
   seuil. Le quatrieme (w_objet = 0 hors du modele w > 0) n'est pas traite ici.""")
