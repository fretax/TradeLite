# Audit mathématique — modèle de remise en service après cyberattaque

Rapport de relecture (rôle : rapporteur senior, niveau EJOR / IEEE TIFS) du paquet
`PAQUET_20AOUT` (empreinte MD5 `34ed5bcec7539eec034c94ae21c00390`, vérifiée avant audit).

**Le corpus audité n'est pas versionné ici** : ce sont les documents de thèse non publiés
d'un tiers. Seuls figurent dans ce dépôt les scripts d'audit écrits pour la relecture et
le rapport. Les scripts attendent le paquet déposé à côté d'eux (ils importent `engine.py`
et, pour `AUDIT_mu_t.py`, recopient le constructeur de gadget de `Z6_gadget.py`).

## Périmètre

Six cibles, portant uniquement sur les preuves jamais relues. Hors périmètre (déjà couvert
par `COHERENCE.py` et trois audits antérieurs) : cohérence des étiquettes, chiffres de
l'instance hôpital, reproductibilité, renvois et comptes, théorèmes 1.1 et 1.5, réduction
NP ordinaire.

## Scripts

| Script | Ce qu'il établit | Volume |
|---|---|---|
| `AUDIT_chaine.py` | Découple les maillons de la majoration : `somme ≤ m` (marche 1), `dim G = somme` (marche 0), `N* ≤ dim G + 1` (th. A), `N* ≥ m` (lemme du cône). Établit `N* ≤ m+1` **déterministe** sous h⁰ injectif | 830 instances exactes (720 à q=3, 110 à q=4), 0 échec |
| `AUDIT_socle_preuve.py` | Rédige la preuve du théorème 1.6 (socle multiple) et vérifie son **mécanisme** — les 4 sous-affirmations de chaque échange élémentaire — puis localise le pas qui tombe sur forêt / bipartite / chaîne | 59 400 échanges exacts, 0 échec |
| `AUDIT_H4b.py` | Contre-exemple exact au relâchement de H4 (dommage qui se propage) : deux loteries de même φ, valeurs différentes | écart exact `−448/289` |
| `AUDIT_H3_H4.py` | H4-a (flux de dommage) inoffensive ; H3-a (croyances corrélées) change le référent du théorème de support | `N* = m_sous-ens.` 40/40 ; `N* ≥ m_segments` 20/40 |
| `AUDIT_mu_t.py` | Ferme trois des quatre points de rédaction de la réduction B : constante de goulot `μ_t` et sa preuve, bruit des `⌊·⌋`, taille du seuil | lemmes 1–5 vérifiés exactement, m = 2…8 |

Arithmétique exacte (`fractions.Fraction`) partout ; graines fixées. `numpy`, `scipy`, `sympy`.

## Conclusions principales

1. **Doc 03, annexe A ne démontre pas ce qu'il annonce.** Ses quatre marches sont celles de la
   *majoration* (théorème 11.1 de doc 10 §11, rétracté le 16 août). La minoration `N* ≥ m` a une
   preuve entièrement différente (doc 10 §5 ter), absente du doc 03. `V13_lemme_du_cone.py`,
   cité comme fichier de preuve de l'annexe, certifie l'autre argument.
2. **La marche 3 est correcte** et le passage « volume nul ⟹ presque tout `D` » est légitime :
   `D` n'entre que par `b_i = W_i + D_i`, une coordonnée par segment, `h⁰` et `c` indépendants
   de `D`, donc `Φ_{S,σ}` est une submersion en les coordonnées `D_S`.
3. **`t` n'est pas un invariant d'instance** : `t = t(φ*)` dépend du point extrême choisi.
   La lecture correcte est `t := min` sur les points extrêmes de `P`. De plus doc 03 §1.4 dit
   « défense optimale extrême » là où la preuve exige « point extrême du polytope des
   expositions `P` » — objets distincts.
4. **Le comptage de Carathéodory du théorème 1.4 tient** (doc 10 §13.2), lu ligne à ligne.
5. **H4 est la clé de voûte du modèle**, pas une commodité : elle est ce qui rend le paiement
   fonction du seul vecteur d'exposition φ (q nombres au lieu de q!). Le régime de rupture est
   le *couplage* du dommage entre segments.
6. **La « conjecture » `N* = m` p.p. est démontrée par le corpus lui-même** ; sa rétractation du
   16 août ne nomme aucune marche fautive, et aucune des quatre ne faute, ni à la lecture ni sur
   830 instances exactes. Le cadrage Goldman–Tucker est trompeur : GT donne la complémentarité
   stricte à l'*intérieur relatif*, jamais à un sommet ; `t = 0` est strictement plus fort, et
   faux en général (T3). Sous-classes qui se ferment : `q − m ≤ 1` et `dim P = 0`.

## Règles manquantes à `COHERENCE.py`

Signalées comme règles à ajouter, non comme découvertes :

1. `fichiers_a_scanner` ne lit que `.tex` / `.md` ; le paquet étant livré en PDF, le contrôle
   « chaque script cité existe » ne balaie en pratique que `LISEZ_MOI.md`. Extraction PDF
   (pymupdf) : 10 scripts cités manquants.
2. Aucune règle ne vérifie l'existence des **documents et dossiers** cités
   (`RAPPORT_VAGUE11.md`, `vague8/`…`vague12/`, `audit_externe/` — tous absents).
3. Sans `python-pptx`, le script imprime « présentation non scannée » puis conclut
   « le paquet est cohérent » avec code de sortie 0 : vert faux, devrait être bloquant.
