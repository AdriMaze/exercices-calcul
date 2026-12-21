# -*- coding: utf-8 -*-
"""
Génère les 100 exercices (5 parties x 20) dans ../exercices/ et la page de chronométrage.
Usage : python3 generer.py            (énoncés seuls)
        python3 generer.py --corriges (avec corrigés, masqués sauf \\corrigetrue)
"""
import os
import random
import sys
from sympy import Rational as Q
import sympy as sp
from moteur import famille_A, famille_C, BEHAV, LAM, n, P
from rendu import Choc, Ex
from latex import enonce

ICI = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(ICI, '..', 'exercices')

# ------------------------------------------------------------------
#  Jeux de paramètres (calibrations de l'équilibre de long terme initial)
# ------------------------------------------------------------------
# Famille A : IS linéaire (I = ī - bR), LM linéaire, FP Cobb-Douglas
A1 = dict()                                                     # 10 n^{1/2}, y0 = 100
A5 = dict(a0=4, n0=25, c=Q(4, 5), b=100, k=Q(1, 4), h=50, R0=Q(1, 20),
          t0=5, g0=4, i0=6)                                     # 4 n^{1/2}, y0 = 20
A6 = dict(a0=6, n0=36, m0=Q(1, 2), c=Q(2, 3), b=300, k=Q(1, 3), h=100, R0=Q(1, 20),
          t0=6, g0=8, i0=10)                                    # 6 n^{1/2}, y0 = 36
A7 = dict(a0=10, n0=400, m0=Q(1, 4), c=Q(3, 5), b=1000, k=Q(1, 2), h=500, R0=Q(3, 100),
          t0=50, g0=40, i0=50)                                  # 10 n^{1/2}, y0 = 200
A8 = dict(P0=2, c=Q(9, 10), b=400, k=Q(2, 5), h=200, R0=Q(1, 20),
          t0=10, g0=10, i0=20)                                  # P0 = 2
A3 = dict(a0=20, n0=25, m0=Q(1, 2), P0=2, c=Q(3, 5), b=1000, k=Q(2, 5), h=500, R0=Q(1, 50),
          t0=10, g0=25, i0=30)                                  # 20 n^{1/2}, P0 = 2
A2 = dict(alpha=Q(2, 3), fp='inner', a0=10, n0=100, c=Q(4, 5), b=400, k=Q(1, 4), h=100,
          R0=Q(1, 20), t0=15, g0=15, i0=25)                     # (10n)^{2/3}
A9 = dict(alpha=Q(2, 3), a0=1, n0=1000, c=Q(3, 4), b=250, k=Q(1, 2), h=300, R0=Q(1, 25),
          t0=20, g0=25, i0=20)                                  # n^{2/3}
A4 = dict(alpha=Q(1, 3), a0=20, n0=125, m0=Q(1, 3), c=Q(2, 3), b=300, k=Q(1, 2), h=200,
          R0=Q(1, 20), t0=30, g0=20, i0=30)                     # 20 n^{1/3}
A10 = dict(alpha=Q(1, 3), a0=10, n0=8, m0=Q(2, 3), c=Q(1, 2), b=100, k=1, h=100,
           R0=Q(1, 20), t0=4, g0=4, i0=6)                       # 10 n^{1/3}, y0 = 20
AK = dict(a0=1, n0=100, opts={'K'})                             # K^{1/2} n^{1/2}
AK2 = dict(a0=2, n0=100, c=Q(7, 10), b=300, k=Q(3, 10), h=100, R0=Q(1, 20), t0=10, g0=20,
           i0=25, opts={'K'}, extra={'K0': 25})                 # 2 K^{1/2} n^{1/2}
AL = dict(a0=1, n0=100, c=Q(3, 4), b=50, k=Q(1, 2), h=20, R0=Q(1, 20), t0=2, g0=2, i0=3,
          opts={'lam'})                                         # indexation a^λ, y0 = 10
AL2 = dict(alpha=Q(2, 3), a0=1, n0=1000, c=Q(4, 5), b=400, k=Q(1, 4), h=100, R0=Q(1, 20),
           t0=15, g0=15, i0=25, opts={'lam'})                   # indexation, n^{2/3}
# Famille B : investissement en ī/R, LM en ℓ/R (EF 17, CC2 ELB 16, dossier 6 exo 5)
B1 = dict(inv='hyp', c=Q(1, 2), t0=20, g0=10, ib0=2, ell0=1, k=Q(1, 5), R0=Q(1, 20))
B2 = dict(inv='hyp', alpha=Q(2, 3), fp='inner', a0=10, n0=100, c=Q(3, 5), t0=25, g0=10,
          ib0=1, ell0=Q(1, 2), k=Q(1, 5), R0=Q(1, 20))
B3 = dict(inv='hyp', a0=5, n0=4, m0=Q(1, 4), c=Q(1, 2), t0=2, g0=2, ib0=Q(1, 10),
          ell0=Q(1, 10), k=Q(1, 2), R0=Q(1, 20))                # 5 n^{1/2}, y0 = 10
B4 = dict(inv='hyp', alpha=Q(1, 3), a0=10, n0=8, m0=Q(2, 3), c=Q(1, 2), t0=4, g0=2,
          ib0=Q(1, 5), ell0=Q(1, 20), k=Q(1, 2), R0=Q(1, 20))  # 10 n^{1/3}, y0 = 20, 1/R
BL = dict(inv='hyp', a0=1, n0=100, c=Q(1, 2), t0=2, g0=1, ib0=Q(1, 5), ell0=Q(1, 10),
          k=Q(1, 5), R0=Q(1, 20), opts={'lam'})                 # 1/R + indexation
# Famille C : effets de répartition C = Wn/P, y = an, marge procyclique (CC2 ELB 16, EF 25)
C1 = dict()                                                     # I = ī/R
C3 = dict(inv='lin', b=2, R0=Q(1, 10), k=Q(1, 2), extra={'h': 1, 'i0': 1})  # I = ī - bR
C4 = dict(a0=2, y0=4, theta=Q(1, 4), W0=1, k=Q(1, 4), ell=Q(1, 10), ib=Q(1, 5), R0=Q(1, 5))
CL = dict(lam=True)
B7 = dict(inv='hyp', fp='inner', a0=4, n0=25, c=Q(1, 2), t0=2, g0=2, ib0=Q(1, 10),
          ell0=Q(1, 20), k=Q(1, 2), R0=Q(1, 20))               # (4n)^{1/2}, y0 = 10, 1/R
AL3 = dict(alpha=Q(1, 3), a0=1, n0=1000, c=Q(1, 2), b=100, k=Q(1, 2), h=50, R0=Q(1, 20),
           t0=2, g0=2, i0=3, opts={'lam'})                      # indexation, n^{1/3}, y0 = 10
# Nouvelles élasticités de la quasi-offre (α = 3/4, 1/4, 3/5, 2/5)
A11 = dict(alpha=Q(3, 4), a0=2, n0=16, c=Q(3, 5), b=200, k=Q(1, 2), h=100, R0=Q(1, 20),
           t0=4, g0=4, i0=4)                                    # 2 n^{3/4}, y0 = 16
A12 = dict(alpha=Q(1, 4), a0=10, n0=16, c=Q(1, 2), b=100, k=Q(1, 2), h=100, R0=Q(1, 20),
           t0=4, g0=4, i0=6)                                    # 10 n^{1/4}, y0 = 20
A13 = dict(alpha=Q(3, 5), a0=1, n0=32, c=Q(1, 2), b=40, k=Q(1, 2), h=20, R0=Q(1, 20),
           t0=2, g0=2, i0=2)                                    # n^{3/5}, y0 = 8
A14 = dict(alpha=Q(2, 5), a0=5, n0=32, c=Q(3, 5), b=200, k=Q(1, 4), h=50, R0=Q(1, 20),
           t0=5, g0=4, i0=6)                                    # 5 n^{2/5}, y0 = 20
B5 = dict(inv='hyp', alpha=Q(3, 4), a0=2, n0=16, c=Q(1, 2), t0=4, g0=4, ib0=Q(1, 5),
          ell0=Q(1, 10), k=Q(1, 4), R0=Q(1, 20))               # 2 n^{3/4}, 1/R
B6 = dict(inv='hyp', alpha=Q(1, 4), a0=10, n0=16, c=Q(3, 5), t0=5, g0=4, ib0=Q(3, 10),
          ell0=Q(1, 20), k=Q(1, 2), R0=Q(1, 20))               # 10 n^{1/4}, 1/R

SHOWKEY = {'c': 'c', 'gamma': 'gamma', 'a': 'a', 'aC': 'a', 'ibar': 'ibar', 'iprod': 'ibar',
           'ell': 'ell', 'sigma': 'sigma', 'b': 'b', 'k': 'k', 'hM': 'hM', 'v': 'v',
           'kappa': 'kappa', 'e': 'e', 'q': 'q'}


def with_opts(base, *o):
    d = dict(base)
    d['opts'] = set(base.get('opts', set())) | set(o)
    return d


def build(fam, kw, chocs):
    shocked = {SHOWKEY[c[0]] for c in chocs if c[0] in SHOWKEY}
    if fam == 'C':
        return famille_C(shocked=shocked, **kw)
    return famille_A(shocked=shocked, **kw)


# ------------------------------------------------------------------
#  Liste des exercices : (étoiles, titre, famille, paramètres, chocs, accroche)
#  choc = (type, signe) ou (type, signe, 'transitoire')
# ------------------------------------------------------------------
P1 = [
    (0.5, 'Plan de relance', 'A', A11, [('g', 1)],
     "Le gouvernement lance un plan de relance financé par emprunt."),
    (0.5, 'Assouplissement monétaire', 'B', B1, [('M', 1)],
     "La banque centrale augmente la masse monétaire."),
    (0.5, 'Hausse des impôts', 'B', B6, [('t', 1)],
     "Pour réduire le déficit, l'État relève les impôts forfaitaires."),
    (0.5, "Boom de l'investissement", 'B', B4, [('ibar', 1)],
     "Les entreprises investissent massivement dans l'intelligence artificielle."),
    (1, "Dépense financée par l'impôt", 'B', B5, [('gt', 1)],
     "Une hausse des dépenses de défense est intégralement financée par l'impôt."),
    (1, 'Monétisation de la dépense', 'A', A8, [('gM', 1)],
     "La hausse des dépenses publiques est financée par création monétaire ($\\dd\\bar M=P_0\\,\\dd g$)."),
    (1, 'Hausse de la prime de risque', 'A', with_opts(A9, 'sigma'), [('sigma', 1)],
     "Les tensions sur la dette publique font monter la prime de risque exigée par les prêteurs."),
    (1, 'Ruée vers la liquidité', 'A', with_opts(A10, 'ell'), [('ell', 1)],
     "Dans un climat d'incertitude, les agents veulent détenir davantage de monnaie."),
    (1, "Anticipations d'inflation", 'A', with_opts(A12, 'pi'), [('pie', 1)],
     "Les ménages et les entreprises anticipent une inflation plus forte."),
    (1.5, 'Durcissement des conditions de crédit', 'A', A13, [('b', 1)],
     "Les banques durcissent leurs conditions de crédit : l'investissement devient plus sensible au taux."),
    (1.5, "Hausse de l'impôt sur les sociétés", 'A', with_opts(A8, 'taus'), [('taus', 1)],
     "Le taux de l'impôt sur les sociétés augmente, ce qui réduit l'investissement autonome net."),
    (1.5, 'Effet accélérateur', 'A', with_opts(dict(A1, i0=20), 'v'), [('v', 1)],
     "L'investissement dépend de l'activité ($i=\\bar\\imath+vy-bR$) et cette sensibilité augmente."),
    (1.5, 'Dépense publique proportionnelle', 'A', with_opts(A7, 'gy'), [('gammag', 1)],
     "La dépense publique est indexée sur le revenu ($g=\\gamma_g\\,y$) et cette part augmente."),
    (2, "Hausse du taux d'imposition", 'B', with_opts(B6, 'tauy'), [('tauy', 1)],
     "L'impôt est proportionnel au revenu, et son taux augmente."),
    (2, 'Épargne de précaution', 'A', A4, [('c', -1)],
     "Face à l'incertitude, les ménages consomment une part plus faible de leur revenu."),
    (2, 'Contraction du crédit bancaire', 'A', with_opts(A14, 'phi'), [('phi', -1)],
     "Des faillites bancaires réduisent le multiplicateur de crédit : $\\bar M=\\phi B$ baisse."),
    (2.5, 'Krach boursier', 'B', with_opts(dict(B3, extra={'Omega0': 10}), 'Omega'), [('Omega', -1)],
     "Un krach boursier réduit le patrimoine nominal des ménages ; $\\frac{\\Omega}{P}$ fait "
     "bouger IS dès que $P$ varie."),
    (2.5, 'Intérêts de la dette publique', 'A', with_opts(A1, 'Bint'), [('Bd', 1)],
     "Les ménages détiennent davantage de titres publics et en perçoivent les intérêts ($\\frac{RB}{P}$)."),
    (3, 'Relance et effets de répartition', 'C', C3, [('g', 1)],
     "Plan de relance ; les ménages consomment leurs revenus salariaux ($C=\\frac{Wn}{P}$) : à salaire "
     "nominal fixé, toute hausse de $P$ réduit leur pouvoir d'achat."),
    (3, 'Redistribution vers les ménages modestes', 'A', with_opts(A12, 'two'), [('beta', 1)],
     "La part du revenu perçue par les ménages modestes, qui consomment davantage, augmente."),
]

P2 = [
    (1, 'Relance et besoin de liquidité', 'A', with_opts(A14, 'ell'), [('g', 1), ('ell', 1)],
     "L'État relance pendant que les agents, inquiets, veulent détenir davantage de monnaie."),
    (1, 'Policy mix divergent', 'B', B2, [('g', 1), ('M', -1)],
     "L'État relance, mais la banque centrale resserre pour contenir l'inflation."),
    (1, 'Réforme fiscale redistributive', 'A', with_opts(A1, 'two'), [('t1', -1), ('t2', 1)],
     "L'État baisse les impôts des ménages modestes et augmente ceux des ménages aisés."),
    (1.5, 'Budget équilibré et resserrement', 'B', with_opts(dict(B3, a0=1, n0=4, extra={'K0': 100}), 'K'), [('gt', 1), ('M', -1)],
     "Dépense financée par l'impôt, pendant que la banque centrale réduit la masse monétaire."),
    (1.5, 'Crise financière et riposte monétaire', 'A', with_opts(A8, 'sigma'),
     [('sigma', 1), ('M', 1)],
     "La prime de risque s'envole ; la banque centrale injecte des liquidités."),
    (1.5, 'Placements en ligne et besoin de liquidité', 'A', with_opts(A13, 'ell'),
     [('hM', 1), ('ell', 1)],
     "La demande de monnaie devient plus sensible au taux et augmente à revenu donné."),
    (1.5, 'Paiements dématérialisés et resserrement', 'A', A9, [('k', -1), ('M', -1)],
     "La demande de monnaie dépend moins du revenu (paiement sans contact) et la banque centrale resserre."),
    (2, 'Inflation anticipée et banque centrale', 'A', with_opts(A11, 'pi'), [('pie', 1), ('M', -1)],
     "Les anticipations d'inflation montent ; la banque centrale resserre."),
    (2, 'Récession et relance', 'B', B7, [('cbar', -1), ('ibar', -1), ('g', 1)],
     "Consommation et investissement reculent ; l'État relance."),
    (2, 'Réforme fiscale et économies', 'A', with_opts(A2, 'tauy'), [('tauy', -1), ('g', -1)],
     "Baisse du taux d'imposition financée par des économies budgétaires."),
    (2, 'Financiarisation et krach', 'A', with_opts(dict(A12, extra={'Omega0': 10}), 'Omega'), [('kappa', 1), ('Omega', -1)],
     "La consommation devient plus sensible au patrimoine, au moment où celui-ci chute."),
    (2.5, "Épargne de précaution et baisse d'impôts", 'B', B6, [('c', -1), ('t', -1)],
     "Les ménages épargnent davantage ; l'État baisse les impôts pour soutenir la consommation."),
    (2.5, 'Krach et riposte monétaire', 'B', with_opts(B2, 'Omega'), [('Omega', -1), ('M', 1)],
     "Le patrimoine des ménages chute ; la banque centrale augmente la masse monétaire."),
    (2.5, 'Crise de la dette', 'B', with_opts(B5, 'sigma'), [('sigma', 1), ('g', -1), ('M', 1)],
     "Hausse de la prime de risque, plan d'austérité et soutien monétaire."),
    (3, 'Hausse des inégalités et relance', 'B', with_opts(dict(B3, extra={'t10': 1, 't20': 2}), 'two'),
     [('beta', -1), ('g', 1)],
     "La part du revenu perçue par les ménages modestes baisse ; l'État relance."),
    (3, 'Boom immobilier et taxe sur le patrimoine', 'A', with_opts(A9, 'Omega', 'tauO'),
     [('Omega', 1), ('tauO', 1)],
     "Les prix immobiliers s'envolent ; l'État crée une taxe sur le patrimoine."),
    (3.5, 'Crise financière et riposte monétaire, effets de répartition', 'C', C4,
     [('sigma', 1), ('M', 1)],
     "La prime de risque s'envole et la banque centrale injecte des liquidités ; les ménages "
     "consomment leurs revenus salariaux ($C=\\frac{Wn}{P}$)."),
    (3.5, "Relance face à l'épargne de précaution", 'B', with_opts(B2, 'Omega'), [('c', -1), ('g', 1)],
     "Les ménages consomment une part plus faible de leur revenu ; l'État relance. "
     "Le patrimoine réel $\\frac{\\Omega}{P}$ fait bouger IS dès que $P$ varie."),
]

P3 = [
    (1, 'Gains de productivité', 'A', A11, [('a', 1)],
     "La diffusion de nouvelles technologies augmente la productivité globale."),
    (1, 'Hausse des marges', 'B', B3, [('m', 1)],
     "Les entreprises profitent de leur pouvoir de marché pour augmenter leurs marges."),
    (1, 'Revendications salariales', 'A', with_opts(A12, 'gy'), [('gamma', 1)],
     "Les syndicats obtiennent une hausse du salaire réel désiré."),
    (1, 'Revalorisation des salaires', 'A', A10, [('W0', 1)],
     "Le salaire nominal est revalorisé."),
    (1, 'TVA sociale', 'A', with_opts(A8, 'tauV'), [('tauV', 1)],
     "Le gouvernement augmente le taux de TVA."),
    (1.5, 'Destruction de capital', 'A', with_opts(AK, 'tauy'), [('K', -1)],
     "Une catastrophe détruit une partie du stock de capital."),
    (1.5, "Subvention à l'embauche", 'A', with_opts(A14, 'se'), [('se', 1)],
     "L'État subventionne une partie du coût salarial."),
    (1.5, 'Semaine de quatre jours', 'A', with_opts(A13, 'h'), [('hh', -1)],
     "La durée du travail par salarié diminue ($h$ baisse)."),
    (1.5, 'Choc énergétique', 'A', with_opts(A5, 'pE', 'tauy'), [('pE', 1)],
     "Le prix réel de l'énergie importée, utilisée par les firmes, augmente."),
    (1.5, 'Droits de douane sur les intrants', 'A', with_opts(A4, 'tau'), [('tau', 1)],
     "Le pays relève ses droits de douane sur les intrants importés."),
    (2, 'Prime salariale transitoire', 'A', A2, [('W0', 1, 'transitoire')],
     "Prime exceptionnelle : $W_0$ augmente, mais le choc disparaît à LT. Même variable qu'à "
     "l'exercice {ref:Revalorisation des salaires}, mais le caractère transitoire change complètement le LT."),
    (2, "Diffusion de l'IA", 'A', with_opts(A1, 'iprod'), [('phiIA', 1)],
     "L'investissement accroît la productivité ($a=a_0+\\varphi\\bar\\imath$) et l'IA rend ce lien plus fort."),
    (2, 'Sobriété énergétique', 'A', with_opts(A9, 'pE'), [('e', -1)],
     "Les firmes réduisent la quantité d'énergie nécessaire par unité produite."),
    (2, 'Flambée du prix des intrants', 'A', with_opts(A11, 'tau'), [('q', 1)],
     "Le prix mondial des intrants importés augmente."),
    (2.5, 'Productivité et indexation', 'A', dict(AL, extra={'lam_val': Q(1, 2)}), [('a', 1)],
     "La productivité augmente ; les salaires sont indexés sur la productivité avec un degré $\\lambda$. "
     "Même choc que l'exercice {ref:Gains de productivité}, mais l'indexation fait bouger le salaire réel désiré."),
    (2.5, 'Taxe carbone', 'A', with_opts(A12, 'tauC'), [('tauC', 1)],
     "Une taxe carbone, proportionnelle à l'énergie utilisée, augmente le coût unitaire des firmes."),
    (2.5, 'Hausse de la population active', 'A', with_opts(dict(A2, extra={'nbar0': 100}), 'nbar'),
     [('nbar', 1)],
     "Le recul de l'âge de départ à la retraite augmente la population active $\\bar n$ ; "
     "le salaire réel désiré dépend du taux d'emploi $\\frac{n}{\\bar n}$ (pleine activité initiale)."),
    (3, 'Indexation renforcée', 'A', with_opts(A5, 'lamI'), [('lamI', 1)],
     "Les accords salariaux renforcent l'indexation du salaire réel désiré sur la productivité."),
    (3, 'Marges plus procycliques', 'A', with_opts(A1, 'mproc'), [('thetaM', 1)],
     "Le taux de marge est procyclique ($m=\\theta y$) et cette procyclicité augmente."),
    (3.5, 'Productivité en berne et indexation additive', 'B', with_opts(B3, 'lamI'), [('a', -1)],
     "La productivité baisse ; une partie du salaire réel désiré est indexée sur la productivité "
     "($W=(\\gamma+\\lambda a)P$). Même choc qu'à l'exercice {ref:Productivité et indexation}, mais "
     "l'indexation est additive : son effet dépend du niveau de $a$."),
]

P4 = [
    (1.5, 'Productivité et droits de douane', 'B', with_opts(B5, 'tau'), [('a', 1), ('tau', 1)],
     "La productivité augmente, mais le pays relève ses droits de douane sur les intrants importés."),
    (1.5, "Choc négatif et subvention à l'embauche", 'A', with_opts(A3, 'se'), [('a', -1), ('se', 1)],
     "La productivité recule ; l'État subventionne l'embauche pour soutenir l'emploi."),
    (1.5, 'TVA absorbée par les marges', 'B', with_opts(B5, 'tauV'), [('tauV', 1), ('m', -1)],
     "La TVA augmente, mais les firmes réduisent leurs marges."),
    (2, 'Population active et productivité', 'A', with_opts(dict(A11, extra={'nbar0': 16}), 'nbar'),
     [('nbar', 1), ('a', 1)],
     "Arrivée de travailleurs immigrés ($\\bar n$ augmente) et gains de productivité ; le salaire réel désiré "
     "dépend du taux d'emploi $\\frac{n}{\\bar n}$ (pleine activité initiale)."),
    (2, 'Inflation énergétique et profits', 'A', with_opts(A4, 'pE'), [('pE', 1), ('m', 1)],
     "Le prix de l'énergie augmente et les firmes relèvent leurs marges."),
    (2, 'Catastrophe naturelle', 'A', with_opts(AK2, 'tauy'), [('K', -1), ('a', -1)],
     "Une catastrophe détruit du capital et désorganise la production."),
    (2, 'Semaine de quatre jours et salaire réel', 'A', with_opts(A13, 'h'), [('hh', -1), ('gamma', 1)],
     "La durée du travail baisse et les salariés demandent un salaire réel plus élevé."),
    (2, 'TVA sociale et baisse des charges', 'A', with_opts(A14, 'tauV', 'se'),
     [('se', 1), ('tauV', 1)],
     "Baisse du coût du travail financée par une hausse de la TVA."),
    (2, 'Investissement et pouvoir de marché', 'A', AK2, [('K', 1), ('m', 1)],
     "Le stock de capital augmente, mais les firmes en profitent pour relever leurs marges."),
    (2.5, 'Boucle prix-salaires', 'A', with_opts(A14, 'pE'), [('pE', 1), ('W0', 1)],
     "Le prix de l'énergie augmente et les salariés obtiennent une hausse permanente de $W_0$."),
    (2.5, 'Choc négatif et salaire réel désiré', 'B', B5, [('a', -1), ('gamma', -1)],
     "La productivité baisse et les salariés revoient leur salaire réel désiré à la baisse."),
    (2.5, 'Investissement et hausse des salaires', 'A', AK, [('K', 1), ('W0', 1)],
     "Le stock de capital augmente et les salaires nominaux sont revalorisés (permanent)."),
    (2.5, 'Taxe carbone et baisse des charges', 'A', with_opts(A10, 'tauC', 'se'),
     [('tauC', 1), ('se', 1)],
     "Une taxe carbone est instaurée et son produit finance une subvention à l'embauche."),
    (3, 'TVA, productivité et marges procycliques', 'A', with_opts(A6, 'mproc', 'tauV'),
     [('tauV', 1), ('a', 1)],
     "Hausse de la TVA et gains de productivité ; le taux de marge est procyclique ($m=\\theta y$)."),
    (3.5, 'Productivité, marges et indexation', 'A', dict(AL3, extra={'lam_val': Q(1, 4)}), [('a', 1), ('m', 1)],
     "Gains de productivité et hausse des marges ; salaires indexés (degré $\\lambda$)."),
    (3.5, 'Stagflation énergétique et indexation', 'A', with_opts(dict(AL2, extra={'lam_val': Q(3, 4)}), 'pE'), [('a', -1), ('pE', 1)],
     "Baisse de la productivité et hausse du prix de l'énergie ; salaires indexés (degré $\\lambda$)."),
    (4, 'Productivité, salaires et indexation', 'B', with_opts(B4, 'lamI'), [('a', 1), ('W0', 1, 'transitoire')],
     "Gains de productivité et prime salariale ; une partie du salaire réel désiré est indexée "
     "sur la productivité ($W=(\\gamma+\\lambda a)P$)."),
]

P5 = [
    (2, 'Hausse des salaires et accompagnement monétaire', 'A', with_opts(A13, 'tauy'), [('W0', 1), ('M', 1)],
     "Revalorisation permanente des salaires ; la banque centrale accompagne."),
    (2, 'Productivité et relance budgétaire', 'B', B6, [('a', 1), ('g', 1)],
     "Gains de productivité et plan de relance."),
    (2, 'Choc énergétique et resserrement', 'A', with_opts(A11, 'pE'), [('pE', 1), ('M', -1)],
     "Le prix de l'énergie flambe et la banque centrale resserre pour contenir l'inflation."),
    (2.5, 'Prime de risque et productivité', 'B', with_opts(B4, 'sigma'), [('sigma', 1), ('a', -1)],
     "La prime de risque augmente et la productivité recule."),
    (2.5, 'Revendications et relance', 'A', with_opts(dict(A14, i0=10), 'v'), [('gamma', 1), ('g', 1)],
     "Les salariés exigent un salaire réel plus élevé ; l'État relance."),
    (2.5, 'Investissement public productif', 'A', with_opts(A1, 'gprod'), [('gprod', 1)],
     "L'État investit dans les infrastructures : la productivité dépend de $g$ ($a=a_0+\\varphi g$)."),
    (2.5, 'Reconstruction', 'A', AK2, [('K', -1), ('g', 1)],
     "Une catastrophe détruit du capital ; l'État lance un plan de reconstruction."),
    (3, 'Productivité et resserrement monétaire', 'B', B1, [('a', 1), ('M', -1)],
     "Gains de productivité et baisse de la masse monétaire."),
    (3, 'Choc énergétique : ménages et firmes', 'A', with_opts(A12, 'pE', 'pEh'), [('pEh', 1)],
     "Le prix réel de l'énergie augmente : il pèse sur le coût des firmes et sur la facture des ménages."),
    (3, 'TVA sociale compensée', 'A', with_opts(A9, 'tauV'), [('tauV', 1), ('t', -1)],
     "Hausse de la TVA, compensée par une baisse des impôts directs."),
    (3, 'Taxe carbone et redistribution', 'A',
     with_opts(dict(A6, extra={'tauC0': 0, 'rho0': Q(1, 2)}), 'tauC', 'tauCh'), [('tauCh', 1)],
     "Instauration d'une taxe carbone ($\\tau_C$ part de 0) ; la part $\\rho$ de son produit est reversée aux ménages."),
    (3.5, 'Productivité et effets de répartition', 'C', C3, [('aC', 1)],
     "La productivité augmente ; les ménages consomment leurs revenus salariaux."),
    (3.5, 'Hausse des salaires et effets de répartition', 'C', C4, [('W0C', 1)],
     "Hausse du salaire nominal ; les ménages consomment leurs revenus salariaux."),
    (3.5, 'Investissement public productif et resserrement', 'B', with_opts(B3, 'gprod'),
     [('gprod', 1), ('M', -1)],
     "Investissement public productif ($a=a_0+\\varphi g$) et resserrement monétaire."),
    (4, 'Productivité, prime transitoire et indexation', 'C', CL,
     [('aC', 1), ('W0C', 1, 'transitoire')],
     "Gains de productivité et prime salariale transitoire ; salaires indexés (degré $\\lambda$)."),
    (4, 'IA, investissement et politique monétaire', 'A', with_opts(A7, 'iprod'),
     [('iprod', 1), ('M', -1)],
     "Les entreprises investissent dans l'IA, ce qui accroît la productivité ($a=a_0+\\varphi\\bar\\imath$) ; "
     "la banque centrale resserre."),
    (4.5, 'Récession de productivité et relance', 'C', dict(C3, lam=True), [('aC', -1), ('g', 1), ('M', 1)],
     "La productivité recule ; l'État et la banque centrale relancent ; salaires indexés (degré $\\lambda$)."),
    (5, 'Productivité, salaires et monnaie', 'C', C1, [('aC', 1), ('W0C', 1), ('M', -1)],
     "Gains de productivité, hausse des salaires nominaux et resserrement monétaire ; "
     "les ménages consomment leurs revenus salariaux."),
]

PARTIES = [
    ('Chocs de demande seuls', P1),
    ('Multiples chocs de demande', P2),
    ("Chocs d'offre seuls", P3),
    ("Multiples chocs d'offre", P4),
    ("Chocs d'offre et de demande", P5),
]


def etoiles_txt(x):
    return ('%g' % x).replace('.', ',')


# Exercices dont les paramètres de comportement sont donnés sous forme littérale
SYMB = {
    "Hausse du taux d'imposition", 'Épargne de précaution', 'Krach boursier',
    'Intérêts de la dette publique', 'Réforme fiscale et économies', 'Financiarisation et krach',
    "Épargne de précaution et baisse d'impôts", 'Crise de la dette',
    'Boom immobilier et taxe sur le patrimoine', 'Sobriété énergétique', 'Flambée du prix des intrants',
    'Taxe carbone', 'Indexation renforcée', 'Boucle prix-salaires', 'Choc négatif et salaire réel désiré',
    'Investissement et hausse des salaires', 'Taxe carbone et baisse des charges',
    'Prime de risque et productivité', 'Reconstruction', 'Productivité et resserrement monétaire',
    'Choc énergétique : ménages et firmes', 'TVA sociale compensée',
    'Investissement public productif et resserrement', 'IA, investissement et politique monétaire',
    "Relance face à l'épargne de précaution",
}

# Répartition des niveaux par partie (de moins en moins d'exercices quand la difficulté monte)
NIVEAUX = {
    1: [0.5] * 5 + [1] * 5 + [1.5] * 4 + [2] * 3 + [2.5] * 2 + [3],
    2: [1] * 4 + [1.5] * 4 + [2] * 4 + [2.5] * 3 + [3] * 2 + [3.5],
    3: [1] * 5 + [1.5] * 5 + [2] * 4 + [2.5] * 3 + [3] * 2 + [3.5],
    4: [1.5] * 4 + [2] * 4 + [2.5] * 4 + [3] * 2 + [3.5] * 2 + [4],
    5: [2] * 4 + [2.5] * 4 + [3] * 3 + [3.5] * 3 + [4] * 2 + [4.5, 5],
}

COEF = {'b', 'k', 'hM', 'v', 'kappa', 'c', 'tauy', 'gammag', 'phi', 'e', 'q', 'tauO', 'taus',
        'thetaT', 'lamI', 'thetaM', 'beta'}


def score(m, chocs_spec):
    """Difficulté de calcul estimée (y^d, y^s, multiplicateurs, indéterminations)."""
    sc = 0.0
    for c in chocs_spec:
        k = c[0]
        sc += 1.0
        sc += 0.3 * (k in ('gt', 'gM', 'W0', 'W0C'))
        sc += 0.6 * (len(c) > 2)
        sc += 0.6 * (k in COEF)
        sc += 0.8 * (k in ('pEh', 'gprod', 'iprod', 'aC', 'W0C', 'tauCh'))
    p = m.par
    sc += 0.2 * (m.famille == 'B') + 2.5 * (m.famille == 'C')
    sc += 1.2 * ('Omega' in p) + 1.2 * ('Bd' in p) + 1.2 * bool(m.extra_eq)
    sc += 0.5 * any(x in p for x in ('gammag', 'tauy', 'v')) + 0.6 * ('beta' in p)
    alpha = sp.Rational(1)
    if m.famille != 'C':
        e = sp.simplify(sp.diff(sp.log(m.eq['FP'][1]), n) * n).subs(m.point())
        alpha = e
    sc += {sp.Rational(1, 2): 0, sp.Rational(2, 3): 0.6, sp.Rational(1, 3): 0.8,
           sp.Rational(3, 4): 0.6, sp.Rational(1, 4): 0.8, sp.Rational(3, 5): 0.7,
           sp.Rational(2, 5): 0.8}.get(alpha, 0.3)
    sc += 0.3 * ('K' in p) + 0.3 * ('hh' in p)
    sc += 0.8 * any(x in p for x in ('pE', 'tau', 'tauC'))
    sc += 1.0 * ('nbar' in p) + 0.6 * ('lamI' in p) + 1.5 * ('thetaM' in p)
    sc += 0.6 * ('varphi' in p)
    sc += 2.0 * m.has_lam + 1.2 * len([f for f in m.free if f != LAM])
    sc += 0.8 * any(v['show'] and k in BEHAV and k not in ('a', 'gamma', 'ibar') for k, v in p.items())
    sc += 0.3 * (m.endo0[P] != 1)
    return sc


def main():
    os.makedirs(OUT, exist_ok=True)
    index = []
    rapport = []
    for ip, (titre_p, liste) in enumerate(PARTIES, 1):
        assert len(liste) == len(NIVEAUX[ip]), (titre_p, len(liste))
        # 1. construction et score
        items = []
        for spec in liste:
            et, titre, fam, kw, chocs_spec, intro = spec
            if titre in SYMB:
                kw = with_opts(kw, 'symb')
            m = build(fam, kw, chocs_spec)
            items.append((score(m, chocs_spec), titre, fam, kw, chocs_spec, intro, m))
        # 2. tri par difficulté, étoiles imposées par la répartition de la partie
        items.sort(key=lambda x: x[0])
        nums = {it[1]: '%d.%d' % (ip, k) for k, it in enumerate(items, 1)}
        files = []
        for ie, (sc, titre, fam, kw, chocs_spec, intro, m) in enumerate(items, 1):
            et = NIVEAUX[ip][ie - 1]
            for t, num in nums.items():
                intro = intro.replace('{ref:%s}' % t, num)
            assert '{ref:' not in intro, intro
            chocs = [Choc(c[0], c[1], m, transitoire=(len(c) > 2)) for c in chocs_spec]
            ex = Ex('%d.%d' % (ip, ie), titre, et, m, chocs, intro, ip)
            fn = 'p%d_%02d' % (ip, ie)
            with open(os.path.join(OUT, fn + '.tex'), 'w') as f:
                f.write(enonce(ex, corriges='--corriges' in sys.argv))
            files.append(fn)
            index.append((ip, ie, et, titre))
            rapport.append('%d.%-2d %-4s score %-5.1f %s' % (ip, ie, et, sc, titre))
        with open(os.path.join(OUT, 'partie%d.tex' % ip), 'w') as f:
            f.write('\\Partie{%s}\n' % titre_p)
            for fn in files:
                f.write('\\input{exercices/%s}\n' % fn)
    print('\n'.join(rapport))


def temps_estime(et):
    """4 sous-parties (préliminaire, CT, MT, LT) à 5 min chacune au niveau le plus facile,
    puis +10 min par étoile."""
    return int(round(4 * 5 + 10 * (et - 0.5)))


def chrono(index):
    rng = random.Random(20261220)
    L = [r'\clearpage', r'\setcounter{partie}{0}', r'\section*{Chronométrage}',
         r'\addcontentsline{toc}{part}{Chronométrage}', r'\markboth{Chronométrage}{}',
         r'{\small\color{gris}Pour chaque partie et chaque niveau de difficulté, un exercice '
         r'représentatif tiré au hasard. À faire en conditions d’examen, en notant le temps. '
         r'Temps estimé : environ 5 min par sous-partie (préliminaire, CT, MT, LT) au niveau le plus facile, '
         r'soit 20 min pour \etoiles{0.5}, puis +10 min par étoile supplémentaire.\par}',
         r'\smallskip',
         r'{\small\renewcommand{\arraystretch}{1.35}',
         r'\begin{tabularx}{\linewidth}{@{}c c >{\raggedright\arraybackslash}X c c p{2.2cm}@{}}',
         r'\toprule',
         r'{\ui\bfseries Partie} & {\ui\bfseries Niveau} & {\ui\bfseries Exercice} & {\ui\bfseries Page} & {\ui\bfseries Estimé} & {\ui\bfseries Temps} \\',
         r'\midrule']
    for ip, (titre_p, _) in enumerate(PARTIES, 1):
        L.append(r'\rowcolor{fond}\multicolumn{6}{@{}l}{\ui\bfseries\color{accent}%d. %s}\\' % (ip, titre_p))
        niveaux = sorted(set(e[2] for e in index if e[0] == ip))
        for et in niveaux:
            cand = [e for e in index if e[0] == ip and e[2] == et]
            c = rng.choice(cand)
            L.append(r'%d & {\color{etoile}\etoiles{%s}} & %d.%d~--~%s & \pageref{exo:%d.%d} & %d min & \dotfill \\'
                     % (ip, c[2], ip, c[1], c[3], ip, c[1], temps_estime(c[2])))
    L += [r'\bottomrule', r'\end{tabularx}}']
    with open(os.path.join(OUT, 'chronometrage.tex'), 'w') as f:
        f.write('\n'.join(L) + '\n')


if __name__ == '__main__':
    main()
