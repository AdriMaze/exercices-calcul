# -*- coding: utf-8 -*-
"""Rapport de diversité : chocs, équations, formes de y^d et y^s."""
import re
from collections import Counter, defaultdict
import sympy as sp
from moteur import y, P, W, R
from rendu import Choc, Ex
from latex import closed_forms
from generer import PARTIES, build, SYMB, with_opts

ENVISAGEABLES = ['tauy', 'gammag', 'tauV', 'tauO', 'taus', 'tauC', 'tauCh', 'se', 'Bd', 'b', 'phi',
                 'hM', 'v', 'kappa', 'pE', 'pEh', 'tau', 'hh', 'lamI', 'nbar', 'phiIA',
                 'iprod', 'k', 'e', 'q', 'gamma']


def forme_yd(m, yd):
    f = []
    if m.extra_eq:
        f.append('règle de Taylor')
    if m.famille == 'C':
        f.append('C = Wn/P (dépend de W/P)')
    elif m.famille == 'B':
        f.append('I en 1/R')
    else:
        f.append('linéaire')
    if 'Omega' in m.par:
        f.append('Ω/P')
    if 'Bd' in m.par:
        f.append('RB/P')
    if 'gammag' in m.par or 'tauy' in m.par or 'v' in m.par:
        f.append('multiplicateur modifié')
    return ' + '.join(f)


def forme_ys(m, ys):
    e = sp.simplify(sp.diff(sp.log(ys), P) * P).subs(m.point())   # élasticité en P
    tag = 'élasticité %s' % e
    if m.has_lam:
        tag += ', indexation a^λ'
    if any(k in m.par for k in ('pE', 'tau', 'tauC')):
        tag += ', coût additif'
    return tag


def main():
    kinds = Counter()
    eqsets = Counter()
    par_eq = {k: Counter() for k in ('IS', 'LM', 'FP', 'PD', 'SD')}
    yd_f, ys_f = Counter(), Counter()
    per_part = defaultdict(Counter)
    nchocs = Counter()
    combos = Counter()
    for ip, (tp, liste) in enumerate(PARTIES, 1):
        for ie, s in enumerate(liste, 1):
            kw = with_opts(s[3], 'symb') if s[1] in SYMB else s[3]
            m = build(s[2], kw, s[4])
            ch = [Choc(c[0], c[1], m, transitoire=len(c) > 2) for c in s[4]]
            ex = Ex('%d.%d' % (ip, ie), s[1], s[0], m, ch, '', ip)
            for c in s[4]:
                k = c[0] + ('(transitoire)' if len(c) > 2 else '')
                kinds[k] += 1
                per_part[ip][k] += 1
            nchocs[len(s[4])] += 1
            if len(s[4]) > 1:
                combos[tuple(sorted(c[0] for c in s[4]))] += 1
            key = tuple(m.tex[k] for k in ('IS', 'LM', 'FP', 'PD', 'SD'))
            eqsets[key] += 1
            for k in par_eq:
                par_eq[k][m.tex[k]] += 1
            yd, ys = closed_forms(ex)
            yd_f[forme_yd(m, yd)] += 1
            ys_f[forme_ys(m, ys)] += 1
    print('=== Chocs (%d types différents) ===' % len(kinds))
    for k, v in sorted(kinds.items(), key=lambda x: -x[1]):
        print('  %-18s %d' % (k, v))
    manq = [k for k in ENVISAGEABLES if not any(x.startswith(k) for x in kinds)]
    print('Chocs envisageables non utilisés :', manq or 'aucun')
    print('Nombre de chocs par exercice :', dict(nchocs))
    for ip in (1, 3):
        rep = {k: v for k, v in per_part[ip].items() if v > 1}
        print('Partie %d (chocs seuls) - répétitions : %s' % (ip, rep or 'aucune'))
    rep = {k: v for k, v in combos.items() if v > 1}
    print('Combinaisons de chocs répétées :', rep or 'aucune')
    print('\n=== Équations ===')
    print('Jeux complets (IS, LM, FP, PD, SD) distincts : %d / %d' % (len(eqsets), sum(eqsets.values())))
    print('Jeu le plus réutilisé : %d fois' % max(eqsets.values()))
    for k, c in par_eq.items():
        print('  %s : %d écritures distinctes (la plus fréquente : %d fois)' % (k, len(c), max(c.values())))
    print('\n=== Formes de la quasi-demande ===')
    for k, v in yd_f.most_common():
        print('  %-55s %d' % (k, v))
    print('\n=== Formes de la quasi-offre ===')
    for k, v in ys_f.most_common():
        print('  %-55s %d' % (k, v))


if __name__ == '__main__':
    main()
