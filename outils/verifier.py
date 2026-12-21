# -*- coding: utf-8 -*-
"""Vérifie la cohérence de l'état stationnaire initial de chaque exercice."""
import sympy as sp
from moteur import y, R, n, P, W, LAM
from rendu import Choc, Ex
from latex import closed_forms
from generer import PARTIES, build, SYMB, with_opts

import itertools


def grille(m, expr):
    syms = [f for f in m.free if expr.has(f)]
    if not syms:
        yield expr
        return
    fines = {f: m.free[f][0] + [(a + b) / 2 for a, b in zip(m.free[f][0], m.free[f][0][1:])]
             for f in syms}
    for combo in itertools.product(*[fines[f] for f in syms]):
        yield expr.subs(dict(zip(syms, combo)))


def jac(m, eqs, unk):
    if 'LM' in eqs and m.extra_eq:
        eqs, unk = eqs + m.extra_eq, unk + m.extra_unk
    pt = m.point()
    return sp.Matrix([[sp.simplify(sp.diff(m.F(e), u).subs(pt)) for u in unk] for e in eqs])


def verifier(ip, ie, spec):
    et, titre, fam, kw, chocs_spec, intro = spec
    pb = []
    if titre in SYMB:
        kw = with_opts(kw, 'symb')
    m = build(fam, kw, chocs_spec)
    pt = m.point()
    # 1. équations exactes au point initial
    for e in m.eq:
        if sp.simplify(m.F(e).subs(pt)) != 0:
            pb.append('%s non vérifiée' % e)
    # 2. positivité
    for s_, v in m.endo0.items():
        if not v > 0:
            pb.append('%s0 = %s' % (s_, v))
    for k, v in m.par.items():
        if v['val'] is not None and v['val'] < 0:
            pb.append('%s = %s < 0' % (k, v['val']))
    if 'c' in m.par and not (0 < m.V('c') < 1):
        pb.append('c hors de ]0,1[')
    if not (0 < m.endo0[R] < 1):
        pb.append('R0 = %s' % m.endo0[R])
    # 3. formes fermées
    chocs = [Choc(c[0], c[1], m, transitoire=(len(c) > 2)) for c in chocs_spec]
    ex = Ex('%d.%d' % (ip, ie), titre, et, m, chocs, intro, ip)
    yd, ys = closed_forms(ex)
    if sp.simplify(yd.subs(pt) - m.endo0[y]) != 0:
        pb.append('yd(P0) != y0')
    if sp.simplify(ys.subs(pt) - m.endo0[y]) != 0:
        pb.append('ys(P0,W0) != y0')
    # 4. pentes
    dyd = sp.simplify(ex.yd_part[P])
    dys = sp.simplify(ex.ys_part[P])
    if not all(v < 0 for v in grille(m, dyd)):
        pb.append('dyd/dP = %s (non < 0)' % dyd)
    if not all(v > 0 for v in grille(m, dys)):
        pb.append('dys/dP = %s (non > 0)' % dys)
    # 5. systèmes CT / MT / LT réguliers (pour tout lambda)
    systs = [(['IS', 'LM', 'FP'], [y, R, n]), (['IS', 'LM', 'FP', 'PD'], [y, R, n, P]),
             (['IS', 'LM', 'FP', 'PD', 'SD'], [y, R, n, P, W])]
    for eqs, unk in systs:
        d = sp.simplify(jac(m, eqs, unk).det())
        if any(sp.simplify(v) == 0 for v in grille(m, d)):
            pb.append('système %s singulier' % '+'.join(eqs))
    # 6. résultats finis pour tout lambda
    for h, r in ex.res.items():
        for k, e in r.items():
            e = sp.sympify(e)
            if any(e.has(f) for f in m.free):
                for v in grille(m, e):
                    if sp.simplify(v).has(sp.zoo, sp.nan, sp.oo):
                        pb.append('%s %s infini pour une valeur des paramètres libres' % (h, k))
                        break
    # 7. paramètres choqués : symboles dans les équations, valeur donnée à l'équilibre seulement
    alltex = ' '.join(m.tex.values()) + ' ' + ' '.join(m.notes)
    for c in chocs:
        for k in set().union(*[set(c.perts[h]) for h in c.perts]):
            if k == 'W' or (k == 'gamma' and c.kind in ('W0', 'W0C')):
                continue
            p = m.par[k]
            if not p['show']:
                pb.append('paramètre choqué %s affiché en nombre' % k)
            elif p['tex'] not in alltex.replace('\\bar M', r'\bar{M}'):
                pb.append('paramètre choqué %s absent des équations' % k)
    return m, dyd, dys, pb


def main():
    nb = 0
    for ip, (tp, liste) in enumerate(PARTIES, 1):
        for ie, spec in enumerate(liste, 1):
            try:
                m, dyd, dys, pb = verifier(ip, ie, spec)
            except Exception as err:
                print('%d.%-2d ERREUR %s : %r' % (ip, ie, spec[1], err)); nb += 1; continue
            e = m.endo0
            print('%d.%-2d %-4s y0=%-4s n0=%-5s P0=%-3s W0=%-5s R0=%-5s | dyd/dP=%-8s dys/dP=%-8s %s'
                  % (ip, ie, spec[0], e[y], e[n], e[P], e[W], e[R], dyd, dys,
                     'OK' if not pb else 'PROBLEME : ' + ' ; '.join(pb)))
            nb += bool(pb)
    print('\n%d exercice(s) avec problème sur %d' % (nb, sum(len(l) for _, l in PARTIES)))


if __name__ == '__main__':
    main()
