# -*- coding: utf-8 -*-
"""Écriture LaTeX d'un exercice (énoncé + corrigé)."""
import sympy as sp
from moteur import y, R, n, P, W, LAM, dec, frac
from rendu import lin_tex

DP, DW = sp.Symbol('dPd'), sp.Symbol('dWd')
VT = {'CT': r'\CT', 'MT': r'\MT', 'LT': r'\LT'}
COL = {'CT': 'ct', 'MT': 'mt', 'LT': 'lt'}
WP = r'\big(\tfrac{W}{P}\big)'


def dtex(m, s):
    if s in (y, R, n, P, W):
        return r'\dd ' + {y: 'y', R: 'R', n: 'n', P: 'P', W: 'W'}[s]
    for v in m.par.values():
        if v['sym'] == s:
            return r'\dd ' + v['tex']
    raise KeyError(s)


def side_diff(m, expr, movers):
    pt = m.point()
    syms, texs, tot = [], [], 0
    for v in movers:
        c = sp.simplify(sp.diff(expr, v).subs(pt))
        if c != 0:
            d = sp.Symbol('D_' + str(v))
            tot += c * d
            syms.append(d)
            texs.append(dtex(m, v))
    return lin_tex(tot, syms, texs)


def diff_eq(m, name, movers):
    l, r = m.eq[name]
    return side_diff(m, l, movers) + ' = ' + side_diff(m, r, movers)


def partial_line(ex, part, lhs, withW):
    m = ex.m
    syms, texs, tot = [], [], 0
    keys = [P] + ([W] if withW else []) + ex.movers
    for v in keys:
        c = sp.simplify(part[v])
        if c == 0:
            continue
        d = sp.Symbol('D_' + str(v))
        tot += c * d
        syms.append(d)
        texs.append(dtex(m, v))
    return lhs + ' = ' + lin_tex(tot, syms, texs)


def R_(ex, e):
    return lin_tex(e, ex.syms, ex.texs)


# ------------------------------------------------------------------
#  Formes fermées y^d, y^s
# ------------------------------------------------------------------
def _egal(a, b):
    try:
        return abs(complex(sp.N(a, 30)) - complex(b)) < 1e-12
    except (TypeError, ValueError):
        return False


def closed_forms(ex):
    m = ex.m
    ds = m.display_subs()
    pt = m.point()
    F_IS, F_LM, F_PD = (m.F(k).subs(ds) for k in ('IS', 'LM', 'PD'))
    if m.extra_eq:   # règle de Taylor : R vient de la règle, pas de LM
        F_LM = m.F('TR').subs(ds)
    Rs = [r for r in sp.solve(F_LM, R) if _egal(r.subs(pt), pt[R])][0]
    e = F_IS.subs(R, Rs)
    if e.has(n):
        e = e.subs(n, m.n_of_y.subs(ds))
    yds = [s for s in sp.solve(e, y) if _egal(s.subs(pt), pt[y])][0]
    yss = [s for s in sp.solve(F_PD, y) if _egal(s.subs(pt), pt[y])][0]
    return sp.simplify(yds), sp.factor(sp.simplify(yss))


def nice(m, expr):
    t = m.ltx(expr)
    return t.replace('m + 1', '1 + m')


# ------------------------------------------------------------------
#  Énoncé
# ------------------------------------------------------------------
def valeurs(m):
    vals = []
    for k, v in m.par.items():
        if v['show'] and v['val'] is not None:
            vals.append('%s=%s' % (v['tex'], dec(v['val'])))
    s = r',\ '.join(vals)
    for _, (smp, t) in m.free.items():
        s += r',\quad ' + t
    return s


def equilibre(m):
    e = m.endo0
    R0 = e[R]
    pct = sp.nsimplify(R0 * 100)
    return (r'y_0=%s,\ n_0=%s,\ P_0=%s,\ W_0=%s,\ R_0=%s\ (%s\,\%%)'
            % (dec(e[y]), dec(e[n]), dec(e[P]), dec(e[W]), dec(R0), dec(pct)))


def enonce(ex, corriges=False):
    m = ex.m
    out = [r'\begin{exercice}{%s}{%s}' % (ex.titre, ex.etoiles)]
    notes = ' '.join(m.notes)
    out.append(r'\Equations{%s}{%s}{%s}{%s}{%s}{%s}{%s}' % (
        m.tex['IS'], m.tex['LM'], m.tex['FP'], m.tex['PD'], m.tex['SD'],
        valeurs(m), notes))
    out.append(r'\Preliminaire{%s}' % equilibre(m))
    if corriges:
        out.append(r'\begin{corrige}' + corr_prelim(ex) + r'\end{corrige}')
    chocs = r' \quad et \quad '.join('$%s$' % c.ineq() for c in ex.chocs)
    intro = ex.intro
    wch = [c for c in ex.chocs if c.kind in ('W0', 'W0C')]
    if wch and any(c.transitoire for c in wch):
        intro += (r' Le choc sur $W_0$ est transitoire : il disparaît à LT, le salaire réel désiré '
                  r'n\'est pas renégocié ($\dd\gamma=0$).')
    elif wch:
        intro += (r' Le choc sur $W_0$ est permanent : à LT, le salaire réel désiré est renégocié '
                  r'($\dd\gamma=\frac{\dd W_0}{P_0}$).')
    if m.free:
        noms = ['$' + t.split('\\in')[0].split('>')[0] + '$' for _, t in m.free.values()]
        if len(noms) == 1:
            intro += (r' Le paramètre %s est libre : discuter les indéterminations et les graphiques '
                      r'selon sa valeur.' % noms[0])
        else:
            intro += (r' Les paramètres %s sont libres : discuter les indéterminations et les graphiques '
                      r'selon leurs valeurs.' % ', '.join(noms))
    out.append(r'\Chocs{%s}{%s}' % (intro, chocs))
    for h, macro in (('CT', r'\CourtTerme'), ('MT', r'\MoyenTerme'), ('LT', r'\LongTerme')):
        out.append(macro)
        if corriges:
            out.append(r'\begin{corrige}' + corr_h(ex, h) + r'\end{corrige}')
    if corriges:
        out.append(r'\begin{corrige}' + recap(ex) + r'\end{corrige}')
    out.append(r'\end{exercice}')
    return '\n\n'.join(out) + '\n'


# ------------------------------------------------------------------
#  Corrigés
# ------------------------------------------------------------------
def corr_prelim(ex):
    m = ex.m
    yd, ys = closed_forms(ex)
    e = m.endo0
    s = []
    s.append(r'IS et LM (on élimine $R$%s) :' % (
        r', et $n$ grâce à FP' if m.eq['IS'][1].has(n) else ''))
    s.append(r'\[ y^d = %s \]' % nice(m, yd))
    s.append(r'FP et PD (on élimine $n$) :')
    s.append(r'\[ y^s = %s \]' % nice(m, ys))
    gam = sp.simplify(m.eq['SD'][1] / P).subs(m.point())
    s.append(r'Équilibre initial de LT : SD donne $\frac{W_0}{P_0}=%s$. ' % frac(gam) +
             r'En reportant ce salaire réel dans $y^s$ : $y_0=%s$ ; FP : $n_0=%s$. '
             % (dec(e[y]), dec(e[n])) +
             r'$y^d(P_0)=y_0$ donne $P_0=%s$, donc $W_0=%s$ ; enfin LM (ou IS) donne $R_0=%s$.'
             % (dec(e[P]), dec(e[W]), dec(e[R])))
    return '\n'.join(s)


def corr_h(ex, h):
    m = ex.m
    r = ex.res[h]
    P0, W0 = m.endo0[P], m.endo0[W]
    v = VT[h]
    mv = list(ex.moves(h).keys())
    hasW = r[W] != 0 if h != 'LT' else True
    s = [r'\ptA ']
    if h == 'CT':
        s.append(r'À CT, $\dd P=0$ et ' + (r'$\dd W=0$.' if r[W] == 0 else
                                         r'$\dd W=%s$.' % R_(ex, r[W])))
        s.append(r'\[ %s \]' % partial_line(ex, ex.yd_part, r'\dd y^d', True))
        s.append(r'\[ \dd y\CT=\dd y^d\CT = %s \]' % R_(ex, r[y]))
        s.append(r'Quasi-offre :\[ %s \]' % partial_line(ex, ex.ys_part, r'\dd y^s', True))
        s.append(r'\[ \dd y^s\CT = %s \]' % R_(ex, r['ys']))
        movers = [y, R] + ([W] if r[W] != 0 else []) + mv
        s.append(r'LM : $%s$, d\'où \[ \dd R\CT = %s \]' % (diff_eq(m, 'LM', movers), R_(ex, r[R])))
        movers = [y, n] + mv
        s.append(r'FP : $%s$, d\'où \[ \dd n\CT = %s \]' % (diff_eq(m, 'FP', movers), R_(ex, r[n])))
    elif h == 'MT':
        s.append(r'À MT, $W$ est fixe (' + (r'$\dd W=0$' if r[W] == 0 else
                                           r'$\dd W=%s$' % R_(ex, r[W])) +
                 r') et $P$ s\'ajuste : $\dd y^d=\dd y^s$, avec')
        s.append(r'\[ %s \qquad %s \]' % (partial_line(ex, ex.yd_part, r'\dd y^d', True),
                                          partial_line(ex, ex.ys_part, r'\dd y^s', True)))
        s.append(r'\[ \dd P\MT = %s \]' % R_(ex, r[P]))
        s.append(r'\[ \dd y\MT = %s \]' % R_(ex, r[y]))
        movers = [y, R, P] + mv
        s.append(r'LM : $%s$, d\'où \[ \dd R\MT = %s \]' % (diff_eq(m, 'LM', movers), R_(ex, r[R])))
        s.append(r'FP : $%s$, d\'où \[ \dd n\MT = %s \]' % (diff_eq(m, 'FP', [y, n] + mv), R_(ex, r[n])))
        s.append(r'Enfin $\dd%s=\frac{1}{P_0}\dd W-\frac{W_0}{P_0^2}\dd P$ :' % WP)
        s.append(r'\[ \dd%s\MT = %s \]' % (WP, R_(ex, r['wp'])))
    else:
        s.append(r'À LT, $P$ et $W$ sont flexibles : SD est vérifiée. '
                 r'SD : $%s$, d\'où' % diff_eq(m, 'SD', [W, P] + mv))
        s.append(r'\[ \dd%s\LT = %s \]' % (WP, R_(ex, r['wp'])))
        s.append(r'Les variables réelles sont fixées par l\'offre : dans $\dd y^s$, on remplace '
                 r'$\dd W=P_0\,\dd%s+\frac{W_0}{P_0}\dd P$ (les termes en $\dd P$ se compensent) :' % WP)
        s.append(r'\[ \dd y\LT = %s \]' % R_(ex, r[y]))
        s.append(r'$\dd y^d=\dd y\LT$ donne le niveau des prix :')
        s.append(r'\[ \dd P\LT = %s \]' % R_(ex, r[P]))
        s.append(r'\[ \dd W\LT = P_0\,\dd%s\LT+\frac{W_0}{P_0}\dd P\LT = %s \]' % (WP, R_(ex, r[W])))
        movers = [y, R, P] + mv
        s.append(r'LM : $%s$, d\'où \[ \dd R\LT = %s \]' % (diff_eq(m, 'LM', movers), R_(ex, r[R])))
        s.append(r'FP : $%s$, d\'où \[ \dd n\LT = %s \]' % (diff_eq(m, 'FP', [y, n] + mv), R_(ex, r[n])))
    s.append(r'\ptB ' + analyse(ex, h))
    s.append(r'\ptC ' + graphique(ex, h))
    return '\n'.join(s)


# ------------------------------------------------------------------
#  Analyse
# ------------------------------------------------------------------
def word(sg, up='augmente', down='baisse'):
    return {1: up, -1: down}.get(sg, 'varie dans un sens indéterminé')


def analyse(ex, h):
    m = ex.m
    r = ex.res[h]
    v = VT[h]
    sg = ex.sign_of
    types = set(c.type for c in ex.chocs)
    demand_only = types == {'D'}
    supply_only = types == {'O'}
    single = len(ex.chocs) == 1
    out = []
    if h == 'CT':
        out.append(r'À CT, $P$ et $W$ sont fixes : la production est déterminée par la demande ($y=y^d$).')
    elif h == 'MT':
        out.append(r'À MT, $P$ s\'ajuste pour égaliser $y^d$ et $y^s$ ; $W$ reste fixé.')
    else:
        out.append(r'À LT, $W$ s\'ajuste aussi : le salaire réel atteint son niveau désiré (SD).')
    if h == 'CT' or (h == 'LT' and any(c.kind == 'gamma' for c in ex.chocs)) or \
            (h == 'LT' and any(c.transitoire for c in ex.chocs)):
        ph = '; '.join(c.phrase for c in ex.chocs)
        out.append(ph[0].upper() + ph[1:] + '.')
    if h == 'CT':
        sy, sr = sg(r[y]), sg(r[R])
        if supply_only:
            out.append(r'Un choc d\'offre ne modifie pas la demande : $\dd y\CT=0$. Il crée en revanche '
                       r'un écart entre offre et demande (%s), résorbé à MT par l\'ajustement de $P$.'
                       % ex.describe(r'\dd y^s\CT', r['ys']))
            if sg(r[n]) != 0:
                out.append(r'L\'emploi varie malgré tout (%s) : la technologie change, '
                           r'il faut une quantité de travail différente pour produire le même $y$.'
                           % ex.describe(r'\dd n\CT', r[n]))
        elif sy in (1, -1) and sr in (1, -1):
            if sy == sr:
                out.append(r'$y$ et $R$ varient dans le même sens : la demande de monnaie suit le revenu, '
                           r'la variation de $R$ amortit l\'effet multiplicateur (éviction partielle de l\'investissement).')
            else:
                out.append(r'$y$ et $R$ varient en sens inverse : c\'est la variation de $R$ qui transmet le choc '
                           r'à l\'investissement (canal monétaire).')
    elif h == 'MT':
        sp_ = sg(r[P])
        out.append(r'Le niveau des prix %s (%s).' % (word(sp_), ex.describe(r'\dd P\MT', r[P])))
        if sp_ in (1, -1):
            out.append(r'La %s de $P$ %s les encaisses réelles $\frac{\bar M}{P}$ : LM se déplace vers la %s.'
                       % ('hausse' if sp_ == 1 else 'baisse', 'réduit' if sp_ == 1 else 'augmente',
                          'gauche' if sp_ == 1 else 'droite'))
        if r[W] == 0:
            out.append(r'Comme $W$ est fixe, le salaire réel varie en sens inverse de $P$ (%s).'
                       % ex.describe(r'\dd%s\MT' % WP, r['wp']))
        else:
            out.append(r'Le salaire réel combine la hausse de $W$ et celle de $P$ (%s).'
                       % ex.describe(r'\dd%s\MT' % WP, r['wp']))
        if demand_only and single:
            ct, mt = ex.res['CT'][y], r[y]
            c0 = sp.expand(ct).coeff(ex.syms[0])
            c1 = sp.expand(mt).coeff(ex.syms[0])
            if c0 != 0 and not c0.has(LAM) and abs(c1) < abs(c0):
                out.append(r'L\'effet sur $y$ est amorti par rapport au CT ($|\dd y\MT|<|\dd y\CT|$) : '
                           r'la variation de $P$ joue contre le choc.')
        if supply_only and single:
            out.append(r'$y$ varie dans le même sens que $y^s$ et $P$ en sens inverse : on se déplace le long de $y^d$.')
    else:
        real_zero = all(sp.simplify(r[k]) == 0 for k in (y, n, 'wp'))
        if real_zero:
            out.append(r'Dichotomie : les variables réelles ($y$, $n$, $\frac{W}{P}$) sont fixées par l\'offre, '
                       r'qui n\'est pas affectée : $\dd y\LT=\dd n\LT=\dd%s\LT=0$.' % WP)
            if sp.simplify(r[R]) == 0:
                out.append(r'Le choc n\'a que des effets nominaux : $P$ et $W$ varient dans la même proportion '
                           r'et $R$ est inchangé (neutralité).')
            else:
                out.append(r'$R$ s\'ajuste pour que la demande reste égale à une offre inchangée '
                           r'(%s) : la composition de la demande change (éviction totale ou relance totale de l\'investissement).'
                           % ex.describe(r'\dd R\LT', r[R]))
        else:
            out.append(r'Les variables réelles sont déterminées par le bloc offre (FP, PD, SD) : %s, %s.'
                       % (ex.describe(r'\dd y\LT', r[y]), ex.describe(r'\dd n\LT', r[n])))
            out.append(r'$P$ s\'ajuste ensuite pour que $y^d=y^s_{LT}$ (%s).' % ex.describe(r'\dd P\LT', r[P]))
            if m.has_lam:
                out.append(r'Le salaire réel désiré dépend de la productivité via l\'indexation $a^{\lambda}$ : '
                           r'plus $\lambda$ est élevé, plus les gains de productivité vont aux salaires.')
    # indéterminations
    keys = {'CT': [(r'\dd y\CT', y), (r'\dd y^s\CT', 'ys'), (r'\dd R\CT', R), (r'\dd n\CT', n)],
            'MT': [(r'\dd y\MT', y), (r'\dd P\MT', P), (r'\dd R\MT', R), (r'\dd n\MT', n),
                   (r'\dd%s\MT' % WP, 'wp')],
            'LT': [(r'\dd y\LT', y), (r'\dd%s\LT' % WP, 'wp'), (r'\dd P\LT', P), (r'\dd W\LT', W),
                   (r'\dd R\LT', R), (r'\dd n\LT', n)]}[h]
    ind = [ex.describe(t, r[k]) for t, k in keys if sg(r[k]) in ('?', 'lam')]
    det = [ex.describe(t, r[k]) for t, k in keys if sg(r[k]) not in ('?', 'lam')]
    out.append(r'Signes : ' + ', '.join(det) + '.' if det else '')
    if ind:
        out.append(r'\textbf{Indéterminations :} ' + ' ; '.join(ind) + '.')
    else:
        out.append(r'Aucune indétermination.')
    return ' '.join(x for x in out if x)


# ------------------------------------------------------------------
#  Graphiques
# ------------------------------------------------------------------
def dirword(ex, e):
    s = ex.sign_of(e)
    if s == 0:
        return 'inchangée'
    if s == 1:
        return 'vers la droite'
    if s == -1:
        return 'vers la gauche'
    return r'déplacement indéterminé'


def _curve(x1, y1, x2, y2, dx, style, label, pos='right'):
    return (r'\draw[%s] (%.2f,%.2f)--(%.2f,%.2f) node[%s,font=\ui\tiny]{%s};'
            % (style, x1 + dx, y1, x2 + dx, y2, pos, label))


def _shifted(ex, e, col, x1, y1, x2, y2, label):
    s = ex.sign_of(e)
    if s == 0:
        return ''
    if s in (1, -1):
        return _curve(x1, y1, x2, y2, 0.55 * s, 'thick,dashed,%s' % col, label + "'")
    return (_curve(x1, y1, x2, y2, 0.45, 'dashed,%s!60' % col, label + "'?") +
            _curve(x1, y1, x2, y2, -0.45, 'dashed,%s!60' % col, ''))


def panel(ex, h, kind):
    col = COL[h]
    sh = ex.shift[h]
    L = [r'\begin{tikzpicture}[x=1cm,y=1cm,line cap=round]']
    yl = 'R' if kind == 'IS' else 'P'
    L.append(r'\draw[->,gris] (0,0)--(3.5,0) node[below,font=\ui\scriptsize]{$y$};')
    L.append(r'\draw[->,gris] (0,0)--(0,3) node[left,font=\ui\scriptsize]{$%s$};' % yl)
    if kind == 'IS':
        L.append(_curve(0.5, 2.6, 2.7, 0.4, 0, 'thick,encre', 'IS'))
        L.append(_curve(0.5, 0.4, 2.7, 2.6, 0, 'thick,encre', 'LM'))
        L.append(_shifted(ex, sh['IS'], col, 0.5, 2.6, 2.7, 0.4, 'IS'))
        L.append(_shifted(ex, sh['LM'], col, 0.5, 0.4, 2.7, 2.6, 'LM'))
    else:
        L.append(_curve(0.5, 2.6, 2.7, 0.4, 0, 'thick,encre', '$y^d$'))
        L.append(_shifted(ex, sh['yd'], col, 0.5, 2.6, 2.7, 0.4, '$y^d$'))
        if h == 'LT':
            L.append(_curve(1.6, 0.25, 1.6, 2.75, 0, 'thick,encre', '$y^s_{LT}$', 'above'))
            L.append(_shifted(ex, sh['ys'], col, 1.6, 0.25, 1.6, 2.75, '$y^s_{LT}$').replace(
                'node[right', 'node[above'))
        else:
            L.append(_curve(0.5, 0.6, 2.7, 2.4, 0, 'thick,encre!70', '$y^s$'))
            L.append(_shifted(ex, sh['ys'], col, 0.5, 0.6, 2.7, 2.4, '$y^s$'))
            if h == 'CT':
                L.append(r'\draw[densely dotted,gris] (0,1.5)--(3.2,1.5) node[right,font=\ui\tiny]{$P_0$};')
    L.append(r'\end{tikzpicture}')
    return '\n'.join(x for x in L if x)


def graphique(ex, h):
    sh = ex.shift[h]
    r = ex.res[h]
    v = VT[h]
    t = [r'Plan $(y,R)$ : IS %s, LM %s.' % (dirword(ex, sh['IS']), dirword(ex, sh['LM']))]
    if h == 'LT':
        t.append(r'Plan $(y,P)$ : $y^d$ %s, $y^s_{LT}$ (verticale) %s.' % (
            dirword(ex, sh['yd']), dirword(ex, sh['ys'])))
    else:
        t.append(r'Plan $(y,P)$ : $y^d$ %s, $y^s$ %s%s.' % (
            dirword(ex, sh['yd']), dirword(ex, sh['ys']),
            r' ; $P$ reste à $P_0$' if h == 'CT' else ''))
    if h == 'MT' and ex.sign_of(r[P]) in (1, -1) and ex.sign_of(sh['LM']) != 0:
        t.append(r'Le déplacement de LM intègre l\'effet de la variation de $P$ sur $\frac{\bar M}{P}$.')
    # relations entre chocs
    rel = []
    if len(ex.chocs) >= 2:
        cand = {'CT': [(r'\dd y\CT', r[y]), (r'\dd R\CT', r[R])],
                'MT': [(r'\dd y\MT', r[y]), (r'\dd P\MT', r[P]), (r'\dd R\MT', r[R])],
                'LT': [(r'\dd y\LT', r[y]), (r'\dd P\LT', r[P]), (r'\dd R\LT', r[R])]}[h]
        for vt, e in cand:
            x = ex.relation(vt, e)
            if x:
                rel.append(x)
        if rel:
            t.append(r'Relations entre les chocs : ' + ' ; '.join(rel) + '.')
        else:
            t.append(r'Les chocs jouent dans le même sens sur les variables clés : '
                     r'pas de compensation possible.')
    g = (r'\par\smallskip{\centering ' + panel(ex, h, 'IS') + r'\hspace{1.2cm}' +
         panel(ex, h, 'P') + r'\par}')
    return ' '.join(t) + g


# ------------------------------------------------------------------
#  Récapitulatif
# ------------------------------------------------------------------
def recap(ex):
    rows = [(r'\dd y', y), (r'\dd n', n), (r'\dd R', R), (r'\dd P', P), (r'\dd W', W),
            (r'\dd\big(\frac{W}{P}\big)', 'wp')]
    s = [r'{\ui\small\bfseries\color{corr}Récapitulatif}\par\smallskip',
         r'\begin{adjustbox}{max width=\linewidth}\renewcommand{\arraystretch}{1.5}',
         r'\begin{tabular}{@{}l>{$}c<{$}>{$}c<{$}>{$}c<{$}@{}}\toprule',
         r'& \text{\ui\bfseries\color{ct}CT} & \text{\ui\bfseries\color{mt}MT} & \text{\ui\bfseries\color{lt}LT}\\\midrule']
    for t, k in rows:
        s.append('$%s$ & %s & %s & %s \\\\' % (t, R_(ex, ex.res['CT'][k]), R_(ex, ex.res['MT'][k]),
                                              R_(ex, ex.res['LT'][k])))
    s.append(r'\bottomrule\end{tabular}\end{adjustbox}')
    return '\n'.join(s)
