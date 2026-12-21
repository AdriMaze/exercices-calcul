# -*- coding: utf-8 -*-
"""
Moteur de génération des exercices de calcul (IS-LM / quasi-demande - quasi-offre).

Chaque modèle est calibré pour que l'état initial soit un équilibre de long terme
exact ; les multiplicateurs sont obtenus par différentiation totale du système
au voisinage de l'équilibre initial (v.e.i.), en arithmétique exacte (sympy).

  CT : P et W fixes (W bouge seulement si W_0 est choqué) ; IS, LM, FP
  MT : P flexible, W fixe ; IS, LM, FP, PD
  LT : P et W flexibles ; IS, LM, FP, PD, SD
"""
import sympy as sp
from sympy import Rational as Q

y, R, n, P, W = sp.symbols('y R n P W', positive=True)
LAM = sp.Symbol('lam', positive=True)
SYMNAMES = {LAM: r'\lambda'}
BEHAV = {'c', 'b', 'k', 'hM', 'v', 'kappa', 'a', 'gamma', 'ibar', 'ell', 'e', 'q', 'c1', 'c2'}
S01 = [Q(0), Q(1, 4), Q(1, 2), Q(3, 4), Q(1)]
SPOS = [Q(1, 100), Q(1, 10), Q(1), Q(10), Q(100)]
ENDO_TEX = {y: 'y', R: 'R', n: 'n', P: 'P', W: 'W'}


# ------------------------------------------------------------------
#  Formatage des nombres
# ------------------------------------------------------------------
def dec(x):
    """Rationnel -> écriture décimale française si elle est courte, sinon fraction."""
    x = sp.nsimplify(x)
    if x.is_Integer:
        return str(x)
    p, q = int(x.p), int(x.q)
    qq = q
    for f in (2, 5):
        while qq % f == 0:
            qq //= f
    if qq == 1:
        d = 0
        while (abs(p) * 10 ** d) % q:
            d += 1
        if d <= 3:
            v = abs(p) * 10 ** d // q
            s = str(v).rjust(d + 1, '0')
            s = s[:-d] + '{,}' + s[-d:]
            return ('-' if p < 0 else '') + s
    return frac(x)


def frac(x):
    x = sp.nsimplify(x)
    if x.is_Integer:
        return str(x)
    p, q = int(x.p), int(x.q)
    return ('-' if p < 0 else '') + r'\frac{%d}{%d}' % (abs(p), q)


def tex(expr):
    return sp.latex(expr, symbol_names=SYMNAMES)


# ------------------------------------------------------------------
#  Modèle
# ------------------------------------------------------------------
class Model:
    def __init__(self, famille):
        self.famille = famille
        self.par = {}          # clé -> dict(sym, val, tex, show)
        self.eq = {}           # nom -> (lhs, rhs)
        self.tex = {}          # nom -> latex
        self.notes = []        # précisions affichées sous les équations
        self.endo0 = {}
        self.has_lam = False
        self.free = {}         # paramètres libres : sym -> (échantillon de valeurs, texte)
        self.extra_eq = []     # équations supplémentaires (règle de Taylor)
        self.extra_unk = []    # inconnues supplémentaires (M endogène)

    def p(self, key, tex_, val, show=False):
        s = sp.Symbol(key, positive=True)
        self.par[key] = dict(sym=s, val=sp.nsimplify(val) if val is not None else None,
                             tex=tex_, show=show)
        return s

    def S(self, key):
        return self.par[key]['sym']

    def V(self, key):
        return self.par[key]['val']

    def point(self):
        d = dict(self.endo0)
        for k, v in self.par.items():
            if v['val'] is not None:
                d[v['sym']] = v['val']
        return d

    def F(self, name):
        l, r = self.eq[name]
        return l - r

    def check(self):
        pt = self.point()
        for nm in self.eq:
            res = sp.simplify(self.F(nm).subs(pt))
            assert res == 0, (self.famille, nm, res)

    def display_subs(self):
        """Substitue les paramètres non affichés par leur valeur."""
        return {v['sym']: v['val'] for v in self.par.values()
                if not v['show'] and v['val'] is not None}

    def symnames(self):
        d = dict(SYMNAMES)
        for v in self.par.values():
            d[v['sym']] = v['tex']
        return d

    def ltx(self, expr):
        return sp.latex(expr, symbol_names=self.symnames())


def linsolve(m, eqnames, unknowns, known):
    """Différentielle totale au v.e.i. : résout pour d(unknowns) en fonction de known.
    Si le modèle a une règle de Taylor, elle accompagne LM et M devient inconnue."""
    if 'LM' in eqnames and m.extra_eq:
        eqnames = list(eqnames) + m.extra_eq
        unknowns = list(unknowns) + m.extra_unk
        known = {k: v for k, v in known.items() if k not in m.extra_unk}
    pt = m.point()
    Fs = [m.F(e) for e in eqnames]
    J = sp.Matrix([[sp.simplify(sp.diff(F, u).subs(pt)) for u in unknowns] for F in Fs])
    rhs = []
    for F in Fs:
        s = 0
        for v, dv in known.items():
            if dv == 0:
                continue
            s += sp.simplify(sp.diff(F, v).subs(pt)) * dv
        rhs.append(-s)
    sol = J.LUsolve(sp.Matrix(rhs))
    return {u: sp.simplify(sp.expand(sol[i])) for i, u in enumerate(unknowns)}


# ------------------------------------------------------------------
#  Familles de modèles
# ------------------------------------------------------------------
def famille_A(alpha=Q(1, 2), fp='pow', a0=10, n0=100, m0=1, P0=1,
              c=Q(3, 4), b=500, k=Q(1, 2), h=250, R0=Q(1, 25),
              t0=20, g0=20, i0=30, opts=(), shocked=(), inv='lin',
              ib0=None, ell0=None, extra=None):
    """
    Famille « classique » :
      IS : y = c̄ + c(y - t) + ī - bR + g   (ou I = ī/R si inv='hyp')
      LM : M/P = k y - h R                  (ou M/P = k y + ℓ/R si inv='hyp')
      FP : y = a n^α   (ou (a n)^α)
      PD : P = (1+m) W / f'(n)
      SD : W = γ P  (γ a^λ P si 'lam')
    """
    extra = extra or {}
    opts = set(opts)
    shocked = set(shocked)
    m = Model('A' if inv == 'lin' else 'B')
    symb = 'symb' in opts
    sh = lambda key, default=False: default or key in shocked or (symb and key in BEHAV)
    if symb:
        m.notes.append(r'Paramètres en lettres : différencier dans le cas général, puis évaluer au v.e.i.')

    # --- production ----------------------------------------------------
    if 'gprod' in opts:
        phi_g = extra.get('phi_g', Q(1, 10))
        aa0 = sp.nsimplify(a0) - phi_g * g0
        m.p('a0', 'a_0', aa0, show=True)
        m.p('varphi', r'\varphi', phi_g, show=True)
        g_ = m.p('g', 'g', g0, show=True)
        A = m.S('a0') + m.S('varphi') * g_
    elif 'iprod' in opts:
        phi_i = extra.get('phi_i', Q(1, 10))
        aa0 = sp.nsimplify(a0) - phi_i * i0
        m.p('a0', 'a_0', aa0, show=True)
        m.p('varphi', r'\varphi', phi_i, show=True)
        i_ = m.p('ibar', r'\bar{\imath}', i0, show=True)
        A = m.S('a0') + m.S('varphi') * i_
    else:
        A = m.p('a', 'a', a0, show=sh('a', 'lam' in opts))
    L = n
    if 'h' in opts:
        L = m.p('hh', 'h', extra.get('h0', 1), show=True) * n
    Kf = 1
    if 'K' in opts:
        Kf = m.p('K', 'K', extra.get('K0', 100), show=True) ** (1 - alpha)
    if fp == 'pow':
        FP = A * Kf * L ** alpha
    else:
        FP = (A * L) ** alpha * Kf
    m.eq['FP'] = (y, FP)
    # inverse : n(y)
    nsol = [s for s in sp.solve(sp.Eq(y, FP), n)]
    pt_tmp = {m.S(k): v['val'] for k, v in m.par.items()}
    y0 = sp.nsimplify(FP.subs(pt_tmp).subs(n, n0))
    assert y0.is_Rational, ('y0 non rationnel', y0)
    nsol = [s for s in nsol if sp.simplify(s.subs(pt_tmp).subs(y, y0) - n0) == 0][0]
    m.n_of_y = nsol
    fprime_n = sp.diff(FP, n)
    fprime_y = sp.simplify(fprime_n.subs(n, nsol))

    # --- prix désirés --------------------------------------------------
    if 'mproc' in opts:
        thM = m.p('thetaM', r'\theta', sp.nsimplify(m0) / y0, show=True)
        mult = (1 + thM * y)
    else:
        mm = m.p('m', 'm', m0, show=True)
        mult = (1 + mm)
    pref = '(1+m)'
    if 'tauV' in opts:
        mult *= (1 + m.p('tauV', r'\tau_V', extra.get('tauV0', Q(1, 5)), show=True))
        pref += r'(1+\tau_V)'
    lab = 1
    se_tex = ''
    if 'se' in opts:
        lab = (1 - m.p('se', 's_e', extra.get('se0', Q(1, 10)), show=True))
        se_tex = r'(1-s_e)'
    X = W / fprime_y
    add = 0
    addtexs = []
    if 'pE' in opts:
        e = extra.get('e', 1)
        es = m.p('e', 'e', e, show=sh('e'))
        add += es * m.p('pE', 'p_E', extra.get('pE0', Q(1, 10)), show=True)
        addtexs.append(('e\\,' if sh('e') else (dec(e) if e != 1 else '')) + r'p_E')
    if 'tau' in opts:
        qv = extra.get('q0', Q(1, 10))
        qs = m.p('q', 'q', qv, show=sh('q'))
        add += (1 + m.p('tau', r'\tau', extra.get('tau0', Q(1, 10)), show=True)) * qs
        addtexs.append(r'(1+\tau)\,' + ('q' if sh('q') else dec(qv)))
    if 'tauC' in opts:
        ec = extra.get('eC', Q(1, 2))
        add += ec * m.p('tauC', r'\tau_C', extra.get('tauC0', Q(1, 5)), show=True)
        if extra.get('tauC0', 1) == 0:
            m.par['tauC']['val'] = sp.Integer(0)
        addtexs.append(dec(ec) + r'\,\tau_C')
    addtex = ' + '.join(addtexs) if addtexs else None
    PDr = mult * (lab * X + add * P)
    m.eq['PD'] = (P, PDr)

    # --- salaires désirés ----------------------------------------------
    m.endo0 = {y: y0, n: sp.nsimplify(n0), P: sp.nsimplify(P0)}
    pt = m.point()
    W0 = sp.solve(sp.Eq(P, PDr).subs(pt), W)
    assert len(W0) == 1 and W0[0] > 0, ('W0', W0)
    W0 = sp.nsimplify(W0[0])
    m.endo0[W] = W0
    if 'lam' in opts:
        m.has_lam = True
        assert a0 == 1
        gam = m.p('gamma', r'\gamma', W0 / P0, show=sh('gamma', True))
        if extra.get('lam_val') is not None:      # λ numérique (le signe n'en dépend pas)
            SDr = gam * A ** m.p('lamv', r'\lambda', extra['lam_val'], show=True) * P
        else:
            m.free[LAM] = (S01, r'\lambda\in[0,1]')
            SDr = gam * A ** LAM * P
    elif 'lamI' in opts:
        l0 = W0 / (2 * P0 * a0)
        gam = m.p('gamma', r'\gamma', W0 / P0 - l0 * a0, show=True)
        lI = m.p('lamI', r'\lambda', l0, show=True)
        m.par['a']['show'] = True
        SDr = (gam + lI * A) * P
    elif 'nbar' in opts and extra.get('eps_free'):
        nb = m.p('nbar', r'\bar{n}', sp.nsimplify(n0), show=True)
        gam = m.p('gamma', r'\gamma', W0 / P0, show=True)
        eps = m.p('eps', r'\varepsilon', None, show=True)
        m.free[eps] = ([Q(1, 4), Q(1, 2), Q(1), Q(2), Q(3)], r'\varepsilon>0')
        SDr = gam * (n / nb) ** eps * P
    elif 'nbar' in opts:
        nb0 = sp.nsimplify(extra.get('nbar0', sp.nsimplify(n0) * Q(5, 4)))
        nb = m.p('nbar', r'\bar{n}', nb0, show=True)
        gam = m.p('gamma', r'\gamma', W0 / P0 * nb0 / n0, show=True)
        SDr = gam * n / nb * P
    else:
        gam = m.p('gamma', r'\gamma', W0 / P0, show=sh('gamma'))
        SDr = gam * P
    m.eq['SD'] = (W, SDr)

    # --- IS ------------------------------------------------------------
    cs = m.p('c', 'c', c, show=sh('c'))
    t_ = m.p('t', 't', t0, show=True) if not ({'tauy', 'two'} & opts) else None
    if 'gy' in opts:
        g_ = m.p('gammag', r'\gamma_g', sp.nsimplify(g0) / y0, show=True) * y
        Gtex = r'\gamma_g\,y'
    elif 'gprod' not in opts:
        g_ = m.p('g', 'g', g0, show=True)
        Gtex = 'g'
    else:
        Gtex = 'g'
    if inv == 'lin':
        if 'iprod' not in opts:
            i_ = m.p('ibar', r'\bar{\imath}', i0, show=True)
        bs = m.p('b', 'b', b, show=sh('b'))
        rr = R
        rtex = 'R'
        if 'sigma' in opts:
            rr = R + m.p('sigma', r'\sigma', extra.get('sigma0', Q(1, 100)), show=True)
            rtex = r'(R+\sigma)'
        if 'pi' in opts:
            rr = R - m.p('pie', r'\pi^{e}', extra.get('pi0', Q(1, 100)), show=True)
            rtex = r'(R-\pi^{e})'
        if 'taus' in opts:
            ts = m.p('taus', r'\tau_s', extra.get('taus0', Q(1, 4)), show=True)
            I = (1 - ts) * i_ - bs * rr
            Itex = r'(1-\tau_s)\,\bar{\imath} - %s%s' % ('b' if sh('b') else dec(b), rtex)
        else:
            I = i_ - bs * rr
            Itex = r'\bar{\imath} - %s%s' % ('b' if sh('b') else dec(b), rtex)
        if 'v' in opts:
            I += m.p('v', 'v', extra.get('v0', Q(1, 10)), show=sh('v')) * y
            Itex += ' + %sy' % (dec(m.V('v')) if not sh('v') else 'v')
    else:
        ibv = ib0 if ib0 is not None else Q(1, 10)
        i_ = m.p('ibar', r'\bar{\imath}', ibv, show=sh('ibar'))
        rr = R
        if 'sigma' in opts:
            rr = R + m.p('sigma', r'\sigma', extra.get('sigma0', Q(1, 100)), show=True)
        I = i_ / rr
        num = r'\bar{\imath}' if sh('ibar') else None
        rden = r'(R+\sigma)' if 'sigma' in opts else 'R'
        if num:
            Itex = r'\frac{\bar{\imath}}{%s}' % rden
        else:
            Itex = _frac_over(ibv, rden)
    ctex = dec(c) if not sh('c') else 'c'
    if 'tauy' in opts:
        tau_y = m.p('tauy', r'\tau_y', extra.get('tauy0', Q(1, 5)), show=True)
        C = cs * (1 - tau_y) * y
        Ctex = r'%s\,(1-\tau_y)\,y' % ctex
    elif 'two' in opts:
        c1 = m.p('c1', 'c_1', extra.get('c1', Q(9, 10)), show=sh('c1'))
        c2 = m.p('c2', 'c_2', extra.get('c2', Q(1, 2)), show=sh('c2'))
        be = m.p('beta', r'\beta', extra.get('beta0', Q(2, 5)), show=True)
        t1 = m.p('t1', 't_1', extra.get('t10', 5), show=True)
        t2 = m.p('t2', 't_2', extra.get('t20', 15), show=True)
        C = c1 * (be * y - t1) + c2 * ((1 - be) * y - t2)
        Ctex = r'%s\,(\beta y - t_1) + %s\,\big((1-\beta)\,y - t_2\big)' % (
            'c_1' if sh('c1') else dec(m.V('c1')), 'c_2' if sh('c2') else dec(m.V('c2')))
        m.notes.append(r'Deux types de ménages : les ménages 1 perçoivent la part $\beta$ du revenu, '
                       r'les ménages 2 la part $1-\beta$.')
    elif 'tauCh' in opts:
        ec = extra.get('eC', Q(1, 2))
        if extra.get('rho_free'):
            rho = m.p('rho', r'\rho', None, show=True)
            m.free[rho] = (S01, r'\rho\in[0,1]')
            C = cs * (y - t_ + rho * ec * m.S('tauC') * y)
            Ctex = r'%s\,(y - t + \rho\,%s\,\tau_C\,y)' % (ctex, dec(ec))
        elif extra.get('rho0') is not None:
            rho = m.p('rho', r'\rho', extra['rho0'], show=True)
            C = cs * (y - t_ + rho * ec * m.S('tauC') * y)
            Ctex = r'%s\,(y - t + \rho\,%s\,\tau_C\,y)' % (ctex, dec(ec))
        else:
            C = cs * (y - t_ + ec * m.S('tauC') * y)
            Ctex = r'%s\,(y - t + %s\,\tau_C\,y)' % (ctex, dec(ec))
    elif 'pEh' in opts:
        th = extra.get('theta', 100)
        C = cs * (y - t_ - th * m.S('pE'))
        Ctex = r'%s\,(y - t - %s\,p_E)' % (ctex, dec(th))
    else:
        C = cs * (y - t_)
        Ctex = r'%s\,(y - t)' % ctex
    cb = m.p('cbar', r'\bar{c}', 1, show=True)  # calibré plus bas
    rhs = cb + C + I + g_
    Om = None
    if 'Omega' in opts:
        kap = extra.get('kappa', Q(1, 10))
        ks_ = m.p('kappa', r'\kappa', kap, show=sh('kappa'))
        Om = m.p('Omega', r'\Omega', extra.get('Omega0', 50), show=True)
        if 'tauO' in opts:
            tO = m.p('tauO', r'\tau_\Omega', extra.get('tauO0', Q(1, 5)), show=True)
            rhs += ks_ * (1 - tO) * Om / P
        else:
            rhs += ks_ * Om / P
    if 'Bint' in opts:
        kB = extra.get('kB', Q(1, 2))
        Bd = m.p('Bd', 'B', extra.get('B0', 100), show=True)
        rhs += kB * R * Bd / P
    m.eq['IS'] = (y, rhs)
    pt = m.point()
    pt.pop(cb)
    _z = sp.Symbol('_z')
    cb0 = sp.solve((y - rhs).subs(pt).subs(R, R0).subs(cb, _z), _z)[0]
    assert cb0 > 0, ('c̄ <= 0', cb0)
    m.par['cbar']['val'] = sp.nsimplify(cb0)
    istex = r'y = \bar{c} + ' + Ctex + ' + ' + Itex + ' + ' + Gtex
    if Om is not None:
        istex += r' + %s%s\,\frac{\Omega}{P}' % ('\\kappa' if sh('kappa') else dec(extra.get('kappa', Q(1, 10))),
                                                 r'\,(1-\tau_\Omega)' if 'tauO' in opts else '')
    if 'Bint' in opts:
        istex += r' + %s\,\frac{RB}{P}' % dec(extra.get('kB', Q(1, 2)))
    m.tex['IS'] = istex

    # --- LM ------------------------------------------------------------
    m.endo0[R] = sp.nsimplify(R0)
    if inv == 'lin':
        ks = m.p('k', 'k', k, show=sh('k'))
        hs = m.p('hM', r'\ell_R', h, show=sh('hM'))
        lm_r = ks * y - hs * R
        lmtex = r'%sy - %sR' % ('k' if sh('k') else ('' if k == 1 else dec(k)), r'\ell_R' if sh('hM') else ('' if h == 1 else dec(h)))
    else:
        lv = ell0 if ell0 is not None else Q(1, 10)
        ls = m.p('ell', r'\ell', lv, show=sh('ell'))
        lm_r = k * y + ls / R
        lmtex = r'%sy + %s' % (_coef(k), r'\frac{\ell}{R}' if sh('ell') else _frac_over(lv, 'R'))
    if 'ell' in opts and inv == 'lin':
        l0 = m.p('ell0', r'\ell_0', extra.get('ell00', 10), show=True)
        lm_r = l0 + lm_r
        lmtex = r'\ell_0 + ' + lmtex
    if 'phi' in opts:
        ph = m.p('phi', r'\phi', extra.get('phi0', 4), show=True)
        Bb = m.p('B', 'B', 1, show=True)
        m.eq['LM'] = (ph * Bb / P, lm_r)
        pt = m.point(); pt.pop(Bb)
        B0 = sp.solve(sp.Eq(ph * Bb / P, lm_r).subs(pt), Bb)[0]
        assert B0 > 0
        m.par['B']['val'] = sp.nsimplify(B0)
        m.tex['LM'] = r'\frac{\phi B}{P} = ' + lmtex
    else:
        Mb = m.p('M', r'\bar{M}', 1, show=True)
        m.eq['LM'] = (Mb / P, lm_r)
        pt = m.point(); pt.pop(Mb)
        M0 = sp.solve(sp.Eq(Mb / P, lm_r).subs(pt), Mb)[0]
        assert M0 > 0, ('M <= 0', M0)
        m.par['M']['val'] = sp.nsimplify(M0)
        m.tex['LM'] = r'\frac{\bar{M}}{P} = ' + lmtex
    if 'taylor' in opts:
        if extra.get('theta_free'):
            th0, Pst = 0, sp.nsimplify(P0)
            thT = m.p('thetaT', r'\theta_T', None, show=True)
            m.free[thT] = (SPOS, r'\theta_T>0')
        else:
            th0 = extra.get('theta0', Q(1, 10))
            Pst = extra.get('Pstar', sp.nsimplify(P0) * Q(4, 5))
            thT = m.p('thetaT', r'\theta_T', th0, show=True)
        Ps = m.p('Pstar', r'P^{*}', Pst, show=True)
        Rb = m.p('Rbar', r'\bar{R}', sp.nsimplify(R0) - th0 * (sp.nsimplify(P0) - Pst), show=True)
        assert m.V('Rbar') > 0
        m.eq['TR'] = (R, Rb + thT * (P - Ps))
        m.extra_eq = ['TR']
        m.extra_unk = [m.S('M')]
        m.notes.append(r'Règle de Taylor : $R=\bar R+\theta_T\,(P-P^{*})$ ; '
                       r'la banque centrale fixe $R$ et $\bar M$ s\'ajuste (endogène).')

    # --- affichage FP / PD / SD ----------------------------------------
    ds = m.display_subs()
    if fp == 'pow':
        m.tex['FP'] = 'y = ' + m.ltx(FP.subs(ds))
    else:
        m.tex['FP'] = r'y = \left(' + m.ltx((A * L).subs(ds)) + r'\right)^{%s}' % m.ltx(alpha) + \
            (r'\,' + m.ltx(Kf.subs(ds)) if Kf != 1 else '')
    Xd = sp.simplify(X.subs(ds))
    xt = m.ltx(Xd)
    # (1-s_e) ne porte que sur le coût salarial
    if addtex is None:
        core = pref + se_tex + r'\,' + xt
    else:
        core = pref + r'\left(' + se_tex + (r'\,' if se_tex else '') + xt + ' + ' + addtex + r'\,P\right)'
    m.tex['PD'] = 'P = ' + core
    if 'mproc' in opts:
        m.tex['PD'] += r', \quad m = \theta y'
        m.notes.append(r'Taux de marge procyclique : $m=\theta y$.')
    if 'lam' in opts:
        m.tex['SD'] = r'W = \gamma\,a^{\lambda}P'
    elif 'lamI' in opts:
        m.tex['SD'] = r'W = (\gamma + \lambda a)\,P'
    elif 'nbar' in opts and extra.get('eps_free'):
        m.tex['SD'] = r'W = \gamma\,\Big(\frac{n}{\bar{n}}\Big)^{\varepsilon}P'
    elif 'nbar' in opts:
        m.tex['SD'] = r'W = \gamma\,\frac{n}{\bar{n}}\,P'
    elif m.par['gamma']['show']:
        m.tex['SD'] = r'W = \gamma P'
    else:
        m.tex['SD'] = 'W = ' + m.ltx(SDr.subs(ds))
    m.check()
    return m


def _coef(k):
    k = sp.nsimplify(k)
    if k == 1:
        return ''
    if k.is_Integer:
        return str(k)
    return r'\frac{%d}{%d}' % (k.p, k.q)


def _frac_over(v, den):
    v = sp.nsimplify(v)
    if v.p == 1:
        return r'\frac{1}{%s%s}' % ('' if v.q == 1 else v.q, den)
    return r'\frac{%d}{%s%s}' % (v.p, '' if v.q == 1 else v.q, den)


def famille_C(a0=1, y0=2, theta=Q(1, 2), W0=1, k=Q(1, 3), ell=Q(1, 10), ib=Q(1, 10),
              R0=Q(3, 10), lam=False, shocked=(), inv='hyp', b=None, extra=None):
    """
    Famille « effets de répartition » (CC2 ELB 16, EF 25) :
      C = W n / P ;  I = ī / R ;  IS : y = Wn/P + ī/R + g
      LM : M/P = k y + ℓ / R ;  FP : y = a n ;  PD : P = (1+m) W / a, m = θ y
      SD : W = γ a^λ P
    """
    shocked = set(shocked)
    extra = extra or {}
    m = Model('C')
    sh = lambda key, d=False: d or key in shocked
    a = m.p('a', 'a', a0, show=True)
    m.eq['FP'] = (y, a * n)
    m.n_of_y = y / a
    th = sp.nsimplify(theta)
    m.eq['PD'] = (P, (1 + th * y) * W / a)
    n0 = sp.nsimplify(y0) / a0
    P0 = (1 + th * y0) * sp.nsimplify(W0) / a0
    m.endo0 = {y: sp.nsimplify(y0), n: n0, P: P0, W: sp.nsimplify(W0), R: sp.nsimplify(R0)}
    if lam:
        m.has_lam = True
        m.free[LAM] = (S01, r'\lambda\in[0,1]')
        assert a0 == 1
    gam = m.p('gamma', r'\gamma', sp.nsimplify(W0) / P0, show=sh('gamma', lam))
    m.eq['SD'] = (W, gam * (a ** LAM if lam else 1) * P)
    g_ = m.p('g', 'g', 1, show=True)
    if inv == 'hyp':
        i_ = m.p('ibar', r'\bar{\imath}', ib, show=sh('ibar'))
        rr = R
        rden = 'R'
        if 'sigma' in shocked:
            rr = R + m.p('sigma', r'\sigma', extra.get('sigma0', Q(1, 10)), show=True)
            rden = r'(R+\sigma)'
        I = i_ / rr
        Itex = (r'\frac{\bar{\imath}}{%s}' % rden) if sh('ibar') else _frac_over(ib, rden)
    else:
        i_ = m.p('ibar', r'\bar{\imath}', extra.get('i0', 1), show=True)
        I = i_ - b * R
        Itex = r'\bar{\imath} - %sR' % dec(b)
    m.eq['IS'] = (y, W * n / P + I + g_)
    pt = m.point()
    pt.pop(g_)
    _z = sp.Symbol('_z')
    g0 = sp.solve((y - W * n / P - I - g_).subs(pt).subs(g_, _z), _z)[0]
    assert g0 >= 0, ('g<0', g0)
    m.par['g']['val'] = sp.nsimplify(g0)
    m.tex['IS'] = r'y = \frac{Wn}{P} + ' + Itex + ' + g'
    Mb = m.p('M', r'\bar{M}', 1, show=True)
    if inv == 'hyp':
        ls = m.p('ell', r'\ell', ell, show=sh('ell'))
        lm_r = k * y + ls / R
        lmtex = r'%sy + %s' % (_coef(k), r'\frac{\ell}{R}' if sh('ell') else _frac_over(ell, 'R'))
    else:
        lm_r = k * y - extra['h'] * R
        lmtex = r'%sy - %sR' % (dec(k), '' if extra['h'] == 1 else dec(extra['h']))
    m.eq['LM'] = (Mb / P, lm_r)
    pt = m.point(); pt.pop(Mb)
    M0 = sp.solve(sp.Eq(Mb / P, lm_r).subs(pt), Mb)[0]
    assert M0 > 0
    m.par['M']['val'] = sp.nsimplify(M0)
    m.tex['LM'] = r'\frac{\bar{M}}{P} = ' + lmtex
    m.tex['FP'] = 'y = an'
    m.tex['PD'] = r'P = (1+m)\,\frac{W}{a}, \quad m = %s' % m.ltx(th * y)
    m.tex['SD'] = (r'W = \gamma\,a^{\lambda}P' if lam else
                   'W = ' + m.ltx((gam if sh('gamma') else m.V('gamma')) * P))
    m.notes.append(r'Consommation : $C=\frac{Wn}{P}$ (effets de répartition) ; '
                   r'taux de marge procyclique $m=%s$.' % m.ltx(th * y))
    m.check()
    return m
