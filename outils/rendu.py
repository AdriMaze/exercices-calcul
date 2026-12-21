# -*- coding: utf-8 -*-
"""Chocs, calculs CT/MT/LT, analyse et rendu LaTeX d'un exercice."""
import sympy as sp
from sympy import Rational as Q
from moteur import y, R, n, P, W, LAM, linsolve, frac, dec

HORIZONS = ('CT', 'MT', 'LT')
SAMPLES = [Q(0), Q(1, 4), Q(1, 2), Q(3, 4), Q(1)]

# ------------------------------------------------------------------
#  Catalogue des chocs
# ------------------------------------------------------------------
PHRASES = {
    'g': ("la hausse de $g$ accroît directement la demande de biens",
          "la baisse de $g$ réduit directement la demande de biens"),
    't': ("la hausse de $t$ réduit le revenu disponible, donc la consommation",
          "la baisse de $t$ augmente le revenu disponible, donc la consommation"),
    'gt': ("la dépense publique supplémentaire n'est que partiellement compensée par la baisse "
           "de consommation due à l'impôt (théorème d'Haavelmo)",
           "la baisse de la dépense publique n'est que partiellement compensée par la hausse "
           "de consommation due à la baisse d'impôt (théorème d'Haavelmo)"),
    'gM': ("la dépense publique augmente et elle est financée par création monétaire : "
           "les marchés des biens et de la monnaie sont stimulés en même temps",
           "la dépense publique baisse et la masse monétaire est réduite d'autant"),
    'M': ("la hausse de $\\bar M$ crée un excès d'offre de monnaie : $R$ baisse, ce qui stimule l'investissement",
          "la baisse de $\\bar M$ crée un excès de demande de monnaie : $R$ monte, ce qui freine l'investissement"),
    'cbar': ("la consommation autonome augmente (regain de confiance)",
             "la consommation autonome baisse (perte de confiance des ménages)"),
    'ibar': ("l'investissement autonome augmente (anticipations favorables)",
             "l'investissement autonome baisse (anticipations pessimistes)"),
    'sigma': ("la hausse de la prime de risque renchérit le financement : l'investissement baisse à $R$ donné",
              "la baisse de la prime de risque allège le coût du financement : l'investissement augmente à $R$ donné"),
    'pie': ("la hausse de l'inflation anticipée fait baisser le taux réel $R-\\pi^e$ : l'investissement augmente à $R$ donné",
            "la baisse de l'inflation anticipée fait monter le taux réel $R-\\pi^e$ : l'investissement baisse à $R$ donné"),
    'ell': ("la demande de monnaie augmente à revenu et taux donnés : excès de demande de monnaie, $R$ tend à monter",
            "la demande de monnaie baisse à revenu et taux donnés : excès d'offre de monnaie, $R$ tend à baisser"),
    'tauy': ("la hausse du taux d'imposition réduit la part du revenu consommée : le multiplicateur baisse",
             "la baisse du taux d'imposition augmente la part du revenu consommée : le multiplicateur augmente"),
    'c': ("la propension à consommer augmente : la consommation et le multiplicateur augmentent",
          "la propension à consommer baisse (épargne de précaution) : la consommation et le multiplicateur baissent"),
    'Omega': ("la hausse du patrimoine augmente la consommation (effet richesse)",
              "la baisse du patrimoine réduit la consommation (effet richesse)"),
    'phi': ("la hausse du multiplicateur monétaire augmente l'offre de monnaie",
            "la baisse du multiplicateur monétaire (crise bancaire, crédit plus rare) réduit l'offre de monnaie"),
    'a': ("la productivité augmente : à $W$ et $P$ donnés, les firmes veulent produire davantage",
          "la productivité baisse : à $W$ et $P$ donnés, les firmes veulent produire moins"),
    'm': ("la hausse du taux de marge augmente le prix désiré à production donnée",
          "la baisse du taux de marge réduit le prix désiré à production donnée"),
    'gamma': ("le salaire réel désiré augmente ; ce choc ne joue qu'au moment où $W$ est renégocié, donc à LT",
              "le salaire réel désiré baisse ; ce choc ne joue qu'au moment où $W$ est renégocié, donc à LT"),
    'W0': ("la hausse du salaire nominal augmente le coût du travail",
           "la baisse du salaire nominal réduit le coût du travail"),
    'tauV': ("la hausse de la TVA augmente le prix désiré à production donnée",
             "la baisse de la TVA réduit le prix désiré à production donnée"),
    'K': ("la hausse du capital augmente la productivité marginale du travail",
          "la baisse du capital réduit la productivité marginale du travail"),
    'pE': ("la hausse du prix réel de l'énergie augmente le coût unitaire de production",
           "la baisse du prix réel de l'énergie réduit le coût unitaire de production"),
    'pEh': ("la hausse du prix de l'énergie augmente le coût des firmes et réduit le revenu disponible des ménages",
            "la baisse du prix de l'énergie réduit le coût des firmes et augmente le revenu disponible des ménages"),
    'hh': ("la hausse de la durée du travail augmente la production par salarié",
           "la baisse de la durée du travail réduit la production par salarié"),
    'se': ("la subvention à l'embauche réduit le coût du travail pour les firmes",
           "la baisse de la subvention à l'embauche augmente le coût du travail pour les firmes"),
    'tau': ("la hausse des droits de douane renchérit les intrants importés",
            "la baisse des droits de douane réduit le coût des intrants importés"),
    'gprod': ("la hausse de $g$ accroît la demande de biens et, via $a=a_0+\\varphi g$, la productivité",
              "la baisse de $g$ réduit la demande de biens et, via $a=a_0+\\varphi g$, la productivité"),
    'iprod': ("la hausse de $\\bar\\imath$ accroît la demande de biens et, via $a=a_0+\\varphi\\bar\\imath$ (IA), la productivité",
              "la baisse de $\\bar\\imath$ réduit la demande de biens et, via $a=a_0+\\varphi\\bar\\imath$, la productivité"),
    'b': ("l'investissement devient plus sensible au taux d'intérêt (conditions de crédit plus strictes)",
          "l'investissement devient moins sensible au taux d'intérêt (conditions de crédit assouplies)"),
    'k': ("la demande de monnaie devient plus sensible au revenu",
          "la demande de monnaie devient moins sensible au revenu (paiements dématérialisés)"),
    'hM': ("la demande de monnaie devient plus sensible au taux d'intérêt",
           "la demande de monnaie devient moins sensible au taux d'intérêt"),
    'v': ("l'investissement réagit davantage à l'activité (effet accélérateur renforcé)",
          "l'investissement réagit moins à l'activité (effet accélérateur affaibli)"),
    'kappa': ("la consommation devient plus sensible au patrimoine (effet richesse renforcé)",
              "la consommation devient moins sensible au patrimoine (effet richesse affaibli)"),
    'phiIA': ("l'investissement devient plus efficace pour accroître la productivité (diffusion de l'IA)",
              "l'investissement devient moins efficace pour accroître la productivité"),
    'e': ("l'intensité énergétique de la production augmente",
          "l'intensité énergétique de la production baisse (sobriété, efficacité énergétique)"),
    'q': ("le prix mondial des intrants importés augmente",
          "le prix mondial des intrants importés baisse"),
    'gammag': ("la part du revenu consacrée aux dépenses publiques augmente : la demande devient plus réactive au revenu",
               "la part du revenu consacrée aux dépenses publiques baisse : la demande devient moins réactive au revenu"),
    'tauO': ("la taxe sur le patrimoine réduit le patrimoine net mobilisable, donc la consommation",
             "la baisse de la taxe sur le patrimoine augmente le patrimoine net, donc la consommation"),
    'taus': ("la hausse de l'impôt sur les sociétés réduit l'investissement autonome net",
             "la baisse de l'impôt sur les sociétés augmente l'investissement autonome net"),
    'Bd': ("la hausse de la dette détenue par les ménages augmente leurs revenus d'intérêts, donc la consommation",
           "la baisse de la dette détenue par les ménages réduit leurs revenus d'intérêts, donc la consommation"),
    'thetaT': ("la banque centrale réagit plus fortement à l'écart de prix : avec $P_0>P^*$, $R$ monte",
               "la banque centrale réagit moins fortement à l'écart de prix : avec $P_0>P^*$, $R$ baisse"),
    'tauC': ("la taxe carbone augmente le coût unitaire de production",
             "la baisse de la taxe carbone réduit le coût unitaire de production"),
    'tauCh': ("la taxe carbone augmente le coût des firmes, mais son produit est reversé aux ménages",
              "la baisse de la taxe carbone réduit le coût des firmes et le revenu reversé aux ménages"),
    'lamI': ("l'indexation des salaires sur la productivité augmente : le salaire réel désiré monte (effet à LT)",
             "l'indexation des salaires sur la productivité baisse : le salaire réel désiré baisse (effet à LT)"),
    'nbar': ("la population active augmente : à emploi donné, le chômage monte et le salaire réel désiré baisse (effet à LT)",
             "la population active baisse : à emploi donné, le chômage baisse et le salaire réel désiré monte (effet à LT)"),
    'beta': ("la part du revenu perçue par les ménages modestes (forte propension à consommer) augmente",
             "la part du revenu perçue par les ménages modestes (forte propension à consommer) baisse"),
    't1': ("les impôts des ménages modestes augmentent", "les impôts des ménages modestes baissent"),
    't2': ("les impôts des ménages aisés augmentent", "les impôts des ménages aisés baissent"),
    'thetaM': ("les marges deviennent plus procycliques : à production donnée, le prix désiré augmente",
               "les marges deviennent moins procycliques : à production donnée, le prix désiré baisse"),
    'aC': ("la productivité augmente : l'offre est stimulée, mais à $y$ donné il faut moins de travail, "
           "donc la masse salariale $\\frac{Wn}{P}$ et la consommation baissent",
           "la productivité baisse : l'offre recule, mais à $y$ donné il faut plus de travail, "
           "donc la masse salariale $\\frac{Wn}{P}$ et la consommation augmentent"),
    'W0C': ("la hausse du salaire nominal augmente le coût du travail, mais aussi le pouvoir d'achat "
            "des salariés $\\frac{Wn}{P}$ et donc la consommation",
            "la baisse du salaire nominal réduit le coût du travail, mais aussi le pouvoir d'achat "
            "des salariés $\\frac{Wn}{P}$ et donc la consommation"),
}

TYPE = {'g': 'D', 't': 'D', 'gt': 'D', 'gM': 'D', 'M': 'D', 'cbar': 'D', 'ibar': 'D',
        'sigma': 'D', 'pie': 'D', 'ell': 'D', 'tauy': 'D', 'c': 'D', 'Omega': 'D', 'phi': 'D',
        'a': 'O', 'm': 'O', 'gamma': 'O', 'W0': 'O', 'tauV': 'O', 'K': 'O', 'pE': 'O',
        'hh': 'O', 'se': 'O', 'tau': 'O',
        'b': 'D', 'k': 'D', 'hM': 'D', 'v': 'D', 'kappa': 'D', 'phiIA': 'O', 'e': 'O', 'q': 'O',
        'gammag': 'D', 'tauO': 'D', 'taus': 'D', 'Bd': 'D', 'thetaT': 'D',
        'tauC': 'O', 'lamI': 'O', 'nbar': 'O', 'tauCh': 'DO',
        'beta': 'D', 't1': 'D', 't2': 'D', 'thetaM': 'O',
        'pEh': 'DO', 'gprod': 'DO', 'iprod': 'DO', 'aC': 'DO', 'W0C': 'DO'}


class Choc:
    def __init__(self, kind, sign, m, transitoire=False):
        self.kind, self.sign, self.transitoire = kind, sign, transitoire
        P0 = m.endo0[P]
        par = {  # kind -> (clé du paramètre, symbole latex du choc)
            'g': ('g', r'\dd g'), 't': ('t', r'\dd t'), 'M': ('M', r'\dd\Mbar'),
            'cbar': ('cbar', r'\dd\bar c'), 'ibar': ('ibar', r'\dd\bar\imath'),
            'sigma': ('sigma', r'\dd\sigma'), 'pie': ('pie', r'\dd\pi^{e}'),
            'tauy': ('tauy', r'\dd\tau_y'), 'c': ('c', r'\dd c'), 'Omega': ('Omega', r'\dd\Omega'),
            'phi': ('phi', r'\dd\phi'), 'a': ('a', r'\dd a'), 'm': ('m', r'\dd m'),
            'gamma': ('gamma', r'\dd\gamma'), 'tauV': ('tauV', r'\dd\tau_V'), 'K': ('K', r'\dd K'),
            'pE': ('pE', r'\dd p_E'), 'pEh': ('pE', r'\dd p_E'), 'hh': ('hh', r'\dd h'),
            'se': ('se', r'\dd s_e'), 'tau': ('tau', r'\dd\tau'),
            'b': ('b', r'\dd b'), 'k': ('k', r'\dd k'), 'hM': ('hM', r'\dd\ell_R'),
            'v': ('v', r'\dd v'), 'kappa': ('kappa', r'\dd\kappa'), 'phiIA': ('varphi', r'\dd\varphi'),
            'e': ('e', r'\dd e'), 'q': ('q', r'\dd q'),
            'gammag': ('gammag', r'\dd\gamma_g'), 'tauO': ('tauO', r'\dd\tau_\Omega'),
            'taus': ('taus', r'\dd\tau_s'), 'Bd': ('Bd', r'\dd B'), 'thetaT': ('thetaT', r'\dd\theta_T'),
            'tauC': ('tauC', r'\dd\tau_C'), 'tauCh': ('tauC', r'\dd\tau_C'),
            'lamI': ('lamI', r'\dd\lambda'), 'nbar': ('nbar', r'\dd\bar n'),
            'beta': ('beta', r'\dd\beta'), 't1': ('t1', r'\dd t_1'), 't2': ('t2', r'\dd t_2'),
            'thetaM': ('thetaM', r'\dd\theta'),
            'gprod': ('g', r'\dd g'), 'iprod': ('ibar', r'\dd\bar\imath'), 'aC': ('a', r'\dd a'),
        }
        self.perts = {h: {} for h in HORIZONS}
        if kind == 'ell':
            key = 'ell0' if 'ell0' in m.par else 'ell'
            self.tex = r'\dd\ell_0' if key == 'ell0' else r'\dd\ell'
            for h in HORIZONS:
                self.perts[h] = {key: 1}
        elif kind in par:
            key, self.tex = par[kind]
            for h in HORIZONS:
                self.perts[h] = {key: 1}
        elif kind == 'gt':
            self.tex = r'\dd g'
            for h in HORIZONS:
                self.perts[h] = {'g': 1, 't': 1}
        elif kind == 'gM':
            self.tex = r'\dd g'
            for h in HORIZONS:
                self.perts[h] = {'g': 1, 'M': P0}
        elif kind in ('W0', 'W0C'):
            self.tex = r'\dd W_0'
            self.perts['CT'] = {'W': 1}
            self.perts['MT'] = {'W': 1}
            if not transitoire:
                self.perts['LT'] = {'gamma': 1 / P0}
        else:
            raise ValueError(kind)
        self.sym = sp.Symbol('d_' + kind)
        self.type = TYPE[kind]
        if kind == 'gt':
            self.label = r'\dd g=\dd t'
        elif kind == 'gM':
            self.label = r'\dd g=\dd\Mbar' if P0 == 1 else r'\dd\Mbar=%s\,\dd g' % frac(P0)
        else:
            self.label = self.tex
        self.phrase = PHRASES[kind][0 if sign > 0 else 1]
        if transitoire:
            self.phrase += " ; le choc est transitoire : il disparaît à LT"

    def ineq(self):
        return self.label + ('>0' if self.sign > 0 else '<0')


# ------------------------------------------------------------------
#  Outils d'affichage
# ------------------------------------------------------------------
def coef_tex(c, first):
    """Retourne (signe, corps) pour un coefficient."""
    c = sp.factor(sp.simplify(c))
    if c.is_Rational:
        s = '-' if c < 0 else ('' if first else '+')
        a = abs(c)
        body = '' if a == 1 else frac(a) + r'\,'
        return s, body
    # coefficient symbolique (λ)
    num, den = sp.fraction(sp.together(c))
    lead = sp.Poly(sp.expand(num), LAM).LC() if num.has(LAM) else num
    neg = (lead < 0) if lead.is_number else False
    if neg:
        c = -c
    s = '-' if neg else ('' if first else '+')
    t = sp.latex(sp.factor(c), symbol_names={LAM: r'\lambda'})
    if isinstance(sp.factor(c), sp.Add):
        t = r'\left(' + t + r'\right)'
    return s, t + r'\,'


def lin_tex(expr, syms, texs):
    expr = sp.expand(expr)
    out = ''
    for s_, t_ in zip(syms, texs):
        c = sp.simplify(expr.coeff(s_))
        if c == 0:
            continue
        sg, body = coef_tex(c, out == '')
        out += (' ' if out else '') + sg + (' ' if out and sg else '') + body + t_
    return out if out else '0'


FREE = {}   # paramètres libres du modèle courant : sym -> échantillon


def grid(expr):
    import itertools
    syms = [f for f in FREE if expr.has(f)]
    for combo in itertools.product(*[FREE[f] for f in syms]):
        yield expr.subs(dict(zip(syms, combo)))


def contrib_sign(c, s):
    """Signe de c*ds (s = signe du choc) ; 0, +1, -1 ou 'lam' (dépend des paramètres libres)."""
    c = sp.simplify(c)
    if c == 0:
        return 0
    if not any(c.has(f) for f in FREE):
        return s * (1 if c > 0 else -1)
    vals = set()
    for v in grid(c):
        v = sp.simplify(v)
        if v.is_number and v != 0 and v.is_finite:
            vals.add(1 if v > 0 else -1)
    if len(vals) == 1:
        return s * vals.pop()
    return 'lam'


def lam_threshold(c):
    num = sp.numer(sp.together(c))
    roots = [r for r in sp.solve(num, LAM) if r.is_real and 0 < r < 1]
    return roots


class Ex:
    """Un exercice : modèle + chocs -> résultats."""

    def __init__(self, num, titre, etoiles, model, chocs, intro, partie):
        self.num, self.titre, self.etoiles = num, titre, etoiles
        self.m, self.chocs, self.intro, self.partie = model, chocs, intro, partie
        FREE.clear()
        FREE.update({k: v[0] for k, v in model.free.items()})
        self.syms = [c.sym for c in chocs]
        self.texs = [c.tex for c in chocs]
        self.compute()

    # --- mouvements exogènes à un horizon ------------------------------
    def moves(self, h):
        mv = {}
        for c in self.chocs:
            for k, v in c.perts[h].items():
                if k == 'W':
                    continue
                s = self.m.S(k)
                mv[s] = mv.get(s, 0) + v * c.sym
        return mv

    def dW(self, h):
        return sum((c.perts[h].get('W', 0) * c.sym for c in self.chocs), 0)

    def compute(self):
        m = self.m
        P0, W0 = m.endo0[P], m.endo0[W]
        r = {}
        k = dict(self.moves('CT'))
        k.update({P: 0, W: self.dW('CT')})
        ct = linsolve(m, ['IS', 'LM', 'FP'], [y, R, n], k)
        ct[P] = 0
        ct[W] = self.dW('CT')
        k2 = dict(self.moves('CT'))
        k2.update({P: 0, W: self.dW('CT')})
        ct['ys'] = linsolve(m, ['PD', 'FP'], [y, n], k2)[y]
        k = dict(self.moves('MT'))
        k[W] = self.dW('MT')
        mt = linsolve(m, ['IS', 'LM', 'FP', 'PD'], [y, R, n, P], k)
        mt[W] = self.dW('MT')
        lt = linsolve(m, ['IS', 'LM', 'FP', 'PD', 'SD'], [y, R, n, P, W], dict(self.moves('LT')))
        for d in (ct, mt, lt):
            d['wp'] = sp.simplify(d[W] / P0 - W0 / P0 ** 2 * d[P])
        self.res = {'CT': ct, 'MT': mt, 'LT': lt}
        # dérivées partielles de y^d et y^s
        self.movers = []
        for h in HORIZONS:
            for s_ in self.moves(h):
                if s_ not in self.movers:
                    self.movers.append(s_)
        self.yd_part = {}
        self.ys_part = {}
        for v in [P, W] + self.movers:
            kk = {u: (1 if u == v else 0) for u in [P, W] + self.movers}
            self.yd_part[v] = linsolve(m, ['IS', 'LM', 'FP'], [y, R, n], kk)[y]
            self.ys_part[v] = linsolve(m, ['PD', 'FP'], [y, n], kk)[y]
        # déplacements des courbes
        self.shift = {}
        for h in HORIZONS:
            d = self.res[h]
            mv = self.moves(h)
            kis = dict(mv)
            kis.update({R: 0, P: d[P], W: d[W]})
            s_is = linsolve(m, ['IS', 'FP'], [y, n], kis)[y]
            klm = dict(mv)
            klm.update({R: 0, P: d[P]})
            try:
                s_lm = linsolve(m, ['LM'], [y], klm)[y]
            except Exception:      # règle de Taylor : « LM » horizontale
                s_lm = 0
            kyd = dict(mv)
            kyd.update({P: 0, W: d[W]})
            s_yd = linsolve(m, ['IS', 'LM', 'FP'], [y, R, n], kyd)[y]
            if h == 'LT':
                s_ys = d[y]
            else:
                s_ys = linsolve(m, ['PD', 'FP'], [y, n], kyd)[y]
            self.shift[h] = {'IS': s_is, 'LM': s_lm, 'yd': s_yd, 'ys': s_ys}

    # --- signes ---------------------------------------------------------
    def contribs(self, expr):
        e = sp.expand(expr)
        return [(c, sp.simplify(e.coeff(c.sym)), contrib_sign(e.coeff(c.sym), c.sign))
                for c in self.chocs]

    def sign_of(self, expr):
        cs = [x for x in self.contribs(expr) if x[2] != 0]
        if not cs:
            return 0
        if any(x[2] == 'lam' for x in cs):
            return 'lam'
        ss = set(x[2] for x in cs)
        return ss.pop() if len(ss) == 1 else '?'

    def describe(self, vtex, expr):
        cs = [x for x in self.contribs(expr) if x[2] != 0]
        if not cs:
            return '$%s=0$' % vtex
        if any(x[2] == 'lam' for x in cs):
            if len(cs) == 1:
                ch, c, _ = cs[0]
                roots = lam_threshold(c)
                if len(roots) == 1:
                    r0 = roots[0]
                    s0 = contrib_sign(c.subs(LAM, r0 / 2), ch.sign)
                    a, b = ('>', '<') if s0 == 1 else ('<', '>')
                    return (r'$%s%s0$ si $\lambda<%s$, $%s%s0$ si $\lambda>%s$'
                            % (vtex, a, sp.latex(r0), vtex, b, sp.latex(r0)))
            return r'$%s$ : signe indéterminé (dépend de $\lambda$%s)' % (
                vtex, ' et de l\'ampleur des chocs' if len(cs) > 1 else '')
        ss = set(x[2] for x in cs)
        if len(ss) == 1:
            return '$%s%s0$' % (vtex, '>' if ss.pop() == 1 else '<')
        if len(cs) == 2 and not any(any(x[1].has(f) for f in FREE) for x in cs):
            (c1, k1, s1), (c2, k2, s2) = cs
            if s1 < 0:
                (c1, k1, s1), (c2, k2, s2) = (c2, k2, s2), (c1, k1, s1)
            ratio = abs(k2 / k1)
            return (r'$%s$ indéterminé : $%s>0$ ssi $|%s|>%s|%s|$'
                    % (vtex, vtex, c1.tex, _rat(ratio), c2.tex))
        return r'$%s$ indéterminé (dépend de l\'ampleur relative des chocs)' % vtex

    def relation(self, vtex, expr):
        cs = [x for x in self.contribs(expr) if x[2] != 0]
        if len(cs) != 2 or any(x[2] == 'lam' or any(x[1].has(f) for f in FREE) for x in cs) or cs[0][2] == cs[1][2]:
            return None
        (c1, k1, _), (c2, k2, _) = cs
        return r'$|%s|=%s\,|%s| \Rightarrow %s=0$' % (c1.tex, _rat(abs(k2 / k1)), c2.tex, vtex)


def _rat(x):
    x = sp.nsimplify(x)
    return '' if x == 1 else frac(x)
