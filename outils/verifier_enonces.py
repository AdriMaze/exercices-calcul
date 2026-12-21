# -*- coding: utf-8 -*-
"""Vérifie les énoncés tels qu'imprimés : relit le LaTeX de chaque exercice et refait la résolution
de l'équilibre initial comme un étudiant (SD -> W/P ; PD+FP -> y^s ; y^d(P)=y^s -> P ; W ; n ; R ; IS)."""
import glob
import os
import re
import sympy as sp
from sympy.parsing.sympy_parser import (parse_expr, standard_transformations,
    implicit_multiplication, split_symbols_custom, convert_xor, rationalize)

def grp(s, i):
    """contenu de {…} commençant en s[i]=='{' ; renvoie (contenu, indice après)"""
    assert s[i] == '{', s[i:]
    d = 0
    for j in range(i, len(s)):
        if s[j] == '{': d += 1
        elif s[j] == '}':
            d -= 1
            if d == 0:
                return s[i+1:j], j + 1
    raise ValueError(s)

GREEK = ['alpha','beta','gamma','delta','varepsilon','epsilon','theta','lambda','kappa','sigma','rho',
         'phi','varphi','pi','tau','Omega','ell','mu','nu']

def conv(s):
    out = ''; i = 0
    while i < len(s):
        if s.startswith(r'\frac', i) or s.startswith(r'\tfrac', i) or s.startswith(r'\dfrac', i):
            i = s.index('{', i)
            a, i = grp(s, i); b, i = grp(s, i)
            out += ' ((%s)/(%s)) ' % (conv(a), conv(b))
        elif s.startswith(r'\sqrt', i):
            i += 5; k = None
            if s[i] == '[':
                j = s.index(']', i); k = s[i+1:j]; i = j + 1
            a, i = grp(s, i)
            out += ' ((%s)**(1/(%s))) ' % (conv(a), k or '2')
        elif s.startswith(r'\bar', i):
            i += 4
            while s[i] == ' ': i += 1
            if s[i] == '{': a, i = grp(s, i)
            else: a, i = s[i], i + 1
            a = a.replace(r'\imath', 'i').lstrip('\\')
            out += ' %s_bar ' % a
        elif s[i] == '\\':
            m = re.match(r'\\([A-Za-z]+)', s[i:])
            w = m.group(1); i += len(m.group(0))
            if w in GREEK:
                w = {'varphi': 'phi', 'lambda': 'lam', 'varepsilon': 'eps'}.get(w, w)
                out += ' %s' % w
                if i < len(s) and s[i] == '_':
                    out += '_'
                    i += 1
                    if s[i] == '{': a, i = grp(s, i)
                    else: a, i = s[i], i + 1
                    out += a.replace('\\', '')
                out += ' '
            elif w in ('left', 'right', 'big', 'Big', 'Bigg', 'quad', 'cdot', 'times'):
                out += ' * ' if w in ('cdot', 'times') else ' '
            else:
                raise ValueError('commande ' + w)
        elif s[i] == '^':
            i += 1
            if s[i] == '{': a, i = grp(s, i)
            else: a, i = s[i], i + 1
            out += '**(%s)' % conv(a)
        elif s[i] == '_':
            i += 1
            if s[i] == '{': a, i = grp(s, i)
            else: a, i = s[i], i + 1
            out = out.rstrip() + '_' + a.replace('\\', '')
        elif s[i] in '{}':
            out += '(' if s[i] == '{' else ')'; i += 1
        else:
            out += s[i]; i += 1
    return out

def _split(tok, ann=None):
    # ne découpe que les suites de lettres latines simples (ex. Wn -> W*n)
    return re.fullmatch(r'[A-Za-z]{2,}', tok) is not None and tok not in GREEK + ['lam','eps','phi','sqrt']

T = standard_transformations + (split_symbols_custom(_split), implicit_multiplication, convert_xor, rationalize)

def tex(s):
    s = s.replace('{,}', '.')
    for a in [r'\,', r'\;', r'\!', r'\ ']:
        s = s.replace(a, ' ')
    py = conv(s)
    loc = {k: sp.Symbol(k) for k in re.findall(r'[A-Za-z_][A-Za-z_0-9]*', py) if not _split(k, None)}
    for k in ('pi', 'E', 'I', 'S', 'N', 'Q', 'e', 'beta', 'gamma', 'lambda'):
        loc[k] = sp.Symbol(k)
    return parse_expr(py, local_dict=loc, transformations=T, evaluate=True)

def args(s, start, n):
    out=[]; i=start
    for _ in range(n):
        while s[i]!='{': i+=1
        d=0; j=i
        while True:
            if s[j]=='{': d+=1
            elif s[j]=='}':
                d-=1
                if d==0: break
            j+=1
        out.append(s[i+1:j]); i=j+1
    return out
def lire(f):
    s=open(f).read()
    eq=args(s, s.index('\\Equations'), 7)
    pre=args(s, s.index('\\Preliminaire'), 1)[0]
    ch=args(s, s.index('\\Chocs'), 2)
    return eq, pre, ch

D = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'exercices') + '/'

P_ = tex

def eq(t):
    l, r = t.split('=', 1)
    return P_(l), P_(r)

def num(t):
    t = re.sub(r'\(.*?\)', '', t)
    return sp.nsimplify(P_(t))

def S(name):
    return sp.Symbol(name)

y, n, Pp, W, R = (S(x) for x in ('y', 'n', 'P', 'W', 'R'))

def pos(sols):
    out = []
    for s in sols:
        try:
            v = complex(sp.N(s, 30))
        except TypeError:
            continue
        if abs(v.imag) < 1e-12 and v.real > 1e-12:
            out.append(sp.nsimplify(s) if s.is_number else s)
    return out

def verifie(f):
    (IS, LM, FP, PD, SD, vals, notes), pre, ch = lire(f)
    # valeurs
    sub = {}
    for it in re.split(r',\\ |,\\quad ', vals):
        if r'\in' in it:
            sym = P_(it.split(r'\in')[0]); sub[sym] = sp.Rational(1, 2); continue
        l, r = it.split('=', 1)
        sub[P_(l)] = num(r)
    ei = {}
    for it in re.split(r',\\ ', pre):
        l, r = it.split('=', 1)
        ei[str(P_(l)).split('_')[0]] = num(r)
    # définitions (\quad m = ...)
    defs = {}
    if r'\quad' in PD:
        PD, d = PD.split(r'\quad')
        PD = PD.rstrip().rstrip(',')
        l, r = eq(d); defs[l] = r
    for t in re.findall(r'\$(m=[^$]*)\$', notes):
        l, r = eq(t); defs[l] = r
    def E(t):
        l, r = eq(t)
        return (l - r).subs(defs).subs(defs).subs(sub)
    fIS, fLM, fFP, fPD = E(IS), E(LM), E(FP), E(PD)
    l, r = eq(SD); assert l == W, SD
    sd = r.subs(defs).subs(sub)
    libres = (fIS + fLM + fFP + fPD + sd).free_symbols - {y, n, Pp, W, R}
    if libres:
        return 'symboles sans valeur : %s' % libres
    # 1. n(y) par FP
    ns = pos(sp.solve(fFP, n))
    if len(ns) != 1:
        ns = [s for s in sp.solve(fFP, n) if s.subs(y, ei['y']).is_positive]
    nofy = ns[0]
    # 2. y^s : PD avec W = SD, n = n(y)
    e = sp.simplify(fPD.subs(W, sd).subs(n, nofy))
    ys = pos(sp.solve(e, y))
    if any(s.has(Pp) for s in ys):
        return 'y^s_LT dépend de P : %s' % ys
    if len(ys) != 1 or ys[0] != ei['y']:
        return 'y^s = %s, imprimé y0 = %s' % (ys, ei['y'])
    y0 = ys[0]
    # 3. y^d : IS et LM, R éliminé (W = SD à LT, n = n(y))
    Rs = sp.solve(fLM.subs(W, sd).subs(n, nofy), R)
    Rs = [r_ for r_ in Rs if r_.subs({y: y0, Pp: ei['P']}).is_positive] or Rs
    ed = fIS.subs(W, sd).subs(n, nofy).subs(R, Rs[0])
    Ps = pos(sp.solve(sp.simplify(ed.subs(y, y0)), Pp))
    # on écarte les racines qui donnent R <= 0 (comme le ferait l'étudiant)
    def Rok(p):
        rr = pos(sp.solve(fLM.subs(W, sd).subs(n, nofy).subs({y: y0, Pp: p}), R))
        return len(rr) == 1
    Ps = [p for p in Ps if Rok(p)]
    if len(Ps) != 1 or Ps[0] != ei['P']:
        return 'P solutions %s, imprimé P0 = %s' % (Ps, ei['P'])
    P0 = Ps[0]
    W0 = sp.nsimplify(sd.subs({Pp: P0, n: nofy.subs(y, y0), y: y0}))
    n0 = sp.nsimplify(nofy.subs(y, y0))
    R0 = pos(sp.solve(fLM.subs({y: y0, Pp: P0, W: W0, n: n0}), R))
    if W0 != ei['W'] or n0 != ei['n'] or len(R0) != 1 or R0[0] != ei['R']:
        return 'W0=%s n0=%s R0=%s vs imprimé %s' % (W0, n0, R0, ei)
    res = sp.simplify(fIS.subs({y: y0, Pp: P0, W: W0, n: n0, R: R0[0]}))
    if res != 0:
        return 'IS non vérifiée (résidu %s)' % res
    return None

nb = 0
fs = sorted(glob.glob(D + 'p*_*.tex'))
for f in fs:
    try:
        r = verifie(f)
    except Exception as err:
        r = 'ERREUR %s: %s' % (type(err).__name__, str(err)[:150])
    if r:
        nb += 1
        print(f.split('/')[-1], r)
print('%d / %d exercices avec un problème' % (nb, len(fs)))
