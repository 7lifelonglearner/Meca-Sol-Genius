"""Compile les fiches de révision : chN.txt + figures.py -> fiches.json (lu par l'appli et par la mise en page PDF).
Une ligne par élément, les champs séparés par « :: », les formules entre $…$ (ou $$…$$ en grand) :
  # titre court          idee: phrase           fig: nom :: légende        def: terme :: définition
  for: nom :: formule :: sens des lettres, conditions        tab: a | b | c (première ligne = en-têtes)
  pas: étape             ex: énoncé             ex+: suite du calcul       piege: …       q: question :: réponse"""
import html, json, os, re, sys
ICI = os.path.dirname(os.path.abspath(__file__)) + '/'; sys.path.insert(0, ICI)
import figures
QQ = '\\qquad'  # plusieurs formules sur une ligne : elles passent à la ligne sur un petit écran
tex = lambda t: html.escape(t.strip('$').replace('°', '^\\circ'), False)
def md(s):
    K = []
    def g(m): t = m.group(0); d = t.startswith('$$'); K.append(f'<span class="tex{" d" if d else ""}">{tex(t)}</span>'); return f'\x00{len(K) - 1}\x00'
    s = html.escape(re.sub(r'\$\$.*?\$\$|\$.*?\$', g, s.strip()), False)
    s = re.sub(r'(?<=[\x00\d]) (?=(?:kN|N|MPa|GPa|kPa|Pa|mm|cm|m|km|t|kg|g|s|h|ans|jours|°|%)(?![\w]))| (?=[:;?!»%])|(?<=«) ', '\u00a0', s)
    s = re.sub('\x00(\\d+)\x00([.,;)…]+)', lambda m: f'<span class="nw">{m.group(0)}</span>' if len(K[int(m.group(1))]) < 48 else m.group(0), s)
    return re.sub('\x00(\\d+)\x00', lambda m: K[int(m.group(1))], re.sub(r'\*\*(.+?)\*\*', r'<strong>\1</strong>', s))
def lire(n):
    F = {'n': n, 't': '', 'idee': [], 'fig': [], 'def': [], 'for': [], 'tab': [], 'pas': [], 'ex': [], 'piege': [], 'q': []}
    for k, l in enumerate(open(f'{ICI}ch{n}.txt', encoding='utf8'), 1):
        l = l.rstrip('\n')
        if not l.strip() or l.startswith('//'): continue
        if l.startswith('# '): F['t'] = l[2:].strip(); continue
        m = re.match(r'(\w+\+?):\s?(.*)', l); assert m and m.group(1).rstrip('+') in F, f'ch{n}.txt ligne {k} : {l[:60]}'
        c, v = m.groups(); v = [x.strip() for x in v.split(' :: ')]
        if c == 'ex+': F['ex'][-1].append(v[0]); continue
        if c == 'tab':
            if v[0].startswith('='): F['tab'].append({'t': v[0][1:].strip(), 'r': []})
            else: F['tab'][-1]['r'].append([x.strip() for x in v[0].split(' | ')])
            continue
        want = {'def': 2, 'for': 3, 'q': 2, 'fig': 2}.get(c, 1); assert len(v) == want or (c == 'for' and len(v) == 2), f'ch{n}.txt ligne {k} : {len(v)} champs'
        F[c].append(v if want > 1 or c == 'ex' else v[0])
    return F
def rendu(F):
    n = F['n']; H = f'<article class="fch" data-n="{n}">'
    figs = ''.join(f'<figure class="fch-fig">{getattr(figures, k)().svg()}<figcaption>{md(c)}</figcaption></figure>' for k, c in F['fig'])
    H += f'<section class="fch-i{" deux" if len(F["fig"]) > 1 else ""}"><div><h2>L\'idée</h2>{"".join(f"<p>{md(x)}</p>" for x in F["idee"])}</div>{figs}</section>'
    H += '<section class="fch-d"><h2>Les définitions</h2><dl>' + ''.join(f'<div class="fch-l" data-k="Définition"><dt>{md(t)}</dt><dd><p>{md(d)}</p></dd></div>' for t, d in F['def']) + '</dl></section>'
    if F['for']: H += '<section class="fch-f"><h2>Les formules</h2><dl>' + ''.join(f'<div class="fch-l" data-k="Formule"><dt>{md(x[0])}</dt><dd><div class="fch-x">{"".join(f"<span class={chr(34)}tex d{chr(34)}>{tex(p.strip())}</span>" for p in x[1].split(QQ))}</div>{f"<small>{md(x[2])}</small>" if len(x) > 2 and x[2] else ""}</dd></div>' for x in F['for']) + '</dl></section>'
    for t in F['tab']:
        H += f'<section class="fch-t"><h2>{md(t["t"])}</h2><div class="tbl"><table><thead><tr>{"".join(f"<th>{md(c)}</th>" for c in t["r"][0])}</tr></thead><tbody>{"".join("<tr>" + "".join(f"<td>{md(c)}</td>" for c in r) + "</tr>" for r in t["r"][1:])}</tbody></table></div></section>'
    H += '<div class="fch-2">' + f'<section class="fch-p"><h2>Comment faire</h2><ol>{"".join(f"<li>{md(x)}</li>" for x in F["pas"])}</ol></section>'
    H += f'<section class="fch-w"><h2>Les pièges</h2><ul>{"".join(f"<li>{md(x)}</li>" for x in F["piege"])}</ul></section></div>'
    if F['ex']: H += '<section class="fch-e"><h2>Exemple</h2>' + ''.join(f'<div>{"".join(f"<p>{md(x)}</p>" for x in e)}</div>' for e in F['ex']) + '</section>'
    H += '<section class="fch-q"><h2>Vérifie-toi</h2><ol>' + ''.join(f'<li><details><summary><span>{md(q)}</span></summary><p>{md(a)}</p></details></li>' for q, a in F['q']) + '</ol></section>'
    return H + '</article>'
def tout():
    N = sorted(int(m.group(1)) for f in os.listdir(ICI) if (m := re.match(r'ch(\d+)\.txt$', f))); R = {}
    for n in N:
        F = lire(n); h = rendu(F); R[n] = {'t': F['t'], 'd': len(F['def']), 'f': len(F['for']), 'q': len(F['q']), 'html': h}
    return R
if __name__ == '__main__':
    R = tout(); json.dump(R, open(ICI + 'fiches.json', 'w', encoding='utf8'), ensure_ascii=False, separators=(',', ':'))
    print(len(R), 'fiches,', sum(r['d'] for r in R.values()), 'définitions,', sum(r['f'] for r in R.values()), 'formules,', sum(r['q'] for r in R.values()), 'questions')
