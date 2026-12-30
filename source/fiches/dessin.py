"""Petit crayon SVG pour les dessins des fiches. Les couleurs viennent de l'appli (--ink, --acc, --mut, --acc-bg)."""
import html, math, re
def _t(s):  # x_A, x_{max}, m^2 : indices et exposants ; *x* : italique
    out, i = '', 0
    for m in re.finditer(r'\*([^*]+)\*|([_^])(\{[^}]*\}|[^\s*])', s):
        out += html.escape(s[i:m.start()]); i = m.end()
        if m.group(1): out += f'<tspan font-style="italic">{_t(m.group(1))}</tspan>'
        else:
            v = html.escape(m.group(3).strip('{}')); d = 3.5 if m.group(2) == '_' else -5
            out += f'<tspan dy="{d}" font-size=".76em">{v}</tspan><tspan dy="{-d}">\u200b</tspan>'
    return out + html.escape(s[i:])
n = lambda v: f'{v:.1f}'.rstrip('0').rstrip('.')
class D:
    def __init__(s, w, h, alt): s.w, s.h, s.alt, s.o = w, h, alt, []
    def add(s, x): s.o.append(x); return s
    def line(s, x1, y1, x2, y2, c='k', w=1.6, dash=''): return s.add(f'<line class="s{c}" x1="{n(x1)}" y1="{n(y1)}" x2="{n(x2)}" y2="{n(y2)}" stroke-width="{w}"{f" stroke-dasharray={chr(34)}{dash}{chr(34)}" if dash else ""}/>')
    def poly(s, P, c='k', w=1.6, fill='', close=False, dash=''):
        return s.add(f'<path class="s{c}{" f"+fill if fill else ""}" d="M{" L".join(f"{n(x)} {n(y)}" for x, y in P)}{"Z" if close else ""}" stroke-width="{w}"{"" if fill else " fill=" + chr(34) + "none" + chr(34)}{f" stroke-dasharray={chr(34)}{dash}{chr(34)}" if dash else ""}/>')
    def path(s, d, c='k', w=1.6, fill='', dash=''): return s.add(f'<path class="s{c}{" f"+fill if fill else ""}" d="{d}" stroke-width="{w}"{"" if fill else " fill=" + chr(34) + "none" + chr(34)}{f" stroke-dasharray={chr(34)}{dash}{chr(34)}" if dash else ""}/>')
    def rect(s, x, y, w, h, c='k', sw=1.6, fill=''): return s.add(f'<rect class="s{c}{" f"+fill if fill else ""}" x="{n(x)}" y="{n(y)}" width="{n(w)}" height="{n(h)}" stroke-width="{sw}"{"" if fill else " fill=" + chr(34) + "none" + chr(34)}/>')
    def circ(s, x, y, r, c='k', w=1.6, fill='', dash=''): return s.add(f'<circle class="s{c}{" f"+fill if fill else ""}" cx="{n(x)}" cy="{n(y)}" r="{n(r)}" stroke-width="{w}"{"" if fill else " fill=" + chr(34) + "none" + chr(34)}{f" stroke-dasharray={chr(34)}{dash}{chr(34)}" if dash else ""}/>')
    def dot(s, x, y, r=3, c='k'): return s.add(f'<circle class="f{c}" cx="{n(x)}" cy="{n(y)}" r="{r}"/>')
    def text(s, x, y, t, a='m', c='k', z=13, b=0): return s.add(f'<text class="f{c}" x="{n(x)}" y="{n(y)}" font-size="{z}"{" font-weight=" + chr(34) + "650" + chr(34) if b else ""} text-anchor="{dict(m="middle", s="start", e="end")[a]}">{_t(t)}</text>')
    def tip(s, x, y, a, c='k', z=8):  # pointe en (x, y), direction a (rad)
        P = [(x, y)] + [(x - z * math.cos(a + d), y - z * math.sin(a + d)) for d in (.42, -.42)]
        return s.add(f'<path class="f{c}" d="M{" L".join(f"{n(p)} {n(q)}" for p, q in P)}Z"/>')
    def arrow(s, x1, y1, x2, y2, c='k', w=1.8, z=8, two=False, dash=''):
        a = math.atan2(y2 - y1, x2 - x1); k = z * .7
        s.line(x1 + (k * math.cos(a) if two else 0), y1 + (k * math.sin(a) if two else 0), x2 - k * math.cos(a), y2 - k * math.sin(a), c, w, dash)
        s.tip(x2, y2, a, c, z); return s.tip(x1, y1, a + math.pi, c, z) if two else s
    def arc(s, x, y, r, a1, a2, c='k', w=1.6, tip=False, dash='', z=8):  # angles en degrés, sens trigonométrique, y vers le haut
        p = lambda a: (x + r * math.cos(math.radians(a)), y - r * math.sin(math.radians(a))); A, B = p(a1), p(a2)
        s.path(f'M{n(A[0])} {n(A[1])} A{n(r)} {n(r)} 0 {int(abs(a2 - a1) > 180)} {int(a2 < a1)} {n(B[0])} {n(B[1])}', c, w, dash=dash)
        if tip: t = math.radians(a2 + (90 if a2 > a1 else -90)); s.tip(B[0], B[1], -t, c, z)
        return s
    def cote(s, x1, y1, x2, y2, t, d=0, c='m'):  # cote ; d : décalage du texte
        s.arrow(x1, y1, x2, y2, c, 1.1, 6, True)
        return s.text((x1 + x2) / 2, y1 - 5 + d, t, 'm', c, 12) if abs(y1 - y2) < 1 else s.text(x1 + (6 if d >= 0 else -6) + d, (y1 + y2) / 2 + 4, t, 's' if d >= 0 else 'e', c, 12)
    def rotule(s, x, y, c='k'): s.poly([(x, y), (x - 9, y + 15), (x + 9, y + 15)], c, 1.6, 'p', True); return s.hach(x - 14, y + 15, 28)
    def rouleau(s, x, y, c='k'):
        s.poly([(x, y), (x - 9, y + 12), (x + 9, y + 12)], c, 1.6, 'p', True); s.circ(x - 5, y + 15, 2.6, c, 1.2); s.circ(x + 5, y + 15, 2.6, c, 1.2); return s.hach(x - 14, y + 18.5, 28)
    def hach(s, x, y, L, k=5):  # sol : trait et hachures dessous
        s.line(x, y, x + L, y); m = int(L // 7)
        for i in range(m): s.line(x + 7 * i + 7, y, x + 7 * i + 2, y + k, 'k', 1)
        return s
    def encastre(s, x, y, h, gauche=True):
        s.line(x, y - h, x, y + h, 'k', 2.4); m = int(2 * h // 7)
        for i in range(m): s.line(x, y - h + 7 * i + 2, x + (-6 if gauche else 6), y - h + 7 * i + 7, 'k', 1)
        return s
    def charge(s, x1, x2, y, h=20, m=8, c='a', bout=None):  # charge répartie posée sur y ; bout : hauteur à droite si triangulaire
        h2 = h if bout is None else bout; s.line(x1, y - h, x2, y - h2, c, 1.4)
        for i in range(m + 1):
            x = x1 + (x2 - x1) * i / m; H = h + (h2 - h) * i / m
            if H > 7: s.arrow(x, y - H, x, y - 1, c, 1.2, 6)
        return s
    def svg(s): return f'<svg class="fd" viewBox="0 0 {n(s.w)} {n(s.h)}" role="img" aria-label="{html.escape(s.alt, True)}">{"".join(s.o)}</svg>'
