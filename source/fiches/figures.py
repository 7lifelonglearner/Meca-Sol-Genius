"""Les dessins des fiches de mécanique des sols, tracés à partir des formules et des valeurs du cours."""
import math
from dessin import D
def trois_roles():
    y = 86; d = D(360, 172, 'Trois rôles du sol : fondation, remblai, fouille soutenue').rect(4, y, 100, 56, '0', 0, 'b').line(4, y, 104, y, 'k', 1.8)
    d.poly([(24, y + 22), (84, y + 22), (84, y + 13), (62, y + 13), (62, 26), (46, 26), (46, y + 13), (24, y + 13)], 'k', 1.8, 'c', True).arrow(54, 34, 54, 62, 'a', 2, 8)
    d.rect(130, y, 100, 56, '0', 0, 'b').poly([(134, y), (158, 48), (202, 48), (226, y)], 'a', 2, 'b', True).line(130, y, 230, y, 'k', 1.8).line(146, 67, 214, 67, 'a', 1, '4 3')
    d.poly([(256, y - 24), (300, y - 24), (300, y + 56), (256, y + 56)], '0', 0, 'b', True).rect(300, y + 28, 56, 28, '0', 0, 'b').line(256, y - 24, 300, y - 24, 'k', 1.8).line(302, y - 30, 302, y + 50, 'k', 4).line(304, y + 28, 356, y + 28, 'k', 1.8)
    for t in (0, 16, 32): d.arrow(280 - t * .7, y - 8 + t, 298, y - 8 + t, 'a', 1.6, 6)
    for x, t in ((54, 'Support'), (180, 'Matériau'), (306, 'À soutenir')): d.text(x, 162, t, b=1)
    return d
def phases():
    d = D(360, 192, 'Diagramme des trois phases : air, eau, grains, avec poids et volumes'); x, w = 134, 92; y = [22, 58, 104, 180]
    for i, (f, t, W, V) in enumerate((('p', 'air', '*W_a* = 0', '*V_a*'), ('e', 'eau', '*W_w*', '*V_w*'), ('b', 'grains', '*W_s*', '*V_s*'))):
        d.rect(x, y[i], w, y[i + 1] - y[i], 'k', 1.8, f); m = (y[i] + y[i + 1]) / 2 + 4; d.text(x + w / 2, m, t, b=1).text(x - 10, m, W, 'e').text(x + w + 10, m, V, 's')
    d.arrow(268, y[0], 268, y[2], 'm', 1.1, 6, True).text(275, (y[0] + y[2]) / 2 + 4, '*V_v*, les vides', 's', 'm').arrow(66, y[0], 66, y[3], 'm', 1.1, 6, True).text(58, 104, '*W*', 'e', 'm')
    return d.text(124, 14, 'poids', 'e', 'm', 12).text(236, 14, 'volumes', 's', 'm', 12)
def casagrande():
    d = D(360, 204, 'Abaque de Casagrande avec la ligne A'); X = lambda w: 40 + w * 2.95; Y = lambda i: 182 - i * 2.7; A = lambda w: .73 * (w - 20)
    d.poly([(X(20 + 7 / .73), Y(7)), (X(20), Y(7)), (X(20), Y(60)), (X(100), Y(60)), (X(100), Y(A(100)))], '0', 0, 'b', True)
    d.arrow(40, 182, 352, 182, 'k', 1.5).arrow(40, 182, 40, 8, 'k', 1.5).poly([(X(20), Y(7)), (X(20 + 7 / .73), Y(7)), (X(100), Y(A(100)))], 'a', 2.4).line(X(50), 182, X(50), Y(60), 'm', 1.1, '5 4')
    for w in (20, 40, 60, 80, 100): d.line(X(w), 180, X(w), 185, 'k', 1.2).text(X(w), 198, str(w), c='m', z=11.5)
    for i in (20, 40, 60): d.line(38, Y(i), 42, Y(i), 'k', 1.2).text(34, Y(i) + 4, str(i), 'e', 'm', 11.5)
    d.text(X(36), Y(32), 'Ap', z=16, b=1).text(X(66), Y(48), 'At', z=16, b=1).text(X(41), Y(5), 'Lp', z=16, b=1).text(X(76), Y(16), 'Lt', z=16, b=1).text(X(84), Y(52), 'ligne A', 'e', 'a', 12.5)
    return d.text(348, 172, '*w_L* (%)', 'e', 'k', 12.5).text(48, 18, '*I_P* (%)', 's', 'k', 12.5)
PROC = [(7, 18.2), (9, 19.0), (10.8, 19.45), (12.3, 19.5), (13.4, 19.3), (14.4, 18.9), (15.6, 18.2)]
def proctor():
    d = D(360, 226, 'Courbe Proctor modifié, optimum, courbe de saturation et seuil de 95 %'); X = lambda w: 48 + (w - 6) * 26.5; Y = lambda g: 192 - (g - 17.8) * 54; G = 26.5 / 9.81; sat = lambda w: G * 9.81 / (1 + w / 100 * G)
    S = [(X(w / 10), Y(sat(w / 10))) for w in range(114, 171, 4)]; d.arrow(48, 192, 350, 192, 'k', 1.5).arrow(48, 192, 48, 10, 'k', 1.5)
    # courbe lissée par les points du cours (Catmull-Rom)
    P = [(X(a), Y(b)) for a, b in PROC]; Q = [P[0]] + P + [P[-1]]; c = f'M{P[0][0]:.1f} {P[0][1]:.1f}'
    for i in range(1, len(Q) - 2): a, b, e, f = Q[i - 1], Q[i], Q[i + 1], Q[i + 2]; c += f' C{b[0] + (e[0] - a[0]) / 6:.1f} {b[1] + (e[1] - a[1]) / 6:.1f} {e[0] - (f[0] - b[0]) / 6:.1f} {e[1] - (f[1] - b[1]) / 6:.1f} {e[0]:.1f} {e[1]:.1f}'
    y95 = Y(.95 * 19.52); d.line(48, y95, X(15.2), y95, 'm', 1.1, '5 4').text(52, y95 + 14, '95 %', 's', 'm', 12); d.poly(S, 'w', 1.8, dash='6 4').path(c, 'a', 2.6)
    for x, y in P: d.dot(x, y, 3)
    xo, yo = X(11.7), Y(19.53); d.line(xo, yo, xo, 192, 'a', 1, '3 4').line(48, yo, xo, yo, 'a', 1, '3 4').dot(xo, yo, 4.4, 'a').text(xo, 207, '*w_{opt}*', c='a', b=1).text(44, yo + 4, '*γ_{dmax}*', 'e', 'a', 11.5, 1)
    d.text(X(12.4), Y(20.75), 'saturation, *S_r* = 1', 's', 'w', 12.5).text(X(9.7), Y(18.05), 'versant sec', 'm', 'k', 12).text(X(13.6), Y(18.05), 'versant humide', 'm', 'k', 12)
    return d.text(350, 207, '*w* (%)', 'e', z=12.5).text(56, 20, '*γ_d*', 's', z=13.5, b=1)
def charge():
    d = D(360, 206, 'Deux piézomètres sur un tube de sol : charge hydraulique H = z + u sur gamma w'); ref = 188; a, b = (100, 140), (264, 112); L = math.hypot(b[0] - a[0], b[1] - a[1]); u = ((b[0] - a[0]) / L, (b[1] - a[1]) / L); n = (-u[1], u[0]); r = 17
    p = lambda s, t: (a[0] + u[0] * s + n[0] * t, a[1] + u[1] * s + n[1] * t); d.poly([p(-26, -r), p(L + 24, -r), p(L + 24, r), p(-26, r)], 'k', 1.8, 'b', True)
    for (x, y), h, N, k in ((a, 36, 'A', -1), (b, 72, 'B', 1)):
        d.rect(x - 5, h, 10, y - h, '0', 0, 'e').line(x - 5, 16, x - 5, y - 12, 'k', 1.5).line(x + 5, 16, x + 5, y - 12, 'k', 1.5).line(x - 5, h, x + 5, h, 'w', 2.2).dot(x, y, 3.6)
        q = x + k * 38; d.arrow(q, ref, q, y, 'm', 1.1, 6, True).text(q + k * 6, (ref + y) / 2 + 4, f'*z_{N}*', 's' if k > 0 else 'e', 'm').arrow(q, y, q, h, 'w', 1.2, 6, True).text(q + k * 6, (h + y) / 2 + 4, f'*u_{N}*/*γ_w*', 's' if k > 0 else 'e', 'w'); d.text(x + 9, y + 5, N, 's', b=1)
    d.line(a[0] + 5, 36, 210, 36, 'a', 1.1, '4 3').line(174, 72, b[0] - 5, 72, 'a', 1.1, '4 3').arrow(188, 36, 188, 72, 'a', 1.6, 7, True).text(195, 58, 'Δ*H*', 's', 'a', b=1)
    m = p(L / 2 - 20, 0); e = p(L / 2 + 22, 0); d.arrow(*m, *e, 'a', 2.2, 9); return d.line(10, ref, 350, ref, 'k', 1.4).text(180, ref + 14, 'plan de référence, *z* = 0', c='m', z=12)
def palplanche():
    d = D(360, 200, 'Rideau de palplanches : lignes de courant contournant la pointe, gradient de sortie sur AB'); xs, g, k = 176, 92, 9.2; bot = g + 10.4 * k; tip = g + 5 * k
    d.rect(8, g - 8 * k, xs - 10, 8 * k, '0', 0, 'e').rect(8, g, 344, bot - g, '0', 0, 'b').line(8, g - 8 * k, xs - 2, g - 8 * k, 'w', 2).line(8, g, 352, g, 'k', 1.8).hach(8, bot, 344, 6)
    for q in (54, 66, 82): w = math.sqrt(q * q - (5 * k) ** 2) * 1.25; d.path(f'M{xs - w:.1f} {g + 2} A{w:.1f} {q} 0 0 0 {xs + w:.1f} {g + 8}', 'w', 1.5).tip(xs + w, g + 1, -math.pi / 2, 'w', 7)
    d.line(xs, g - 9 * k, xs, tip, 'k', 5).line(xs + 4, tip, xs + 4, g, 'a', 2.6).dot(xs + 4, tip, 4, 'a').dot(xs + 4, g, 4, 'a').text(xs - 9, tip + 3, 'A', 'e', 'a', b=1).text(xs + 13, g - 6, 'B', 's', 'a', b=1)
    d.arrow(322, g, 322, tip, 'm', 1.1, 6, True).text(316, (g + tip) / 2 + 4, '5 m', 'e', 'm', 12).line(xs + 9, tip, 328, tip, 'm', .9, '2 3').arrow(24, g - 8 * k, 24, g, 'w', 1.2, 6, True).text(31, g - 4 * k + 4, '8 m', 's', 'w')
    return d.text(264, g - 9, '*H* = 0', c='w', z=12.5).text(108, g - 8 * k + 18, '*H* = 8 m', c='w', z=12.5)
def profils():
    d = D(360, 216, 'Profils de contrainte totale, pression interstitielle et contrainte effective'); gd, gs = 26.5 / 1.75, 34 / 1.75; X = lambda s: 118 + s * 1.2; Y = lambda z: 26 + z * 16.4; s4, s10 = 4 * gd, 4 * gd + 6 * gs
    d.rect(10, Y(0), 84, 4 * 16.4, 'k', 1.4, 'p').rect(10, Y(4), 84, 6 * 16.4, 'k', 1.4, 'e').line(6, Y(4), 98, Y(4), 'w', 2).text(52, Y(1.7), 'sable sec', z=12).text(52, Y(2.7), '4 m', c='m', z=12).text(52, Y(6.8), 'sable saturé', z=12).text(52, Y(7.8), '6 m', c='m', z=12)
    d.arrow(118, Y(0), 356, Y(0), 'k', 1.4).text(356, Y(0) - 8, 'kPa', 'e', 'm', 11.5).line(118, Y(0), 118, Y(10) + 4, 'k', 1.4).line(118, Y(4), X(s4), Y(4), 'm', .9, '3 3').line(118, Y(10), X(s10), Y(10), 'm', .9, '3 3')
    d.poly([(118, Y(4)), (X(60), Y(10))], 'w', 2.2).poly([(118, Y(0)), (X(s4), Y(4)), (X(s10), Y(10))], 'k', 2.2).poly([(118, Y(0)), (X(s4), Y(4)), (X(s10 - 60), Y(10))], 'a', 2.6)
    d.dot(X(s4), Y(4), 3.4).text(X(s4) + 8, Y(4) - 4, '61', 's', z=12)
    for v, c, n in ((60, 'w', '*u*'), (s10 - 60, 'a', '*σ*′'), (s10, 'k', '*σ*')): d.dot(X(v), Y(10), 3.4, c).text(X(v), Y(10) + 17, f'{n} = {v:.0f}', c=c, z=12.5, b=1)
    return d
def mohr_sol():
    d = D(360, 200, 'Cercle de Mohr pour sigma 1 = 52 et sigma 3 = 12 kPa, facette à 35 degrés'); f, y0 = 4.0, 116; X = lambda s: 46 + s * f; c, r = X(32), 20 * f; t = math.radians(70); M = (c + r * math.cos(t), y0 - r * math.sin(t))
    d.arrow(20, y0, 330, y0, 'k', 1.5).arrow(46, 196, 46, 12, 'k', 1.5).text(332, y0 - 8, '*σ*', 'e', b=1).text(54, 20, '*τ*', 's', b=1).circ(c, y0, r, 'a', 2.2).line(c, y0, *M, 'k', 1.6).line(X(12), y0, *M, 'm', 1.2, '4 3').line(*M, M[0], y0, 'm', 1, '3 4').line(*M, 46, M[1], 'm', 1, '3 4')
    d.arc(c, y0, 22, 0, 70, 'a', 1.6).text(c + 31, y0 - 10, '70°', 's', 'a', 12).arc(X(12), y0, 34, 0, 35, 'm', 1.2).text(X(12) + 38, y0 - 8, '35°', 's', 'm', 12)
    return d.dot(*M, 4, 'a').text(M[0] + 8, M[1] - 6, '(38,8 ; 18,8)', 's', 'a', b=1).dot(X(12), y0, 3.4).text(X(12) - 4, y0 + 17, '*σ*₃ = 12', 'm', z=12.5).dot(X(52), y0, 3.4).text(X(52) + 5, y0 + 17, '*σ*₁ = 52', 's', z=12.5).dot(c, y0, 3).text(c, y0 + 17, '32', c='m', z=12)
def oedometre():
    d = D(360, 214, 'Courbe œdométrique e en fonction de log sigma prime'); d.arrow(40, 186, 350, 186, 'k', 1.5).arrow(40, 186, 40, 10, 'k', 1.5).text(48, 20, '*e*', 's', b=1).text(350, 204, 'log *σ*′', 'e', b=1)
    xp = 176; d.path(f'M56 44 L140 56 C162 60 172 64 186 78 L292 172', 'a', 2.6).path('M262 145 C230 138 196 133 158 130 C200 138 236 144 262 145', 'm', 1.6)
    d.line(56, 44, 222, 67.7, 'm', 1, '5 4').line(292, 172, 158, 53.2, 'm', 1, '5 4'); xi = 168.6; yi = 60; d.dot(xi + 1, yi + 1, 3.6).line(xi + 1, yi + 1, xi + 1, 186, 'k', 1.1, '3 4').text(xi + 1, 202, '*σ*′_p', b=1)
    d.text(92, 38, 'pente *C_s*', 's', 'a', 12.5).text(250, 122, 'pente *C_c*', 's', 'a', 12.5).text(262, 138, 'courbe vierge', 's', 'm', 12); return d.text(104, 178, 'peu de tassement', z=12, c='m').text(152, 122, 'décharge', 'e', 'm', 12)
def isochrones():
    d = D(360, 208, 'Isochrones de la surpression interstitielle dans une couche drainée par ses deux faces'); x0, w, y0, h = 92, 200, 34, 128
    d.rect(x0, y0, w, h, 'k', 1.4, 'p'); hu = lambda Z, T: 4 / math.pi * sum(math.sin((2 * n + 1) * math.pi * Z / 2) / (2 * n + 1) * math.exp(-(2 * n + 1) ** 2 * math.pi ** 2 * T / 4) for n in range(60))
    for y in (y0 - 14, y0 + h): d.rect(x0 - 40, y, w + 40, 14, 'k', 1.2, 'e')
    d.text(x0 + w + 8, y0 - 3, 'sable', 's', 'm', 12).text(x0 + w + 8, y0 + h + 11, 'sable', 's', 'm', 12).text(x0 - 10, y0 + h / 2 + 4, 'argile', 'e')
    for T, t in ((.05, '25 %'), (.197, '50 %'), (.848, '90 %')):
        P = [(x0 + w * min(1, max(0, hu(2 * i / 40, T))), y0 + h * i / 40) for i in range(41)]; d.poly(P, 'a', 2.2 if T == .197 else 1.6); m = P[20]; d.text(m[0] + (5 if T > .3 else -4), m[1] + 4, t, 's' if T > .3 else 'e', 'a', 11.5)
    d.arrow(x0 - 34, y0 + 40, x0 - 34, y0 + 4, 'w', 1.8, 7).arrow(x0 - 34, y0 + h - 40, x0 - 34, y0 + h - 4, 'w', 1.8, 7).text(x0 - 42, y0 + 28, 'eau', 'e', 'w', 12)
    return d.arrow(x0, y0 + h + 24, x0 + w, y0 + h + 24, 'm', 1.1, 6, True).text(x0 + w / 2, y0 + h + 39, 'Δ*u* de 0 à Δ*σ*', c='m', z=12.5).text(x0 + w / 2 + 14, 13, '*U* = degré de consolidation', c='m', z=12)
def coulomb():
    d = D(360, 206, 'Droite de Mohr-Coulomb et cercle de rupture tangent'); f, ox, y0 = 2.0, 46, 160; c, ph = 14, math.radians(28); s3 = 26; Kp = math.tan(math.pi / 4 + ph / 2) ** 2; s1 = s3 * Kp + 2 * c * math.sqrt(Kp); X = lambda s: ox + s * f; Y = lambda t: y0 - t * f; C = (s1 + s3) / 2; r = (s1 - s3) / 2; T = (C - r * math.sin(ph), r * math.cos(ph))
    d.arrow(16, y0, 346, y0, 'k', 1.5).arrow(ox, y0 + 8, ox, 10, 'k', 1.5).text(346, y0 - 8, '*σ*', 'e', b=1).text(ox + 8, 20, '*τ*', 's', b=1)
    d.path(f'M{X(s3):.1f} {y0} A{r * f:.1f} {r * f:.1f} 0 0 1 {X(s1):.1f} {y0}', 'k', 2, 'b').line(ox, Y(c), X(116), Y(c + 116 * math.tan(ph)), 'a', 2.6).line(X(C), y0, X(T[0]), Y(T[1]), 'k', 1.5).dot(X(T[0]), Y(T[1]), 4, 'a').dot(X(C), y0, 3)
    d.arrow(ox - 10, y0, ox - 10, Y(c), 'a', 1.2, 6, True).text(ox - 16, Y(c / 2) + 4, '*c*', 'e', 'a', b=1).line(ox, Y(c), ox + 62, Y(c), 'm', 1, '4 3').arc(ox, Y(c), 30, 0, 28, 'a', 1.5).text(ox + 35, Y(c) - 5, '*φ*', 's', 'a', b=1)
    d.arc(X(C), y0, 24, 0, 90 + 28, 'a', 1.5).text(X(C) + 20, y0 - 25, '90° + *φ*', 's', 'a', 12)
    return d.dot(X(s3), y0, 3.4).text(X(s3), y0 + 17, '*σ*₃').dot(X(s1), y0, 3.4).text(X(s1), y0 + 17, '*σ*₁').text(X(76), 26, '*τ* = *c* + *σ* tan *φ*', 'e', 'a', 13.5, 1).text(X(C), y0 + 40, 'la rupture est au point de tangence', c='m', z=12)
def cercles_cu():
    d = D(360, 178, 'Cercles de Mohr total et effectif d’un essai CU, décalés de la pression interstitielle'); f, ox, y0 = .80, 34, 132; X = lambda s: ox + s * f; ph = math.asin(150 / 390); pc = math.asin(150 / 550)
    h = lambda a, b, c, w, dash='', fill='': d.path(f'M{X(a):.1f} {y0} A{(b - a) / 2 * f:.1f} {(b - a) / 2 * f:.1f} 0 0 1 {X(b):.1f} {y0}', c, w, fill, dash)
    h(120, 270, 'a', 2.4, '', 'b'); h(200, 350, 'k', 1.8, '6 4'); d.arrow(16, y0, 352, y0, 'k', 1.5).arrow(ox, y0 + 6, ox, 10, 'k', 1.5).text(ox + 8, 20, '*τ*', 's', b=1).text(352, y0 - 8, '*σ*', 'e', b=1)
    d.line(ox, y0, X(285), y0 - 285 * f * math.tan(ph), 'a', 1.8).line(ox, y0, X(375), y0 - 375 * f * math.tan(pc), 'k', 1.3, '6 4').text(X(262), y0 - 285 * f * math.tan(ph) + 2, '*φ*′ = 22,6°', 'e', 'a', 12.5, 1).text(X(388), y0 - 375 * f * math.tan(pc) + 24, '15,8°', 'e', z=12)
    d.arrow(X(350), y0 + 28, X(270), y0 + 28, 'w', 1.8, 7).text(X(310), y0 + 43, '*u* = 80', c='w', b=1)
    for s, c in ((120, 'a'), (270, 'a'), (200, 'k'), (350, 'k')): d.dot(X(s), y0, 3, c).text(X(s), y0 + 16, str(s), c=c, z=12)
    return d.text(X(172), y0 - 11, 'effectif', c='a', z=12.5, b=1).text(X(312), y0 - 11, 'total', c='k', z=12.5, b=1)
