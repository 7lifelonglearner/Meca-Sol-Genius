/* Solveurs des labos de Mécanique des sols (sans DOM).
 * Chargé tel quel dans la page (avant app.js) et par test/labs-test.mjs.
 * Unités : kN/m³, kPa, m (sauf mention) ; w, n, Sr en valeurs décimales dans les calculs. */
var SolSolve = (function () {
  'use strict';
  const LN10 = Math.LN10;
  const log10 = (x) => Math.log(x) / LN10;

  // ================================================================ (a) phases
  // Paramètres : w, e, n, Sr, g (γ), gd (γd), gs (γs), gsat (γsat). Inconnues de base : gs, e, Sr.
  function phaseAll(gs, e, Sr, gw) {
    const w = (Sr * e * gw) / gs;
    return {
      gs, e, Sr, w,
      n: e / (1 + e),
      gd: gs / (1 + e),
      g: (gs + Sr * e * gw) / (1 + e),
      gsat: (gs + e * gw) / (1 + e),
      gp: (gs + e * gw) / (1 + e) - gw,
    };
  }
  const PH_KEYS = ['w', 'e', 'n', 'Sr', 'g', 'gd', 'gs', 'gsat'];
  // known : { clé: valeur } (exactement 3 clés de PH_KEYS) ; renvoie { ok, v, err }
  function phases(known, gw = 10) {
    const keys = Object.keys(known).filter((k) => PH_KEYS.includes(k) && isFinite(known[k]));
    if (keys.length !== 3) return { ok: false, err: 'Choisis exactement trois paramètres connus.' };
    for (const k of keys) {
      const v = known[k];
      if (['g', 'gd', 'gs', 'gsat', 'e'].includes(k) && !(v > 0)) return { ok: false, err: `${k} doit être strictement positif.` };
      if (['n', 'Sr'].includes(k) && !(v >= 0 && v <= 1)) return { ok: false, err: `${k} doit être compris entre 0 et 1.` };
      if (k === 'n' && v >= 1) return { ok: false, err: 'n doit être < 1.' };
      if (k === 'w' && !(v >= 0)) return { ok: false, err: 'w doit être positif.' };
    }
    // indépendance structurelle : rang du jacobien en deux points génériques (différences centrées)
    const jacAt = (p) => {
      const J = [[], [], []];
      for (let i = 0; i < 3; i++) {
        const h = Math.abs(p[i]) * 1e-5;
        const qa = p.slice(), qb = p.slice(); qa[i] += h; qb[i] -= h;
        const A = phaseAll(qa[0], qa[1], qa[2], gw), B = phaseAll(qb[0], qb[1], qb[2], gw), C = phaseAll(p[0], p[1], p[2], gw);
        keys.forEach((k, r) => { J[r][i] = ((A[k] - B[k]) / (2 * h)) / Math.max(1e-9, Math.abs(C[k])); });
      }
      return J;
    };
    const det3a = (M) => M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0]) + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]);
    const singular = (p) => { const J = jacAt(p); const nrm = J.reduce((a, r) => a * Math.max(1e-12, Math.hypot(...r)), 1); return Math.abs(det3a(J)) / nrm < 1e-7; };
    if (singular([26.5, 0.7, 0.6]) && singular([24, 1.3, 0.35])) return { ok: false, err: 'Ces trois paramètres ne sont pas indépendants (l\'un se déduit des deux autres) : choisis-en un autre.' };
    const scale = (k) => Math.max(1e-6, Math.abs(known[k]) || (k === 'Sr' || k === 'n' || k === 'w' ? 1 : 10));
    const res = (p) => { const a = phaseAll(p[0], p[1], p[2], gw); return keys.map((k) => (a[k] - known[k]) / scale(k)); };
    const jac = (p) => {
      const r0 = res(p), J = [];
      for (let i = 0; i < 3; i++) {
        const h = Math.max(1e-7, Math.abs(p[i]) * 1e-6);
        const q = p.slice(); q[i] += h;
        const r1 = res(q);
        J.push(r1.map((v, k) => (v - r0[k]) / h));
      }
      // J[i][k] = dr_k/dp_i -> transposer en J[k][i]
      return [0, 1, 2].map((k) => [J[0][k], J[1][k], J[2][k]]);
    };
    const det3 = (M) => M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0]) + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]);
    const solve3 = (M, b) => {
      const D = det3(M);
      if (!isFinite(D) || Math.abs(D) < 1e-300) return null;
      const out = [];
      for (let c = 0; c < 3; c++) { const N = M.map((r, i) => r.map((v, j) => (j === c ? b[i] : v))); out.push(det3(N) / D); }
      return out;
    };
    let best = null;
    const starts = [];
    for (const gs of [26.5, 20, 30]) for (const e of [0.3, 0.7, 1.5, 3]) for (const Sr of [0.2, 0.6, 1]) starts.push([gs, e, Sr]);
    for (const s0 of starts) {
      let p = s0.slice();
      if (keys.includes('gs')) p[0] = known.gs;
      if (keys.includes('e')) p[1] = known.e;
      if (keys.includes('Sr')) p[2] = known.Sr;
      let lam = 1e-6, r = res(p), f = r.reduce((a, v) => a + v * v, 0);
      for (let it = 0; it < 200 && f > 1e-26; it++) {
        const J = jac(p);
        const A = [0, 1, 2].map((i) => [0, 1, 2].map((j) => J.reduce((a, row) => a + row[i] * row[j], 0) + (i === j ? lam : 0)));
        const g = [0, 1, 2].map((i) => -J.reduce((a, row, k) => a + row[i] * r[k], 0));
        const d = solve3(A, g);
        if (!d) break;
        const q = [p[0] + d[0], p[1] + d[1], p[2] + d[2]];
        if (!(q[0] > 0) || !(q[1] > -0.99)) { lam *= 10; continue; }
        const rq = res(q), fq = rq.reduce((a, v) => a + v * v, 0);
        if (fq < f) { p = q; r = rq; f = fq; lam = Math.max(1e-12, lam / 10); } else lam *= 10;
        if (lam > 1e12) break;
      }
      if (!best || f < best.f) best = { p, f };
    }
    if (!best || best.f > 1e-16) {
      return { ok: false, err: 'Ces trois valeurs sont incompatibles entre elles (aucun sol ne les vérifie toutes).' };
    }
    // indépendance : déterminant du jacobien
    const J = jac(best.p);
    const D = Math.abs(det3(J));
    const norm = J.reduce((a, row) => a * Math.max(1e-12, Math.hypot(...row)), 1);
    if (D / norm < 1e-6) return { ok: false, err: 'Ces trois paramètres ne sont pas indépendants (l\'un se déduit des deux autres) : choisis-en un autre.' };
    const v = phaseAll(best.p[0], best.p[1], best.p[2], gw);
    const warn = [];
    if (v.e <= 0) return { ok: false, err: 'Résultat impossible : e ≤ 0.' };
    if (v.Sr > 1 + 1e-9) warn.push(`Sr = ${(v.Sr * 100).toFixed(1)} % > 100 % : données physiquement impossibles.`);
    if (v.Sr < -1e-9) warn.push('Sr < 0 : données physiquement impossibles.');
    if (v.gs < 20 || v.gs > 32) warn.push('γs inhabituel (valeurs courantes 25 à 28 kN/m³).');
    return { ok: true, v, warn };
  }

  // ================================================================ (b) granulométrie
  // points : [[D (mm), tamisat (%)]] ; interpolation linéaire en log D
  function granulo(points) {
    const P = points.filter((p) => p[0] > 0 && isFinite(p[1])).map((p) => [p[0], Math.max(0, Math.min(100, p[1]))]).sort((a, b) => a[0] - b[0]);
    const warn = [];
    for (let i = 1; i < P.length; i++) if (P[i][1] < P[i - 1][1] - 1e-9) { warn.push('Le tamisat doit croître avec le diamètre : vérifie les valeurs.'); break; }
    function Dx(p) {
      for (let i = 0; i < P.length - 1; i++) {
        const [d1, t1] = P[i], [d2, t2] = P[i + 1];
        if ((t1 <= p && p <= t2) && t2 > t1) return Math.pow(10, log10(d1) + ((p - t1) / (t2 - t1)) * (log10(d2) - log10(d1)));
      }
      return NaN;
    }
    function T(d) { // tamisat au diamètre d
      if (!P.length) return NaN;
      if (d <= P[0][0]) return d === P[0][0] ? P[0][1] : NaN;
      if (d >= P[P.length - 1][0]) return P[P.length - 1][1];
      for (let i = 0; i < P.length - 1; i++) {
        const [d1, t1] = P[i], [d2, t2] = P[i + 1];
        if (d1 <= d && d <= d2) return t1 + ((log10(d) - log10(d1)) / (log10(d2) - log10(d1))) * (t2 - t1);
      }
      return NaN;
    }
    const D10 = Dx(10), D30 = Dx(30), D60 = Dx(60);
    const Cu = D60 / D10, Cc = (D30 * D30) / (D10 * D60);
    const f80 = T(0.08), f2 = T(2), f75 = T(0.075), f475 = T(4.75);
    // LPC (seuils du cours, formulaire ch. 1 § 5.11)
    let lpc = '', lpcWhy = '';
    if (!isFinite(f80)) { lpc = 'indéterminé'; lpcWhy = 'Il faut un tamis à 80 µm (ou plus fin) pour connaître la proportion de fines.'; }
    else if (f80 > 50) { lpc = 'Sol fin'; lpcWhy = `${f80.toFixed(1)} % < 80 µm (> 50 %) : classement par les limites d'Atterberg (abaque de Casagrande).`; }
    else {
      const coarse = 100 - f80, gravel = isFinite(f2) ? 100 - f2 : NaN;
      const isG = gravel > coarse / 2;
      const L = isG ? 'G' : 'S', name = isG ? 'grave' : 'sable';
      const good = isG ? Cu > 4 && Cc > 1 && Cc < 3 : Cu > 6 && Cc > 1 && Cc < 3;
      const crit = isG ? 'C_u > 4 et 1 < C_c < 3' : 'C_u > 6 et 1 < C_c < 3';
      if (f80 < 5) { lpc = `${L}${good ? 'b' : 'm'} : ${name} ${good ? 'bien' : 'mal'} gradué${isG ? 'e' : ''}`; lpcWhy = `Sol grenu, ${f80.toFixed(1)} % de fines (< 5 %), ${isG ? 'plus' : 'moins'} de la moitié des éléments > 80 µm au-dessus de 2 mm ; critère ${crit}.`; }
      else if (f80 > 12) { lpc = `${L}L ou ${L}A : ${name} limoneu${isG ? 'se' : 'x'} ou argileu${isG ? 'se' : 'x'}`; lpcWhy = `${f80.toFixed(1)} % de fines (> 12 %) : L ou A selon la position de la fraction fine par rapport à la ligne A (limites d'Atterberg).`; }
      else { lpc = `${L}${good ? 'b' : 'm'}-${L}L ou ${L}${good ? 'b' : 'm'}-${L}A`; lpcWhy = `${f80.toFixed(1)} % de fines (entre 5 et 12 %) : double symbole ; critère de graduation ${crit}.`; }
    }
    let uscs = '';
    if (isFinite(f75) && f75 <= 50 && isFinite(f475)) {
      const isG = 100 - f475 > (100 - f75) / 2;
      const good = isG ? Cu >= 4 && Cc >= 1 && Cc <= 3 : Cu >= 6 && Cc >= 1 && Cc <= 3;
      const L = isG ? 'G' : 'S';
      uscs = f75 < 5 ? `${L}${good ? 'W' : 'P'}` : f75 > 12 ? `${L}M ou ${L}C` : `${L}${good ? 'W' : 'P'}-${L}M ou ${L}${good ? 'W' : 'P'}-${L}C`;
    } else if (isFinite(f75) && f75 > 50) uscs = 'sol fin (ML, CL, MH, CH… selon Atterberg)';
    const etal = isFinite(Cu) ? (Cu < 2 ? 'uniforme (serrée)' : 'étalée') : '';
    return { P, D10, D30, D60, Cu, Cc, f80, f2, f75, f475, lpc, lpcWhy, uscs, etal, warn, T, Dx };
  }

  // ================================================================ (c) Proctor
  // points : [[w (%), γd]] ; parabole des moindres carrés
  function proctor(points, gs = 26.5, gw = 10) {
    const P = points.filter((p) => isFinite(p[0]) && isFinite(p[1]));
    if (P.length < 3) return { ok: false, err: 'Il faut au moins trois points.' };
    // normal equations for y = a x^2 + b x + c
    let S = [0, 0, 0, 0, 0], T = [0, 0, 0];
    for (const [x, y] of P) { let xp = 1; for (let k = 0; k < 5; k++) { S[k] += xp; if (k < 3) T[k] += xp * y; xp *= x; } }
    const M = [[S[4], S[3], S[2]], [S[3], S[2], S[1]], [S[2], S[1], S[0]]], b = [T[2], T[1], T[0]];
    const det3 = (A) => A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1]) - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0]) + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0]);
    const D = det3(M);
    if (Math.abs(D) < 1e-12) return { ok: false, err: 'Points alignés ou confondus : ajustement impossible.' };
    const sol = [0, 1, 2].map((c) => det3(M.map((r, i) => r.map((v, j) => (j === c ? b[i] : v)))) / D);
    const [a, bb, c] = sol;
    if (!(a < 0)) return { ok: false, err: 'La parabole ajustée n\'a pas de maximum (a ≥ 0) : vérifie les points.', a, b: bb, c };
    const wopt = -bb / (2 * a), gdmax = c - (bb * bb) / (4 * a);
    const sat = (w, Sr = 1) => gs / (1 + (w / 100) * gs / (Sr * gw));
    const above = P.filter(([w, g]) => g > sat(w) + 1e-9);
    const SrOpt = (wopt / 100) * gs / (gs / gdmax - 1) / gw;
    return { ok: true, a, b: bb, c, wopt, gdmax, sat, above, Sropt: SrOpt, fit: (w) => a * w * w + bb * w + c };
  }

  // ================================================================ (d) perméabilité
  function permConst(V, t, L, A, h) { return (V * L) / (A * h * t); }            // unités cohérentes
  function permVar(a, A, L, t, h1, h2) { return ((a * L) / (A * t)) * Math.log(h1 / h2); }
  function strat(layers) { // [{H, k}]
    const Hs = layers.reduce((s, l) => s + l.H, 0);
    const kh = layers.reduce((s, l) => s + l.k * l.H, 0) / Hs;
    const kv = Hs / layers.reduce((s, l) => s + l.H / l.k, 0);
    return { H: Hs, kh, kv, keq: Math.sqrt(kh * kv), ratio: kh / kv };
  }

  // ================================================================ (e) profil de contraintes géostatiques
  // couches : [{ep, g (γ au-dessus de la nappe), gsat}] ; zw profondeur de la nappe (null = pas de nappe) ;
  // q : surcharge uniforme étendue ; hw : eau libre au-dessus du terrain (nappe en surface)
  function profil(couches, zw, q = 0, gw = 10, hw = 0) {
    const zs = new Set([0]);
    let z = 0;
    for (const c of couches) { z += c.ep; zs.add(+z.toFixed(9)); }
    const H = z;
    const nap = hw > 0 ? 0 : zw;
    if (nap !== null && nap !== undefined && nap > 0 && nap < H) zs.add(+nap.toFixed(9));
    const Z = [...zs].sort((a, b) => a - b);
    const gammaAt = (zz) => { // couche contenant (zz-, zz+)
      let top = 0;
      for (const c of couches) { if (zz < top + c.ep - 1e-12) return c; top += c.ep; }
      return couches[couches.length - 1];
    };
    const sigma = (zz) => {
      let s = q + hw * gw, top = 0;
      for (const c of couches) {
        const bot = top + c.ep;
        const a = top, b = Math.min(bot, zz);
        if (b > a) {
          const n = nap === null || nap === undefined ? Infinity : nap;
          const dry = Math.max(0, Math.min(b, n) - a), wet = Math.max(0, b - Math.max(a, n));
          s += c.g * dry + c.gsat * wet;
        }
        top = bot;
        if (zz <= bot) break;
      }
      return s;
    };
    const u = (zz) => (nap === null || nap === undefined ? 0 : Math.max(0, zz - nap) * gw + (hw > 0 ? hw * gw : 0));
    const pts = Z.map((zz) => ({ z: zz, s: sigma(zz), u: u(zz), sp: sigma(zz) - u(zz) }));
    return { H, pts, sigma, u, gammaAt };
  }

  // ================================================================ (f) contraintes sous charges (Boussinesq)
  function boussinesqPoint(Q, r, z) { return ((3 * Q) / (2 * Math.PI * z * z)) * Math.pow(1 / (1 + (r / z) * (r / z)), 2.5); }
  // facteur d'influence sous le coin d'un rectangle (Newmark / Steinbrenner), m = B/z, n = L/z
  function rectI(m, n) {
    if (m <= 0 || n <= 0) return 0;
    const m2 = m * m, n2 = n * n, V = m2 + n2 + 1;
    const a = ((2 * m * n * Math.sqrt(V)) / (V + m2 * n2)) * ((V + 1) / V);
    const b = Math.atan2(2 * m * n * Math.sqrt(V), V - m2 * n2); // ajoute π si V < m²n²
    return (a + b) / (4 * Math.PI);
  }
  // rectangle [x1,x2]×[y1,y2] chargé à q, point (x, y) en plan, profondeur z (méthode des coins, signes)
  function rectPoint(q, x1, x2, y1, y2, x, y, z) {
    const F = (a, b) => Math.sign(a) * Math.sign(b) * rectI(Math.abs(a) / z, Math.abs(b) / z);
    const dx1 = x1 - x, dx2 = x2 - x, dy1 = y1 - y, dy2 = y2 - y;
    return q * (F(dx2, dy2) - F(dx1, dy2) - F(dx2, dy1) + F(dx1, dy1));
  }
  function cercleAxe(q, R, z) { return q * (1 - Math.pow(1 / (1 + (R / z) * (R / z)), 1.5)); }
  function bande(q, B, x, z) {
    const b = B / 2;
    const a1 = Math.atan2(x + b, z), a2 = Math.atan2(x - b, z);
    const al = a1 - a2, de = (a1 + a2) / 2;
    return (q / Math.PI) * (al + Math.sin(al) * Math.cos(2 * de));
  }

  // ================================================================ (g) consolidation
  // tassement œdométrique d'une couche (Cc, Cs, σ'p) ; renvoie aussi le chemin e(σ')
  function tassement({ H, e0, Cc, Cs, sp, s0, ds }) {
    const sf = s0 + ds;
    let s, cas;
    const k = H / (1 + e0);
    if (s0 >= sp * (1 - 1e-12)) { cas = s0 > sp * (1 + 1e-9) ? 'sous-consolidé (σ\'v0 > σ\'p) : calcul fait comme NC à partir de σ\'v0' : 'NC'; s = k * Cc * log10(sf / s0); }
    else if (sf <= sp) { cas = 'SC, σ\'f ≤ σ\'p'; s = k * Cs * log10(sf / s0); }
    else { cas = 'SC, σ\'f > σ\'p'; s = k * (Cs * log10(sp / s0) + Cc * log10(sf / sp)); }
    const de = (s * (1 + e0)) / H;
    // courbe e(σ') passant par (s0, e0)
    const sAnchor = Math.max(s0, sp);
    const ep = s0 < sp ? e0 - Cs * log10(sp / s0) : e0;
    const eOf = (sig) => (sig <= sp ? ep + Cs * log10(sp / sig) : ep - Cc * log10(sig / sp));
    return { s, cas, sf, de, ef: e0 - de, eOf, ep, sAnchor };
  }
  function Umoy(Tv, nTerms = 200) {
    if (Tv <= 0) return 0;
    let s = 0;
    for (let m = 0; m < nTerms; m++) { const M = (Math.PI / 2) * (2 * m + 1); s += (2 / (M * M)) * Math.exp(-M * M * Tv); }
    return 1 - s;
  }
  function TvDeU(U) {
    if (U <= 0) return 0;
    if (U >= 1) return Infinity;
    let lo = 0, hi = 10;
    while (Umoy(hi) < U) hi *= 2;
    for (let i = 0; i < 200; i++) { const mid = (lo + hi) / 2; if (Umoy(mid) < U) lo = mid; else hi = mid; }
    return (lo + hi) / 2;
  }
  // surpression interstitielle relative u/u0 à Z = z/Hdr (isochrone)
  function uRel(Tv, Z, nTerms = 200) {
    if (Tv <= 0) return Z > 0 && Z < 2 ? 1 : 0;
    let s = 0;
    for (let m = 0; m < nTerms; m++) { const M = (Math.PI / 2) * (2 * m + 1); s += (2 / M) * Math.sin(M * Z) * Math.exp(-M * M * Tv); }
    return s;
  }

  // ================================================================ (h) Mohr-Coulomb
  // essais : [{s3, s1}] ; c0 utilisé si un seul essai ; droite de régression dans le plan (s, t) = ((σ1+σ3)/2, (σ1−σ3)/2)
  function mohrCoulomb(essais, c0 = 0) {
    const E = essais.filter((e) => isFinite(e.s3) && isFinite(e.s1)).map((e) => ({ s3: Math.min(e.s3, e.s1), s1: Math.max(e.s3, e.s1) }));
    if (!E.length) return { ok: false, err: 'Aucun essai.' };
    let phi, c, how;
    if (E.length === 1) {
      const { s3, s1 } = E[0];
      // résoudre sin φ = (σ1−σ3)/(σ1+σ3+2c cot φ) par dichotomie sur φ ∈ ]0, 89°[
      const f = (p) => { const r = (p * Math.PI) / 180; return Math.sin(r) * (s1 + s3 + (2 * c0) / Math.tan(r)) - (s1 - s3); };
      if (c0 > 0 && (s1 - s3) / 2 <= c0) { phi = 0; c = (s1 - s3) / 2; how = 'Un essai : rayon ≤ c, on prend φ = 0 et c = R.'; }
      else {
        let lo = 1e-6, hi = 89.9;
        for (let i = 0; i < 200; i++) { const mid = (lo + hi) / 2; if (f(mid) > 0) hi = mid; else lo = mid; }
        phi = (lo + hi) / 2; c = c0; how = `Un seul essai : c imposé (${c0}), φ tiré de la tangence.`;
      }
    } else {
      const S = E.map((e) => (e.s1 + e.s3) / 2), T = E.map((e) => (e.s1 - e.s3) / 2);
      const n = E.length, sx = S.reduce((a, b) => a + b, 0), sy = T.reduce((a, b) => a + b, 0);
      const sxx = S.reduce((a, b) => a + b * b, 0), sxy = S.reduce((a, b, i) => a + b * T[i], 0);
      const den = n * sxx - sx * sx;
      if (Math.abs(den) < 1e-12) return { ok: false, err: 'Les essais ont le même centre : ajoute un essai à une autre contrainte.' };
      const tanA = (n * sxy - sx * sy) / den, a = (sy - tanA * sx) / n;
      if (tanA >= 1) return { ok: false, err: 'Pente ≥ 1 dans le plan (s, t) : essais incohérents.' };
      if (tanA < 0) return { ok: false, err: 'Le rayon diminue quand la contrainte augmente : essais incohérents.' };
      phi = (Math.asin(tanA) * 180) / Math.PI;
      c = a / Math.cos((phi * Math.PI) / 180);
      how = n === 2 ? 'Deux essais : droite passant exactement par les deux points (s, t).' : `${n} essais : droite des moindres carrés dans le plan (s, t), puis sin φ = tan α et c = a / cos φ.`;
    }
    const r = (phi * Math.PI) / 180;
    const Kp = Math.pow(Math.tan(Math.PI / 4 + r / 2), 2);
    const theta = 45 + phi / 2;
    const tang = E.map((e) => { const C = (e.s1 + e.s3) / 2, R = (e.s1 - e.s3) / 2; return { s: C - R * Math.sin(r), t: R * Math.cos(r) }; });
    const ecart = E.map((e) => { const C = (e.s1 + e.s3) / 2, R = (e.s1 - e.s3) / 2; return (c + C * Math.tan(r)) * Math.cos(r) - R; });
    return { ok: true, phi, c, Kp, theta, tang, ecart, how, E, s1f: (s3) => s3 * Kp + 2 * c * Math.sqrt(Kp) };
  }

  return { phaseAll, phases, PH_KEYS, granulo, proctor, permConst, permVar, strat, profil, boussinesqPoint, rectI, rectPoint, cercleAxe, bande, tassement, Umoy, TvDeU, uRel, mohrCoulomb, log10 };
})();


;var SolFig = (function () {
'use strict';
const SVG = (function () {
// Outils communs pour dessiner les figures en SVG (au build).
// Tout est tracé en currentColor : la couleur suit le thème de la page.

const INK = 'currentColor';

function esc(s) {
  return String(s ?? '')
    .replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;').replace(/"/g, '&quot;');
}

// Nombre au format français : virgule décimale, signe moins typographique,
// espace fine insécable pour les milliers.
function fr(v, dec = 3) {
  if (typeof v !== 'number' || !isFinite(v)) return String(v);
  const p = Math.pow(10, dec);
  let r = Math.round(v * p) / p;
  if (Object.is(r, -0) || Math.abs(r) < 0.5 / p) r = 0;
  let s = Math.abs(r).toFixed(dec);
  if (s.includes('.')) s = s.replace(/0+$/, '').replace(/\.$/, '');
  let [ip, dp] = s.split('.');
  if (ip.length > 3) ip = ip.replace(/\B(?=(\d{3})+(?!\d))/g, '\u202f');
  return (r < 0 ? '\u2212' : '') + ip + (dp ? ',' + dp : '');
}

// Arrondi « intelligent » pour les annotations (moins de décimales pour les grands nombres).
function frSmart(v) {
  const a = Math.abs(v);
  if (a >= 1000) return fr(v, 1);
  if (a >= 100) return fr(v, 2);
  return fr(v, 3);
}

const n1 = (v) => (Math.round(v * 10) / 10).toString();

// Texte SVG ; « A_B » ou « A_{BC} » donne un indice.
function label(x, y, txt, opt = {}) {
  const anchor = opt.anchor || 'middle';
  const size = opt.size || 13;
  const weight = opt.bold ? ' font-weight="600"' : '';
  const italic = opt.italic ? ' font-style="italic"' : '';
  const extra = opt.attrs || '';
  const base = opt.baseline ? ` dominant-baseline="${opt.baseline}"` : '';
  const body = subscripts(String(txt ?? ''));
  const anc = anchor === 'start' ? '' : ` text-anchor="${anchor}"`;
  const fs = size === 13 ? '' : ` font-size="${size}"`;
  return `<text x="${n1(x)}" y="${n1(y)}"${anc}${fs}${weight}${italic}${base}${extra}>${body}</text>`;
}

function subscripts(s) {
  // découpe en morceaux normaux / indices
  const re = /_(\{([^}]*)\}|([A-Za-z0-9'αβγδεθλμνρστφχψωΔΣ]+))/g;
  let out = '';
  let last = 0;
  let m;
  while ((m = re.exec(s))) {
    out += esc(s.slice(last, m.index));
    const sub = m[2] !== undefined ? m[2] : m[3];
    out += `<tspan dy="4" font-size="11">${esc(sub)}</tspan><tspan dy="-4">\u200b</tspan>`;
    last = re.lastIndex;
  }
  out += esc(s.slice(last));
  return out;
}

function line(x1, y1, x2, y2, w = 1.4, extra = '') {
  return `<path d="M${n1(x1)} ${n1(y1)}L${n1(x2)} ${n1(y2)}"${w === 1 ? '' : ` stroke-width="${w}"`}${extra}/>`;
}

// Pointe de flèche pleine en (x2,y2), dans la direction (x1,y1)->(x2,y2).
function head(x1, y1, x2, y2, size = 8, wide = 0.42) {
  const dx = x2 - x1, dy = y2 - y1;
  const L = Math.hypot(dx, dy) || 1;
  const ux = dx / L, uy = dy / L;
  const bx = x2 - ux * size, by = y2 - uy * size;
  const px = -uy * size * wide, py = ux * size * wide;
  return `<path d="M${n1(x2)} ${n1(y2)}L${n1(bx + px)} ${n1(by + py)}L${n1(bx - px)} ${n1(by - py)}Z" fill="currentColor" stroke="none"/>`;
}

function arrow(x1, y1, x2, y2, w = 1.6, size = 9) {
  const dx = x2 - x1, dy = y2 - y1;
  const L = Math.hypot(dx, dy) || 1;
  // la ligne s'arrête sous la pointe pour garder une pointe nette
  const ex = x2 - (dx / L) * size * 0.6, ey = y2 - (dy / L) * size * 0.6;
  return line(x1, y1, ex, ey, w) + head(x1, y1, x2, y2, size);
}

// Flèche double (cote)
function dimArrow(x1, y1, x2, y2, w = 1) {
  const L = Math.hypot(x2 - x1, y2 - y1);
  if (L < 16) {
    // trop court : traits obliques (tirets d'architecte)
    const ux = (x2 - x1) / (L || 1), uy = (y2 - y1) / (L || 1);
    const t = (x, y) => line(x - 4 * (ux - uy), y - 4 * (uy + ux), x + 4 * (ux - uy), y + 4 * (uy + ux), w);
    return line(x1, y1, x2, y2, w) + t(x1, y1) + t(x2, y2);
  }
  return line(x1, y1, x2, y2, w) + head(x2, y2, x1, y1, 7, 0.38) + head(x1, y1, x2, y2, 7, 0.38);
}

// Arc fléché de couple : centre (cx,cy), rayon r, sens trigonométrique si ccw.
function coupleArc(cx, cy, r, ccw, w = 1.5) {
  // en coordonnées écran (y vers le bas) ; angles mathématiques
  const a0 = ccw ? -60 : 240, a1 = ccw ? 200 : -20;
  const pt = (a) => [cx + r * Math.cos((a * Math.PI) / 180), cy - r * Math.sin((a * Math.PI) / 180)];
  const [x0, y0] = pt(a0), [x1, y1] = pt(a1);
  const sweep = ccw ? 0 : 1; // écran : 0 = sens antihoraire visuel
  const large = 1;
  // tangente à l'extrémité
  const da = ccw ? -12 : 12;
  const [xp, yp] = pt(a1 + da);
  return `<path d="M${n1(x0)} ${n1(y0)}A${r} ${r} 0 ${large} ${sweep} ${n1(x1)} ${n1(y1)}" fill="none" stroke="currentColor" stroke-width="${w}"/>` + head(xp, yp, x1, y1, 8);
}

// Hachures le long d'un segment (sol, mur), côté donné par (nx,ny)
function hatch(x1, y1, x2, y2, nx, ny, step = 6, len = 7) {
  const L = Math.hypot(x2 - x1, y2 - y1);
  const n = Math.max(2, Math.floor(L / step));
  let s = line(x1, y1, x2, y2, 1.4);
  const ux = (x2 - x1) / L, uy = (y2 - y1) / L;
  for (let i = 0; i <= n; i++) {
    const t = (i / n) * L;
    const px = x1 + ux * t, py = y1 + uy * t;
    // trait oblique vers l'extérieur
    s += line(px, py, px + nx * len - ux * len * 0.7, py + ny * len - uy * len * 0.7, 1);
  }
  return s;
}

function svgWrap(w, h, body, opt = {}) {
  const title = opt.title ? `<title>${esc(opt.title)}</title>` : '';
  const vx = Math.floor(opt.vx || 0), vy = Math.floor(opt.vy || 0);
  return `<svg xmlns="http://www.w3.org/2000/svg" viewBox="${vx} ${vy} ${Math.ceil(w)} ${Math.ceil(h)}" width="${Math.ceil(w)}" height="${Math.ceil(h)}" font-family="system-ui,-apple-system,'Segoe UI',Roboto,sans-serif" font-size="13" fill="none" stroke="currentColor" stroke-linecap="round" stroke-linejoin="round" class="f${opt.cls ? ' ' + opt.cls : ''}" role="img">${title}${body}</svg>`;
}

// Remplissage « fond de page » (trous d'une section) : passe par une variable CSS.
const BG_FILL = 'style="fill:var(--bg,#fff)"';

// Suivi de l'emprise des éléments dessinés (pour cadrer la viewBox).
class BBox {
  constructor() { this.x0 = Infinity; this.y0 = Infinity; this.x1 = -Infinity; this.y1 = -Infinity; }
  pt(x, y, r = 0) { this.x0 = Math.min(this.x0, x - r); this.x1 = Math.max(this.x1, x + r); this.y0 = Math.min(this.y0, y - r); this.y1 = Math.max(this.y1, y + r); }
  text(x, y, txt, anchor = 'middle', size = 13) {
    const w = String(txt).replace(/_\{?/g, '').replace(/\}/g, '').length * size * 0.56;
    const a = anchor === 'start' ? x : anchor === 'end' ? x - w : x - w / 2;
    this.pt(a, y - size); this.pt(a + w, y + 3);
  }
}

return { INK, esc, fr, frSmart, n1, label, line, head, arrow, dimArrow, coupleArc, hatch, svgWrap, BG_FILL, BBox };
})();
const { esc, fr, n1, label: label0, line, head, arrow, dimArrow, hatch, svgWrap } = SVG;
// Figures du DSL de Mécanique des sols (SCHEMA.md) rendues en SVG au build.
// Types : profil, courbe, phases, mohr_sol, image, svg (et liste de figures).
// Style planche technique : encre en currentColor (suit le thème), eau en bleu pâle discret.

// largeur estimée d'un texte (police système), indices compris
function textW(txt, size = 13) {
  let w = 0;
  const s = String(txt);
  const re = /_(\{([^}]*)\}|([A-Za-z0-9'αβγδεθλμνρστφχψωΔΣ]+))/g;
  const cw = (ch) => (/[il.,;:|!'’ ]/.test(ch) ? 0.3 : /[mwMW]/.test(ch) ? 0.85 : /[A-Z]/.test(ch) ? 0.66 : /[0-9]/.test(ch) ? 0.58 : 0.55);
  let last = 0, m;
  while ((m = re.exec(s))) {
    for (const ch of s.slice(last, m.index)) w += cw(ch) * size;
    for (const ch of (m[2] !== undefined ? m[2] : m[3])) w += cw(ch) * 11;
    last = re.lastIndex;
  }
  for (const ch of s.slice(last)) w += cw(ch) * size;
  return w;
}
// les indices (tspan dy) rendent l'ancrage end/middle fragile selon les moteurs : on ancre au début
function label(x, y, txt, o = {}) {
  const a = o.anchor || 'middle';
  if (a !== 'start' && /_/.test(String(txt))) {
    const w = textW(txt, o.size || 13) * (o.bold ? 1.06 : 1);
    return label0(a === 'end' ? x - w : x - w / 2, y, txt, { ...o, anchor: 'start' });
  }
  return label0(x, y, txt, o);
}

const D2R = Math.PI / 180;
const WATER = '#2a83ab';          // eau : bleu discret (traits)
const WATER_FILL = 'fill="#2a83ab" fill-opacity=".16"';
const PAPER = 'fill="#fff" style="fill:var(--paper,#fff)"';
let FIGN = 0;                     // identifiants uniques (motifs, découpes)

const num = (v, what) => {
  const x = typeof v === 'string' && v.trim() !== '' ? Number(v) : v;
  if (typeof x !== 'number' || !isFinite(x)) throw new Error(`${what} : nombre attendu (reçu ${JSON.stringify(v)})`);
  return x;
};
const opt = (v, d) => (v === undefined || v === null || v === '' ? d : v);
const arr = (v) => (Array.isArray(v) ? v : []);
const clamp = (v, a, b) => Math.min(b, Math.max(a, v));
const halo = (x, y, txt, o = {}) => label(x, y, txt, { ...o, attrs: ' class="halo"' + (o.attrs || '') });
const smallFr = (v) => { const a = Math.abs(v); return a >= 100 ? fr(v, 1) : a >= 10 ? fr(v, 2) : fr(v, 3); };

// ================================================================ motifs de sol (hachures normalisées)
const SOLC = {"sable": "#d9a441", "gravier": "#c98f4a", "limon": "#a58455", "argile": "#6b817b", "tourbe": "#4b3322", "remblai": "#b54a26", "roche": "#7c718c", "beton": "#8d8d86"};
const SOLS = ['sable', 'gravier', 'limon', 'argile', 'tourbe', 'remblai', 'roche', 'eau', 'beton'];
function soilPatterns(id, used) {
  let d = '';
  const P = (name, w, h, body) => { d += `<pattern id="${id}-${name}" patternUnits="userSpaceOnUse" width="${w}" height="${h}">${body}</pattern>`; };
  if (used.has('sable')) P('sable', 10, 10, '<circle cx="2.5" cy="2.5" r=".9" fill="currentColor" stroke="none"/><circle cx="7.5" cy="7.5" r=".9" fill="currentColor" stroke="none"/>');
  if (used.has('gravier')) P('gravier', 16, 14, '<circle cx="4" cy="4" r="2.4" stroke-width=".9"/><circle cx="12" cy="11" r="2.8" stroke-width=".9"/><circle cx="12.5" cy="3" r=".8" fill="currentColor" stroke="none"/><circle cx="4" cy="11" r=".8" fill="currentColor" stroke="none"/>');
  if (used.has('limon')) P('limon', 16, 10, '<path d="M1 3h6M9 8h6" stroke-width=".9"/><circle cx="12" cy="3" r=".8" fill="currentColor" stroke="none"/><circle cx="4" cy="8" r=".8" fill="currentColor" stroke="none"/>');
  if (used.has('argile')) P('argile', 26, 10, '<path d="M0 3h15M20 3h6M0 8h5M10 8h16" stroke-width=".75"/>');
  if (used.has('tourbe')) P('tourbe', 20, 12, '<path d="M2 9h8M12 3h6M6 9V5M4 9l-1.5-3M8 9l1.5-3M15 3v-2" stroke-width=".9"/>');
  if (used.has('remblai')) P('remblai', 12, 12, '<path d="M0 12L12 0M-3 3L3 -3M9 15L15 9M0 0L12 12" stroke-width=".7"/>');
  if (used.has('roche')) P('roche', 24, 12, '<path d="M0 .5h24M0 6.5h24M6 .5v6M18 6.5v6" stroke-width=".9"/>');
  if (used.has('beton')) P('beton', 14, 14, '<path d="M2 3l2 2-3 1zM9 9l3 1-2 2z" stroke-width=".8"/><circle cx="10" cy="3" r=".7" fill="currentColor" stroke="none"/><circle cx="4" cy="11" r=".7" fill="currentColor" stroke="none"/>');
  return d;
}
function soilFill(id, sol) {
  if (sol === 'eau') return WATER_FILL;
  return `fill="url(#${id}-${sol})"`;
}

// symbole de nappe ▽ (pointe sur le niveau d'eau)
function nappeSym(x, y) {
  return `<g stroke="${WATER}"><path d="M${n1(x - 7)} ${n1(y - 12)}H${n1(x + 7)}L${n1(x)} ${n1(y)}Z" stroke-width="1.3" fill="${WATER}" fill-opacity=".25"/>`
    + `<path d="M${n1(x - 6)} ${n1(y + 4)}h12M${n1(x - 3)} ${n1(y + 8)}h6" stroke-width="1.1"/></g>`;
}

// ================================================================ profil (coupe de sol)
function figProfil(f, warn) {
  const couches = arr(f.couches);
  if (!couches.length) throw new Error('profil : « couches » vide');
  const id = `sf${++FIGN}`;
  const eps = couches.map((c, i) => num(c.ep, `profil.couches[${i}].ep`));
  if (eps.some((e) => !(e > 0))) throw new Error('profil : chaque couche doit avoir ep > 0');
  const Ht = eps.reduce((a, b) => a + b, 0);
  const larg = Number(f.largeur) > 0 ? Number(f.largeur) : 10;
  const used = new Set();
  couches.forEach((c, i) => {
    let s = String(c.sol || '').toLowerCase();
    if (!SOLS.includes(s)) { warn.push(`profil : couche ${i + 1}, sol « ${c.sol} » inconnu (attendus : ${SOLS.slice(0, 8).join(', ')})`); s = ''; }
    c._sol = s; if (s) used.add(s);
  });
  const ch = f.charge && typeof f.charge === 'object' ? f.charge : null;
  const fd = f.fondation && typeof f.fondation === 'object' ? f.fondation : null;
  if (ch && ch.type === 'remblai') used.add('remblai');
  if (fd) used.add('beton');

  const X0 = 74, soilW = 300;
  const sx = soilW / larg;
  const sz = clamp(300 / Ht, 14, 64);
  const hw = Number(f.eau_surface) > 0 ? Number(f.eau_surface) : 0;
  const hwPx = hw ? clamp(hw * sz, 26, 96) : 0;
  const chPx = ch ? (ch.type === 'remblai' ? 44 : 50) : 0;
  const onFd = !!(fd && ch && ['bande', 'carre', 'rect', 'cercle', 'ponctuelle'].includes(ch.type));
  const txPx = ch && ch.txt ? 20 : 0;
  const above = onFd ? Math.max(hwPx, 22 + chPx + txPx) : Math.max(hwPx + chPx + txPx, fd ? 26 : 0);
  const G = 16 + above;
  const X = (m) => X0 + m * sx;
  const Y = (z) => G + z * sz;
  let b = '';
  let lab = '';
  const right = X0 + soilW;

  // couches
  let z = 0;
  const bounds = [0];
  couches.forEach((c, i) => {
    const y0 = Y(z), y1 = Y(z + eps[i]);
    if (c._sol) b += `<rect x="${n1(X0)}" y="${n1(y0)}" width="${soilW}" height="${n1(y1 - y0)}" fill="${SOLC[c._sol] || 'none'}" fill-opacity=".36" stroke="none"/><rect x="${n1(X0)}" y="${n1(y0)}" width="${soilW}" height="${n1(y1 - y0)}" ${soilFill(id, c._sol)} stroke="none"/>`;
    z += eps[i];
    bounds.push(z);
  });
  // zone saturée sous la nappe
  const zw = f.nappe === null || f.nappe === undefined || f.nappe === '' ? null : num(f.nappe, 'profil.nappe');
  if (zw !== null && zw < Ht) {
    const yN = Y(Math.max(0, zw));
    b += `<rect x="${n1(X0)}" y="${n1(yN)}" width="${soilW}" height="${n1(Y(Ht) - yN)}" fill="${WATER}" fill-opacity=".09" stroke="none"/>`;
  }
  // interfaces et bords
  for (let k = 1; k < bounds.length - 1; k++) b += line(X0, Y(bounds[k]), right, Y(bounds[k]), 1.1);
  b += line(X0, G, X0, Y(Ht), 0.8, ' stroke-dasharray="5 4"') + line(right, G, right, Y(Ht), 0.8, ' stroke-dasharray="5 4"');
  // surface du terrain
  b += line(X0 - 6, G, right + 6, G, 2.2);
  // substratum
  if (f.impermeable) {
    b += hatch(X0, Y(Ht), right, Y(Ht), 0, 1, 7, 8).replace('stroke-width="1.4"', 'stroke-width="2.2"');
  } else {
    b += line(X0, Y(Ht), right, Y(Ht), 1, ' stroke-dasharray="2 4"');
  }

  // étiquettes des couches (colonne de droite)
  const LX = right + 14;
  z = 0;
  couches.forEach((c, i) => {
    const y0 = Y(z), y1 = Y(z + eps[i]);
    z += eps[i];
    const infos = String(c.info || '').split(/\s*;\s*/).filter(Boolean);
    const nm = `${c.nom || (c._sol ? c._sol[0].toUpperCase() + c._sol.slice(1) : `Couche ${i + 1}`)}`;
    const lines = [[nm, true], ...infos.map((t) => [t, false])];
    const avail = y1 - y0;
    const step = 15;
    let yy = (y0 + y1) / 2 - ((lines.length - 1) * step) / 2 + 4;
    if (lines.length * step > avail + 6) {
      // couche mince : tout sur une ligne
      lab += label(LX, (y0 + y1) / 2 + 4, [nm, ...infos].join(' ; '), { anchor: 'start', size: 12 });
    } else {
      for (const [t, bold] of lines) { lab += label(LX, yy, t, { anchor: 'start', size: bold ? 13 : 12, bold }); yy += step; }
    }
  });
  if (f.impermeable) lab += label(LX, Y(Ht) + 16, 'Substratum imperméable', { anchor: 'start', size: 12, italic: true });

  // axe des profondeurs
  const AX = X0 - 16;
  b += arrow(AX, G, AX, Y(Ht) + 26, 1, 7) + label(AX - 4, Y(Ht) + 40, 'z (m)', { anchor: 'middle', size: 12, italic: true });
  const ticks = [...bounds.map((v) => ({ v }))];
  if (zw !== null && zw > 0 && zw < Ht) ticks.push({ v: zw, w: 1 });
  if (fd && Number(fd.D) > 0) ticks.push({ v: Number(fd.D), d: 1 });
  ticks.sort((a, b2) => a.v - b2.v);
  let lastY = -1e9;
  for (const t of ticks) {
    const y = Y(t.v);
    b += line(AX - 4, y, AX + 4, y, 1);
    if (y - lastY >= 13) { lab += label(AX - 7, y + 4, fr(t.v, 2), { anchor: 'end', size: 12 }); lastY = y; }
  }

  // nappe
  if (zw !== null && zw >= 0 && zw <= Ht) {
    const yN = Y(zw);
    b += `<path d="M${n1(X0)} ${n1(yN)}H${n1(right)}" stroke="${WATER}" stroke-width="1.4" stroke-dasharray="7 4"/>`;
    const xn = X0 + soilW * 0.8;
    b += nappeSym(xn, yN);
    lab += halo(xn + 11, yN - 4, zw === 0 ? 'nappe (en surface)' : 'nappe', { anchor: 'start', size: 11.5 });
  }
  // eau libre au-dessus du terrain
  let topY = G;
  if (hw) {
    const yT = G - hwPx;
    b += `<rect x="${n1(X0)}" y="${n1(yT)}" width="${soilW}" height="${n1(hwPx)}" ${WATER_FILL} stroke="none"/>`;
    b += `<path d="M${n1(X0)} ${n1(yT)}H${n1(right)}" stroke="${WATER}" stroke-width="1.4"/>`;
    b += nappeSym(X0 + soilW * 0.8, yT);
    b += dimArrow(X0 + 18, yT, X0 + 18, G, 0.9);
    lab += halo(X0 + 24, (yT + G) / 2 + 4, `h_w = ${fr(hw, 2)} m`, { anchor: 'start', size: 12 });
    topY = yT;
  }

  // fondation
  if (fd) {
    const x0 = num(opt(fd.x0, larg * 0.4), 'fondation.x0'), x1 = num(opt(fd.x1, larg * 0.6), 'fondation.x1');
    const D = num(opt(fd.D, 0), 'fondation.D');
    const yb = Y(D), tPx = clamp(0.35 * sz, 8, 16);
    const xa = X(Math.min(x0, x1)), xb = X(Math.max(x0, x1));
    const cw = Math.max(10, (xb - xa) * 0.26), cx = (xa + xb) / 2;
    const yTop = G - 22;
    const shape = `M${n1(xa)} ${n1(yb)}H${n1(xb)}V${n1(yb - tPx)}H${n1(cx + cw / 2)}V${n1(yTop)}H${n1(cx - cw / 2)}V${n1(yb - tPx)}H${n1(xa)}Z`;
    b += `<path d="${shape}" ${PAPER} stroke="none"/><path d="${shape}" fill="url(#${id}-beton)" stroke-width="1.6"/>`;
    if (D > 0) {
      b += dimArrow(xb + 12, G, xb + 12, yb, 0.9);
      lab += halo(xb + 17, (G + yb) / 2 + 4, `D = ${fr(D, 2)} m`, { anchor: 'start', size: 12 });
    }
    if (fd.txt) lab += halo(cx, yb + 16, fd.txt, { size: 12 });
    fd._top = yTop; fd._xa = xa; fd._xb = xb; fd._cx = cx;
  }

  // charge
  if (ch) {
    const t = ch.type || 'uniforme';
    const base = fd && ['bande', 'carre', 'rect', 'cercle', 'ponctuelle'].includes(t) ? fd._top : topY;
    const arrows = (xa, xb) => {
      const n = Math.max(2, Math.round((xb - xa) / 22));
      let s = line(xa, base - 40, xb, base - 40, 1.4);
      for (let k = 0; k <= n; k++) { const x = xa + ((xb - xa) * k) / n; s += arrow(x, base - 40, x, base - 2, 1.2, 7); }
      return s;
    };
    const lx0 = num(opt(ch.x0, larg / 3), 'charge.x0'), lx1 = num(opt(ch.x1, (2 * larg) / 3), 'charge.x1');
    let tx = (X0 + right) / 2;
    if (t === 'uniforme') b += arrows(X0, right);
    else if (t === 'ponctuelle') {
      const xp = fd ? fd._cx : X(opt(ch.x0, larg / 2));
      b += arrow(xp, base - 46, xp, base - 2, 2, 10); tx = xp;
    } else if (t === 'remblai') {
      const xa = X(Math.min(lx0, lx1)), xb = X(Math.max(lx0, lx1)), hR = 40;
      const inset = Math.min((xb - xa) * 0.25, 46);
      const pth = `M${n1(xa)} ${n1(base)}L${n1(xa + inset)} ${n1(base - hR)}H${n1(xb - inset)}L${n1(xb)} ${n1(base)}Z`;
      b += `<path d="${pth}" ${PAPER} stroke="none"/><path d="${pth}" fill="url(#${id}-remblai)" stroke-width="1.5"/>`;
      tx = (xa + xb) / 2;
      if (ch.txt) lab += label(tx, base - hR - 8, ch.txt, { size: 12.5 });
    } else if (['bande', 'carre', 'rect', 'cercle'].includes(t)) {
      const xa = fd ? fd._cx - Math.max(10, (fd._xb - fd._xa) * 0.13) : X(Math.min(lx0, lx1));
      const xb = fd ? fd._cx + Math.max(10, (fd._xb - fd._xa) * 0.13) : X(Math.max(lx0, lx1));
      b += arrows(xa, xb); tx = (xa + xb) / 2;
    } else warn.push(`profil : type de charge « ${t} » inconnu`);
    if (ch.txt && t !== 'remblai') lab += label(tx, base - (t === 'ponctuelle' ? 52 : 46), ch.txt, { size: 12.5 });
  }

  // points
  for (const p of arr(f.points)) {
    const x = X(num(p.x, 'point.x')), y = Y(num(p.z, 'point.z'));
    b += `<circle cx="${n1(x)}" cy="${n1(y)}" r="3.4" fill="currentColor" stroke="none"/>`;
    if (p.nom) lab += halo(x + 7, y - 5, String(p.nom), { anchor: 'start', size: 13, bold: true });
  }

  const W = right + 14 + 190;
  const H = Y(Ht) + (f.impermeable ? 28 : 18) + 30;
  const defs = `<defs>${soilPatterns(id, used)}</defs>`;
  return { svg: svgWrap(W, H, defs + b + lab, { title: 'Coupe de sol' }), legend: f.legende || f.titre || '' };
}

// ================================================================ courbe
function niceStep(span, target = 6) {
  const raw = span / target;
  const p = Math.pow(10, Math.floor(Math.log10(raw)));
  const m = raw / p;
  return (m < 1.5 ? 1 : m < 3 ? 2 : m < 7 ? 5 : 10) * p;
}
function decFor(step) { return Math.max(0, Math.min(6, -Math.floor(Math.log10(step) + 1e-9))); }
function axisSpec(a, vals, nm) {
  a = a || {};
  const log = !!a.log;
  let min = a.min !== undefined && a.min !== null ? num(a.min, `${nm}.min`) : null;
  let max = a.max !== undefined && a.max !== null ? num(a.max, `${nm}.max`) : null;
  const v = vals.filter((x) => isFinite(x) && (!log || x > 0));
  if (log) {
    if (min === null) min = v.length ? Math.pow(10, Math.floor(Math.log10(Math.min(...v)))) : 1;
    if (max === null) max = v.length ? Math.pow(10, Math.ceil(Math.log10(Math.max(...v)))) : 10;
    if (!(min > 0) || !(max > min)) throw new Error(`${nm} : bornes log invalides (min > 0 et max > min)`);
    if (max === min) max = min * 10;
  } else {
    if (min === null || max === null) {
      let lo = v.length ? Math.min(...v) : 0, hi = v.length ? Math.max(...v) : 1;
      if (lo === hi) { lo -= 1; hi += 1; }
      const st = niceStep(hi - lo);
      if (min === null) min = lo >= 0 && lo < (hi - lo) * 0.25 ? 0 : Math.floor(lo / st) * st;
      if (max === null) max = Math.ceil(hi / st) * st;
    }
    if (!(max > min)) throw new Error(`${nm} : max doit être > min`);
  }
  const ticks = [];
  if (log) {
    const l0 = Math.floor(Math.log10(min) + 1e-9), l1 = Math.ceil(Math.log10(max) - 1e-9);
    const decades = Math.log10(max) - Math.log10(min);
    for (let e = l0; e <= l1; e++) {
      for (let m = 1; m <= 9; m++) {
        const t = m * Math.pow(10, e);
        if (t < min * (1 - 1e-9) || t > max * (1 + 1e-9)) continue;
        const major = m === 1;
        const lab = major || (decades <= 1.3 && (m === 2 || m === 5)) || (decades <= 0.7);
        ticks.push({ v: t, major, label: lab ? fr(t, Math.max(0, -e)) : '' });
      }
    }
    if (!ticks.some((t) => t.label)) { ticks.unshift({ v: min, major: true, label: fr(min, 4) }); ticks.push({ v: max, major: true, label: fr(max, 4) }); }
  } else {
    const st = a.pas ? num(a.pas, `${nm}.pas`) : niceStep(max - min);
    const d = decFor(st);
    for (let t = Math.ceil(min / st - 1e-9) * st; t <= max + st * 1e-6; t += st) {
      const tt = Math.abs(t) < st * 1e-9 ? 0 : t;
      ticks.push({ v: tt, major: true, label: fr(tt, d) });
    }
  }
  const lmin = log ? Math.log10(min) : min, lmax = log ? Math.log10(max) : max;
  const inv = !!a.inverse;
  const t = (x) => { let u = ((log ? Math.log10(x) : x) - lmin) / (lmax - lmin); return inv ? 1 - u : u; };
  return { log, min, max, inv, ticks, t, title: a.titre || '' };
}
const MARKERS = [
  (x, y) => `<circle cx="${n1(x)}" cy="${n1(y)}" r="3.2" ${PAPER} stroke-width="1.3"/>`,
  (x, y) => `<rect x="${n1(x - 3)}" y="${n1(y - 3)}" width="6" height="6" ${PAPER} stroke-width="1.3"/>`,
  (x, y) => `<path d="M${n1(x)} ${n1(y - 4)}L${n1(x + 3.6)} ${n1(y + 2.6)}H${n1(x - 3.6)}Z" ${PAPER} stroke-width="1.3"/>`,
  (x, y) => `<path d="M${n1(x)} ${n1(y - 4)}L${n1(x + 4)} ${n1(y)}L${n1(x)} ${n1(y + 4)}L${n1(x - 4)} ${n1(y)}Z" ${PAPER} stroke-width="1.3"/>`,
];
const DASHES = ['', '7 4', '2.5 3.5', '10 3 2 3'];
// courbe lisse : interpolation cubique monotone (Fritsch-Carlson) si x strictement monotone, sinon Catmull-Rom
function smoothPath(P) {
  if (P.length < 3) return P.map((p, i) => `${i ? 'L' : 'M'}${n1(p[0])} ${n1(p[1])}`).join('');
  const n = P.length;
  const dx = [], sl = [];
  let inc = true, dec = true;
  for (let i = 0; i < n - 1; i++) { dx.push(P[i + 1][0] - P[i][0]); if (dx[i] <= 0) inc = false; if (dx[i] >= 0) dec = false; }
  let s = `M${n1(P[0][0])} ${n1(P[0][1])}`;
  if (inc || dec) {
    for (let i = 0; i < n - 1; i++) sl.push((P[i + 1][1] - P[i][1]) / dx[i]);
    const m = [sl[0]];
    for (let i = 1; i < n - 1; i++) m.push(sl[i - 1] * sl[i] <= 0 ? 0 : (sl[i - 1] + sl[i]) / 2);
    m.push(sl[n - 2]);
    for (let i = 0; i < n - 1; i++) {
      if (sl[i] === 0) { m[i] = 0; m[i + 1] = 0; continue; }
      const a = m[i] / sl[i], b2 = m[i + 1] / sl[i], h2 = a * a + b2 * b2;
      if (h2 > 9) { const t = 3 / Math.sqrt(h2); m[i] = t * a * sl[i]; m[i + 1] = t * b2 * sl[i]; }
    }
    for (let i = 0; i < n - 1; i++) {
      const h = dx[i] / 3;
      s += `C${n1(P[i][0] + h)} ${n1(P[i][1] + m[i] * h)} ${n1(P[i + 1][0] - h)} ${n1(P[i + 1][1] - m[i + 1] * h)} ${n1(P[i + 1][0])} ${n1(P[i + 1][1])}`;
    }
    return s;
  }
  for (let i = 0; i < n - 1; i++) {
    const p0 = P[Math.max(0, i - 1)], p1 = P[i], p2 = P[i + 1], p3 = P[Math.min(n - 1, i + 2)];
    s += `C${n1(p1[0] + (p2[0] - p0[0]) / 6)} ${n1(p1[1] + (p2[1] - p0[1]) / 6)} ${n1(p2[0] - (p3[0] - p1[0]) / 6)} ${n1(p2[1] - (p3[1] - p1[1]) / 6)} ${n1(p2[0])} ${n1(p2[1])}`;
  }
  return s;
}

function figCourbe(f, warn) {
  const series = arr(f.series);
  const id = `cf${++FIGN}`;
  const pts = (s, i) => arr(s.points).map((p, k) => {
    if (!Array.isArray(p) || p.length < 2) throw new Error(`courbe : série ${i + 1}, point ${k + 1} mal formé ([x, y] attendu)`);
    return [num(p[0], `courbe série ${i + 1} x`), num(p[1], `courbe série ${i + 1} y`)];
  });
  const S = series.map((s, i) => ({ s, P: pts(s, i) }));
  const xs = [], ys = [];
  for (const { P } of S) for (const [x, y] of P) { xs.push(x); ys.push(y); }
  for (const r of arr(f.reperes)) { if (r.x !== undefined) xs.push(+r.x); if (r.y !== undefined) ys.push(+r.y); }
  for (const r of arr(f.verticales)) xs.push(+r.x);
  for (const r of arr(f.horizontales)) ys.push(+r.y);
  const ax = axisSpec(f.x, xs, 'courbe.x'), ay = axisSpec(f.y, ys, 'courbe.y');
  if (ax.log && xs.some((x) => x <= 0)) warn.push('courbe : valeurs x ≤ 0 ignorées sur un axe log');
  if (ay.log && ys.some((y) => y <= 0)) warn.push('courbe : valeurs y ≤ 0 ignorées sur un axe log');
  const topAxis = ay.inv; // profil en fonction de la profondeur : axe des x en haut
  const PL = 66, Pw = 392, Ph = 258;
  const PT = (f.titre ? 30 : 12) + (topAxis ? 40 : 0);
  const X = (v) => PL + ax.t(v) * Pw, Y = (v) => PT + (1 - ay.t(v)) * Ph;
  const okX = (v) => !ax.log || v > 0, okY = (v) => !ay.log || v > 0;
  let g = '';
  // grille
  for (const t of ax.ticks) { const x = X(t.v); g += line(x, PT, x, PT + Ph, t.major ? 0.6 : 0.4, ` stroke-opacity="${t.major ? 0.22 : 0.1}"`); }
  for (const t of ay.ticks) { const y = Y(t.v); g += line(PL, y, PL + Pw, y, t.major ? 0.6 : 0.4, ` stroke-opacity="${t.major ? 0.22 : 0.1}"`); }
  g += `<rect x="${PL}" y="${PT}" width="${Pw}" height="${Ph}" stroke-width="1.3"/>`;
  // graduations et valeurs
  const xAxisY = topAxis ? PT : PT + Ph, dir = topAxis ? -1 : 1;
  let lastX = -1e9;
  for (const t of ax.ticks) {
    const x = X(t.v);
    g += line(x, xAxisY, x, xAxisY + dir * (t.major ? 6 : 3.5), 1);
    if (t.label) {
      const w = t.label.length * 6.6;
      if (Math.abs(x - lastX) > w * 0.5 + 18) { g += label(x, xAxisY + (topAxis ? -10 : 19), t.label, { size: 12 }); lastX = x; }
    }
  }
  let lastY = -1e9;
  for (const t of ay.ticks) {
    const y = Y(t.v);
    g += line(PL, y, PL - (t.major ? 6 : 3.5), y, 1);
    if (t.label && Math.abs(y - lastY) >= 13) { g += label(PL - 9, y + 4, t.label, { anchor: 'end', size: 12 }); lastY = y; }
  }
  if (ax.title) g += label(PL + Pw / 2, topAxis ? PT - 28 : PT + Ph + 40, ax.title, { size: 13 });
  if (ay.title) g += `<g transform="translate(${PL - 50} ${n1(PT + Ph / 2)}) rotate(-90)">${label(0, 0, ay.title, { size: 13 })}</g>`;
  if (f.titre) g += label(PL + Pw / 2, 17, f.titre, { size: 14, bold: true });
  // contenu découpé à la zone de tracé
  let c = '';
  for (const r of arr(f.verticales)) {
    const v = num(r.x, 'verticale.x'); if (!okX(v)) continue;
    const x = X(v);
    c += line(x, PT, x, PT + Ph, 1, ' stroke-dasharray="5 4"');
    if (r.txt) c += halo(x + 4, PT + 14, r.txt, { anchor: 'start', size: 12 });
  }
  for (const r of arr(f.horizontales)) {
    const v = num(r.y, 'horizontale.y'); if (!okY(v)) continue;
    const y = Y(v);
    c += line(PL, y, PL + Pw, y, 1, ' stroke-dasharray="5 4"');
    if (r.txt) c += halo(PL + Pw - 4, y - 5, r.txt, { anchor: 'end', size: 12 });
  }
  const legend = [];
  S.forEach(({ s, P }, i) => {
    const Q = P.filter(([x, y]) => okX(x) && okY(y)).map(([x, y]) => [X(x), Y(y)]);
    if (!Q.length) return;
    const dash = s.pointille ? '5 4' : DASHES[i % DASHES.length];
    const d = s.lisse ? smoothPath(Q) : Q.map((p, k) => `${k ? 'L' : 'M'}${n1(p[0])} ${n1(p[1])}`).join('');
    if (s.trait !== false) c += `<path d="${d}" stroke-width="${s.epais ? 2.4 : 1.8}"${dash ? ` stroke-dasharray="${dash}"` : ''}/>`;
    const mk = MARKERS[i % MARKERS.length];
    if (s.marques !== false && Q.length <= 60) for (const [x, y] of Q) c += mk(x, y);
    if (s.nom) legend.push({ nom: s.nom, dash: s.trait === false ? null : dash, mk: s.marques !== false ? mk : null, noLine: s.trait === false });
  });
  for (const r of arr(f.reperes)) {
    const vx = num(r.x, 'repère.x'), vy = num(r.y, 'repère.y');
    if (!okX(vx) || !okY(vy)) continue;
    const x = X(vx), y = Y(vy);
    c += line(PL, y, x, y, 0.9, ' stroke-dasharray="2.5 3"') + line(x, y, x, xAxisY, 0.9, ' stroke-dasharray="2.5 3"');
    c += `<circle cx="${n1(x)}" cy="${n1(y)}" r="3.6" fill="currentColor" stroke="none"/>`;
    if (r.txt) c += halo(x + 6, y - 7, r.txt, { anchor: 'start', size: 12.5, bold: true });
  }
  g += `<defs><clipPath id="${id}-c"><rect x="${PL - 4}" y="${PT - 4}" width="${Pw + 8}" height="${Ph + 8}"/></clipPath></defs><g clip-path="url(#${id}-c)">${c}</g>`;
  let H = PT + Ph + (topAxis ? 16 : (ax.title ? 52 : 34));
  if (legend.length) {
    let x = PL, y = H + 6;
    for (const L of legend) {
      const w = 40 + L.nom.length * 7;
      if (x + w > PL + Pw && x > PL) { x = PL; y += 20; }
      if (!L.noLine) g += `<path d="M${x} ${y}h26"${L.dash ? ` stroke-dasharray="${L.dash}"` : ''} stroke-width="1.8"/>`;
      if (L.mk) g += L.mk(x + 13, y);
      g += label(x + 32, y + 4, L.nom, { anchor: 'start', size: 12 });
      x += w;
    }
    H = y + 16;
  }
  return { svg: svgWrap(PL + Pw + 22, H, g, { title: f.titre || 'Courbe' }), legend: f.legende || '' };
}

// ================================================================ diagramme des phases
function figPhases(f) {
  const V = f.V && typeof f.V === 'object' ? f.V : {};
  const Wt = f.W && typeof f.W === 'object' ? f.W : {};
  const uV = f.unite_V || '', uW = f.unite_W || '';
  const has = (o, k) => o[k] !== undefined && o[k] !== null && o[k] !== '';
  const va = has(V, 'a') ? num(V.a, 'phases.V.a') : null;
  const vw = has(V, 'w') ? num(V.w, 'phases.V.w') : null;
  const vs = has(V, 's') ? num(V.s, 'phases.V.s') : null;
  const id = `ph${++FIGN}`;
  // hauteurs : proportionnelles si les trois volumes sont donnés, sinon schéma type
  let ha = 0.16, hw = 0.3, hs = 0.54;
  const noAir = va === 0, noWater = vw === 0;
  if (va !== null && vw !== null && vs !== null && va + vw + vs > 0) {
    const t = va + vw + vs; ha = va / t; hw = vw / t; hs = vs / t;
  }
  if (noAir) ha = 0; if (noWater) hw = 0;
  // hauteurs minimales lisibles
  const Htot = 250, min = 30;
  let pa = ha > 0 ? Math.max(min, ha * Htot) : 0, pw = hw > 0 ? Math.max(min, hw * Htot) : 0, ps = Math.max(min, hs * Htot);
  const k = Htot / (pa + pw + ps); pa *= k; pw *= k; ps *= k;
  const CX = 240, CW = 130, T = 30;
  const ya = T, yw = T + pa, ys = yw + pw, yb = ys + ps;
  let g = `<defs>${soilPatterns(id, new Set(['sable']))}</defs>`;
  if (pa) g += `<rect x="${CX}" y="${n1(ya)}" width="${CW}" height="${n1(pa)}" ${PAPER} stroke="none"/>`;
  if (pw) g += `<rect x="${CX}" y="${n1(yw)}" width="${CW}" height="${n1(pw)}" ${WATER_FILL} stroke="none"/>`;
  g += `<rect x="${CX}" y="${n1(ys)}" width="${CW}" height="${n1(ps)}" fill="currentColor" fill-opacity=".08" stroke="none"/><rect x="${CX}" y="${n1(ys)}" width="${CW}" height="${n1(ps)}" fill="url(#${id}-sable)" stroke="none"/>`;
  g += `<rect x="${CX}" y="${T}" width="${CW}" height="${n1(yb - T)}" stroke-width="1.8"/>`;
  if (pa && pw) g += line(CX, yw, CX + CW, yw, 1.2);
  g += line(CX, ys, CX + CW, ys, 1.4);
  if (pa) g += label(CX + CW / 2, ya + pa / 2 + 5, 'Air', { size: 14, bold: true });
  if (pw) g += label(CX + CW / 2, yw + pw / 2 + 5, 'Eau', { size: 14, bold: true });
  g += halo(CX + CW / 2, ys + ps / 2 + 5, 'Solides', { size: 14, bold: true });
  const val = (sym, v, u) => (v === null || v === undefined ? sym : `${sym} = ${smallFr(v)}${u ? ' ' + u : ''}`);
  const brk = (x, y0, y1, side) => { const d = side * 5; return `<path d="M${n1(x + d)} ${n1(y0)}H${n1(x)}V${n1(y1)}H${n1(x + d)}" stroke-width="1"/>`; };
  // volumes (à gauche) : une accolade par phase, puis Vv
  const L1 = CX - 10;
  if (pa) g += brk(L1, ya + 1.5, yw - 1.5, 1) + label(L1 - 9, ya + pa / 2 + 4, val('V_a', va, uV), { anchor: 'end', size: 12.5 });
  if (pw) g += brk(L1, yw + 1.5, ys - 1.5, 1) + label(L1 - 9, yw + pw / 2 + 4, val('V_w', vw, uV), { anchor: 'end', size: 12.5 });
  g += brk(L1, ys + 1.5, yb, 1) + label(L1 - 9, ys + ps / 2 + 4, val('V_s', vs, uV), { anchor: 'end', size: 12.5 });
  const vv = va !== null && vw !== null ? va + vw : (V.v !== undefined ? num(V.v, 'phases.V.v') : null);
  const L2 = CX - 128;
  if (pa && pw) g += brk(L2, ya, ys, 1) + label(L2 - 9, (ya + ys) / 2 + 4, val('V_v', vv, uV), { anchor: 'end', size: 12.5 });
  // poids (à droite)
  const wwv = has(Wt, 'w') ? num(Wt.w, 'phases.W.w') : null, wsv = has(Wt, 's') ? num(Wt.s, 'phases.W.s') : null;
  const R1 = CX + CW + 10;
  if (pa) g += brk(R1, ya + 1.5, yw - 1.5, -1) + label(R1 + 6, ya + pa / 2 + 4, 'W_a ≈ 0', { anchor: 'start', size: 12.5 });
  if (pw) g += brk(R1, yw + 1.5, ys - 1.5, -1) + label(R1 + 6, yw + pw / 2 + 4, val('W_w', wwv, uW), { anchor: 'start', size: 12.5 });
  g += brk(R1, ys + 1.5, yb, -1) + label(R1 + 6, ys + ps / 2 + 4, val('W_s', wsv, uW), { anchor: 'start', size: 12.5 });
  g += label(CX - 16, T - 12, 'Volumes', { anchor: 'end', size: 12, italic: true }) + label(CX + CW + 16, T - 12, 'Poids', { anchor: 'start', size: 12, italic: true });
  // totaux sous le schéma
  const vt = vv !== null && vs !== null ? vv + vs : (V.total !== undefined ? num(V.total, 'phases.V.total') : null);
  const wt = wwv !== null && wsv !== null ? wwv + wsv : (Wt.total !== undefined ? num(Wt.total, 'phases.W.total') : null);
  let H = yb + 4;
  if (vt !== null || wt !== null) { H += 18; g += label(CX + CW / 2, H, [vt !== null ? val('V', vt, uV) : '', wt !== null ? val('W', wt, uW) : ''].filter(Boolean).join('   ;   '), { size: 12.5, bold: true }); }
  if (f.txt) { H += 19; g += label(CX + CW / 2, H, f.txt, { size: 12.5, italic: true }); }
  return { svg: svgWrap(CX + CW + 130, H + 10, g, { title: 'Diagramme des phases' }), legend: f.legende || '' };
}

// ================================================================ cercles de Mohr (mécanique des sols)
function figMohrSol(f, warn) {
  const C = arr(f.cercles).map((c, i) => {
    const s3 = num(c.s3, `mohr_sol.cercles[${i}].s3`), s1 = num(c.s1, `mohr_sol.cercles[${i}].s1`);
    return { s3: Math.min(s1, s3), s1: Math.max(s1, s3), txt: c.txt || '', eff: c.effectif !== false };
  });
  const env = f.enveloppe && typeof f.enveloppe === 'object' ? f.enveloppe : null;
  const c0 = env ? num(opt(env.c, 0), 'enveloppe.c') : 0;
  const phi = env ? num(opt(env.phi, 0), 'enveloppe.phi') : 0;
  const tp = Math.tan(phi * D2R);
  const P = arr(f.points).map((p, i) => ({ s: num(p.s, `mohr_sol.points[${i}].s`), t: num(p.t, `mohr_sol.points[${i}].t`), txt: p.txt || '' }));
  const pole = Array.isArray(f.pole) && f.pole.length >= 2 ? { s: num(f.pole[0], 'pole[0]'), t: num(f.pole[1], 'pole[1]') } : null;
  if (!C.length && !P.length) throw new Error('mohr_sol : aucun cercle ni point');
  const Rm = Math.max(1e-9, ...C.map((c) => (c.s1 - c.s3) / 2));
  let hi = Math.max(...C.map((c) => c.s1), ...P.map((p) => p.s), pole ? pole.s : -Infinity, 0);
  let lo = Math.min(0, ...C.map((c) => c.s3), ...P.map((p) => p.s), pole ? pole.s : Infinity);
  if (env && c0 > 0 && tp > 0) lo = Math.min(lo, Math.max(-c0 / tp, lo - 0.25 * (hi - lo)));
  const span = hi - lo || 1;
  lo -= span * 0.06; hi += span * 0.1;
  let tmax = Math.max(Rm, ...P.map((p) => p.t), pole ? pole.t : 0, c0) * 1.22;
  let tmin = Math.min(0, ...P.map((p) => p.t), pole ? pole.t : 0);
  const full = tmin < 0;
  tmin = full ? Math.min(tmin, -Rm) - tmax * 0.08 : -tmax * 0.1;
  const s = Math.min(430 / (hi - lo), 260 / (tmax - tmin));
  const PL = 30, PT = 22;
  const X = (v) => PL + (v - lo) * s, Y = (t) => PT + (tmax - t) * s;
  const Wp = (hi - lo) * s, Hp = (tmax - tmin) * s;
  const id = `mo${++FIGN}`;
  const anyEff = C.some((c) => c.eff), anyTot = C.some((c) => !c.eff);
  const u = f.unite || 'kPa';
  let g = '';
  // axes
  g += arrow(PL, Y(0), PL + Wp + 8, Y(0), 1.1, 8);
  g += label(PL + Wp + 6, Y(0) - 8, `${anyEff && !anyTot ? "σ'" : 'σ'} (${u})`, { anchor: 'end', size: 12.5, italic: true });
  g += arrow(X(0), PT + Hp, X(0), PT - 10, 1.1, 8) + label(X(0) + 6, PT - 2, `τ (${u})`, { anchor: 'start', size: 12.5, italic: true });
  g += label(X(0) - 5, Y(0) + 15, '0', { anchor: 'end', size: 12 });
  let c = '';
  const ticks = [];
  for (const k of C) {
    const cx = X((k.s1 + k.s3) / 2), R = ((k.s1 - k.s3) / 2) * s;
    const dash = k.eff ? '' : ' stroke-dasharray="6 4"';
    if (full) c += `<circle cx="${n1(cx)}" cy="${n1(Y(0))}" r="${n1(R)}" stroke-width="1.7"${dash}/>`;
    else c += `<path d="M${n1(cx - R)} ${n1(Y(0))}A${n1(R)} ${n1(R)} 0 0 1 ${n1(cx + R)} ${n1(Y(0))}" stroke-width="1.7"${dash}/>`;
    c += `<circle cx="${n1(cx)}" cy="${n1(Y(0))}" r="2" fill="currentColor" stroke="none"/>`;
    ticks.push(k.s3, k.s1);
    if (k.txt) c += halo(cx, Y(0) - R - 7, k.txt, { size: 12 });
    // point de tangence avec l'enveloppe
    if (env) {
      const Cc = (k.s1 + k.s3) / 2, Rr = (k.s1 - k.s3) / 2;
      const d = (c0 + Cc * tp) * Math.cos(phi * D2R);
      if (Rr > 0 && Math.abs(d - Rr) <= 0.03 * Rr) {
        const st = Cc - Rr * Math.sin(phi * D2R), tt = Rr * Math.cos(phi * D2R);
        c += line(cx, Y(0), X(st), Y(tt), 0.9, ' stroke-dasharray="3 3"') + `<circle cx="${n1(X(st))}" cy="${n1(Y(tt))}" r="3.4" ${PAPER} stroke-width="1.4"/>`;
      }
    }
  }
  // enveloppe de Mohr-Coulomb
  if (env) {
    let sA = lo, sB = hi;
    if (tp > 0 && c0 >= 0) sA = Math.max(lo, -c0 / tp);
    if (tp > 0) sB = Math.min(hi, (tmax - c0) / tp);
    const tA = c0 + sA * tp, tB = c0 + sB * tp;
    c += line(X(sA), Y(tA), X(sB), Y(tB), 1.9);
    if (env.txt) g += halo(X(sB) - 2, Math.max(PT - 6, Y(tB) - 9), env.txt, { anchor: 'end', size: 12 });
    if (c0 > 0 && X(0) > PL + 1) { c += line(X(0) - 5, Y(c0), X(0) + 5, Y(c0), 1.2); g += label(X(0) - 9, Y(c0) - 5, `c = ${smallFr(c0)}`, { anchor: 'end', size: 12 }); }
    if (phi > 0) {
      // angle φ : à l'intersection avec l'axe σ si visible, sinon sur l'axe τ
      const sI = c0 > 0 ? -c0 / tp : 0;
      const sx0 = sI >= lo ? sI : 0, ty0 = sI >= lo ? 0 : c0;
      const ox = X(sx0), oy = Y(ty0), r = 34;
      if (sI < lo) c += line(ox, oy, ox + 46, oy, 0.8, ' stroke-dasharray="3 3"');
      c += `<path d="M${n1(ox + r)} ${n1(oy)}A${r} ${r} 0 0 0 ${n1(ox + r * Math.cos(phi * D2R))} ${n1(oy - r * Math.sin(phi * D2R))}" stroke-width="1"/>`;
      c += label(ox + r + 6, oy - r * Math.sin((phi / 2) * D2R) + 4, `φ = ${fr(phi, 1)}°`, { anchor: 'start', size: 12 });
    }
  }
  for (const p of P) {
    c += `<circle cx="${n1(X(p.s))}" cy="${n1(Y(p.t))}" r="3.5" fill="currentColor" stroke="none"/>`;
    if (p.txt) c += halo(X(p.s) + 6, Y(p.t) - 6, p.txt, { anchor: 'start', size: 12.5, bold: true });
  }
  if (pole) {
    c += `<circle cx="${n1(X(pole.s))}" cy="${n1(Y(pole.t))}" r="4.2" ${PAPER} stroke-width="1.6"/><circle cx="${n1(X(pole.s))}" cy="${n1(Y(pole.t))}" r="1.6" fill="currentColor" stroke="none"/>`;
    c += halo(X(pole.s) + 4, Y(pole.t) - 9, 'P', { anchor: 'end', size: 12.5, bold: true });
  }
  // valeurs σ3, σ1 sur l'axe
  const tv = [...new Set(ticks.map((v) => +v.toFixed(6)))].sort((a, b) => a - b);
  let lastX = -1e9;
  for (const v of tv) {
    const x = X(v);
    g += line(x, Y(0) - 3, x, Y(0) + 3, 1);
    if (x - lastX > 30 && Math.abs(v) > 1e-9) { g += label(x, Y(0) + 16, smallFr(v), { size: 11.5 }); lastX = x; }
  }
  g += `<defs><clipPath id="${id}-c"><rect x="${PL - 2}" y="${PT - 6}" width="${n1(Wp + 4)}" height="${n1(Hp + 8)}"/></clipPath></defs><g clip-path="url(#${id}-c)">${c}</g>`;
  if (anyEff && anyTot) g += label(PL + Wp, PT + Hp + 22, 'trait plein : contraintes effectives ; pointillé : totales', { anchor: 'end', size: 11.5, italic: true });
  return { svg: svgWrap(PL + Wp + 24, PT + Hp + (anyEff && anyTot ? 30 : 14), g, { title: 'Cercles de Mohr' }), legend: f.legende || '' };
}

// ================================================================ svg brut
function figSvg(f) {
  let s = String(f.svg || '').trim();
  if (!/^<svg[\s>]/i.test(s) || !/<\/svg>\s*$/i.test(s)) throw new Error('svg : chaîne <svg …>…</svg> attendue');
  s = s.replace(/<script[\s\S]*?<\/script>/gi, '').replace(/\son[a-z]+\s*=\s*("[^"]*"|'[^']*')/gi, '').replace(/<foreignObject[\s\S]*?<\/foreignObject>/gi, '');
  if (!/class="/.test(s.slice(0, s.indexOf('>')))) s = s.replace(/^<svg/i, '<svg class="raw"');
  if (!/xmlns=/.test(s.slice(0, s.indexOf('>')))) s = s.replace(/^<svg/i, '<svg xmlns="http://www.w3.org/2000/svg"');
  return { svg: s, legend: f.legende || '' };
}

// ================================================================ aiguillage
// Renvoie { svg, legend, warn: [] } ; pour une image : { img: chemin, legend }.
function renderFigure(f) {
  if (!f || typeof f !== 'object') throw new Error('figure : objet attendu');
  const warn = [];
  let r;
  switch (f.type) {
    case 'profil': r = figProfil(f, warn); break;
    case 'courbe': r = figCourbe(f, warn); break;
    case 'phases': r = figPhases(f, warn); break;
    case 'mohr_sol': r = figMohrSol(f, warn); break;
    case 'svg': r = figSvg(f); break;
    case 'image':
      if (!f.src || typeof f.src !== 'string') throw new Error('image : « src » manquant');
      r = { img: f.src, legend: f.legende || '' };
      break;
    default: throw new Error(`type de figure inconnu « ${f.type} » (attendus : profil, courbe, phases, mohr_sol, image, svg)`);
  }
  r.warn = warn;
  return r;
}

return { figProfil, figCourbe, figPhases, figMohrSol, renderFigure };
})();
;{
  'use strict';

  // ================================================================ données
  let DATA;
  try {
    DATA = window.__MS_DATA || JSON.parse(document.getElementById('ms-data').textContent);
  } catch (e) {
    DATA = { chapters: [], refs: [], ex: [], img: {} };
  }
  const EX = DATA.ex || [];
  const EXI = new Map(EX.map((e) => [e.id, e]));
  const CHAPS = DATA.chapters || [];
  const CHI = new Map(CHAPS.map((c) => [c.n, c]));
  const STOP_CHAP = new Map();
  for (const c of CHAPS) for (const s of c.stops) STOP_CHAP.set(s, c.n);
  const CARDS = [];
  for (const e of EX) (e.ca || []).forEach((c, i) => CARDS.push({ id: `${e.id}#${i}`, ex: e, r: c[0], v: c[1] }));
  const CARDI = new Map(CARDS.map((c) => [c.id, c]));
  const PROV = { cours: 'Cours', td: 'TD', devoir: 'Devoir', examen: 'Examen' };
  const NIV_PL = [['', 'Tous niveaux'], ['cours', 'Cours'], ['td', 'TD'], ['devoir', 'Devoirs'], ['examen', 'Examens']];
  const GRP_PL = [['', 'Toutes origines'], ['UFR SI', 'UFR SI'], ['USTHB', 'USTHB'], ["Solutions d'examens", "Solutions d'examens"]];
  const CH_SHORT = { 0: 'Introduction à la géotechnique', 1: 'Propriétés physiques et classification', 2: 'Compactage', 3: "L'eau dans les sols", 4: 'Contraintes dans les sols', 5: 'Consolidation et tassements', 6: 'Résistance au cisaillement' };
  const DAY = 86400000;

  // ================================================================ état (localStorage, facultatif)
  const KEY = 'mecasol-revision-v1';
  const DEF = () => ({ seen: {}, ex: {}, stop: {}, defi: {}, cards: {}, carnet: {}, open: {}, last: null, theme: '', f: { ch: 0, niv: '', grp: '', st: '', q: '' }, exam: null, exams: [], site: { h: 5, zw: 2, zm: 8, ct: 0 } });
  let S = DEF();
  try {
    const raw = localStorage.getItem(KEY);
    if (raw) S = Object.assign(DEF(), JSON.parse(raw));
  } catch (e) { /* page utilisable sans stockage */ }
  for (const k of Object.keys(DEF())) if (S[k] === undefined || (S[k] === null && k !== 'last' && k !== 'exam')) S[k] = DEF()[k];
  S.f = Object.assign(DEF().f, S.f || {});
  function save() {
    try { localStorage.setItem(KEY, JSON.stringify(S)); } catch (e) { /* quota ou mode privé */ }
  }

  // ================================================================ utilitaires
  const $ = (sel, root = document) => root.querySelector(sel);
  const $$ = (sel, root = document) => Array.from(root.querySelectorAll(sel));
  const esc = (s) => String(s ?? '').replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;').replace(/"/g, '&quot;');
  const strip = (h) => String(h || '').replace(/<[^>]+>/g, ' ').replace(/&lt;/g, '<').replace(/&gt;/g, '>').replace(/&quot;/g, '"').replace(/&#39;/g, "'").replace(/&amp;/g, '&');
  const cssq = (s) => String(s).replace(/["\\]/g, '\\$&');
  const norm = (s) => String(s || '').normalize('NFD').replace(/[\u0300-\u036f]/g, '').toLowerCase();
  const pct = (a, b) => (b ? Math.round((100 * a) / b) : 0);
  const now = () => Date.now();
  const shuffle = (a) => { for (let i = a.length - 1; i > 0; i--) { const j = Math.floor(Math.random() * (i + 1)); [a[i], a[j]] = [a[j], a[i]]; } return a; };
  const mmss = (ms) => { const neg = ms < 0; const t = Math.round(Math.abs(ms) / 1000); const m = Math.floor(t / 60), s = t % 60; return `${neg ? '−' : ''}${m}:${String(s).padStart(2, '0')}`; };
  const plural = (n, w) => `${n} ${w}${n > 1 ? 's' : ''}`;
  const chName = (n) => { const c = CHI.get(n); return c ? c.title : CH_SHORT[n] || `Chapitre ${n}`; };
  const chShort = (n) => CH_SHORT[n] || chName(n);

  // ================================================================ maths (KaTeX à l'affichage)
  const KX = typeof window.katex !== 'undefined';
  if (KX) document.documentElement.classList.add('kx');
  function tex1(el) {
    if (el.dataset.k) return;
    el.dataset.k = '1';
    try {
      window.katex.render(el.textContent, el, { displayMode: el.classList.contains('d'), throwOnError: false, strict: 'ignore' });
      if (!el.classList.contains('d') && el.textContent.length > 90 && el.offsetWidth > (el.closest('p, li, td, div') || el).clientWidth) el.classList.add('wide');
    } catch (e) { el.classList.add('tex-err'); }
  }
  const IO = KX && 'IntersectionObserver' in window
    ? new IntersectionObserver((ens) => { for (const en of ens) if (en.isIntersecting) { IO.unobserve(en.target); tex1(en.target); } }, { rootMargin: '900px 0px' })
    : null;
  function typeset(root) {
    if (!KX || !root) return;
    for (const el of $$('.tex:not([data-k])', root)) { if (IO) IO.observe(el); else tex1(el); }
  }
  function typesetNow(root) { if (KX && root) $$('.tex:not([data-k])', root).forEach(tex1); }
  // KaTeX direct (labos)
  function kx(tex, display = false) {
    if (!KX) return esc(tex);
    try { return window.katex.renderToString(tex, { displayMode: display, throwOnError: false, strict: 'ignore' }); } catch (e) { return esc(tex); }
  }
  function images(root) {
    for (const im of $$('img[data-img]:not([src])', root)) {
      const u = DATA.img && DATA.img[im.dataset.img];
      if (u) { im.src = u; im.decoding = 'async'; }
    }
  }
  function nbsp(root) {
    const w = document.createTreeWalker(root, NodeFilter.SHOW_TEXT); let n;
    while ((n = w.nextNode())) { const t = n.nodeValue; if (/ [:;?!»%]|« /.test(t) && !n.parentElement.closest('.tex, .katex, textarea, code, svg')) n.nodeValue = t.replace(/ (?=[:;?!»%])/g, '\u00a0').replace(/« /g, '«\u00a0'); }
  }
  function post(root) { nbsp(root); images(root); typeset(root); }

  // ================================================================ maîtrise et paliers
  const byPC = (n) => EX.filter((e) => e.pc === n);
  function mastery(n) {
    const c = CHI.get(n);
    const stops = c ? c.stops : [];
    const exs = byPC(n);
    const defis = exs.filter((e) => e.df);
    const sOk = stops.filter((s) => S.stop[s] === 'ok').length;
    const eOk = exs.filter((e) => S.ex[e.id] === 'ok').length;
    const dOk = defis.filter((e) => S.defi[e.id] && S.defi[e.id].ok).length;
    const tot = stops.length + exs.length + defis.length;
    return { sOk, sN: stops.length, eOk, eN: exs.length, dOk, dN: defis.length, p: tot ? (sOk + eOk + dOk) / tot : 0 };
  }
  function unlocked(n) {
    if (n <= 1 || S.open[n]) return true;
    return mastery(n - 1).p >= 0.8;
  }

  // ================================================================ carnet d'erreurs
  function addCarnet(type, ref) {
    S.carnet[`${type}:${ref}`] = { type, ref, t: now(), done: false };
    save();
  }
  function doneCarnet(type, ref) {
    const k = `${type}:${ref}`;
    if (S.carnet[k]) { S.carnet[k].done = true; save(); }
  }
  const carnetOpen = () => Object.values(S.carnet).filter((c) => !c.done);

  // ================================================================ icônes
  const I = (d) => `<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true">${d}</svg>`;
  const ICO = {
    home: I('<path d="M3 11l9-7 9 7"/><path d="M5 10v10h14V10"/>'),
    book: I('<path d="M4 5a2 2 0 012-2h13v16H6a2 2 0 00-2 2z"/><path d="M4 21V5"/><path d="M8 7h7"/>'),
    list: I('<path d="M9 6h11M9 12h11M9 18h11"/><path d="M4 6h.01M4 12h.01M4 18h.01"/>'),
    cards: I('<rect x="3" y="6" width="14" height="14" rx="2"/><path d="M7 3h12a2 2 0 012 2v12"/>'),
    bolt: I('<path d="M13 2L4 14h7l-1 8 9-12h-7z"/>'),
    note: I('<path d="M6 3h11l3 3v15H6z"/><path d="M9 9h7M9 13h7M9 17h4"/>'),
    clock: I('<circle cx="12" cy="13" r="8"/><path d="M12 9v4l3 2"/><path d="M9 2h6"/>'),
    sigma: I('<path d="M18 4H6l7 8-7 8h12"/>'),
    lab: I('<path d="M9 3h6M10 3v6l-5 9a2 2 0 002 3h10a2 2 0 002-3l-5-9V3"/><path d="M7.5 15h9"/>'),
    fiche: I('<path d="M6 3h9l4 4v14H6z"/><path d="M15 3v4h4"/><path d="M9 11h7M9 14.5h7M9 18h4"/>'),
    flask: I('<path d="M4 20h16"/><path d="M6 20V9h4v11M14 20V5h4v15"/><path d="M6 13h4M14 9h4M14 13h4"/>'),
  };
  const SIDE = [['accueil', 'Accueil', 'home'], ['fiches', 'Fiches', 'fiche'], ['cours', 'Cours', 'book'], ['exercices', 'Exercices', 'list'], ['labo', 'Labos', 'lab'], ['essais', 'Essais', 'flask'], ['cartes', 'Cartes', 'cards'], ['defis', 'Défis', 'bolt'], ['carnet', "Carnet d'erreurs", 'note'], ['examen', 'Examen blanc', 'clock'], ['formulaire', 'Formulaire', 'sigma']];
  const BOTTOM = [['accueil', 'Accueil', 'home'], ['fiches', 'Fiches', 'fiche'], ['cours', 'Cours', 'book'], ['exercices', 'Exercices', 'list'], ['labo', 'Labos', 'lab'], ['cartes', 'Cartes', 'cards'], ['defis', 'Défis', 'bolt']];
  function drawNav() {
    $('.side').innerHTML = `<div class="side-n">${SIDE.map(([k, l, i]) => `<a href="#${k}" data-nav="${k}">${ICO[i]}<span>${l}</span></a>`).join('')}</div><div class="side-log" id="side-log" aria-label="Chapitres"></div>`;
    $('.bottom').innerHTML = BOTTOM.map(([k, l, i]) => `<a href="#${k}" data-nav="${k}">${ICO[i]}<span>${l}</span></a>`).join('');
  }
  function markNav(view) {
    const map = { ex: 'exercices', chap: 'cours', essai: 'essais', fiche: 'fiches' };
    const k = map[view] || (String(view).startsWith('labo') ? 'labo' : view);
    for (const a of $$('.side-n a')) a.classList.toggle('on', a.dataset.nav === k);
    for (const a of $$('.bottom a')) a.classList.toggle('on', a.dataset.nav === k || (k === 'essais' && a.dataset.nav === 'labo'));
  }

  // ================================================================ thème
  function applyTheme() {
    const t = S.theme || '';
    if (t) document.documentElement.dataset.theme = t; else delete document.documentElement.dataset.theme;
    const b = $('.theme-btn');
    if (b) { b.textContent = t === 'light' ? 'Jour' : t === 'dark' ? 'Nuit' : 'Auto'; b.setAttribute('aria-label', `Thème : ${t === 'light' ? 'clair' : t === 'dark' ? 'sombre' : 'automatique'}. Changer`); }
  }

  // ================================================================ visionneuse d'images (documents originaux)
  const LB = document.getElementById('lightbox');
  function openLightbox(src, alt) {
    if (!LB || !src) return;
    const im = $('img', LB);
    im.src = src; im.alt = alt || '';
    LB.classList.remove('zoom');
    LB.hidden = false;
    document.documentElement.classList.add('lb-open');
    $('.lb-close', LB).focus();
  }
  function closeLightbox() {
    if (!LB || LB.hidden) return;
    LB.hidden = true;
    document.documentElement.classList.remove('lb-open');
  }
  if (LB) {
    LB.addEventListener('click', (ev) => {
      if (ev.target.closest('.lb-close')) { closeLightbox(); return; }
      if (ev.target.tagName === 'IMG') LB.classList.toggle('zoom');
      else if (ev.target === LB || ev.target.classList.contains('lb-body')) closeLightbox();
    });
    document.addEventListener('keydown', (ev) => { if (ev.key === 'Escape') closeLightbox(); });
  }

  // ================================================================ routage
  const main = $('#main');
  let TICK = null;
  const clearTick = () => { if (TICK) { clearInterval(TICK); TICK = null; } };
  function parseHash() {
    const h = decodeURIComponent(location.hash.replace(/^#/, '')) || 'accueil';
    const [p, qs] = h.split('?');
    const params = new URLSearchParams(qs || '');
    if (p.startsWith('ex-')) return { view: 'ex', id: p.slice(3), params };
    if (p.startsWith('cours-')) return { view: 'chap', id: p.slice(6), params };
    if (p.startsWith('fiche-')) return { view: 'fiche', id: p.slice(6), params };
    if (p.startsWith('essai-')) return { view: 'essai', id: p.slice(6), params };
    if (p === 'corriges') return { view: 'exercices', params };
    return { view: p || 'accueil', params };
  }
  const VIEWS = {};
  function route() {
    clearTick();
    closeLightbox();
    const r = parseHash();
    const fn = VIEWS[r.view] || VIEWS.accueil;
    let html;
    try { html = fn(r); } catch (e) { html = `<div class="err-box">Cette page n'a pas pu s'afficher (${esc(e.message)}).</div><p><a href="#accueil">Retour à l'accueil</a></p>`; }
    const pc = pageCh(r);
    if (pc === null || pc === undefined || Number.isNaN(pc)) delete document.body.dataset.ch; else document.body.dataset.ch = pc;
    main.innerHTML = `<div class="w v-${esc(r.view.split('-')[0])}">${html}</div>`;
    try { sideLog(r.view === 'chap' ? pc : -1); } catch (e) { /* rien */ }
    try { post(main); } catch (e) { /* rien */ }
    try { if (fn.after) fn.after(r); } catch (e) { main.insertAdjacentHTML('beforeend', `<div class="err-box">Erreur d'affichage (${esc(e.message)}).</div>`); }
    markNav(VIEWS[r.view] ? r.view : 'accueil');
    if (!(r.params && (r.params.get('stop') || r.params.get('sec')))) window.scrollTo(0, 0);
  }
  window.addEventListener('hashchange', route);
  const rerender = () => route();

  const two = (n) => String(n).padStart(2, '0');
  function globalProgress() {
    let a = 0, t = 0;
    for (const c of CHAPS) { const m = mastery(c.n); a += m.sOk + m.eOk + m.dOk; t += m.sN + m.eN + m.dN; }
    return { a, t, p: t ? a / t : 0 };
  }
  function nextExercise() {
    for (const c of CHAPS) {
      if (!unlocked(c.n)) continue;
      const e = byPC(c.n).find((x) => S.ex[x.id] !== 'ok');
      if (e) return e;
    }
    return EX.find((x) => S.ex[x.id] !== 'ok') || null;
  }

  // ================================================================ coupe de terrain manipulable (accueil)
  // Profil type : terre végétale, sable, argile normalement consolidée, marne ; remblai de crête 12 m, talus 3/2.
  const SITE = {
    c: [
      { nom: 'Terre végétale', ep: 0.4, g: 17, gsat: 19, t: 0 },
      { nom: 'Sable', ep: 4.6, g: 18, gsat: 20, t: 1 },
      { nom: 'Argile', ep: 6, g: 17.5, gsat: 17.5, t: 5, Cc: 0.32, e0: 1.05 },
      { nom: 'Marne', ep: 3, g: 21, gsat: 21, t: 6 },
    ],
    gr: 20, b: 6, talus: 1.5, gw: 10,
    lim: { h: [0, 7, 0.1], zw: [0.5, 5, 0.1], zm: [0.5, 13.5, 0.1] },
  };
  const SITE_H = SITE.c.reduce((a, c) => a + c.ep, 0);
  // Δσ sous l'axe d'un remblai trapézoïdal (Osterberg, deux moitiés) ; h hauteur (m), z profondeur (m)
  function siteDs(h, z) {
    const q = SITE.gr * h, a = SITE.talus * h, b = SITE.b;
    if (h <= 0) return 0;
    if (z <= 1e-6) return q;
    const a2 = Math.atan(b / z), a1 = Math.atan((a + b) / z) - a2;
    return (2 * q / Math.PI) * (((a + b) / a) * (a1 + a2) - (b / a) * a2);
  }
  const inClay = (z) => z > 5 + 1e-9 && z < 11 - 1e-9;
  // état en un point : ct = court terme (l'argile n'a pas encore drainé)
  function siteAt(st, z, P) {
    P = P || SolSolve.profil(SITE.c, st.zw, 0, SITE.gw);
    const s0 = P.sigma(z), u0 = P.u(z), ds = siteDs(st.h, z), du = st.ct && inClay(z) ? ds : 0;
    return { s: s0 + ds, u: u0 + du, sp: s0 + ds - u0 - du, s0, u0, ds, du };
  }
  function siteTass(st) { // tassement final de l'argile (m), 12 sous-couches
    const P = SolSolve.profil(SITE.c, st.zw, 0, SITE.gw), A = SITE.c[2], n = 12, dz = A.ep / n;
    let s = 0;
    for (let i = 0; i < n; i++) { const z = 5 + (i + 0.5) * dz, e0 = P.sigma(z) - P.u(z); s += (A.Cc / (1 + A.e0)) * dz * Math.log10((e0 + siteDs(st.h, z)) / e0); }
    return s;
  }
  const siteNow = () => { const d = { h: 5, zw: 2, zm: 8, ct: 0 }; const s = Object.assign(d, S.site || {}); for (const k of ['h', 'zw', 'zm']) { const [a, b] = SITE.lim[k]; s[k] = Math.min(b, Math.max(a, +s[k] || 0)); } S.site = s; return s; };
  const SITE_TAGS = [[0, 'Introduction'], [1, 'Propriétés'], [2, 'Compactage'], [3, 'L\'eau'], [4, 'Contraintes'], [5, 'Consolidation'], [6, 'Cisaillement']];
  function siteHtml() {
    const s = siteNow();
    const ctl = (k, lab, u) => `<label class="site-c"><span>${lab}<b id="sv-${k}"></b></span><input type="range" id="sr-${k}" min="${SITE.lim[k][0]}" max="${SITE.lim[k][1]}" step="${SITE.lim[k][2]}" value="${s[k]}" aria-label="${lab} (${u})"></label>`;
    return `<section class="site bleed" aria-label="Coupe de terrain manipulable">
      <div class="site-t"><h1>Mécanique des sols</h1><p>Monte le remblai, déplace la nappe, descends le point M : les contraintes suivent.</p></div>
      <div class="site-f" id="site-f"></div><div class="site-eq" id="site-eq" aria-live="off"></div>
      <div class="site-b"><div class="site-ctl">${ctl('h', 'Hauteur du remblai', 'm')}${ctl('zw', 'Profondeur de la nappe', 'm')}${ctl('zm', 'Profondeur du point M', 'm')}
        <div class="seg" role="group" aria-label="Moment du calcul"><button type="button" class="chip" data-act="site-ct" data-v="0">Après consolidation</button><button type="button" class="chip" data-act="site-ct" data-v="1">Juste après le remblai</button></div></div>
      <div class="site-r"><div class="site-kv" id="site-kv"></div><p id="site-say" class="site-say" role="status"></p><p class="site-n">Profil d'exemple. Le tassement est dessiné quatre fois plus grand que calculé.</p></div></div></section>`;
  }
  let SITEV = null; // nœuds et repères du dessin en cours
  function siteBuild() {
    const box = $('#site-f'); if (!box) return;
    const W = Math.max(320, Math.round(box.clientWidth)), wide = W >= 860;
    const plotW = wide ? 300 : Math.round(W * 0.40), secW = W - plotW, sz = wide ? 21 : 17;
    const G = wide ? 206 : Math.round(7 * sz + 34), H = G + SITE_H * sz + 1;
    const sx = wide ? Math.min(19, (secW - 30) / 42) : (secW - 14) / 27, xc = wide ? secW * 0.665 : secW * 0.5;
    const X = (m) => xc + m * sx, Y = (z) => G + z * sz;
    const smax = 460, px0 = secW + (wide ? 34 : 14), pw = plotW - (wide ? 62 : 24), PX = (v) => px0 + (v / smax) * pw;
    const pat = [0, 1, 2, 3, 5, 6].map((t) => `<pattern id="sp${t}" patternUnits="userSpaceOnUse" width="${wide ? 230 : 170}" height="${wide ? 230 : 170}"><image href="${TEX[t]}" width="${wide ? 230 : 170}" height="${wide ? 230 : 170}" preserveAspectRatio="none"/></pattern>`).join('');
    let s = `<svg class="site-svg" viewBox="0 0 ${W} ${H}" width="${W}" height="${H}" role="img" aria-label="Coupe : remblai, terre végétale, sable, argile, marne, avec la nappe et le diagramme des contraintes"><defs>${pat}<clipPath id="sc-sec"><rect x="0" y="0" width="${secW}" height="${H}"/></clipPath><linearGradient id="sg" x1="0" x2="1"><stop offset="0" stop-color="#1a120b" stop-opacity=".0"/><stop offset="1" stop-color="#1a120b" stop-opacity=".22"/></linearGradient></defs>`;
    s += `<g clip-path="url(#sc-sec)"><path id="s-emb" fill="url(#sp2)"/><path id="s-emb2" class="s-lift"/>`;
    s += '<path id="s-l0" fill="url(#sp0)"/><path id="s-l1" fill="url(#sp1)"/><path id="s-w" fill="url(#sp3)"/><path id="s-l2" fill="url(#sp5)"/><path id="s-l3" fill="url(#sp6)"/>';
    s += `<rect class="s-night" x="0" y="0" width="${secW}" height="${H}"/><path id="s-if" class="s-if"/><path id="s-gl" class="s-gl"/>`;
    s += '<path id="s-slip" class="s-slip"/><path id="s-wl" class="s-wl"/>';
    s += `<path id="s-ax" class="s-ax"/></g>`;
    // diagramme : u, σ′ et σ sur la même échelle de profondeur
    s += `<rect class="s-pbg" x="${secW}" y="${wide ? 0 : G - 34}" width="${plotW}" height="${wide ? H : H - G + 34}"/>`;
    s += [5, 11].map((z) => `<path class="s-pg" d="M${secW} ${Y(z)}H${W}"/>`).join('') + `<path class="s-gl" d="M${secW} ${G}H${W}"/>`;
    const tk = wide ? [0, 100, 200, 300, 400] : [0, 200, 400];
    s += tk.map((v) => `<path class="s-pt" d="M${PX(v)} ${G - 5}V${G}"/><text class="s-tx" x="${PX(v)}" y="${G - 10}" text-anchor="middle">${v}</text>`).join('') + `<text class="s-tx" x="${wide ? PX(0) : W - 6}" y="${G - 26}" text-anchor="${wide ? 'start' : 'end'}">${wide ? 'Contraintes verticales sous l\'axe (kPa)' : 'kPa'}</text>`;
    s += '<path id="s-pu" class="s-pu"/><path id="s-pp" class="s-pp"/><path id="s-ps" class="s-ps"/><path id="s-pul" class="s-pul"/>';
    s += '<path id="s-mh" class="s-mh"/><path id="s-m1" class="s-m1"/><path id="s-m2" class="s-m2"/><text id="s-t1" class="s-tb s-tu" text-anchor="middle"></text><text id="s-t2" class="s-tb s-tp" text-anchor="middle"></text>';
    // profondeurs
    const dz = wide ? [0, 2, 4, 6, 8, 10, 12, 14] : [0, 5, 10];
    s += dz.map((z) => `<text class="s-dz" x="8" y="${Y(z) + (z >= 14 ? -4 : z ? 4 : 13)}">${z ? z : wide ? '0 m' : '0'}</text>`).join('');
    // poignées
    s += `<g id="s-hh" class="s-h" data-k="h" tabindex="-1"><circle r="24" class="hit"/><circle r="12"/><path d="M0 -6l3.6 4h-7.2zM0 6l3.6-4h-7.2z"/></g>`;
    s += `<g id="s-hw" class="s-h s-hw" data-k="zw" tabindex="-1"><circle r="24" class="hit" cy="-8"/><path class="nap" d="M-13 -19H13L0 0Z"/><path class="nap2" d="M-9 5h18M-5 9.5h10"/></g>`;
    s += `<g id="s-hm" class="s-h" data-k="zm" tabindex="-1"><circle r="24" class="hit"/><circle r="12"/><text y="4.6" text-anchor="middle">M</text></g>`;
    s += `<g id="s-tags"></g></svg>`;
    box.innerHTML = s;
    SITEV = { W, H, G, sz, sx, xc, X, Y, PX, secW, plotW, wide, n: Object.fromEntries($$('[id]', box).map((e) => [e.id, e])) };
    const svg = $('svg', box); let drag = null;
    const zAt = (ev) => { const r = svg.getBoundingClientRect(); return ((ev.clientY - r.top) * (H / r.height) - G) / sz; };
    svg.addEventListener('pointerdown', (ev) => { const g = ev.target.closest('.s-h'); if (!g) return; drag = { k: g.dataset.k, off: zAt(ev) - siteZ(g.dataset.k) }; svg.setPointerCapture(ev.pointerId); ev.preventDefault(); });
    svg.addEventListener('touchstart', (ev) => { if (ev.target.closest('.s-h')) ev.preventDefault(); }, { passive: false }); // iPhone : la poignée ne fait pas défiler la page
    svg.addEventListener('pointermove', (ev) => { if (!drag) return; const z = zAt(ev) - drag.off; siteSet(drag.k, drag.k === 'h' ? -z : z); });
    const end = () => { if (drag) { drag = null; save(); } };
    svg.addEventListener('pointerup', end); svg.addEventListener('pointercancel', end);
    siteUpd();
  }
  const siteZ = (k) => (k === 'h' ? -S.site.h : S.site[k]);
  function siteSet(k, v) {
    const [a, b, st] = SITE.lim[k]; v = Math.min(b, Math.max(a, Math.round(v / st) * st));
    if (Math.abs(v - S.site[k]) < 1e-6) return;
    S.site[k] = +v.toFixed(2); siteUpd();
  }
  function siteUpd() {
    const V = SITEV, st = S.site; if (!V || !V.n['s-emb'] || !V.n['s-emb'].isConnected) return;
    const { X, Y, PX, G, H, W, secW, xc, sx, sz, wide, n } = V, r1 = (v) => v.toFixed(1), set = (id, d) => n[id].setAttribute('d', d);
    const P = SolSolve.profil(SITE.c, st.zw, 0, SITE.gw), sf = siteTass(st), s = st.ct ? 0 : sf, EX5 = 4; // tassement dessiné ×4
    const bw = 11, bell = (m) => Math.exp(-(m * m) / (2 * bw * bw)), dy = (m, k) => s * EX5 * sz * bell(m) * k;
    const xs = []; for (let i = 0; i <= 48; i++) xs.push((secW * i) / 48);
    // k : part du tassement transmise (1 au-dessus de l'argile, 0 à sa base)
    const edge = (z, k) => xs.map((x) => [x, Y(z) + dy((x - xc) / sx, k)]);
    const band = (a, b) => 'M' + a.map((p) => r1(p[0]) + ' ' + r1(p[1])).join('L') + 'L' + b.slice().reverse().map((p) => r1(p[0]) + ' ' + r1(p[1])).join('L') + 'Z';
    const line = (a) => 'M' + a.map((p) => r1(p[0]) + ' ' + r1(p[1])).join('L');
    const e0 = edge(0, 1), e1 = edge(0.4, 1), e2 = edge(5, 1), e3 = edge(11, 0), e4 = [[0, H], [secW, H]], ew = xs.map((x) => [x, Math.min(Y(st.zw), Y(5) + dy((x - xc) / sx, 1))]);
    set('s-l0', band(e0, e1)); set('s-l1', band(e1, e2)); set('s-w', band(ew.map((p, i) => [p[0], Math.max(p[1], e1[i][1])]), e2)); set('s-l2', band(e2, e3)); set('s-l3', band(e3, e4));
    set('s-if', line(e1) + line(e2) + line(e3)); set('s-gl', line(e0)); set('s-wl', `M0 ${r1(Y(st.zw))}H${secW}`);
    // remblai posé sur le terrain tassé
    const h = st.h, a = SITE.talus * h, b = SITE.b, base = (m) => Y(0) + dy(m, 1), top = (m) => Y(-h) + dy(m, 1);
    if (h > 0.05) {
      const pts = [[-b - a, base(-b - a)]]; for (const m of [-b, -b / 2, 0, b / 2, b]) pts.push([m, top(m)]); pts.push([b + a, base(b + a)]);
      for (let i = 0; i <= 20; i++) { const m = b + a - (2 * (b + a) * i) / 20; pts.push([m, base(m)]); }
      set('s-emb', 'M' + pts.map((p) => r1(X(p[0])) + ' ' + r1(p[1])).join('L') + 'Z');
      let lf = 'M' + pts.slice(0, 7).map((p) => r1(X(p[0])) + ' ' + r1(p[1])).join('L');
      for (let z = 1; z < h - 0.2; z += 1) { const m = b + SITE.talus * (h - z); lf += `M${r1(X(-m))} ${r1(base(-m) - z * sz)}Q${r1(X(0))} ${r1(base(0) - z * sz)} ${r1(X(m))} ${r1(base(m) - z * sz)}`; }
      set('s-emb2', lf);
    } else { set('s-emb', ''); set('s-emb2', ''); }
    // cercle de glissement possible côté droit
    if (h > 1.5) { const x0 = X(b * 0.35), y0 = top(b * 0.35), x1 = X(b + a + 3), y1 = base(b + a + 3), R = Math.hypot(x1 - x0, y1 - y0) * 0.62; set('s-slip', `M${r1(x0)} ${r1(y0)}A${r1(R)} ${r1(R)} 0 0 0 ${r1(x1)} ${r1(y1)}`); } else set('s-slip', '');
    set('s-ax', `M${r1(xc)} ${r1(top(0))}V${H}`);
    // diagrammes
    const Z = [0, 0.4, st.zw]; for (let z = 0.5; z <= 14; z += 0.5) Z.push(z); Z.push(5 - 1e-6, 5 + 1e-6, 11 - 1e-6, 11 + 1e-6); Z.sort((p, q) => p - q);
    const L = Z.map((z) => { const v = siteAt(st, z, P); return [z, v.s, v.u]; });
    const us = L.map((p) => `${r1(PX(p[2]))} ${r1(Y(p[0]))}`), ss = L.map((p) => `${r1(PX(p[1]))} ${r1(Y(p[0]))}`);
    set('s-pu', `M${r1(PX(0))} ${r1(Y(0))}L${us.join('L')}L${r1(PX(0))} ${r1(Y(14))}Z`); set('s-pp', `M${us.join('L')}L${ss.slice().reverse().join('L')}Z`); set('s-ps', 'M' + ss.join('L')); set('s-pul', 'M' + us.join('L'));
    const M = siteAt(st, st.zm, P), ym = Y(st.zm), up = st.zm < 12.2 ? 1 : -1;
    set('s-mh', `M${r1(xc)} ${r1(ym)}H${W}`); set('s-m1', M.u > 0 ? `M${r1(PX(0))} ${r1(ym)}H${r1(PX(M.u))}` : ''); set('s-m2', `M${r1(PX(M.u))} ${r1(ym)}H${r1(PX(M.s))}`);
    const lab = (id, x, t, show) => { const e = n[id]; e.textContent = show ? t : ''; e.setAttribute('x', r1(x)); e.setAttribute('y', r1(ym + (up > 0 ? 17 : -8))); };
    lab('s-t1', (PX(0) + PX(M.u)) / 2, 'u', PX(M.u) - PX(0) > 12); lab('s-t2', (PX(M.u) + PX(M.s)) / 2, 'σ′', PX(M.s) - PX(M.u) > 14);
    n['s-hh'].setAttribute('transform', `translate(${r1(xc)} ${r1(top(0) - (h < 0.6 ? 16 : 0))})`);
    n['s-hw'].setAttribute('transform', `translate(${r1(wide ? 74 : 40)} ${r1(Y(st.zw))})`);
    n['s-hm'].setAttribute('transform', `translate(${r1(xc)} ${r1(ym)})`);
    // chapitres, là où ils se jouent sur le chantier
    const pos = wide
      ? [[150, Y(0) - 15], [150, Y(Math.min(st.zw, 2.6) > 1.4 ? 1.1 : 3.6)], [xc + 4.6 * sx, h > 1.4 ? top(4) + Math.min(h * sz * 0.5, 44) : Y(0) - 15], [150, Y(st.zw) + 20], [xc - 6.4 * sx, Y(6.6)], [150, Y(8.6)], [Math.min(X(b + a + 3) - 10, secW - 122), Y(h > 1.5 ? 1.5 : 1.5)]]
      : [[17, Y(0) - 56], [secW - 20, Y(1.1)], [xc + 3.4 * sx, h > 2 ? top(3) + h * sz * 0.55 : Y(0) - 16], [22, Y(st.zw) + 24], [xc - 5 * sx, Y(6.4)], [secW - 20, Y(9.6)], [secW - 20, Y(3.6)]];
    n['s-tags'].innerHTML = SITE_TAGS.map(([k, t], i) => { const [x, y] = pos[i]; const w = wide ? t.length * 7.7 + 42 : 26; return `<a class="s-tag" href="#cours-ch${k}" data-ch="${k}" aria-label="Chapitre ${k} : ${esc(t)}" transform="translate(${r1(x)} ${r1(y)})">${wide ? '' : '<circle r="21" class="hit"/>'}<rect x="${wide ? -13 : -13}" y="-13" width="${w}" height="26" rx="13"/><circle class="s-dot" r="10"/><text class="s-tn" y="4.4" text-anchor="middle">${k}</text>${wide ? `<text x="16" y="4.6">${esc(t)}</text>` : ''}</a>`; }).join('');
    // valeurs
    const f = (v, d) => nf(v, d);
    for (const k of ['h', 'zw', 'zm']) { const b0 = $(`#sv-${k}`), i0 = $(`#sr-${k}`); if (b0) b0.textContent = `${f(st[k], 1)} m`; if (i0 && +i0.value !== st[k]) i0.value = st[k]; }
    for (const c of $$('[data-act=site-ct]')) { const on = +c.dataset.v === (st.ct ? 1 : 0); c.classList.toggle('on', on); c.setAttribute('aria-pressed', on); }
    const kv = (l, v, u, c) => `<div class="${c}"><span>${l}</span><b>${v}<small> ${u}</small></b></div>`;
    const S0 = Math.round(M.s), U0 = Math.round(M.u);
    $('#site-eq').innerHTML = `<b>σ</b><i>=</i><b class="p">σ′</b><i>+</i><b class="u">u</b><span>${S0}</span><i>=</i><span>${S0 - U0}</span><i>+</i><span>${U0} <small>kPa</small></span><em>totale</em><i></i><em>effective</em><i></i><em>eau</em>`;
    $('#site-eq').style.left = wide ? `${secW + 30}px` : '';
    $('#site-kv').innerHTML = kv('Δσ apportée par le remblai en M', f(M.ds, 0), 'kPa', 'k-s') + kv(st.ct ? 'Tassement de l\'argile à venir' : 'Tassement final de l\'argile', f(sf * 100, sf < 0.1 ? 1 : 0), 'cm', 'k-t');
    const ou = st.zm < 0.4 ? 'dans la terre végétale' : st.zm < 4.95 ? 'dans le sable' : st.zm < 5.05 ? 'au contact du sable et de l\'argile' : st.zm < 10.95 ? 'dans l\'argile' : st.zm < 11.05 ? 'au contact de l\'argile et de la marne' : 'dans la marne';
    $('#site-say').innerHTML = `M est ${ou}. ` + (st.ct && inClay(st.zm) && h > 0
      ? `L'argile n'a pas encore drainé : l'eau porte tout le remblai (Δu = Δσ = ${f(M.du, 0)} kPa) et σ′ n'a pas bougé.`
      : h > 0 ? `${st.ct ? 'Ici l\'eau s\'évacue vite : la charge du remblai est déjà passée au squelette, σ′ a augmenté de Δσ.' : 'La charge du remblai est portée par le squelette : σ′ a augmenté de Δσ, u n\'a pas changé.'}` : 'Sans remblai, σ′ vient du seul poids des terres, allégé sous la nappe par la pression de l\'eau.');
  }
  let SITERO = null;
  function siteStart() {
    siteBuild();
    for (const k of ['h', 'zw', 'zm']) { const i = $(`#sr-${k}`); if (i) { i.addEventListener('input', () => siteSet(k, +i.value)); i.addEventListener('change', save); } }
    if (SITERO) SITERO.disconnect();
    if ('ResizeObserver' in window) { let w0 = $('#site-f').clientWidth; SITERO = new ResizeObserver(() => { const b = $('#site-f'); if (b && Math.abs(b.clientWidth - w0) > 4) { w0 = b.clientWidth; siteBuild(); } }); SITERO.observe($('#site-f')); }
  }
  // ================================================================ matières de sol (une par chapitre)
  const TEX = (DATA.tex || []).map((u) => { try { const [h, b] = u.split(','); const s = atob(b), a = new Uint8Array(s.length); for (let i = 0; i < s.length; i++) a[i] = s.charCodeAt(i); return URL.createObjectURL(new Blob([a], { type: /:(.*?);/.exec(h)[1] })); } catch (e) { return u; } });
  { const st = document.createElement('style'); st.textContent = `:root{${TEX.map((u, i) => `--t${i}:url("${u}")`).join(';')}}`; document.head.appendChild(st); }
  const TERRAIN = ['terre végétale', 'sable sec', 'remblai latéritique compacté', 'sable saturé', 'limon, chaînes de forces', 'argile feuilletée', 'marne cisaillée'];
  // ================================================================ sondage : les chapitres en couches superposées
  const DL = '<svg viewBox="0 0 24 24" width="18" height="18" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true"><path d="M12 4v11M7.5 11l4.5 4.5 4.5-4.5M5 20h14"/></svg>';
  const pdfBtn = (k, lab, cls = '') => (hasPdf(k) ? `<button type="button" class="btn pdf${cls ? ' ' + cls : ''}" data-act="pdf" data-k="${k}">${DL}<span>${lab}</span><small>${pdfSize(k)}</small></button>` : '');
  function logHtml(full) {
    let h = `<div class="log${full ? ' log-f' : ''}">`;
    for (const c of CHAPS) {
      const m = mastery(c.n), open = unlocked(c.n), p = pct(m.p, 1);
      h += `<section class="lay" data-ch="${c.n}"><a class="lay-x" href="#cours-ch${c.n}" tabindex="-1" aria-hidden="true"><b>${p} %</b></a><div class="lay-b"><h3><a href="#cours-ch${c.n}"><span>${c.n}</span> ${esc(chShort(c.n))}</a></h3>`;
      if (full) h += `<p class="mut">${(c.toc || []).slice(0, 9).map((t) => t.h.replace(/^\d+(\.\d+)*\.?\s*/, '')).join(' · ')}</p>`;
      if (open) {
        h += `<div class="lay-s">${ficheA(c.n)}<a href="#cours-ch${c.n}">Leçon <small>${m.sOk}/${m.sN} STOP</small></a>${m.eN ? `<a href="#exercices?ch=${c.n}">Exercices <small>${m.eOk}/${m.eN}</small></a>` : ''}${m.dN ? `<a href="#defis?ch=${c.n}">Défis <small>${m.dOk}/${m.dN}</small></a>` : ''}${pdfBtn(`ch${c.n}`, 'Fiche en PDF', 'sm')}</div>`;
      } else h += `<p class="mut">S'ouvre à 80 % de maîtrise du chapitre ${c.n - 1}.</p><div class="lay-s">${ficheA(c.n)}<button type="button" class="btn sm" data-act="unlock" data-n="${c.n}">Ouvrir quand même</button>${pdfBtn(`ch${c.n}`, 'Fiche en PDF', 'sm')}</div>`;
      h += '</div></section>';
    }
    return h + '</div>';
  }
  function sideLog(cur) {
    const z = $('#side-log'); if (!z) return;
    z.innerHTML = CHAPS.map((c) => `<a href="#cours-ch${c.n}" data-ch="${c.n}"${c.n === cur ? ' class="on" aria-current="page"' : ''}><i></i><span>${c.n}. ${esc(SIDE_CH[c.n])}</span><small>${pct(mastery(c.n).p, 1)} %</small></a>`).join('');
  }
  const SIDE_CH = ['Introduction', 'Propriétés', 'Compactage', 'L\'eau', 'Contraintes', 'Consolidation', 'Cisaillement'];
  // chapitre auquel se rattache la page affichée (couleur et matière)
  function pageCh(r) {
    if (r.view === 'chap' || r.view === 'fiche') return +String(r.id).replace(/^ch/, '');
    if (r.view === 'essai') { const d = esDef(r.id); return d ? d.ch[0] : null; }
    if (r.view === 'ex') { const e = EXI.get(r.id); return e ? e.pc : null; }
    const l = String(r.view).startsWith('labo-') && LABI.get(r.view.slice(5));
    return l ? l.ch[l.ch.length - 1] : null;
  }

  VIEWS.accueil = () => {
    let h = siteHtml();
    const g = globalProgress(), nOk = Object.values(S.ex).filter((v) => v === 'ok').length;
    const due = dueCards(0).length, fresh = CARDS.filter((c) => !S.cards[c.id]).length, fails = carnetOpen(), nx = nextExercise();
    h += '<h2>À réviser aujourd\'hui</h2><div class="today">';
    h += `<a class="today-it" href="#cartes"><b>${due}</b><span>carte${due > 1 ? 's' : ''} à revoir${fresh ? `, ${fresh} nouvelle${fresh > 1 ? 's' : ''}` : ''}</span></a>`;
    h += `<a class="today-it" href="#carnet"><b>${fails.length}</b><span>erreur${fails.length > 1 ? 's' : ''} au carnet</span></a>`;
    h += '<a class="today-it" href="#defis"><b>2 min</b><span>un défi éclair</span></a></div>';
    if (nx) h += `<div class="cont" data-ch="${nx.pc}"><div><b>${nx.t}</b><div class="mut">Exercice suivant : ${PROV[nx.n] || nx.n}${nx.g ? ' ' + esc(nx.g) : ''}, chapitre ${nx.ch.join(', ')}, ${nx.d} min</div></div><a class="btn pri" href="#ex-${esc(nx.id)}">Ouvrir</a></div>`;
    if (S.last && S.last.hash) h += `<div class="cont alt"><div><b>${chapTxt(S.last.label)}</b><div class="mut">Dernière page ouverte</div></div><a class="btn" href="${esc(S.last.hash)}">Reprendre</a></div>`;
    h += `<div class="sec-h"><h2>Le sondage du cours</h2><span>${pct(g.p, 1)} % du cours maîtrisé, ${nOk}/${EX.length} exercices compris</span></div><p class="mut">Chaque chapitre est une couche. On descend en répondant aux points STOP, aux exercices et aux défis ; la couche suivante s'ouvre à 80 %.</p>`;
    h += logHtml(false);
    h += `<div class="sec-h"><h2>Essais de laboratoire</h2><a href="#essais">Les ${ESSAIS.length} essais et leurs fiches PDF</a></div><div class="jars">`;
    for (const e of ESSAIS) h += `<a class="jar" href="#essai-${e.k}" data-ch="${e.ch[0]}"><i>${esIcon(e, 60)}</i><span>${esc(e.t)}</span></a>`;
    h += '</div><div class="sec-h"><h2>Labos de calcul</h2><a href="#labo">Tous les labos</a></div><div class="jars">';
    for (const l of LABS) h += `<a class="jar" href="#labo-${l.k}" data-ch="${l.ch[l.ch.length - 1]}"><i>${labIcon(l.k, 60)}</i><span>${l.t}</span></a>`;
    h += '</div>';
    h += `<div class="row home-tools"><a class="btn" href="#carnet">${ICO.note}<span>Carnet d'erreurs</span></a><a class="btn" href="#examen">${ICO.clock}<span>Examen blanc</span></a><a class="btn" href="#formulaire">${ICO.sigma}<span>Formulaire</span></a></div>`;
    return h + `<p class="mut">${EX.length} corrigés, ${CARDS.length} cartes, ${EX.filter((e) => e.df).length} défis. Cours du Pr Makhaly Ba, UFR SI, L3 Génie civil${DATA.built ? `. Version du ${esc(DATA.built.split('-').reverse().join('/'))}` : ''}.</p>`;
  };
  VIEWS.accueil.after = () => siteStart();
  const chapTxt = (t) => String(t).replace(/^Planche (\d)/, 'Chapitre $1');

  VIEWS.cours = () => `<h1>Cours</h1><p class="mut">Le cours du Pr Makhaly Ba (UFR SI), de la surface vers la profondeur. Chaque chapitre se lit ici en entier, avec ses questions STOP. Pour réviser vite, ouvre sa fiche : deux pages, à lire ou à télécharger en PDF.</p>${CHAPS.length ? logHtml(true) : '<p class="empty">Le cours n\'est pas encore chargé.</p>'}`;

  VIEWS.chap = (r) => {
    const n = +String(r.id).replace(/^ch/, '');
    const c = CHI.get(n);
    if (!c) return '<p class="empty">Chapitre introuvable.</p><p><a href="#cours">Cours</a></p>';
    const open = unlocked(n), m = mastery(n);
    let h = `<header class="ch-h bleed"><div class="ch-x"></div><div class="ch-t"><p class="kicker"><a href="#cours">Cours</a> / chapitre ${n}, terrain : ${TERRAIN[n]}</p><h1>${esc(c.title)}</h1>`;
    if (c.cref) h += `<p class="src">Référence : ${esc(c.cref)}</p>`;
    h += `<div class="meta"><span class="badge acc">Maîtrise ${pct(m.p, 1)} %</span><span class="badge">${m.sOk}/${m.sN} STOP</span><span class="badge" id="mem-n" data-n="${n}"></span>${FICHES.has(n) ? `<a class="btn pri" href="#fiche-ch${n}">Fiche de révision</a>` : ''}${pdfBtn(`ch${n}`, 'Fiche en PDF')}</div></div></header>`;
    if (!open) return h + `<div class="card flat"><p>Ce chapitre s'ouvre quand le chapitre ${n - 1} atteint 80 % de maîtrise (actuellement ${pct(mastery(n - 1).p, 1)} %).</p><div class="row"><button type="button" class="btn pri" data-act="unlock" data-n="${n}">Ouvrir quand même</button><a class="btn" href="#cours-ch${n - 1}">Aller au chapitre ${n - 1}</a></div></div>`;
    S.last = { hash: `#cours-ch${n}`, label: `Chapitre ${n} : ${c.title}` }; save();
    if (c.toc && c.toc.length > 2) h += `<details class="toc"><summary>Sommaire du chapitre</summary><ul>${c.toc.map((t) => `<li><a href="#cours-ch${n}?sec=${esc(t.id)}">${t.h}</a></li>`).join('')}</ul></details>`;
    h += `<div class="lesson-w"><div class="core" aria-hidden="true"><i id="core-m"></i></div><div class="lesson">${c.html}</div></div>`;
    const own = byPC(n), others = EX.filter((e) => e.pc !== n && e.ch.includes(n));
    if (own.length) h += `<h2>Exercices corrigés du chapitre</h2><ul class="list">${own.map(exItem).join('')}</ul>`;
    if (others.length) h += `<p><a href="#exercices?ch=${n}">${plural(others.length, 'autre exercice')} ${others.length > 1 ? 'utilisent' : 'utilise'} aussi ce chapitre</a></p>`;
    const ls = LABS.filter((l) => l.ch.includes(n)), es = ESSAIS.filter((e) => (e.ch || []).includes(n));
    if (ls.length || es.length) h += `<h2>Au laboratoire</h2><div class="jars">${es.map((e) => `<a class="jar" href="#essai-${e.k}" data-ch="${e.ch[0]}"><i>${esIcon(e, 60)}</i><span>${esc(e.t)}</span></a>`).join('')}${ls.map((l) => `<a class="jar" href="#labo-${l.k}" data-ch="${n}"><i>${labIcon(l.k, 60)}</i><span>Labo ${esc(l.t)}</span></a>`).join('')}</div>`;
    if (own.length) h += `<div class="row" style="margin-top:18px"><a class="btn pri" href="#defis?ch=${n}">Défis éclair du chapitre</a><a class="btn" href="#cartes?ch=${n}">Cartes du chapitre</a></div>`;
    return h + `<div class="nextprev">${CHI.get(n - 1) ? `<a class="btn" href="#cours-ch${n - 1}">Remonter au chapitre ${n - 1}</a>` : '<span></span>'}${CHI.get(n + 1) ? `<a class="btn" href="#cours-ch${n + 1}">Descendre au chapitre ${n + 1}</a>` : '<span></span>'}</div>`;
  };

  // repère de lecture sur la carotte
  addEventListener('scroll', () => {
    const m = document.getElementById('core-m'); if (!m) return;
    const r = m.parentElement.getBoundingClientRect(), y = Math.min(r.height - 30, Math.max(0, innerHeight * 0.4 - r.top)), p = Math.round((100 * y) / Math.max(1, r.height - 30));
    m.style.transform = `translateY(${y.toFixed(0)}px)`; m.dataset.p = `${p} %`;
  }, { passive: true });

  // ================================================================ fiches de révision : une par chapitre
  const FICHES = new Map(Object.entries(DATA.fiches || {}).map(([k, v]) => [+k, v]));
  const ficheA = (n) => (FICHES.has(n) ? `<a class="fch-go" href="#fiche-ch${n}">Fiche</a>` : '');
  const fiSay = (n, s) => `${n} ${s}${n > 1 ? 's' : ''}`;
  VIEWS.fiches = () => {
    let h = '<h1>Fiches</h1><p class="mut">Une fiche par chapitre : l\'idée, les définitions, les formules, la méthode et les pièges. Lis-la, cache les réponses, récite, puis fais un exercice.</p><div class="log">';
    for (const [n, f] of FICHES) {
      const k = memFi(n).filter((m) => memKept((S.mem || {})[m.id])).length;
      h += `<section class="lay" data-ch="${n}"><a class="lay-x" href="#fiche-ch${n}" tabindex="-1" aria-hidden="true"></a><div class="lay-b"><h3><a href="#fiche-ch${n}">${n + 1 ? `<span>${n}</span> ` : ''}${f.t}</a></h3><p class="mut">${[[f.d, 'définition'], [f.f, 'formule'], [f.q, 'question']].filter((x) => x[0]).map((x) => fiSay(...x)).join(', ')}${k === memFi(n).length ? ' <span class="badge ok">retenue</span>' : ''}</p><div class="lay-s">${ficheA(n)}<a href="#cours-ch${n}">Leçon complète</a>${pdfBtn(`ch${n}`, 'PDF', 'sm')}</div></div></section>`;
    }
    return h + '</div>';
  };
  VIEWS.fiche = (r) => {
    const n = +String(r.id).replace(/^ch/, ''), f = FICHES.get(n);
    if (!f) return '<p class="empty">Fiche introuvable.</p><p><a href="#fiches">Fiches</a></p>';
    S.last = { hash: `#fiche-ch${n}`, label: `Fiche : ${f.t}` }; save();
    const near = (k, l) => (FICHES.has(k) ? `<a class="btn" href="#fiche-ch${k}">${l}</a>` : '<span></span>');
    let h = `<header class="ch-h bleed"><div class="ch-x"></div><div class="ch-t"><p class="kicker"><a href="#fiches">Fiches</a> / ${`chapitre ${n}`}</p><h1>${f.t}</h1></div></header>`;
    h += `<div class="fch-bar"><button type="button" class="btn pri" data-act="fch-cache" aria-pressed="false">Cacher pour me tester</button>${pdfBtn(`ch${n}`, 'PDF')}</div>${f.html}`;
    h += `<section class="fch-m"><h2>Apprendre par cœur</h2>${memFi(n).map((m) => `<div class="mem" id="${m.id}"></div>`).join('')}</section>`;
    h += `<div class="row" style="margin-top:22px"><a class="btn" href="#cours-ch${n}">Leçon complète</a>${byPC(n).length ? `<a class="btn" href="#exercices?ch=${n}">Exercices du chapitre</a><a class="btn" href="#cartes?ch=${n}">Cartes du chapitre</a>` : ''}</div>`;
    return h + `<div class="nextprev">${near(n - 1, `Fiche ${n - 1}`)}${near(n + 1, `Fiche ${n + 1}`)}</div>`;
  };
  VIEWS.fiche.after = () => { MM = null; for (const el of $$('.mem', main)) memPaint(el); };
  // les points d'une fiche passent dans le même entraînement que ceux de la leçon
  function memFi(n) {
    const k = `f${n}`; if (MEMC.has(k)) return MEMC.get(k);
    const f = FICHES.get(n), out = [];
    if (f) {
      const b = new DOMParser().parseFromString(f.html, 'text/html').body;
      for (const [s, t] of [['d', 'Les définitions'], ['f', 'Les formules']]) {
        const M = { id: `fi${n}-${s}`, ch: n, t, f: [], g: null, src: [], q: [] };
        for (const l of $$(`.fch-${s} .fch-l`, b)) { const e = document.createElement('div'); for (const x of Array.from($('dd', l).children)) { const p = document.createElement('p'); if (x.tagName === 'SMALL' || x.tagName === 'P') p.innerHTML = x.innerHTML; else p.appendChild(x.cloneNode(true)); e.appendChild(p); } M.f.push({ t: $('dt', l).innerHTML, k: l.dataset.k, b: s === 'd' ? 'def' : 'thm', el: e }); }
        if (M.f.length) out.push(M);
      }
    }
    MEMC.set(k, out); return out;
  }
  // ================================================================ téléchargement des PDF (fiches et essais)
  const PDFS = DATA.pdf || {};
  const hasPdf = (k) => !!PDFS[k];
  const pdfSize = (k) => { const p = PDFS[k]; return p ? `${p.p} p.` : ''; };
  function toast(t, ko) {
    let z = $('#toast'); if (!z) { z = document.createElement('div'); z.id = 'toast'; z.setAttribute('role', 'status'); document.body.appendChild(z); }
    z.textContent = t; z.className = ko ? 'ko on' : 'on'; clearTimeout(toast.t); toast.t = setTimeout(() => { z.className = ''; }, 5200);
  }
  VIEWS.chap.after = (r) => {
    for (const el of $$('.stop', main)) paintStop(el);
    MM = null;
    for (const el of $$('.mem', main)) memPaint(el);
    memBadge();
    const sid = r.params.get('stop');
    if (sid) {
      const el = $(`.stop[data-stop="${cssq(sid)}"]`, main);
      if (el) { showStop(el); el.scrollIntoView({ block: 'start' }); window.scrollBy(0, -70); }
    }
    const sec = r.params.get('sec');
    if (sec) { const el = document.getElementById(sec); if (el) { typesetNow(main); el.scrollIntoView({ block: 'start' }); window.scrollBy(0, -70); } }
  };
  function paintStop(el) {
    const id = el.dataset.stop;
    el.classList.toggle('done-ok', S.stop[id] === 'ok');
    el.classList.toggle('done-ko', S.stop[id] === 'ko');
    let b = $('.stop-res', el);
    if (!b) { b = document.createElement('span'); b.className = 'stop-res'; $('.stop-h', el).appendChild(b); }
    b.innerHTML = S.stop[id] === 'ok' ? ' <span class="badge ok">réussi</span>' : S.stop[id] === 'ko' ? ' <span class="badge ko">à revoir</span>' : '';
  }
  function showStop(el) {
    const a = $('.stop-a', el);
    a.hidden = false;
    $('.stop-act', el).hidden = true;
    images(a); typesetNow(a);
  }

  // ================================================================ retenir une partie : lire, texte à trous, premières lettres, feuille
  // Dans data.json : <div class="mem" id="ch1-m1" data-t="titre"> ferme une partie ; data-m="titre du point" marque ce qui est à retenir ;
  // <span class="nt"> entoure les remarques sur les sources, laissées de côté ici. Le texte est toujours celui du cours.
  const MEM_ST = [['lire', 'Lire'], ['trous', 'Texte à trous'], ['lettres', 'Premières lettres'], ['feuille', 'Sur ma feuille']];
  const MEM_REF = /\s*\((?:[^()]|\([^()]*\))*?(?:diapo|poly\b|polycopié|PDF|(?<!en )\bcours\b|ajouté|reconstitué|texte extrait|§|\bchap|\bfigure[\s)]|partie \d°)(?:[^()]|\([^()]*\))*\)/g;
  const MEM_LEAD = /(^\s*|[.;:]\s+)(?:Le (?:même )?|le |L['’]ancien )(?:poly|polycopié)(?: 2026-27)?,?\s+(?::\s*|(?:précise|ajoute|explique|commente|justifie|note|écrit|rappelle|donne(?! à)|détaille|définit)(?: aussi| juste avant)?\s*(?::\s*)?)(\p{Ll}?)/gu;
  const MEM_STOP = new Set(('a à ai au aux avec afin ainsi alors après assez aucun aucune aussi autre autres avant avoir bien c car ce ceci cela celle celles celui cependant ces cet cette ceux chacun chacune chaque chez ci comme comment contre d dans de déjà depuis des dès deux donc dont du elle elles en encore enfin entre environ est et étant été etc être eu eux faire fait faut fois font haut ici il ils j jusque l la là laquelle le lequel les lesquels lesquelles leur leurs lors lorsque lui m mais même mêmes moins n ne ni non nos notre nous on ont or ou où par parce parfois part pas pendant peu peut peuvent plus plusieurs pour pourquoi pourtant puis puisque qu quand que quel quelle quelles quelque quelques quels qui quoi s sa sans sauf se selon ses seul seule seulement si sinon soit son sont sous souvent suite sur t tel telle telles tels toujours tous tout toute toutes très trois un une unes uns vaut vers voir vu y c\'est-à-dire c-à-d celles-ci celui-ci celle-ci ceux-ci doit doivent sera seront était étaient ayant dit dite dits cours exemple exemples remarque attention insiste unité unités sens note noté notée etc abaque poly polycopié diapo figure').split(' ').map(norm));
  const MEM_UNIT = new Set('µm μm nm mm cm m km kN kPa MPa GPa Pa N kg g mg t s h min j kJ MJ J °C mL cl L'.split(' '));
  const MEM_KIND = { def: 'Définition', conv: 'Convention', attention: 'Attention', thm: 'À retenir' };
  const MEMC = new Map(); // chapitre -> blocs
  let MM = null; // séance ouverte
  let MEM_KEY = null;
  const memPref = () => Object.assign({ scope: 'e', lv: 1, how: 'ecrire' }, S.memo || {});
  const memTxt = (s) => String(s).replace(/['’]$/, '');

  // nettoyage d'un morceau de cours : on garde le texte, on enlève les renvois aux documents
  function memClean(el) {
    const e = el.cloneNode(true);
    e.removeAttribute('id'); delete e.dataset.m;
    for (const x of $$('.box-h', e)) x.remove();
    for (const x of $$('.nt', e)) { // si la remarque ouvrait une phrase, la suite prend la majuscule
      const n = x.nextSibling, b = x.previousSibling, av = b ? b.textContent : '';
      if (n && n.nodeType === 3 && (!av.trim() || /[.!?»]\s*$/.test(av)) && !/^\s*\(/.test(x.textContent)) n.nodeValue = n.nodeValue.replace(/^\s*(\p{Ll})/u, (m) => ` ${m.trim().toUpperCase()}`);
      x.remove();
    }
    e.normalize();
    const w = document.createTreeWalker(e, NodeFilter.SHOW_TEXT); let n; const T = [];
    while ((n = w.nextNode())) if (!n.parentElement.closest('.tex, code')) T.push(n);
    for (const t of T) t.nodeValue = t.nodeValue.replace(MEM_REF, '').replace(MEM_LEAD, (m, p, l) => p + (/;/.test(p) ? l : l.toUpperCase())).replace(/\s+/g, ' ').replace(/ ([,.)])/g, '$1').replace(/\(\s+/g, '(').replace(/([,;:.]) ?([;.])/g, '$2');
    for (const x of $$('p, li, strong, em', e)) if (!x.textContent.trim() && !$('.tex', x)) x.remove();
    if (e.tagName === 'P' && e.lastChild && e.lastChild.nodeType === 3) e.lastChild.nodeValue = e.lastChild.nodeValue.replace(/\s*:\s*$/, '.');
    return e;
  }
  const memBox = (x) => (x.classList.contains('box') ? x.className.replace(/.*box-(\w+).*/, '$1') : '');
  function memTitle(x) { const h = $('.box-h', x); if (!h) return ''; const c = h.cloneNode(true); for (const k of $$('.box-k', c)) k.remove(); return c.innerHTML.replace(MEM_REF, '').trim(); }
  function memKind(x) {
    const b = memBox(x);
    if (b === 'thm' && $('.tex.d', x)) return 'Formule';
    if (b) return MEM_KIND[b] || 'À retenir';
    return x.matches('ul, ol') ? 'À citer' : x.matches('.tbl') ? 'Tableau' : 'À expliquer';
  }
  function memOf(ch) {
    if (MEMC.has(ch)) return MEMC.get(ch);
    const c = CHI.get(ch), out = [];
    if (c) {
      const body = new DOMParser().parseFromString(c.html, 'text/html').body, stops = new Map($$('.stop', body).map((s) => [s.dataset.stop, s]));
      let cur = [];
      for (const x of Array.from(body.children)) {
        if (!x.classList.contains('mem')) { cur.push(x); continue; }
        const M = { id: x.id, ch, t: x.dataset.t, f: [], g: null, src: cur, q: [] };
        for (const y of cur) if (y.dataset.m) M.f.push({ t: y.dataset.m, k: memKind(y), b: memBox(y), el: memClean(y) });
        const ids = x.dataset.stops ? x.dataset.stops.split(' ') : cur.filter((y) => y.matches('.stop')).map((y) => y.dataset.stop);
        for (const id of ids) {
          const s = stops.get(id); if (!s) continue;
          const q = $('.stop-h', s).cloneNode(true), a = $('.stop-a', s).cloneNode(true);
          for (const k of $$('.stop-tag', q)) k.remove(); for (const k of $$('.stop-eval', a)) k.remove();
          a.hidden = false; M.q.push({ t: q.innerHTML.trim(), k: 'Question', el: memClean(a), stop: id });
        }
        out.push(M); cur = [];
      }
    }
    MEMC.set(ch, out);
    return out;
  }
  // « Toute la partie » : tout le texte courant, regroupé par titre
  function memAll(M) {
    if (M.g) return M.g;
    const G = []; let g = null;
    for (const x of M.src) {
      if (/^H[234]$/.test(x.tagName)) { if (x.tagName !== 'H2' || !g || g.el.children.length) { g = { t: x.innerHTML.replace(MEM_REF, ''), k: 'Texte du cours', el: document.createElement('div') }; G.push(g); } else g.t = x.innerHTML.replace(MEM_REF, ''); continue; }
      if (x.matches('figure, .stop, .srcs, hr, .box-demo, .box-exemple, .box-schema, [data-nt]')) continue;
      if (/Projet fil rouge/.test(memTitle(x)) || /^\s*(Poly 2026-27|Plan du cours|Correspondance)/.test(x.textContent)) continue;
      const e = memClean(x), t = memTitle(x);
      if (!e.textContent.trim()) continue;
      if (!g) { g = { t: esc(M.t), k: 'Texte du cours', el: document.createElement('div') }; G.push(g); }
      if (t) { const p = document.createElement('p'); p.className = 'kp'; p.innerHTML = `<strong>${t}</strong>`; g.el.appendChild(p); while (e.firstChild) g.el.appendChild(e.firstChild); } else g.el.appendChild(e);
    }
    M.g = G.filter((z) => z.el.children.length);
    return M.g;
  }
  const memFind = (id) => (/^fi\d/.test(id) ? memFi : memOf)(+id.slice(2, id.indexOf('-'))).find((m) => m.id === id);

  // ---- mots
  const MEM_TOK = /[\p{L}\d₀-₉⁰¹²³⁴-⁹]+(?:[.,]\d+)*(?:-[\p{L}\d]+)*['’]?/gu;
  function memKeys() { // vocabulaire du cours : tout ce qui y est écrit en gras
    if (MEM_KEY) return MEM_KEY;
    MEM_KEY = new Set();
    for (const c of CHAPS) for (const m of String(c.html).matchAll(/<strong>([\s\S]*?)<\/strong>| data-m="([^"]*)"/g)) for (const t of strip(m[1] || m[2]).matchAll(MEM_TOK)) { const w = norm(t[0]); if (w.length > 3 && !MEM_STOP.has(w)) MEM_KEY.add(w); }
    return MEM_KEY;
  }
  function memWords(root) { // [{n: nœud, i, w, cand, num, bold}]
    const L = [], w = document.createTreeWalker(root, NodeFilter.SHOW_TEXT); let n;
    while ((n = w.nextNode())) {
      const p = n.parentElement; if (p.closest('.tex, code, .kp, th')) continue;
      const bold = !!p.closest('strong');
      for (const m of n.nodeValue.matchAll(MEM_TOK)) {
        const t = m[0], el = /['’]$/.test(t), num = /^\d/.test(t) && !/\p{L}/u.test(t), unit = MEM_UNIT.has(t.replace(/[⁰¹²³⁴-⁹]+$/, '')) && (t !== 't' || /\d\s*$/.test(n.nodeValue.slice(0, m.index)));
        L.push({ n, i: m.index, w: t, num, bold, vis: el || unit || (!num && Array.from(t).length < 2), cand: !el && !unit && (num || (t.length > 2 && !MEM_STOP.has(norm(t)))) });
      }
    }
    return L;
  }
  function memPick(L, lv, miss) {
    const K = memKeys(), C = L.map((x, i) => i).filter((i) => L[i].cand);
    if (lv >= 3) return new Set(C);
    const quota = Math.min(C.length, Math.max(2, Math.round(L.length * (lv === 1 ? 0.13 : 0.27)))), gap = lv === 1 ? 2 : 1, seen = {}, out = new Set();
    const sc = C.map((i) => { const x = L[i], w = norm(x.w); return [i, (miss.has(w) ? 9 : 0) + (x.bold ? 3 : 0) + (K.has(w) ? 1.6 : 0) + (x.num ? 1.4 : Math.min(1.2, w.length / 9)) + Math.random() * 2.4, w]; }).sort((a, b) => b[1] - a[1]);
    for (const strict of [true, false]) for (const [i, , w] of sc) {
      if (out.size >= quota) break;
      if (out.has(i) || (strict && seen[w])) continue;
      let near = false; for (let k = 1; k <= gap; k++) if (out.has(i - k) || out.has(i + k)) near = true;
      if (near) continue;
      out.add(i); seen[w] = 1;
    }
    return out;
  }
  // remplace les mots choisis ; la ponctuation qui suit reste collée au mot
  function memSwap(L, make) {
    const by = new Map(); for (const x of L) { if (!by.has(x.n)) by.set(x.n, []); by.get(x.n).push(x); }
    for (const [n, xs] of by) {
      const s = n.nodeValue, f = document.createDocumentFragment(); let p = 0, any = false;
      xs.forEach((x, j) => {
        const el = make(x); if (!el || x.i < p) return;
        any = true;
        let a = x.i, b = x.i + x.w.length;
        const prev = xs[j - 1]; if (prev && prev.i + prev.w.length === a && /['’]$/.test(prev.w) && prev.i >= p) a = prev.i;
        while (a > p && /[(«„\u00a0]/.test(s[a - 1])) a--;
        const m = /^(?:\u00a0?[;:!?»%]|[,.)\]…])+/.exec(s.slice(b)), pu = m ? m[0] : '';
        f.append(s.slice(p, a));
        const nw = document.createElement('span'); nw.className = 'nw'; nw.append(s.slice(a, x.i), el, pu); f.append(nw);
        p = b + pu.length;
      });
      if (any) { f.append(s.slice(p)); n.replaceWith(f); }
    }
  }

  // ---- formules : on montre le premier membre, la suite est à retrouver
  const TX_REL = /^(?:\\(?:approx|simeq|cong|leqslant|geqslant|leq|geq|le|ge|equiv|propto|sim|to|rightarrow|neq|ne|gg|ll)(?![a-zA-Z])|=|<|>)/;
  const TX_SEP = /^(?:\\(?:qquad|quad|Longrightarrow|Rightarrow|Leftrightarrow|Longleftrightarrow|iff)(?![a-zA-Z])|\\\\)/;
  function texSplit(s) {
    const segs = []; let d = 0, i = 0, st = 0, rel = [];
    const end = (e) => { segs.push({ s: s.slice(st, e), rel: rel.map(([a, b]) => [a - st, b - st]) }); rel = []; };
    while (i < s.length) {
      const r = s.slice(i); let m;
      if ((m = /^\\(?:begin|left)(?![a-zA-Z])/.exec(r))) { d++; i += m[0].length; continue; }
      if ((m = /^\\(?:end|right)(?![a-zA-Z])/.exec(r))) { d--; i += m[0].length; continue; }
      if (d === 0 && (m = TX_SEP.exec(r))) { end(i); if (/arrow|iff/.test(m[0])) segs.push({ op: m[0] }); i += m[0].length; st = i; continue; }
      if (d === 0 && (m = TX_REL.exec(r))) { rel.push([i, i + m[0].length]); i += m[0].length; continue; }
      if ((m = /^\\(?:[a-zA-Z]+|.)/.exec(r))) { i += m[0].length; continue; }
      if (s[i] === '{') d++; else if (s[i] === '}') d--;
      i++;
    }
    end(s.length);
    return segs.filter((x) => x.op || (x.s.trim() && !/^\s*(\\[ ,;])*\(\d+[a-z]?\)\s*$/.test(x.s)));
  }
  const texNum = (s) => !/[A-Za-zΑ-ω]/.test(s.replace(/\\text\{[^{}]*\}/g, '').replace(/\\(?:cdot|times|dfrac|frac|pi|circ|approx|left|right|[,;: ])/g, ''));
  function memTex(el) {
    const tex = el.textContent.trim(), D = el.classList.contains('d'), segs = texSplit(tex);
    if (!segs.some((x) => x.rel && x.rel.length) && !(D && /\\begin/.test(tex))) return false;
    const box = document.createElement('span'); box.className = D ? 'fx-d' : 'fx-i';
    const show = (t) => { const e = document.createElement('span'); e.className = 'tex'; e.textContent = (D ? '\\displaystyle ' : '') + t; return e; };
    const hole = (t) => { const f = document.createDocumentFragment(), b = document.createElement('button'), r = show(t); b.type = 'button'; b.className = 'fh'; b.dataset.act = 'mem-fx'; b.textContent = '?'; b.setAttribute('aria-label', 'Montrer la suite de la formule'); r.classList.add('fh-r'); r.hidden = true; f.append(b, r); return f; };
    for (const x of segs) {
      const g = document.createElement('span'); g.className = 'fx-g';
      if (x.op) g.append(show(x.op));
      else if (!x.rel.length) g.append(/\\begin/.test(x.s) ? hole(x.s) : show(x.s));
      else {
        const pr = /^(\s*\()([\s\S]*)(\)\s*)$/.exec(x.s), wrap = pr && !/[()]/.test(pr[2]), o = wrap ? pr[1].length : 0; // (W_a = 0) : les parenthèses restent visibles
        if (wrap) { g.append(show('(')); x.s = pr[2]; x.rel = x.rel.map(([m, n]) => [m - o, n - o]); }
        const [a, b] = x.rel[0], L = x.s.slice(0, a), R = x.s.slice(b);
        if (!L.trim()) g.append(show(`${x.s.slice(a, b)} {}`), hole(R));
        else if (texNum(L) && x.rel.length > 1) { const [c, e] = x.rel[1]; g.append(hole(L), show(`{} ${x.s.slice(a, c)} ${x.s.slice(c, e)} {}`), hole(x.s.slice(e))); }
        else g.append(show(`${L} ${x.s.slice(a, b)} {}`), hole(R));
        if (wrap) g.append(show(')'));
      }
      box.append(g, ' ');
    }
    el.replaceWith(box);
    return true;
  }

  // ---- fabrication des textes masqués
  const memW = (w) => Math.max(1.5, Array.from(w).length * 0.56 + 0.7).toFixed(2);
  function memHoles(root, lv, how, miss) {
    const L = memWords(root), P = memPick(L, lv, miss), idx = new Map(L.map((x, i) => [x, i]));
    memSwap(L, (x) => {
      if (!P.has(idx.get(x))) return null;
      const w = x.w, e = document.createElement(how === 'ecrire' ? 'input' : 'button');
      e.className = 'tr'; e.dataset.w = w; e.style.width = `${memW(w)}em`;
      if (how === 'ecrire') {
        e.type = 'text'; e.autocomplete = 'off'; e.spellcheck = false; e.setAttribute('autocapitalize', 'off'); e.setAttribute('autocorrect', 'off'); e.setAttribute('enterkeyhint', 'next');
        if (x.num) e.inputMode = 'decimal';
        e.setAttribute('aria-label', x.num ? 'Nombre manquant' : `Mot manquant, ${w.length} lettres`);
      } else { e.type = 'button'; e.dataset.act = 'mem-mot'; e.setAttribute('aria-label', 'Montrer le mot manquant'); }
      return e;
    });
    const F = $$('.tex', root).filter((t) => !t.closest('th, .kp'));
    F.forEach((t) => { if (lv >= 3 || Math.random() < (lv === 1 ? 0.34 : 0.67)) memTex(t); });
  }
  function memFirst(root) {
    memSwap(memWords(root), (x) => {
      if (x.vis) return null;
      const box = document.createElement('span'); box.className = 'plw';
      x.w.split('-').forEach((w, i) => {
        if (i) box.append('-');
        if (!w) return;
        const e = document.createElement('span'), ch = Array.from(w); e.className = 'pl'; e.dataset.w = w; e.dataset.act = 'mem-pl';
        const k = x.num ? 0 : 1; e.append(ch.slice(0, k).join(''));
        if (ch.length > k) { const u = document.createElement('i'); u.style.width = `${((ch.length - k) * 0.5).toFixed(2)}em`; e.append(u); }
        box.append(e);
      });
      return box;
    });
    for (const t of $$('.tex', root)) if (!t.closest('th, .kp')) memTex(t);
  }

  // ---- affichage
  function memPct(p, st) {
    if (!p) return 0;
    if (st === 'lire') return Math.min(1, (p.r || 0) / 3);
    const x = p[st]; return x && x.n ? x.ok / x.n : 0;
  }
  function memState(p, st) {
    if (st === 'lire') return p && p.r ? `${Math.min(p.r, 3)} sur 3` : '';
    const x = p && p[st]; if (!x) return '';
    return `${x.ok} sur ${x.n}`;
  }
  const memKept = (p) => memPct(p, 'feuille') >= 0.8;
  function memPaint(box) {
    const M = memFind(box.id); if (!M || !M.f.length) return;
    const p = (S.mem || {})[M.id], cur = MM && MM.id === M.id ? MM.st : '';
    const sub = { lire: 'Trois lectures, du sens au mot à mot', trous: 'Complète les mots qui manquent', lettres: 'Dis la phrase avec la 1re lettre de chaque mot', feuille: 'Écris tout de mémoire, puis compare' };
    let h = $('.mem-top', box);
    if (!h) {
      box.innerHTML = '<div class="mem-top"></div><div class="mem-b" hidden></div>'; box.setAttribute('role', 'group'); box.setAttribute('aria-label', `Retenir : ${M.t}`); h = $('.mem-top', box);
    }
    h.innerHTML = `<div class="mem-h"><b>Retenir cette partie</b><span>${esc(M.t)}</span>${memKept(p) ? '<em class="badge ok">retenue</em>' : ''}</div><ol class="mem-s">${MEM_ST.map(([k, l]) => { const v = memPct(p, k); return `<li><button type="button" data-act="mem-st" data-st="${k}" aria-expanded="${cur === k}" class="${cur === k ? 'on' : ''}"><i aria-hidden="true"><u style="transform:scaleY(${v.toFixed(3)})"></u></i><span><b>${l}</b><small>${sub[k]}</small></span><em>${memState(p, k)}</em></button></li>`; }).join('')}</ol>`;
  }
  const memSave = (id, k, v) => { S.mem = S.mem || {}; const p = S.mem[id] = S.mem[id] || {}; if (k === 'r') p.r = v; else p[k] = Object.assign({ d: now() }, v); save(); memBadge(); };
  function memBadge() {
    const b = $('#mem-n', main); if (!b) return; const L = memOf(+b.dataset.n);
    b.textContent = `${L.filter((m) => memKept((S.mem || {})[m.id])).length}/${L.length} parties retenues`;
  }
  const memList = () => { const M = memFind(MM.id), L = MM.st !== 'feuille' && memPref().scope === 't' && !MM.only && M.src.length ? memAll(M) : M.f; return MM.st === 'feuille' ? L.concat(M.q) : L; };
  const memBar = (h) => `<div class="mem-bar">${h}</div>`;
  const chipRow = (lab, act, cur, opts) => `<div class="mem-o ${act}"><span id="mo-${act}">${lab}</span><div class="mem-seg" role="group" aria-labelledby="mo-${act}">${opts.map(([v, l]) => `<button type="button" class="chip${String(cur) === String(v) ? ' on' : ''}" aria-pressed="${String(cur) === String(v)}" data-act="${act}" data-v="${v}">${l}</button>`).join('')}</div></div>`;
  const memAct = (a, l, c = '') => `<button type="button" class="btn ${c}" data-act="${a}">${l}</button>`;
  const memFiche = (x, i, foot = '') => `<article class="mf" data-i="${i}"><header><small>${x.k}</small><h4>${x.t}</h4></header><div class="mf-b"></div><footer>${foot}</footer></article>`;

  function memOpen(id, st, only) {
    const old = MM && MM.id !== id && document.getElementById(MM.id);
    MM = { id, st, only: only || null, res: new Map(), n: 0, ok: 0, aid: [], miss: (MM && MM.id === id && MM.miss) || new Set(), cmp: false };
    if (old) { $('.mem-b', old).hidden = true; $('.mem-b', old).innerHTML = ''; memPaint(old); }
    memDraw(true);
  }
  function memDraw(go) {
    const box = document.getElementById(MM.id); if (!box) return;
    memPaint(box);
    const b = $('.mem-b', box), P = memPref(), L = memList(), p = (S.mem || {})[MM.id] || {}, st = MM.st;
    b.hidden = false; b.dataset.st = st;
    const keep = L.map((x, i) => i).filter((i) => !MM.only || MM.only.has(i));
    const scope = MM.only || !memFind(MM.id).src.length ? '' : chipRow('Texte', 'mem-sc', P.scope, [['e', 'Essentiel'], ['t', 'Toute la partie']]);
    let h = '';
    if (st === 'lire') {
      const r = Math.min(p.r || 0, 3), n = Math.min(r + 1, 3);
      const how = ['Lis lentement et en entier. Le but est de comprendre chaque phrase, pas de l\'apprendre.', 'Lis à voix haute, en appuyant sur les mots en gras.', 'Avant chaque point, lis seulement son titre, essaie de dire la suite, puis lis pour vérifier.'];
      h = `<div class="mem-i"><p><b>Lecture ${n} sur 3.</b> ${how[n - 1]}</p>${scope}</div>${keep.map((i) => memFiche(L[i], i)).join('')}<div class="mem-e">${r >= 3 ? `<p>Les trois lectures sont faites.</p><div class="row">${memAct('mem-next', 'Passer au texte à trous', 'pri')}${memAct('mem-lu', 'Compter une lecture de plus')}</div>` : `<div class="row">${memAct('mem-lu', `J'ai fini la lecture ${n}`, 'pri')}</div>`}</div>`;
    } else if (st === 'trous') {
      const w = P.how === 'ecrire';
      h = `<div class="mem-i"><p>${w ? 'Écris les mots qui manquent. Un mot juste se valide tout seul ; les accents et les majuscules ne comptent pas.' : 'Dis le mot qui manque, puis touche le trou pour vérifier.'} Pour une formule, écris la suite sur une feuille avant de toucher le « ? ».</p><div class="mem-os">${chipRow('Trous', 'mem-lv', P.lv, [[1, 'Peu'], [2, 'Moitié'], [3, 'Presque tous']])}${chipRow('Réponse', 'mem-how', P.how, [['ecrire', "J'écris"], ['tete', 'De tête']])}${scope}</div></div>${memBar(w ? `<b id="mem-c"></b><span></span>${memAct('mem-ind', 'Indice', 'sm')}${memAct('mem-mot1', 'Voir le mot', 'sm')}` : '<b id="mem-c"></b>')}${keep.map((i) => memFiche(L[i], i, w ? '' : memAct('mem-ver', 'Vérifier', 'sm'))).join('')}<div class="mem-e">${w ? `<div class="row">${memAct('mem-tout', 'Tout montrer')}${memAct('mem-re', "D'autres trous")}</div>` : ''}</div>`;
    } else if (st === 'lettres') {
      h = `<div class="mem-i"><p>Il ne reste que la première lettre de chaque mot. Dis la phrase entière, puis vérifie. Touche un mot si tu bloques.</p>${scope}</div>${memBar('<b id="mem-c"></b>')}${keep.map((i) => memFiche(L[i], i, memAct('mem-ver', 'Vérifier', 'sm'))).join('')}<div class="mem-e"></div>`;
    } else if (!MM.cmp) {
      h = `<div class="mem-i"><p>Ferme le cours et prends une feuille. Pour chaque point, écris tout ce que tu sais : la définition, la formule avec le sens de chaque lettre, et l'idée avec tes propres mots.</p></div><ol class="mem-l">${keep.map((i) => `<li><small>${L[i].k}</small><span>${L[i].t}</span></li>`).join('')}</ol><div class="mem-e"><div class="row">${memAct('mem-cmp', "J'ai fini, je compare", 'pri')}</div></div>`;
    } else {
      h = `<div class="mem-i"><p>Compare ta feuille au cours, point par point. Sois sévère : une condition ou une unité oubliée, c'est « il en manque ».</p></div>${memBar('<b id="mem-c"></b>')}${keep.map((i) => memFiche(L[i], i, `<span>Sur ta feuille :</span><button type="button" class="btn sm ok" data-act="mem-j" data-v="1">Tout y est</button><button type="button" class="btn sm ko" data-act="mem-j" data-v="0">Il en manque</button>`)).join('')}<div class="mem-e"></div>`;
    }
    b.innerHTML = h;
    for (const f of $$('.mf', b)) memFill(f, L[+f.dataset.i], st);
    typeset(b); MM.total = keep.length;
    if (st === 'trous' && P.how === 'ecrire') MM.total = $$('input.tr', b).length;
    memCount();
    if (go) { const y = $('.mem-b', box).getBoundingClientRect().top + scrollY - 150; scrollTo({ top: Math.max(0, y), behavior: 'instant' }); }
  }
  function memFill(f, x, st, full) {
    const P = memPref(), z = $('.mf-b', f), e = x.el.cloneNode(true), box = document.createElement('div');
    if (e.classList.contains('box') || e.classList.contains('stop-a') || (e.tagName === 'DIV' && !e.className)) while (e.firstChild) box.appendChild(e.firstChild); else box.appendChild(e);
    nbsp(box);
    if (!full && st === 'trous') memHoles(box, P.lv, P.how, MM.miss);
    if (!full && st === 'lettres') memFirst(box);
    z.replaceChildren(...Array.from(box.childNodes));
    if (full) typesetNow(f);
  }
  function memCount() {
    const c = $('#mem-c'); if (!c || !MM) return;
    const w = MM.st === 'trous' && memPref().how === 'ecrire';
    if (w) c.textContent = `${MM.n} mot${MM.n > 1 ? 's' : ''} sur ${MM.total}`; else c.textContent = `${MM.res.size} point${MM.res.size > 1 ? 's' : ''} sur ${MM.total}`;
  }
  function memEnd(h) { const z = $('.mem-e', document.getElementById(MM.id)); z.innerHTML = `<div class="mem-r" role="status">${h}</div>`; memPaint(document.getElementById(MM.id)); z.scrollIntoView({ block: 'center', behavior: matchMedia('(prefers-reduced-motion: reduce)').matches ? 'auto' : 'smooth' }); }
  const memNextBtn = (c = 'pri') => { const i = MEM_ST.findIndex((s) => s[0] === MM.st), nx = MEM_ST[i + 1]; return nx ? memAct('mem-next', { trous: 'Passer au texte à trous', lettres: 'Passer aux premières lettres', feuille: 'Passer à la feuille' }[nx[0]], c) : ''; };

  // texte à trous, au clavier
  const memSame = (a, b) => { const f = (s) => norm(String(s).trim().replace(/['’]/g, '').replace(/œ/g, 'oe').replace(/μ/g, 'µ')).replace(/(\d)\.(?=\d)/g, '$1,'); return f(a) === f(b); };
  function memNear(a, b) { // une faute de frappe tolérée dans un mot long
    a = norm(a.trim()); b = norm(b); if (b.length < 6 || /\d/.test(b) || Math.abs(a.length - b.length) > 1) return false;
    let i = 0; while (i < a.length && a[i] === b[i]) i++;
    let j = 0; while (j < a.length - i && j < b.length - i && a[a.length - 1 - j] === b[b.length - 1 - j]) j++;
    const x = a.length - i - j, y = b.length - i - j; return (x <= 1 && y <= 1) || (x === 2 && y === 2 && a[i] === b[i + 1] && a[i + 1] === b[i]);
  }
  const memLeft = () => $$('input.tr', document.getElementById(MM.id));
  function memSolve(inp, aid, move = true) {
    const all = memLeft(), k = all.indexOf(inp), nx = all[k + 1] || all.find((x) => x !== inp);
    aid = aid || inp.dataset.a === '1';
    const s = document.createElement('span'); s.className = `tr-ok${aid ? ' aid' : ''}`; s.textContent = inp.dataset.w;
    MM.n++; if (aid) { MM.aid.push(inp.dataset.w); MM.miss.add(norm(inp.dataset.w)); } else { MM.ok++; MM.miss.delete(norm(inp.dataset.w)); }
    if (move && nx) { MM.cur = nx; nx.focus({ preventScroll: false }); }
    inp.replaceWith(s); memCount();
    if (!memLeft().length) memTrousEnd();
  }
  function memTrousEnd() {
    for (const x of $$('.mem-bar .btn', document.getElementById(MM.id))) x.remove();
    if (document.activeElement && document.activeElement.blur) document.activeElement.blur();
    memSave(MM.id, 'trous', { ok: MM.ok, n: MM.total, lv: memPref().lv });
    const u = [...new Set(MM.aid)];
    memEnd(`<p><b>${MM.ok} mot${MM.ok > 1 ? 's' : ''} sur ${MM.total} trouvé${MM.ok > 1 ? 's' : ''} sans aide.</b>${u.length ? ` Mots à revoir : ${u.slice(0, 24).map(esc).join(', ')}${u.length > 24 ? '…' : ''}. Ils reviendront dans les prochains trous.` : memPref().lv < 3 ? ' Rien à revoir : essaie avec plus de trous.' : ' Rien à revoir.'}</p><div class="row">${memNextBtn(MM.ok / MM.total >= 0.7 ? 'pri' : '')}${memAct('mem-re', 'Recommencer avec d\'autres trous', MM.ok / MM.total >= 0.7 ? '' : 'pri')}</div>`);
  }
  function memTry(inp, move) {
    const v = inp.value; if (!v.trim()) return false;
    if (memSame(v, inp.dataset.w) || memNear(v, inp.dataset.w)) { memSolve(inp, false, move); return true; }
    inp.classList.add('ko'); inp.setAttribute('aria-invalid', 'true'); return false;
  }
  document.addEventListener('input', (ev) => {
    const t = ev.target; if (!t.matches || !t.matches('input.tr')) return;
    t.classList.remove('ko'); t.removeAttribute('aria-invalid');
    if (!ev.isComposing && memSame(t.value, t.dataset.w)) memSolve(t);
  });
  document.addEventListener('keydown', (ev) => {
    const t = ev.target; if (!t.matches || !t.matches('input.tr') || ev.isComposing) return;
    if (ev.key === 'Enter' || (ev.key === ' ' && t.value.trim())) { ev.preventDefault(); if (!memTry(t, true) && ev.key === 'Enter' && !t.value.trim()) { const a = memLeft(), n = a[a.indexOf(t) + 1]; if (n) n.focus(); } }
  });
  document.addEventListener('focusin', (ev) => { if (MM && ev.target.matches && ev.target.matches('input.tr')) MM.cur = ev.target; });
  document.addEventListener('focusout', (ev) => { const t = ev.target; if (MM && t.matches && t.matches('input.tr') && t.isConnected && t.value.trim()) setTimeout(() => { if (t.isConnected) memTry(t, false); }, 0); });
  // les boutons d'aide ne font pas perdre la case en cours (ni fermer le clavier du téléphone)
  document.addEventListener('pointerdown', (ev) => { if (ev.target.closest && ev.target.closest('.mem-bar .btn')) ev.preventDefault(); });
  const memCur = () => (MM.cur && MM.cur.isConnected ? MM.cur : memLeft()[0]);

  // vérification point par point (de tête, premières lettres, feuille)
  function memJudge(f, ok) {
    const i = +f.dataset.i; MM.res.set(i, ok); f.classList.toggle('ok', ok); f.classList.toggle('ko', !ok);
    const L = memList(), x = L[i];
    if (MM.st === 'feuille' && x.stop) { S.stop[x.stop] = ok ? 'ok' : 'ko'; if (ok) doneCarnet('stop', x.stop); else addCarnet('stop', x.stop); save(); const el = $(`.stop[data-stop="${cssq(x.stop)}"]`, main); if (el) paintStop(el); }
    for (const b of $$('footer .btn', f)) { const on = (b.dataset.v === '1') === ok; b.classList.toggle('on', on); b.setAttribute('aria-pressed', on); }
    memCount();
    if (MM.res.size < MM.total) { const n = $$('.mf', document.getElementById(MM.id)).find((g) => !MM.res.has(+g.dataset.i)); if (n && MM.st !== 'feuille') n.scrollIntoView({ block: 'nearest', behavior: 'smooth' }); return; }
    const good = [...MM.res.values()].filter(Boolean).length, n = MM.total, bad = new Set([...MM.res].filter(([k, v]) => !v && k < memFind(MM.id).f.length).map(([k]) => k));
    if (!MM.only) memSave(MM.id, MM.st, { ok: good, n });
    const all = good === n, scopeT = memPref().scope === 't' && MM.st !== 'feuille' && !MM.only;
    MM.bad = scopeT ? null : bad;
    const again = MM.bad && bad.size ? memAct('mem-bad', `Reprendre ${bad.size > 1 ? `les ${bad.size} points manqués` : 'le point manqué'}`, 'pri') : '';
    if (MM.st === 'feuille') memEnd(`<p><b>${good} point${good > 1 ? 's' : ''} sur ${n} restitué${good > 1 ? 's' : ''}.</b> ${all ? 'Cette partie est retenue. Refais une feuille dans quelques jours pour la garder.' : 'Reprends les points manqués avec les premières lettres, puis refais une feuille.'}</p><div class="row">${again}${memAct('mem-re', 'Refaire une feuille', all ? 'pri' : '')}</div>`);
    else memEnd(`<p><b>${good} point${good > 1 ? 's' : ''} sur ${n} su${good > 1 ? 's' : ''}.</b>${all ? '' : ' Reprends ceux qui manquent avant de continuer.'}</p><div class="row">${again}${memNextBtn(all || !again ? 'pri' : '')}${memAct('mem-re', 'Recommencer')}</div>`);
  }

  // ================================================================ vue : liste des exercices
  function statusBadge(id) {
    if (S.ex[id] === 'ok') return '<span class="badge ok">compris</span>';
    if (S.ex[id] === 'rev') return '<span class="badge ko">à revoir</span>';
    if (S.seen[id]) return '<span class="badge">vu</span>';
    return '';
  }
  function exItem(e) {
    const qc = e.q.length && e.q.every((q) => q.qc) ? '<span class="badge">question de cours</span>' : '';
    return `<li data-ch="${e.pc}"><a class="it" href="#ex-${esc(e.id)}"><div class="it-t">${e.t}</div><div class="it-m"><span class="badge acc">${PROV[e.n] || e.n}</span>${e.g ? `<span class="badge grp">${esc(e.g)}</span>` : ''}${qc}<span>Ch. ${e.ch.join(', ')}</span><span>${e.d} min</span>${statusBadge(e.id)}</div></a></li>`;
  }
  function searchText(e) {
    if (!e._s) e._s = norm(strip([e.t, e.src, e.en, e.g, ...(e.q || []).map((q) => q.q), ...(e.ar || [])].join(' ')));
    return e._s;
  }
  let LIMIT = 40;
  function filtered() {
    const f = S.f;
    const words = norm(f.q).split(/\s+/).filter(Boolean);
    return EX.filter((e) => {
      if (f.ch && !e.ch.includes(+f.ch)) return false;
      if (f.niv && e.n !== f.niv) return false;
      if (f.grp && e.g !== f.grp) return false;
      if (f.st === 'new' && S.seen[e.id]) return false;
      if (f.st === 'rev' && S.ex[e.id] !== 'rev') return false;
      if (f.st === 'ok' && S.ex[e.id] !== 'ok') return false;
      if (f.st === 'todo' && S.ex[e.id] === 'ok') return false;
      if (words.length) { const s = searchText(e); if (!words.every((w) => s.includes(w))) return false; }
      return true;
    });
  }
  VIEWS.exercices = (r) => {
    if (r.params.get('ch') !== null) { S.f.ch = +r.params.get('ch') || 0; S.f.niv = ''; S.f.grp = ''; save(); }
    LIMIT = 40;
    const f = S.f;
    let h = '<h1>Exercices corrigés</h1>';
    h += `<div class="filters"><label class="field">Recherche<input type="search" id="f-q" value="${esc(f.q)}" placeholder="Mot-clé : Proctor, nappe, Terzaghi…" autocomplete="off"></label>`
      + `<label class="field">Chapitre<select id="f-ch"><option value="0">Tous</option>${[1, 2, 3, 4, 5, 6].map((n) => `<option value="${n}"${+f.ch === n ? ' selected' : ''}>${n}. ${esc(chShort(n))}</option>`).join('')}</select></label>`
      + `<label class="field">Statut<select id="f-st">${[['', 'Tous'], ['new', 'Non vus'], ['todo', 'Pas encore compris'], ['rev', 'À revoir'], ['ok', 'Compris']].map(([v, l]) => `<option value="${v}"${f.st === v ? ' selected' : ''}>${l}</option>`).join('')}</select></label></div>`;
    h += `<div class="chips" role="group" aria-label="Niveau">${NIV_PL.map(([v, l]) => `<button type="button" class="chip${f.niv === v ? ' on' : ''}" data-act="niv" data-v="${esc(v)}">${l}</button>`).join('')}</div>`;
    h += `<div class="chips" role="group" aria-label="Origine">${GRP_PL.map(([v, l]) => `<button type="button" class="chip${f.grp === v ? ' on' : ''}" data-act="grp" data-v="${esc(v)}">${esc(l)}</button>`).join('')}</div>`;
    h += '<div id="ex-list"></div>';
    return h;
  };
  VIEWS.exercices.after = () => {
    drawList();
    const q = $('#f-q');
    let tmr;
    q.addEventListener('input', () => { clearTimeout(tmr); tmr = setTimeout(() => { S.f.q = q.value; save(); LIMIT = 40; drawList(); }, 180); });
    $('#f-ch').addEventListener('change', (ev) => { S.f.ch = +ev.target.value; save(); LIMIT = 40; drawList(); });
    $('#f-st').addEventListener('change', (ev) => { S.f.st = ev.target.value; save(); LIMIT = 40; drawList(); });
  };
  function drawList() {
    const box = $('#ex-list');
    if (!box) return;
    const list = filtered();
    let h = `<p class="mut">${plural(list.length, 'exercice')}</p>`;
    if (!list.length) h += `<p class="empty">${EX.length ? 'Aucun exercice ne correspond.' : 'Les corrigés ne sont pas encore chargés.'}</p>`;
    h += `<ul class="list">${list.slice(0, LIMIT).map(exItem).join('')}</ul>`;
    if (list.length > LIMIT) h += `<button type="button" class="btn" data-act="more">Afficher ${Math.min(40, list.length - LIMIT)} de plus</button>`;
    box.innerHTML = h;
    post(box);
  }

  // ================================================================ fiche corrigé
  const panel = (cls, title, body) => (body && strip(body).trim() ? `<div class="panel ${cls}"><div class="ph">${title}</div>${body}</div>` : '');
  function figsHtml(e) {
    return (e.fig || []).map((f) => (f.img
      ? `<figure class="fig fig-img"><img data-img="${esc(f.img)}" class="zoomable" alt="${esc(f.lg || 'Figure')}" loading="lazy">${f.lg ? `<figcaption class="lg">${esc(f.lg)}</figcaption>` : ''}</figure>`
      : `<div class="fig">${f.svg}${f.lg ? `<p class="lg">${esc(f.lg)}</p>` : ''}</div>`)).join('');
  }
  function origHtml(e, open) {
    if (!e.si || !e.si.length) return '';
    return `<details class="orig"${open ? ' open' : ''}><summary>${e.si.length > 1 ? `Documents originaux (${e.si.length})` : 'Document original'}</summary><div class="orig-g">${e.si.map((k, i) => `<button type="button" class="orig-b" data-act="zoom" aria-label="Agrandir le document ${i + 1}"><img data-img="${esc(k)}" alt="Document original ${i + 1}" loading="lazy"></button>`).join('')}</div><p class="mut">Touche une page pour l'agrandir.</p></details>`;
  }
  function enonceHtml(e) {
    return `<h2>Énoncé</h2>${e.en}${origHtml(e, false)}${figsHtml(e)}`;
  }
  function questionHtml(e, q, i, open) {
    const blocks = (q.b || []).map((b) => `<div class="blk" data-s="${b.s}"${open ? '' : ' hidden'}>${b.h}</div>`).join('');
    let tail = '';
    tail += panel('p-co', 'Contrôles', q.co);
    tail += panel('p-at', 'Attention', q.at);
    tail += panel('p-cp', 'Sur ta copie', q.cp);
    if (q.r && q.r.length) {
      tail += `<div class="tbl"><table class="res-t"><thead><tr><th>Grandeur</th><th>Valeur</th><th>Résultat</th></tr></thead><tbody>${q.r.map((r) => `<tr><td>${r[0]}</td><td>${esc(r[1])}</td><td>${r[2]}</td></tr>`).join('')}</tbody></table></div>`;
    }
    const head = q.qc ? 'Réponse rédigée' : 'Calcul détaillé';
    return `<section class="q${q.qc ? ' qc' : ''}" data-q="${i}"><div class="q-t">${q.qc ? '<span class="badge">question de cours</span> ' : ''}${q.q}</div><div class="reveal"></div><div class="qbody"><div class="calc-h" data-h="${head}">${head}</div>${blocks || '<p class="mut">Pas de développement pour cette question.</p>'}<div class="tail"${open ? '' : ' hidden'}>${tail}</div></div></section>`;
  }
  function renderFiche(e, { exam = false, open = false } = {}) {
    let h = '';
    h += `<p class="kicker">${exam ? '' : '<a href="#exercices">Exercices</a> / '}${PROV[e.n] || e.n}${e.g ? ' · ' + esc(e.g) : ''}</p>`;
    const num = EX.indexOf(e) + 1;
    const st = exam ? '' : statusBadge(e.id);
    h += `<div class="cartouche"><div class="ct-title"><div class="ct-l">Titre</div><h1>${e.t}</h1></div><div class="ct-no"><div class="ct-l">Fiche</div><div class="ct-v">${String(num).padStart(3, '0')}<span class="ct-of">/${EX.length}</span></div></div>`
      + `<div class="ct-c"><div class="ct-l">Niveau</div><div class="ct-v">${PROV[e.n] || e.n}</div></div><div class="ct-c"><div class="ct-l">Origine</div><div class="ct-v">${esc(e.g || '—')}</div></div><div class="ct-c"><div class="ct-l">Chapitre${e.ch.length > 1 ? 's' : ''}</div><div class="ct-v">${e.ch.join(', ')}</div></div><div class="ct-c"><div class="ct-l">${exam ? 'Durée' : 'Statut'}</div><div class="ct-v">${exam ? `≈ ${e.d} min` : st || `<span class="mut">≈ ${e.d} min</span>`}</div></div></div>`;
    if (e.src) h += `<p class="src">${e.src}</p>`;
    h += enonceHtml(e);
    if (!exam && typeof expButtons === 'function') h += expButtons(e);
    h += panel('p-hyp', 'Hypothèses', e.hyp);
    h += panel('p-me', 'Méthode', e.me);
    if (e.ou && e.ou.length) h += `<div class="panel p-co"><div class="ph">Outils du cours</div>${e.ou.map((o) => `<div class="outil"><div class="on">${o.n} <span class="or">${o.r}</span></div>${o.e}${o.dm && strip(o.dm).trim() ? `<details class="demo"><summary>Démonstration</summary>${o.dm}</details>` : ''}</div>`).join('')}</div>`;
    h += `<div class="row" style="margin-top:18px"><button type="button" class="btn" data-act="all-open">Tout afficher</button><button type="button" class="btn" data-act="all-close">Tout masquer</button></div>`;
    h += (e.q || []).map((q, i) => questionHtml(e, q, i, open)).join('');
    h += panel('p-er', 'Erreurs relevées dans les sources', e.er);
    if (e.ar && e.ar.length) h += `<div class="panel p-ret"><div class="ph">À retenir</div><ul>${e.ar.map((a) => `<li>${a}</li>`).join('')}</ul></div>`;
    return h;
  }
  function paintReveal(sec) {
    const blks = $$('.blk', sec);
    const tail = $('.tail', sec);
    const hiddenN = blks.filter((b) => b.hidden).length;
    const allShown = hiddenN === 0 && !tail.hidden;
    const box = $('.reveal', sec);
    const ch = $('.calc-h', sec);
    if (ch) ch.textContent = hiddenN === blks.length && blks.length ? `${ch.dataset.h} (masqué)` : ch.dataset.h;
    if (allShown) box.innerHTML = '<button type="button" class="btn" data-act="q-hide">Je cherche d\'abord</button>';
    else {
      const started = hiddenN < blks.length || !tail.hidden;
      const qc = sec.classList.contains('qc');
      box.innerHTML = `${started ? '' : `<p class="hint">${qc ? 'Rédige d\'abord ta réponse, puis compare.' : 'Cherche d\'abord sur ton brouillon, puis révèle le calcul.'}</p>`}`
        + (blks.length && hiddenN ? '<button type="button" class="btn pri" data-act="q-step">Étape suivante</button><button type="button" class="btn" data-act="q-para">Paragraphe suivant</button>' : '<button type="button" class="btn pri" data-act="q-para">Voir contrôles et copie</button>')
        + '<button type="button" class="btn" data-act="q-all">Tout afficher</button>'
        + (started ? '<button type="button" class="btn" data-act="q-hide">Je cherche d\'abord</button>' : '');
    }
  }
  function reveal(sec, mode) {
    const blks = $$('.blk', sec);
    const tail = $('.tail', sec);
    let i = blks.findIndex((b) => b.hidden);
    const show = (el) => { el.hidden = false; images(el); typesetNow(el); };
    if (mode === 'all') { blks.forEach(show); show(tail); }
    else if (mode === 'hide') { blks.forEach((b) => { b.hidden = true; }); tail.hidden = true; }
    else if (i < 0) show(tail);
    else if (mode === 'para') show(blks[i]);
    else {
      show(blks[i]); i++;
      while (i < blks.length && blks[i].dataset.s !== '1') { show(blks[i]); i++; }
      if (i >= blks.length) show(tail);
    }
    paintReveal(sec);
  }

  VIEWS.ex = (r) => {
    const e = EXI.get(r.id);
    if (!e) return '<p class="empty">Corrigé introuvable.</p><p><a href="#exercices">Liste des exercices</a></p>';
    S.seen[e.id] = S.seen[e.id] || now();
    S.last = { hash: `#ex-${e.id}`, label: strip(e.t) };
    save();
    let h = '';
    try { h = renderFiche(e); } catch (err) { h = `<div class="err-box">Ce corrigé n'a pas pu s'afficher (${esc(err.message)}).</div>`; }
    h += `<div class="mark-row"><button type="button" class="btn ${S.ex[e.id] === 'ok' ? 'on' : 'ok'}" data-act="mark-ok" data-id="${esc(e.id)}">J'ai compris</button><button type="button" class="btn ${S.ex[e.id] === 'rev' ? 'on' : 'ko'}" data-act="mark-rev" data-id="${esc(e.id)}">À revoir</button>${e.df ? `<a class="btn" href="#defis?id=${encodeURIComponent(e.id)}">Défi éclair</a>` : ''}</div>`;
    const same = byPC(e.pc);
    const k = same.indexOf(e);
    h += `<div class="nextprev">${k > 0 ? `<a class="btn" href="#ex-${esc(same[k - 1].id)}">Précédent</a>` : '<span></span>'}${k >= 0 && k < same.length - 1 ? `<a class="btn" href="#ex-${esc(same[k + 1].id)}">Exercice suivant</a>` : '<a class="btn" href="#exercices">Liste</a>'}</div>`;
    return `<article class="fiche">${h}</article>`;
  };
  VIEWS.ex.after = () => { for (const sec of $$('.q', main)) paintReveal(sec); };

  // ================================================================ cartes (Leitner)
  const INTERVAL = [0, 1, 2, 4, 8, 16]; // jours, par boîte 1..5
  const NEW_PER_SESSION = 15;
  function cardsOf(ch) { return CARDS.filter((c) => !ch || c.ex.pc === ch); }
  function dueCards(ch) {
    const t = now();
    return cardsOf(ch).filter((c) => S.cards[c.id] && S.cards[c.id].due <= t).sort((a, b) => S.cards[a.id].due - S.cards[b.id].due);
  }
  let CS = null;
  function newSession(ch) {
    const due = dueCards(ch).map((c) => c.id);
    const fresh = cardsOf(ch).filter((c) => !S.cards[c.id]).slice(0, NEW_PER_SESSION).map((c) => c.id);
    CS = { ch, queue: due.concat(fresh), i: 0, flip: false, done: 0 };
  }
  const chChips = (act, cur) => `<div class="chips">${[[0, 'Tous']].concat([1, 2, 3, 4, 5, 6].map((n) => [n, `Ch. ${n}`])).map(([v, l]) => `<button type="button" class="chip${cur === v ? ' on' : ''}" data-act="${act}" data-v="${v}">${l}</button>`).join('')}</div>`;
  VIEWS.cartes = (r) => {
    const ch = r.params.get('ch') !== null ? +r.params.get('ch') || 0 : CS ? CS.ch : 0;
    if (!CS || CS.ch !== ch || r.params.get('ch') !== null) newSession(ch);
    let h = '<h1>Cartes</h1><p class="mut">Répétition espacée : une carte sue passe dans la boîte suivante (1, 2, 4, 8 puis 16 jours) ; une carte ratée revient dans 10 minutes.</p>';
    h += chChips('cards-ch', ch);
    const all = cardsOf(ch);
    const boxes = [0, 0, 0, 0, 0, 0];
    for (const c of all) boxes[S.cards[c.id] ? S.cards[c.id].b : 0]++;
    h += `<div class="boxes"><span>Nouvelles : ${boxes[0]}</span>${[1, 2, 3, 4, 5].map((b) => `<span>Boîte ${b} : ${boxes[b]}</span>`).join('')}</div>`;
    h += '<div id="card-zone"></div>';
    return h;
  };
  VIEWS.cartes.after = () => drawCard();
  function drawCard() {
    const z = $('#card-zone');
    if (!z || !CS) return;
    if (CS.i >= CS.queue.length) {
      z.innerHTML = `<div class="flash"><p><b>${CS.done ? `Séance terminée : ${plural(CS.done, 'carte')} revue${CS.done > 1 ? 's' : ''}.` : 'Aucune carte à revoir pour le moment.'}</b></p><p class="mut">Les cartes reviennent selon leur boîte : 1, 2, 4, 8 puis 16 jours.</p><button type="button" class="btn" data-act="cards-more">Nouvelle séance</button></div>`;
      return;
    }
    const c = CARDI.get(CS.queue[CS.i]);
    if (!c) { CS.i++; drawCard(); return; }
    const st = S.cards[c.id];
    z.innerHTML = `<p class="mut">Carte ${CS.i + 1} / ${CS.queue.length}${st ? ` · boîte ${st.b}` : ' · nouvelle'}</p><div class="flash" data-ch="${c.ex.pc}"><div class="side-l">Recto</div><div class="front">${c.r}</div>${CS.flip ? `<div class="back">${c.v}</div>` : ''}</div>`
      + (CS.flip
        ? `<div class="row"><button type="button" class="btn ok" data-act="card-ok">Je savais</button><button type="button" class="btn ko" data-act="card-ko">Je ne savais pas</button><a class="btn" href="#ex-${esc(c.ex.id)}">Voir le corrigé</a></div>`
        : '<div class="row"><button type="button" class="btn pri" data-act="card-flip">Retourner</button></div>');
    post(z); typesetNow(z);
  }
  function gradeCard(ok) {
    const id = CS.queue[CS.i];
    const st = S.cards[id] || { b: 0 };
    const b = ok ? Math.min(5, (st.b || 0) + 1) : 1;
    S.cards[id] = { b, due: ok ? now() + INTERVAL[b] * DAY : now() + 10 * 60000 };
    save();
    CS.i++; CS.done++; CS.flip = false;
    drawCard();
  }

  // ================================================================ défis éclair
  let DS = null;
  const DEFI_MS = 120000;
  function pickDefi(ch, forced) {
    if (forced && EXI.get(forced) && EXI.get(forced).df) return forced;
    let pool = EX.filter((e) => e.df && (!ch || e.pc === ch));
    if (!pool.length) return null;
    const notOk = pool.filter((e) => !(S.defi[e.id] && S.defi[e.id].ok) && (!DS || DS.id !== e.id));
    if (notOk.length) pool = notOk;
    else if (pool.length > 1 && DS) pool = pool.filter((e) => e.id !== DS.id);
    return pool[Math.floor(Math.random() * pool.length)].id;
  }
  VIEWS.defis = (r) => {
    const ch = r.params.get('ch') !== null ? +r.params.get('ch') || 0 : DS ? DS.ch : 0;
    const id = pickDefi(ch, r.params.get('id'));
    DS = { ch, id, start: now(), ans: null };
    const pool = EX.filter((e) => e.df && (!ch || e.pc === ch));
    const ok = pool.filter((e) => S.defi[e.id] && S.defi[e.id].ok).length;
    let h = '<h1>Défis éclair</h1>';
    h += chChips('defi-ch', ch);
    h += `<p class="mut">${ok}/${pool.length} défis réussis${ch ? ` au chapitre ${ch}` : ''}. Deux minutes par défi ; une erreur va au carnet.</p>`;
    h += '<div id="defi-zone"></div>';
    return h;
  };
  VIEWS.defis.after = () => drawDefi();
  function drawDefi() {
    const z = $('#defi-zone');
    if (!z) return;
    if (!DS || !DS.id) { z.innerHTML = '<p class="empty">Aucun défi pour ce choix.</p>'; return; }
    const e = EXI.get(DS.id);
    const d = e.df;
    const answered = DS.ans !== null;
    let h = `<div class="card tx" data-ch="${e.pc}"><div class="row" style="justify-content:space-between"><span class="mut">${e.t}</span><span class="timer" id="timer">${mmss(Math.max(0, DEFI_MS - (now() - DS.start)))}</span></div>${d.q}<div class="choices">`;
    d.c.forEach((c, i) => {
      let cls = 'choice';
      if (answered) { if (i === d.b) cls += ' good'; else if (i === DS.ans) cls += ' bad'; }
      h += `<button type="button" class="${cls}" data-act="defi-ans" data-i="${i}"${answered ? ' disabled' : ''}>${String.fromCharCode(65 + i)}. ${c}</button>`;
    });
    h += '</div>';
    if (answered) {
      const good = DS.ans === d.b;
      h += `<p><b>${good ? 'Bonne réponse.' : DS.ans === -1 ? 'Temps écoulé.' : 'Ce n\'est pas la bonne réponse.'}</b>${good ? '' : ' Ce défi est ajouté au carnet d\'erreurs.'}</p>${d.x}`;
      h += `<div class="row"><button type="button" class="btn pri" data-act="defi-next">Défi suivant</button><a class="btn" href="#ex-${esc(e.id)}">Voir le corrigé</a></div>`;
    }
    h += '</div>';
    z.innerHTML = h;
    post(z); typesetNow(z);
    clearTick();
    if (!answered) {
      TICK = setInterval(() => {
        const left = DEFI_MS - (now() - DS.start);
        const t = $('#timer');
        if (!t) { clearTick(); return; }
        t.textContent = mmss(Math.max(0, left));
        t.classList.toggle('low', left < 20000);
        if (left <= 0) answerDefi(-1);
      }, 250);
    }
  }
  function answerDefi(i) {
    if (!DS || DS.ans !== null) return;
    clearTick();
    DS.ans = i;
    const e = EXI.get(DS.id);
    const ok = i === e.df.b;
    const prev = S.defi[e.id] || { n: 0 };
    S.defi[e.id] = { ok, t: now(), n: (prev.n || 0) + 1 };
    if (ok) doneCarnet('defi', e.id); else addCarnet('defi', e.id);
    save();
    drawDefi();
  }

  // ================================================================ carnet
  VIEWS.carnet = () => {
    const items = carnetOpen().sort((a, b) => b.t - a.t);
    let h = '<h1>Carnet d\'erreurs</h1><p class="mut">Défis ratés, points STOP ratés et corrigés marqués « À revoir ». Retravaille-les puis marque-les.</p>';
    if (!items.length) return h + '<p class="empty">Rien à retravailler pour l\'instant.</p>';
    h += '<ul class="list">';
    for (const c of items) {
      let title = '', link = '#', kind = '';
      if (c.type === 'defi') { const e = EXI.get(c.ref); if (!e) continue; kind = 'Défi raté'; title = e.t; link = `#defis?id=${encodeURIComponent(e.id)}`; }
      else if (c.type === 'ex') { const e = EXI.get(c.ref); if (!e) continue; kind = 'Corrigé à revoir'; title = e.t; link = `#ex-${e.id}`; }
      else if (c.type === 'stop') { const n = STOP_CHAP.get(c.ref); if (n === undefined) continue; kind = `STOP raté, chapitre ${n}`; title = esc(chName(n)); link = `#cours-ch${n}?stop=${encodeURIComponent(c.ref)}`; }
      h += `<li><div class="it"><a href="${esc(link)}" class="it-t" style="text-decoration:none;color:inherit">${title}</a><div class="it-m"><span class="badge ko">${kind}</span><span>${new Date(c.t).toLocaleDateString('fr-FR')}</span></div><div class="row" style="margin-top:8px"><a class="btn" href="${esc(link)}">Retravailler</a><button type="button" class="btn ok" data-act="carnet-done" data-k="${esc(c.type + ':' + c.ref)}">Retravaillé</button></div></div></li>`;
    }
    return h + '</ul>';
  };

  // ================================================================ examen blanc
  VIEWS.examen = () => {
    const X = S.exam;
    if (X && !X.finished) return examRun(X);
    if (X && X.finished) return examResults(X);
    let h = '<h1>Examen blanc</h1><p class="mut">Un sujet est tiré au hasard ; la durée est la somme des durées visées. Énoncés et figures seuls, puis corrigés complets et auto-notation.</p>';
    h += '<div class="card"><h3>Niveau</h3><div>'
      + ['devoir', 'examen', 'td', 'cours'].map((v) => `<label class="check"><input type="checkbox" name="ex-prov" value="${v}"${v === 'devoir' || v === 'examen' ? ' checked' : ''}> ${PROV[v]}</label>`).join('')
      + '</div><h3>Chapitres</h3><div>'
      + [1, 2, 3, 4, 5, 6].map((n) => `<label class="check"><input type="checkbox" name="ex-ch" value="${n}" checked> ${n}</label>`).join('')
      + '</div><label class="field">Durée visée<select id="ex-dur"><option value="60">1 h</option><option value="90">1 h 30</option><option value="120" selected>2 h</option><option value="180">3 h</option></select></label>'
      + '<div class="row"><button type="button" class="btn pri" data-act="exam-compose">Composer un sujet</button></div><div id="exam-prop"></div></div>';
    if (S.exams && S.exams.length) {
      h += '<h2>Notes précédentes</h2><ul class="list">' + S.exams.slice(-10).reverse().map((x) => `<li><div class="it"><div class="it-t">${x.note.toFixed(1).replace('.', ',')} / 20</div><div class="it-m"><span>${new Date(x.t).toLocaleDateString('fr-FR')}</span><span>${plural(x.ids.length, 'exercice')}</span></div></div></li>`).join('') + '</ul>';
    }
    return h;
  };
  let PROPOSAL = null;
  function composeExam() {
    const provs = $$('input[name=ex-prov]:checked').map((i) => i.value);
    const chs = $$('input[name=ex-ch]:checked').map((i) => +i.value);
    const target = +$('#ex-dur').value;
    const pool = shuffle(EX.filter((e) => provs.includes(e.n) && chs.includes(e.pc)));
    const pick = [];
    let tot = 0;
    for (const e of pool) {
      if (tot >= target - 5) break;
      if (tot + e.d <= target + 10) { pick.push(e.id); tot += e.d; }
    }
    if (!pick.length && pool.length) { pick.push(pool[0].id); tot = pool[0].d; }
    PROPOSAL = pick;
    const z = $('#exam-prop');
    if (!pick.length) { z.innerHTML = '<p class="empty">Aucun exercice ne correspond à ces choix.</p>'; return; }
    z.innerHTML = `<h3>Sujet proposé · ${tot} min</h3><ul class="list">${pick.map((id) => { const e = EXI.get(id); return `<li><div class="it"><div class="it-t">${e.t}</div><div class="it-m"><span class="badge acc">${PROV[e.n]}</span><span>${e.d} min</span></div></div></li>`; }).join('')}</ul><div class="row"><button type="button" class="btn pri" data-act="exam-start">Commencer</button><button type="button" class="btn" data-act="exam-compose">Tirer un autre sujet</button></div>`;
    post(z);
  }
  function examRun(X) {
    let h = `<div class="exam-bar"><div><div class="mut">Temps restant</div><div class="timer" id="exam-timer">${mmss(X.start + X.dur * 60000 - now())}</div></div><button type="button" class="btn pri" data-act="exam-end">Terminer et corriger</button></div>`;
    h += `<h1>Examen blanc</h1><p class="mut">${plural(X.ids.length, 'exercice')} · ${X.dur} min. Rédige sur papier comme le jour de l'examen.</p>`;
    X.ids.forEach((id, k) => {
      const e = EXI.get(id);
      if (!e) return;
      try { h += `<section class="exam-ex"><p class="kicker">Exercice ${k + 1} · ${e.d} min</p><h2>${e.t}</h2>${e.en}${origHtml(e, false)}${figsHtml(e)}</section>`; }
      catch (err) { h += '<div class="err-box">Exercice illisible.</div>'; }
    });
    return h;
  }
  VIEWS.examen.after = () => {
    const X = S.exam;
    if (X && !X.finished) {
      TICK = setInterval(() => {
        const t = $('#exam-timer');
        if (!t) { clearTick(); return; }
        const left = X.start + X.dur * 60000 - now();
        t.textContent = left >= 0 ? mmss(left) : `${mmss(-left)} de dépassement`;
        t.classList.toggle('low', left < 5 * 60000);
      }, 1000);
    }
    paintScore();
  };
  function examResults(X) {
    X.grades = X.grades || {};
    let h = '<h1>Correction de l\'examen blanc</h1>';
    const spent = Math.round(((X.end || now()) - X.start) / 60000);
    h += `<p class="mut">Durée prévue ${X.dur} min · temps passé ${spent} min. Note chaque question : juste, partiel ou faux.</p><div class="card flat"><div class="score" id="exam-score"></div><div class="row"><button type="button" class="btn pri" data-act="exam-save">Enregistrer la note et terminer</button><button type="button" class="btn" data-act="exam-drop">Abandonner sans enregistrer</button></div></div>`;
    X.ids.forEach((id, k) => {
      const e = EXI.get(id);
      if (!e) return;
      h += `<section class="exam-ex"><p class="kicker">Exercice ${k + 1}</p>`;
      try {
        h += renderFiche(e, { exam: true, open: true });
        h += '<h3>Auto-notation</h3>' + (e.q || []).map((q, i) => {
          const g = (X.grades[id] || [])[i];
          return `<div><div class="mut">${q.q}</div><div class="grade">${[[1, 'Juste'], [0.5, 'Partiel'], [0, 'Faux']].map(([v, l]) => `<button type="button" class="btn${g === v ? ' on' : ''}" data-act="exam-grade" data-id="${esc(id)}" data-i="${i}" data-v="${v}">${l}</button>`).join('')}</div></div>`;
        }).join('');
      } catch (err) { h += '<div class="err-box">Corrigé illisible.</div>'; }
      h += '</section>';
    });
    return h;
  }
  function examScore(X) {
    let n = 0, s = 0, graded = 0;
    for (const id of X.ids) {
      const e = EXI.get(id);
      if (!e) continue;
      (e.q || []).forEach((q, i) => { n++; const g = (X.grades[id] || [])[i]; if (g !== undefined && g !== null) { s += g; graded++; } });
    }
    return { n, s, graded, note: n ? (20 * s) / n : 0 };
  }
  function paintScore() {
    const z = $('#exam-score');
    if (!z || !S.exam) return;
    const r = examScore(S.exam);
    z.textContent = `${r.note.toFixed(1).replace('.', ',')} / 20`;
    z.insertAdjacentHTML('beforeend', `<div class="mut">${r.graded}/${r.n} questions notées</div>`);
  }

  // ================================================================ formulaire
  let REF_CH = -1;
  VIEWS.formulaire = () => {
    let h = '<h1>Formulaire</h1><p class="mut">Notations, définitions et formules du cours, par chapitre, avec leur référence. Les sections secondaires sont repliées.</p>';
    h += `<label class="field">Rechercher<input type="search" id="ref-q" placeholder="γsat, Darcy, Terzaghi, Cc…" autocomplete="off"></label>`;
    h += `<div class="chips">${[[-1, 'Tous']].concat((DATA.refs || []).map((r) => [r.n, `Ch. ${r.n}`])).map(([v, l]) => `<button type="button" class="chip${REF_CH === v ? ' on' : ''}" data-act="ref-ch" data-v="${v}">${l}</button>`).join('')}</div>`;
    h += '<div id="ref-zone" class="ref"></div>';
    return h;
  };
  VIEWS.formulaire.after = () => {
    drawRef('');
    const q = $('#ref-q');
    let tmr;
    q.addEventListener('input', () => { clearTimeout(tmr); tmr = setTimeout(() => drawRef(q.value), 200); });
  };
  function drawRef(query) {
    const z = $('#ref-zone');
    if (!z) return;
    const words = norm(query).split(/\s+/).filter(Boolean);
    const refs = (DATA.refs || []).filter((r) => words.length || REF_CH < 0 || r.n === REF_CH);
    z.innerHTML = refs.length ? refs.map((r) => `<section data-ref="${r.n}" data-ch="${r.n}"><h2>${esc(r.title)}</h2>${r.html}</section>`).join('') : '<p class="empty">Le formulaire n\'est pas encore chargé.</p>';
    if (words.length) {
      for (const sec of $$('.ref-sec', z)) {
        const ok = words.every((w) => norm(sec.textContent).includes(w));
        sec.hidden = !ok;
        if (ok && sec.tagName === 'DETAILS') sec.open = true;
      }
      for (const s of $$('section[data-ref]', z)) s.hidden = !$$('.ref-sec', s).some((x) => !x.hidden);
      if (!$$('section[data-ref]', z).some((s) => !s.hidden)) z.insertAdjacentHTML('beforeend', '<p class="empty">Aucune formule ne correspond.</p>');
    }
    post(z);
  }

  // Les PDF sont assemblés ici, sans réseau : textes et tracés dans #ms-pdf, images reprises de l'appli.
  let PSTORE = null;
  async function pdfStore() {
    if (PSTORE) return PSTORE;
    const s = atob(document.getElementById('ms-pdf').textContent), b = new Uint8Array(s.length);
    for (let i = 0; i < s.length; i++) b[i] = s.charCodeAt(i);
    const n = b[0] | (b[1] << 8) | (b[2] << 16) | (b[3] << 24);
    const ix = JSON.parse(await new Response(new Response(b.subarray(4, 4 + n)).body.pipeThrough(new DecompressionStream('gzip'))).text());
    return (PSTORE = { ix, data: b.subarray(4 + n) });
  }
  const loadImg = (u) => new Promise((ok, ko) => { const im = new Image(); im.onload = () => ok(im); im.onerror = () => ko(new Error('image illisible')); im.src = u; });
  async function pdfJpeg(ref) {
    const c = document.createElement('canvas'), x = c.getContext('2d');
    if (ref[0] === 't') { // bandeau de sol : la tuile du chapitre, répétée
      const im = await loadImg(TEX[+ref[1]]), w = 276; c.width = 1380; c.height = 254;
      for (let i = 0; i < 5; i++) x.drawImage(im, i * w, 0, w, w);
    } else {
      const im = await loadImg(DATA.img[ref.slice(1)]); c.width = im.naturalWidth; c.height = im.naturalHeight;
      x.fillStyle = '#fff'; x.fillRect(0, 0, c.width, c.height); x.drawImage(im, 0, 0);
    }
    const bl = await new Promise((r) => c.toBlob(r, 'image/jpeg', 0.84));
    if (!bl) throw new Error('image non convertie');
    const u = new Uint8Array(await bl.arrayBuffer()); c.width = c.height = 1; return u;
  }
  async function pdfBuild(k) {
    const { ix, data } = await pdfStore(), D = ix[k], parts = [], off = [];
    let pos = 0;
    const bin = (s) => { const a = new Uint8Array(s.length); for (let i = 0; i < s.length; i++) a[i] = s.charCodeAt(i) & 255; return a; };
    const put = (a) => { if (typeof a === 'string') a = bin(a); parts.push(a); pos += a.length; };
    put('%PDF-1.7\n%\u00e2\u00e3\u00cf\u00d3\n');
    let max = 0;
    for (const [n, dict, ref, len] of D.o) {
      off[n] = pos; max = Math.max(max, n);
      if (ref === undefined) { put(`${n} 0 obj\n${dict}\nendobj\n`); continue; }
      const body = typeof ref === 'string' ? await pdfJpeg(ref) : data.subarray(ref, ref + len);
      put(`${n} 0 obj\n${dict.replace(/>>\s*$/, `/Length ${body.length} >>`)}\nstream\n`); put(body); put('\nendstream\nendobj\n');
    }
    const x0 = pos;
    let t = `xref\n0 ${max + 1}\n0000000000 65535 f \n`;
    for (let i = 1; i <= max; i++) t += off[i] === undefined ? '0000000000 00000 f \n' : `${String(off[i]).padStart(10, '0')} 00000 n \n`;
    put(`${t}trailer\n<< /Size ${max + 1} /Root ${D.r} 0 R /Info ${D.i} 0 R >>\nstartxref\n${x0}\n%%EOF\n`);
    return new Blob(parts, { type: 'application/pdf' });
  }
  async function pdfBlob(k) {
    if (document.getElementById('ms-pdf')) { // version en un seul fichier : les fiches sont incluses telles quelles, les essais assemblés
      const z = JSON.parse(document.getElementById('ms-pdff').textContent)[k]; if (!z) return pdfBuild(k);
      const s = atob(z), u = new Uint8Array(s.length); for (let i = 0; i < s.length; i++) u[i] = s.charCodeAt(i); return new Blob([u], { type: 'application/pdf' });
    }
    const r = await fetch(`pdf/${PDFS[k].f}`).catch(() => { throw Object.assign(new Error('reseau'), { code: 'reseau' }); }); if (!r.ok) throw new Error('fichier introuvable');
    return new Blob([await r.arrayBuffer()], { type: 'application/pdf' });
  }
  window.MSPdf = { keys: () => Object.keys(PDFS), blob: pdfBlob, name: (k) => PDFS[k].f };
  const DLS = window.claude && typeof window.claude.use === 'function' ? window.claude.use('downloads').catch(() => null) : null;
  async function pdfSave(el) {
    const k = el.dataset.k, p = PDFS[k]; if (!p || el.getAttribute('aria-busy') === 'true') return;
    el.setAttribute('aria-busy', 'true'); toast('Préparation du PDF…');
    await new Promise((r) => setTimeout(r, 30));
    try {
      const blob = await pdfBlob(k);
      if (DLS) { // page ouverte dans Claude : l'enregistrement passe par sa demande de confirmation
        const d = await Promise.race([DLS, new Promise((r) => setTimeout(() => r(null), 8000))]);
        if (d) { await d.save({ filename: p.f, data: blob }); toast(`${p.f} enregistré.`); return; }
        toast('Le téléchargement est coupé dans cette vue. Ouvre la page depuis ton compte Claude ou utilise le fichier hors ligne.', true); return;
      }
      const a = document.createElement('a'), u = URL.createObjectURL(blob);
      a.href = u; a.download = p.f; document.body.appendChild(a); a.click(); a.remove(); setTimeout(() => URL.revokeObjectURL(u), 60000);
      toast(`${p.f} téléchargé (${nf(blob.size / 1048576, 1)} Mo).`);
    } catch (e) {
      if (e && e.code === 'declined') toast('Téléchargement annulé.');
      else if (e && e.code === 'reseau') toast('Pas de connexion. Ce PDF doit être téléchargé une première fois avec Internet ; ensuite il reste disponible.', true);
      else toast(`Le PDF n'a pas pu être préparé (${(e && (e.message || e.code)) || 'erreur'}). Réessaie.`, true);
    } finally { el.removeAttribute('aria-busy'); }
  }

  // ================================================================ actions (délégation)
  const ACT = {
    pdf(el) { pdfSave(el); },
    'fch-cache'(el) {
      const f = $('.fch', main), on = f.classList.toggle('cache'); el.setAttribute('aria-pressed', on); el.textContent = on ? 'Tout montrer' : 'Cacher pour me tester';
      for (const v of $$('.fch-v', f)) v.remove();
      if (on) { for (const d of $$('.fch-l dd', f)) d.insertAdjacentHTML('beforeend', '<button type="button" class="fch-v" data-act="fch-vu">Voir</button>'); const y = $('.fch-d', f).getBoundingClientRect().top + scrollY - 130; if (scrollY < y) scrollTo({ top: y, behavior: 'instant' }); }
    },
    'fch-vu'(el) { const d = el.parentElement; el.remove(); d.tabIndex = -1; d.focus({ preventScroll: true }); },
    'mem-st'(el) { const id = el.closest('.mem').id, st = el.dataset.st; if (MM && MM.id === id && MM.st === st) { MM = null; const b = document.getElementById(id); $('.mem-b', b).hidden = true; $('.mem-b', b).innerHTML = ''; memPaint(b); $(`[data-st=${st}]`, b).focus(); } else memOpen(id, st); },
    'mem-sc'(el) { S.memo = Object.assign(memPref(), { scope: el.dataset.v }); save(); memOpen(MM.id, MM.st); },
    'mem-lv'(el) { S.memo = Object.assign(memPref(), { lv: +el.dataset.v }); save(); memOpen(MM.id, MM.st); },
    'mem-how'(el) { S.memo = Object.assign(memPref(), { how: el.dataset.v }); save(); memOpen(MM.id, MM.st); },
    'mem-lu'() { const p = (S.mem || {})[MM.id] || {}, r = Math.min(9, (p.r || 0) + 1); memSave(MM.id, 'r', r); toast(r >= 3 ? 'Trois lectures faites. Passe au texte à trous.' : `Lecture ${r} enregistrée.`); memDraw(true); },
    'mem-next'() { memOpen(MM.id, MEM_ST[MEM_ST.findIndex((x) => x[0] === MM.st) + 1][0]); },
    'mem-re'() { memOpen(MM.id, MM.st); },
    'mem-bad'() { memOpen(MM.id, 'lettres', MM.bad); },
    'mem-cmp'() { MM.cmp = true; memDraw(true); },
    'mem-fx'(el) { const r = el.nextElementSibling; r.hidden = false; el.remove(); tex1(r); },
    'mem-mot'(el) { const s = document.createElement('span'); s.className = 'tr-ok'; s.textContent = el.dataset.w; el.replaceWith(s); },
    'mem-pl'(el) { el.textContent = el.dataset.w; el.classList.add('on'); el.removeAttribute('data-act'); },
    'mem-ind'() { const c = memCur(); if (!c) return; const w = Array.from(c.dataset.w), v = Array.from(c.value); let k = 0; while (k < v.length && k < w.length && norm(v[k]) === norm(w[k])) k++; c.dataset.a = '1'; c.value = w.slice(0, k + 1).join(''); c.classList.remove('ko'); if (k + 1 >= w.length) memSolve(c, true); else c.focus(); },
    'mem-mot1'() { const c = memCur(); if (c) memSolve(c, true); },
    'mem-tout'() { for (const c of memLeft()) { if (MM.n < MM.total) memSolve(c, true, false); } },
    'mem-ver'(el) { const f = el.closest('.mf'), i = +f.dataset.i; memFill(f, memList()[i], MM.st, true); $('footer', f).innerHTML = `<span>Avant de vérifier :</span><button type="button" class="btn sm ok" data-act="mem-j" data-v="1">Je savais</button><button type="button" class="btn sm ko" data-act="mem-j" data-v="0">À revoir</button>`; f.classList.add('vu'); },
    'mem-j'(el) { memJudge(el.closest('.mf'), el.dataset.v === '1'); },
    'site-ct'(el) { S.site.ct = +el.dataset.v; save(); siteUpd(); },
    theme() { S.theme = S.theme === '' ? 'light' : S.theme === 'light' ? 'dark' : ''; save(); applyTheme(); },
    unlock(el) { S.open[+el.dataset.n] = true; save(); rerender(); },
    'stop-show'(el) { showStop(el.closest('.stop')); },
    'stop-ok'(el) { const s = el.closest('.stop'); S.stop[s.dataset.stop] = 'ok'; doneCarnet('stop', s.dataset.stop); save(); paintStop(s); },
    'stop-ko'(el) { const s = el.closest('.stop'); S.stop[s.dataset.stop] = 'ko'; addCarnet('stop', s.dataset.stop); save(); paintStop(s); },
    niv(el) { S.f.niv = el.dataset.v; save(); LIMIT = 40; for (const c of $$('[data-act=niv]', main)) c.classList.toggle('on', c === el); drawList(); },
    grp(el) { S.f.grp = el.dataset.v; save(); LIMIT = 40; for (const c of $$('[data-act=grp]', main)) c.classList.toggle('on', c === el); drawList(); },
    more() { LIMIT += 40; drawList(); },
    zoom(el) { const im = $('img', el) || el; if (!im.src) images(el.parentElement || el); openLightbox(im.src, im.alt); },
    'lb-close'() { closeLightbox(); },
    'q-step'(el) { reveal(el.closest('.q'), 'step'); },
    'q-para'(el) { reveal(el.closest('.q'), 'para'); },
    'q-all'(el) { reveal(el.closest('.q'), 'all'); },
    'q-hide'(el) { reveal(el.closest('.q'), 'hide'); },
    'all-open'(el) { const root = el.closest('article, section.exam-ex') || main; for (const q of $$('.q', root)) reveal(q, 'all'); },
    'all-close'(el) { const root = el.closest('article, section.exam-ex') || main; for (const q of $$('.q', root)) reveal(q, 'hide'); },
    'mark-ok'(el) { const id = el.dataset.id; S.ex[id] = 'ok'; doneCarnet('ex', id); save(); rerender(); },
    'mark-rev'(el) { const id = el.dataset.id; S.ex[id] = 'rev'; addCarnet('ex', id); save(); rerender(); },
    'cards-ch'(el) { location.hash = `#cartes?ch=${el.dataset.v}`; },
    'cards-more'() { newSession(CS ? CS.ch : 0); drawCard(); },
    'card-flip'() { CS.flip = true; drawCard(); },
    'card-ok'() { gradeCard(true); },
    'card-ko'() { gradeCard(false); },
    'defi-ch'(el) { location.hash = `#defis?ch=${el.dataset.v}`; },
    'defi-ans'(el) { answerDefi(+el.dataset.i); },
    'defi-next'() {
      const id = pickDefi(DS ? DS.ch : 0, null);
      DS = { ch: DS ? DS.ch : 0, id, start: now(), ans: null };
      if (/[?&]id=/.test(location.hash)) { history.replaceState(null, '', `#defis?ch=${DS.ch}`); }
      drawDefi();
      const z = $('#defi-zone'); if (z) z.scrollIntoView({ block: 'nearest' });
    },
    'carnet-done'(el) { const c = S.carnet[el.dataset.k]; if (c) { c.done = true; save(); } rerender(); },
    'exam-compose'() { composeExam(); },
    'exam-start'() {
      if (!PROPOSAL || !PROPOSAL.length) return;
      const dur = PROPOSAL.reduce((a, id) => a + (EXI.get(id) ? EXI.get(id).d : 0), 0);
      S.exam = { ids: PROPOSAL, start: now(), dur, finished: false, grades: {} };
      save(); rerender();
    },
    'exam-end'() { if (!S.exam) return; S.exam.finished = true; S.exam.end = now(); save(); rerender(); },
    'exam-grade'(el) {
      const X = S.exam; if (!X) return;
      const id = el.dataset.id, i = +el.dataset.i, v = +el.dataset.v;
      (X.grades[id] = X.grades[id] || [])[i] = v;
      save();
      for (const b of $$(`[data-act=exam-grade][data-id="${cssq(id)}"][data-i="${i}"]`, main)) b.classList.toggle('on', b === el);
      paintScore();
    },
    'exam-save'() {
      const X = S.exam; if (!X) return;
      const r = examScore(X);
      S.exams = (S.exams || []).concat([{ t: now(), ids: X.ids, note: r.note }]).slice(-50);
      S.exam = null; save(); rerender();
    },
    'exam-drop'() { S.exam = null; save(); rerender(); },
    'ref-ch'(el) { REF_CH = +el.dataset.v; for (const c of $$('[data-act=ref-ch]', main)) c.classList.toggle('on', c === el); const q = $('#ref-q'); drawRef(q ? q.value : ''); },
  };
  document.addEventListener('click', (ev) => {
    const el = ev.target.closest('[data-act]');
    if (el && !el.disabled) {
      const fn = ACT[el.dataset.act];
      if (fn) {
        ev.preventDefault();
        try { fn(el, ev); } catch (e) { /* une action ratée ne doit pas casser la page */ }
        return;
      }
    }
    // figures-images des corrigés : agrandissables aussi
    const z = ev.target.closest('img.zoomable');
    if (z && z.src) openLightbox(z.src, z.alt);
  });
  // blocs repliés ouverts : charger les maths et images qu'ils contiennent
  document.addEventListener('toggle', (ev) => { if (ev.target.open) { images(ev.target); typesetNow(ev.target); } }, true);

  // ================================================================ LABOS INTERACTIFS (mécanique des sols)
  // Inséré dans app.js au build (même portée : $, $$, esc, kx, main, VIEWS, ACT, S, save, EXI, CHI…).
  // Solveurs : window.SolSolve (app/labsolve.js). Figures : window.SolFig (lib/figures.mjs empaqueté).
  const LS = window.SolSolve;
  const FG = window.SolFig;
  const LAB_KEY = 'mecasol-labo-v1';
  let LABST = {};
  try { LABST = JSON.parse(localStorage.getItem(LAB_KEY) || '{}') || {}; } catch (e) { LABST = {}; }
  function labSave() { try { localStorage.setItem(LAB_KEY, JSON.stringify(LABST)); } catch (e) { /* facultatif */ } }
  const deep = (o) => JSON.parse(JSON.stringify(o));
  const D2R = Math.PI / 180;
  // nombres à la française
  function nf(v, d = 2) {
    if (typeof v !== 'number' || !isFinite(v)) return '—';
    const p = Math.pow(10, d);
    let r = Math.round(v * p) / p;
    if (Math.abs(r) < 0.5 / p) r = 0;
    let s = Math.abs(r).toFixed(d);
    if (s.includes('.')) s = s.replace(/0+$/, '').replace(/\.$/, '');
    let [ip, dp] = s.split('.');
    if (ip.length > 3) ip = ip.replace(/\B(?=(\d{3})+(?!\d))/g, '\u202f');
    return (r < 0 ? '\u2212' : '') + ip + (dp ? ',' + dp : '');
  }
  const ns = (v) => { const a = Math.abs(v); return a >= 1000 ? nf(v, 0) : a >= 100 ? nf(v, 1) : a >= 10 ? nf(v, 2) : a >= 0.01 || a === 0 ? nf(v, 3) : sci(v); };
  function sci(v, d = 2) {
    if (!isFinite(v)) return '—';
    if (v === 0) return '0';
    const e = Math.floor(Math.log10(Math.abs(v)));
    return `${nf(v / Math.pow(10, e), d)} × 10<sup>${e}</sup>`;
  }
  // 1,2×10⁻⁴ en texte simple (étiquettes SVG)
  function sciTxt(v, d = 2) {
    if (!isFinite(v) || v === 0) return nf(v, d);
    const e = Math.floor(Math.log10(Math.abs(v)));
    const sup = String(e).replace(/-/g, '⁻').replace(/\d/g, (c) => '⁰¹²³⁴⁵⁶⁷⁸⁹'[c]);
    return `${nf(v / Math.pow(10, e), d)}×10${sup}`;
  }
  // nombre pour KaTeX : virgule décimale
  const tn = (v, d = 3) => {
    if (!isFinite(v)) return '\\text{—}';
    const a = Math.abs(v);
    if (a !== 0 && (a < 1e-3 || a >= 1e6)) { const e = Math.floor(Math.log10(a)); return `${nf(v / Math.pow(10, e), d).replace(',', '{,}').replace('\u2212', '-')}\\cdot10^{${e}}`; }
    return nf(v, d).replace(',', '{,}').replace('\u2212', '-').replace(/\u202f/g, '\\,');
  };

  // ---------------------------------------------------------------- contrôles
  function ctl(key, label, val, o = {}) {
    const min = o.min ?? 0, max = o.max ?? 100, step = o.step ?? 1, unit = o.u || '';
    const range = o.noRange ? '' : `<input type="range" data-k="${key}" min="${min}" max="${max}" step="${step}" value="${val}" aria-label="${esc(strip(label))}">`;
    return `<div class="ctl${o.noRange ? ' ctl-n' : ''}"><label><span class="ctl-l">${label}</span><span class="ctl-in"><input type="number" class="num" data-k="${key}" value="${+(+val).toPrecision(6)}" step="any" inputmode="decimal">${unit ? `<span class="u">${unit}</span>` : ''}</span></label>${range}</div>`;
  }
  function sel(key, label, val, opts) {
    return `<label class="ctl ctl-s"><span class="ctl-l">${label}</span><select data-k="${key}">${opts.map(([v, l]) => `<option value="${esc(v)}"${String(v) === String(val) ? ' selected' : ''}>${esc(l)}</option>`).join('')}</select></label>`;
  }
  const cell = (key, val, o = {}) => `<input type="${o.text ? 'text' : 'number'}" class="num cell${o.w ? ' w' + o.w : ''}" data-k="${key}" value="${o.text ? esc(val) : +(+val).toPrecision(6)}"${o.text ? '' : ' step="any" inputmode="decimal"'} aria-label="${esc(o.lab || key)}">`;
  function getPath(o, p) { return p.split('.').reduce((a, k) => (a == null ? a : a[k]), o); }
  function setPath(o, p, v) { const ks = p.split('.'); let a = o; for (let i = 0; i < ks.length - 1; i++) a = a[ks[i]]; a[ks[ks.length - 1]] = v; }
  const bigVal = (lab, val, unit, cls = '') => `<div class="kv${cls ? ' ' + cls : ''}"><div class="kv-l">${lab}</div><div class="kv-v">${val}${unit ? `<span class="kv-u"> ${unit}</span>` : ''}</div></div>`;
  // liaison générique : data-k -> état ; upd() rafraîchit ; onStruct(k) pour un select qui change la structure
  function bindCtl(root, st, upd, onStruct) {
    let raf = 0;
    const sched = () => { if (!raf) raf = requestAnimationFrame(() => { raf = 0; upd(); }); };
    root.addEventListener('input', (ev) => {
      const el = ev.target, k = el.dataset && el.dataset.k;
      if (!k || el.tagName === 'SELECT') return;
      let v;
      if (el.type === 'checkbox') v = el.checked;
      else if (el.type === 'text') v = el.value;
      else { v = parseFloat(String(el.value).replace(',', '.')); if (!isFinite(v)) return; }
      setPath(st, k, v);
      if (el.type !== 'checkbox' && el.type !== 'text') for (const o of $$(`[data-k="${cssq(k)}"]`, root)) if (o !== el) o.value = +(+v).toPrecision(6);
      if (el.dataset.struct) { if (onStruct) onStruct(k); } else sched();
    });
    root.addEventListener('change', (ev) => {
      const el = ev.target;
      if (el.tagName === 'SELECT' && el.dataset.k) {
        const raw = el.value;
        setPath(st, el.dataset.k, raw !== '' && isFinite(+raw) ? +raw : raw);
        if (onStruct) onStruct(el.dataset.k); else upd();
      }
    });
  }
  function figBox(dsl, cls = '') {
    try {
      const r = FG.renderFigure(dsl);
      const m = /<svg[^>]*\swidth="(\d+(?:\.\d+)?)"/.exec(r.svg);
      const W = m ? +m[1] : 500;
      const svg = r.svg.replace(/^<svg/, `<svg style="width:100%;max-width:${Math.ceil(W)}px;min-width:${Math.round(Math.min(W, 300))}px"`);
      return `<div class="fig lab-f${cls ? ' ' + cls : ''}">${svg}</div>`;
    } catch (e) { return `<div class="err-box">Figure impossible : ${esc(e.message)}</div>`; }
  }
  const formula = (items) => `<div class="lab-fx">${items.map((t) => `<div class="fx">${kx(t, true)}</div>`).join('')}</div>`;
  const warnBox = (list) => (list && list.length ? `<div class="lab-warn">${list.map((w) => `<p>${w}</p>`).join('')}</div>` : '');

  // ---------------------------------------------------------------- registre des labos
  const LABS = [
    { k: 'phases', t: 'Phases', d: 'Trois paramètres connus : le diagramme des phases et tous les autres paramètres.', ch: [1] },
    { k: 'granulo', t: 'Granulométrie', d: 'Tamisats ou refus : courbe, D10, D30, D60, Cu, Cc et classe du sol.', ch: [1] },
    { k: 'proctor', t: 'Proctor', d: 'Points de l\'essai : parabole, optimum et courbe de saturation.', ch: [2] },
    { k: 'permea', t: 'Perméabilité', d: 'Perméamètres à charge constante ou variable, couches stratifiées.', ch: [3] },
    { k: 'contraintes', t: 'Profil de contraintes', d: 'Couches, nappe, surcharge : σv, u et σ\'v en fonction de la profondeur.', ch: [3, 4] },
    { k: 'boussinesq', t: 'Contraintes sous charges', d: 'Boussinesq, rectangle (Newmark), cercle, bande : Δσz(z).', ch: [4] },
    { k: 'consol', t: 'Consolidation', d: 'Courbe e–log σ\', tassement d\'une couche, temps de Terzaghi.', ch: [5] },
    { k: 'mohr', t: 'Mohr-Coulomb', d: 'Essais à la rupture : cercles, enveloppe, c, φ et plan de rupture.', ch: [6] },
  ];
  const LABI = new Map(LABS.map((l) => [l.k, l]));
  const LAB_ICON = {
    phases: '<rect x="28" y="6" width="24" height="52" stroke-width="1.6"/><path d="M28 20h24M28 34h24" stroke-width="1.2"/><rect class="wt" x="28" y="20" width="24" height="14" fill="currentColor" fill-opacity=".25" stroke="none"/><path d="M22 6v52M58 6v52" stroke-width="1" stroke-dasharray="2 3"/>',
    granulo: '<path d="M8 56V6M8 56h66" stroke-width="1.3"/><path d="M12 54C26 52 30 40 38 26S56 10 72 8" stroke-width="2"/><path d="M8 50h30M38 26v30" stroke-width="1" stroke-dasharray="2 3"/>',
    proctor: '<path d="M8 56V6M8 56h66" stroke-width="1.3"/><path d="M14 48C26 18 36 14 44 18S60 38 70 46" stroke-width="2"/><path class="wt" d="M22 8C34 20 48 30 72 36" stroke-width="1.3" stroke-dasharray="4 3"/>',
    permea: '<rect x="28" y="22" width="24" height="30" stroke-width="1.6"/><path d="M30 22v30M50 22v30" stroke-width=".6" stroke-dasharray="1 2"/><path class="wt" d="M40 4v18M36 10h8" stroke-width="1.6"/><path class="wt" d="M40 52v8M36 58l4 4 4-4" stroke-width="1.6"/>',
    contraintes: '<path d="M10 8h60" stroke-width="2"/><path d="M14 8v48" stroke-width="1"/><path d="M14 8L60 56" stroke-width="2"/><path class="wt" d="M14 24L34 56" stroke-width="1.6" stroke-dasharray="4 3"/><path class="wt" d="M8 24h12" stroke-width="1.4"/>',
    boussinesq: '<path d="M6 16h68" stroke-width="2"/><path d="M40 2v11" stroke-width="2"/><path d="M40 14l-4-7h8z" fill="currentColor" stroke="none"/><path d="M40 16c-18 0-22 14-18 26s12 16 18 16 14-4 18-16-0-26-18-26z" stroke-width="1.1" stroke-dasharray="3 2"/><path d="M40 16c-9 0-11 7-9 13s6 8 9 8 7-2 9-8 0-13-9-13z" stroke-width="1.2"/>',
    consol: '<path d="M8 56V6M8 56h66" stroke-width="1.3"/><path d="M10 12C24 14 30 18 36 24S56 44 72 52" stroke-width="2"/><path d="M36 8v48" stroke-width="1" stroke-dasharray="3 3"/>',
    mohr: '<path d="M4 50h72" stroke-width="1.3"/><path d="M16 50a12 12 0 0 1 24 0M26 50a20 20 0 0 1 40 0" stroke-width="1.7"/><path d="M4 38L76 14" stroke-width="2"/>',
  };
  const labIcon = (k, w = 80) => `<svg class="lab-ico" viewBox="0 0 80 64" width="${w}" height="${Math.round(w * 0.8)}" fill="none" stroke="currentColor" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true">${LAB_ICON[k] || ''}</svg>`;
  function relatedEx(k) {
    const out = [];
    for (const e of EX) { if (out.length >= 4) break; if ((e.lab || []).some((p) => p.k === k)) out.push(e.id); }
    const l = LABI.get(k);
    for (const e of EX) { if (out.length >= 4) break; if (!out.includes(e.id) && l.ch.includes(e.pc)) out.push(e.id); }
    return out;
  }

  VIEWS.labo = () => {
    let h = '<h1>Labos</h1><p class="mut">Huit bancs de calcul : chaque valeur change la figure, les formules et les résultats en direct, avec les notations du cours du Pr M. Ba.</p>';
    if (typeof essaisCard === 'function') h += `<div class="lab-grid es-top">${essaisCard()}</div>`;
    h += '<div class="lab-grid">';
    for (const l of LABS) h += `<a class="lab-card" href="#labo-${l.k}" data-ch="${l.ch[l.ch.length - 1]}"><i class="plate">${labIcon(l.k)}</i><div><div class="lab-card-t">${l.t}</div><div class="mut">${l.d}</div></div></a>`;
    return h + '</div>';
  };
  function labFrame(k, body, note) {
    const l = LABI.get(k);
    const rel = relatedEx(k);
    S.last = { hash: `#labo-${k}`, label: `Labo : ${l.t}` }; save();
    let h = `<div class="lab" data-lab="${k}"><header class="ch-h bleed"><div class="ch-x"></div><div class="ch-t es-t0"><i class="plate">${labIcon(k, 76)}</i><div><p class="kicker"><a href="#labo">Labos</a> / ${l.ch.length > 1 ? 'chapitres' : 'chapitre'} ${l.ch.join(' et ')}</p><h1>${l.t}</h1></div></div></header>`;
    if (note) h += `<p class="lab-note">${note}</p>`;
    if (typeof essaisForLab === 'function') h += essaisForLab(k);
    h += body;
    h += `<div class="lab-links"><div class="lab-links-h">Pour aller plus loin</div><div class="row">${l.ch.map((n) => (CHI.get(n) ? `<a class="btn" href="#cours-ch${n}">Cours, chapitre ${n}</a>` : '')).join('')}</div>`;
    if (rel.length) h += `<ul class="list">${rel.map((id) => { const e = EXI.get(id); return `<li><a class="it" href="#ex-${esc(id)}"><div class="it-t">${e.t}</div><div class="it-m"><span class="badge acc">${PROV[e.n] || e.n}</span><span>Ch. ${e.ch.join(', ')}</span></div></a></li>`; }).join('')}</ul>`;
    return h + '</div></div>';
  }
  function presetFrom(r, k) {
    const id = r.params && r.params.get('ex');
    if (!id) return null;
    const e = EXI.get(id);
    const p = e && (e.lab || []).find((q) => q.k === k);
    return p ? { e, p } : null;
  }
  function presetNote(pr) {
    if (!pr) return '';
    const n = pr.p.notes && pr.p.notes.length ? ` Données reprises de la figure, sauf : ${esc(pr.p.notes.join(' ; '))}.` : ' Données reprises de la figure.';
    return `Chargé depuis <a href="#ex-${esc(pr.e.id)}">${pr.e.t}</a>.${n}`;
  }
  // gabarit : scène (figures + résultats) puis contrôles
  const stage = (inner) => `<div class="lab-stage">${inner}</div>`;
  const obs = '<div class="lab-obs"><div class="lab-obs-h">Ce que tu observes</div><div id="lab-obs"></div></div>';
  const SOL_OPTS = [['sable', 'Sable'], ['gravier', 'Gravier'], ['limon', 'Limon'], ['argile', 'Argile'], ['tourbe', 'Tourbe'], ['remblai', 'Remblai'], ['roche', 'Roche']];

  // ================================================================ (a) PHASES
  const PH = [
    ['w', 'w (teneur en eau)', '%', 100], ['e', 'e (indice des vides)', '', 1], ['n', 'n (porosité)', '%', 100], ['Sr', 'S<sub>r</sub> (degré de saturation)', '%', 100],
    ['g', 'γ (poids volumique humide)', 'kN/m³', 1], ['gd', 'γ<sub>d</sub> (sec)', 'kN/m³', 1], ['gs', 'γ<sub>s</sub> (des grains)', 'kN/m³', 1], ['gsat', 'γ<sub>sat</sub> (saturé)', 'kN/m³', 1],
  ];
  const PH_DEF = () => ({ known: ['gs', 'e', 'w'], val: { w: 10, e: 0.65, n: 39.4, Sr: 40.8, g: 17.67, gd: 16.06, gs: 26.5, gsat: 20, }, gw: 10, base: 'Vs' });
  VIEWS['labo-phases'] = () => {
    if (!LABST.phases) LABST.phases = PH_DEF();
    const st = LABST.phases;
    const rows = PH.map(([k, lab, u]) => `<tr data-row="${k}"><td><label class="check sm"><input type="checkbox" data-ph="${k}"${st.known.includes(k) ? ' checked' : ''}> <span>${lab}</span></label></td><td>${cell(`val.${k}`, st.val[k], { lab })}</td><td class="u">${u}</td></tr>`).join('');
    const body = `<p class="mut">Coche exactement <b>trois</b> paramètres connus et saisis leur valeur : le labo calcule les cinq autres et dessine le diagramme des phases. Les valeurs non cochées sont recalculées.</p>`
      + stage(`<div class="lab-two"><div id="ph-fig"></div><div><div id="ph-vals"></div>${obs}</div></div><div id="ph-fx"></div>`)
      + `<div class="lab-ctls"><fieldset><legend>Paramètres (3 connus)</legend><div class="tbl"><table class="ed-t ph-t"><tbody>${rows}</tbody></table></div></fieldset><fieldset><legend>Réglages</legend>${sel('gw', 'γ<sub>w</sub>', st.gw, [[10, '10 kN/m³'], [9.81, '9,81 kN/m³']])}${sel('base', 'Diagramme dessiné pour', st.base, [['Vs', 'Vs = 1 m³'], ['V', 'V = 1 m³']])}</fieldset></div>`;
    return labFrame('phases', body);
  };
  VIEWS['labo-phases'].after = () => {
    const root = $('.lab', main), st = LABST.phases;
    const upd = () => {
      const known = {};
      for (const k of st.known) { const f = PH.find((p) => p[0] === k)[3]; known[k] = st.val[k] / f; }
      const r = LS.phases(known, st.gw);
      for (const tr of $$('tr[data-row]', root)) tr.classList.toggle('on', st.known.includes(tr.dataset.row));
      if (!r.ok) {
        $('#ph-vals', root).innerHTML = `<div class="err-box">${esc(r.err)}</div>`;
        $('#ph-fig', root).innerHTML = ''; $('#ph-fx', root).innerHTML = ''; $('#lab-obs', root).innerHTML = '';
        return;
      }
      const v = r.v;
      // recopier les valeurs calculées dans les champs non cochés
      for (const [k, , , f] of PH) if (!st.known.includes(k)) { st.val[k] = +(v[k] * f).toPrecision(5); const inp = $(`[data-k="val.${k}"]`, root); if (inp && document.activeElement !== inp) inp.value = st.val[k]; }
      const card = (k, lab, val, u) => bigVal(lab, val, u, st.known.includes(k) ? 'kv-k' : 'kv-b');
      $('#ph-vals', root).innerHTML = `<div class="kvs kvs-c">${card('w', 'w', nf(v.w * 100, 2), '%')}${card('e', 'e', nf(v.e, 4), '')}${card('n', 'n', nf(v.n * 100, 2), '%')}${card('Sr', 'S<sub>r</sub>', nf(v.Sr * 100, 2), '%')}${card('g', 'γ', nf(v.g, 3), 'kN/m³')}${card('gd', 'γ<sub>d</sub>', nf(v.gd, 3), 'kN/m³')}${card('gs', 'γ<sub>s</sub>', nf(v.gs, 3), 'kN/m³')}${card('gsat', 'γ<sub>sat</sub>', nf(v.gsat, 3), 'kN/m³')}${bigVal("γ' = γ<sub>sat</sub> − γ<sub>w</sub>", nf(v.gp, 3), 'kN/m³')}</div>` + warnBox(r.warn);
      // diagramme : Vs = 1 ou V = 1
      const k = st.base === 'V' ? 1 / (1 + v.e) : 1;
      const Vs = k, Vv = v.e * k, Vw = v.Sr * v.e * k, Va = Vv - Vw;
      $('#ph-fig', root).innerHTML = figBox({ type: 'phases', V: { a: Math.max(0, Va), w: Vw, s: Vs }, W: { w: Vw * st.gw, s: v.gs * Vs }, unite_V: 'm³', unite_W: 'kN', txt: st.base === 'V' ? 'pour V = 1 m³' : 'pour Vs = 1 m³' });
      const gw = st.gw;
      $('#ph-fx', root).innerHTML = formula([
        `e = \\dfrac{V_v}{V_s} = ${tn(v.e, 4)} \\qquad n = \\dfrac{e}{1+e} = \\dfrac{${tn(v.e, 4)}}{${tn(1 + v.e, 4)}} = ${tn(v.n, 4)}`,
        `\\gamma_d = \\dfrac{\\gamma_s}{1+e} = \\dfrac{${tn(v.gs)}}{${tn(1 + v.e, 4)}} = ${tn(v.gd)}\\ \\text{kN/m}^3`,
        `w = \\dfrac{S_r\\,e\\,\\gamma_w}{\\gamma_s} = \\dfrac{${tn(v.Sr, 4)}\\times${tn(v.e, 4)}\\times${tn(gw, 2)}}{${tn(v.gs)}} = ${tn(v.w, 4)}`,
        `\\gamma = \\gamma_d(1+w) = ${tn(v.gd)}\\times${tn(1 + v.w, 4)} = ${tn(v.g)}\\ \\text{kN/m}^3`,
        `\\gamma_{sat} = \\dfrac{\\gamma_s + e\\,\\gamma_w}{1+e} = \\dfrac{${tn(v.gs)} + ${tn(v.e, 4)}\\times${tn(gw, 2)}}{${tn(1 + v.e, 4)}} = ${tn(v.gsat)}\\ \\text{kN/m}^3`,
      ]);
      const o = [];
      o.push(v.Sr >= 0.999 ? 'Le sol est saturé : γ = γ<sub>sat</sub> et il n\'y a plus d\'air.' : v.Sr <= 0.001 ? 'Le sol est sec : w = 0 et γ = γ<sub>d</sub>.' : `L'air occupe ${nf((1 - v.Sr) * 100, 1)} % des vides.`);
      o.push('Une même relation, w = S<sub>r</sub> e γ<sub>w</sub>/γ<sub>s</sub>, relie les quatre paramètres « eau » : en fixer trois fixe le quatrième.');
      $('#lab-obs', root).innerHTML = o.join(' ');
      labSave();
    };
    root.addEventListener('change', (ev) => {
      const cb = ev.target.closest('[data-ph]');
      if (!cb) return;
      const k = cb.dataset.ph;
      st.known = st.known.filter((x) => x !== k);
      if (cb.checked) { st.known.push(k); while (st.known.length > 3) { const old = st.known.shift(); const o = $(`[data-ph="${old}"]`, root); if (o) o.checked = false; } }
      upd();
    });
    bindCtl(root, st, upd);
    upd();
  };

  // ================================================================ (b) GRANULOMÉTRIE
  const GR_DEF = () => ({ mode: 'tamisat', rows: [[4.75, 100], [2, 94.51], [0.85, 86.28], [0.425, 74.07], [0.25, 54.87], [0.18, 38.13], [0.15, 9.33], [0.075, 1.65]], refus: [[4.75, 0], [2, 40], [0.85, 60], [0.425, 89], [0.25, 140], [0.18, 122], [0.15, 210], [0.075, 56]], fond: 12 });
  function grRowsHtml(st) {
    if (st.mode === 'refus') {
      return `<table class="ed-t"><thead><tr><th>Tamis D (mm)</th><th>Refus partiel (g)</th><th></th></tr></thead><tbody>${st.refus.map((r, i) => `<tr><td>${cell(`refus.${i}.0`, r[0], { lab: 'Diamètre' })}</td><td>${cell(`refus.${i}.1`, r[1], { lab: 'Refus' })}</td><td><button type="button" class="btn sm" data-act="lab-del" data-what="refus" data-i="${i}" aria-label="Supprimer">×</button></td></tr>`).join('')}<tr><td>Fond</td><td>${cell('fond', st.fond, { lab: 'Fond' })}</td><td></td></tr></tbody></table><button type="button" class="btn sm" data-act="lab-add" data-what="refus">Ajouter un tamis</button>`;
    }
    return `<table class="ed-t"><thead><tr><th>D (mm)</th><th>Tamisat (%)</th><th></th></tr></thead><tbody>${st.rows.map((r, i) => `<tr><td>${cell(`rows.${i}.0`, r[0], { lab: 'Diamètre' })}</td><td>${cell(`rows.${i}.1`, r[1], { lab: 'Tamisat' })}</td><td><button type="button" class="btn sm" data-act="lab-del" data-what="rows" data-i="${i}" aria-label="Supprimer">×</button></td></tr>`).join('')}</tbody></table><button type="button" class="btn sm" data-act="lab-add" data-what="rows">Ajouter un point</button>`;
  }
  VIEWS['labo-granulo'] = (r) => {
    const pr = presetFrom(r, 'granulo');
    let note = '';
    if (pr) { LABST.granulo = Object.assign(GR_DEF(), { mode: 'tamisat', rows: deep(pr.p.pts) }); note = presetNote(pr); }
    if (!LABST.granulo) LABST.granulo = GR_DEF();
    labSave();
    const st = LABST.granulo;
    const body = '<p class="mut">Saisis les tamisats cumulés (ou les refus partiels pesés, avec le fond) : la courbe se trace en semi-log et les diamètres D<sub>10</sub>, D<sub>30</sub>, D<sub>60</sub> sont lus par interpolation linéaire en log D.</p>'
      + stage(`<div id="gr-fig"></div><div id="gr-vals"></div><div id="gr-fx"></div>${obs}`)
      + `<div class="lab-ctls"><fieldset><legend>Données</legend>${sel('mode', 'Saisie', st.mode, [['tamisat', 'Tamisats cumulés (%)'], ['refus', 'Refus partiels (g)']])}<div class="tbl" id="gr-rows">${grRowsHtml(st)}</div></fieldset><fieldset><legend>Seuils du cours</legend><p class="mut">Grave si plus de la moitié des éléments &gt; 80 µm ont D &gt; 2 mm. Moins de 5 % de fines : Gb si C<sub>u</sub> &gt; 4 et 1 &lt; C<sub>c</sub> &lt; 3, Sb si C<sub>u</sub> &gt; 6 et 1 &lt; C<sub>c</sub> &lt; 3, sinon Gm / Sm. Plus de 12 % : GL, GA, SL, SA (limites d'Atterberg). Plus de 50 % &lt; 80 µm : sol fin. C<sub>u</sub> &lt; 2 : granulométrie uniforme (serrée), sinon étalée. USCS : seuils à 0,075 et 4,75 mm, GW si C<sub>u</sub> ≥ 4, SW si C<sub>u</sub> ≥ 6, avec 1 ≤ C<sub>c</sub> ≤ 3.</p></fieldset></div>`;
    return labFrame('granulo', body, note);
  };
  VIEWS['labo-granulo'].after = () => {
    const root = $('.lab', main), st = LABST.granulo;
    const pts = () => {
      if (st.mode !== 'refus') return st.rows.map((r) => [+r[0], +r[1]]);
      const R = st.refus.map((r) => [+r[0], +r[1]]).sort((a, b) => b[0] - a[0]);
      const tot = R.reduce((a, r) => a + r[1], 0) + (+st.fond || 0);
      let c = 0;
      return R.map(([d, m]) => { c += m; return [d, tot ? ((tot - c) / tot) * 100 : 0]; });
    };
    const upd = () => {
      const P = pts();
      const g = LS.granulo(P);
      const rep = [];
      for (const [k, p] of [['D10', 10], ['D30', 30], ['D60', 60]]) if (isFinite(g[k])) rep.push({ x: g[k], y: p, txt: k.replace(/D(\d+)/, 'D_{$1}') });
      const xs = g.P.map((p) => p[0]);
      const xmin = Math.pow(10, Math.floor(Math.log10(Math.min(0.08, ...xs)))), xmax = Math.pow(10, Math.ceil(Math.log10(Math.max(2, ...xs))));
      $('#gr-fig', root).innerHTML = figBox({ type: 'courbe', titre: 'Courbe granulométrique', x: { titre: 'Diamètre des grains D (mm)', log: true, min: xmin, max: xmax }, y: { titre: 'Tamisat cumulé (%)', min: 0, max: 100 }, series: [{ points: g.P, marques: true }], reperes: rep, verticales: [{ x: 0.08, txt: '80 µm' }, { x: 2, txt: '2 mm' }] });
      let tab = '';
      if (st.mode === 'refus') tab = `<div class="tbl"><table><thead><tr><th>D (mm)</th><th>Tamisat (%)</th></tr></thead><tbody>${P.map((p) => `<tr><td>${nf(p[0], 3)}</td><td>${nf(p[1], 2)}</td></tr>`).join('')}</tbody></table></div>`;
      $('#gr-vals', root).innerHTML = `<div class="kvs kvs-c">${bigVal('D<sub>10</sub>', ns(g.D10), 'mm')}${bigVal('D<sub>30</sub>', ns(g.D30), 'mm')}${bigVal('D<sub>60</sub>', ns(g.D60), 'mm')}${bigVal('C<sub>u</sub>', nf(g.Cu, 2), '', 'kv-b')}${bigVal('C<sub>c</sub>', nf(g.Cc, 2), '', 'kv-b')}${bigVal('Fines &lt; 80 µm', nf(g.f80, 1), '%')}</div><div class="kvs"><div class="kv kv-w"><div class="kv-l">Classe LPC (sommaire)</div><div class="kv-v">${esc(g.lpc)}</div><div class="mut">${esc(g.lpcWhy)}</div></div><div class="kv"><div class="kv-l">USCS (sommaire)</div><div class="kv-v">${esc(g.uscs || '—')}</div></div><div class="kv"><div class="kv-l">Granulométrie</div><div class="kv-v">${esc(g.etal || '—')}</div></div></div>${tab}` + warnBox(g.warn.concat(isFinite(g.D10) ? [] : ['D10 hors de la courbe : il faut un tamis où le tamisat descend sous 10 %.']));
      $('#gr-fx', root).innerHTML = formula([
        `C_u = \\dfrac{D_{60}}{D_{10}} = \\dfrac{${tn(g.D60, 4)}}{${tn(g.D10, 4)}} = ${tn(g.Cu, 2)}`,
        `C_c = \\dfrac{D_{30}^2}{D_{10}\\,D_{60}} = \\dfrac{${tn(g.D30, 4)}^2}{${tn(g.D10, 4)}\\times${tn(g.D60, 4)}} = ${tn(g.Cc, 2)}`,
        '\\log D_x = \\log D_1 + \\dfrac{x - T_1}{T_2 - T_1}\\,(\\log D_2 - \\log D_1)\\quad\\text{(entre deux tamis encadrant } x\\text{ \\%)}',
      ]);
      $('#lab-obs', root).innerHTML = isFinite(g.Cu) ? (g.Cu < 2 ? 'Courbe raide : presque tous les grains ont la même taille (granulométrie uniforme), le sol se compacte mal.' : 'Courbe étalée : les petits grains comblent les vides entre les gros. ') + (isFinite(g.Cc) && (g.Cc <= 1 || g.Cc >= 3) ? ' C<sub>c</sub> hors de ]1 ; 3[ : il manque une classe de grains (courbe discontinue ou trop creusée).' : '') : '';
      labSave();
    };
    const restruct = () => { $('#gr-rows', root).innerHTML = grRowsHtml(st); upd(); };
    bindCtl(root, st, upd, (k) => { if (k === 'mode') restruct(); else upd(); });
    root._labAdd = (w) => { const a = st[w]; const last = a[a.length - 1] || [1, 50]; a.push([+(last[0] / 2).toPrecision(3), w === 'rows' ? Math.max(0, last[1] - 10) : 0]); restruct(); };
    root._labDel = (w, i) => { if (st[w].length > 2) st[w].splice(i, 1); restruct(); };
    upd();
  };

  // ================================================================ (c) PROCTOR
  const PR_DEF = () => ({ rows: [[8, 17.2], [10, 17.9], [12, 18.4], [14, 18.3], [16, 17.8]], gs: 26.5, gw: 10, sr: true });
  function prRowsHtml(st) {
    return `<table class="ed-t"><thead><tr><th>w (%)</th><th>γ<sub>d</sub> (kN/m³)</th><th></th></tr></thead><tbody>${st.rows.map((r, i) => `<tr><td>${cell(`rows.${i}.0`, r[0], { lab: 'w' })}</td><td>${cell(`rows.${i}.1`, r[1], { lab: 'γd' })}</td><td><button type="button" class="btn sm" data-act="lab-del" data-what="rows" data-i="${i}" aria-label="Supprimer">×</button></td></tr>`).join('')}</tbody></table><button type="button" class="btn sm" data-act="lab-add" data-what="rows">Ajouter un point</button>`;
  }
  VIEWS['labo-proctor'] = () => {
    if (!LABST.proctor) LABST.proctor = PR_DEF();
    const st = LABST.proctor;
    const body = '<p class="mut">Saisis les points (w, γ<sub>d</sub>) de l\'essai : la parabole des moindres carrés donne l\'optimum ; la courbe de saturation (S<sub>r</sub> = 100 %, zéro vide d\'air) borne la zone possible.</p>'
      + stage(`<div id="pr-fig"></div><div id="pr-vals"></div><div id="pr-fx"></div>${obs}`)
      + `<div class="lab-ctls"><fieldset><legend>Points de l'essai</legend><div class="tbl" id="pr-rows">${prRowsHtml(st)}</div></fieldset><fieldset><legend>Sol</legend>${ctl('gs', 'γ<sub>s</sub>', st.gs, { min: 24, max: 29, step: 0.1, u: 'kN/m³' })}${sel('gw', 'γ<sub>w</sub>', st.gw, [[10, '10 kN/m³'], [9.81, '9,81 kN/m³']])}<label class="check"><input type="checkbox" data-k="sr"${st.sr ? ' checked' : ''}> Tracer aussi S<sub>r</sub> = 80 % et 90 %</label></fieldset></div>`;
    return labFrame('proctor', body);
  };
  VIEWS['labo-proctor'].after = () => {
    const root = $('.lab', main), st = LABST.proctor;
    const upd = () => {
      const P = st.rows.map((r) => [+r[0], +r[1]]);
      const p = LS.proctor(P, st.gs, st.gw);
      const ws = P.map((q) => q[0]);
      const w0 = Math.max(0, Math.floor(Math.min(...ws) - 3)), w1 = Math.ceil(Math.max(...ws) + 4);
      const satS = (Sr, nom, dash) => ({ nom, points: Array.from({ length: 31 }, (_, i) => { const w = w0 + ((w1 - w0) * i) / 30; return [w, st.gs / (1 + (w / 100) * st.gs / (Sr * st.gw))]; }), lisse: true, marques: false, pointille: dash });
      const series = [{ nom: 'Points de l\'essai', points: P, trait: false }];
      if (p.ok) series.push({ nom: 'Parabole ajustée', points: Array.from({ length: 41 }, (_, i) => { const w = Math.min(...ws) - 1 + ((Math.max(...ws) - Math.min(...ws) + 2) * i) / 40; return [w, p.fit(w)]; }), lisse: true, marques: false });
      series.push(satS(1, 'Sr = 100 %', true));
      if (st.sr) { series.push(satS(0.9, 'Sr = 90 %', true)); series.push(satS(0.8, 'Sr = 80 %', true)); }
      const gds = P.map((q) => q[1]).concat(p.ok ? [p.gdmax] : []);
      const ymin = Math.floor(Math.min(...gds) - 0.6), ymax = Math.ceil(Math.max(...gds) + 1.2);
      $('#pr-fig', root).innerHTML = figBox({ type: 'courbe', titre: 'Essai Proctor', x: { titre: 'Teneur en eau w (%)', min: w0, max: w1 }, y: { titre: 'γd (kN/m³)', min: ymin, max: ymax }, series, reperes: p.ok ? [{ x: p.wopt, y: p.gdmax, txt: 'optimum' }] : [] });
      if (!p.ok) { $('#pr-vals', root).innerHTML = `<div class="err-box">${esc(p.err)}</div>`; $('#pr-fx', root).innerHTML = ''; $('#lab-obs', root).innerHTML = ''; return; }
      $('#pr-vals', root).innerHTML = `<div class="kvs kvs-c">${bigVal('w<sub>opt</sub>', nf(p.wopt, 2), '%', 'kv-b')}${bigVal('γ<sub>d max</sub>', nf(p.gdmax, 3), 'kN/m³', 'kv-b')}${bigVal('S<sub>r</sub> à l\'optimum', nf(p.Sropt * 100, 1), '%')}${bigVal('95 % de γ<sub>d max</sub>', nf(0.95 * p.gdmax, 3), 'kN/m³')}</div>` + warnBox(p.above.length ? [`${p.above.length} point(s) au-dessus de la courbe de saturation : impossible physiquement (vérifie γs ou les mesures).`] : []);
      $('#pr-fx', root).innerHTML = formula([
        `\\gamma_d \\approx a\\,w^2 + b\\,w + c,\\quad a = ${tn(p.a, 5)},\\ b = ${tn(p.b, 4)},\\ c = ${tn(p.c, 3)}`,
        `w_{opt} = -\\dfrac{b}{2a} = ${tn(p.wopt, 2)}\\ \\%\\qquad \\gamma_{d\\,max} = c - \\dfrac{b^2}{4a} = ${tn(p.gdmax, 3)}\\ \\text{kN/m}^3`,
        `\\text{Saturation : } \\gamma_d = \\dfrac{\\gamma_s}{1 + w\\,\\gamma_s/(S_r\\,\\gamma_w)}\\quad(S_r = 1)`,
      ]);
      $('#lab-obs', root).innerHTML = `Côté sec (w &lt; ${nf(p.wopt, 1)} %), l'eau lubrifie les grains et γ<sub>d</sub> augmente ; côté humide, l'eau prend la place des grains et γ<sub>d</sub> diminue en longeant la courbe de saturation. À l'optimum il reste ${nf((1 - p.Sropt) * 100, 0)} % d'air dans les vides.`;
      labSave();
    };
    const restruct = () => { $('#pr-rows', root).innerHTML = prRowsHtml(st); upd(); };
    bindCtl(root, st, upd);
    root._labAdd = () => { const last = st.rows[st.rows.length - 1] || [10, 18]; st.rows.push([last[0] + 2, +(last[1] - 0.4).toFixed(2)]); restruct(); };
    root._labDel = (w, i) => { if (st.rows.length > 3) st.rows.splice(i, 1); restruct(); };
    upd();
  };

  // ================================================================ (d) PERMÉABILITÉ
  const PE_DEF = () => ({ mode: 'const', c: { V: 500, t: 120, L: 15, A: 80, h: 40 }, v: { a: 1.2, A: 80, L: 10, t: 600, h1: 100, h2: 60 }, layers: [{ nom: 'Sable', H: 2, k: 1e-4, sol: 'sable' }, { nom: 'Argile', H: 3, k: 1e-8, sol: 'argile' }, { nom: 'Limon', H: 1, k: 1e-6, sol: 'limon' }] });
  function kClass(k) { // m/s, tableau des ordres de grandeur du cours (5 lignes, formulaire ch. 3 § 9)
    if (k >= 1e-3) return 'graviers moyens à gros (10⁻³ à 10⁻¹ m/s)';
    if (k >= 1e-5) return 'petits graviers, sable (10⁻⁵ à 10⁻³ m/s)';
    if (k >= 1e-7) return 'sable très fin, sable limoneux, loess (10⁻⁷ à 10⁻⁵ m/s)';
    if (k >= 1e-9) return 'limon compact, argile silteuse (10⁻⁹ à 10⁻⁷ m/s)';
    return 'argile franche (10⁻¹² à 10⁻⁹ m/s)';
  }
  function permSchema(mode, st) {
    // schéma de perméamètre (trait d'encre, eau en bleu discret)
    const W = 360, H = 260, wt = 'stroke="#2a83ab"', wf = 'fill="#2a83ab" fill-opacity=".16"';
    let g = '';
    const sx = 140, sw = 80, sy = 120, sh = 80; // échantillon
    g += `<rect x="${sx}" y="${sy}" width="${sw}" height="${sh}" fill="currentColor" fill-opacity=".1" stroke-width="1.6"/>`;
    for (let i = 0; i < 16; i++) g += `<circle cx="${sx + 6 + ((i * 37) % (sw - 12))}" cy="${sy + 8 + ((i * 23) % (sh - 16))}" r="1" fill="currentColor" stroke="none"/>`;
    g += `<path d="M${sx - 6} ${sy}h${sw + 12}M${sx - 6} ${sy + sh}h${sw + 12}" stroke-width="1" stroke-dasharray="3 2"/>`;
    g += `<text x="${sx + sw + 12}" y="${sy + sh / 2 + 4}" font-size="12" fill="currentColor" stroke="none">L (échantillon)</text>`;
    if (mode === 'const') {
      g += `<rect x="${sx}" y="60" width="${sw}" height="${sy - 60}" ${wf} stroke-width="1.4"/><path d="M${sx} 60h${sw}" ${wt} stroke-width="1.6"/>`;
      g += `<path d="M${sx + sw} 60h40v6" stroke-width="1.2"/><text x="${sx + sw + 44}" y="58" font-size="11.5" fill="currentColor" stroke="none">trop-plein</text>`;
      g += `<path d="M${sx - 30} 60h24M${sx - 30} ${sy + sh + 30}h24" stroke-width="1"/><path d="M${sx - 18} 62v${sy + sh + 26 - 62}" stroke-width="1"/><path d="M${sx - 18} 60l-3 7h6zM${sx - 18} ${sy + sh + 30}l-3-7h6z" fill="currentColor" stroke="none"/>`;
      g += `<text x="${sx - 24}" y="${(60 + sy + sh + 30) / 2}" font-size="12.5" fill="currentColor" stroke="none" text-anchor="end">Δh</text>`;
      g += `<path d="M${sx + sw / 2} ${sy + sh}v20h60v18" ${wt} stroke-width="1.6"/><rect x="${sx + sw / 2 + 38}" y="${sy + sh + 38}" width="44" height="22" ${wf} stroke-width="1.2"/><text x="${sx + sw / 2 + 90}" y="${sy + sh + 54}" font-size="12" fill="currentColor" stroke="none">V en t</text>`;
      g += `<path d="M${sx + 20} 30v24" ${wt} stroke-width="1.6"/><path d="M${sx + 20} 56l-3-6h6z" fill="#2a83ab" stroke="none"/><text x="${sx + 26}" y="36" font-size="11.5" fill="currentColor" stroke="none">alimentation à niveau constant</text>`;
    } else {
      const tx = sx + sw / 2 - 6;
      g += `<rect x="${tx}" y="14" width="12" height="${sy - 14}" stroke-width="1.3"/><rect x="${tx}" y="44" width="12" height="${sy - 44}" ${wf} stroke="none"/><path d="M${tx} 44h12" ${wt} stroke-width="1.6"/>`;
      g += `<path d="M${tx + 18} 30h22M${tx + 18} 44h22" stroke-width="1" stroke-dasharray="3 2"/><text x="${tx + 44}" y="34" font-size="12" fill="currentColor" stroke="none">h₁ (t₁)</text><text x="${tx + 44}" y="48" font-size="12" fill="currentColor" stroke="none">h₂ (t₂)</text>`;
      g += `<text x="${tx - 6}" y="26" font-size="12" fill="currentColor" stroke="none" text-anchor="end">tube de section a</text>`;
      g += `<path d="M${sx - 40} ${sy + sh + 24}h${sw + 80}" ${wt} stroke-width="1.6"/><text x="${sx - 40}" y="${sy + sh + 40}" font-size="11.5" fill="currentColor" stroke="none">niveau aval (référence des charges)</text>`;
      g += `<text x="${sx + sw / 2}" y="${sy + sh / 2 + 4}" font-size="12" fill="currentColor" stroke="none" text-anchor="middle">section A</text>`;
    }
    return `<div class="fig lab-f"><svg viewBox="0 0 ${W} ${H}" width="${W}" height="${H}" style="width:100%;max-width:${W}px;min-width:280px" font-size="13" fill="none" stroke="currentColor" stroke-linecap="round" stroke-linejoin="round" class="f" role="img">${g}</svg></div>`;
  }
  function peCtls(st) {
    if (st.mode === 'const') return `<fieldset><legend>Charge constante</legend>${ctl('c.V', 'Volume recueilli V', st.c.V, { min: 10, max: 2000, step: 10, u: 'cm³' })}${ctl('c.t', 'Durée t', st.c.t, { min: 10, max: 3600, step: 10, u: 's' })}${ctl('c.L', 'Longueur L', st.c.L, { min: 2, max: 50, step: 0.5, u: 'cm' })}${ctl('c.A', 'Section A', st.c.A, { min: 10, max: 300, step: 1, u: 'cm²' })}${ctl('c.h', 'Différence de charge Δh', st.c.h, { min: 1, max: 200, step: 1, u: 'cm' })}</fieldset>`;
    if (st.mode === 'var') return `<fieldset><legend>Charge variable</legend>${ctl('v.a', 'Section du tube a', st.v.a, { min: 0.1, max: 10, step: 0.1, u: 'cm²' })}${ctl('v.A', 'Section de l\'échantillon A', st.v.A, { min: 10, max: 300, step: 1, u: 'cm²' })}${ctl('v.L', 'Longueur L', st.v.L, { min: 2, max: 50, step: 0.5, u: 'cm' })}${ctl('v.h1', 'Charge h₁', st.v.h1, { min: 5, max: 300, step: 1, u: 'cm' })}${ctl('v.h2', 'Charge h₂', st.v.h2, { min: 1, max: 300, step: 1, u: 'cm' })}${ctl('v.t', 'Durée Δt', st.v.t, { min: 10, max: 86400, step: 10, u: 's' })}</fieldset>`;
    return `<fieldset class="wide"><legend>Couches</legend><table class="ed-t"><thead><tr><th>Nom</th><th>Sol</th><th>H (m)</th><th>k (m/s)</th><th></th></tr></thead><tbody>${st.layers.map((l, i) => `<tr><td>${cell(`layers.${i}.nom`, l.nom, { text: 1, lab: 'Nom' })}</td><td><select data-k="layers.${i}.sol">${SOL_OPTS.map(([v, t]) => `<option value="${v}"${v === l.sol ? ' selected' : ''}>${t}</option>`).join('')}</select></td><td>${cell(`layers.${i}.H`, l.H, { lab: 'H' })}</td><td>${cell(`layers.${i}.k`, l.k, { lab: 'k' })}</td><td><button type="button" class="btn sm" data-act="lab-del" data-what="layers" data-i="${i}" aria-label="Supprimer">×</button></td></tr>`).join('')}</tbody></table><button type="button" class="btn sm" data-act="lab-add" data-what="layers">Ajouter une couche</button></fieldset>`;
  }
  VIEWS['labo-permea'] = () => {
    if (!LABST.permea) LABST.permea = PE_DEF();
    const st = LABST.permea;
    const body = `<p class="mut">Loi de Darcy : v = k i. Choisis l'essai ; toutes les longueurs en cm et les durées en s donnent k en cm/s (converti en m/s).</p><div class="chips">${[['const', 'Charge constante'], ['var', 'Charge variable'], ['strat', 'Couches stratifiées']].map(([v, l]) => `<button type="button" class="chip${st.mode === v ? ' on' : ''}" data-act="pe-mode" data-v="${v}">${l}</button>`).join('')}</div>`
      + stage(`<div class="lab-two"><div id="pe-fig"></div><div><div id="pe-vals"></div>${obs}</div></div><div id="pe-fx"></div>`)
      + `<div class="lab-ctls" id="pe-ctls">${peCtls(st)}</div>`;
    return labFrame('permea', body);
  };
  VIEWS['labo-permea'].after = () => {
    const root = $('.lab', main), st = LABST.permea;
    const upd = () => {
      let vals = '', fx = [], o = '', fig = '';
      if (st.mode === 'const') {
        const { V, t, L, A, h } = st.c;
        const k = LS.permConst(V, t, L, A, h), Q = V / t, i = h / L;
        fig = permSchema('const', st);
        vals = `<div class="kvs kvs-c">${bigVal('k', sci(k), 'cm/s', 'kv-b')}${bigVal('k', sci(k / 100), 'm/s', 'kv-b')}${bigVal('Débit Q = V/t', ns(Q), 'cm³/s')}${bigVal('Gradient i = Δh/L', nf(i, 3), '')}${bigVal('Vitesse de Darcy v = Q/A', sci(Q / A), 'cm/s')}</div>`;
        fx = [`k = \\dfrac{V\\,L}{A\\,\\Delta h\\,t} = \\dfrac{${tn(V)}\\times${tn(L)}}{${tn(A)}\\times${tn(h)}\\times${tn(t)}} = ${tn(k)}\\ \\text{cm/s}`, `Q = k\\,i\\,A \\qquad i = \\dfrac{\\Delta h}{L} = ${tn(i)}`];
        o = `Ordre de grandeur : ${kClass(k / 100)}. Doubler Δh double le débit sans changer k : k ne dépend que du sol (et de la température de l'eau).`;
      } else if (st.mode === 'var') {
        const { a, A, L, t, h1, h2 } = st.v;
        const k = LS.permVar(a, A, L, t, h1, h2);
        fig = permSchema('var', st) + figBox({ type: 'courbe', titre: 'Baisse du niveau dans le tube', x: { titre: 't (s)', min: 0, max: t * 1.5 }, y: { titre: 'h (cm)', min: 0, max: Math.ceil(h1 * 1.05) }, series: [{ points: Array.from({ length: 31 }, (_, j) => { const tt = (t * 1.5 * j) / 30; return [tt, h1 * Math.exp(-(k * A * tt) / (a * L))]; }), lisse: true, marques: false }], reperes: [{ x: t, y: h2, txt: 'h₂' }] });
        vals = h2 >= h1 ? '<div class="err-box">Il faut h₂ &lt; h₁ (le niveau baisse).</div>' : `<div class="kvs kvs-c">${bigVal('k', sci(k), 'cm/s', 'kv-b')}${bigVal('k', sci(k / 100), 'm/s', 'kv-b')}${bigVal('Rapport a/A', nf(a / A, 4), '')}</div>`;
        fx = [`k = \\dfrac{a\\,L}{A\\,\\Delta t}\\,\\ln\\dfrac{h_1}{h_2} = \\dfrac{${tn(a)}\\times${tn(L)}}{${tn(A)}\\times${tn(t)}}\\,\\ln\\dfrac{${tn(h1)}}{${tn(h2)}} = ${tn(k)}\\ \\text{cm/s}`, 'h(t) = h_1\\,\\exp\\!\\left(-\\dfrac{k\\,A}{a\\,L}\\,(t - t_1)\\right)'];
        o = `Ordre de grandeur : ${kClass(k / 100)}. Ce perméamètre convient aux sols peu perméables : le petit tube (a ≪ A) amplifie la baisse de niveau.`;
      } else {
        const L = st.layers.filter((l) => l.H > 0 && l.k > 0);
        if (!L.length) { $('#pe-vals', root).innerHTML = '<div class="err-box">Ajoute au moins une couche (H &gt; 0, k &gt; 0).</div>'; return; }
        const r = LS.strat(L);
        fig = figBox({ type: 'profil', largeur: 8, couches: L.map((l) => ({ nom: l.nom, ep: l.H, sol: l.sol, info: `k = ${sciTxt(l.k)} m/s` })), nappe: null });
        vals = `<div class="kvs kvs-c">${bigVal('k<sub>H</sub> (écoulement parallèle)', sci(r.kh), 'm/s', 'kv-b')}${bigVal('k<sub>V</sub> (écoulement perpendiculaire)', sci(r.kv), 'm/s', 'kv-b')}${bigVal('k<sub>H</sub> / k<sub>V</sub>', ns(r.ratio), '')}${bigVal('√(k<sub>H</sub> k<sub>V</sub>)', sci(r.keq), 'm/s')}</div>`;
        fx = [`k_H = \\dfrac{\\sum k_i\\,H_i}{\\sum H_i} = ${tn(r.kh)}\\ \\text{m/s}`, `k_V = \\dfrac{\\sum H_i}{\\sum H_i/k_i} = ${tn(r.kv)}\\ \\text{m/s}`];
        const kmin = Math.min(...L.map((l) => l.k)), kmax = Math.max(...L.map((l) => l.k));
        o = `k<sub>H</sub> est dominé par la couche la plus perméable (${sci(kmax)} m/s), k<sub>V</sub> par la moins perméable (${sci(kmin)} m/s) : un massif stratifié est toujours plus perméable horizontalement.`;
      }
      $('#pe-fig', root).innerHTML = fig;
      $('#pe-vals', root).innerHTML = vals;
      $('#pe-fx', root).innerHTML = formula(fx);
      $('#lab-obs', root).innerHTML = o;
      labSave();
    };
    const restruct = () => { $('#pe-ctls', root).innerHTML = peCtls(st); for (const c of $$('[data-act=pe-mode]', root)) c.classList.toggle('on', c.dataset.v === st.mode); upd(); };
    bindCtl(root, st, upd);
    root._peMode = (m) => { st.mode = m; restruct(); };
    root._labAdd = () => { st.layers.push({ nom: `Couche ${st.layers.length + 1}`, H: 1, k: 1e-6, sol: 'limon' }); restruct(); };
    root._labDel = (w, i) => { if (st.layers.length > 1) st.layers.splice(i, 1); restruct(); };
    upd();
  };
  ACT['pe-mode'] = (el) => { const r = el.closest('.lab'); if (r && r._peMode) r._peMode(el.dataset.v); };

  // ================================================================ (e) PROFIL DE CONTRAINTES
  const CT_DEF = () => ({ couches: [{ nom: 'Sable', ep: 4, g: 17.67, gsat: 20, sol: 'sable' }, { nom: 'Argile', ep: 5, g: 19, gsat: 19, sol: 'argile' }], nap: true, zw: 1.5, q: 50, hw: 0, gw: 10 });
  function ctRowsHtml(st) {
    return `<table class="ed-t"><thead><tr><th>Nom</th><th>Sol</th><th>ép. (m)</th><th>γ</th><th>γ<sub>sat</sub></th><th></th></tr></thead><tbody>${st.couches.map((c, i) => `<tr><td>${cell(`couches.${i}.nom`, c.nom, { text: 1, lab: 'Nom' })}</td><td><select data-k="couches.${i}.sol">${SOL_OPTS.map(([v, t]) => `<option value="${v}"${v === c.sol ? ' selected' : ''}>${t}</option>`).join('')}</select></td><td>${cell(`couches.${i}.ep`, c.ep, { lab: 'épaisseur' })}</td><td>${cell(`couches.${i}.g`, c.g, { lab: 'γ' })}</td><td>${cell(`couches.${i}.gsat`, c.gsat, { lab: 'γsat' })}</td><td><button type="button" class="btn sm" data-act="lab-del" data-what="couches" data-i="${i}" aria-label="Supprimer">×</button></td></tr>`).join('')}</tbody></table><p class="mut">γ : au-dessus de la nappe ; γ<sub>sat</sub> : sous la nappe (kN/m³).</p><button type="button" class="btn sm" data-act="lab-add" data-what="couches">Ajouter une couche</button>`;
  }
  VIEWS['labo-contraintes'] = (r) => {
    const pr = presetFrom(r, 'contraintes');
    let note = '';
    if (pr) { LABST.contraintes = Object.assign(CT_DEF(), { couches: deep(pr.p.couches), nap: pr.p.zw !== null && pr.p.zw !== undefined, zw: pr.p.zw ?? 2, q: pr.p.q || 0, hw: pr.p.hw || 0 }); note = presetNote(pr); }
    if (!LABST.contraintes) LABST.contraintes = CT_DEF();
    labSave();
    const st = LABST.contraintes;
    const body = '<p class="mut">Sol au repos, terrain horizontal, surcharge uniforme étendue : σ<sub>v</sub> s\'obtient en cumulant les poids des couches, u est hydrostatique sous la nappe, et σ\'<sub>v</sub> = σ<sub>v</sub> − u (Terzaghi).</p>'
      + stage(`<div class="lab-two"><div id="ct-prof"></div><div id="ct-curve"></div></div><div id="ct-vals"></div><div id="ct-fx"></div>${obs}`)
      + `<div class="lab-ctls"><fieldset class="wide"><legend>Couches</legend><div class="tbl" id="ct-rows">${ctRowsHtml(st)}</div></fieldset><fieldset><legend>Eau et surcharge</legend><label class="check"><input type="checkbox" data-k="nap"${st.nap ? ' checked' : ''}> Nappe présente</label>${ctl('zw', 'Profondeur de la nappe z<sub>w</sub>', st.zw, { min: 0, max: 20, step: 0.1, u: 'm' })}${ctl('hw', 'Eau libre au-dessus du terrain h<sub>w</sub>', st.hw, { min: 0, max: 10, step: 0.1, u: 'm' })}${ctl('q', 'Surcharge uniforme q', st.q, { min: 0, max: 300, step: 5, u: 'kPa' })}${sel('gw', 'γ<sub>w</sub>', st.gw, [[10, '10 kN/m³'], [9.81, '9,81 kN/m³']])}</fieldset></div>`;
    return labFrame('contraintes', body, note);
  };
  VIEWS['labo-contraintes'].after = () => {
    const root = $('.lab', main), st = LABST.contraintes;
    const upd = () => {
      const C = st.couches.filter((c) => c.ep > 0).map((c) => ({ ...c, g: +c.g, gsat: +c.gsat, ep: +c.ep }));
      if (!C.length) { $('#ct-vals', root).innerHTML = '<div class="err-box">Ajoute au moins une couche.</div>'; return; }
      const zw = st.hw > 0 ? 0 : st.nap ? Math.max(0, +st.zw) : null;
      const r = LS.profil(C, zw, +st.q || 0, st.gw, Math.max(0, +st.hw || 0));
      const H = r.H;
      $('#ct-prof', root).innerHTML = figBox({ type: 'profil', largeur: 8, couches: C.map((c) => ({ nom: c.nom, ep: c.ep, sol: c.sol, info: `γ = ${nf(c.g, 2)} ; γsat = ${nf(c.gsat, 2)}` })), nappe: zw !== null && zw <= H ? zw : null, eau_surface: st.hw > 0 ? +st.hw : 0, charge: st.q > 0 ? { type: 'uniforme', txt: `q = ${nf(+st.q, 1)} kPa` } : null, impermeable: false });
      const P = r.pts;
      const smax = Math.max(...P.map((p) => p.s));
      $('#ct-curve', root).innerHTML = figBox({ type: 'courbe', titre: 'Contraintes verticales', x: { titre: 'Contrainte (kPa)', min: 0, max: Math.ceil(smax / 20) * 20 || 20 }, y: { titre: 'z (m)', min: 0, max: H, inverse: true }, series: [{ nom: 'σv', points: P.map((p) => [p.s, p.z]) }, { nom: 'u', points: P.map((p) => [p.u, p.z]) }, { nom: "σ'v", points: P.map((p) => [p.sp, p.z]), epais: true }], horizontales: zw !== null && zw > 0 && zw < H ? [{ y: zw, txt: 'nappe' }] : [] });
      $('#ct-vals', root).innerHTML = `<div class="tbl"><table class="res-t"><thead><tr><th>z (m)</th><th>σ<sub>v</sub> (kPa)</th><th>u (kPa)</th><th>σ'<sub>v</sub> (kPa)</th></tr></thead><tbody>${P.map((p) => `<tr><td>${nf(p.z, 2)}</td><td>${nf(p.s, 2)}</td><td>${nf(p.u, 2)}</td><td><b>${nf(p.sp, 2)}</b></td></tr>`).join('')}</tbody></table></div>`;
      const terms = [];
      let z0 = 0;
      for (const c of C) {
        const z1 = z0 + c.ep;
        const n = zw === null ? Infinity : zw;
        const dry = Math.max(0, Math.min(z1, n) - z0), wet = Math.max(0, z1 - Math.max(z0, n));
        if (dry > 0) terms.push(`${tn(c.g, 2)}\\times${tn(dry, 2)}`);
        if (wet > 0) terms.push(`${tn(c.gsat, 2)}\\times${tn(wet, 2)}`);
        z0 = z1;
      }
      const last = P[P.length - 1];
      $('#ct-fx', root).innerHTML = formula([
        `\\sigma_v(z) = q${st.hw > 0 ? ' + \\gamma_w h_w' : ''} + \\sum \\gamma_i\\,h_i \\;\\Rightarrow\\; \\sigma_v(${tn(H, 2)}) = ${tn(+st.q || 0, 1)}${st.hw > 0 ? ` + ${tn(st.gw * st.hw, 1)}` : ''} + ${terms.join(' + ')} = ${tn(last.s, 2)}\\ \\text{kPa}`,
        `u = \\gamma_w\\,(z - z_w) = ${tn(last.u, 2)}\\ \\text{kPa}\\qquad \\sigma'_v = \\sigma_v - u = ${tn(last.sp, 2)}\\ \\text{kPa}`,
      ]);
      const o = [];
      if (zw !== null) o.push(`Sous la nappe, σ'<sub>v</sub> croît avec la pente γ' = γ<sub>sat</sub> − γ<sub>w</sub> : l'eau « porte » une partie du poids.`);
      else o.push('Sans nappe, u = 0 partout et σ\'<sub>v</sub> = σ<sub>v</sub>.');
      if (st.hw > 0) o.push('L\'eau libre augmente σ<sub>v</sub> et u de la même quantité γ<sub>w</sub> h<sub>w</sub> : σ\'<sub>v</sub> n\'en dépend pas.');
      if (st.q > 0) o.push(`La surcharge étendue ajoute ${nf(+st.q, 1)} kPa à σ<sub>v</sub> et à σ'<sub>v</sub> à toute profondeur (à long terme).`);
      $('#lab-obs', root).innerHTML = o.join(' ');
      labSave();
    };
    const restruct = () => { $('#ct-rows', root).innerHTML = ctRowsHtml(st); upd(); };
    bindCtl(root, st, upd);
    root._labAdd = () => { st.couches.push({ nom: `Couche ${st.couches.length + 1}`, ep: 2, g: 18, gsat: 20, sol: 'limon' }); restruct(); };
    root._labDel = (w, i) => { if (st.couches.length > 1) st.couches.splice(i, 1); restruct(); };
    upd();
  };

  // ================================================================ (f) CONTRAINTES SOUS CHARGES
  const BQ_DEF = () => ({ type: 'rect', Q: 500, r: 1, q: 100, B: 2, L: 3, x: 1, y: 1.5, R: 1.5, Bb: 2, xb: 0, z: 2, zmax: 10 });
  function bqPlan(st) {
    // vue en plan de l'aire chargée et du point M
    const W = 300, H = 220;
    let g = '';
    if (st.type === 'rect') {
      const span = Math.max(st.B, st.L, Math.abs(st.x) * 2, Math.abs(st.y) * 2, Math.abs(st.x - st.B) * 2, Math.abs(st.y - st.L) * 2) * 1.25 || 1;
      const sc = Math.min(200 / span, 30), cx = W / 2 - (st.B / 2) * sc, cy = H / 2 + (st.L / 2) * sc;
      const X = (v) => cx + v * sc, Y = (v) => cy - v * sc;
      g += `<rect x="${X(0)}" y="${Y(st.L)}" width="${st.B * sc}" height="${st.L * sc}" fill="currentColor" fill-opacity=".1" stroke-width="1.6"/>`;
      g += `<path d="M${X(st.x)} ${Y(0) - 0}V${Y(st.L)}M${X(0)} ${Y(st.y)}H${X(st.B)}" stroke-width=".8" stroke-dasharray="3 3"/>`;
      g += `<circle cx="${X(st.x)}" cy="${Y(st.y)}" r="4" fill="currentColor" stroke="none"/><text x="${X(st.x) + 7}" y="${Y(st.y) - 6}" font-size="13" font-weight="600" fill="currentColor" stroke="none">M</text>`;
      g += `<text x="${X(st.B / 2)}" y="${Y(0) + 16}" font-size="12" text-anchor="middle" fill="currentColor" stroke="none">B = ${nf(st.B, 2)} m</text><text x="${X(0) - 6}" y="${Y(st.L / 2)}" font-size="12" text-anchor="end" fill="currentColor" stroke="none">L = ${nf(st.L, 2)} m</text>`;
      g += `<text x="${X(0) - 4}" y="${Y(0) + 14}" font-size="11" text-anchor="end" fill="currentColor" stroke="none">O</text>`;
    } else if (st.type === 'cercle') {
      const sc = 70 / st.R;
      g += `<circle cx="${W / 2}" cy="${H / 2}" r="70" fill="currentColor" fill-opacity=".1" stroke-width="1.6"/><path d="M${W / 2} ${H / 2}h70" stroke-width="1"/><text x="${W / 2 + 35}" y="${H / 2 - 6}" font-size="12" text-anchor="middle" fill="currentColor" stroke="none">R = ${nf(st.R, 2)} m</text>`;
      g += `<circle cx="${W / 2}" cy="${H / 2}" r="4" fill="currentColor" stroke="none"/><text x="${W / 2 - 8}" y="${H / 2 - 8}" font-size="13" font-weight="600" text-anchor="end" fill="currentColor" stroke="none">M (axe)</text>`;
      void sc;
    } else if (st.type === 'bande') {
      const sc = Math.min(160 / Math.max(st.Bb, 2 * Math.abs(st.xb) + st.Bb), 40);
      const x0 = W / 2 - (st.Bb / 2) * sc;
      g += `<rect x="${x0}" y="20" width="${st.Bb * sc}" height="${H - 40}" fill="currentColor" fill-opacity=".1" stroke-width="1.6"/><path d="M${x0} 14v-6M${x0 + st.Bb * sc} 14v-6" stroke-width="1"/>`;
      g += `<text x="${W / 2}" y="${H - 6}" font-size="12" text-anchor="middle" fill="currentColor" stroke="none">B = ${nf(st.Bb, 2)} m (longueur infinie)</text>`;
      const xm = W / 2 + st.xb * sc;
      g += `<circle cx="${xm}" cy="${H / 2}" r="4" fill="currentColor" stroke="none"/><text x="${xm + 7}" y="${H / 2 - 6}" font-size="13" font-weight="600" fill="currentColor" stroke="none">M</text><path d="M${W / 2} ${H / 2 + 14}H${xm}" stroke-width=".8" stroke-dasharray="3 3"/>`;
    } else {
      g += `<circle cx="${W / 2}" cy="${H / 2}" r="5" fill="currentColor" stroke="none"/><text x="${W / 2 + 8}" y="${H / 2 - 8}" font-size="12" fill="currentColor" stroke="none">Q = ${nf(st.Q, 1)} kN</text>`;
      const rp = Math.min(90, 30 + st.r * 15);
      g += `<path d="M${W / 2} ${H / 2}h${rp}" stroke-width="1" stroke-dasharray="3 3"/><circle cx="${W / 2 + rp}" cy="${H / 2}" r="4" fill="currentColor" stroke="none"/><text x="${W / 2 + rp + 6}" y="${H / 2 + 16}" font-size="13" font-weight="600" fill="currentColor" stroke="none">M</text><text x="${W / 2 + rp / 2}" y="${H / 2 + 16}" font-size="12" text-anchor="middle" fill="currentColor" stroke="none">r = ${nf(st.r, 2)} m</text>`;
    }
    return `<div class="fig lab-f"><div class="lab-fig-t">Vue en plan</div><svg viewBox="0 0 ${W} ${H}" width="${W}" height="${H}" style="width:100%;max-width:${W}px;min-width:240px" fill="none" stroke="currentColor" stroke-linecap="round" stroke-linejoin="round" class="f" role="img">${g}</svg></div>`;
  }
  function bqCtls(st) {
    let h = `<fieldset><legend>Chargement</legend>${sel('type', 'Type de charge', st.type, [['ponctuelle', 'Charge ponctuelle (Boussinesq)'], ['rect', 'Rectangle uniforme (Newmark, coins)'], ['cercle', 'Aire circulaire uniforme (axe)'], ['bande', 'Bande (semelle filante)']])}`;
    if (st.type === 'ponctuelle') h += ctl('Q', 'Charge Q', st.Q, { min: 10, max: 5000, step: 10, u: 'kN' }) + ctl('r', 'Distance horizontale r', st.r, { min: 0, max: 10, step: 0.1, u: 'm' });
    else {
      h += ctl('q', 'Pression q', st.q, { min: 5, max: 500, step: 5, u: 'kPa' });
      if (st.type === 'rect') h += ctl('B', 'Largeur B', st.B, { min: 0.2, max: 20, step: 0.1, u: 'm' }) + ctl('L', 'Longueur L', st.L, { min: 0.2, max: 30, step: 0.1, u: 'm' }) + ctl('x', 'Position de M : x (depuis le coin O)', st.x, { min: -10, max: 20, step: 0.1, u: 'm' }) + ctl('y', 'Position de M : y', st.y, { min: -10, max: 30, step: 0.1, u: 'm' }) + '<div class="row"><button type="button" class="btn sm" data-act="bq-pos" data-v="centre">M au centre</button><button type="button" class="btn sm" data-act="bq-pos" data-v="coin">M au coin</button></div>';
      if (st.type === 'cercle') h += ctl('R', 'Rayon R', st.R, { min: 0.2, max: 15, step: 0.1, u: 'm' });
      if (st.type === 'bande') h += ctl('Bb', 'Largeur B', st.Bb, { min: 0.2, max: 20, step: 0.1, u: 'm' }) + ctl('xb', 'Distance x de M à l\'axe', st.xb, { min: -15, max: 15, step: 0.1, u: 'm' });
    }
    h += `</fieldset><fieldset><legend>Profondeur</legend>${ctl('z', 'Profondeur z du point M', st.z, { min: 0.1, max: 30, step: 0.1, u: 'm' })}${ctl('zmax', 'Profondeur max du tracé', st.zmax, { min: 1, max: 40, step: 1, u: 'm' })}</fieldset>`;
    return h;
  }
  VIEWS['labo-boussinesq'] = () => {
    if (!LABST.boussinesq) LABST.boussinesq = BQ_DEF();
    const st = LABST.boussinesq;
    const body = '<p class="mut">Massif élastique, homogène, semi-infini (hypothèses de Boussinesq). Le rectangle utilise la formule exacte de Newmark sous un coin et la méthode des coins (superposition avec signes) pour un point quelconque.</p>'
      + stage(`<div class="lab-two"><div id="bq-plan"></div><div id="bq-curve"></div></div><div id="bq-vals"></div><div id="bq-fx"></div>${obs}`)
      + `<div class="lab-ctls" id="bq-ctls">${bqCtls(st)}</div>`;
    return labFrame('boussinesq', body);
  };
  VIEWS['labo-boussinesq'].after = () => {
    const root = $('.lab', main), st = LABST.boussinesq;
    const f = (z) => {
      if (st.type === 'ponctuelle') return LS.boussinesqPoint(st.Q, st.r, z);
      if (st.type === 'rect') return LS.rectPoint(st.q, 0, st.B, 0, st.L, st.x, st.y, z);
      if (st.type === 'cercle') return LS.cercleAxe(st.q, st.R, z);
      return LS.bande(st.q, st.Bb, st.xb, z);
    };
    const upd = () => {
      const z = Math.max(0.01, +st.z), zmax = Math.max(z * 1.2, +st.zmax);
      const pts = Array.from({ length: 81 }, (_, i) => { const zz = 0.02 + ((zmax - 0.02) * i) / 80; return [f(zz), zz]; });
      const v = f(z);
      const xmax = st.type === 'ponctuelle' ? Math.max(v * 1.5, ...pts.slice(4).map((p) => p[0])) : st.q;
      $('#bq-plan', root).innerHTML = bqPlan(st);
      $('#bq-curve', root).innerHTML = figBox({ type: 'courbe', titre: 'Δσz en fonction de z', x: { titre: 'Δσz (kPa)', min: 0, max: Math.ceil(xmax * 1.05 / 5) * 5 || 5 }, y: { titre: 'z (m)', min: 0, max: Math.ceil(zmax), inverse: true }, series: [{ points: pts, lisse: true, marques: false }], reperes: [{ x: v, y: z, txt: 'M' }] });
      let vals = `<div class="kvs kvs-c">${bigVal('Δσ<sub>z</sub> en M', ns(v), 'kPa', 'kv-b')}`;
      let fx = [];
      if (st.type === 'ponctuelle') {
        const NB = (v * z * z) / st.Q;
        vals += bigVal('N<sub>B</sub> = Δσ<sub>z</sub> z²/Q', nf(NB, 4), '');
        fx = [`\\Delta\\sigma_z = \\dfrac{3Q}{2\\pi z^2}\\left[\\dfrac{1}{1 + (r/z)^2}\\right]^{5/2} = \\dfrac{3\\times${tn(st.Q)}}{2\\pi\\times${tn(z, 2)}^2}\\left[\\dfrac{1}{1 + (${tn(st.r, 2)}/${tn(z, 2)})^2}\\right]^{5/2} = ${tn(v, 3)}\\ \\text{kPa}`];
      } else if (st.type === 'rect') {
        const I = v / st.q;
        vals += bigVal('I = Δσ<sub>z</sub>/q', nf(I, 4), '', 'kv-b');
        const dx1 = 0 - st.x, dx2 = st.B - st.x, dy1 = 0 - st.y, dy2 = st.L - st.y;
        const parts = [[dx2, dy2, 1], [dx1, dy2, -1], [dx2, dy1, -1], [dx1, dy1, 1]].map(([a, b, s]) => ({ a: Math.abs(a), b: Math.abs(b), sg: s * Math.sign(a) * Math.sign(b), I: LS.rectI(Math.abs(a) / z, Math.abs(b) / z) })).filter((p) => p.sg !== 0);
        vals += `</div><div class="tbl"><table class="res-t"><thead><tr><th>Rectangle de coin M</th><th>m = a/z</th><th>n = b/z</th><th>I(m, n)</th><th>signe</th></tr></thead><tbody>${parts.map((p) => `<tr><td>${nf(p.a, 2)} × ${nf(p.b, 2)} m</td><td>${nf(p.a / z, 3)}</td><td>${nf(p.b / z, 3)}</td><td>${nf(p.I, 4)}</td><td>${p.sg > 0 ? '+' : '−'}</td></tr>`).join('')}</tbody></table></div><div class="kvs kvs-c">`;
        const m = st.B / z, n = st.L / z;
        fx = [
          'I(m,n) = \\dfrac{1}{4\\pi}\\left[\\dfrac{2mn\\sqrt{V}}{V + m^2n^2}\\cdot\\dfrac{V+1}{V} + \\arctan\\dfrac{2mn\\sqrt{V}}{V - m^2n^2}\\right],\\quad V = m^2+n^2+1',
          '\\text{(ajouter } \\pi \\text{ à l\'arctan si } V < m^2n^2\\text{)}',
          `\\text{Sous le coin O : } m = \\tfrac{B}{z} = ${tn(m, 3)},\\ n = \\tfrac{L}{z} = ${tn(n, 3)} \\Rightarrow I = ${tn(LS.rectI(m, n), 4)}`,
          `\\Delta\\sigma_z(M) = q\\sum \\pm I_k = ${tn(st.q)}\\times${tn(I, 4)} = ${tn(v, 3)}\\ \\text{kPa}`,
        ];
      } else if (st.type === 'cercle') {
        vals += bigVal('I = Δσ<sub>z</sub>/q', nf(v / st.q, 4), '');
        fx = [`\\Delta\\sigma_z = q\\left[1 - \\left(\\dfrac{1}{1 + (R/z)^2}\\right)^{3/2}\\right] = ${tn(st.q)}\\left[1 - \\left(\\dfrac{1}{1 + (${tn(st.R, 2)}/${tn(z, 2)})^2}\\right)^{3/2}\\right] = ${tn(v, 3)}\\ \\text{kPa}`];
      } else {
        const b = st.Bb / 2, a1 = Math.atan2(st.xb + b, z), a2 = Math.atan2(st.xb - b, z);
        vals += bigVal('α (angle vu de M)', nf((a1 - a2) / D2R, 2), '°') + bigVal('I = Δσ<sub>z</sub>/q', nf(v / st.q, 4), '');
        fx = [`\\Delta\\sigma_z = \\dfrac{q}{\\pi}\\left[\\alpha + \\sin\\alpha\\cos(\\alpha + 2\\beta)\\right] = ${tn(v, 3)}\\ \\text{kPa}`, `\\alpha = ${tn((a1 - a2) / D2R, 2)}°\\ \\text{(angle sous lequel M voit la bande)}`];
      }
      vals += '</div>';
      $('#bq-vals', root).innerHTML = vals;
      $('#bq-fx', root).innerHTML = formula(fx);
      const o = [];
      if (st.type !== 'ponctuelle') {
        const z2 = st.type === 'rect' ? 2 * Math.max(st.B, 0.01) : st.type === 'cercle' ? 4 * st.R : 2 * st.Bb;
        o.push(`À z = ${nf(z2, 1)} m, il ne reste que ${nf((100 * f(z2)) / st.q, 0)} % de q : le « bulbe des pressions » s'amortit vite avec la profondeur.`);
      } else o.push('Sous une charge ponctuelle, Δσ<sub>z</sub> décroît en 1/z² sur l\'axe et tend vers l\'infini en surface : le modèle n\'est valable qu\'à une certaine distance de la charge.');
      if (st.type === 'rect') o.push('Méthode des coins : on découpe (ou complète) l\'aire en rectangles ayant tous un coin en M, puis on additionne (ou retranche) leurs facteurs d\'influence.');
      $('#lab-obs', root).innerHTML = o.join(' ');
      labSave();
    };
    const restruct = () => { $('#bq-ctls', root).innerHTML = bqCtls(st); upd(); };
    bindCtl(root, st, upd, (k) => { if (k === 'type') restruct(); else upd(); });
    root._bqPos = (w) => { if (w === 'centre') { st.x = st.B / 2; st.y = st.L / 2; } else { st.x = 0; st.y = 0; } restruct(); };
    upd();
  };
  ACT['bq-pos'] = (el) => { const r = el.closest('.lab'); if (r && r._bqPos) r._bqPos(el.dataset.v); };

  // ================================================================ (g) CONSOLIDATION
  const CO_DEF = () => ({ H: 4, e0: 1.1, Cc: 0.4, Cs: 0.05, sp: 100, s0: 80, ds: 60, cv: 2, dr: 2, mode: 't', t: 1, U: 90 });
  VIEWS['labo-consol'] = () => {
    if (!LABST.consol) LABST.consol = CO_DEF();
    const st = LABST.consol;
    const body = '<p class="mut">Tassement de consolidation primaire d\'une couche d\'argile (œdomètre : C<sub>c</sub>, C<sub>s</sub>, σ\'<sub>p</sub>) puis évolution dans le temps selon Terzaghi (série exacte).</p>'
      + stage(`<div class="lab-two"><div id="co-elog"></div><div id="co-utv"></div></div><div id="co-vals"></div><div id="co-iso"></div><div id="co-fx"></div>${obs}`)
      + `<div class="lab-ctls"><fieldset><legend>Couche et œdomètre</legend>${ctl('H', 'Épaisseur de la couche H', st.H, { min: 0.5, max: 30, step: 0.1, u: 'm' })}${ctl('e0', 'Indice des vides initial e<sub>0</sub>', st.e0, { min: 0.3, max: 3, step: 0.01 })}${ctl('Cc', 'Indice de compression C<sub>c</sub>', st.Cc, { min: 0.05, max: 1.5, step: 0.01 })}${ctl('Cs', 'Indice de gonflement C<sub>s</sub>', st.Cs, { min: 0.005, max: 0.3, step: 0.005 })}${ctl('sp', 'Préconsolidation σ\'<sub>p</sub>', st.sp, { min: 10, max: 800, step: 5, u: 'kPa' })}${ctl('s0', 'σ\'<sub>v0</sub> au milieu de la couche', st.s0, { min: 5, max: 800, step: 5, u: 'kPa' })}${ctl('ds', 'Surcharge Δσ', st.ds, { min: 0, max: 800, step: 5, u: 'kPa' })}</fieldset>`
      + `<fieldset><legend>Temps (Terzaghi)</legend>${ctl('cv', 'Coefficient de consolidation c<sub>v</sub>', st.cv, { min: 0.05, max: 20, step: 0.05, u: 'm²/an' })}${sel('dr', 'Drainage', st.dr, [[2, 'Double (deux faces drainantes) : H_dr = H/2'], [1, 'Simple (une face drainante) : H_dr = H']])}${sel('mode', 'Je donne', st.mode, [['t', 'le temps t → U'], ['U', 'le degré U → t']])}${ctl('t', 'Temps t', st.t, { min: 0.01, max: 50, step: 0.01, u: 'ans' })}${ctl('U', 'Degré de consolidation U', st.U, { min: 1, max: 99.9, step: 0.1, u: '%' })}</fieldset></div>`;
    return labFrame('consol', body);
  };
  VIEWS['labo-consol'].after = () => {
    const root = $('.lab', main), st = LABST.consol;
    const upd = () => {
      const r = LS.tassement({ H: st.H, e0: st.e0, Cc: st.Cc, Cs: st.Cs, sp: st.sp, s0: st.s0, ds: st.ds });
      const lo = Math.pow(10, Math.floor(Math.log10(Math.min(st.s0, st.sp) / 2))), hi = Math.pow(10, Math.ceil(Math.log10(Math.max(r.sf, st.sp) * 2)));
      const curve = Array.from({ length: 61 }, (_, i) => { const s = lo * Math.pow(hi / lo, i / 60); return [s, r.eOf(s)]; });
      const ys = curve.map((p) => p[1]);
      const rep = [{ x: st.s0, y: st.e0, txt: "σ'v0" }, { x: r.sf, y: r.ef, txt: "σ'f" }];
      if (Math.abs(st.sp - st.s0) / st.sp > 0.02 && Math.abs(st.sp - r.sf) / st.sp > 0.02) rep.push({ x: st.sp, y: r.eOf(st.sp), txt: "σ'p" });
      $('#co-elog', root).innerHTML = figBox({ type: 'courbe', titre: 'Courbe œdométrique (modèle)', x: { titre: "σ' (kPa) — échelle log", log: true, min: lo, max: hi }, y: { titre: 'e', min: Math.floor(Math.min(...ys) * 20) / 20, max: Math.ceil(Math.max(...ys) * 20) / 20 }, series: [{ points: curve, marques: false }, { points: [[st.s0, st.e0], [Math.max(st.s0, Math.min(r.sf, st.sp)), r.eOf(Math.max(st.s0, Math.min(r.sf, st.sp)))], [r.sf, r.ef]], epais: true, marques: false }], verticales: [{ x: st.sp, txt: "σ'p" }], reperes: rep.slice(0, 2) });
      // Terzaghi
      const Hdr = st.dr == 2 ? st.H / 2 : st.H;
      let Tv, U, t;
      if (st.mode === 'U') { U = Math.min(0.999, st.U / 100); Tv = LS.TvDeU(U); t = (Tv * Hdr * Hdr) / st.cv; }
      else { t = st.t; Tv = (st.cv * t) / (Hdr * Hdr); U = LS.Umoy(Tv); }
      const tvPts = Array.from({ length: 61 }, (_, i) => { const tv = 0.001 * Math.pow(10000, i / 60); return [tv, 100 * LS.Umoy(tv)]; });
      $('#co-utv', root).innerHTML = figBox({ type: 'courbe', titre: 'Degré de consolidation moyen', x: { titre: 'Tv — échelle log', log: true, min: 0.001, max: 10 }, y: { titre: 'U (%)', min: 0, max: 100 }, series: [{ points: tvPts, lisse: true, marques: false }], reperes: [{ x: Math.min(10, Math.max(0.001, Tv)), y: 100 * U, txt: `U = ${nf(100 * U, 1)} %` }] });
      // isochrones u/u0 en fonction de z/H
      const Zmax = st.dr == 2 ? 2 : 1;
      const iso = [0.05, 0.2, 0.5].map((tv) => ({ nom: `Tv = ${nf(tv, 2)}`, points: Array.from({ length: 41 }, (_, i) => { const Z = (Zmax * i) / 40; return [LS.uRel(tv, Z), Z / Zmax]; }), lisse: true, marques: false, pointille: true }));
      iso.push({ nom: `Tv = ${nf(Tv, 3)} (ici)`, points: Array.from({ length: 41 }, (_, i) => { const Z = (Zmax * i) / 40; return [LS.uRel(Tv, Z), Z / Zmax]; }), lisse: true, marques: false, epais: true });
      $('#co-iso', root).innerHTML = figBox({ type: 'courbe', titre: 'Isochrones : surpression interstitielle u/u₀', x: { titre: 'u / u₀', min: 0, max: 1 }, y: { titre: 'z / H', min: 0, max: 1, inverse: true }, series: iso });
      $('#co-vals', root).innerHTML = `<div class="kvs kvs-c">${bigVal('Tassement final s<sub>c</sub>', nf(r.s * 100, 2), 'cm', 'kv-b')}${bigVal('Δe', nf(r.de, 4), '')}${bigVal('Cas', esc(r.cas), '')}${bigVal('H<sub>dr</sub>', nf(Hdr, 2), 'm')}${bigVal('T<sub>v</sub>', nf(Tv, 4), '', 'kv-b')}${bigVal('U', nf(100 * U, 2), '%', 'kv-b')}${bigVal('t', t < 1 ? `${nf(t * 365.25, 1)} jours` : `${nf(t, 2)} ans`, '')}${bigVal('s(t) = U s<sub>c</sub>', nf(U * r.s * 100, 2), 'cm')}</div>`;
      const k = `\\dfrac{${tn(st.H, 2)}}{1 + ${tn(st.e0, 3)}}`;
      const sF = st.s0 >= st.sp
        ? `s_c = \\dfrac{H}{1+e_0}\\,C_c\\log\\dfrac{\\sigma'_{v0}+\\Delta\\sigma}{\\sigma'_{v0}} = ${k}\\times${tn(st.Cc, 3)}\\log\\dfrac{${tn(r.sf, 1)}}{${tn(st.s0, 1)}} = ${tn(r.s, 4)}\\ \\text{m}`
        : r.sf <= st.sp
          ? `s_c = \\dfrac{H}{1+e_0}\\,C_s\\log\\dfrac{\\sigma'_f}{\\sigma'_{v0}} = ${k}\\times${tn(st.Cs, 3)}\\log\\dfrac{${tn(r.sf, 1)}}{${tn(st.s0, 1)}} = ${tn(r.s, 4)}\\ \\text{m}`
          : `s_c = \\dfrac{H}{1+e_0}\\left[C_s\\log\\dfrac{\\sigma'_p}{\\sigma'_{v0}} + C_c\\log\\dfrac{\\sigma'_f}{\\sigma'_p}\\right] = ${k}\\left[${tn(st.Cs, 3)}\\log\\dfrac{${tn(st.sp, 1)}}{${tn(st.s0, 1)}} + ${tn(st.Cc, 3)}\\log\\dfrac{${tn(r.sf, 1)}}{${tn(st.sp, 1)}}\\right] = ${tn(r.s, 4)}\\ \\text{m}`;
      $('#co-fx', root).innerHTML = formula([
        sF,
        `T_v = \\dfrac{c_v\\,t}{H_{dr}^2} = \\dfrac{${tn(st.cv, 3)}\\times${tn(t, 3)}}{${tn(Hdr, 2)}^2} = ${tn(Tv, 4)}`,
        `U(T_v) = 1 - \\sum_{m=0}^{\\infty}\\dfrac{2}{M^2}\\,e^{-M^2T_v},\\quad M = \\dfrac{\\pi}{2}(2m+1)\\;\\Rightarrow\\; U = ${tn(100 * U, 2)}\\ \\%`,
        '\\text{Repères : } U = 50\\ \\% \\Leftrightarrow T_v = 0{,}197 \\quad U = 90\\ \\% \\Leftrightarrow T_v = 0{,}848 \\quad U < 60\\ \\% : T_v \\approx \\tfrac{\\pi}{4}U^2',
      ]);
      const o = [];
      o.push(st.s0 < st.sp ? `Sol surconsolidé : tant que σ' reste sous σ'<sub>p</sub> = ${nf(st.sp, 0)} kPa, il suit la pente C<sub>s</sub> (faible) ; au-delà, la pente C<sub>c</sub> prend le relais.` : 'Sol normalement consolidé : toute la charge se fait sur la courbe vierge (pente C<sub>c</sub>).');
      o.push(`Le temps varie comme H<sub>dr</sub>² : passer en double drainage divise t par 4 pour le même U.`);
      $('#lab-obs', root).innerHTML = o.join(' ');
      labSave();
    };
    bindCtl(root, st, upd);
    upd();
  };

  // ================================================================ (h) MOHR-COULOMB
  const MC_DEF = () => ({ essais: [{ s3: 100, s1: 300 }, { s3: 200, s1: 520 }], c0: 0, eff: true, s3p: 300 });
  function mcRowsHtml(st) {
    return `<table class="ed-t"><thead><tr><th>Essai</th><th>σ<sub>3</sub> (kPa)</th><th>σ<sub>1</sub> à la rupture (kPa)</th><th></th></tr></thead><tbody>${st.essais.map((e, i) => `<tr><td>${i + 1}</td><td>${cell(`essais.${i}.s3`, e.s3, { lab: 'σ3' })}</td><td>${cell(`essais.${i}.s1`, e.s1, { lab: 'σ1' })}</td><td><button type="button" class="btn sm" data-act="lab-del" data-what="essais" data-i="${i}" aria-label="Supprimer">×</button></td></tr>`).join('')}</tbody></table>${st.essais.length < 5 ? '<button type="button" class="btn sm" data-act="lab-add" data-what="essais">Ajouter un essai</button>' : ''}`;
  }
  function planSvg(theta, s1, s3) {
    const W = 260, H = 230, cx = 130, cy = 118, a = 56;
    let g = `<rect x="${cx - a}" y="${cy - a}" width="${2 * a}" height="${2 * a}" fill="currentColor" fill-opacity=".07" stroke-width="1.6"/>`;
    const L = 1.5 * a, t = theta * D2R;
    g += `<path d="M${cx - L * Math.cos(t)} ${cy + L * Math.sin(t)}L${cx + L * Math.cos(t)} ${cy - L * Math.sin(t)}" stroke-width="2.2"/>`;
    const arrowV = (x, y0, y1) => `<path d="M${x} ${y0}V${y1}" stroke-width="1.6"/><path d="M${x} ${y1}l-4 ${y1 > y0 ? -8 : 8}h8z" fill="currentColor" stroke="none"/>`;
    const arrowH = (y, x0, x1) => `<path d="M${x0} ${y}H${x1}" stroke-width="1.6"/><path d="M${x1} ${y}l${x1 > x0 ? -8 : 8} -4v8z" fill="currentColor" stroke="none"/>`;
    for (const dx of [-24, 0, 24]) { g += arrowV(cx + dx, cy - a - 30, cy - a - 4) + arrowV(cx + dx, cy + a + 30, cy + a + 4); }
    g += arrowH(cy, cx - a - 34, cx - a - 4) + arrowH(cy, cx + a + 34, cx + a + 4);
    g += `<text x="${cx + 34}" y="${cy - a - 16}" font-size="12.5" fill="currentColor" stroke="none">σ₁ = ${nf(s1, 0)}</text><text x="${cx - a - 36}" y="${cy - 10}" font-size="12.5" text-anchor="end" fill="currentColor" stroke="none">σ₃</text>`;
    const r = 30;
    g += `<path d="M${cx + r} ${cy}A${r} ${r} 0 0 0 ${cx + r * Math.cos(t)} ${cy - r * Math.sin(t)}" stroke-width="1"/><text x="${cx + r + 6}" y="${cy - 6}" font-size="12.5" fill="currentColor" stroke="none">θ = ${nf(theta, 1)}°</text>`;
    g += `<path d="M${cx - a} ${cy}h${2 * a}" stroke-width=".7" stroke-dasharray="3 3"/>`;
    void s3;
    return `<div class="fig lab-f"><div class="lab-fig-t">Plan de rupture dans l'échantillon</div><svg viewBox="0 0 ${W} ${H}" width="${W}" height="${H}" style="width:100%;max-width:${W}px;min-width:220px" fill="none" stroke="currentColor" stroke-linecap="round" stroke-linejoin="round" class="f" role="img">${g}</svg></div>`;
  }
  VIEWS['labo-mohr'] = (r) => {
    const pr = presetFrom(r, 'mohr');
    let note = '';
    if (pr) { LABST.mohr = Object.assign(MC_DEF(), { essais: deep(pr.p.essais), c0: pr.p.c0 || 0 }); note = presetNote(pr); }
    if (!LABST.mohr) LABST.mohr = MC_DEF();
    labSave();
    const st = LABST.mohr;
    const body = '<p class="mut">Convention de la mécanique des sols : compressions positives, τ vers le haut. Chaque essai à la rupture donne un cercle ; l\'enveloppe de Mohr-Coulomb τ = c + σ tan φ leur est tangente. Avec deux essais la droite passe exactement par les deux ; au-delà, moindres carrés.</p>'
      + stage(`<div id="mc-fig"></div><div class="lab-two"><div id="mc-plan"></div><div><div id="mc-vals"></div>${obs}</div></div><div id="mc-fx"></div>`)
      + `<div class="lab-ctls"><fieldset><legend>Essais à la rupture</legend><div class="tbl" id="mc-rows">${mcRowsHtml(st)}</div></fieldset><fieldset><legend>Réglages</legend><label class="check"><input type="checkbox" data-k="eff"${st.eff ? ' checked' : ''}> Contraintes effectives (σ', c', φ')</label>${ctl('c0', 'Cohésion imposée (un seul essai)', st.c0, { min: 0, max: 200, step: 1, u: 'kPa' })}${ctl('s3p', 'Prévoir σ<sub>1</sub> à la rupture pour σ<sub>3</sub> =', st.s3p, { min: 0, max: 1000, step: 10, u: 'kPa' })}</fieldset></div>`;
    return labFrame('mohr', body, note);
  };
  VIEWS['labo-mohr'].after = () => {
    const root = $('.lab', main), st = LABST.mohr;
    const upd = () => {
      const m = LS.mohrCoulomb(st.essais.map((e) => ({ s3: +e.s3, s1: +e.s1 })), +st.c0 || 0);
      const p = st.eff ? "'" : '';
      if (!m.ok) { $('#mc-vals', root).innerHTML = `<div class="err-box">${esc(m.err)}</div>`; $('#mc-fig', root).innerHTML = figBox({ type: 'mohr_sol', cercles: st.essais.map((e, i) => ({ s3: +e.s3, s1: +e.s1, txt: `Essai ${i + 1}`, effectif: st.eff })) }); return; }
      $('#mc-fig', root).innerHTML = figBox({ type: 'mohr_sol', unite: 'kPa', cercles: m.E.map((e, i) => ({ s3: e.s3, s1: e.s1, txt: `Essai ${i + 1}`, effectif: st.eff })), enveloppe: { c: m.c, phi: m.phi, txt: `τ = c${p} + σ${p} tan φ${p}` } });
      const big = m.E.reduce((a, e) => (e.s1 - e.s3 > a.s1 - a.s3 ? e : a), m.E[0]);
      $('#mc-plan', root).innerHTML = planSvg(m.theta, big.s1, big.s3);
      const s1p = m.s1f(+st.s3p || 0);
      $('#mc-vals', root).innerHTML = `<div class="kvs kvs-c">${bigVal(`c${p}`, nf(m.c, 2), 'kPa', 'kv-b')}${bigVal(`φ${p}`, nf(m.phi, 2), '°', 'kv-b')}${bigVal('K<sub>p</sub> = tan²(45° + φ/2)', nf(m.Kp, 3), '')}${bigVal('θ = 45° + φ/2', nf(m.theta, 2), '°')}${bigVal(`σ<sub>1</sub> prévu (σ<sub>3</sub> = ${nf(+st.s3p || 0, 0)})`, nf(s1p, 1), 'kPa')}</div>` + (m.E.length > 2 ? `<p class="mut">Écart à la tangence (kPa) : ${m.ecart.map((d) => nf(d, 2)).join(' ; ')}.</p>` : '') + `<p class="mut">${esc(m.how)}</p>`;
      const e1 = m.E[0];
      $('#mc-fx', root).innerHTML = formula([
        `\\tau_f = c${p} + \\sigma${p}\\tan\\varphi${p}`,
        `\\sigma${p}_1 = \\sigma${p}_3\\tan^2\\!\\left(45° + \\tfrac{\\varphi${p}}{2}\\right) + 2c${p}\\tan\\!\\left(45° + \\tfrac{\\varphi${p}}{2}\\right) \\;:\\; ${tn(e1.s3, 1)}\\times${tn(m.Kp, 3)} + 2\\times${tn(m.c, 2)}\\times${tn(Math.sqrt(m.Kp), 3)} = ${tn(m.s1f(e1.s3), 1)}\\ \\text{kPa}`,
        `\\sin\\varphi${p} = \\tan\\alpha \\quad c${p} = \\dfrac{a}{\\cos\\varphi${p}} \\quad\\text{(droite } t = a + s\\tan\\alpha,\\ s = \\tfrac{\\sigma_1+\\sigma_3}{2},\\ t = \\tfrac{\\sigma_1-\\sigma_3}{2}\\text{)}`,
      ]);
      $('#lab-obs', root).innerHTML = `Le plan de rupture fait θ = ${nf(m.theta, 1)}° avec le plan principal majeur (horizontal si σ<sub>1</sub> est vertical) ; le point de tangence de chaque cercle donne (σ ; τ) sur ce plan. ${m.c < 1e-6 ? 'Sans cohésion, l\'enveloppe passe par l\'origine (sol pulvérulent).' : ''}`;
      labSave();
    };
    const restruct = () => { $('#mc-rows', root).innerHTML = mcRowsHtml(st); upd(); };
    bindCtl(root, st, upd);
    root._labAdd = () => { const l = st.essais[st.essais.length - 1] || { s3: 100, s1: 300 }; st.essais.push({ s3: l.s3 + 100, s1: Math.round(l.s1 + 220) }); restruct(); };
    root._labDel = (w, i) => { if (st.essais.length > 1) st.essais.splice(i, 1); restruct(); };
    upd();
  };

  // ---------------------------------------------------------------- actions communes
  const labRoot = (el) => el.closest('.lab') || {};
  ACT['lab-add'] = (el) => { const r = labRoot(el); if (r._labAdd) r._labAdd(el.dataset.what); };
  ACT['lab-del'] = (el) => { const r = labRoot(el); if (r._labDel) r._labDel(el.dataset.what, +el.dataset.i); };
  // bouton « Expérimenter » d'une fiche
  function expButtons(e) {
    if (!e.lab || !e.lab.length) return '';
    return `<div class="exp">${e.lab.map((p) => `<a class="btn exp-btn" href="#labo-${p.k}?ex=${encodeURIComponent(e.id)}">${labIcon(p.k, 30)}<span>Expérimenter dans le labo ${esc((LABI.get(p.k) || { t: p.k }).t)}</span></a>`).join('')}</div>`;
  }

// Générateur pseudo-aléatoire à graine des Essais (pur, sans DOM) : navigateur et Node.
// rng(seed) -> { seed, u(), r(a,b), n(m,s), i(a,b), pick(a), sub(cle) }
const EssaiRng = (function () {
  function hash(s) { let h = 2166136261 >>> 0; s = String(s); for (let i = 0; i < s.length; i++) { h ^= s.charCodeAt(i); h = Math.imul(h, 16777619) >>> 0; } return h >>> 0; }
  function rng(seed) {
    let a = hash('graine:' + (seed >>> 0)) || 1;
    const u = () => { a = (a + 0x6D2B79F5) >>> 0; let t = a; t = Math.imul(t ^ (t >>> 15), t | 1); t ^= t + Math.imul(t ^ (t >>> 7), t | 61); return ((t ^ (t >>> 14)) >>> 0) / 4294967296; };
    const n = (m = 0, s = 1) => { let x = 0, y = 0; while (x === 0) x = u(); y = u(); return m + s * Math.sqrt(-2 * Math.log(x)) * Math.cos(2 * Math.PI * y); };
    return {
      seed: seed >>> 0, u, n,
      r: (lo, hi) => lo + (hi - lo) * u(),
      i: (lo, hi) => lo + Math.floor((hi - lo + 1) * u()),
      pick: (arr) => arr[Math.floor(arr.length * u())],
      sub: (key) => rng((seed ^ hash(key)) >>> 0),
    };
  }
  return { rng, hash };
})();


  // ================================================================ ESSAIS DE LABORATOIRE (moteur commun, lot E1)
  // Inséré dans app.js au build, après les labos (même portée : $, $$, esc, kx, nf, tn, figBox, bigVal, formula, VIEWS, ACT, S, save…).
  // Chaque essai est une définition poussée dans ESSAIS par build/app/essais/<lot>.ui.js (voir essais/LISEZMOI.md).
  const ESSAIS = [];
  const ES_KEY = 'mecasol-essais-v1';
  let ESST = {};
  try { ESST = JSON.parse(localStorage.getItem(ES_KEY) || '{}') || {}; } catch (e) { ESST = {}; }
  function esSave() { try { localStorage.setItem(ES_KEY, JSON.stringify(ESST)); } catch (e) { /* facultatif */ } }
  const esDef = (k) => ESSAIS.find((e) => e.k === k);
  const ES_TABS = [['preparer', 'Préparer'], ['realiser', 'Réaliser'], ['calculer', 'Calculer'], ['interpreter', 'Interpréter'], ['comprendre', 'Comprendre'], ['sources', 'Sources']];
  const esSeed = () => (Math.floor(Math.random() * 2147483646) + 1);
  const clone = (o) => JSON.parse(JSON.stringify(o));
  const blankOf = (def) => (def.blank ? def.blank() : { scal: {}, tabs: {} });
  function esState(def) {
    let st = ESST[def.k];
    if (!st || typeof st !== 'object' || !st.sim) {
      st = ESST[def.k] = { seed: esSeed(), mode: 'sim', step: 0, view: 0, acts: {}, sv: {}, sim: blankOf(def), mes: null, ans: { sim: {}, mes: {} }, ver: { sim: {}, mes: {} }, msg: null, calc: false, quiz: {} };
    }
    st.ans = st.ans || { sim: {}, mes: {} }; st.ver = st.ver || { sim: {}, mes: {} }; st.quiz = st.quiz || {}; st.sv = st.sv || {}; st.acts = st.acts || {};
    if (st.mode === 'mes' && !st.mes) st.mes = def.mesInit ? def.mesInit(clone(st.sim)) : blankOf(def);
    return st;
  }
  const TRUTH = new Map();
  function esTruth(def, st) {
    const key = `${def.k}:${st.seed}`;
    if (!TRUTH.has(key)) TRUTH.set(key, def.gen ? def.gen(EssaiRng.rng(st.seed)) : {});
    return TRUTH.get(key);
  }
  const esData = (st) => (st.mode === 'mes' ? st.mes : st.sim);
  function esCompute(def, d) { try { return def.calc(d) || { err: 'calcul impossible' }; } catch (e) { return { err: e.message }; } }
  function esCtx(def, st, extra) {
    return Object.assign({ def, st, d: st.sim, T: esTruth(def, st), v: st.sv, mode: st.mode }, extra || {});
  }

  // ---------------------------------------------------------------- aides de dessin (scènes SVG, trait d'encre)
  const WAT = '#2a83ab';
  const ESX = {
    W: WAT,
    ws: `stroke="${WAT}"`,
    wf: `fill="${WAT}" fill-opacity=".18"`,
    f: (v, d = 2) => nf(v, d),
    // nombre pour KaTeX (virgule décimale)
    k: (v, d = 3) => tn(v, d),
    svg: (inner, o = {}) => `<svg viewBox="0 0 ${o.w || 360} ${o.h || 240}" class="es-svg${o.cls ? ' ' + o.cls : ''}" role="img" aria-label="${esc(o.lab || 'Scène de l\'essai')}" fill="none" stroke="currentColor" stroke-width="1.4" stroke-linecap="round" stroke-linejoin="round" font-size="12">${inner}</svg>`,
    t: (x, y, s, o = {}) => `<text x="${x}" y="${y}" fill="currentColor" stroke="none"${o.a ? ` text-anchor="${o.a}"` : ''}${o.s ? ` font-size="${o.s}"` : ''}${o.b ? ' font-weight="600"' : ''}${o.c ? ` class="${o.c}"` : ''}>${esc(s)}</text>`,
    arrow: (x1, y1, x2, y2, o = {}) => {
      const a = Math.atan2(y2 - y1, x2 - x1), L = 7;
      const p = (s) => `${(x2 - L * Math.cos(a + s)).toFixed(1)} ${(y2 - L * Math.sin(a + s)).toFixed(1)}`;
      return `<path d="M${x1} ${y1}L${x2} ${y2}"${o.w ? ` ${ESX.ws}` : ''} stroke-width="${o.sw || 1.3}"/><path d="M${x2} ${y2}L${p(0.4)}L${p(-0.4)}Z" fill="${o.w ? WAT : 'currentColor'}" stroke="none"/>`;
    },
    // grains (points) répartis de façon déterministe dans un rectangle
    dots: (x, y, w, h, n, r = 1) => { let g = ''; for (let i = 0; i < n; i++) g += `<circle cx="${(x + 3 + ((i * 37.7) % Math.max(1, w - 6))).toFixed(1)}" cy="${(y + 3 + ((i * 23.3) % Math.max(1, h - 6))).toFixed(1)}" r="${r}" fill="currentColor" stroke="none"/>`; return g; },
    // balance avec afficheur
    balance: (x, y, txt, o = {}) => `<g class="es-bal"><path d="M${x - 46} ${y}h92l-8 22h-76z" stroke-width="1.5"/><rect x="${x - 26}" y="${y + 6}" width="52" height="12" rx="2" stroke-width="1"/>${ESX.t(x, y + 16, txt || '— g', { a: 'middle', s: 10.5, b: 1 })}<path d="M${x - 34} ${y - 3}h68" stroke-width="2.4"/>${o.lab ? ESX.t(x, y + 36, o.lab, { a: 'middle', s: 11 }) : ''}</g>`,
    // étuve
    etuve: (x, y, on, lab) => `<g><rect x="${x}" y="${y}" width="96" height="74" rx="4" stroke-width="1.6"/><rect x="${x + 8}" y="${y + 8}" width="62" height="58" stroke-width="1"/><path d="M${x + 12} ${y + 37}h54" stroke-width=".8"/><circle cx="${x + 83}" cy="${y + 20}" r="5" ${on ? 'fill="currentColor"' : ''}/>${ESX.t(x + 83, y + 44, '105', { a: 'middle', s: 9 })}${ESX.t(x + 83, y + 55, '°C', { a: 'middle', s: 9 })}${on ? `<path d="M${x + 22} ${y + 30}q4-6 0-12M${x + 38} ${y + 30}q4-6 0-12M${x + 54} ${y + 30}q4-6 0-12" stroke-width="1" class="es-a-fume"/>` : ''}${lab ? ESX.t(x + 48, y + 90, lab, { a: 'middle', s: 11 }) : ''}</g>`,
    // tare (petite coupelle) avec un peu de sol
    tare: (x, y, full) => `<g><path d="M${x - 14} ${y}h28l-4 10h-20z" stroke-width="1.2"/>${full ? `<path d="M${x - 11} ${y}q11-8 22 0" fill="currentColor" fill-opacity=".35" stroke-width=".8"/>` : ''}</g>`,
  };
  const esFmt = (v, dec) => (typeof v === 'number' && isFinite(v) ? nf(v, dec ?? 2) : (v === '' || v === undefined || v === null || (typeof v === 'number' && !isFinite(v)) ? '—' : esc(v)));
  const esNum = (s) => { const v = parseFloat(String(s ?? '').replace(/\s/g, '').replace(',', '.')); return isFinite(v) ? v : NaN; };

  // ---------------------------------------------------------------- feuille d'essai
  function esSheet(def, st, edit) {
    const d = esData(st), sh = def.sheet || {};
    let h = '';
    if (sh.scal && sh.scal.length) {
      h += `<div class="es-scal">${sh.scal.map((c) => {
        const v = d.scal[c.k];
        return edit
          ? `<label class="es-sc"><span>${c.lab}</span><span class="ctl-in"><input type="text" inputmode="decimal" class="num cell" data-es="scal.${c.k}" value="${v === undefined || v === null ? '' : esc(String(v).replace('.', ','))}" aria-label="${esc(strip(c.lab))}">${c.u ? `<span class="u">${c.u}</span>` : ''}</span></label>`
          : `<div class="es-sc"><span>${c.lab}</span><b>${esFmt(v, c.dec)}${c.u ? ` <span class="u">${c.u}</span>` : ''}</b></div>`;
      }).join('')}</div>`;
    }
    for (const tb of sh.tabs || []) {
      const rows = d.tabs[tb.id] || [];
      const cols = tb.cols.filter((c) => !c.calc || st.calc || edit === 'calc');
      h += `<div class="es-tb"><div class="es-tb-h">${tb.t}</div><div class="tbl"><table class="es-t"><thead><tr><th>${tb.rowHead || 'n°'}</th>${cols.map((c) => `<th${c.calc ? ' class="es-calc"' : ''}>${c.lab}${c.u ? `<br><span class="u">${c.u}</span>` : ''}</th>`).join('')}${edit && tb.dyn ? '<th></th>' : ''}</tr></thead><tbody>`;
      if (!rows.length) h += `<tr><td colspan="${cols.length + 1}" class="mut">${edit ? 'Aucune ligne : ajoute-en une.' : 'Pas encore de lecture : réalise l\'essai.'}</td></tr>`;
      rows.forEach((r, i) => {
        h += `<tr><td>${tb.rowLab ? tb.rowLab(r, i) : i + 1}</td>${cols.map((c) => {
          if (c.calc) { let v; try { v = c.calc(r, d); } catch (e) { v = NaN; } return `<td class="es-calc" data-esc="${tb.id}.${i}.${c.k}">${esFmt(v, c.dec)}</td>`; }
          const v = r[c.k];
          return edit && !c.ro ? `<td><input type="text" inputmode="decimal" class="num cell" data-es="tabs.${tb.id}.${i}.${c.k}" value="${v === undefined || v === null ? '' : esc(String(v).replace('.', ','))}" aria-label="${esc(strip(c.lab))} ligne ${i + 1}"></td>` : `<td>${esFmt(v, c.dec)}</td>`;
        }).join('')}${edit && tb.dyn ? `<td><button type="button" class="btn sm" data-act="es-del" data-tb="${tb.id}" data-i="${i}" aria-label="Supprimer la ligne">×</button></td>` : ''}</tr>`;
      });
      h += '</tbody></table></div>';
      if (edit && tb.dyn) h += `<button type="button" class="btn sm" data-act="es-add" data-tb="${tb.id}">Ajouter une ligne</button>`;
      h += '</div>';
    }
    const nCalc = (sh.tabs || []).reduce((a, tb) => a + tb.cols.filter((c) => c.calc).length, 0);
    if (nCalc && edit !== 'calc') h += `<label class="check es-showcalc"><input type="checkbox" data-act-chk="es-calc"${st.calc ? ' checked' : ''}> Afficher les colonnes calculées (après avoir fait tes calculs)</label>`;
    return `<div class="es-sheet">${h}</div>`;
  }

  // ---------------------------------------------------------------- onglets
  function esHeadHtml(def, st) {
    const T = esTruth(def, st);
    return `<div class="es-mode"><div class="chips" role="group" aria-label="Origine des lectures"><button type="button" class="chip${st.mode === 'sim' ? ' on' : ''}" data-act="es-mode" data-v="sim">Lectures simulées</button><button type="button" class="chip${st.mode === 'mes' ? ' on' : ''}" data-act="es-mode" data-v="mes">Mes mesures</button></div>${st.mode === 'sim' ? `<div class="row"><span class="mut">Échantillon n° ${st.seed % 100000}${def.solTxt ? ', ' + esc(def.solTxt(T)) : ''}</span><button type="button" class="btn sm" data-act="es-new">Nouvel échantillon</button></div>` : '<p class="mut">Saisis les lectures de ton TP dans la feuille : mêmes calculs, mêmes contrôles de validité.</p>'}</div>`;
  }
  function tabPreparer(def) {
    const p = def.prep || {};
    let h = '';
    if (p.but) h += `<h2>But de l'essai</h2>${p.but}`;
    if (p.principe) h += `<h2>Principe</h2>${p.principe}`;
    if (p.grandeurs) h += `<h2>Grandeurs</h2><div class="tbl"><table><thead><tr><th>Grandeur</th><th>Définition</th><th>Unité</th><th></th></tr></thead><tbody>${p.grandeurs.map((g) => `<tr><td>${g[0]}</td><td>${g[1]}</td><td>${g[2] || ''}</td><td>${g[3] ? '<span class="badge acc">mesurée</span>' : '<span class="badge">calculée</span>'}</td></tr>`).join('')}</tbody></table></div>`;
    if (p.materiel) h += `<h2>Matériel</h2>${p.schema ? `<div class="fig es-fig">${p.schema()}</div>` : ''}<ul>${p.materiel.map((m) => `<li>${m}</li>`).join('')}</ul>`;
    if (p.echantillon) h += `<h2>Préparation de l'échantillon</h2>${p.echantillon}`;
    return h;
  }
  function stepCtx(def, st, i, extra) { return esCtx(def, st, Object.assign({ i, n: (id) => (st.acts[`${i}:${id}`] || 0) }, extra)); }
  function stepDone(def, st, i) {
    const s = def.steps[i];
    const c = stepCtx(def, st, i);
    if (s.done) { try { return !!s.done(c); } catch (e) { return false; } }
    return (s.acts || []).every((a) => (st.acts[`${i}:${a.id}`] || 0) > 0);
  }
  function tabRealiser(def, st) {
    const N = def.steps.length, sim = st.mode === 'sim';
    const vi = Math.min(st.view ?? st.step, sim ? Math.min(st.step, N - 1) : N - 1);
    const s = def.steps[vi], c = stepCtx(def, st, vi);
    let h = `<ol class="es-dots">${def.steps.map((x, i) => `<li><button type="button" class="es-dot${i === vi ? ' on' : ''}${sim && i < st.step ? ' ok' : ''}" data-act="es-go" data-i="${i}"${sim && i > st.step ? ' disabled' : ''} aria-label="Étape ${i + 1} : ${esc(strip(x.t))}">${i + 1}</button></li>`).join('')}</ol>`;
    let scene = '';
    try { scene = s.scene ? s.scene(c) : ''; } catch (e) { scene = `<div class="err-box">Scène : ${esc(e.message)}</div>`; }
    const play = st.msg && st.msg.i === vi && st.msg.fresh ? ' es-play' : '';
    if (st.msg) st.msg.fresh = false;
    h += `<section class="es-step"><h2 class="es-step-h"><span>Étape ${vi + 1}/${N}</span> ${s.t}</h2><div class="es-scene${play}">${scene}</div>`;
    if (sim) {
      if (st.msg && st.msg.i === vi) h += `<div class="es-msg ${st.msg.c || ''}" role="status">${st.msg.h}</div>`;
      const cur = vi === st.step;
      h += `<div class="row es-acts">${(s.acts || []).map((a) => {
        let en = cur;
        if (en && a.en) { try { en = !!a.en(c); } catch (e) { en = false; } }
        if (en && a.max && c.n(a.id) >= a.max) en = false;
        return `<button type="button" class="btn${a.pri !== false ? ' pri' : ''}" data-act="es-run" data-i="${vi}" data-id="${a.id}"${en ? '' : ' disabled'}>${a.lab}${c.n(a.id) && a.count !== false ? ` <span class="es-n">×${c.n(a.id)}</span>` : ''}</button>`;
      }).join('')}</div>`;
      if (s.state) { try { h += `<p class="mut es-state">${s.state(c)}</p>`; } catch (e) { /* rien */ } }
    } else h += '<p class="lab-note">Mode « Mes mesures » : les boutons d\'action sont coupés ; lis la procédure et reporte tes lectures dans la feuille (onglet Calculer).</p>';
    h += `<dl class="es-dl"><dt>Ce que tu fais</dt><dd>${s.faire}</dd><dt>Pourquoi</dt><dd>${s.pourquoi}</dd><dt>Erreur à éviter</dt><dd>${s.erreur}</dd></dl>`;
    const done = sim ? stepDone(def, st, vi) : true;
    const last = vi === N - 1;
    h += `<div class="nextprev"><button type="button" class="btn" data-act="es-go" data-i="${vi - 1}"${vi ? '' : ' disabled'}>Étape précédente</button>${last ? (done ? '<button type="button" class="btn pri" data-act="es-tab" data-v="calculer">Essai terminé : calculer</button>' : '<span class="mut">Termine cette étape.</span>') : `<button type="button" class="btn pri" data-act="es-next" data-i="${vi}"${done ? '' : ' disabled'}>Étape suivante</button>`}</div></section>`;
    h += `<h2>Feuille d'essai</h2>${esSheet(def, st, false)}`;
    return h;
  }
  // ---------------------------------------------------------------- calcul et vérification
  function esInputs(def, R, d) { try { return def.inputs ? def.inputs(R, d) || [] : []; } catch (e) { return []; } }
  function esCheckOne(inp, raw) {
    if (inp.type === 'choice') return raw === '' || raw === undefined ? null : String(raw) === String(inp.val);
    const x = esNum(raw);
    if (!isFinite(x)) return null;
    const t = inp.tol || { rel: 0.01 };
    const lim = Math.max(t.abs || 0, (t.rel || 0) * Math.abs(inp.val));
    return Math.abs(x - inp.val) <= lim + 1e-12;
  }
  const tolTxt = (t) => (t ? (t.abs ? `± ${nf(t.abs, 4)}` : '') + (t.abs && t.rel ? ' ou ' : '') + (t.rel ? `± ${nf(t.rel * 100, 2)} %` : '') : '± 1 %');
  function inputHtml(def, st, inp) {
    const m = st.mode, a = st.ans[m][inp.k] ?? '', ver = st.ver[m][inp.k];
    const na = inp.val === null || inp.val === undefined || (typeof inp.val === 'number' && !isFinite(inp.val));
    let field;
    if (na) field = '<span class="mut">non calculable</span>';
    else if (inp.type === 'choice') field = `<select data-esa="${inp.k}" aria-label="${esc(strip(inp.lab))}"><option value="">—</option>${inp.opts.map((o) => `<option value="${esc(o)}"${String(a) === String(o) ? ' selected' : ''}>${esc(o)}</option>`).join('')}</select>`;
    else field = `<input type="text" inputmode="decimal" class="num cell" data-esa="${inp.k}" value="${esc(a)}" aria-label="${esc(strip(inp.lab))}">${inp.u ? `<span class="u">${inp.u}</span>` : ''}`;
    let res = '';
    if (ver === true) res = '<span class="badge ok">juste</span>';
    else if (ver === false) res = '<span class="badge ko">faux</span>';
    else if (ver === 0) res = '<span class="badge">à saisir</span>';
    const tol = na || inp.type === 'choice' ? '' : `<span class="mut es-tol">tolérance ${tolTxt(inp.tol)}${inp.tolWhy ? ' (' + inp.tolWhy + ')' : ''}</span>`;
    return `<div class="es-in${ver === true ? ' good' : ver === false ? ' bad' : ''}" data-k="${inp.k}"><div class="es-in-l">${inp.lab}</div><div class="es-in-f">${field}${res}</div>${tol}${na ? `<p class="mut">${inp.na || 'Les données ne permettent pas ce calcul.'}</p>` : `<details class="es-how"><summary>Voir le calcul</summary><div class="lab-fx">${(inp.how || []).map((t) => (t.startsWith('<') ? t : `<div class="fx">${kx(t, true)}</div>`)).join('')}</div>${inp.ref ? `<p class="src">${inp.ref}</p>` : ''}</details>`}</div>`;
  }
  function tabCalculer(def, st) {
    const d = esData(st), R = esCompute(def, d);
    let h = esHeadHtml(def, st);
    h += `<h2>Feuille d'essai${st.mode === 'mes' ? ' (tes mesures)' : ''}</h2>`;
    if (st.mode === 'mes') h += `<div class="row"><button type="button" class="btn sm" data-act="es-mes-copy">Repartir des lectures simulées</button><button type="button" class="btn sm" data-act="es-mes-clear">Feuille vide</button></div>`;
    h += esSheet(def, st, st.mode === 'mes');
    h += '<h2>Tes résultats</h2>';
    if (R.err) h += `<div class="lab-warn">${esc(R.err)} Fais d'abord l'essai (onglet Réaliser) ou saisis tes mesures.</div>`;
    const ins = esInputs(def, R, d);
    h += `<p class="mut">Fais les calculs sur ta copie, saisis tes valeurs (virgule acceptée), puis vérifie. « Voir le calcul » donne la démarche complète.</p><div class="es-ins">${ins.map((i) => inputHtml(def, st, i)).join('')}</div>`;
    if (ins.length) h += '<div class="row"><button type="button" class="btn pri" data-act="es-verify">Vérifier</button><button type="button" class="btn" data-act="es-howall">Voir tous les calculs</button></div>';
    h += '<div class="nextprev"><span></span><button type="button" class="btn" data-act="es-tab" data-v="interpreter">Interpréter</button></div>';
    return h;
  }
  const ES_ST = { ok: ['ok', 'OK'], warn: ['ora', 'Alerte'], ko: ['ko', 'Non conforme'], na: ['', 'Non vérifiable'] };
  function tabInterpreter(def, st) {
    const d = esData(st), R = esCompute(def, d);
    let h = esHeadHtml(def, st);
    if (R.err) h += `<div class="lab-warn">${esc(R.err)} Fais d'abord l'essai (onglet Réaliser) ou saisis tes mesures.</div>`;
    try { h += def.interp ? def.interp(R, d, esCtx(def, st)) : ''; } catch (e) { h += `<div class="err-box">Interprétation impossible : ${esc(e.message)}</div>`; }
    let ch = [];
    try { ch = def.checks ? def.checks(R, d, esCtx(def, st)) : []; } catch (e) { ch = R.err ? [{ s: 'na', t: 'Contrôles', why: 'Ils s\'affichent dès que les lectures sont complètes.' }] : [{ s: 'ko', t: 'Contrôles', why: esc(e.message) }]; }
    const nb = (s) => ch.filter((c) => c.s === s).length;
    h += `<h2>Contrôles de validité</h2><p class="mut">${nb('ok')} OK · ${nb('warn')} alerte(s) · ${nb('ko')} non conforme(s)${nb('na') ? ` · ${nb('na')} non vérifiable(s)` : ''}. Chaque contrôle dit ce qu'il vérifie et pourquoi.</p><ul class="es-chk">${ch.map((c) => { const [cl, lab] = ES_ST[c.s] || ES_ST.na; return `<li class="es-c-${c.s}"><div><span class="badge ${cl}">${lab}</span> <b>${c.t}</b></div><div class="es-c-why">${c.why}</div></li>`; }).join('')}</ul>`;
    return h;
  }
  function tabComprendre(def, st) {
    const c = def.comprendre || {};
    let h = '';
    if (c.points) h += `<h2>Ce qu'il faut avoir compris</h2><ol>${c.points.map((p) => `<li>${p}</li>`).join('')}</ol>`;
    if (c.erreurs) h += `<h2>Erreurs fréquentes et leur effet</h2><div class="tbl"><table><thead><tr><th>Erreur</th><th>Effet sur le résultat</th></tr></thead><tbody>${c.erreurs.map((e) => `<tr><td>${e[0]}</td><td>${e[1]}</td></tr>`).join('')}</tbody></table></div>`;
    if (c.oral) h += `<h2>Questions d'oral</h2>${c.oral.map((q) => `<details class="es-oral"><summary>${q[0]}</summary><div>${q[1]}</div></details>`).join('')}`;
    if (c.quiz) {
      h += '<h2>Quiz</h2>';
      c.quiz.forEach((q, qi) => {
        const ans = st.quiz[qi];
        h += `<div class="es-quiz card flat"><p><b>${qi + 1}.</b> ${q.q}</p><div class="choices">${q.c.map((x, i) => {
          let cls = 'choice';
          if (ans !== undefined) { if (i === q.b) cls += ' good'; else if (i === ans) cls += ' bad'; }
          return `<button type="button" class="${cls}" data-act="es-quiz" data-q="${qi}" data-i="${i}"${ans !== undefined ? ' disabled' : ''}>${String.fromCharCode(65 + i)}. ${x}</button>`;
        }).join('')}</div>${ans !== undefined ? `<div class="panel p-co"><div class="ph">${ans === q.b ? 'Juste' : 'Faux'}</div><p>${q.x}</p></div>` : ''}</div>`;
      });
      const n = Object.keys(st.quiz).length;
      if (n) h += `<p class="mut">Score : ${c.quiz.filter((q, i) => st.quiz[i] === q.b).length}/${c.quiz.length}. <button type="button" class="btn sm" data-act="es-quiz-reset">Recommencer le quiz</button></p>`;
    }
    return h;
  }
  function tabSources(def) {
    return `<h2>Sources</h2><p class="mut">D'abord le cours du Pr Makhaly Ba ; la littérature en ligne complète ce que le cours ne précise pas (cadences, durées, dimensions, tolérances). Seules les sources effectivement lues sont citées.</p><ul class="es-src">${(def.sources || []).map((s) => `<li><b>${s.t}</b>${s.u ? `<br><a href="${esc(s.u)}" target="_blank" rel="noopener noreferrer">${esc(s.u)}</a>` : ''}${s.note ? `<br><span class="mut">${s.note}</span>` : ''}</li>`).join('')}</ul>`;
  }

  // ---------------------------------------------------------------- pages
  const esIcon = (def, w = 64) => `<svg class="lab-ico" viewBox="0 0 80 64" width="${w}" height="${Math.round(w * 0.8)}" fill="none" stroke="currentColor" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true">${def.ico || '<path d="M30 6h20M33 6v18L18 54a4 4 0 004 6h36a4 4 0 004-6L47 24V6" stroke-width="1.6"/>'}</svg>`;
  function essaisCard() {
    if (!ESSAIS.length) return '';
    return `<a class="es-card" href="#essais" data-ch="6"><i class="plate">${esIcon({}, 64)}</i><div><div class="lab-card-t">Essais de laboratoire</div><div class="mut">${ESSAIS.length} essai${ESSAIS.length > 1 ? 's' : ''} du cours à réaliser pas à pas sur un appareil simulé, chacun avec sa fiche PDF à emporter en salle de TP.</div></div></a>`;
  }
  function essaisButtons(n) {
    const L = ESSAIS.filter((e) => (e.ch || []).includes(n));
    return L.length ? `<div class="row">${L.map((e) => `<a class="btn exp-btn" href="#essai-${e.k}">${esIcon(e, 30)}<span>Essai ${esc(e.t)}</span></a>`).join('')}</div>` : '';
  }
  function essaisForLab(k) {
    const L = ESSAIS.filter((e) => e.lab === k);
    return L.length ? `<p class="lab-note">Pour réaliser l'essai pas à pas sur l'appareil : ${L.map((e) => `<a href="#essai-${e.k}">essai ${esc(e.t)}</a>`).join(', ')}.</p>` : '';
  }
  VIEWS.essais = () => {
    let h = '<h1>Essais de laboratoire</h1><p class="mut">Pour chaque essai vu en cours : à quoi il sert, le matériel, le mode opératoire sur un appareil simulé, la feuille d\'essai, tes calculs vérifiés et les contrôles de validité. Le mode « Mes mesures » reprend tes vraies lectures de TP. La fiche PDF réunit tout cela, avec une feuille d\'essai vierge à remplir.</p>';
    if (!ESSAIS.length) return h + '<p class="empty">Aucun essai chargé.</p>';
    for (const n of [1, 2, 3, 4, 5, 6]) {
      const L = ESSAIS.filter((e) => (e.ch || [])[0] === n);
      if (!L.length) continue;
      h += `<h2 class="es-h2" data-ch="${n}"><i></i>${n}. ${esc(chShort(n))}</h2><div class="lab-grid">`;
      for (const e of L) h += `<div class="lab-card es-c" data-ch="${n}"><a class="plate" href="#essai-${e.k}" tabindex="-1" aria-hidden="true">${esIcon(e)}</a><div><a class="lab-card-t" href="#essai-${e.k}">${esc(e.t)}</a><div class="mut">${e.d || ''}</div><div class="es-f"><span>${esc(e.norme || '')}</span>${pdfBtn(`es-${e.k}`, 'Fiche PDF', 'sm')}</div></div></div>`;
      h += '</div>';
    }
    return h;
  };
  VIEWS.essai = (r) => {
    const def = esDef(r.id);
    if (!def) return '<p class="empty">Essai introuvable.</p><p><a href="#essais">Tous les essais</a></p>';
    const st = esState(def);
    const tab = ES_TABS.some((t) => t[0] === r.params.get('t')) ? r.params.get('t') : (st.tab || 'preparer');
    st.tab = tab;
    S.last = { hash: `#essai-${def.k}`, label: `Essai : ${def.t}` }; save();
    let h = `<div class="es" data-es-k="${def.k}"><header class="ch-h bleed"><div class="ch-x"></div><div class="ch-t es-t0"><i class="plate">${esIcon(def, 76)}</i><div><p class="kicker"><a href="#essais">Essais</a> / ${def.ch.length > 1 ? 'chapitres' : 'chapitre'} ${def.ch.join(' et ')}, ${esc(def.norme || '')}</p><h1>${esc(def.t)}</h1></div></div></header>`;
    if (def.d) h += `<p class="mut">${def.d}</p>`;
    h += `<div class="row">${pdfBtn(`es-${def.k}`, 'Télécharger la fiche d\'essai en PDF', 'pri')}</div>`;
    h += `<div class="chips es-tabs" role="tablist">${ES_TABS.map(([k, l]) => `<button type="button" role="tab" class="chip${k === tab ? ' on' : ''}" data-act="es-tab" data-v="${k}" aria-selected="${k === tab}">${l}</button>`).join('')}</div><div id="es-body"></div>`;
    h += `<div class="lab-links"><div class="lab-links-h">Pour aller plus loin</div><div class="row">${(def.ch || []).map((n) => (CHI.get(n) ? `<a class="btn" href="#cours-ch${n}">Cours, chapitre ${n}</a>` : '')).join('')}${def.lab && typeof LABI !== 'undefined' && LABI.get(def.lab) ? `<a class="btn" href="#labo-${def.lab}">Labo ${esc(LABI.get(def.lab).t)}</a>` : ''}</div></div></div>`;
    return h;
  };
  VIEWS.essai.after = (r) => { const def = esDef(r.id); if (def) esDraw(def); };
  function esDraw(def) {
    const box = $('#es-body', main);
    if (!box) return;
    const st = esState(def);
    let h;
    try {
      h = { preparer: tabPreparer, realiser: tabRealiser, calculer: tabCalculer, interpreter: tabInterpreter, comprendre: tabComprendre, sources: tabSources }[st.tab || 'preparer'](def, st);
    } catch (e) { h = `<div class="err-box">Cet onglet n'a pas pu s'afficher (${esc(e.message)}).</div>`; }
    box.innerHTML = h;
    for (const b of $$('.es-tabs .chip', main)) { const on = b.dataset.v === st.tab; b.classList.toggle('on', on); b.setAttribute('aria-selected', on); }
    try { post(box); } catch (e) { /* rien */ }
    esSave();
  }
  const esCur = (el) => { const r = el.closest('.es'); const def = r && esDef(r.dataset.esK); return def ? { def, st: esState(def) } : null; };
  function esTab(def, st, t) {
    st.tab = t;
    try { history.replaceState(null, '', `#essai-${def.k}?t=${t}`); } catch (e) { /* rien */ }
    esDraw(def);
    const b = $('.es-tabs', main); if (b && b.getBoundingClientRect().top < 0) b.scrollIntoView({ block: 'start' });
  }
  function esRun(def, st, i, id) {
    const s = def.steps[i], a = (s.acts || []).find((x) => x.id === id);
    if (!a || i !== st.step || st.mode !== 'sim') return;
    const key = `${i}:${id}`, n = st.acts[key] || 0;
    const c = stepCtx(def, st, i, { R: EssaiRng.rng(st.seed).sub(`${key}:${n}`) });
    if (a.en && !a.en(c)) return;
    let out;
    try { out = a.run(c); } catch (e) { out = { h: `Action impossible : ${esc(e.message)}`, c: 'ko' }; }
    st.acts[key] = n + 1;
    if (typeof out === 'string') out = { h: out };
    st.msg = Object.assign({ i, fresh: true }, out || { h: '' });
    st.ver.sim = {};
  }
  function esNewSample(def, st) {
    Object.assign(st, { seed: esSeed(), step: 0, view: 0, acts: {}, sv: {}, sim: blankOf(def), msg: null });
    st.ans.sim = {}; st.ver.sim = {};
  }
  Object.assign(ACT, {
    'es-tab'(el) { const c = esCur(el); if (c) esTab(c.def, c.st, el.dataset.v); },
    'es-go'(el) { const c = esCur(el); if (!c) return; const i = +el.dataset.i; if (i < 0) return; c.st.view = i; esDraw(c.def); },
    'es-next'(el) {
      const c = esCur(el); if (!c) return;
      const { def, st } = c, i = +el.dataset.i;
      if (st.mode === 'sim' && i === st.step) { if (!stepDone(def, st, i)) return; st.step = Math.min(def.steps.length - 1, i + 1); }
      st.view = i + 1; st.msg = null; esDraw(def);
      const sc = $('.es-step', main); if (sc && sc.getBoundingClientRect().top < 0) sc.scrollIntoView({ block: 'start' });
    },
    'es-run'(el) { const c = esCur(el); if (!c) return; esRun(c.def, c.st, +el.dataset.i, el.dataset.id); esDraw(c.def); },
    'es-new'(el) { const c = esCur(el); if (!c) return; esNewSample(c.def, c.st); esDraw(c.def); },
    'es-mode'(el) { const c = esCur(el); if (!c) return; c.st.mode = el.dataset.v; esState(c.def); esDraw(c.def); },
    'es-mes-copy'(el) { const c = esCur(el); if (!c) return; c.st.mes = clone(c.st.sim); c.st.ver.mes = {}; esDraw(c.def); },
    'es-mes-clear'(el) { const c = esCur(el); if (!c) return; c.st.mes = c.def.mesInit ? c.def.mesInit(blankOf(c.def)) : blankOf(c.def); c.st.ver.mes = {}; esDraw(c.def); },
    'es-add'(el) {
      const c = esCur(el); if (!c || c.st.mode !== 'mes') return;
      const tb = (c.def.sheet.tabs || []).find((t) => t.id === el.dataset.tb); if (!tb) return;
      const rows = c.st.mes.tabs[tb.id] = c.st.mes.tabs[tb.id] || [];
      rows.push(tb.newRow ? tb.newRow(rows) : {}); esDraw(c.def);
    },
    'es-del'(el) { const c = esCur(el); if (!c || c.st.mode !== 'mes') return; const rows = c.st.mes.tabs[el.dataset.tb]; if (rows) rows.splice(+el.dataset.i, 1); c.st.ver.mes = {}; esDraw(c.def); },
    'es-verify'(el) {
      const c = esCur(el); if (!c) return;
      const { def, st } = c, R = esCompute(def, esData(st));
      for (const inp of esInputs(def, R, esData(st))) {
        if (inp.val === null || inp.val === undefined || (typeof inp.val === 'number' && !isFinite(inp.val))) continue;
        const r = esCheckOne(inp, st.ans[st.mode][inp.k]);
        st.ver[st.mode][inp.k] = r === null ? 0 : r;
      }
      esDraw(def);
    },
    'es-howall'(el) { const r = el.closest('.es'); if (r) for (const d of $$('details.es-how', r)) d.open = true; },
    'es-quiz'(el) { const c = esCur(el); if (!c) return; const q = +el.dataset.q; if (c.st.quiz[q] === undefined) c.st.quiz[q] = +el.dataset.i; esDraw(c.def); },
    'es-quiz-reset'(el) { const c = esCur(el); if (!c) return; c.st.quiz = {}; esDraw(c.def); },
  });
  // saisie : feuille « Mes mesures » et résultats de l'étudiant
  document.addEventListener('input', (ev) => {
    const el = ev.target;
    if (!el.closest || !el.closest('.es')) return;
    const c = esCur(el); if (!c) return;
    if (el.dataset.esa !== undefined) { c.st.ans[c.st.mode][el.dataset.esa] = el.value; esSave(); return; }
    const p = el.dataset.es;
    if (p && c.st.mode === 'mes') {
      const v = esNum(el.value), ks = p.split('.');
      let o = c.st.mes;
      for (let i = 0; i < ks.length - 1; i++) o = o[ks[i]];
      o[ks[ks.length - 1]] = isFinite(v) ? v : (el.value.trim() === '' ? '' : el.value);
      c.st.ver.mes = {};
      esSave();
      esRefreshCalc(c.def, c.st, el.closest('.es'));
    }
  });
  // colonnes calculées de la feuille mises à jour sur place (sans perdre le champ en cours de saisie)
  function esRefreshCalc(def, st, root) {
    const d = esData(st);
    for (const td of $$('td[data-esc]', root)) {
      const [id, i, k] = td.dataset.esc.split('.');
      const tb = (def.sheet.tabs || []).find((t) => t.id === id), col = tb && tb.cols.find((x) => x.k === k), row = (d.tabs[id] || [])[+i];
      if (!col || !row) continue;
      let v; try { v = col.calc(row, d); } catch (e) { v = NaN; }
      td.innerHTML = esFmt(v, col.dec);
    }
  }
  document.addEventListener('change', (ev) => {
    const el = ev.target;
    if (!el.closest || !el.closest('.es')) return;
    const c = esCur(el); if (!c) return;
    if (el.tagName === 'SELECT' && el.dataset.esa !== undefined) { c.st.ans[c.st.mode][el.dataset.esa] = el.value; esSave(); }
    if (el.dataset.actChk === 'es-calc') { c.st.calc = el.checked; esDraw(c.def); }
  });
  // accès pour les tests (jsdom) : liste des essais, état, calcul exact
  window.MSEssais = { list: ESSAIS, state: (k) => esState(esDef(k)), truth: (k) => esTruth(esDef(k), esState(esDef(k))), compute: (k) => { const d = esDef(k); return esCompute(d, esData(esState(d))); }, inputs: (k) => { const d = esDef(k), st = esState(d), D = esData(st); return esInputs(d, esCompute(d, D), D); }, done: (k, i) => stepDone(esDef(k), esState(esDef(k)), i) };

// ---- essais/e1.calc.js
// Lot E1 — calculs et simulations (purs, sans DOM) : limites d'Atterberg (NF P 94-051), tamisage (NF P 94-056).
// Données d'un essai : d = { scal: {…}, tabs: { id: [ {…}, … ] } } (voir essais/LISEZMOI.md).
const E1C = (function () {
  const L10 = Math.log10;
  const ok = (v) => typeof v === 'number' && isFinite(v);
  const r2 = (v) => Math.round(v * 100) / 100;
  const r1 = (v) => Math.round(v * 10) / 10;
  // teneur en eau (%) à partir des trois pesées : tare m1, tare + sol humide m2, tare + sol sec m3
  function wDe(m1, m2, m3) { return ok(m1) && ok(m2) && ok(m3) && m3 > m1 && m2 >= m3 ? ((m2 - m3) / (m3 - m1)) * 100 : NaN; }
  // droite des moindres carrés w = a + b log10 N
  function regLog(P) {
    const n = P.length;
    if (n < 2) return null;
    const X = P.map((p) => L10(p[0])), Y = P.map((p) => p[1]);
    const mx = X.reduce((s, v) => s + v, 0) / n, my = Y.reduce((s, v) => s + v, 0) / n;
    let sxx = 0, sxy = 0, syy = 0;
    for (let i = 0; i < n; i++) { sxx += (X[i] - mx) ** 2; sxy += (X[i] - mx) * (Y[i] - my); syy += (Y[i] - my) ** 2; }
    if (sxx < 1e-12) return null;
    const b = sxy / sxx, a = my - b * mx;
    const res = Y.map((y, i) => y - (a + b * X[i]));
    return { a, b, mx, my, sxx, sxy, n, res, r2: syy > 0 ? (sxy * sxy) / (sxx * syy) : 1, at: (N) => a + b * L10(N) };
  }
  // ligne A du cours (formulaire ch. 1, F29) : IP = 0,73 (wL − 20), palier IP ≈ 7 à gauche (lecture graphique)
  const ligneA = (wL) => Math.max(7, 0.73 * (wL - 20));
  function classeFin(wL, Ip) {
    const au = Ip > ligneA(wL), tp = wL >= 50;
    if (au) return tp ? { s: 'At', n: 'argile très plastique' } : { s: 'Ap', n: 'argile peu plastique' };
    return tp ? { s: 'Lt', n: 'limon très plastique (ou Ot si organique)' } : { s: 'Lp', n: 'limon peu plastique (ou Op si organique)' };
  }
  const etatIp = (Ip) => (Ip < 5 ? 'non plastique' : Ip < 15 ? 'peu plastique' : Ip < 40 ? 'plastique' : 'très plastique');
  const etatIc = (Ic) => (Ic < 0 ? 'liquide' : Ic < 0.25 ? 'très mou' : Ic < 0.5 ? 'mou' : Ic < 0.75 ? 'mi-consistant' : Ic <= 1 ? 'consistant' : 'très consistant (solide)');
  const NMIN = 15, NMAX = 35;

  function atterberg(d) {
    const T = (d && d.tabs) || {}, Sc = (d && d.scal) || {};
    const pts = (T.wl || []).map((r, i) => ({ i, N: +r.N, w: wDe(+r.m1, +r.m2, +r.m3) })).filter((p) => ok(p.N) && p.N > 0 && ok(p.w));
    const inR = pts.filter((p) => p.N >= NMIN && p.N <= NMAX);
    const used = inR.length >= 2 ? inR : pts;
    const fit = regLog(used.map((p) => [p.N, p.w]));
    const wps = (T.wp || []).map((r) => wDe(+r.m1, +r.m2, +r.m3)).filter(ok);
    const R = { pts, used, horsPlage: pts.filter((p) => p.N < NMIN || p.N > NMAX), fit, wps, err: '' };
    if (!fit) R.err = 'Il faut au moins deux points (N, w) complets pour tracer la droite.';
    R.wL = fit ? fit.at(25) : NaN;
    R.wP = wps.length ? wps.reduce((s, v) => s + v, 0) / wps.length : NaN;
    R.Ip = R.wL - R.wP;
    R.wnat = Sc.wnat !== undefined && Sc.wnat !== '' && ok(+Sc.wnat) ? +Sc.wnat : NaN;
    R.Ic = ok(R.wnat) && R.Ip > 0 ? (R.wL - R.wnat) / R.Ip : NaN;
    R.A = ok(R.wL) ? ligneA(R.wL) : NaN;
    R.cl = ok(R.wL) && ok(R.Ip) ? classeFin(R.wL, R.Ip) : null;
    R.etatIp = ok(R.Ip) ? etatIp(R.Ip) : '';
    R.etatIc = ok(R.Ic) ? etatIc(R.Ic) : '';
    return R;
  }

  // ---------------- simulation Atterberg : sol « vrai » caché
  function genAtt(R) {
    const type = R.pick(['Ap', 'Ap', 'At', 'Lp', 'Lt']);
    const wL = type === 'Ap' ? R.r(28, 48) : type === 'At' ? R.r(52, 85) : type === 'Lp' ? R.r(30, 48) : R.r(52, 75);
    const A = ligneA(wL);
    const above = type[0] === 'A';
    let Ip = above ? A + R.r(3, Math.min(22, 0.9 * (wL - 8) - A)) : A - R.r(2, Math.max(3, A - 5));
    Ip = Math.max(5, Ip);
    const wP = wL - Ip;
    const s = R.r(0.22, 0.34) * wL; // pente de la droite w–log N (% par décade)
    const Ic = R.r(-0.1, 1.15);
    return { type, wL, wP, Ip, s, wnat: r1(wL - Ic * Ip), w0: wL + s * L10(25 / 12.5) };
  }
  // nombre de coups pour fermer la rainure sur 10 mm à la teneur en eau w
  function nCoups(T, w, R) { return Math.max(3, Math.round(25 * Math.pow(10, (T.wL - w) / T.s) * Math.pow(10, R.n(0, 0.018)))); }
  // trois pesées (0,01 g) d'un prélèvement de teneur en eau w
  function pesees(R, w, msLo, msHi) {
    const m1 = r2(R.r(18, 34)), ms = R.r(msLo, msHi);
    const wm = w + R.n(0, 0.12);
    return { m1, m2: r2(m1 + ms * (1 + wm / 100)), m3: r2(m1 + ms) };
  }
  // état d'un fil roulé à 3 mm
  function etatFil(T, w) { return w > T.wP + 0.45 ? 'lisse' : w >= T.wP - 0.7 ? 'fissure' : 'casse'; }

  // ---------------- tamisage
  const SERIE = [63, 31.5, 20, 12.5, 8, 5, 2, 1, 0.5, 0.25, 0.125, 0.08];
  // interpolation linéaire en log D : P = liste [D, T] (D croissant). Renvoie D pour T = x
  function dPour(P, x) {
    for (let i = 0; i < P.length - 1; i++) {
      const [d1, t1] = P[i], [d2, t2] = P[i + 1];
      if (t1 <= x && x <= t2 && t2 > t1) return { D: Math.pow(10, L10(d1) + ((x - t1) / (t2 - t1)) * (L10(d2) - L10(d1))), d1, t1, d2, t2 };
    }
    return null;
  }
  // tamisat à l'ouverture D (interpolé en log D)
  function tPour(P, D) {
    const e = P.find((p) => Math.abs(p[0] - D) < 1e-9);
    if (e) return e[1];
    for (let i = 0; i < P.length - 1; i++) {
      const [d1, t1] = P[i], [d2, t2] = P[i + 1];
      if (d1 < D && D < d2) return t1 + ((L10(D) - L10(d1)) / (L10(d2) - L10(d1))) * (t2 - t1);
    }
    return NaN;
  }
  function classeLPC(f80, T2, Cu, Cc) {
    if (!ok(f80)) return { s: '?', n: 'passant à 80 µm inconnu' };
    if (f80 > 50) return { s: 'sol fin', n: 'plus de 50 % < 80 µm : sol fin, à classer sur l\'abaque de Casagrande (limites d\'Atterberg)' };
    const G = ok(T2) && 100 - T2 > (100 - f80) / 2;
    const L = G ? 'G' : 'S', nom = G ? 'grave' : 'sable';
    const why = `${nom} : ${ok(T2) ? `${(100 - T2).toFixed(1).replace('.', ',')} % > 2 mm sur ${(100 - f80).toFixed(1).replace('.', ',')} % > 80 µm` : 'tamisat à 2 mm inconnu'}`;
    const bien = ok(Cu) && ok(Cc) && Cu > (G ? 4 : 6) && Cc > 1 && Cc < 3;
    const b = `${L}${bien ? 'b' : 'm'}`;
    if (f80 < 5) return { s: b, n: `${nom} propre ${bien ? 'bien' : 'mal'} gradué${G ? 'e' : ''}`, why };
    if (f80 > 12) return { s: `${L}L ou ${L}A`, n: `${nom} ${G ? 'limoneuse ou argileuse' : 'limoneux ou argileux'} : trancher avec les limites d'Atterberg (ligne A)`, why };
    return { s: `${b}-${L}L ou ${b}-${L}A`, n: 'entre 5 et 12 % de fines : double symbole, le second fixé par les limites d\'Atterberg', why };
  }
  function tamisage(d) {
    const Sc = (d && d.scal) || {}, rows = ((d && d.tabs && d.tabs.tam) || []).map((r, i) => ({ i, D: +r.D, r: +r.r }));
    const m0 = +Sc.m0, mlav = +Sc.mlav, fond = +Sc.fond;
    const R = { m0, mlav, fond, err: '', ordre: true }, D2 = 2;
    const V = rows.filter((x) => ok(x.D) && x.D > 0 && ok(x.r));
    for (let i = 1; i < V.length; i++) if (V[i].D >= V[i - 1].D) R.ordre = false;
    V.sort((a, b) => b.D - a.D);
    if (!(m0 > 0)) { R.err = 'Masse sèche initiale m₀ manquante.'; return R; }
    if (!V.length) { R.err = 'Aucun tamis renseigné.'; return R; }
    let c = 0;
    R.rows = V.map((x) => { c += x.r; return { D: x.D, r: x.r, rc: c, prc: (c / m0) * 100, t: 100 - (c / m0) * 100 }; });
    R.somme = c + (ok(fond) ? fond : 0);
    R.fines = ok(mlav) ? m0 - mlav : NaN;
    R.perte = ok(mlav) ? mlav - R.somme : NaN;
    R.perteP = (R.perte / m0) * 100;
    R.neg = V.filter((x) => x.r < 0).length + (ok(fond) && fond < 0 ? 1 : 0);
    R.dup = V.some((x, i) => i && Math.abs(x.D - V[i - 1].D) < 1e-9);
    const P = R.rows.map((x) => [x.D, x.t]).reverse();
    R.P = P;
    // Dmax : plus petit tamis sans refus cumulé (au-dessus, plus aucun grain)
    let dmax = NaN;
    for (const x of R.rows) { if (x.rc <= 1e-9) dmax = x.D; else break; }
    R.Dmax = dmax;
    R.topRefus = R.rows[0].r > 0;
    R.mMin = ok(dmax) ? 200 * dmax : NaN;
    for (const [k, x] of [['D10', 10], ['D30', 30], ['D60', 60]]) { const q = dPour(P, x); R[k] = q ? q.D : NaN; R[k + 'q'] = q; }
    R.Cu = R.D60 / R.D10;
    R.Cc = (R.D30 * R.D30) / (R.D10 * R.D60);
    R.f80 = tPour(P, 0.08);
    const top = P[P.length - 1];
    R.T2 = D2 > top[0] && top[1] >= 100 - 1e-9 ? 100 : tPour(P, 2); // tous les grains < 2 mm si le plus gros tamis (< 2 mm) ne retient rien
    R.etal = ok(R.Cu) ? (R.Cu < 2 ? 'uniforme (serrée)' : 'étalée (variée)') : '';
    R.cl = classeLPC(R.f80, R.T2, R.Cu, R.Cc);
    return R;
  }
  // ---------------- simulation tamisage
  function erf(x) { const s = Math.sign(x); x = Math.abs(x); const t = 1 / (1 + 0.3275911 * x); const y = 1 - (((((1.061405429 * t - 1.453152027) * t) + 1.421413741) * t - 0.284496736) * t + 0.254829592) * t * Math.exp(-x * x); return s * y; }
  const PHI = (z) => 0.5 * (1 + erf(z / Math.SQRT2));
  function genTam(R) {
    const type = R.pick(['sable bien gradué', 'sable uniforme', 'grave sableuse', 'sable limoneux', 'grave propre']);
    const C = { // composantes [poids, médiane (mm), écart en ln]
      'sable bien gradué': [[R.r(0.02, 0.04), 0.03, 1], [R.r(0.6, 0.7), R.r(0.35, 0.6), R.r(1.1, 1.4)], [0.3, R.r(2.5, 5), 0.8]],
      'sable uniforme': [[R.r(0.01, 0.03), 0.03, 1], [1, R.r(0.2, 0.45), R.r(0.3, 0.45)]],
      'grave sableuse': [[R.r(0.02, 0.06), 0.03, 1], [R.r(0.3, 0.4), R.r(0.4, 0.8), 0.9], [0.6, R.r(4, 7), R.r(0.55, 0.7)]],
      'sable limoneux': [[R.r(0.14, 0.28), 0.025, 1.1], [1, R.r(0.15, 0.3), R.r(0.6, 0.9)]],
      'grave propre': [[R.r(0.01, 0.025), 0.03, 1], [R.r(0.12, 0.2), R.r(0.8, 1.5), 0.8], [1, R.r(4, 7), R.r(0.45, 0.6)]],
    }[type];
    const sw = C.reduce((s, c) => s + c[0], 0);
    const P = (D) => 100 * C.reduce((s, [w, m, sg]) => s + (w / sw) * PHI((Math.log(D) - Math.log(m)) / sg), 0);
    let top = SERIE.findIndex((D) => P(D) < 99.6);
    top = Math.max(0, top - 1);
    const sieves = SERIE.slice(top);
    const Dmax = sieves[0];
    const lossP = R.u() < 0.18 ? R.r(1.2, 2.6) : R.r(0.15, 0.85);
    return { type, sieves, Dmax, P: sieves.map((D) => (D === Dmax ? 100 : P(D))), m0: Math.round(200 * Dmax * R.r(1.1, 1.7) + 0.4), lossP, reste: R.r(0.03, 0.08) };
  }
  // masses partielles théoriques (refus de chaque tamis puis fond) après lavage, tamisage complet
  function massesTam(T) {
    const m = T.sieves.map((D, i) => (T.m0 * ((i ? T.P[i - 1] : 100) - T.P[i])) / 100);
    const f80 = (T.m0 * T.P[T.P.length - 1]) / 100;
    m.push(f80 * T.reste); // fines restées collées aux grains, retrouvées au fond
    return { m, lav: f80 * (1 - T.reste) };
  }
  // état après k séries de 5 min : une part q des grains n'a pas encore franchi chaque tamis
  function tamiserK(T, k) {
    const { m } = massesTam(T), q = Math.pow(0.32, k);
    const a = m.slice(), moves = [];
    for (let i = 1; i < a.length - 1; i++) { const e = q * 0.14 * a.slice(i + 1).reduce((s, v) => s + v, 0); a[i] += e; a[i + 1] -= e; moves.push(e); }
    return { a, maxMove: Math.max(...moves) };
  }
  // variation maximale (% de m0) d'un refus en 1 min de tamisage à la main après k séries
  function variation1min(T, k) { const x = tamiserK(T, k), y = tamiserK(T, k + 1); return Math.max(...x.a.map((v, i) => Math.abs(v - y.a[i]))) / T.m0 * 100 / 5 * 2.5; }
  function lectureTam(T, k, R) {
    const { a } = tamiserK(T, k);
    const loss = T.m0 * T.lossP / 100;
    const out = a.map((v) => (v > 0 ? r1(Math.max(0, v + R.n(0, 0.05))) : 0));
    out[out.length - 1] = r1(Math.max(0, out[out.length - 1] - loss * 0.7));
    for (let i = 0; i < out.length - 1 && loss > 0; i++) out[i] = r1(Math.max(0, out[i] - (loss * 0.3) / (out.length - 1)));
    return out;
  }
  // masse sèche après lavage et séchage (pesée à 0,1 g)
  const mLav = (T) => r1(T.m0 - massesTam(T).lav);
  return { mLav, wDe, regLog, ligneA, classeFin, etatIp, etatIc, NMIN, NMAX, atterberg, genAtt, nCoups, pesees, etatFil, SERIE, dPour, tPour, classeLPC, tamisage, genTam, massesTam, tamiserK, variation1min, lectureTam };
})();


// ---- essais/e2.calc.js
// Lot E2 — calculs et simulations (purs, sans DOM) : teneur en eau et masses volumiques (NF P 94-050, 94-053),
// pycnomètre (NF P 94-054), sédimentométrie (NF P 94-057), valeur au bleu (NF P 94-068), équivalent de sable.
const E2C = (function () {
  const ok = (v) => typeof v === 'number' && isFinite(v);
  const N = (v) => (v === '' || v === null || v === undefined ? NaN : +v);
  const r2 = (v) => Math.round(v * 100) / 100, r1 = (v) => Math.round(v * 10) / 10, r4 = (v) => Math.round(v * 1e4) / 1e4;
  const G = 9.81, L10 = Math.log10;
  // masse volumique de l'eau (g/cm³), formule de Thiesen (× 0,999972) ; viscosité (Pa·s), formule du cours (formulaire ch. 1, F16)
  const rhoW = (t) => 0.999972 * (1 - ((t + 288.9414) / (508929.2 * (t + 68.12963))) * (t - 3.9863) ** 2);
  const eta = (t) => 0.00179 / (1 + 0.03368 * t + 0.00022 * t * t);
  const last = (a) => a[a.length - 1];

  // ---------------- 1. teneur en eau, masse volumique (trousse coupante + paraffine)
  const CSTE = 0.1; // % de la masse sèche entre deux pesées (valeur usuelle de l'appli)
  function teneur(d) {
    const S = d.scal || {}, P = ((d.tabs && d.tabs.sec) || []).map((r) => ({ t: N(r.t), m3: N(r.m3) })).filter((r) => ok(r.m3));
    const D = N(S.D), H = N(S.H), mt = N(S.mt), mh = N(S.mh), rs = N(S.rhos);
    const R = { P, err: '' };
    R.V = Math.PI * D * D * H / 4000;
    R.m = mh - mt;
    R.m3 = P.length ? last(P).m3 : NaN;
    R.md = R.m3 - mt;
    R.dm = P.map((r, i) => (i ? ((P[i - 1].m3 - r.m3) / (r.m3 - mt)) * 100 : NaN));
    R.cst = P.length >= 2 && Math.abs(last(R.dm)) <= CSTE;
    R.w = ok(R.md) && R.md > 0 && mh >= R.m3 ? ((mh - R.m3) / R.md) * 100 : NaN;
    R.rho = R.m / R.V; R.rhod = R.md / R.V;
    R.g = G * R.rho; R.gd = G * R.rhod;
    const m1 = N(S.mp1), m2 = N(S.mp2), m3 = N(S.mp3), rp = N(S.rhop);
    R.Vp = m2 - m1 > 0 && rp > 0 ? (m2 - m3) / 1 - (m2 - m1) / rp : NaN;
    R.rhoP = R.Vp > 0 ? m1 / R.Vp : NaN;
    R.ecartP = ((R.rhoP - R.rho) / R.rho) * 100;
    R.rs = rs;
    R.e = rs / R.rhod - 1;
    R.Sr = (R.w / 100) * rs / R.e;
    if (!(R.V > 0)) R.err = 'Dimensions de la trousse (D, H) manquantes.';
    else if (!ok(R.w)) R.err = 'Il faut la tare, la masse humide et au moins une pesée après étuvage (m₃ entre tare et masse humide).';
    return R;
  }
  const TYPES_TE = [['limon argileux', 0], ['argile', 0], ['sable limoneux', 0], ['argile organique', 1], ['sol gypseux', 1]];
  function genTE(R) {
    const [type, sens] = R.pick(TYPES_TE);
    const rhos = sens ? (type === 'sol gypseux' ? R.r(2.42, 2.55) : R.r(2.45, 2.6)) : R.r(2.65, 2.74);
    const w = type === 'sable limoneux' ? R.r(8, 18) : R.r(16, 36) * (sens && type !== 'sol gypseux' ? 1.4 : 1);
    const Sr = R.r(0.62, 0.97);
    const e = Math.min(1.6, Math.max(0.35, (w / 100) * rhos / Sr));
    const rhod = rhos / (1 + e);
    return { type, sens, rhos, w, e, Sr: (w / 100) * rhos / e, rhod, rho: rhod * (1 + w / 100), D: 70, H: 25, mt: r2(R.r(88, 112)), xs: sens ? R.r(0.025, 0.05) : 0,
      mp1: r2(R.r(70, 120)), rhop: 0.9, cire: R.r(4, 9), th: r1(R.r(23, 29)) };
  }
  // pesée m3 après k séjours de 24 h à la température th (105 ou 50 °C)
  function peseeTE(T, k, th, R) {
    const V = Math.PI * T.D * T.D * T.H / 4000, md = T.rhod * V, mw = md * T.w / 100;
    const rem = th >= 100 ? Math.exp(-5.5 * k) : Math.exp(-2.1 * k);
    const perte = th >= 100 ? T.xs * (1 - Math.pow(0.35, k)) : 0; // matière organique ou eau du gypse perdue à 105 °C
    return r2(T.mt + md * (1 - perte) + mw * rem + R.n(0, 0.004));
  }

  // ---------------- 2. pycnomètre : rho_s = ms rho_w / (m1 + ms − m2)  (formulaire ch. 1, F15)
  const REPY = 0.02; // g/cm³, écart admissible entre deux déterminations (valeur usuelle de l'appli)
  function pycno(d) {
    const rows = ((d.tabs && d.tabs.p) || []).map((r) => {
      const ms = N(r.ms), m1 = N(r.m1), m2 = N(r.m2), t1 = N(r.t1), t2 = N(r.t2);
      const th = ok(t1) && ok(t2) ? (t1 + t2) / 2 : ok(t1) ? t1 : t2;
      const rw = ok(th) ? rhoW(th) : NaN, den = m1 + ms - m2;
      const rs = den > 0 && ms > 0 ? (ms * rw) / den : NaN;
      return { ms, m1, m2, t1, t2, th, rw, den, rs, dT: Math.abs(t1 - t2) };
    });
    const V = rows.filter((r) => ok(r.rs));
    const R = { rows, V, err: '' };
    R.rs = V.length ? V.reduce((s, r) => s + r.rs, 0) / V.length : NaN;
    R.gs = G * R.rs; R.Gs = R.rs / 1;
    R.ecart = V.length >= 2 ? Math.abs(V[0].rs - V[1].rs) : NaN;
    if (!V.length) R.err = 'Il faut au moins une détermination complète (ms, m1, m2, température).';
    return R;
  }
  const TYPES_PY = [['sable quartzeux', 2.64, 2.67], ['limon', 2.66, 2.72], ['argile kaolinique', 2.6, 2.68], ['latérite (oxydes de fer)', 2.78, 2.95], ['sol organique', 2.3, 2.52]];
  function genPy(R) {
    const [type, a, b] = R.pick(TYPES_PY);
    const big = R.u() < 0.18;
    return { type, rs: R.r(a, b), th: r1(R.r(24, 29)), drift: big ? R.r(0.8, 1.5) * (R.u() < 0.5 ? -1 : 1) : R.n(0, 0.15),
      P: [0, 1].map(() => ({ mp: r2(R.r(38, 55)), Vp: R.r(99.6, 100.4), ms: r2(R.r(25, 30)), a0: R.r(0.3, 0.6) })) };
  }
  const airPy = (p, k) => p.a0 * Math.pow(0.22, k);
  function mesPy(T, k, R) {
    return T.P.map((p) => {
      const t2 = r1(T.th + R.n(0, 0.08)), t1 = r1(T.th + T.drift + R.n(0, 0.08));
      return { ms: p.ms, m2: r2(p.mp + p.ms + (p.Vp - p.ms / T.rs - airPy(p, k)) * rhoW(t2) + R.n(0, 0.004)), t2, m1: r2(p.mp + p.Vp * rhoW(t1) + R.n(0, 0.004)), t1 };
    });
  }

  // ---------------- 3. sédimentométrie
  const TSED = [0.5, 1, 2, 5, 10, 20, 40, 80, 240, 1440];
  function sedRow(r, S) {
    const t = N(r.t), Rl = N(r.R), th = N(r.th), Ct = N(r.Ct);
    const Cm = N(S.Cm), Cd = N(S.Cd), V = N(S.V), m = N(S.m), rs = N(S.rhos), f80 = N(S.f80);
    const rw = rhoW(th), Rc = Rl + Ct + Cm + Cd;
    const Hr = N(S.H0) - 1000 * N(S.a) * (Rl + Cm - 1) - N(S.Hc);
    const et = eta(th);
    const D = Math.sqrt((18 * et * Hr / 100) / (G * (rs - rw) * 1000 * t * 60)) * 1000;
    const p = 100 * (V / m) * (rs / (rs - rw)) * rw * (Rc - 1);
    const v = Hr / 100 / (t * 60), Re = (rw * 1000 * v * D / 1000) / et;
    return { t, R: Rl, th, Ct, rw, Rc, Hr, eta: et, D, p, P: (p * f80) / 100, Re };
  }
  // interpolation en log D : P à D, liste triée par D croissant
  function pAt(L, D) {
    for (let i = 0; i < L.length - 1; i++) {
      const a = L[i], b = L[i + 1];
      if (a.D <= D && D <= b.D && b.D > a.D) return a.P + ((L10(D) - L10(a.D)) / (L10(b.D) - L10(a.D))) * (b.P - a.P);
    }
    return NaN;
  }
  function sedim(d) {
    const S = d.scal || {}, rows = ((d.tabs && d.tabs.L) || []).map((r) => sedRow(r, S));
    const V = rows.filter((r) => ok(r.D) && ok(r.P) && r.t > 0);
    const R = { rows, V, err: '', f80: N(S.f80), m: N(S.m), Vs: N(S.V) };
    const asc = V.slice().sort((a, b) => a.D - b.D);
    R.asc = asc;
    R.arg = asc.length >= 2 ? pAt(asc, 0.002) : NaN;
    R.mono = V.every((r, i) => !i || r.p <= V[i - 1].p + 0.5);
    if (V.length >= 2) {
      const [a, b] = [V[0], V[1]];
      R.ext = b.D < a.D ? a.P + ((L10(0.08) - L10(a.D)) / (L10(a.D) - L10(b.D))) * (a.P - b.P) : NaN;
    } else R.ext = NaN;
    R.Dmax = V.length ? Math.max(...V.map((r) => r.D)) : NaN;
    R.Dmin = V.length ? Math.min(...V.map((r) => r.D)) : NaN;
    R.Remax = V.length ? Math.max(...V.map((r) => r.Re)) : NaN;
    R.thMin = V.length ? Math.min(...V.map((r) => r.th)) : NaN; R.thMax = V.length ? Math.max(...V.map((r) => r.th)) : NaN;
    if (!V.length) R.err = 'Aucune lecture complète (t, R, θ, Ct) avec les constantes de l\'essai.';
    return R;
  }
  function erf(x) { const s = Math.sign(x); x = Math.abs(x); const t = 1 / (1 + 0.3275911 * x); return s * (1 - (((((1.061405429 * t - 1.453152027) * t) + 1.421413741) * t - 0.284496736) * t + 0.254829592) * t * Math.exp(-x * x)); }
  const PHI = (z) => 0.5 * (1 + erf(z / Math.SQRT2));
  function genSed(R) {
    const type = R.pick(['limon argileux', 'argile limoneuse', 'limon', 'argile']);
    const wc = { 'limon argileux': R.r(0.25, 0.4), 'argile limoneuse': R.r(0.45, 0.6), limon: R.r(0.1, 0.2), argile: R.r(0.6, 0.75) }[type];
    const C = [[wc, R.r(0.0007, 0.0015), R.r(0.9, 1.2)], [1 - wc, R.r(0.012, 0.03), R.r(0.7, 1)]];
    const raw = (D) => C.reduce((s, [w, m, sg]) => s + w * PHI((Math.log(D) - Math.log(m)) / sg), 0);
    const k = raw(0.08);
    return { type, C, k, f80: r1(R.r(type === 'limon' ? 45 : 60, 96)), rhos: r2(R.r(2.63, 2.74)), m: r2(R.r(79.6, 80.4)), Vs: 2000,
      th0: R.r(24, 27.5), dth: R.r(-0.6, 1.4), Cd: r4(-R.r(0.0005, 0.0009)), Cm: 0.0004, H0: 16.5, a: 0.3, Hc: 0.6 };
  }
  const fines = (T, D) => T.C.reduce((s, [w, m, sg]) => s + w * PHI((Math.log(D) - Math.log(m)) / sg), 0) / T.k;
  const ctOf = (th) => r4(rhoW(20) - rhoW(th));
  // lecture du densimètre au temps t (min) : point fixe R -> Hr -> D -> p -> R
  function lectSed(T, i, R) {
    const t = TSED[i], th = r1(T.th0 + T.dth * Math.log10(1 + t) / Math.log10(1441) + R.n(0, 0.05));
    const Ct = ctOf(th), S = { Cm: T.Cm, Cd: T.Cd, V: T.Vs, m: T.m, rhos: T.rhos, f80: T.f80, H0: T.H0, a: T.a, Hc: T.Hc };
    let Rl = 1.02;
    for (let k = 0; k < 30; k++) {
      const x = sedRow({ t, R: Rl, th, Ct }, S), pt = 100 * Math.min(1, fines(T, x.D));
      const rw = x.rw;
      Rl = 1 + (pt / 100) * (T.m / T.Vs) * ((T.rhos - rw) / (T.rhos * rw)) - Ct - T.Cm - T.Cd;
    }
    return { t, R: r4(Rl + R.n(0, 0.00008)), th, Ct };
  }

  // ---------------- 4. valeur au bleu (cours : g de bleu pour 100 g de sol, fraction 0/2 mm)
  function vbs(d) {
    const S = d.scal || {}, rows = ((d.tabs && d.tabs.inj) || []).map((r) => ({ V: N(r.V), mn: N(r.mn), res: N(r.res) })).filter((r) => ok(r.V) && ok(r.mn) && ok(r.res));
    const R = { rows, err: '' };
    const byV = new Map();
    rows.forEach((r) => { if (!byV.has(r.V)) byV.set(r.V, []); byV.get(r.V).push(r); });
    R.Vf = NaN; R.V1 = NaN;
    for (const [V, L] of [...byV.entries()].sort((a, b) => a[0] - b[0])) {
      if (!ok(R.V1) && L.some((r) => r.res === 1)) R.V1 = V;
      const pos = new Set(L.filter((r) => r.res === 1).map((r) => r.mn)), neg = L.some((r) => r.res === 0 && r.mn <= 5);
      if (!neg && [1, 2, 3, 4, 5].every((m) => pos.has(m))) { R.Vf = V; break; }
    }
    const Vs = [...byV.keys()].sort((a, b) => a - b), i = Vs.indexOf(R.Vf);
    R.dose = i > 0 ? R.Vf - Vs[i - 1] : NaN;
    R.m1 = N(S.m1); R.w = N(S.w); R.C = N(S.C); R.conc = N(S.conc);
    R.m0 = R.m1 / (1 + R.w / 100);
    R.B = (R.Vf * R.conc) / 1000;
    R.vbf = (100 * R.B) / R.m0;
    R.VBS = (R.vbf * R.C) / 100;
    R.cl = ok(R.VBS) ? classeVBS(R.VBS) : null;
    if (!rows.length) R.err = 'Aucune injection notée.';
    else if (!ok(R.Vf)) R.err = 'Point de virage non confirmé : il faut, pour un même volume V, une auréole aux minutes 1, 2, 3, 4 et 5 sans résultat négatif.';
    return R;
  }
  const CL_VBS = [[0.2, 'sableux', 'sol sableux, insensible à l\'eau'], [2.5, 'limoneux', 'sol limoneux, peu plastique et sensible à l\'eau'], [6, 'limono-argileux', 'sol limono-argileux, de plasticité moyenne'], [8, 'argileux', 'sol argileux'], [Infinity, 'très argileux', 'sol très argileux']];
  function classeVBS(v) { const c = CL_VBS.find((x) => v <= x[0]); return { s: c[1], n: c[2] }; }
  function genVBS(R) {
    const k = R.i(0, 4), lo = [0.04, 0.25, 2.7, 6.2, 8.3][k], hi = [0.19, 2.4, 5.8, 7.8, 11][k];
    const VBS = R.r(lo, hi), C = k ? R.r(0.62, 0.97) : R.r(0.85, 1);
    return { k, VBS, C: r1(C * 100), vbf: VBS / C, w: r1(R.r(4, 22)), aspect: ['sable propre, grains bien visibles', 'sable limoneux un peu collant', 'limon argileux plastique', 'argile grasse', 'argile très grasse, collante'][k] };
  }
  // une prise de masse humide m1 ; capacité d'adsorption (cm³ de solution à 10 g/L)
  const capVBS = (T, m1) => (m1 / (1 + T.w / 100)) * T.vbf;
  const posVBS = (cap, V, mn) => V > cap - Math.min(0.1 * cap, 8) * Math.exp(-mn / 1.5);

  // ---------------- 5. équivalent de sable (cours : ES = 100 h2/h1, h1 total, h2 sable ; formulaire ch. 1, F19)
  function equiv(d) {
    const rows = ((d.tabs && d.tabs.ep) || []).map((r) => {
      const h1 = N(r.h1), h2v = N(r.h2v), h2 = N(r.h2);
      return { h1, h2v, h2, ES: h1 > 0 ? (100 * h2) / h1 : NaN, ESV: h1 > 0 ? (100 * h2v) / h1 : NaN };
    });
    const V = rows.filter((r) => ok(r.ES));
    const R = { rows, V, err: '', t: N((d.scal || {}).t) };
    const mean = (k) => { const a = rows.filter((r) => ok(r[k])); return a.length ? a.reduce((s, r) => s + r[k], 0) / a.length : NaN; };
    R.ES = mean('ES'); R.ESV = mean('ESV');
    R.ecart = V.length >= 2 ? Math.abs(V[0].ES - V[1].ES) : NaN;
    R.cl = ok(R.ES) ? classeES(R.ES) : null;
    if (!V.length) R.err = 'Il faut au moins une éprouvette avec h1 et h2.';
    return R;
  }
  function classeES(v) { return v < 20 ? { s: 'très argileux', n: 'proche de l\'argile pure (ES = 0)' } : v < 40 ? { s: 'plastique', n: 'sol plastique (repère du cours : ES = 20)' } : v < 70 ? { s: 'non plastique', n: 'sol non plastique, encore un peu de fines (repère du cours : ES = 40)' } : { s: 'propre', n: 'sable propre (repère du cours : ES = 100 pour un sable pur)' }; }
  function genES(R) {
    const ES = R.r(30, 92), hs = R.r(8.6, 11), big = R.u() < 0.15;
    return { ES, w: r1(R.r(2, 8)), E: [0, 1].map((j) => { const e = j ? ES + (big ? R.r(4.5, 7) * (R.u() < 0.5 ? -1 : 1) : R.n(0, 1)) : ES, h2 = hs + R.n(0, 0.15); return { h2, h1: (100 * h2) / e, dv: R.r(0.2, 0.6) }; }) };
  }
  const lectES = (T, t, R) => T.E.map((e) => { const h1 = e.h1 * (1 + 0.5 * Math.exp(-t / 5)); return { h1: r1(h1 + R.n(0, 0.04)), h2v: r1(e.h2 + e.dv + R.n(0, 0.04)), h2: r1(e.h2 + R.n(0, 0.03)) }; });

  return { rhoW, eta, G, CSTE, teneur, genTE, peseeTE, REPY, pycno, genPy, airPy, mesPy, TSED, sedRow, sedim, pAt, genSed, fines, ctOf, lectSed, vbs, classeVBS, genVBS, capVBS, posVBS, equiv, classeES, genES, lectES };
})();


// ---- essais/e3.calc.js
// Lot E3 — calculs et simulations (purs, sans DOM) : Proctor (NF P 94-093), CBR / IPI (NF P 94-078),
// masse volumique en place (cône à sable, densitomètre à membrane, NF P 94-061), perméamètres (charge constante / variable),
// essai de pompage en nappe libre (formule de Dupuit). Données : d = { scal: {…}, tabs: { id: [ {…} ] } }.
const E3C = (function () {
  const ok = (v) => typeof v === 'number' && isFinite(v);
  const num = (v) => (v === '' || v === null || v === undefined ? NaN : +v);
  const r0 = (v) => Math.round(v), r1 = (v) => Math.round(v * 10) / 10, r2 = (v) => Math.round(v * 100) / 100, r3 = (v) => Math.round(v * 1000) / 1000;
  const G = 9.81; // m/s² : γ = ρ g ; γw = 9,81 kN/m³ dans ces essais (cohérent avec g, comme l'exemple chiffré du cours)
  const mean = (a) => a.reduce((s, v) => s + v, 0) / a.length;
  const wDe = (m1, m2, m3) => (ok(m1) && ok(m2) && ok(m3) && m3 > m1 && m2 >= m3 ? ((m2 - m3) / (m3 - m1)) * 100 : NaN);
  // interpolation linéaire y(x) sur des points triés par x
  function lin(P, x) {
    for (let i = 0; i < P.length - 1; i++) { const [a, fa] = P[i], [b, fb] = P[i + 1]; if (x >= a && x <= b && b > a) return fa + ((x - a) / (b - a)) * (fb - fa); }
    return NaN;
  }

  // ================================================================ PROCTOR
  // énergies du cours (diapo p. 40, poly p. 20) : [dame kg, chute cm, coups par couche, couches, E kJ/dm³]
  const ENERG = { 'normal-proctor': [2.49, 30.5, 25, 3, 0.59], 'normal-cbr': [2.49, 30.5, 55, 3, 0.53], 'modifie-proctor': [4.54, 45.7, 25, 5, 2.71], 'modifie-cbr': [4.54, 45.7, 55, 5, 2.41] };
  const VMOULE = { proctor: 948, cbr: 2296 };
  const energie = (M, h, Nc, Nl, V) => (M * G * (h / 100) * Nc * Nl) / (V / 1000) / 1000; // kJ/dm³
  const gdSat = (w, gs, Sr = 1) => gs / (1 + (w / 100) * gs / (Sr * G)); // courbe de saturation (cours, G7-G8)
  const srDe = (w, gd, gs) => ((w / 100) * (gs / G)) / (gs / gd - 1); // Sr = w Gs / e
  // parabole par trois points -> sommet
  function sommet3(p) {
    const [[x1, y1], [x2, y2], [x3, y3]] = p;
    const den = (x1 - x2) * (x1 - x3) * (x2 - x3);
    const a = (x3 * (y2 - y1) + x2 * (y1 - y3) + x1 * (y3 - y2)) / den;
    const b = (x3 * x3 * (y1 - y2) + x2 * x2 * (y3 - y1) + x1 * x1 * (y2 - y3)) / den;
    const c = y1 - a * x1 * x1 - b * x1;
    return { a, b, c, x: -b / (2 * a), y: c - (b * b) / (4 * a) };
  }
  function proctor(d) {
    const S = (d && d.scal) || {}, rows = ((d && d.tabs && d.tabs.pts) || []);
    const Mm = num(S.Mm), V = num(S.V), gs = num(S.gs);
    const R = { err: '', Mm, V, gs, dessus: [], dw: [] };
    R.pts = rows.map((r, i) => {
      const w = wDe(num(r.m1), num(r.m2), num(r.m3)), rho = (num(r.Mt) - Mm) / V, g = G * rho, gd = g / (1 + w / 100);
      return { i, w, rho, g, gd, Sr: ok(gs) ? srDe(w, gd, gs) : NaN, gsat: ok(gs) ? gdSat(w, gs) : NaN };
    }).filter((p) => ok(p.w) && ok(p.gd) && p.gd > 0);
    R.E = energie(num(S.M), num(S.H), num(S.Nc), num(S.Nl), V);
    const key = `${num(S.M) > 3.5 ? 'modifie' : 'normal'}-${V > 1500 ? 'cbr' : 'proctor'}`;
    R.ekey = key; R.Etab = ENERG[key][4];
    if (!(V > 0) || !ok(Mm)) { R.err = 'Volume du moule ou masse du moule vide manquant.'; return R; }
    if (R.pts.length < 3) { R.err = 'Il faut au moins trois points (w, γd) complets.'; return R; }
    const P = R.pts.slice().sort((a, b) => a.w - b.w);
    R.sorted = P;
    let im = 0; P.forEach((p, i) => { if (p.gd > P[im].gd) im = i; });
    R.im = im;
    R.encadre = im > 0 && im < P.length - 1;
    if (R.encadre) {
      const s = sommet3([P[im - 1], P[im], P[im + 1]].map((p) => [p.w, p.gd]));
      R.par = s; R.wopt = s.x; R.gdmax = s.y;
      R.sec = P.filter((p) => p.w < R.wopt).length; R.hum = P.filter((p) => p.w > R.wopt).length;
      if (ok(gs)) { R.Sropt = srDe(R.wopt, R.gdmax, gs); R.gsatOpt = gdSat(R.wopt, gs); R.eopt = gs / R.gdmax - 1; }
    } else { R.wopt = NaN; R.gdmax = NaN; R.sec = im === 0 ? 0 : P.length; R.hum = im === 0 ? P.length : 0; }
    R.dw = P.slice(1).map((p, i) => p.w - P[i].w);
    R.dessus = ok(gs) ? R.pts.filter((p) => p.gd > p.gsat) : [];
    return R;
  }
  // ---------------- simulation Proctor
  const PSOLS = {
    'sable argileux': { w: [10.5, 13.5], D: 5, a: [0.0016, 0.0024] },
    'limon peu plastique': { w: [14, 17.5], D: 2, a: [0.0022, 0.0032] },
    'argile peu plastique': { w: [17, 21], D: 2, a: [0.0028, 0.004] },
    'grave limoneuse': { w: [8, 10.5], D: 20, a: [0.0012, 0.0018] },
  };
  function genProctor(R) {
    const type = R.pick(Object.keys(PSOLS)), P = PSOLS[type];
    const en = R.pick(['normal', 'modifie']);
    const moule = P.D > 5 ? 'cbr' : 'proctor';
    const gs = r1(R.r(26.2, 27.4));
    let wopt = R.r(P.w[0], P.w[1]); if (en === 'modifie') wopt -= R.r(2, 3.2);
    const Sropt = R.r(0.8, 0.9);
    const gdmax = gdSat(wopt, gs, Sropt);
    const [M, H, Nc, Nl] = ENERG[`${en}-${moule}`];
    return { type, en, moule, Dmax: P.D, gs, wopt, Sropt, gdmax, a: R.r(P.a[0], P.a[1]) * (en === 'modifie' ? 1.25 : 1), M, H, Nc, Nl, V: VMOULE[moule],
      Mm: r0(moule === 'cbr' ? R.r(6500, 7400) : R.r(3400, 3900)), w0: wopt - R.r(4.3, 5), ms: moule === 'cbr' ? 5500 : 2500 };
  }
  // γd « vrai » à la teneur en eau w (cloche, versant humide plus raide, jamais au-delà de Sr = 0,96)
  function gdVrai(T, w) {
    const x = w - T.wopt, a = x < 0 ? T.a : 1.7 * T.a;
    return Math.min(T.gdmax * (1 - a * x * x), gdSat(w, T.gs, 0.96));
  }
  // lecture d'un point : masse moule + sol compacté arasé, et prélèvement de teneur en eau (tare, humide, sec)
  function pointProctor(T, w, R) {
    const wm = w + R.n(0, 0.08), gd = gdVrai(T, w) * (1 + R.n(0, 0.0015));
    const Mt = r0(T.Mm + (gd * (1 + w / 100) / G) * T.V);
    const m1 = r2(R.r(30, 45)), ms = R.r(80, 130);
    return { Mt, m1, m2: r2(m1 + ms * (1 + wm / 100)), m3: r2(m1 + ms) };
  }

  // ================================================================ CBR / IPI
  const F25 = 13.35, F50 = 19.95; // forces de référence du cours (poly p. 21), en kN
  const PROF = [0, 0.625, 1.25, 2, 2.5, 5, 7.5, 10]; // enfoncements lus (mm)
  function cbr(d) {
    const S = (d && d.scal) || {};
    const R = { err: '' };
    const Mm = num(S.Mm), Mt = num(S.Mt), V = num(S.V), w = num(S.w);
    R.gd = (G * (Mt - Mm) / V) / (1 + w / 100);
    R.gdOPM = num(S.gdOPM); R.taux = (R.gd / R.gdOPM) * 100;
    // gonflement
    const gon = ((d.tabs && d.tabs.gon) || []).map((r) => ({ j: num(r.j), L: num(r.L) })).filter((r) => ok(r.j) && ok(r.L)).sort((a, b) => a.j - b.j);
    R.gon = gon; R.H0 = num(S.H0); R.L0 = num(S.L0);
    if (gon.length && ok(R.L0) && R.H0 > 0) {
      const last = gon[gon.length - 1];
      R.dH = last.L - R.L0; R.G = (R.dH / R.H0) * 100; R.jours = last.j;
      R.dLast = gon.length > 1 ? last.L - gon[gon.length - 2].L : last.L - R.L0;
    } else { R.G = NaN; }
    // poinçonnement : courbe effort-enfoncement
    let P = ((d.tabs && d.tabs.poin) || []).map((r) => [num(r.d), num(r.F)]).filter((p) => ok(p[0]) && ok(p[1])).sort((a, b) => a[0] - b[0]);
    if (P.length && P[0][0] > 0) P = [[0, 0]].concat(P);
    R.P = P;
    if (P.length < 4 || P[P.length - 1][0] < 5) { R.err = 'Il faut les lectures de force jusqu\'à 5 mm au moins (idéalement 10 mm).'; return R; }
    // pente maximale (partie la plus raide de la courbe, jusqu'à 5 mm) : tangente et nouvelle origine
    let smax = -Infinity, iS = 0;
    for (let i = 0; i < P.length - 1 && P[i + 1][0] <= 5 + 1e-9; i++) { const s = (P[i + 1][1] - P[i][1]) / (P[i + 1][0] - P[i][0]); if (s > smax) { smax = s; iS = i; } }
    R.smax = smax; R.iS = iS;
    const x0 = P[iS][0] - P[iS][1] / smax;
    R.concave = iS > 0 && x0 > 0.02;
    R.x0 = R.concave ? x0 : 0;
    R.F25b = lin(P, 2.5); R.F50b = lin(P, 5); // lectures brutes
    R.F25 = lin(P, 2.5 + R.x0); R.F50 = lin(P, 5 + R.x0);
    R.I25 = (100 * R.F25) / F25; R.I50 = (100 * R.F50) / F50;
    R.I = Math.max(R.I25, R.I50); R.gov = R.I50 > R.I25 ? 5 : 2.5;
    R.mono = P.every((p, i) => !i || p[1] >= P[i - 1][1] - 1e-9);
    const Fi25 = num(S.Fi25), Fi50 = num(S.Fi50);
    R.IPI = ok(Fi25) && ok(Fi50) ? Math.max((100 * Fi25) / F25, (100 * Fi50) / F50) : NaN;
    R.IPI25 = (100 * Fi25) / F25; R.IPI50 = (100 * Fi50) / F50;
    return R;
  }
  const CSOLS = {
    'grave sablo-limoneuse': { cbr: [35, 70], g: [0, 0.15], gd: [20.5, 21.8], w: [6.5, 8.5] },
    'sable argileux': { cbr: [12, 30], g: [0.1, 0.6], gd: [19, 20.3], w: [9, 11.5] },
    'limon peu plastique': { cbr: [5, 12], g: [0.3, 1.2], gd: [17.8, 18.8], w: [12, 15] },
    'argile peu plastique': { cbr: [2, 6], g: [1, 3.2], gd: [16.8, 17.8], w: [15, 18.5] },
  };
  function genCbr(R) {
    const type = R.pick(Object.keys(CSOLS)), C = CSOLS[type];
    const target = R.r(C.cbr[0], C.cbr[1]);
    const xc = R.r(2.2, 6.5), f = (x) => 1 - Math.exp(-x / xc);
    const Iu = Math.max((100 * f(2.5)) / F25, (100 * f(5)) / F50);
    const gdOPM = r2(R.r(C.gd[0], C.gd[1])), wopt = r1(R.r(C.w[0], C.w[1]));
    return { type, cbr: target, Fu: target / Iu, xc, d0: R.u() < 0.55 ? R.r(0.35, 0.8) : 0, G: R.r(C.g[0], C.g[1]), tau: R.r(0.7, 1.4), ipi: target * R.r(1.3, 2.4), ipiXc: R.r(2.5, 5),
      gdOPM, wopt, w: r1(wopt + R.r(-0.4, 0.4)), gd: gdOPM * R.r(0.965, 1.0), Mm: r0(R.r(6500, 7400)), V: 2296, H0: 127, L0: r2(R.r(1, 3)) };
  }
  // force (kN) lue à l'enfoncement x (mm) : mise en place du piston (concavité initiale) puis courbe de poinçonnement
  function forceCbr(T, x, R) {
    if (x <= 0) return 0;
    const xe = T.d0 > 0 ? x - T.d0 * (1 - Math.exp(-x / T.d0)) : x;
    return r3(Math.max(0, T.Fu * (1 - Math.exp(-xe / T.xc)) * (1 + R.n(0, 0.004)) + R.n(0, 0.004)));
  }
  const gonfle = (T, j) => T.G * (1 - Math.exp(-j / T.tau)) / 100 * T.H0; // mm
  function ipiForces(T, R) {
    const f = (x) => 1 - Math.exp(-x / T.ipiXc), Iu = Math.max((100 * f(2.5)) / F25, (100 * f(5)) / F50), Fu = T.ipi / Iu;
    return [r3(Fu * f(2.5) * (1 + R.n(0, 0.005))), r3(Fu * f(5) * (1 + R.n(0, 0.005)))];
  }

  // ================================================================ MASSE VOLUMIQUE EN PLACE
  function densite(d) {
    const S = (d && d.scal) || {}, R = { err: '' };
    const cal = ((d.tabs && d.tabs.cal) || []).map((r) => ({ Mv: num(r.Mv), Mp: num(r.Mp) })).filter((r) => ok(r.Mv) && ok(r.Mp) && r.Mp > r.Mv);
    R.Vc = num(S.Vc);
    R.rhoSi = cal.map((r) => (r.Mp - r.Mv) / R.Vc);
    R.rhoS = R.rhoSi.length ? mean(R.rhoSi) : NaN;
    R.ecartCal = R.rhoSi.length > 1 ? (Math.max(...R.rhoSi) - Math.min(...R.rhoSi)) / R.rhoS * 100 : NaN;
    R.Mcone = num(S.Mca) - num(S.Mcp);
    R.Msab = num(S.Mav) - num(S.Map) - R.Mcone;
    R.Vcone = R.Msab / R.rhoS;
    const V1 = num(S.V1), V2 = num(S.V2);
    R.memb = ok(V1) && ok(V2) && !ok(R.Vcone);
    R.V = R.memb ? V2 - V1 : R.Vcone;
    R.Mh = num(S.Mh);
    R.w = wDe(num(S.m1), num(S.m2), num(S.m3));
    R.rho = R.Mh / R.V; R.g = G * R.rho; R.gd = R.g / (1 + R.w / 100);
    R.gdOPM = num(S.gdOPM); R.wopt = num(S.wopt); R.perte = num(S.perte);
    R.taux = (R.gd / R.gdOPM) * 100;
    R.specA = R.taux >= 95; R.specB = R.specA && Math.abs(R.w - R.wopt) <= 2;
    if (!ok(R.V) || R.V <= 0) R.err = 'Volume du trou non calculable : il faut l\'étalonnage du sable et les pesées du flacon (ou les lectures V₁, V₂ du densitomètre à membrane).';
    else if (!ok(R.gd)) R.err = 'Masse de sol extrait ou teneur en eau manquante.';
    return R;
  }
  function genDensite(R) {
    const sols = [['sable argileux (couche de forme)', 19.6, 10.2], ['grave latéritique (couche de base)', 21.0, 8.4], ['limon sableux (remblai)', 18.4, 13.0]];
    const [type, g0, w0] = R.pick(sols);
    const gdOPM = r2(g0 + R.r(-0.5, 0.5)), wopt = r1(w0 + R.r(-1, 1));
    const rhoS = R.r(1.38, 1.58), Vt = R.r(1900, 2900);
    const gd = gdOPM * R.r(0.91, 1.01), w = wopt + R.r(-3, 2.6);
    return { type, gdOPM, wopt, rhoS, Vt, gd, w, Vc: 948, Mcone: R.r(1050, 1500), Mbid: r0(R.r(6800, 7600)), vib: R.u() < 0.2, perte: R.u() < 0.2 };
  }

  // ================================================================ PERMÉAMÈTRES
  // viscosité de l'eau (poise) — table du manuel de laboratoire de l'UTA (Soil Mechanics Lab Manual, ch. 8)
  const VISC = [[18, 0.01056], [20, 0.01005], [22, 0.00958], [25, 0.00894], [28, 0.00836], [30, 0.00801]];
  const etaRatio = (T) => (T >= 18 && T <= 30 ? lin(VISC, T) / 0.01005 : NaN);
  // tableau à 5 lignes du cours (diapo p. 20 ; poly p. 29), k en m/s
  const KCL = [[1e-3, 'graviers moyens à gros', 'très élevé'], [1e-5, 'petits graviers, sable', 'assez élevé'], [1e-7, 'sable très fin, sable limoneux, loess', 'faible'], [1e-9, 'limon compact, argile silteuse', 'très faible'], [0, 'argile franche', 'pratiquement imperméable']];
  // gradient maximal recommandé selon k (ASTM D5084, § 9.5.1), k en m/s
  const iMaxRec = (k) => (k >= 1e-6 ? 2 : k >= 1e-7 ? 5 : k >= 1e-8 ? 10 : k >= 1e-9 ? 20 : 30);
  const kClasse = (k) => { const i = KCL.findIndex((c) => k >= c[0]); return i < 0 ? 4 : i; };
  function permea(d) {
    const S = (d && d.scal) || {}, R = { err: '' };
    R.mode = num(S.mode) === 2 ? 2 : 1;
    R.L = num(S.L); R.D = num(S.D); R.a = num(S.a); R.T = num(S.T); R.nat = num(S.nat);
    R.S = (Math.PI * R.D * R.D) / 4;
    if (R.mode === 1) {
      R.rows = ((d.tabs && d.tabs.cst) || []).map((r) => ({ h: num(r.h), V: num(r.V), t: num(r.t) })).filter((r) => r.h > 0 && r.V > 0 && r.t > 0)
        .map((r) => Object.assign(r, { Q: r.V / r.t, i: r.h / R.L, k: (r.V * R.L) / (R.S * r.h * r.t) }));
      if (!R.rows.length) { R.err = 'Aucune mesure complète (h, V, t).'; return R; }
      const lastN = R.rows.slice(-3);
      R.used = lastN;
      R.kcm = mean(lastN.map((r) => r.k));
      R.disp = lastN.length > 1 ? (Math.max(...lastN.map((r) => r.k)) - Math.min(...lastN.map((r) => r.k))) / R.kcm * 100 : NaN;
      R.imax = Math.max(...R.rows.map((r) => r.i));
      // linéarité v = k i : dernière mesure à chaque charge
      const byH = {}; R.rows.forEach((r) => { byH[r.h] = r; });
      R.heads = Object.values(byH);
      R.lin = R.heads.length > 1 ? (Math.max(...R.heads.map((r) => r.k)) - Math.min(...R.heads.map((r) => r.k))) / mean(R.heads.map((r) => r.k)) * 100 : NaN;
      const r = lastN[lastN.length - 1]; R.ex = r;
    } else {
      R.rows = ((d.tabs && d.tabs.var) || []).map((r) => ({ t: num(r.t), h: num(r.h) })).filter((r) => ok(r.t) && r.h > 0).sort((x, y) => x.t - y.t);
      if (R.rows.length < 2) { R.err = 'Il faut au moins deux lectures (t, h).'; return R; }
      const f = (A, B) => ((R.a * R.L) / (R.S * (B.t - A.t))) * Math.log(A.h / B.h);
      R.int = R.rows.slice(1).map((B, i) => f(R.rows[i], B));
      const A = R.rows[0], B = R.rows[R.rows.length - 1];
      R.h1 = A.h; R.h2 = B.h; R.dt = B.t - A.t;
      R.kcm = f(A, B);
      R.disp = R.int.length > 1 ? (Math.max(...R.int) - Math.min(...R.int)) / R.kcm * 100 : NaN;
      R.imax = R.h1 / R.L;
      const L4 = R.int.slice(-4); R.mInt = mean(L4); R.dev = Math.max(...L4.map((k) => Math.abs(k / R.mInt - 1))) * 100; R.nInt = L4.length;
    }
    R.k = R.kcm / 100; // m/s
    R.ratio = etaRatio(R.T); R.k20 = R.k * R.ratio;
    R.cl = kClasse(ok(R.k20) ? R.k20 : R.k);
    R.modeOk = R.mode === (R.kcm > 1e-3 ? 1 : 2);
    R.iRec = R.mode === 2 ? iMaxRec(R.k) : 0.5;
    return R;
  }
  const PSOL = [ // [nom, n° de ligne du tableau du cours, log10 k mini, maxi]
    ['sable graveleux propre', 2, -4.6, -3.4], ['sable moyen', 2, -4.9, -4.1], ['sable fin limoneux', 3, -6.6, -5.4], ['limon argileux compacté', 4, -8.4, -7.3]];
  function genPermea(R) {
    const [type, nat, lo, hi] = R.pick(PSOL);
    const k20 = Math.pow(10, R.r(lo, hi)), T = r1(R.r(23, 29.5));
    const kT = k20 / etaRatio(T), kcm = kT * 100, mode = kcm > 1e-3 ? 1 : 2;
    const L = r1(R.r(10, 12)), D = 10, S = (Math.PI * D * D) / 4, a = r2(R.r(0.5, 1.0));
    const h = r1(R.r(3.5, 5.5));
    const tau = (a * L) / (S * kcm); // s, constante de temps de la charge variable
    return { type, nat, k20, T, kT, kcm, mode, L, D, a, h, tau, h1: r1(Math.min(140, iMaxRec(kT) * L * R.r(0.75, 0.95))), dt: Math.max(10, Math.round(tau * R.r(0.09, 0.13) / 10) * 10) };
  }
  // mesure à charge constante n° n (régime transitoire au début : air résiduel)
  function mesCst(T, n, h, R) {
    const kapp = T.kcm * (1 - 0.16 * Math.exp(-n / 1.1)) * (1 + R.n(0, 0.006));
    const Q = (kapp * h * ((Math.PI * T.D * T.D) / 4)) / T.L;
    const t = Q > 2 ? 60 : Q > 0.4 ? 120 : 300;
    return { h, V: r0(Q * t * 10) / 10, t };
  }
  // lecture n° n à charge variable (h au temps t)
  function lecVar(T, n, R) {
    if (n === 0) return { t: 0, h: T.h1 };
    let tt = n * T.dt, lnr = 0;
    for (let j = 1; j <= n; j++) lnr += (T.dt / T.tau) * (1 - 0.1 * Math.exp(-(j - 1) / 0.9)); // début : saturation incomplète
    return { t: tt, h: r1(T.h1 * Math.exp(-lnr) + R.n(0, 0.04)) };
  }

  // ================================================================ POMPAGE (DUPUIT)
  function dupuit(d) {
    const S = (d && d.scal) || {}, R = { err: '' };
    R.H = num(S.H); R.r0 = num(S.r0); R.r1 = num(S.r1); R.r2 = num(S.r2);
    R.rows = ((d.tabs && d.tabs.rab) || []).map((r) => ({ t: num(r.t), Q: num(r.Q), s0: num(r.s0), s1: num(r.s1), s2: num(r.s2) })).filter((r) => ok(r.t) && ok(r.s1) && ok(r.s2)).sort((a, b) => a.t - b.t);
    if (!R.rows.length) { R.err = 'Aucune lecture de rabattement.'; return R; }
    const Qs = R.rows.map((r) => r.Q).filter(ok);
    R.Q = Qs.length ? mean(Qs) / 1000 : NaN; // m³/s
    R.Qdisp = Qs.length > 1 ? (Math.max(...Qs) - Math.min(...Qs)) / mean(Qs) * 100 : NaN;
    const L = R.rows[R.rows.length - 1]; R.last = L;
    R.h1 = R.H - L.s1; R.h2 = R.H - L.s2; R.h0 = R.H - L.s0;
    R.k = (R.Q * Math.log(R.r2 / R.r1)) / (Math.PI * (R.h2 * R.h2 - R.h1 * R.h1));
    R.Rp = R.r2 * Math.exp(((R.H * R.H - R.h2 * R.h2) * Math.log(R.r2 / R.r1)) / (R.h2 * R.h2 - R.h1 * R.h1));
    R.Rs = 3000 * L.s0 * Math.sqrt(R.k);
    R.kw = (R.Q * Math.log(R.r1 / R.r0)) / (Math.PI * (R.h1 * R.h1 - R.h0 * R.h0));
    // stabilisation : variation sur la dernière heure de lecture
    const ref = R.rows.filter((r) => r.t <= L.t - 60).pop();
    R.dt = ref ? L.t - ref.t : NaN;
    R.ds = ref ? Math.max(Math.abs(L.s1 - ref.s1), Math.abs(L.s2 - ref.s2), ok(L.s0) && ok(ref.s0) ? Math.abs(L.s0 - ref.s0) : 0) : NaN;
    R.stable = ok(R.ds) && R.ds <= 0.01;
    if (!(R.h2 > R.h1)) R.err = 'Il faut s₁ > s₂ (le piézomètre le plus proche est le plus rabattu).';
    else if (!ok(R.k)) R.err = 'Données incomplètes (H, r₁, r₂, Q).';
    return R;
  }
  const TLEC = [1, 2, 5, 10, 15, 20, 30, 45, 60, 90, 120, 150, 180, 240, 300, 360, 420, 480, 540, 600, 660, 720, 840, 960, 1080, 1200];
  function genDupuit(R) {
    const H = r1(R.r(10, 18)), k = Math.pow(10, R.r(-4.6, -3.3)), r0w = r2(R.r(0.1, 0.2));
    const s0 = H * R.r(0.12, 0.22), h0 = H - s0, Rr = 3000 * s0 * Math.sqrt(k);
    const Q = (Math.PI * k * (H * H - h0 * h0)) / Math.log(Rr / r0w);
    const r2p = r1(Math.min(40, R.r(0.35, 0.6) * Rr)), r1p = r1(Math.max(2, r2p * R.r(0.2, 0.4)));
    const hx = (x) => Math.sqrt(h0 * h0 + (H * H - h0 * h0) * Math.log(x / r0w) / Math.log(Rr / r0w));
    return { H, k, r0: r0w, s0, h0, R: Rr, Q, r1: r1p, r2: r2p, s1: H - hx(r1p), s2: H - hx(r2p), perte: R.r(0.08, 0.25), tau: R.r(8, 22) };
  }
  // lecture au temps t (min) : débit (L/s) et rabattements (m) dans le puits et les deux piézomètres
  function lecDupuit(T, t, R) {
    const s = (sInf, x) => sInf * (1 - Math.exp(-t / (T.tau * (1 + 0.12 * x))));
    return { t, Q: r2(T.Q * 1000 * (1 + R.n(0, 0.01))), s0: r2(s(T.s0 * (1 + T.perte), 0) + R.n(0, 0.003)), s1: r3(s(T.s1, T.r1) + R.n(0, 0.002)), s2: r3(s(T.s2, T.r2) + R.n(0, 0.002)) };
  }

  return { G, wDe, lin, ENERG, VMOULE, energie, gdSat, srDe, sommet3, proctor, PSOLS, genProctor, gdVrai, pointProctor,
    F25, F50, PROF, cbr, CSOLS, genCbr, forceCbr, gonfle, ipiForces, densite, genDensite,
    VISC, etaRatio, KCL, kClasse, iMaxRec, permea, PSOL, genPermea, mesCst, lecVar, dupuit, TLEC, genDupuit, lecDupuit };
})();


// ---- essais/e4.calc.js
// Lot E4 — calculs et simulations (purs, sans DOM) : boîte de Casagrande (NF P 94-071-1), triaxial UU/CU/CD
// (NF P 94-070 / 94-074), compression simple (NF P 94-077), scissomètre (NF P 94-072 ; cours G15).
// Conventions du cours : compression positive, contraintes en kPa, σ' = σ − u (formulaire ch. 6, G2).
const E4C = (function () {
  const ok = (v) => typeof v === 'number' && isFinite(v);
  const num = (v) => (v === '' || v === null || v === undefined ? NaN : +v);
  const D2R = Math.PI / 180, R2D = 180 / Math.PI;
  const rd = (v, d) => { const p = 10 ** d; return Math.round(v * p) / p; };
  const ex = Math.exp;
  const bump = (x) => (x <= 0 ? 0 : x <= 1 ? x * ex(1 - x) : ex(-((x - 1) ** 2) / 0.8)); // vaut 1 en x = 1 (pic), puis décroît vers 0
  // droite des moindres carrés y = a + b x
  function fit(P) {
    const n = P.length;
    if (n < 2) return null;
    const mx = P.reduce((s, p) => s + p[0], 0) / n, my = P.reduce((s, p) => s + p[1], 0) / n;
    let sxx = 0, sxy = 0, syy = 0;
    for (const [x, y] of P) { sxx += (x - mx) ** 2; sxy += (x - mx) * (y - my); syy += (y - my) ** 2; }
    if (sxx < 1e-12) return null;
    const b = sxy / sxx, a = my - b * mx, res = P.map(([x, y]) => y - a - b * x);
    return { a, b, n, mx, my, sxx, sxy, res, r2: syy > 0 ? (sxy * sxy) / (sxx * syy) : 1 };
  }
  // droite de Coulomb τ = c + σ tan φ à partir de points (σ, τ) (formulaire ch. 6, G4, G9)
  function coulomb(P) { const F = fit(P); return F ? { F, c: F.a, phi: Math.atan(F.b) * R2D } : null; }
  // enveloppe tangente aux cercles (σ3, σ1) par le plan de Lambe : t = t0 + s tan θ ; sin φ = tan θ ; c = t0 / cos φ (G17)
  function lambe(C) {
    const F = fit(C.map(([a, b]) => [(a + b) / 2, (b - a) / 2]));
    if (!F) return null;
    if (!(F.b > -1 && F.b < 1)) return { F, c: NaN, phi: NaN };
    const phi = Math.asin(F.b) * R2D;
    return { F, phi, c: F.a / Math.cos(phi * D2R) };
  }
  const Kp = (phi) => Math.tan((45 + phi / 2) * D2R) ** 2;
  // relation du cours (G6) : σ1 = σ3 tan²(π/4 + φ/2) + 2c tan(π/4 + φ/2)
  const s1f = (s3, c, phi) => s3 * Kp(phi) + 2 * c * Math.sqrt(Kp(phi));

  // ================================================================ boîte de Casagrande
  const BDL = [0.25, 0.5, 0.75, 1, 1.5, 2, 2.5, 3, 4, 5, 6]; // déplacements lus (mm)
  const BSN = [100, 200, 300]; // contraintes normales nominales (kPa)
  const BOXL = 60; // côté (mm)
  function genBoite(R) {
    const type = R.pick(['dense', 'dense', 'lache', 'argile']);
    const T = { type, l: BOXL, d0: 0.3, dp: R.r(1.4, 2.3) };
    if (type === 'dense') Object.assign(T, { phi: R.r(38, 44), c: 0, phiu: R.r(31, 34), cu: 0, h0: 20, dmax: 2, G: R.r(0.45, 0.7), a: R.r(0.02, 0.05), t100: NaN });
    else if (type === 'lache') Object.assign(T, { phi: R.r(29, 33), c: 0, h0: 20, dmax: 2, A: R.r(0.25, 0.45), d0: R.r(1, 1.3), t100: NaN });
    else Object.assign(T, { phi: R.r(22, 28), c: R.r(6, 18), h0: 20, dmax: 0.4, G: R.r(0.08, 0.16), a: R.r(0.03, 0.06), t100: rd(R.r(6, 25), 1) });
    if (type === 'lache') { T.phiu = T.phi; T.cu = 0; }
    if (type === 'argile') { T.phiu = T.phi - R.r(1.5, 3); T.cu = T.c * R.r(0.2, 0.45); }
    return T;
  }
  const vmaxBoite = (t100) => (ok(t100) && t100 > 0 ? Math.min(125 / t100, 25) / 1000 : NaN); // mm/min (125/t100 µm/min, < 25 µm/min)
  // τ vrai (kPa) au déplacement δ sous la force normale N (N), section corrigée ; facteur de vitesse pour un sol fin cisaillé trop vite
  function tauBoite(T, N, d, fv = 1) {
    const S = T.l * (T.l - d), s = (N / S) * 1000;
    const tp = (T.c + s * Math.tan(T.phi * D2R)) * fv, tu = (T.cu + s * Math.tan(T.phiu * D2R)) * fv;
    if (T.type === 'lache') return tu * (1 - ex(-d / T.d0));
    return tu * (1 - ex(-d / T.d0)) + (tp - tu) * bump(d / T.dp);
  }
  // variation de hauteur (mm, + = gonflement) ; la dilatance diminue quand σ augmente
  function dhBoite(T, sn, d) {
    const k = (100 / sn) ** 0.35;
    if (T.type === 'lache') return -T.A * (1 / k) ** 0.5 * (1 - ex(-d / 1.4));
    return -T.a * (1 - ex(-d / 0.4)) + T.G * k * (1 - ex(-Math.max(0, d - 0.5) / 1.6));
  }
  // facteur appliqué à la résistance d'un sol fin cisaillé plus vite que v_max (pressions interstitielles non dissipées)
  const fvBoite = (T, v) => (T.type === 'argile' && v > vmaxBoite(T.t100) ? 1 + 0.15 * Math.min(1, Math.log10(v / vmaxBoite(T.t100)) / 2) : 1);
  // tassement de consolidation (mm) sous σn
  const consBoite = (T, sn, R) => rd((T.type === 'argile' ? 0.0028 : T.type === 'lache' ? 0.0011 : 0.0005) * T.h0 * Math.log(1 + sn / 25) * (1 + R.n(0, 0.04)), 2);
  // lectures d'un cisaillement complet : force N, vitesse v (mm/min)
  function shearBoite(T, N, v, R) {
    const fv = fvBoite(T, v), sn = (N / (T.l * T.l)) * 1000;
    return BDL.map((d) => ({ d, T: Math.round(tauBoite(T, N, d, fv) * T.l * (T.l - d) / 1000 * (1 + R.n(0, 0.004))), dh: rd(dhBoite(T, sn, d) + R.n(0, 0.004), 2) }));
  }
  function boite(d) {
    const S = (d && d.scal) || {}, tb = (d && d.tabs) || {};
    const l = num(S.l), corr = num(S.corr) !== 0;
    const Sc = (x) => (corr ? l * (l - x) : l * l); // mm²
    const rows = (tb.cis || []).map((r) => ({ e: num(r.e), d: num(r.d), T: num(r.T), dh: num(r.dh) }));
    const E = (tb.ep || []).map((p, k) => {
      const N = num(p.N), L = rows.filter((r) => r.e === k + 1 && ok(r.d) && ok(r.T)).sort((a, b) => a.d - b.d)
        .map((r) => Object.assign({}, r, { S: Sc(r.d), s: (N / Sc(r.d)) * 1000, t: (r.T / Sc(r.d)) * 1000 }));
      if (!L.length || !ok(N)) return { k, n: 0, N };
      const pk = L.reduce((a, b) => (b.t > a.t ? b : a)), last = L[L.length - 1];
      return { k, n: L.length, N, L, pk, last, s0: (N / (l * l)) * 1000, peakEnd: pk === last, dhc: num(p.dhc) };
    });
    const V = E.filter((e) => e.n);
    const R = { l, corr, E, V, v: num(S.v), t100: num(S.t100), h0: num(S.h0), dmax: num(S.dmax), err: '' };
    R.pts = V.map((e) => [e.pk.s, e.pk.t]);
    R.ptsU = V.map((e) => [e.last.s, e.last.t]);
    R.fp = V.length >= 2 ? coulomb(R.pts) : null;
    R.fu = V.length >= 2 ? coulomb(R.ptsU) : null;
    R.vmax = vmaxBoite(R.t100);
    if (!(l > 0)) R.err = 'Côté de la boîte l manquant.';
    else if (!R.fp) R.err = 'Il faut au moins deux éprouvettes cisaillées (force N et lectures δ, T).';
    return R;
  }

  // ================================================================ triaxial
  const TEPS = [0.25, 0.5, 1, 1.5, 2, 3, 4, 6, 8, 10, 12, 15]; // déformations axiales lues (%)
  const TS3 = { 1: [100, 200, 300], 2: [100, 200, 400], 3: [100, 200, 400] };
  const MODES = { 1: 'UU', 2: 'CU', 3: 'CD' };
  function genTri(R) {
    const oc = R.u() < 0.35;
    const T = { oc, phi: R.r(22, 30), c: oc ? R.r(8, 20) : 0, D: 38, H: 76, t50: rd(R.r(3, 14), 1), B0: R.r(0.55, 0.85), sp: R.r(450, 650) };
    T.phicv = T.phi - (oc ? R.r(1.5, 3.5) : 0);
    T.af0 = R.r(0.7, 1);
    T.cu = rd(oc ? R.r(55, 95) : R.r(22, 60), 1);
    T.ep = R.r(3, 5); // déformation au pic (OC, UU raide)
    return T;
  }
  const triAf = (T, s3) => (T.oc ? -0.15 + 0.45 * (s3 / T.sp) : T.af0); // coefficient de Skempton A à la rupture
  const triB = (T, uB) => 1 - (1 - T.B0) * ex(-uB / 115); // saturation par contre-pression
  const vCU = (t50) => 4 / (10 * t50); // %/min (εf = 4 % sur 10 t50, Tex-131-E)
  const vCD = (t50) => vCU(t50) / 5; // %/min (valeur usuelle de l'appli : 5 fois plus lent que le critère CU)
  // consolidation isotrope sous σ3 net : volume expulsé (cm³) et t50 (min)
  function triCons(T, s3, R) {
    const V0 = (Math.PI * T.D * T.D / 4) * T.H / 1000;
    const ev = (T.oc ? 0.009 : 0.024) * Math.log10(1 + s3 / 20);
    return { dVc: rd(ev * V0 * (1 + R.n(0, 0.03)), 2), t50: rd(T.t50 * (1 + R.n(0, 0.06)), 1) };
  }
  // résistance (déviateur au pic) et chemins q(ε), Δu(ε), εv(ε) ; s3 = contrainte nette (σ'c pour CU/CD)
  function triCurves(T, mode, s3, v, R) {
    const n = R ? R.n(0, 1) : 0;
    let qf, q, du = () => NaN, evf = () => NaN, fast = false;
    if (mode === 1) {
      qf = 2 * T.cu * (1 + 0.02 * n);
      const qr = 0.85 * qf, stiff = T.cu >= 45;
      q = stiff ? (e) => qr * (1 - ex(-e / 0.8)) + (qf - qr) * bump(e / T.ep) : (e) => qf * (1 - ex(-e / 1.6)) / (1 - ex(-15 / 1.6));
      return { qf, q, du, evf, stiff };
    }
    const K = Kp(T.phi), sk = Math.sqrt(K);
    if (mode === 2) {
      fast = v > vCU(T.t50) * 1.05;
      const Af = triAf(T, s3) + 0.03 * n;
      qf = (s3 * (K - 1) + 2 * T.c * sk) / (1 + Af * (K - 1));
      const m = fast ? 0.8 : 1; // u mesurée à la base sous-estimée si trop rapide
      if (!T.oc) { q = (e) => qf * (1 - ex(-e / 1)); du = (e) => m * Af * qf * (1 - ex(-e / 1.3)); }
      else { q = (e) => qf * (1 - ex(-e / 2.5)); du = (e) => m * qf * (0.25 * (1 - ex(-e / 0.6)) + (Af - 0.25) * (1 - ex(-e / 3))); }
      return { qf, q, du, evf, fast, Af };
    }
    // CD : surpression à la base d'autant plus grande que la vitesse dépasse v_CD
    const r = v / vCD(T.t50), xs = Math.min(0.6, 0.015 * Math.max(1, r));
    const qD = (s3 * (K - 1) + 2 * T.c * sk) / (1 + (2 / 3) * xs * (K - 1));
    qf = qD * (1 + 0.012 * n);
    if (!T.oc) { q = (e) => qf * (1 - ex(-e / 2.5)); evf = (e) => 0.04 * (s3 / 200) ** 0.3 * (1 - ex(-e / 3)); }
    else {
      const qu = Math.min(0.9 * qf, s3 * (Kp(T.phicv) - 1) + 0.4 * T.c * sk);
      q = (e) => qu * (1 - ex(-e / 0.8)) + (qf - qu) * bump(e / T.ep);
      evf = (e) => 0.005 * (1 - ex(-e / 0.8)) - 0.03 * (200 / s3) ** 0.3 * (1 - ex(-Math.max(0, e - 1) / 4));
    }
    du = (e) => xs * q(e);
    return { qf, q, du, evf, fast: r > 1.05 };
  }
  // lectures d'un cisaillement : dH (mm), F (N), u (Δu, kPa), dV (cm³, + = eau expulsée)
  function triShear(T, mode, s3, dVc, v, R) {
    const A0 = Math.PI * T.D * T.D / 4, V0 = A0 * T.H, evc = mode === 1 ? 0 : (dVc * 1000) / V0;
    const Hc = T.H * (1 - evc / 3), Ac = (V0 * (1 - evc)) / Hc;
    const C = triCurves(T, mode, s3, v, R);
    return TEPS.map((e) => {
      const ev = mode === 3 ? C.evf(e) : 0, A = (Ac * (1 - ev)) / (1 - e / 100);
      return {
        dH: rd((e / 100) * Hc, 2), F: rd((C.q(e) * A) / 1000 * (1 + R.n(0, 0.004)), 1),
        u: mode === 1 ? '' : rd(C.du(e) + R.n(0, 0.6), 1), dV: mode === 3 ? rd(ev * (V0 * (1 - evc)) / 1000 + R.n(0, 0.03), 2) : '',
      };
    });
  }
  function triax(d) {
    const S = (d && d.scal) || {}, tb = (d && d.tabs) || {};
    const mode = Math.round(num(S.mode)), D = num(S.D), H = num(S.H);
    const A0 = Math.PI * D * D / 4, V0 = A0 * H;
    const R = { mode, M: MODES[mode] || '?', D, H, A0, V0, v: num(S.v), th: num(S.th), err: '' };
    if (!MODES[mode]) { R.err = 'Type d\'essai inconnu : saisis 1 (UU), 2 (CU) ou 3 (CD).'; return R; }
    if (!(D > 0 && H > 0)) { R.err = 'Dimensions D et H de l\'éprouvette manquantes.'; return R; }
    const rows = (tb.cis || []).map((r) => ({ e: num(r.e), dH: num(r.dH), F: num(r.F), u: num(r.u), dV: num(r.dV) }));
    R.E = (tb.ep || []).map((p, k) => {
      const sc = num(p.sc), u0 = ok(num(p.u0)) ? num(p.u0) : 0, s3 = sc - u0;
      const evc = mode === 1 || !ok(num(p.dVc)) ? 0 : (num(p.dVc) * 1000) / V0;
      const Hc = H * (1 - evc / 3), Ac = (V0 * (1 - evc)) / Hc;
      const o = { k, sc, u0, s3, B: num(p.B), t50: num(p.t50), evc, Hc, Ac, n: 0 };
      const L = rows.filter((r) => r.e === k + 1 && ok(r.dH) && ok(r.F)).sort((a, b) => a.dH - b.dH).map((r) => {
        const eps = r.dH / Hc, ev = mode === 3 && ok(r.dV) ? (r.dV * 1000) / (V0 * (1 - evc)) : 0;
        const A = (Ac * (1 - ev)) / (1 - eps);
        return Object.assign({}, r, { eps, ev, A, q: (r.F / A) * 1000 });
      });
      if (!L.length || !ok(s3)) return o;
      const Lf = L.filter((r) => r.eps <= 0.15 + 1e-9);
      const f = (Lf.length ? Lf : L).reduce((a, b) => (b.q > a.q ? b : a));
      Object.assign(o, { n: L.length, L, f, qf: f.q, ef: f.eps, peakEnd: f === L[L.length - 1], net: (f.q - L[L.length - 1].q) / f.q > 0.03, uf: f.u });
      o.tot = [s3, s3 + f.q];
      o.eff = mode === 1 ? null : mode === 2 ? (ok(f.u) ? [s3 - f.u, s3 - f.u + f.q] : null) : [s3, s3 + f.q];
      o.dumax = mode === 3 ? Math.max(0, ...L.map((r) => (ok(r.u) ? Math.abs(r.u) : 0))) : NaN;
      return o;
    });
    const V = R.E.filter((e) => e.n);
    R.V = V;
    if (!V.length) { R.err = 'Aucune éprouvette cisaillée (lectures dH, F).'; return R; }
    R.ft = V.length >= 2 ? lambe(V.map((e) => e.tot)) : null;
    const VE = V.filter((e) => e.eff);
    R.fe = mode !== 1 && VE.length >= 2 ? lambe(VE.map((e) => e.eff)) : null;
    if (mode === 1) R.cu = V.reduce((s, e) => s + e.qf / 2, 0) / V.length;
    R.phiE = R.fe ? R.fe.phi : NaN; R.cE = R.fe ? R.fe.c : NaN;
    R.theta = mode === 1 ? 45 : 45 + R.phiE / 2;
    return R;
  }

  // ================================================================ compression simple
  const CEPS = [0.25, 0.5, 1, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10, 12, 15];
  function genComp(R) {
    const cu = rd(R.r(15, 100), 1);
    return { cu, D: 38, H: rd(76 + R.r(0, 2), 1), stiff: cu >= 40, ep: R.r(2, 4.5), th: R.r(48, 58) };
  }
  // facteur de vitesse : + 8 % par décade au-dessus de 1 %/min (valeur usuelle de l'appli)
  const fvComp = (v) => 1 + 0.08 * Math.log10(Math.max(v, 0.05) / 1);
  function shearComp(T, D, H, v, R) {
    const qu = 2 * T.cu * fvComp(v) * (1 + R.n(0, 0.03)), A0 = Math.PI * D * D / 4;
    const q = T.stiff ? (e) => 0.7 * qu * (1 - ex(-e / 0.7)) + 0.3 * qu * bump(e / T.ep) : (e) => qu * (1 - ex(-e / 1.8)) / (1 - ex(-15 / 1.8));
    const out = [];
    let mx = 0;
    for (const e of CEPS) {
      const s = q(e), A = A0 / (1 - e / 100);
      out.push({ dH: rd((e / 100) * H, 2), F: rd((s * A) / 1000 * (1 + R.n(0, 0.005)), 1) });
      if (s >= mx) mx = s; else if (T.stiff && s < 0.95 * mx) break;
    }
    return out;
  }
  function comp(d) {
    const S = (d && d.scal) || {}, D = num(S.D), H = num(S.H), A0 = Math.PI * D * D / 4;
    const R = { D, H, A0, v: num(S.v), th: num(S.th), err: '' };
    if (!(D > 0 && H > 0)) { R.err = 'Dimensions D et H manquantes.'; return R; }
    R.L = ((d.tabs && d.tabs.lec) || []).map((r) => ({ dH: num(r.dH), F: num(r.F) })).filter((r) => ok(r.dH) && ok(r.F)).sort((a, b) => a.dH - b.dH)
      .map((r) => { const eps = r.dH / H, A = A0 / (1 - eps); return Object.assign(r, { eps, A, s: (r.F / A) * 1000 }); });
    if (!R.L.length) { R.err = 'Aucune lecture (dH, F).'; return R; }
    const Lf = R.L.filter((r) => r.eps <= 0.15 + 1e-9);
    R.f = (Lf.length ? Lf : R.L).reduce((a, b) => (b.s > a.s ? b : a));
    R.Rc = R.f.s; R.cu = R.Rc / 2; R.ef = R.f.eps;
    R.peakEnd = R.f === R.L[R.L.length - 1];
    R.net = (R.Rc - R.L[R.L.length - 1].s) / R.Rc > 0.03; // pic net : baisse de plus de 3 % après le maximum
    R.tf = R.v > 0 ? (R.ef * 100) / R.v : NaN;
    R.el = H / D;
    return R;
  }

  // ================================================================ scissomètre
  const SANG = [0, 3, 6, 9, 12, 15, 18, 21, 24, 27, 30, 36];
  function genSci(R) {
    return { cu: rd(R.r(8, 45), 1), St: R.r(2.5, 10), Mf: rd(R.r(0.5, 1.4), 2), ap: R.r(11, 19), r: 35, h: 140 };
  }
  // K (m³) tel que M = cu K : surface latérale + deux disques (cours G15b)
  const Ksci = (r, h) => 2 * Math.PI * (r / 1000) ** 2 * (h / 1000) + (4 / 3) * Math.PI * (r / 1000) ** 3;
  const fvSci = (w) => 1 + 0.1 * Math.log10(Math.max(w, 0.5) / 6); // + 10 % par décade au-dessus de 6 °/min (valeur usuelle de l'appli)
  function rotSci(T, w, R) {
    const Mp = T.cu * fvSci(w) * 1000 * Ksci(T.r, T.h) * (1 + R.n(0, 0.02)), Mr = (Mp / T.St) * 1.3;
    return SANG.map((a) => ({ a, M: rd(T.Mf + (a <= T.ap ? Mp * Math.sin((Math.PI / 2) * (a / T.ap)) ** 0.7 : Mr + (Mp - Mr) * ex(-(a - T.ap) / 9)) * (1 + R.n(0, 0.004)), 2) }));
  }
  const remSci = (T, w, R) => rd(T.Mf + T.cu * fvSci(w) * 1000 * Ksci(T.r, T.h) / T.St * (1 + R.n(0, 0.02)), 2);
  function sci(d) {
    const S = (d && d.scal) || {}, r = num(S.r), h = num(S.h);
    const R = { r, h, w: num(S.w), Mf: ok(num(S.Mf)) ? num(S.Mf) : 0, Mr: num(S.Mr), att: num(S.att), nt: num(S.nt), err: '' };
    if (!(r > 0 && h > 0)) { R.err = 'Dimensions du moulinet (r, h) manquantes.'; return R; }
    R.K = Ksci(r, h);
    R.L = ((d.tabs && d.tabs.rot) || []).map((x) => ({ a: num(x.a), M: num(x.M) })).filter((x) => ok(x.a) && ok(x.M)).sort((a, b) => a.a - b.a);
    if (!R.L.length) { R.err = 'Aucune lecture (angle, couple).'; return R; }
    R.p = R.L.reduce((a, b) => (b.M > a.M ? b : a));
    R.Mnet = R.p.M - R.Mf;
    R.cu = R.Mnet / R.K / 1000; // kPa
    R.cuC = (3 * R.Mnet) / (28 * Math.PI * (r / 1000) ** 3) / 1000; // formule du cours (h = 4r)
    R.cur = ok(R.Mr) ? (R.Mr - R.Mf) / R.K / 1000 : NaN;
    R.St = R.cu / R.cur;
    R.tf = R.w > 0 ? R.p.a / R.w : NaN;
    R.peakEnd = R.p === R.L[R.L.length - 1];
    return R;
  }

  return { ok, num, fit, coulomb, lambe, Kp, s1f, bump, BDL, BSN, BOXL, genBoite, vmaxBoite, tauBoite, dhBoite, fvBoite, consBoite, shearBoite, boite,
    TEPS, TS3, MODES, genTri, triAf, triB, vCU, vCD, triCons, triCurves, triShear, triax, CEPS, genComp, fvComp, shearComp, comp, SANG, genSci, Ksci, fvSci, rotSci, remSci, sci };
})();


// ---- essais/e5.calc.js
// Lot E5 — calculs et simulations (purs, sans DOM) : essai œdométrique par paliers (XP P 94-090-1 / NF EN ISO 17892-5)
// et exploitation d'un palier dans le temps (cv par Casagrande et Taylor, Cα). Données d : voir essais/LISEZMOI.md.
const E5C = (function () {
  const L = Math.log10, ok = (v) => typeof v === 'number' && isFinite(v);
  const rd = (v, s) => Math.round(v / s) * s;
  const nu = (v) => (v === '' || v === undefined || v === null ? NaN : +v);
  // ---------------- théorie de Terzaghi (cours, formulaire ch. 5 F23b) : U(Tv) = 1 − Σ 2/M² exp(−M² Tv), M = π(2m+1)/2
  function U(Tv) {
    if (!(Tv > 0)) return 0;
    let s = 0;
    for (let m = 0; m < 20000; m++) { const M = Math.PI * (2 * m + 1) / 2, t = 2 / (M * M) * Math.exp(-M * M * Tv); s += t; if (t < 1e-13) break; }
    return Math.max(0, 1 - s);
  }
  function TvU(u) { let a = 0, b = 10; for (let i = 0; i < 100; i++) { const m = (a + b) / 2; if (U(m) < u) a = m; else b = m; } return (a + b) / 2; }
  // droite des moindres carrés y = a + b x
  function fit(X, Y) {
    const n = X.length; if (n < 2) return null;
    const mx = X.reduce((s, v) => s + v, 0) / n, my = Y.reduce((s, v) => s + v, 0) / n;
    let sxx = 0, sxy = 0; for (let i = 0; i < n; i++) { sxx += (X[i] - mx) ** 2; sxy += (X[i] - mx) * (Y[i] - my); }
    if (sxx < 1e-15) return null;
    const b = sxy / sxx, a = my - b * mx;
    return { a, b, n, res: Y.map((y, i) => y - a - b * X[i]) };
  }
  // ---------------- sol « vrai » caché (bornes : ordres de grandeur du cours, § 4.5)
  const TYPES = [
    ['argile peu plastique (kaolinite)', [0.12, 0.25], [1.5e-7, 3e-7], [0.6, 0.9]],
    ['argile moyennement plastique (illite)', [0.25, 0.6], [0.6e-7, 2e-7], [0.8, 1.3]],
    ['argile plastique', [0.6, 1.1], [3e-8, 1e-7], [1.2, 2.0]],
    ['limon argileux', [0.08, 0.15], [2e-7, 3e-7], [0.55, 0.8]],
  ];
  function genSol(R) {
    const [type, cc, cv, ee] = R.pick(TYPES);
    const Cc = R.r(...cc), Gs = R.r(2.65, 2.75), e0 = R.r(...ee);
    const sp = R.r(60, 220), OCR = R.u() < 0.3 ? R.r(1, 1.12) : R.r(1.3, 3.4);
    return { type, Cc, Cs: Cc * R.r(0.08, 0.18), Ca: Cc * R.r(0.03, 0.06), sp, sv0: Math.round(sp / OCR), OCR, e0, Gs, rs: Math.round(Gs * 100) / 100, w: e0 / Gs * 100, cv: R.r(...cv), ss: R.r(2, 5), sm: R.r(0.12, 0.2), D: 70, H0: 24, mb: Math.round(R.r(90, 140) * 100) / 100, seat: R.r(0.01, 0.03) };
  }
  // indice des vides à la fin de la consolidation primaire sous σ' (courbe arrondie dont les asymptotes se coupent en σ'p)
  const soft = (T, s) => (s > 0 ? T.sm * L(1 + Math.pow(10, (L(s) - L(T.sp)) / T.sm)) : 0);
  const ePrim = (T, s) => T.e0 - T.Cs * L((s + T.ss) / T.ss) - (T.Cc - T.Cs) * (soft(T, s) - soft(T, 0));
  const SIG = [12.5, 25, 50, 100, 200, 400, 800, 1600], DEC = [400, 100, 25];
  // e en fin de palier (t en s) : primaire terminé + fluage Cα log10(1 + t/tc), tc = 0,3 Hdr²/cv (même décalage pour tous les paliers)
  function ePal(T, s, t) { const Hd = T.H0 / 2000, tc = 0.3 * Hd * Hd / T.cv; return ePrim(T, s) - T.Ca * L(1 + t / tc); }
  const rOf = (T, e) => T.seat + T.H0 * (T.e0 - e) / (1 + T.e0);
  // lectures du comparateur (1/100 mm) à 8 h et 24 h pour le palier i de chargement
  function lirePalier(T, i, R) { const s = SIG[i], n = () => R.n(0, 0.003); return { s, r8: rd(rOf(T, ePal(T, s, 28800)) + n(), 0.01), r: rd(rOf(T, ePal(T, s, 86400)) + n(), 0.01) }; }
  function lireDecharge(T, j, R) { const s = DEC[j], em = ePal(T, SIG[SIG.length - 1], 86400); return { s, r8: '', r: rd(rOf(T, em + T.Cs * L(SIG[SIG.length - 1] / s)) + R.n(0, 0.003), 0.01) }; }
  function preparation(T, R) {
    const S = Math.PI * 3.5 * 3.5, V = S * T.H0 / 10, ms = T.Gs * V / (1 + T.e0);
    return { m1: Math.round((T.mb + ms * (1 + T.w / 100)) * 100) / 100, w0: Math.round((T.w + R.n(0, 0.3)) * 10) / 10, md: Math.round((ms + R.n(0, 0.01)) * 100) / 100 };
  }

  // ---------------- calcul de l'essai œdométrique
  function oedo(d) {
    const Sc = (d && d.scal) || {}, R = { err: '', dur: [], load: [], unl: [] };
    const [D, H0, mb, m1, rs, md, w0, sv0] = ['D', 'H0', 'mb', 'm1', 'rs', 'md', 'w0', 'sv0'].map((q) => nu(Sc[q]));
    Object.assign(R, { D, H0, sv0, md, rs });
    const S = Math.PI * (D / 10) ** 2 / 4; // cm²
    R.S = S; R.V = S * H0 / 10; R.Hs = md / (rs * S) * 10; // mm
    R.e0 = H0 / R.Hs - 1;
    R.wm = (m1 - mb - md) / md * 100; R.w0 = w0;
    R.Sr = R.wm * rs / R.e0; // % (ρw = 1 g/cm³)
    R.Sr0 = w0 * rs / R.e0;
    const rows = ((d && d.tabs && d.tabs.p) || []).map((r, i) => ({ i, s: nu(r.s), r: nu(r.r), r8: nu(r.r8) })).filter((x) => ok(x.s) && x.s > 0 && ok(x.r));
    R.rows = rows;
    if (!ok(R.e0) || R.e0 <= 0) { R.err = 'Indice des vides initial non calculable : renseigne D, H₀, m_bague, m₁ (humide), ρs et la masse sèche finale.'; }
    rows.forEach((x) => { x.e = R.e0 - (1 + R.e0) * x.r / H0; });
    let im = 0; rows.forEach((x, i) => { if (x.s > rows[im].s) im = i; });
    const load = rows.slice(0, im + 1), unl = rows.slice(im + 1).filter((x) => x.s < rows[im].s);
    Object.assign(R, { load, unl, im });
    if (load.length < 4) { R.err = R.err || 'Il faut au moins quatre paliers de chargement.'; return R; }
    const vir = load.slice(-3);
    const fv = fit(vir.map((x) => L(x.s)), vir.map((x) => x.e));
    R.vir = vir; R.fv = fv; R.Cc = fv ? -fv.b : NaN;
    if (unl.length) { const u = [load[load.length - 1], ...unl]; const fu = fit(u.map((x) => L(x.s)), u.map((x) => x.e)); R.fu = fu; R.Cs = fu ? -fu.b : NaN; } else R.Cs = NaN;
    // σ'p du cours : intersection de la droite de pente Cs issue du premier point et de la droite vierge
    const p1 = load[0];
    if (fv && ok(R.Cs) && R.Cc > R.Cs) { const x = (fv.a - p1.e - R.Cs * L(p1.s)) / (R.Cc - R.Cs); R.spC = Math.pow(10, x); R.eP = fv.a + fv.b * x; } else R.spC = NaN;
    // construction de Casagrande à l'échelle de la figure (1 décade ↔ λ en e)
    const es = rows.map((x) => x.e);
    R.ymin = Math.floor((Math.min(...es) - 0.02) * 20) / 20; R.ymax = Math.ceil((Math.max(R.e0, ...es) + 0.02) * 20) / 20;
    R.lam = (392 / L(300)) * (R.ymax - R.ymin) / 258; // figure : σ' de 10 à 3000 kPa, 392 × 258 px
    let best = -1, bi = -1;
    const P = load.map((x) => [L(x.s), x.e / R.lam]);
    for (let i = 1; i < P.length - 1; i++) {
      const a1 = Math.atan2(P[i][1] - P[i - 1][1], P[i][0] - P[i - 1][0]), a2 = Math.atan2(P[i + 1][1] - P[i][1], P[i + 1][0] - P[i][0]);
      if (a1 - a2 > best) { best = a1 - a2; bi = i; }
    }
    if (bi > 0 && fv) {
      const u1 = [P[bi][0] - P[bi - 1][0], P[bi][1] - P[bi - 1][1]], u2 = [P[bi + 1][0] - P[bi][0], P[bi + 1][1] - P[bi][1]];
      const n1 = Math.hypot(...u1), n2 = Math.hypot(...u2), tg = [u1[0] / n1 + u2[0] / n2, u1[1] / n1 + u2[1] / n2];
      const phi = Math.atan2(tg[1], tg[0]); // angle de la tangente (négatif)
      const M = load[bi], xm = L(M.s), sb = R.lam * Math.tan(phi / 2), st = R.lam * Math.tan(phi);
      const x = (fv.a - M.e + sb * xm) / (sb - fv.b);
      Object.assign(R, { M, phi, sb, st, spK: Math.pow(10, x), eK: fv.a + fv.b * x });
    } else R.spK = NaN;
    R.OCR = R.spC / sv0;
    R.etat = !ok(R.OCR) ? '' : R.OCR < 0.9 ? 'sous-consolidé' : R.OCR <= 1.2 ? 'normalement consolidé' : 'surconsolidé';
    // mv et Eoed sur l'intervalle de chargement qui contient σ'v0
    const k = load.findIndex((x, i) => i < load.length - 1 && x.s <= sv0 && sv0 < load[i + 1].s);
    if (k >= 0) { const a = load[k], b = load[k + 1]; R.mvI = [a, b]; R.mv = (a.e - b.e) / ((1 + a.e) * (b.s - a.s)) * 1000; R.Eoed = 1 / R.mv; } else { R.mv = NaN; R.Eoed = NaN; }
    // durée des paliers : part du tassement du palier faite entre 8 h et 24 h
    R.dur = load.map((x, i) => (i && ok(x.r8) ? { s: x.s, q: (x.r - x.r8) / (x.r - load[i - 1].r) } : null)).filter(Boolean);
    R.comp = compr(R.Cc);
    return R;
  }
  // classification de la compressibilité (cours, tableau 2)
  function compr(c) { if (!ok(c)) return ''; const T = [[0.02, 'incompressible'], [0.05, 'très peu compressible'], [0.1, 'peu compressible'], [0.2, 'moyennement compressible'], [0.3, 'assez fortement compressible'], [0.5, 'très compressible']]; for (const [l, n] of T) if (c < l) return n; return 'extrêmement compressible'; }

  // ---------------- palier dans le temps : simulation
  const TIMES = [0, 0.1, 0.25, 0.5, 1, 2, 4, 8, 15, 30, 60, 120, 240, 480, 1440]; // min
  function genPal(R) {
    const T = genSol(R);
    const s1 = SIG.find((s) => s >= 1.3 * T.sp), s2 = 2 * s1;
    const e1 = ePal(T, s1, 86400), H = T.H0 - (rOf(T, e1) - T.seat), Hd = H / 2000;
    const dhp = H * (ePrim(T, s1) - ePrim(T, s2)) / (1 + e1);
    return Object.assign(T, { s1, s2, e1: Math.round(e1 * 1000) / 1000, H: Math.round(H * 100) / 100, Hd, dhp, inst: dhp * R.r(0.02, 0.07), Cae: T.Ca / (1 + e1), tc: 0.3 * Hd * Hd / T.cv, CcL: Math.round(T.Cc * (1 + R.n(0, 0.03)) * 1000) / 1000 });
  }
  function rTemps(T, tmin) { if (tmin <= 0) return 0; const t = tmin * 60; return T.inst + U(T.cv * t / (T.Hd * T.Hd)) * T.dhp + T.Cae * T.H * L(1 + t / T.tc); }
  const lireTemps = (T, tmin, R) => (tmin <= 0 ? 0 : Math.max(0, rd(rTemps(T, tmin) + R.n(0, 0.0006), 0.001)));

  // ---------------- palier dans le temps : calcul (Casagrande et Taylor)
  function palier(d) {
    const Sc = (d && d.scal) || {}, R = { err: '' };
    const [H, e1, s1, s2, Cc] = ['H', 'e1', 's1', 's2', 'Cc'].map((q) => nu(Sc[q]));
    Object.assign(R, { H, e1, s1, s2, CcL: Cc, Hdr: H / 2 });
    const all = ((d && d.tabs && d.tabs.t) || []).map((r) => ({ t: nu(r.t), r: nu(r.r) })).filter((x) => ok(x.t) && x.t >= 0 && ok(x.r)).sort((a, b) => a.t - b.t);
    const P = all.filter((x) => x.t > 0);
    R.P = P; R.r0 = (all.find((x) => x.t === 0) || { r: 0 }).r;
    if (P.length < 6) { R.err = 'Il faut au moins six lectures (temps > 0) pour exploiter le palier.'; return R; }
    if (!(H > 0)) { R.err = 'Hauteur de l\'éprouvette au début du palier manquante.'; return R; }
    const at = (t) => { const q = P.find((x) => Math.abs(x.t - t) <= 0.02 * t); return q ? q.r : NaN; };
    // Casagrande : zéro corrigé (début parabolique) avec t1 et 4 t1
    const t1 = P.map((x) => x.t).find((t) => ok(at(4 * t)) && t > 0);
    R.t1 = t1; R.r1 = at(t1); R.r4 = at(4 * t1); R.d0 = ok(t1) ? 2 * R.r1 - R.r4 : R.r0;
    // tangente au point d'inflexion : segment de plus forte pente en log t
    let mb = -1, ib = -1;
    for (let i = 0; i < P.length - 1; i++) { const m = (P[i + 1].r - P[i].r) / (L(P[i + 1].t) - L(P[i].t)); if (m > mb) { mb = m; ib = i; } }
    const sec = P.slice(-3), fs = fit(sec.map((x) => L(x.t)), sec.map((x) => x.r));
    R.tg = { m: mb, x: L(P[ib].t), r: P[ib].r, i: ib }; R.fs = fs;
    if (fs && mb > fs.b) {
      const x = (fs.a - R.tg.r + mb * R.tg.x) / (mb - fs.b);
      R.t100 = Math.pow(10, x); R.d100 = fs.a + fs.b * x;
      R.d50 = (R.d0 + R.d100) / 2;
      R.t50 = NaN;
      for (let i = 0; i < P.length - 1; i++) if (P[i].r <= R.d50 && P[i + 1].r > R.d50) { R.t50 = Math.pow(10, L(P[i].t) + (R.d50 - P[i].r) / (P[i + 1].r - P[i].r) * (L(P[i + 1].t) - L(P[i].t))); break; }
      if (!ok(R.t50) && P[0].r > R.d50) R.t50 = NaN;
    } else { R.d100 = NaN; R.t50 = NaN; }
    const Hm = R.Hdr / 1000;
    R.cvC = 0.197 * Hm * Hm / (R.t50 * 60);
    // Taylor : D1 sur la partie initiale rectiligne en √t (plus grand nombre de points alignés), D2 abscisses × 1,15
    let F = null, k = 2;
    for (let n = 2; n <= P.length; n++) {
      const f = fit(P.slice(0, n).map((x) => Math.sqrt(x.t)), P.slice(0, n).map((x) => x.r));
      if (!f) break;
      const tol = Math.max(0.004, 0.02 * (P[n - 1].r - P[0].r));
      if (f.res.every((e) => Math.abs(e) <= tol)) { F = f; k = n; } else break;
    }
    R.D1 = F; R.kT = k;
    if (F && F.b > 0) {
      const g = (x) => x.r - (F.a + F.b / 1.15 * Math.sqrt(x.t));
      R.st90 = NaN;
      for (let i = 1; i < P.length; i++) { const f0 = g(P[i - 1]), f1 = g(P[i]); if (f0 >= 0 && f1 < 0) { const a = Math.sqrt(P[i - 1].t), b = Math.sqrt(P[i].t); R.st90 = a + f0 / (f0 - f1) * (b - a); break; } }
      R.t90 = R.st90 * R.st90; R.d90 = F.a + F.b / 1.15 * R.st90;
      R.U60 = 0.9 * (P[k - 1].r - F.a) / (R.d90 - F.a);
    } else { R.t90 = NaN; }
    R.cvT = 0.848 * Hm * Hm / (R.t90 * 60);
    // compression secondaire : Cα = Δe / Δlog t (cours, F30), Δe = Δh (1 + e1) / H
    R.Ca = fs ? fs.b * (1 + e1) / H : NaN;
    // mv du palier et perméabilité k = cv mv γw (cours, F15 et F21)
    R.mv = R.d100 / H / (s2 - s1); // kPa⁻¹
    R.k = R.cvC * R.mv * 10;
    R.U8 = U(R.cvC * 480 / (Hm * Hm)) * 100;
    // degrés de consolidation mesurés et théoriques (série de Terzaghi) pour t ≤ t100
    R.Ucmp = P.filter((x) => x.t <= R.t100).map((x) => ({ t: x.t, Um: (x.r - R.d0) / (R.d100 - R.d0), Ut: U(R.cvC * x.t * 60 / (Hm * Hm)), Tv: R.cvC * x.t * 60 / (Hm * Hm) }));
    R.ci = (R.d0 - R.r0) / (R.d100 - R.r0);
    return R;
  }
  return { U, TvU, fit, genSol, ePrim, ePal, rOf, SIG, DEC, lirePalier, lireDecharge, preparation, oedo, compr, TIMES, genPal, rTemps, lireTemps, palier };
})();


// ---- essais/e1.ui.js
  // ================================================================ Lot E1 : limites d'Atterberg et tamisage (définitions des essais)
  (function () {
    const C = E1C, X = ESX, k = X.k, f = X.f;
    const isN = (v) => typeof v === 'number' && isFinite(v);
    const pct = (v, d = 1) => `${f(v, d)} %`;
    const SRC_COURS1 = { t: 'Cours de mécanique des sols du Pr Makhaly Ba (UFR SI), chapitre 1 — § 6.1 Limites d\'Atterberg (6.1.1 à 6.1.4), § 8.2.2 Sols fins et abaque de Casagrande', note: 'Leçon et formulaire du chapitre 1 (F9, F21, F22, F29 ; § 5.7 consistance) ; polycopié 2026-2027, § 1.4.3 « Essais propres aux sols fins ».' };

    // ---------------------------------------------------------------- scènes : coupelle de Casagrande
    function coupelle(o = {}) {
      let g = '';
      g += `<rect x="30" y="170" width="220" height="26" rx="2" stroke-width="1.6"/>${X.t(140, 188, 'socle', { a: 'middle', s: 11 })}`;
      g += '<path d="M214 170V142M206 170h16" stroke-width="1.6"/><circle cx="214" cy="140" r="3"/>';
      g += '<ellipse cx="172" cy="163" rx="9" ry="5.5" stroke-width="1.3"/>';
      g += `<circle cx="282" cy="150" r="16" stroke-width="1.4"/><path d="M282 150L294 136" stroke-width="2"/><circle cx="294" cy="136" r="3" fill="currentColor"/><path d="M181 163L266 152" stroke-width="1" stroke-dasharray="3 2"/>${X.t(282, 120, 'manivelle', { a: 'middle', s: 11 })}${X.t(282, 132, '2 coups/s', { a: 'middle', s: 10 })}`;
      let cup = '<path d="M62 146Q118 184 174 146" stroke-width="2"/><path d="M174 146L214 140" stroke-width="2"/>';
      if (o.pate) {
        cup += '<path d="M68 148Q118 178 168 148Q118 156 68 148Z" fill="currentColor" fill-opacity=".32" stroke="none"/>';
        if (o.rain) cup += o.rain === 'fermee' ? '<path d="M114 152l4 3 4-3" stroke-width="1.2"/>' : '<path d="M113 151l5 10 5-10" stroke-width="1.3"/>';
      }
      g += `<g class="es-a-drop">${cup}</g>`;
      g += `<path d="M46 146h12M46 156h12M52 132v12M52 170v-12" stroke-width=".9"/>${X.t(40, 128, 'chute 10 mm', { s: 10 })}`;
      g += `<rect x="248" y="176" width="88" height="22" rx="3" stroke-width="1.2"/>${X.t(292, 191, o.N ? `N = ${o.N} coups` : 'compteur', { a: 'middle', s: 11.5, b: 1 })}`;
      // vue de dessus : rainure
      const cx = 90, cy = 62;
      g += `<circle cx="${cx}" cy="${cy}" r="38" stroke-width="1.3"/>${X.t(cx, 116 - 6, 'vue de dessus', { a: 'middle', s: 10 })}`;
      if (o.pate) {
        const h = Math.sqrt(33 * 33 - 9).toFixed(2), P = 'fill="currentColor" fill-opacity=".22" stroke="none"';
        if (!o.rain) g += `<circle cx="${cx}" cy="${cy}" r="33" ${P}/>`;
        else {
          g += `<path d="M${cx - 3} ${cy - h}A33 33 0 0 0 ${cx - 3} ${cy + +h}Z" ${P}/><path d="M${cx + 3} ${cy - h}A33 33 0 0 1 ${cx + 3} ${cy + +h}Z" ${P}/><path d="M${cx - 3} ${cy - h}V${cy + +h}M${cx + 3} ${cy - h}V${cy + +h}" stroke-width="1.1"/>`;
          if (o.rain === 'fermee') g += `<rect x="${cx - 3}" y="${cy - 5}" width="6" height="10" ${P}/><path d="M${cx + 14} ${cy - 5}v10M${cx + 10} ${cy - 5}h8M${cx + 10} ${cy + 5}h8" stroke-width=".9"/>${X.t(cx + 22, cy + 4, '10 mm', { s: 10 })}`;
        }
      }
      g += `<path d="M126 76L156 118" stroke-width=".8" stroke-dasharray="2 3"/>${X.t(150, 70, 'rainure (outil à rainurer)', { s: 10.5 })}`;
      return X.svg(g, { lab: 'Coupelle de Casagrande', h: 205 });
    }
    function rouleau(etat) {
      let g = `<rect x="20" y="150" width="320" height="16" stroke-width="1.4"/>${X.t(180, 184, 'plaque de verre (ou de marbre)', { a: 'middle', s: 11 })}`;
      g += `<path d="M80 102h48" stroke-width="6" stroke-opacity=".55"/>${X.t(134, 106, 'jauge Ø 3 mm', { s: 10.5 })}`;
      if (!etat) g += '<ellipse cx="180" cy="139" rx="22" ry="11" fill="currentColor" fill-opacity=".3" stroke-width="1.2"/>' + X.t(208, 143, 'boulette de pâte', { s: 11 });
      else if (etat === 'casse') {
        for (let i = 0; i < 6; i++) g += `<path d="M${84 + i * 34} 141h${22 - (i % 2) * 6}" stroke-width="9" stroke-opacity=".6"/>`;
        g += X.t(180, 126, 'se brise avant 3 mm : trop sec', { a: 'middle', s: 11, b: 1 });
      } else {
        g += '<path d="M80 141h200" stroke-width="6" stroke-opacity=".6" class="es-a-roll"/>';
        if (etat === 'fissure') for (let i = 0; i < 7; i++) g += `<path d="M${96 + i * 26} 136l3 5-3 5" stroke-width="1.1"/>`;
        g += X.t(180, 126, etat === 'fissure' ? 'fissures à Ø 3 mm : limite de plasticité' : 'Ø 3 mm sans fissure : trop humide', { a: 'middle', s: 11, b: 1 });
      }
      g += `<path d="M80 60v8M280 60v8M80 64h200" stroke-width=".9"/>${X.t(180, 56, 'environ 10 cm', { a: 'middle', s: 11 })}`;
      return X.svg(g, { lab: 'Rouleau de la limite de plasticité', h: 195 });
    }
    function tamisFin(label, eau) {
      let g = `<path d="M110 70h140l-12 40h-116z" stroke-width="1.6"/><path d="M124 104h112" stroke-width="1" stroke-dasharray="2 2"/>${X.t(260, 92, label, { s: 11 })}`;
      g += X.dots(130, 84, 100, 18, 26, 1.4);
      if (eau) g += X.arrow(150, 22, 160, 66, { w: 1 }) + X.arrow(180, 18, 180, 64, { w: 1 }) + X.arrow(210, 22, 200, 66, { w: 1 }) + X.t(214, 22, 'eau en pluie', { s: 10.5 });
      g += `<path d="M90 140v52h180v-52" stroke-width="1.6"/><rect x="91" y="160" width="178" height="31" ${X.wf} stroke="none"/>${X.dots(100, 166, 160, 22, 30, 0.8)}${X.t(180, 210, eau ? 'eau chargée de fines évacuée' : 'bac', { a: 'middle', s: 11 })}`;
      if (eau) g += X.arrow(180, 112, 180, 150, { w: 1 });
      return X.svg(g, { lab: 'Tamisage par voie humide', h: 220 });
    }
    function etuvePesee(on, txt, lab) {
      return X.svg(X.etuve(30, 50, on, 'étuve 105 °C') + X.tare(110, 100, true) + X.balance(250, 150, txt, { lab: lab || 'balance 0,01 g' }) + X.tare(250, 136, true), { lab: 'Étuve et balance', h: 200 });
    }

    // ---------------------------------------------------------------- Atterberg : définition
    const TOL_W = { abs: 0.05 };
    ESSAIS.push({
      k: 'atterberg', t: 'Limites d\'Atterberg', ch: [1], norme: 'NF P 94-051', famille: 'Identification des sols fins', lab: null,
      d: 'Limite de liquidité à la coupelle de Casagrande, limite de plasticité au rouleau, indice de plasticité, indice de consistance et place sur l\'abaque de Casagrande.',
      ico: '<path d="M10 46Q30 62 50 46" stroke-width="2"/><path d="M50 46l14-3" stroke-width="2"/><path d="M8 54h60" stroke-width="1.4"/><path d="M30 46v6" stroke-width="2"/><path d="M14 18h40" stroke-width="5" stroke-opacity=".55"/><path d="M20 15l2 3-2 3M30 15l2 3-2 3M40 15l2 3-2 3" stroke-width="1"/>',
      solTxt: () => 'sol fin prélevé sur le site',
      prep: {
        but: '<p>Identifier un <b>sol fin</b> et prévoir sa <b>sensibilité à l\'eau</b>. Les limites placent le sol sur l\'<b>abaque de Casagrande</b> (classification LPC : Ap, At, Lp, Lt) et dans les classes A1 à A4 du GTR. Comparées à la teneur en eau en place, elles disent si le sol est mou ou consistant (indice de consistance) : un I<sub>c</sub> d\'au moins 1 permet de réutiliser le sol en remblai (cours) ; un I<sub>c</sub> faible sous une fondation annonce un sol mou et compressible. Un I<sub>P</sub> élevé signale de forts retraits et gonflements (dallages, fondations superficielles).</p>',
        principe: '<p>La consistance d\'un sol fin varie avec sa teneur en eau : solide, plastique puis liquide (cours, § 6). Les limites d\'Atterberg sont deux teneurs en eau <b>conventionnelles</b>, mesurées sur la fraction qui passe au tamis de 0,4 mm, la seule sur laquelle l\'eau agit.</p><p><b>w<sub>L</sub></b> est la teneur en eau pour laquelle une rainure tracée dans la pâte placée dans la coupelle se referme sur 10 mm sous <b>25 chocs</b>. On ne tombe jamais pile sur 25 coups : on fait plusieurs points (N, w), qui s\'alignent sur une droite quand N est en échelle logarithmique, et on lit w à 25 coups. <b>w<sub>P</sub></b> est la teneur en eau à laquelle un rouleau de sol se fissure quand son diamètre atteint 3 mm. I<sub>P</sub> = w<sub>L</sub> − w<sub>P</sub> mesure l\'étendue du domaine plastique ; I<sub>c</sub> situe la teneur en eau naturelle entre les deux limites.</p>',
        grandeurs: [
          ['N', 'nombre de coups pour fermer la rainure sur 10 mm', 'coups', 1], ['m<sub>1</sub>, m<sub>2</sub>, m<sub>3</sub>', 'tare vide ; tare + sol humide ; tare + sol sec (après étuve)', 'g', 1],
          ['w', 'teneur en eau d\'un prélèvement, (m<sub>2</sub> − m<sub>3</sub>)/(m<sub>3</sub> − m<sub>1</sub>)', '%'], ['w<sub>nat</sub>', 'teneur en eau naturelle (sur l\'échantillon intact)', '%', 1],
          ['w<sub>L</sub>', 'limite de liquidité : w lue à 25 coups sur la droite w–log N', '%'], ['w<sub>P</sub>', 'limite de plasticité : moyenne des deux rouleaux', '%'],
          ['I<sub>P</sub>', 'indice de plasticité w<sub>L</sub> − w<sub>P</sub>', 'points de %'], ['I<sub>c</sub>', 'indice de consistance (w<sub>L</sub> − w<sub>nat</sub>)/I<sub>P</sub>', '—'],
        ],
        schema: () => coupelle({ pate: true, rain: 'ouverte' }),
        materiel: ['tamis de 0,4 mm et bac pour le tamisage par voie humide ;', 'appareil de Casagrande : coupelle montée sur charnière, came qui la soulève et la laisse retomber de 10 mm sur un socle normalisé, manivelle, compteur de coups ;', 'outil à rainurer normalisé (il donne la forme et la profondeur de la rainure) ;', 'plaque de verre ou de marbre pour malaxer et rouler, spatules, pissette d\'eau distillée ;', 'jauge de 3 mm (tige témoin) pour juger le diamètre du rouleau ;', 'tares numérotées, balance au centième de gramme, étuve à 105 °C, dessiccateur.'],
        echantillon: '<p>On travaille sur la <b>fraction 0/0,4 mm</b> (cours, § 6.1) obtenue par tamisage par voie humide, puis décantée ; il faut environ <b>200 g de particules solides</b> (TP de l\'université de M\'sila). Le sol n\'est pas séché à 105 °C avant l\'essai : un séchage poussé modifie les argiles et abaisse les limites ; s\'il faut sécher, on le fait à l\'air ou à basse température (50 °C dans ce TP). Une part de l\'échantillon intact sert à mesurer w<sub>nat</sub>.</p>',
      },
      sheet: {
        scal: [{ k: 'wnat', lab: 'Teneur en eau naturelle w<sub>nat</sub>', u: '%', dec: 1 }],
        tabs: [
          { id: 'wl', t: 'Limite de liquidité — coupelle de Casagrande', rowHead: 'Point', dyn: true, newRow: () => ({ N: '', m1: '', m2: '', m3: '' }),
            cols: [{ k: 'N', lab: 'N', u: 'coups', dec: 0 }, { k: 'm1', lab: 'm<sub>1</sub> tare', u: 'g' }, { k: 'm2', lab: 'm<sub>2</sub> humide', u: 'g' }, { k: 'm3', lab: 'm<sub>3</sub> sec', u: 'g' }, { k: 'w', lab: 'w', u: '%', calc: (r) => C.wDe(+r.m1, +r.m2, +r.m3) }] },
          { id: 'wp', t: 'Limite de plasticité — rouleau de 3 mm', rowHead: 'Essai', dyn: true, newRow: () => ({ m1: '', m2: '', m3: '' }),
            cols: [{ k: 'm1', lab: 'm<sub>1</sub> tare', u: 'g' }, { k: 'm2', lab: 'm<sub>2</sub> humide', u: 'g' }, { k: 'm3', lab: 'm<sub>3</sub> sec', u: 'g' }, { k: 'w', lab: 'w', u: '%', calc: (r) => C.wDe(+r.m1, +r.m2, +r.m3) }] },
        ],
      },
      blank: () => ({ scal: { wnat: '' }, tabs: { wl: [], wp: [] } }),
      mesInit: (d) => {
        const e = (n, o) => Array.from({ length: n }, () => Object.assign({}, o));
        if (!d.tabs.wl || !d.tabs.wl.length) d.tabs.wl = e(4, { N: '', m1: '', m2: '', m3: '' });
        if (!d.tabs.wp || !d.tabs.wp.length) d.tabs.wp = e(2, { m1: '', m2: '', m3: '' });
        return d;
      },
      gen: (R) => C.genAtt(R),
      calc: (d) => C.atterberg(d),
      steps: [
        {
          t: 'Préparer le sol : w naturelle et fraction 0/0,4 mm',
          faire: 'Pèse une part de l\'échantillon intact dans une tare, passe-la à l\'étuve à 105 °C et repèse : c\'est w<sub>nat</sub> (essai de teneur en eau). Tamise le reste par voie humide sur le tamis de 0,4 mm, recueille le passant dans un bac, laisse décanter et retire l\'eau claire. Garde environ 200 g de particules solides.',
          pourquoi: 'Seuls les éléments fins changent de consistance avec l\'eau (cours, § 6.1) : des grains plus gros gêneraient la rainure et le rouleau. w<sub>nat</sub> servira à calculer I<sub>c</sub>.',
          erreur: 'Sécher le sol à 105 °C avant l\'essai, ou garder des grains de plus de 0,4 mm.',
          acts: [
            { id: 'wnat', lab: 'Mesurer w<sub>nat</sub>', max: 1, run: (c) => { c.d.scal.wnat = c.T.wnat; return `Échantillon intact : w<sub>nat</sub> = ${f(c.T.wnat, 1)} % (inscrit dans la feuille).`; } },
            { id: 'tam', lab: 'Tamiser à 0,4 mm', max: 1, run: () => ({ h: 'Passant à 0,4 mm recueilli et décanté : la pâte est prête à être malaxée.', anim: 1 }) },
          ],
          scene: (c) => (c.n('tam') ? tamisFin('tamis 0,4 mm', true) : tamisFin('tamis 0,4 mm', false)),
        },
        {
          t: 'Malaxer la pâte',
          faire: 'Malaxe longuement la pâte sur la plaque avec la spatule, en ajoutant au besoin de l\'eau distillée par petites quantités, jusqu\'à une pâte homogène, sans grumeaux, un peu plus molle que la consistance de la limite de liquidité.',
          pourquoi: 'Une pâte hétérogène donne des points qui ne s\'alignent pas sur la droite w–log N. On part du côté humide pour faire ensuite les points en séchant progressivement.',
          erreur: 'Verser beaucoup d\'eau d\'un coup : la pâte devient trop liquide et la rainure se referme en quelques coups.',
          acts: [{ id: 'mal', lab: 'Malaxer 5 min', max: 1, run: (c) => { c.v.w = c.T.w0; c.v.N = null; return 'Pâte homogène, molle et collante.'; } }],
          scene: (c) => X.svg(`<rect x="30" y="150" width="300" height="16" stroke-width="1.4"/><path d="M110 150Q180 ${c.n('mal') ? 118 : 128} 250 150Z" fill="currentColor" fill-opacity=".3" stroke-width="1.2"/><g class="es-a-shake"><path d="M210 92L262 140" stroke-width="2.4"/><path d="M262 140l14 6-6-14z" fill="currentColor"/></g>${X.t(180, 186, 'plaque de verre', { a: 'middle', s: 11 })}${X.t(222, 82, 'spatule', { s: 11 })}`, { h: 200 }),
        },
        {
          t: 'Remplir la coupelle et tracer la rainure',
          faire: 'Étale la pâte dans la coupelle propre et sèche, en couches successives, sans emprisonner de bulles d\'air, avec une surface lisse. Trace la rainure dans l\'axe de la coupelle avec l\'outil à rainurer tenu perpendiculairement à la surface, d\'un seul mouvement, perpendiculairement à la charnière.',
          pourquoi: 'L\'outil normalisé fixe la forme de la rainure : avec la hauteur de chute de 10 mm et la cadence, c\'est ce qui rend l\'essai conventionnel et comparable d\'un laboratoire à l\'autre.',
          erreur: 'Laisser des bulles (la rainure se referme trop vite) ou une rainure qui arrache la pâte du fond.',
          acts: [{ id: 'rem', lab: 'Remplir et rainurer', max: 1, run: () => 'Rainure tracée : les deux lèvres sont nettes, le fond de la coupelle est visible.' }],
          scene: (c) => coupelle({ pate: c.n('rem') > 0, rain: c.n('rem') ? 'ouverte' : null }),
        },
        {
          t: 'Mesurer les points de la limite de liquidité',
          faire: 'Tourne la manivelle à la cadence régulière de <b>2 coups par seconde</b> et compte les coups jusqu\'à ce que les lèvres de la rainure se rejoignent sur <b>1 cm</b>. Si N est hors de <b>15 à 35</b>, le point n\'est pas valable : sèche la pâte en la malaxant à l\'air si N &lt; 15, ajoute un peu d\'eau si N &gt; 35, remplis et rainure de nouveau. Sinon prélève un peu de pâte de part et d\'autre de la fermeture dans une tare et pèse aussitôt (m<sub>1</sub>, m<sub>2</sub>). Fais <b>au moins quatre points</b> à des teneurs en eau différentes, de part et d\'autre de 25 coups.',
          pourquoi: 'La cadence et la chute fixent l\'énergie de chaque choc. La relation w–log N n\'est représentative que dans la plage 15–35 coups ; avec des points de part et d\'autre de 25 coups, on <b>interpole</b> w<sub>L</sub> au lieu de l\'extrapoler.',
          erreur: 'Compter une fermeture par glissement de toute la pâte sur la coupelle (elle doit se faire par affaissement de la pâte) ; tourner à cadence irrégulière ; laisser la pâte sécher avant la pesée.',
          acts: [
            { id: 'sec', lab: 'Sécher un peu', pri: false, count: false, run: (c) => { c.v.w -= c.T.s * c.R.r(0.08, 0.11); c.v.N = null; return 'Pâte malaxée à l\'air : elle est un peu plus ferme. Remplis et rainure de nouveau.'; } },
            { id: 'eau', lab: 'Ajouter de l\'eau', pri: false, count: false, run: (c) => { c.v.w += c.T.s * c.R.r(0.06, 0.09); c.v.N = null; return 'Quelques gouttes d\'eau distillée malaxées : la pâte est un peu plus molle.'; } },
            { id: 'coups', lab: 'Donner les coups', en: (c) => c.v.N === null || c.v.N === undefined, run: (c) => {
              const N = C.nCoups(c.T, c.v.w, c.R); c.v.N = N;
              if (N > 60) { c.v.N = null; return { h: 'Plus de 60 coups et la rainure ne se ferme pas : la pâte est bien trop sèche. Ajoute de l\'eau.', c: 'warn', anim: 1 }; }
              const hors = N < C.NMIN || N > C.NMAX;
              return { h: `La rainure se ferme sur 1 cm au <b>${N}<sup>e</sup> coup</b>.${hors ? ` Hors de la plage 15–35 : ${N < C.NMIN ? 'trop humide, sèche un peu' : 'trop sec, ajoute de l\'eau'} et recommence (un point hors plage n'est pas valable).` : ' Point valable : prélève et pèse.'}`, c: hors ? 'warn' : 'ok', anim: 1 };
            } },
            { id: 'pre', lab: 'Prélever et peser', en: (c) => isN(c.v.N) && (c.d.tabs.wl || []).length < 6, run: (c) => {
              const p = C.pesees(c.R, c.v.w, 9, 16);
              c.d.tabs.wl.push({ N: c.v.N, m1: p.m1, m2: p.m2, m3: '', _m3: p.m3 });
              const n = c.d.tabs.wl.length; c.v.N = null;
              return `Point ${n} : N = ${c.d.tabs.wl[n - 1].N}, m<sub>1</sub> = ${f(p.m1, 2)} g, m<sub>2</sub> = ${f(p.m2, 2)} g. La tare attend l'étuve.${n < 4 ? ' Change la teneur en eau pour le point suivant.' : ''}`;
            } },
          ],
          done: (c) => (c.d.tabs.wl || []).length >= 4,
          state: (c) => { const L = c.d.tabs.wl || []; const v = L.filter((r) => r.N >= C.NMIN && r.N <= C.NMAX).length; return `Points prélevés : ${L.length} (dont ${v} dans la plage 15–35). Il en faut au moins 4.`; },
          scene: (c) => coupelle({ pate: true, rain: isN(c.v.N) ? 'fermee' : 'ouverte', N: c.v.N }),
        },
        {
          t: 'Mesurer la limite de plasticité au rouleau',
          faire: 'Prends une boulette de pâte un peu plus sèche et roule-la sous la paume sur la plaque pour former un fil d\'environ 10 cm. Amincis-le jusqu\'à <b>3 mm ± 0,5 mm</b>. S\'il atteint 3 mm sans se fissurer, il est trop humide : refais une boulette, malaxe pour sécher et recommence. La limite est atteinte quand le fil <b>se fissure au moment où il atteint 3 mm</b>. Mets alors les fragments dans une tare et pèse. Fais un <b>second essai</b> sur une nouvelle boulette.',
          pourquoi: 'Le fil se fissure quand le sol quitte l\'état plastique pour l\'état solide. Deux essais donnent une moyenne et un contrôle de répétabilité.',
          erreur: 'Rouler du bout des doigts (diamètre irrégulier), appuyer trop fort (fissures mécaniques), obtenir un fil creux, ou prélever un fil qui s\'est brisé bien avant 3 mm (trop sec).',
          acts: [
            { id: 'roul', lab: 'Rouler un fil', run: (c) => {
              if (!isN(c.v.wp)) c.v.wp = c.T.wP + c.R.r(2.5, 4.5);
              else c.v.wp -= c.R.r(0.6, 1.1);
              const e = C.etatFil(c.T, c.v.wp); c.v.fil = e;
              return { h: e === 'lisse' ? 'Le fil atteint 3 mm sans fissure : encore trop humide. Refais une boulette et roule de nouveau.' : e === 'fissure' ? 'Le fil se fissure en tronçons au moment où il atteint 3 mm : <b>limite atteinte</b>, prélève.' : 'Le fil se brise avant d\'atteindre 3 mm : trop sec. Ré-humidifie la boulette.', c: e === 'fissure' ? 'ok' : 'warn', anim: 1 };
            } },
            { id: 'rehu', lab: 'Ré-humidifier', pri: false, count: false, en: (c) => c.v.fil === 'casse', run: (c) => { c.v.wp += c.R.r(1.5, 2.5); c.v.fil = null; return 'Boulette ré-humidifiée et malaxée.'; } },
            { id: 'prp', lab: 'Prélever et peser', en: (c) => c.v.fil === 'fissure' && (c.d.tabs.wp || []).length < 2, run: (c) => {
              const p = C.pesees(c.R, c.v.wp, 4, 7);
              c.d.tabs.wp.push({ m1: p.m1, m2: p.m2, m3: '', _m3: p.m3 });
              c.v.wp = null; c.v.fil = null;
              return `Essai ${c.d.tabs.wp.length} : m<sub>1</sub> = ${f(p.m1, 2)} g, m<sub>2</sub> = ${f(p.m2, 2)} g.${c.d.tabs.wp.length < 2 ? ' Prends une nouvelle boulette pour le second essai.' : ''}`;
            } },
          ],
          done: (c) => (c.d.tabs.wp || []).length >= 2,
          state: (c) => `Essais de rouleau prélevés : ${(c.d.tabs.wp || []).length}/2.`,
          scene: (c) => rouleau(c.v.fil),
        },
        {
          t: 'Étuver et peser les prélèvements secs',
          faire: 'Place toutes les tares à l\'étuve à 105 °C jusqu\'à masse constante (en pratique une nuit : valeur usuelle), laisse-les refroidir au dessiccateur puis pèse chaque tare avec le sol sec : m<sub>3</sub>.',
          pourquoi: 'La teneur en eau est le rapport de la masse d\'eau évaporée à la masse de sol sec (cours, § 2.3.1) ; il faut donc la masse sèche de chaque prélèvement.',
          erreur: 'Peser les tares chaudes (courants d\'air, reprise d\'humidité) ou confondre deux tares.',
          acts: [{ id: 'etu', lab: 'Étuver puis peser', max: 1, run: (c) => {
            for (const r of [...c.d.tabs.wl, ...c.d.tabs.wp]) { r.m3 = r._m3; delete r._m3; }
            return { h: 'Masses sèches m<sub>3</sub> inscrites dans la feuille. Passe à l\'onglet Calculer.', c: 'ok', anim: 1 };
          } }],
          scene: (c) => etuvePesee(!c.n('etu'), c.n('etu') ? 'm₃' : '— g'),
        },
      ],
      inputs: (R, d) => {
        const L = [];
        const p0 = R.pts[0];
        if (p0) {
          const r = d.tabs.wl[p0.i];
          L.push({ k: 'w1', lab: `Teneur en eau du point 1 (N = ${f(p0.N, 0)})`, u: '%', tol: TOL_W, val: p0.w, ref: 'Cours, partie 1°, § 2.3.1 (formulaire ch. 1, F9)',
            how: [`w = \\dfrac{m_2 - m_3}{m_3 - m_1}\\times 100 = \\dfrac{${k(+r.m2, 2)} - ${k(+r.m3, 2)}}{${k(+r.m3, 2)} - ${k(+r.m1, 2)}}\\times100 = ${k(p0.w, 2)}\\ \\%`] });
        }
        const F = R.fit;
        L.push({ k: 'wL', lab: 'Limite de liquidité w<sub>L</sub>', u: '%', tol: { abs: 1 }, tolWhy: 'droite tracée au jugé', val: F ? R.wL : NaN, na: 'Il faut au moins deux points complets (N, m₁, m₂, m₃).', ref: 'Cours, partie 1°, § 6.1.1 (formulaire ch. 1, définition de w<sub>L</sub>) ; droite des moindres carrés (étape ajoutée)',
          how: F ? [
            `<p>Points utilisés : ${R.used.length === R.pts.length ? 'tous' : `les ${R.used.length} points de N compris entre 15 et 35`}. On pose x = log<sub>10</sub> N.</p>`,
            `<div class="tbl"><table class="es-t"><thead><tr><th>N</th><th>x = log N</th><th>w (%)</th></tr></thead><tbody>${R.used.map((p) => `<tr><td>${f(p.N, 0)}</td><td>${f(Math.log10(p.N), 4)}</td><td>${f(p.w, 2)}</td></tr>`).join('')}</tbody></table></div>`,
            `\\bar x = ${k(F.mx, 4)} \\qquad \\bar w = ${k(F.my, 3)}\\ \\%`,
            `b = \\dfrac{\\sum (x_i - \\bar x)(w_i - \\bar w)}{\\sum (x_i - \\bar x)^2} = \\dfrac{${k(F.sxy, 4)}}{${k(F.sxx, 5)}} = ${k(F.b, 3)}\\ \\%\\ \\text{par décade}`,
            `w_L = \\bar w + b\\,(\\log_{10}25 - \\bar x)`,
            `w_L = ${k(F.my, 3)} + (${k(F.b, 3)})\\times(${k(Math.log10(25), 4)} - ${k(F.mx, 4)}) = ${k(R.wL, 2)}\\ \\%`,
            '<p class="mut">Sur la copie, on trace la droite au jugé sur le graphique semi-logarithmique (onglet Interpréter) et on lit w à 25 coups ; le cours arrondit souvent w<sub>L</sub> à l\'entier.</p>',
          ] : [] });
        L.push({ k: 'wP', lab: 'Limite de plasticité w<sub>P</sub> (moyenne des essais)', u: '%', tol: { abs: 0.1 }, val: R.wps.length ? R.wP : NaN, na: 'Aucun essai de rouleau complet.', ref: 'Cours, partie 1°, § 6.1.2',
          how: [`w_P = \\dfrac{${R.wps.map((w) => k(w, 2)).join(' + ')}}{${R.wps.length}} = ${k(R.wP, 2)}\\ \\%`] });
        L.push({ k: 'Ip', lab: 'Indice de plasticité I<sub>P</sub>', u: '%', tol: { abs: 1.1 }, tolWhy: 'suit la lecture de w<sub>L</sub>', val: R.Ip, na: 'w<sub>L</sub> ou w<sub>P</sub> manquant.', ref: 'Cours, partie 1°, § 6.1.3 (formulaire ch. 1, F21)',
          how: [`I_P = w_L - w_P = ${k(R.wL, 2)} - ${k(R.wP, 2)} = ${k(R.Ip, 2)}`] });
        L.push({ k: 'Ic', lab: 'Indice de consistance I<sub>c</sub>', u: '', tol: { abs: 0.06 }, val: R.Ic, na: 'Il faut w<sub>nat</sub> et I<sub>P</sub> &gt; 0.', ref: 'Cours, partie 1°, § 6.1.4 (formulaire ch. 1, F22)',
          how: [`I_c = \\dfrac{w_L - w_{nat}}{I_P} = \\dfrac{${k(R.wL, 2)} - ${k(R.wnat, 2)}}{${k(R.Ip, 2)}} = ${k(R.Ic, 3)}`] });
        L.push({ k: 'cl', lab: 'Classe LPC (abaque de Casagrande)', type: 'choice', opts: ['Ap', 'At', 'Lp', 'Lt'], val: R.cl ? R.cl.s : null, na: 'w<sub>L</sub> et I<sub>P</sub> nécessaires.', ref: 'Cours, partie 1°, § 8.2.2 (formulaire ch. 1, F29)',
          how: R.cl ? [`I_{P,A} = \\max\\big(7 ;\\ 0{,}73\\,(w_L - 20)\\big) = \\max\\big(7 ;\\ 0{,}73\\,(${k(R.wL, 2)} - 20)\\big) = ${k(R.A, 2)}`, `<p>I<sub>P</sub> = ${f(R.Ip, 2)} ${R.Ip > R.A ? '&gt;' : '≤'} ${f(R.A, 2)} : point ${R.Ip > R.A ? 'au-dessus' : 'au-dessous'} de la ligne A (${R.Ip > R.A ? 'argile' : 'limon'}) ; w<sub>L</sub> ${R.wL >= 50 ? '≥' : '&lt;'} 50 : ${R.wL >= 50 ? 'très' : 'peu'} plastique → <b>${R.cl.s}</b>, ${R.cl.n}.</p>`] : [] });
        return L;
      },
      interp: (R) => {
        if (!R.fit) return '<p class="empty">Réalise l\'essai (ou saisis tes mesures) pour tracer les courbes.</p>';
        let h = '<h2>Droite de liquidité</h2>';
        const Ns = R.pts.map((p) => p.N), ws = R.pts.map((p) => p.w).concat([R.wL]);
        const x0 = Math.min(10, ...Ns), x1 = Math.max(50, ...Ns);
        const lo = Math.floor(Math.min(...ws) - 1), hi = Math.ceil(Math.max(...ws) + 1);
        h += figBox({ type: 'courbe', titre: 'w en fonction de log N', x: { titre: 'Nombre de coups N (échelle log)', log: true, min: x0, max: x1 }, y: { titre: 'Teneur en eau w (%)', min: lo, max: hi },
          series: [{ nom: 'Droite ajustée', points: [[x0, R.fit.at(x0)], [x1, R.fit.at(x1)]], marques: false }, { nom: 'Points de 15 à 35 coups', points: R.pts.filter((p) => p.N >= C.NMIN && p.N <= C.NMAX).map((p) => [p.N, p.w]), trait: false }, ...(R.horsPlage.length ? [{ nom: 'Hors plage', points: R.horsPlage.map((p) => [p.N, p.w]), trait: false }] : [])],
          verticales: [{ x: 15, txt: '15' }, { x: 35, txt: '35' }], reperes: [{ x: 25, y: R.wL, txt: `wL = ${f(R.wL, 1)} %` }] });
        if (isN(R.Ip)) {
          const xm = Math.max(100, Math.ceil((R.wL + 10) / 10) * 10), ym = Math.max(60, Math.ceil((R.Ip + 10) / 10) * 10);
          h += '<h2>Abaque de Casagrande</h2>' + figBox({ type: 'courbe', titre: 'Abaque de plasticité (classification LPC)', x: { titre: 'Limite de liquidité wL (%)', min: 0, max: xm }, y: { titre: 'Indice de plasticité IP (%)', min: 0, max: ym },
            series: [{ nom: 'Ligne A : IP = 0,73 (wL − 20)', points: [[20, 7], [29.59, 7], [xm, 0.73 * (xm - 20)]], marques: false }],
            verticales: [{ x: 50, txt: 'wL = 50' }], reperes: [{ x: R.wL, y: R.Ip, txt: R.cl ? R.cl.s : '' }] });
        }
        h += `<div class="kvs kvs-c">${bigVal('w<sub>L</sub>', f(R.wL, 1), '%', 'kv-b')}${bigVal('w<sub>P</sub>', f(R.wP, 1), '%', 'kv-b')}${bigVal('I<sub>P</sub>', f(R.Ip, 1), '', 'kv-b')}${bigVal('I<sub>c</sub>', isN(R.Ic) ? f(R.Ic, 2) : '—', '', 'kv-b')}${bigVal('Classe LPC', R.cl ? R.cl.s : '—', '', 'kv-b')}</div>`;
        const o = [];
        if (R.cl) o.push(`<b>${R.cl.s}</b> : ${R.cl.n}. Ligne A à w<sub>L</sub> = ${f(R.wL, 1)} % : I<sub>P,A</sub> = ${f(R.A, 1)}.`);
        if (isN(R.Ip)) o.push(`I<sub>P</sub> = ${f(R.Ip, 1)} : sol <b>${R.etatIp}</b> (cours, § 6.1.3). ${R.Ip >= 15 ? 'Retrait et gonflement marqués avec les variations de teneur en eau.' : 'Faible plage plastique : la consistance bascule vite quand w change.'}`);
        if (isN(R.Ic)) o.push(`I<sub>c</sub> = ${f(R.Ic, 2)} : sol <b>${R.etatIc}</b> en place (formulaire ch. 1, § 5.7). ${R.Ic >= 1 ? 'Avec I<sub>c</sub> ≥ 1, le cours admet sa réutilisation en remblai.' : 'I<sub>c</sub> &lt; 1 : trop humide pour être réutilisé tel quel en remblai (aération, traitement à la chaux : voir GTR).'}`);
        if (isN(R.Ip)) o.push(`GTR (si plus de 35 % passent à 80 µm) : classe <b>${R.Ip <= 12 ? 'A1' : R.Ip <= 25 ? 'A2' : R.Ip <= 40 ? 'A3' : 'A4'}</b> d'après I<sub>P</sub> (polycopié 2026-2027, § 1.5).`);
        return h + `<div class="lab-obs"><div class="lab-obs-h">Conclusion</div>${o.map((x) => `<p>${x}</p>`).join('')}</div>`;
      },
      checks: (R, d) => {
        const L = [];
        const bad = [...(d.tabs.wl || []).map((r, i) => ['point', i, r]), ...(d.tabs.wp || []).map((r, i) => ['rouleau', i, r])].filter(([, , r]) => r.m3 !== '' && r.m3 !== undefined && !isN(C.wDe(+r.m1, +r.m2, +r.m3)));
        L.push(bad.length ? { s: 'ko', t: 'Pesées cohérentes', why: `Pesées impossibles (il faut m<sub>1</sub> &lt; m<sub>3</sub> ≤ m<sub>2</sub>) : ${bad.map(([t, i]) => `${t} ${i + 1}`).join(', ')}. Vérifie l'ordre des masses ou une tare mal relevée.` } : { s: 'ok', t: 'Pesées cohérentes', why: 'Pour chaque tare, m<sub>1</sub> &lt; m<sub>3</sub> ≤ m<sub>2</sub> : la masse sèche est positive et l\'eau évaporée aussi.' });
        L.push(R.horsPlage.length ? { s: 'ko', t: 'Nombre de coups dans la plage 15–35', why: `Point(s) hors plage : ${R.horsPlage.map((p) => `n° ${p.i + 1} (N = ${f(p.N, 0)})`).join(', ')}. La norme ne poursuit l'essai que pour 15 ≤ N ≤ 35 : ${R.used === R.pts ? 'trop peu de points valables, ils ont été gardés pour la droite' : 'ils sont exclus de la droite'}. Refais-les en ajustant la teneur en eau.` } : { s: R.pts.length ? 'ok' : 'na', t: 'Nombre de coups dans la plage 15–35', why: R.pts.length ? 'Tous les points ont 15 ≤ N ≤ 35, la plage où la relation w–log N est utilisée (NF P 94-051, TP lus).' : 'Pas encore de point.' });
        const nU = R.pts.filter((p) => p.N >= C.NMIN && p.N <= C.NMAX).length;
        L.push({ s: nU >= 4 ? 'ok' : 'ko', t: 'Au moins quatre points', why: `${nU} point(s) valable(s). L'opération est faite au moins quatre fois à des teneurs en eau différentes : avec moins, une erreur sur un point n'est pas détectable.` });
        if (R.used.length >= 2) {
          const Nu = R.used.map((p) => p.N), mn = Math.min(...Nu), mx = Math.max(...Nu);
          const enc = mn < 25 && mx > 25;
          L.push({ s: enc && mx / mn >= 1.5 ? 'ok' : 'warn', t: 'Points répartis autour de 25 coups', why: enc ? `N de ${f(mn, 0)} à ${f(mx, 0)} : 25 coups est encadré${mx / mn >= 1.5 ? ', et l\'étendue suffit pour fixer la pente' : ' mais les points sont trop serrés (rapport N<sub>max</sub>/N<sub>min</sub> &lt; 1,5, valeur usuelle) : la pente est mal définie'}.` : `Tous les points sont du même côté de 25 coups (N de ${f(mn, 0)} à ${f(mx, 0)}) : w<sub>L</sub> est extrapolé, donc peu fiable.` });
        }
        if (R.fit) {
          const e = Math.max(...R.fit.res.map(Math.abs));
          if (R.fit.b >= 0) L.push({ s: 'ko', t: 'Sens de la droite', why: 'La teneur en eau augmente avec N : c\'est impossible (une pâte plus sèche demande plus de coups). Cherche une inversion de pesées ou de numéros de tare.' });
          L.push({ s: e <= 1 ? 'ok' : e <= 2 ? 'warn' : 'ko', t: 'Alignement en log N', why: `Écart maximal d'un point à la droite : ${f(e, 2)} point de teneur en eau (R² = ${f(R.fit.r2, 3)}). Seuils de l'appli (valeurs usuelles, pas de valeur normative trouvée) : ≤ 1 bon, ≤ 2 à surveiller, au-delà un point est faux (pâte hétérogène, pesée, comptage).` });
        }
        if (R.wps.length >= 2) { const e = Math.max(...R.wps) - Math.min(...R.wps); L.push({ s: e <= 2 ? 'ok' : 'warn', t: 'Répétabilité des deux mesures de w<sub>P</sub>', why: `Écart entre essais : ${f(e, 2)} point. Seuil de l'appli : 2 points (valeur usuelle, la norme n'a pas pu être lue) ; au-delà, refais un troisième rouleau.` }); }
        else L.push({ s: 'warn', t: 'Répétabilité des deux mesures de w<sub>P</sub>', why: `${R.wps.length} essai complet : la norme en demande deux (second essai sur une nouvelle boulette).` });
        if (isN(R.wL) && isN(R.wP)) L.push(R.wP < R.wL ? { s: 'ok', t: 'Cohérence w<sub>P</sub> &lt; w<sub>L</sub>', why: `w<sub>P</sub> = ${f(R.wP, 1)} % &lt; w<sub>L</sub> = ${f(R.wL, 1)} % : le domaine plastique existe.` } : { s: 'ko', t: 'Cohérence w<sub>P</sub> &lt; w<sub>L</sub>', why: 'w<sub>P</sub> ≥ w<sub>L</sub> : impossible pour un sol plastique ; soit le sol est non plastique (NP), soit une mesure est fausse.' });
        if (R.cl) { const dA = R.Ip - R.A; L.push({ s: Math.abs(dA) < 2 ? 'warn' : 'ok', t: 'Position sur l\'abaque', why: `Le point est à ${f(Math.abs(dA), 1)} point ${dA > 0 ? 'au-dessus' : 'au-dessous'} de la ligne A${Math.abs(R.wL - 50) < 3 ? ' et près de w<sub>L</sub> = 50' : ''}. ${Math.abs(dA) < 2 ? 'Si près de la frontière, la classe dépend de l\'incertitude de mesure : confirme par la valeur au bleu (VBS).' : 'Classe nette.'}` }); }
        if (isN(R.Ic)) L.push({ s: R.wnat >= R.wP - 2 && R.wnat <= R.wL + 2 ? 'ok' : 'warn', t: 'w<sub>nat</sub> entre les limites', why: `Habituellement w<sub>P</sub> &lt; w<sub>nat</sub> &lt; w<sub>L</sub> (cours, § 6.1.3) ; ici I<sub>c</sub> = ${f(R.Ic, 2)}. ${R.wnat > R.wL + 2 ? 'Sol plus humide que sa limite de liquidité : vérifie w<sub>nat</sub> (vase, sol remanié ?).' : R.wnat < R.wP - 2 ? 'Sol plus sec que sa limite de plasticité : possible en climat sec, à vérifier.' : 'Valeur plausible.'}` });
        return L;
      },
      comprendre: {
        points: [
          'w<sub>L</sub> et w<sub>P</sub> sont des teneurs en eau <b>conventionnelles</b> : elles n\'ont de sens que si l\'on respecte la fraction (0/0,4 mm), l\'appareil, la chute de 10 mm, la cadence de 2 coups/s et la fermeture sur 1 cm.',
          'w<sub>L</sub> se lit à 25 coups sur la droite w–log N tracée avec au moins quatre points entre 15 et 35 coups, de part et d\'autre de 25.',
          'Plus la pâte est humide, moins il faut de coups : la droite descend quand N augmente.',
          'w<sub>P</sub> est la moyenne de deux rouleaux qui se fissurent à 3 mm ; un fil lisse à 3 mm est trop humide, un fil qui se brise avant est trop sec.',
          'Toutes les teneurs en eau se calculent sur la <b>masse sèche</b> : w = (m<sub>2</sub> − m<sub>3</sub>)/(m<sub>3</sub> − m<sub>1</sub>).',
          'I<sub>P</sub> et w<sub>L</sub> placent le sol sur l\'abaque (ligne A : argile au-dessus, limon au-dessous ; w<sub>L</sub> = 50 sépare peu et très plastique).',
          'I<sub>c</sub> compare le sol en place aux limites : c\'est lui qui dit si le sol est mou ou consistant aujourd\'hui.',
        ],
        erreurs: [
          ['Hauteur de chute supérieure à 10 mm (coupelle mal réglée)', 'Chocs plus forts : la rainure se ferme en moins de coups, la droite descend, w<sub>L</sub> est <b>sous-estimé</b>.'],
          ['Pâte qui sèche entre le comptage et la pesée', 'w mesuré trop faible pour le N noté : w<sub>L</sub> sous-estimé.'],
          ['Sol séché à l\'étuve avant l\'essai', 'Les argiles sont modifiées : w<sub>L</sub> et I<sub>P</sub> sont en général abaissés.'],
          ['Grains de plus de 0,4 mm laissés dans la pâte', 'Rainure qui se ferme mal et limites faussées (dilution des fines : limites abaissées).'],
          ['Rouleau trop pressé ou roulé du bout des doigts', 'Fissures prématurées alors que le fil est encore humide : w<sub>P</sub> <b>surestimé</b>, I<sub>P</sub> sous-estimé.'],
          ['Tares pesées chaudes', 'm<sub>3</sub> faussé (en général trop faible par convection) : w surestimé.'],
          ['Extrapoler w<sub>L</sub> avec des points tous au-dessous de 25 coups', 'Erreur sur la pente amplifiée ; w<sub>L</sub> peu fiable, dans un sens ou dans l\'autre.'],
        ],
        oral: [
          ['Pourquoi trace-t-on w en fonction de log N et non de N ?', 'Parce que, dans la plage 15–35 coups, les points (log N, w) s\'alignent : on peut alors interpoler w à 25 coups avec une droite au lieu d\'une courbe.'],
          ['Pourquoi les limites se mesurent-elles sur la fraction 0/0,4 mm ?', 'Parce que seuls les éléments fins voient leur consistance changer avec l\'eau ; les grains plus gros sont inertes et gêneraient la rainure et le rouleau (cours, § 6.1).'],
          ['Un sol a w<sub>L</sub> = 60 et w<sub>P</sub> = 25. Où est-il sur l\'abaque ?', 'I<sub>P</sub> = 35 ; ligne A : 0,73 × 40 = 29,2. Le point est au-dessus et w<sub>L</sub> &gt; 50 : argile très plastique, At.'],
          ['Que vaut I<sub>c</sub> si w<sub>nat</sub> = w<sub>L</sub> ? et si w<sub>nat</sub> = w<sub>P</sub> ?', 'I<sub>c</sub> = 0 (limite de l\'état liquide) ; I<sub>c</sub> = 1 (limite de l\'état solide).'],
          ['Que faire d\'un point à 40 coups ?', 'Il est hors plage : on ajoute un peu d\'eau, on remalaxe, on remplit et on rainure de nouveau ; le point n\'entre pas dans la droite.'],
        ],
        quiz: [
          { q: 'La rainure se ferme au 42<sup>e</sup> coup. Que fais-tu ?', c: ['Je garde le point, il servira à la droite', 'J\'ajoute un peu d\'eau, je remalaxe et je recommence', 'Je laisse sécher la pâte et je recommence', 'Je compte 25 coups et je mesure l\'ouverture restante'], b: 1, x: 'N &gt; 35 : la pâte est trop sèche et le point est hors de la plage normée 15–35. On ajoute de l\'eau pour diminuer le nombre de coups.' },
          { q: 'La coupelle est réglée avec une chute de 12 mm au lieu de 10 mm. w<sub>L</sub> mesuré est…', c: ['surestimé', 'sous-estimé', 'inchangé, seule la cadence compte'], b: 1, x: 'Chaque choc est plus énergique : à teneur en eau égale, la rainure se ferme en moins de coups. La droite w–log N descend et w lu à 25 coups est plus faible.' },
          { q: 'w<sub>L</sub> = 45 %, w<sub>P</sub> = 25 %, w<sub>nat</sub> = 38 %. I<sub>c</sub> vaut…', c: ['0,35 : sol mou', '0,65 : sol mi-consistant', '1,90 : sol solide', '−0,35 : sol liquide'], b: 0, x: 'I<sub>c</sub> = (45 − 38)/(45 − 25) = 7/20 = 0,35, entre 0,25 et 0,50 : sol mou (formulaire ch. 1, § 5.7).' },
          { q: 'w<sub>L</sub> = 45 % et I<sub>P</sub> = 20. Classe LPC ?', c: ['Lp', 'Ap', 'At', 'Lt'], b: 1, x: 'Ligne A : 0,73 × (45 − 20) = 18,25 &lt; 20 : point au-dessus, argile ; w<sub>L</sub> &lt; 50 : peu plastique, Ap.' },
          { q: 'Le fil de la limite de plasticité atteint 3 mm sans se fissurer. Il faut…', c: ['prélever, la limite est atteinte', 'ajouter de l\'eau', 'refaire une boulette et la malaxer pour la sécher, puis rouler de nouveau', 'rouler jusqu\'à 1 mm'], b: 2, x: 'Un fil lisse à 3 mm est encore plastique, donc trop humide. On le sèche en le malaxant et on recommence jusqu\'à ce qu\'il se fissure à 3 mm.' },
        ],
      },
      sources: [
        SRC_COURS1,
        { t: 'Université Mohamed Boudiaf de M\'sila, Département de génie civil — TP de mécanique des sols, « Limites d\'Atterberg (NF P 94-051) »', u: 'https://elearning.univ-msila.dz/moodle/mod/resource/view.php?id=159310', note: 'Lu : fraction < 400 µm, environ 200 g de particules solides, 2 chocs par seconde, chute de 10 mm, 15 < N < 35, 4 à 5 essais, fermeture sur 1 cm, w<sub>L</sub> lue à 25 coups sur w = f(log N), rouleau de 3 mm, étuve à 50 °C pour la préparation.' },
        { t: 'Université Constantine 1 (UMC), Faculté des sciences de la technologie — Polycopié de TP de mécanique des sols (tp_mds.pdf)', u: 'https://fac.umc.edu.dz/fstech/TRONC/tp_mds.pdf', note: 'Lu : cadence de 2 coups par seconde, essai poursuivi seulement si 15 ≤ N ≤ 35 (sécher si N &lt; 15, ajouter de l\'eau si N &gt; 35), au moins quatre fois, fermeture par affaissement et non par glissement, rouleau d\'environ 10 cm, non creux, fissuré à 3 mm ± 0,5 mm, deux essais de w<sub>P</sub>.' },
        { t: 'Valeurs usuelles de l\'appli (non normatives)', note: 'Seuils d\'alignement (1 et 2 points de w), de répétabilité de w<sub>P</sub> (2 points), d\'étendue des N (rapport 1,5) et durée d\'étuvage « une nuit » : choix pédagogiques signalés comme tels, la norme payante n\'ayant pas pu être lue.' },
      ],
    });

    // ---------------------------------------------------------------- scènes : tamisage
    function colonne(sv, masses, o = {}) {
      const n = sv.length, top = 26, hh = Math.min(19, 190 / (n + 1)), x = 126, w = 112;
      const mx = masses ? Math.max(1, ...masses) : 1;
      let g = `<rect x="${x - 2}" y="${top - 8}" width="${w + 4}" height="7" rx="2" stroke-width="1.3"/>${X.t(x + w + 10, top - 2, 'couvercle', { s: 10 })}`;
      for (let i = 0; i <= n; i++) {
        const y = top + i * hh, fond = i === n;
        g += `<rect x="${x}" y="${y}" width="${w}" height="${hh - 2}" stroke-width="1.2"/>`;
        if (!fond) g += `<path d="M${x + 3} ${y + hh - 4}h${w - 6}" stroke-width=".7" stroke-dasharray="1.5 2"/>`;
        if (masses) { const hm = Math.max(0, (masses[i] / mx) * (hh - 6)); if (hm > 0.3) g += `<rect x="${x + 4}" y="${(y + hh - 4 - hm).toFixed(1)}" width="${w - 8}" height="${hm.toFixed(1)}" fill="currentColor" fill-opacity=".35" stroke="none"/>`; }
        g += X.t(x + w + 10, y + hh - 4, fond ? 'fond' : `${f(sv[i], 3)} mm`, { s: 10.5 });
        if (masses && o.lab) g += X.t(x - 8, y + hh - 4, `${f(masses[i], 1)} g`, { s: 10.5, a: 'end' });
      }
      const yb = top + (n + 1) * hh;
      const col = o.shake ? `<g class="es-a-shake">${g}</g>` : g;
      return X.svg(col + `<rect x="${x - 20}" y="${yb + 2}" width="${w + 40}" height="16" rx="3" stroke-width="1.5"/>${X.t(x + w / 2, yb + 14, o.shake ? 'tamiseuse en marche' : 'tamiseuse', { a: 'middle', s: 10.5 })}`, { lab: 'Colonne de tamis', h: yb + 26 });
    }
    function lavage(on) {
      let g = `<path d="M120 50h120l-8 26h-104z" stroke-width="1.5"/>${X.t(248, 66, 'tamis 2 mm (protection)', { s: 10.5 })}<path d="M124 84h112l-8 26h-96z" stroke-width="1.6"/><path d="M134 106h92" stroke-width=".9" stroke-dasharray="1.5 2"/>${X.t(244, 100, 'tamis 80 µm', { s: 10.5 })}`;
      g += X.dots(140, 56, 80, 16, 14, 2) + X.dots(140, 90, 80, 14, 24, 1.1);
      if (on) g += X.arrow(160, 8, 168, 46, { w: 1 }) + X.arrow(190, 4, 190, 46, { w: 1 }) + X.arrow(220, 8, 212, 46, { w: 1 }) + X.arrow(180, 114, 180, 148, { w: 1 }) + X.t(226, 18, 'eau en pluie', { s: 10.5 });
      g += `<path d="M100 146v46h160v-46" stroke-width="1.5"/><rect x="101" y="164" width="158" height="27" ${X.wf} stroke="none"/>${on ? X.dots(110, 168, 140, 20, 24, 0.8) : ''}${X.t(180, 210, on ? 'eau trouble : fines < 80 µm entraînées' : 'bac de récupération', { a: 'middle', s: 10.5 })}`;
      return X.svg(g, { lab: 'Lavage sur le tamis de 80 µm', h: 218 });
    }
    const tamDone = (d) => (d.tabs.tam || []).length > 0;
    // ---------------------------------------------------------------- tamisage : définition
    ESSAIS.push({
      k: 'tamisage', t: 'Analyse granulométrique par tamisage', ch: [1], norme: 'NF P 94-056', famille: 'Identification des sols grenus', lab: 'granulo',
      d: 'Tamisage à sec après lavage : pesées des refus, refus cumulés, tamisats, courbe granulométrique, D10, D30, D60, Cu, Cc, passant à 80 µm et classe LPC.',
      ico: '<rect x="22" y="6" width="36" height="9" stroke-width="1.5"/><rect x="22" y="17" width="36" height="9" stroke-width="1.5"/><rect x="22" y="28" width="36" height="9" stroke-width="1.5"/><rect x="22" y="39" width="36" height="9" stroke-width="1.5"/><path d="M14 52h52" stroke-width="2"/><circle cx="32" cy="12" r="1.6" fill="currentColor"/><circle cx="44" cy="23" r="1.2" fill="currentColor"/><circle cx="36" cy="34" r=".9" fill="currentColor"/>',
      solTxt: (T) => `sol grenu, D<sub>max</sub> estimé ${f(T.Dmax, 1)} mm`.replace(/<[^>]+>/g, ''),
      prep: {
        but: '<p>Connaître la <b>répartition des grains</b> par taille d\'un sol grenu (cours, § 3.3.1). La courbe donne les diamètres D<sub>10</sub>, D<sub>30</sub>, D<sub>60</sub>, les coefficients C<sub>u</sub> et C<sub>c</sub>, le passant à 80 µm et D<sub>max</sub> : de quoi classer le sol (LPC : Gb, Gm, Sb, Sm, GL, SA… ; GTR : classes B, D), juger s\'il se <b>compactera</b> bien (un sol bien gradué donne un matériau plus dense), choisir un matériau de remblai, de couche de forme ou de <b>filtre</b> et de drain, et décider s\'il faut une sédimentométrie (fines).</p>',
        principe: '<p>On fait passer l\'échantillon <b>sec</b> à travers une colonne de tamis à mailles carrées d\'ouvertures décroissantes et on pèse ce qui reste sur chaque tamis : le <b>refus</b>. Avant, on <b>lave</b> l\'échantillon sur le tamis de 80 µm : les fines collées aux grains partiraient sinon avec eux et fausseraient la courbe. Le tamisat cumulé (en % de la masse sèche initiale) en fonction du diamètre, en échelle logarithmique, donne la courbe granulométrique ; D<sub>x</sub> s\'y lit par interpolation (cours, § 3.3.1). La sédimentométrie (NF P 94-057) prend le relais sous 80 µm.</p>',
        grandeurs: [
          ['m<sub>0</sub>', 'masse sèche initiale de l\'échantillon', 'g', 1], ['m<sub>lav</sub>', 'masse sèche après lavage sur 80 µm', 'g', 1], ['r<sub>i</sub>', 'refus partiel sur le tamis i ; fond : ce qui a traversé le dernier tamis', 'g', 1],
          ['R<sub>i</sub>', 'refus cumulé : somme des refus des tamis d\'ouverture ≥ D<sub>i</sub>', 'g'], ['T<sub>i</sub>', 'tamisat cumulé : 100 (1 − R<sub>i</sub>/m<sub>0</sub>)', '%'],
          ['D<sub>10</sub>, D<sub>30</sub>, D<sub>60</sub>', 'ouverture laissant passer 10, 30, 60 % des grains', 'mm'], ['C<sub>u</sub>, C<sub>c</sub>', 'coefficients d\'uniformité D<sub>60</sub>/D<sub>10</sub> et de courbure D<sub>30</sub>²/(D<sub>10</sub>D<sub>60</sub>)', '—'], ['perte', 'm<sub>lav</sub> − (Σ r<sub>i</sub> + fond), en % de m<sub>0</sub>', '%'],
        ],
        schema: () => colonne([20, 10, 5, 2, 1, 0.5, 0.25, 0.125, 0.08], null),
        materiel: ['série de tamis à mailles carrées (ouvertures normalisées, par exemple 63 – 31,5 – 20 – 12,5 – 8 – 5 – 2 – 1 – 0,5 – 0,25 – 0,125 – 0,08 mm), fond et couvercle ;', 'tamis de lavage de 80 µm protégé par un tamis de 2 mm, bac, alimentation en eau ;', 'tamiseuse (vibreur) ; brosse et pinceau pour dégager les mailles ;', 'balance au dixième de gramme, étuve à 105 °C, bacs de séchage ;', 'diviseur (échantillonneur) ou matériel de quartage.'],
        echantillon: '<p>On prélève par <b>quartage</b> un échantillon représentatif. Sa masse sèche dépend du plus gros grain : <b>m ≥ 200 D</b> (m en g, D = D<sub>max</sub> en mm) pour NF P 94-056 (TP du centre universitaire de Mila) ; le TP d\'Annaba (NF EN 933-1, granulats) donne la fourchette 200 D ≤ m ≤ 600 D, la borne haute évitant de surcharger les tamis. Exemple : D<sub>max</sub> = 20 mm → au moins 4 kg. On sèche à l\'étuve à 105 °C jusqu\'à masse constante (50 °C pour un sol sensible à la chaleur, selon le projet ISO 17892-4).</p>',
      },
      sheet: {
        scal: [{ k: 'm0', lab: 'Masse sèche initiale m<sub>0</sub>', u: 'g', dec: 1 }, { k: 'mlav', lab: 'Masse sèche après lavage m<sub>lav</sub>', u: 'g', dec: 1 }, { k: 'fond', lab: 'Masse au fond après tamisage', u: 'g', dec: 1 }],
        tabs: [{
          id: 'tam', t: 'Tamisage à sec après lavage', rowHead: 'n°', dyn: true, newRow: (rows) => ({ D: rows.length ? +(rows[rows.length - 1].D / 2).toPrecision(3) : 20, r: '' }),
          cols: [{ k: 'D', lab: 'Ouverture D', u: 'mm', dec: 3 }, { k: 'r', lab: 'Refus partiel r', u: 'g', dec: 1 },
            { k: 'rc', lab: 'Refus cumulé R', u: 'g', dec: 1, calc: (r, d) => cum(d, r) }, { k: 'pr', lab: 'Refus cumulé', u: '%', dec: 2, calc: (r, d) => (cum(d, r) / +d.scal.m0) * 100 }, { k: 't', lab: 'Tamisat', u: '%', dec: 2, calc: (r, d) => 100 - (cum(d, r) / +d.scal.m0) * 100 }],
        }],
      },
      blank: () => ({ scal: { m0: '', mlav: '', fond: '' }, tabs: { tam: [] } }),
      mesInit: (d) => { if (!d.tabs.tam || !d.tabs.tam.length) d.tabs.tam = [20, 10, 5, 2, 1, 0.5, 0.25, 0.125, 0.08].map((D) => ({ D, r: '' })); return d; },
      gen: (R) => C.genTam(R),
      calc: (d) => C.tamisage(d),
      steps: [
        {
          t: 'Prélever, sécher et peser l\'échantillon',
          faire: 'Prélève par quartage un échantillon représentatif. Estime le plus gros grain D<sub>max</sub> et vérifie que la masse respecte <b>m ≥ 200 D</b> (g, mm). Sèche-le à l\'étuve à 105 °C jusqu\'à masse constante, laisse refroidir et pèse : <b>m<sub>0</sub></b>.',
          pourquoi: 'Trop peu de matériau et quelques gros grains pèsent un pourcentage énorme : la courbe n\'est pas représentative. Les pourcentages sont rapportés à la masse sèche.',
          erreur: 'Prélever à la pelle sur le dessus du tas (les gros grains roulent en bas : échantillon non représentatif) ou peser un sol encore humide.',
          acts: [{ id: 'm0', lab: 'Quarter, sécher et peser', max: 1, run: (c) => { c.d.scal.m0 = c.T.m0; return { h: `D<sub>max</sub> estimé ${f(c.T.Dmax, 1)} mm → il faut au moins 200 × ${f(c.T.Dmax, 1)} = ${f(200 * c.T.Dmax, 0)} g. Échantillon sec : <b>m<sub>0</sub> = ${f(c.T.m0, 1)} g</b>.`, anim: 1 }; } }],
          scene: (c) => X.svg(X.etuve(26, 40, !c.n('m0'), 'étuve 105 °C') + X.balance(250, 140, c.n('m0') ? `${f(c.T.m0, 1)} g` : '— g', { lab: 'balance 0,1 g' }) + `<path d="M222 120h56l-6 16h-44z" stroke-width="1.3"/>${X.dots(228, 112, 44, 10, 16, 1.6)}`, { h: 190 }),
        },
        {
          t: 'Laver sur le tamis de 80 µm',
          faire: 'Verse l\'échantillon sur le tamis de 80 µm protégé par le tamis de 2 mm et lave-le sous une pluie d\'eau à faible débit, en remuant et en brossant doucement, jusqu\'à ce que l\'eau qui passe soit <b>claire</b>. Les fines partent avec l\'eau.',
          pourquoi: 'À sec, les fines restent collées aux grains ou forment des mottes : elles seraient comptées comme du sable ou du gravier. Le tamis de 2 mm protège la toile fragile de 80 µm des gros grains.',
          erreur: 'Frotter la toile de 80 µm (on la déforme), ou faire déborder l\'eau et perdre des grains par-dessus le bord.',
          acts: [{ id: 'lav', lab: 'Laver jusqu\'à eau claire', max: 1, run: () => ({ h: 'L\'eau qui traverse le tamis de 80 µm est maintenant claire.', anim: 1 }) }],
          scene: (c) => lavage(!c.n('lav')),
        },
        {
          t: 'Sécher le refus lavé et le peser',
          faire: 'Recueille tout le refus des deux tamis dans un bac, sèche-le à l\'étuve à 105 °C jusqu\'à masse constante et pèse : <b>m<sub>lav</sub></b>. La différence m<sub>0</sub> − m<sub>lav</sub> est la masse de fines éliminées par lavage.',
          pourquoi: 'm<sub>lav</sub> est la masse qui entre dans la colonne : c\'est elle que la somme des refus et du fond doit retrouver, à la perte admissible près.',
          erreur: 'Oublier des grains collés au tamis ou au bac, ou peser avant séchage complet.',
          acts: [{ id: 'mlav', lab: 'Sécher et peser', max: 1, run: (c) => { c.d.scal.mlav = C.mLav(c.T); return { h: `Refus lavé et séché : <b>m<sub>lav</sub> = ${f(c.d.scal.mlav, 1)} g</b> ; fines lavées : ${f(c.T.m0 - c.d.scal.mlav, 1)} g.`, anim: 1 }; } }],
          scene: (c) => X.svg(X.etuve(26, 40, !c.n('mlav'), 'étuve 105 °C') + X.balance(250, 140, c.n('mlav') ? `${f(c.d.scal.mlav, 1)} g` : '— g', { lab: 'balance 0,1 g' }), { h: 190 }),
        },
        {
          t: 'Monter la colonne de tamis',
          faire: 'Empile les tamis propres, ouvertures <b>décroissantes de haut en bas</b>, sur le fond ; verse le refus lavé sur le tamis du haut et ferme avec le couvercle.',
          pourquoi: 'Chaque grain descend jusqu\'au premier tamis qu\'il ne peut pas traverser : le refus d\'un tamis est la classe de grains comprise entre son ouverture et celle du tamis du dessus.',
          erreur: 'Inverser deux tamis, ou garder des grains coincés dans les mailles d\'un essai précédent.',
          acts: [{ id: 'col', lab: 'Empiler les tamis', max: 1, run: (c) => `Colonne montée : ${c.T.sieves.map((D) => f(D, 3)).join(' – ')} mm, puis le fond.` }],
          scene: (c) => colonne(c.T.sieves, c.n('col') ? [c.d.scal.mlav, ...c.T.sieves.map(() => 0)] : null),
        },
        {
          t: 'Tamiser jusqu\'au refus constant',
          faire: 'Lance la tamiseuse par séries de quelques minutes (ici 5 min). Contrôle ensuite à la main : tamise chaque tamis une minute au-dessus d\'une feuille ; on arrête quand le refus ne varie plus de plus de <b>1 % en une minute</b> (critère lu pour NF EN 933-1, valeur usuelle pour les sols). Sinon, relance une série.',
          pourquoi: 'Le passage des grains à travers les mailles demande du temps : arrêter trop tôt laisse sur chaque tamis des grains qui auraient dû passer, et la courbe paraît plus grossière qu\'elle n\'est.',
          erreur: 'Surcharger un tamis (les grains ne touchent plus la toile), ou arrêter au bout d\'un temps fixe sans contrôler.',
          acts: [
            { id: 'vib', lab: 'Tamiser 5 min', run: (c) => { c.v.k = (c.v.k || 0) + 1; c.v.ctl = false; return { h: `Série ${c.v.k} terminée (${5 * c.v.k} min au total). Contrôle à la main avant de peser.`, anim: 1 }; } },
            { id: 'ctl', lab: 'Contrôle 1 min à la main', pri: false, en: (c) => (c.v.k || 0) > 0 && !c.v.ctl, run: (c) => {
              const v = C.variation1min(c.T, c.v.k); c.v.ctl = true; c.v.vari = v;
              return { h: `Variation maximale d'un refus en 1 min : <b>${f(v, 2)} %</b>. ${v <= 1 ? 'Tamisage terminé.' : 'Plus de 1 % : relance une série.'}`, c: v <= 1 ? 'ok' : 'warn' };
            } },
          ],
          done: (c) => (c.v.k || 0) > 0 && c.v.ctl,
          state: (c) => `Séries de tamisage : ${c.v.k || 0}${c.v.ctl ? ` · dernière variation contrôlée : ${f(c.v.vari, 2)} % par minute` : ''}.`,
          scene: (c) => colonne(c.T.sieves, c.v.k ? C.tamiserK(c.T, c.v.k).a : [c.d.scal.mlav, ...c.T.sieves.map(() => 0)], { shake: true }),
        },
        {
          t: 'Peser les refus et le fond',
          faire: 'Pèse le refus de chaque tamis (vide-le dans un bac taré, en brossant la toile pour récupérer les grains coincés), puis le contenu du fond. Inscris chaque masse dans la feuille.',
          pourquoi: 'Les refus partiels donnent les refus cumulés puis les tamisats. La somme des refus et du fond doit redonner m<sub>lav</sub> : c\'est le contrôle de perte.',
          erreur: 'Oublier les grains coincés dans les mailles, ou cumuler les refus pendant la pesée (on pèse les refus partiels, on cumule ensuite).',
          acts: [{ id: 'pes', lab: 'Peser refus et fond', max: 1, run: (c) => {
            const L = C.lectureTam(c.T, c.v.k || 1, c.R);
            c.d.tabs.tam = c.T.sieves.map((D, i) => ({ D, r: L[i] }));
            c.d.scal.fond = L[L.length - 1];
            c.v.pesK = c.v.k; c.v.pesVar = c.v.vari;
            return { h: 'Refus partiels et fond inscrits dans la feuille. Passe à l\'onglet Calculer.', c: 'ok' };
          } }],
          scene: (c) => colonne(c.T.sieves, tamDone(c.d) ? [...c.d.tabs.tam.map((r) => r.r), c.d.scal.fond] : C.tamiserK(c.T, c.v.k || 1).a, { lab: tamDone(c.d) }),
        },
      ],
      inputs: (R) => {
        const L = [];
        if (R.err || !R.rows) return L;
        const mid = R.rows.reduce((a, x) => (Math.abs(x.t - 50) < Math.abs(a.t - 50) ? x : a), R.rows[0]);
        L.push({ k: 'tmid', lab: `Tamisat cumulé au tamis de ${f(mid.D, 3)} mm`, u: '%', tol: { abs: 0.1 }, val: mid.t, ref: 'Cours, partie 1°, § 3.3.1 (définition du tamisat cumulé)',
          how: [`R = ${R.rows.filter((x) => x.D >= mid.D).map((x) => k(x.r, 1)).join(' + ')} = ${k(mid.rc, 1)}\\ \\text{g}`, `T = 100\\left(1 - \\dfrac{R}{m_0}\\right) = 100\\left(1 - \\dfrac{${k(mid.rc, 1)}}{${k(R.m0, 1)}}\\right) = ${k(mid.t, 2)}\\ \\%`] });
        const r80 = R.rows.find((x) => Math.abs(x.D - 0.08) < 1e-9);
        L.push({ k: 'f80', lab: 'Passant à 80 µm', u: '%', tol: { abs: 0.1 }, val: R.f80, na: 'Pas de tamis de 80 µm ni de point qui l\'encadre.', ref: 'Cours, partie 1°, § 8.2 (seuil de 80 µm)',
          how: r80 ? [`T_{0{,}08} = 100\\left(1 - \\dfrac{${k(r80.rc, 1)}}{${k(R.m0, 1)}}\\right) = ${k(R.f80, 2)}\\ \\%`, '<p class="mut">Il comprend les fines lavées, le fond et la perte : tout ce qui n\'a pas été retenu par un tamis.</p>'] : [`T_{0{,}08}\\ \\text{interpolé en}\\ \\log D = ${k(R.f80, 2)}\\ \\%`] });
        L.push({ k: 'perte', lab: 'Perte de tamisage (en % de m<sub>0</sub>)', u: '%', tol: { abs: 0.05 }, val: R.perteP, na: 'Il faut m<sub>lav</sub> et le fond.', ref: 'Contrôle de masse (NF P 94-056 ; TP lus)',
          how: [`\\Sigma r_i + \\text{fond} = ${k(R.somme - (isN(R.fond) ? R.fond : 0), 1)} + ${k(isN(R.fond) ? R.fond : 0, 1)} = ${k(R.somme, 1)}\\ \\text{g}`, `\\text{perte} = m_{lav} - (\\Sigma r_i + \\text{fond}) = ${k(R.mlav, 1)} - ${k(R.somme, 1)} = ${k(R.perte, 1)}\\ \\text{g} = ${k(R.perteP, 2)}\\ \\%\\ \\text{de}\\ m_0`] });
        for (const [kk, x] of [['D10', 10], ['D30', 30], ['D60', 60]]) {
          const q = R[kk + 'q'];
          L.push({ k: kk, lab: `D<sub>${x}</sub>`, u: 'mm', tol: { rel: 0.03 }, tolWhy: 'interpolation en log D', val: R[kk], na: `La courbe ne descend pas sous ${x} % : D<sub>${x}</sub> se lit sur la sédimentométrie (NF P 94-057).`, ref: 'Conventions de l\'appli : interpolation logarithmique entre les deux tamis qui encadrent (formulaire ch. 1, F17)',
            how: q ? [`\\text{Tamis encadrants : } (${k(q.d1, 3)}\\ \\text{mm} ; ${k(q.t1, 2)}\\ \\%)\\ \\text{et}\\ (${k(q.d2, 3)}\\ \\text{mm} ; ${k(q.t2, 2)}\\ \\%)`, `\\log D_{${x}} = \\log ${k(q.d1, 3)} + \\dfrac{${x} - ${k(q.t1, 2)}}{${k(q.t2, 2)} - ${k(q.t1, 2)}}\\,\\big(\\log ${k(q.d2, 3)} - \\log ${k(q.d1, 3)}\\big)`, `D_{${x}} = ${k(R[kk], 4)}\\ \\text{mm}`] : [] });
        }
        L.push({ k: 'Cu', lab: 'Coefficient d\'uniformité C<sub>u</sub>', u: '', tol: { rel: 0.03 }, val: R.Cu, na: 'D<sub>10</sub> ou D<sub>60</sub> inconnu.', ref: 'Cours, partie 1°, § 3.3.1 (formulaire ch. 1, F17)', how: [`C_u = \\dfrac{D_{60}}{D_{10}} = \\dfrac{${k(R.D60, 4)}}{${k(R.D10, 4)}} = ${k(R.Cu, 2)}`] });
        L.push({ k: 'Cc', lab: 'Coefficient de courbure C<sub>c</sub>', u: '', tol: { rel: 0.04 }, val: R.Cc, na: 'D<sub>10</sub>, D<sub>30</sub> ou D<sub>60</sub> inconnu.', ref: 'Cours, partie 1°, § 3.3.1 (formulaire ch. 1, F18)', how: [`C_c = \\dfrac{D_{30}^2}{D_{10}\\,D_{60}} = \\dfrac{${k(R.D30, 4)}^2}{${k(R.D10, 4)}\\times${k(R.D60, 4)}} = ${k(R.Cc, 2)}`] });
        L.push({ k: 'cl', lab: 'Classe LPC', type: 'choice', opts: ['Gb', 'Gm', 'Sb', 'Sm', 'GL ou GA', 'SL ou SA', 'Gb-GL ou Gb-GA', 'Gm-GL ou Gm-GA', 'Sb-SL ou Sb-SA', 'Sm-SL ou Sm-SA', 'sol fin'], val: R.cl && R.cl.s !== '?' ? R.cl.s : null, na: 'Passant à 80 µm inconnu.', ref: 'Cours, partie 1°, § 8.2.1 (classification LPC des sols grenus)',
          how: R.cl ? [`<p>Passant à 80 µm : ${pct(R.f80, 2)} ${R.f80 > 50 ? '&gt; 50 % : sol fin' : R.f80 < 5 ? '&lt; 5 % : sol propre' : R.f80 > 12 ? '&gt; 12 % : symbole GL/GA ou SL/SA' : 'entre 5 et 12 % : double symbole'}.${R.cl.why ? ` ${R.cl.why} ;` : ''} ${isN(R.Cu) ? `C<sub>u</sub> = ${f(R.Cu, 2)}, C<sub>c</sub> = ${f(R.Cc, 2)} (seuils : C<sub>u</sub> &gt; 4 grave, &gt; 6 sable, et 1 &lt; C<sub>c</sub> &lt; 3)` : 'C<sub>u</sub> et C<sub>c</sub> non calculables'} → <b>${R.cl.s}</b> : ${R.cl.n}.</p>`] : [] });
        return L;
      },
      interp: (R) => {
        if (R.err || !R.rows) return '<p class="empty">Réalise l\'essai (ou saisis tes mesures) pour tracer la courbe.</p>';
        const rep = [];
        for (const [kk, p] of [['D10', 10], ['D30', 30], ['D60', 60]]) if (isN(R[kk])) rep.push({ x: R[kk], y: p, txt: kk.replace(/D(\d+)/, 'D$1') });
        const xs = R.P.map((p) => p[0]);
        const xmin = Math.pow(10, Math.floor(Math.log10(Math.min(0.08, ...xs)))), xmax = Math.pow(10, Math.ceil(Math.log10(Math.max(2, ...xs))));
        let h = '<h2>Courbe granulométrique</h2>' + figBox({ type: 'courbe', titre: 'Courbe granulométrique', x: { titre: 'Diamètre des grains D (mm, échelle log)', log: true, min: xmin, max: xmax }, y: { titre: 'Tamisat cumulé (%)', min: 0, max: 100 }, series: [{ points: R.P, marques: true }], reperes: rep, verticales: [{ x: 0.08, txt: '80 µm' }, { x: 2, txt: '2 mm' }] });
        h += `<div class="kvs kvs-c">${bigVal('D<sub>10</sub>', isN(R.D10) ? f(R.D10, 3) : '—', 'mm')}${bigVal('D<sub>30</sub>', isN(R.D30) ? f(R.D30, 3) : '—', 'mm')}${bigVal('D<sub>60</sub>', isN(R.D60) ? f(R.D60, 3) : '—', 'mm')}${bigVal('C<sub>u</sub>', isN(R.Cu) ? f(R.Cu, 2) : '—', '', 'kv-b')}${bigVal('C<sub>c</sub>', isN(R.Cc) ? f(R.Cc, 2) : '—', '', 'kv-b')}${bigVal('Passant 80 µm', f(R.f80, 1), '%')}${bigVal('D<sub>max</sub>', isN(R.Dmax) ? f(R.Dmax, 1) : '—', 'mm')}${bigVal('Classe LPC', esc(R.cl.s), '', 'kv-b')}</div>`;
        const o = [`<b>${esc(R.cl.s)}</b> : ${esc(R.cl.n)}.`];
        if (isN(R.Cu)) o.push(`C<sub>u</sub> = ${f(R.Cu, 2)} : granulométrie <b>${R.etal}</b> (seuil du cours : 2). ${isN(R.Cc) ? (R.Cc > 1 && R.Cc < 3 ? 'C<sub>c</sub> entre 1 et 3 : courbe régulière, sans classe manquante.' : 'C<sub>c</sub> hors de ]1 ; 3[ : courbe creusée ou discontinue, il manque une classe de grains.') : ''}`);
        else o.push('D<sub>10</sub> n\'est pas atteint par le tamisage : il faut une sédimentométrie (NF P 94-057) pour finir la courbe, calculer C<sub>u</sub> et C<sub>c</sub>.');
        if (R.f80 > 12) o.push('Plus de 12 % de fines : leur nature (limites d\'Atterberg sur la fraction 0/0,4 mm, ou VBS) décide entre L et A, et le sol devient sensible à l\'eau.');
        if (isN(R.Cu) && R.cl.s[1] === 'b') o.push('Sol bien gradué : il se compacte en un matériau dense, bon pour remblai ou couche de forme.');
        return h + `<div class="lab-obs"><div class="lab-obs-h">Conclusion</div>${o.map((x) => `<p>${x}</p>`).join('')}</div>`;
      },
      checks: (R, d, c) => {
        const L = [];
        if (R.err || !R.rows) return [{ s: 'na', t: 'Données', why: esc(R.err || 'Pas encore de pesée.') }];
        const inc = [];
        if (isN(R.mlav) && R.mlav > R.m0) inc.push('m<sub>lav</sub> &gt; m<sub>0</sub> (impossible : le lavage enlève de la matière)');
        if (R.neg) inc.push(`${R.neg} masse(s) négative(s)`);
        if (R.dup) inc.push('deux tamis de même ouverture');
        L.push(inc.length ? { s: 'ko', t: 'Masses cohérentes', why: inc.join(' ; ') + '.' } : { s: 'ok', t: 'Masses cohérentes', why: 'Refus et fond positifs, m<sub>lav</sub> ≤ m<sub>0</sub>, ouvertures toutes différentes.' });
        if (R.topRefus) L.push({ s: 'warn', t: 'Masse d\'échantillon suffisante', why: 'Le tamis du haut retient des grains : D<sub>max</sub> est plus gros que lui. Ajoute un tamis plus grand pour connaître D<sub>max</sub> et vérifier m ≥ 200 D.' });
        else if (isN(R.Dmax)) L.push(R.m0 >= R.mMin ? { s: 'ok', t: 'Masse d\'échantillon suffisante', why: `m<sub>0</sub> = ${f(R.m0, 0)} g ≥ 200 × D<sub>max</sub> = 200 × ${f(R.Dmax, 1)} = ${f(R.mMin, 0)} g (NF P 94-056, TP lu).${R.m0 > 3 * R.mMin ? ' Attention, au-delà de 600 D les tamis risquent d\'être surchargés (fourchette du TP d\'Annaba, NF EN 933-1).' : ''}` } : { s: 'ko', t: 'Masse d\'échantillon suffisante', why: `m<sub>0</sub> = ${f(R.m0, 0)} g &lt; 200 × D<sub>max</sub> = ${f(R.mMin, 0)} g : les gros grains sont trop peu nombreux pour être représentatifs ; refais l'essai avec plus de matériau.` });
        if (isN(R.perteP)) {
          const p = R.perteP, a = Math.abs(p);
          L.push({ s: a <= 1 ? 'ok' : a <= 2 ? 'warn' : 'ko', t: 'Somme des refus + fond = m<sub>lav</sub>', why: `Écart : ${f(R.perte, 1)} g, soit ${f(p, 2)} % de m<sub>0</sub>${p < -0.05 ? ' (gain de masse : tare oubliée ou refus humide)' : ''}. Le TP de M'sila (NF P 94-056) admet 1 % ; le TP d'Annaba (NF EN 933-1) 2 %. ${a <= 1 ? 'Conforme.' : a <= 2 ? 'Entre 1 et 2 % : acceptable seulement au critère des granulats ; cherche les grains perdus.' : 'Au-delà de 2 % : grains perdus (débordement, mailles), l\'essai est à refaire.'}` });
        } else L.push({ s: 'na', t: 'Somme des refus + fond = m<sub>lav</sub>', why: 'Saisis m<sub>lav</sub> et la masse du fond pour ce contrôle.' });
        L.push(R.ordre && !R.neg ? { s: 'ok', t: 'Courbe monotone', why: 'Les tamis sont rangés par ouvertures décroissantes et aucun refus n\'est négatif : le tamisat cumulé décroît avec D.' } : { s: 'warn', t: 'Courbe monotone', why: `${R.ordre ? '' : 'Les tamis n\'étaient pas saisis par ouvertures décroissantes : l\'appli les a remis dans l\'ordre ; vérifie que chaque refus correspond au bon tamis. '}${R.neg ? 'Un refus négatif rend la courbe croissante par endroits : erreur de saisie.' : ''}` });
        if (c.mode === 'sim') { const v = c.v.pesVar; L.push(isN(v) && v <= 1 && c.v.pesK === c.v.k ? { s: 'ok', t: 'Tamisage mené à refus constant', why: `Dernier contrôle avant pesée : ${f(v, 2)} % par minute ≤ 1 %.` } : { s: 'ko', t: 'Tamisage mené à refus constant', why: `Pesée faite alors que le refus variait encore de ${isN(v) ? f(v, 2) : '?'} % par minute (&gt; 1 %) : des grains fins sont restés sur les tamis, la courbe est décalée vers les gros diamètres et D<sub>10</sub> est surestimé.` }); }
        else L.push({ s: 'na', t: 'Tamisage mené à refus constant', why: 'Non vérifiable sur la feuille : assure-toi au TP qu\'une minute de tamisage à la main ne fait plus varier un refus de plus de 1 %.' });
        L.push(R.f80 < 10 ? { s: 'ok', t: 'D<sub>10</sub> accessible par tamisage', why: `Passant à 80 µm = ${f(R.f80, 1)} % &lt; 10 % : la courbe de tamisage suffit pour D<sub>10</sub>, C<sub>u</sub> et C<sub>c</sub>.` } : { s: 'warn', t: 'D<sub>10</sub> accessible par tamisage', why: `Passant à 80 µm = ${f(R.f80, 1)} % ≥ 10 % : D<sub>10</sub> est sous 80 µm, il faut une sédimentométrie (NF P 94-057).` });
        let gap = 0, at = null;
        for (let i = 1; i < R.rows.length; i++) { const g = R.rows[i - 1].t - R.rows[i].t; if (g > gap) { gap = g; at = [R.rows[i].D, R.rows[i - 1].D]; } }
        L.push({ s: gap <= 40 ? 'ok' : 'warn', t: 'Tamis assez serrés', why: gap <= 40 ? `Plus grand saut de tamisat entre deux tamis voisins : ${f(gap, 1)} points.` : `Saut de ${f(gap, 1)} points de tamisat entre ${f(at[0], 3)} et ${f(at[1], 3)} mm : l'interpolation y est peu sûre ; ajoute un tamis intermédiaire (seuil de l'appli, valeur usuelle).` });
        return L;
      },
      comprendre: {
        points: [
          'Les pourcentages se calculent sur la <b>masse sèche initiale</b> m<sub>0</sub>, fines lavées comprises : tamisat T = 100 (1 − R/m<sub>0</sub>).',
          'Le <b>lavage</b> sur 80 µm est indispensable pour un sol qui contient des fines : à sec, elles restent collées aux grains.',
          'On pèse des <b>refus partiels</b> et on cumule ensuite, du plus gros tamis vers le plus fin.',
          'La somme des refus et du fond doit retrouver m<sub>lav</sub> : l\'écart (perte) doit rester sous 1 à 2 % selon le texte lu.',
          'La masse d\'échantillon croît avec le plus gros grain : m ≥ 200 D<sub>max</sub>.',
          'D<sub>10</sub>, D<sub>30</sub>, D<sub>60</sub> se lisent par interpolation <b>en log D</b> entre les deux tamis qui encadrent le pourcentage.',
          'Étalée (C<sub>u</sub> &gt; 2) ne veut pas dire bien graduée : pour la classe LPC il faut C<sub>u</sub> &gt; 4 (grave) ou &gt; 6 (sable) et 1 &lt; C<sub>c</sub> &lt; 3.',
          'Plus de 12 % de fines : la granulométrie ne suffit plus, les limites d\'Atterberg tranchent (ligne A).',
        ],
        erreurs: [
          ['Tamisage arrêté trop tôt', 'Des grains restent sur des tamis trop gros : courbe décalée vers la droite, D<sub>10</sub> et D<sub>60</sub> <b>surestimés</b>, passant à 80 µm sous-estimé.'],
          ['Pas de lavage d\'un sol argileux', 'Mottes comptées comme sable ou gravier : passant à 80 µm fortement <b>sous-estimé</b>, classe faussée (un SA devient Sm).'],
          ['Échantillon trop petit pour D<sub>max</sub>', 'Un seul gros grain pèse beaucoup : la partie grossière de la courbe est aléatoire.'],
          ['Tamis surchargé', 'Les grains ne touchent plus la toile : refus trop grand sur ce tamis (même effet qu\'un arrêt trop tôt).'],
          ['Refus cumulés rapportés à m<sub>lav</sub> au lieu de m<sub>0</sub>', 'Tous les tamisats sont faux : les fines lavées disparaissent de la courbe, passant à 80 µm sous-estimé.'],
          ['Interpolation linéaire en D au lieu de log D', 'D<sub>x</sub> faussé (en général surestimé entre deux tamis éloignés), donc C<sub>u</sub> et C<sub>c</sub> faux.'],
        ],
        oral: [
          ['Pourquoi l\'axe des diamètres est-il logarithmique ?', 'Parce que les grains vont du micromètre au décimètre : seule une échelle log montre toutes les classes avec la même lisibilité, et les ouvertures des tamis y sont à peu près régulièrement espacées.'],
          ['À quoi sert le tamis de 2 mm posé sur celui de 80 µm au lavage ?', 'À protéger la toile très fine de 80 µm des gros grains qui la déformeraient ou la perceraient.'],
          ['Comment est compté ce qui a été perdu au lavage ?', 'Les fines lavées (m<sub>0</sub> − m<sub>lav</sub>) n\'ont été retenues par aucun tamis : elles font partie du passant à 80 µm, comme le fond.'],
          ['C<sub>u</sub> = 3 et C<sub>c</sub> = 1,5 pour un sable propre : bien gradué ?', 'Non au sens LPC : il faudrait C<sub>u</sub> &gt; 6. La granulométrie est étalée (C<sub>u</sub> &gt; 2) mais le sable est mal gradué, Sm.'],
          ['Quand faut-il une sédimentométrie ?', 'Quand une part notable des grains est sous 80 µm, en particulier quand le tamisat à 80 µm dépasse 10 % : D<sub>10</sub> n\'est alors pas lisible sur le tamisage.'],
        ],
        quiz: [
          { q: 'Pourquoi lave-t-on l\'échantillon sur le tamis de 80 µm avant le tamisage à sec ?', c: ['Pour le refroidir après l\'étuve', 'Pour décoller et éliminer les fines qui resteraient collées aux grains', 'Pour peser l\'eau qu\'il contient', 'Pour séparer les graviers des sables'], b: 1, x: 'À sec, les fines forment des mottes ou enrobent les grains et seraient comptées comme des grains plus gros.' },
          { q: 'Le plus gros grain mesure 20 mm. Quelle masse sèche minimale faut-il ?', c: ['400 g', '2 kg', '4 kg', '12 kg'], b: 2, x: 'm ≥ 200 D = 200 × 20 = 4 000 g.' },
          { q: 'm<sub>0</sub> = 2 000 g, m<sub>lav</sub> = 1 850 g, somme des refus et du fond = 1 838 g. La perte vaut…', c: ['0,6 % : conforme', '8,1 % : à refaire', '0,65 % de m<sub>lav</sub>, mais non calculable sur m<sub>0</sub>'], b: 0, x: 'Perte = 1 850 − 1 838 = 12 g, soit 12/2 000 = 0,6 % de m<sub>0</sub> : sous 1 %, conforme.' },
          { q: 'Sable propre (3 % de fines) : C<sub>u</sub> = 8, C<sub>c</sub> = 0,6. Classe LPC ?', c: ['Sb', 'Sm', 'SL ou SA', 'Gm'], b: 1, x: 'C<sub>u</sub> &gt; 6 mais C<sub>c</sub> n\'est pas entre 1 et 3 : une condition de Sb manque, donc Sm.' },
          { q: 'Le tamisage est arrêté trop tôt. D<sub>10</sub> est…', c: ['surestimé', 'sous-estimé', 'inchangé'], b: 0, x: 'Des grains fins restent sur des tamis trop gros : à chaque ouverture le tamisat est trop faible, la courbe est décalée vers les gros diamètres.' },
        ],
      },
      sources: [
        { t: 'Cours de mécanique des sols du Pr Makhaly Ba (UFR SI), chapitre 1 — § 3.3.1 Courbe granulométrique, § 8.2.1 Classification LPC des sols grenus', note: 'Leçon et formulaire du chapitre 1 (F17, F18 ; § 5.3 et 5.11) ; polycopié 2026-2027, § 1.4.2 « La granulométrie des sols ».' },
        { t: 'Université Mohamed Boudiaf de M\'sila — TP « Analyse granulométrique par tamisage (NF P 94-056) »', u: 'https://elearning.univ-msila.dz/moodle/mod/resource/view.php?id=159306', note: 'Lu : lavage des éléments < 0,08 mm en pluie à faible débit, séchage à 105 °C (ou 50 °C), perte « ne doit pas excéder plus de 1 % du poids total de l\'échantillon de départ », tamis emboîtés par ouvertures croissantes de bas en haut, fond et couvercle.' },
        { t: 'Centre universitaire de Mila — TP d\'analyse granulométrique (NF P 94-056)', u: 'https://elearning.centre-univ-mila.dz/a2024/mod/resource/view.php?id=29358', note: 'Lu : masse d\'échantillon M ≥ 200 D (M en g, D en mm).' },
        { t: 'Université d\'Annaba — TP « Analyse granulométrique des granulats » (NF EN 933-1)', u: 'https://elearning-deprecated.univ-annaba.dz/pluginfile.php/38009/mod_resource/content/1/TP%203%20%28Analyse%20Granulo%29.pdf', note: 'Lu, pour comparaison (granulats) : 200 D ≤ M ≤ 600 D, étuve 105 °C pendant 24 h, arrêt quand le refus ne varie pas de plus de 1 % par minute, perte ≤ 2 %.' },
        { t: 'ISO/DIS 17892-4 (projet, échantillon iTeh) — Essais de laboratoire sur les sols, partie 4 : distribution granulométrique', u: 'https://cdn.standards.iteh.ai/samples/55246/2648eb1b900c45fc89363fb2a96eb754/ISO-17892-4-2016.pdf', note: 'Lu : séchage à 105–110 °C à masse constante ou au moins 16 h, 50 °C pour les sols sensibles ; tamis recommandés 63, 20, 6,3, 2,0, 0,63, 0,20 et 0,063 mm (série différente de la française : seuil des fines à 63 µm). Le tableau des masses minimales n\'était pas dans l\'extrait.' },
        { t: 'Valeurs usuelles de l\'appli (non normatives)', note: 'Saut maximal de 40 points de tamisat entre deux tamis voisins, séries de 5 min à la tamiseuse : choix pédagogiques signalés comme tels.' },
      ],
    });
    // refus cumulé d'une ligne (tamis rangés par ouvertures décroissantes)
    function cum(d, r) { const D = +r.D; return (d.tabs.tam || []).filter((x) => isFinite(+x.D) && +x.D >= D && isFinite(+x.r)).reduce((s, x) => s + +x.r, 0); }
  })();

// ---- essais/e2.ui.js
  // ================================================================ Lot E2 : identification (teneur en eau et masses volumiques, pycnomètre, sédimentométrie, VBS, équivalent de sable)
  (function () {
    const C = E2C, X = ESX, k = X.k, f = X.f, tx = String.raw;
    const isN = (v) => typeof v === 'number' && isFinite(v);
    const col = (kk, lab, u, dec, calc) => ({ k: kk, lab, u, dec, calc });
    const sc = (kk, lab, u, dec) => ({ k: kk, lab, u, dec });
    const obs = (L) => `<div class="lab-obs"><div class="lab-obs-h">Conclusion</div>${L.filter(Boolean).map((x) => `<p>${x}</p>`).join('')}</div>`;
    const ck = (c, t, okW, badW, lv = 'ko') => ({ s: c ? 'ok' : lv, t, why: c ? okW : badW });
    const na = (t, why) => ({ s: 'na', t, why });
    const msg = (h, c = 'ok') => ({ h, c, anim: 1 });
    const kv = (lab, v, d, u, cl) => bigVal(lab, isN(v) ? f(v, d) : '—', u || '', cl);
    const COURS = (s, n) => ({ t: `Cours de mécanique des sols du Pr Makhaly Ba (UFR SI), chapitre 1 — ${s}`, note: n });
    const USU = (n) => ({ t: 'Valeurs usuelles de l\'appli (non normatives)', note: n });
    // échelle horizontale (repères du cours + valeurs mesurées) pour les figures d'interprétation
    function echelle(o) {
      const W = 340, x0 = 20, x1 = 320, sx = (v) => x0 + (x1 - x0) * (o.log ? (Math.log10(v) - Math.log10(o.min)) / (Math.log10(o.max) - Math.log10(o.min)) : (v - o.min) / (o.max - o.min));
      const cl = (v) => Math.max(x0, Math.min(x1, sx(v)));
      let g = `<path d="M${x0} 70H${x1}" stroke-width="1.6"/>`;
      if (o.band) g += `<rect x="${cl(o.band[0])}" y="60" width="${cl(o.band[1]) - cl(o.band[0])}" height="20" fill="currentColor" fill-opacity=".12" stroke="none"/>${X.t((cl(o.band[0]) + cl(o.band[1])) / 2, 42, o.band[2], { a: 'middle', s: 10 })}`;
      for (const [v, t] of o.marks) { const x = cl(v); g += `<path d="M${x.toFixed(1)} 64v12" stroke-width="1"/>${X.t(x <= x0 + 20 ? x0 - 6 : x >= x1 - 20 ? x1 + 6 : x, 58, t, { a: x <= x0 + 20 ? 'start' : x >= x1 - 20 ? 'end' : 'middle', s: 9.5 })}`; }
      (o.vals || []).forEach(([v, t], i) => { if (isN(v)) { const x = cl(v); g += `<path d="M${x.toFixed(1)} 104L${(x - 5).toFixed(1)} ${114 + i * 0}L${(x + 5).toFixed(1)} 114Z" fill="currentColor" stroke="none"/><path d="M${x.toFixed(1)} 78v26" stroke-width="1.6"/>${X.t(x, 128 + 12 * i, t, { a: 'middle', s: 10.5, b: 1 })}`; } });
      g += X.t(W / 2, 18, o.titre, { a: 'middle', s: 11.5, b: 1 });
      return `<div class="fig lab-f">${X.svg(g, { w: W, h: 136 + 12 * Math.max(0, (o.vals || []).length - 1), lab: o.titre })}</div>`;
    }
    const etuve = (x, y, on, T) => `<g><rect x="${x}" y="${y}" width="96" height="74" rx="4" stroke-width="1.6"/><rect x="${x + 8}" y="${y + 8}" width="62" height="58" stroke-width="1"/><path d="M${x + 12} ${y + 37}h54" stroke-width=".8"/><circle cx="${x + 83}" cy="${y + 20}" r="5"${on ? ' fill="currentColor"' : ''}/>${X.t(x + 83, y + 46, T ? `${T}` : '—', { a: 'middle', s: 10, b: 1 })}${X.t(x + 83, y + 57, '°C', { a: 'middle', s: 9 })}${on ? `<path d="M${x + 22} ${y + 30}q4-6 0-12M${x + 38} ${y + 30}q4-6 0-12M${x + 54} ${y + 30}q4-6 0-12" stroke-width="1" class="es-a-fume"/>` : ''}</g>`;
    const bulles = (x, y, n) => Array.from({ length: n }, (_, i) => `<circle cx="${x + ((i * 17.3) % 46)}" cy="${y - ((i * 23.9) % 56)}" r="${1.4 + (i % 3) * 0.5}" ${X.ws} stroke-width=".9"/>`).join('');

    // ================================================================ 1. teneur en eau et masses volumiques
    const sol = (x, y, w, h) => `<rect x="${x}" y="${y}" width="${w}" height="${h}" fill="currentColor" fill-opacity=".18" stroke-width="1.2"/>${X.dots(x, y, w, h, Math.round(w * h / 90), 0.9)}`;
    const trousse = (st, mh) => {
      let g = '';
      if (st < 3) g += sol(40, 110, 170, 70) + X.t(125, 198, 'bloc de sol intact', { a: 'middle', s: 10.5 });
      const y = st >= 3 ? 129 : st >= 1 ? 92 : 40, x = st >= 3 ? 220 : 95;
      g += `<g class="${st === 1 ? 'es-a-drop' : ''}"><rect x="${x}" y="${y}" width="60" height="${st >= 1 ? 28 : 28}" stroke-width="2"/>${st >= 2 ? sol(x + 2, y + 2, 56, 24) : ''}</g>`;
      g += `<path d="M${x - 8} ${y - 8}h76M${x} ${y - 14}v6M${x + 60} ${y - 14}v6" stroke-width=".9"/>${X.t(x + 30, y - 18, 'D = 70 mm', { a: 'middle', s: 10 })}${X.t(x + 68, y + 18, 'H', { s: 10 })}`;
      if (st >= 3) g += X.balance(250, 160, st >= 4 ? `${f(mh, 2)} g` : '— g', { lab: 'balance 0,01 g' });
      if (st === 1) g += X.arrow(125, 20, 125, 82) + X.t(132, 30, 'enfoncer, puis araser', { s: 10.5 });
      return X.svg(g, { h: 210, lab: 'Trousse coupante' });
    };
    const paraf = (st) => {
      let g = `<path d="M60 40v-14h50v14" stroke-width="1.4"/><path d="M70 26v-12h30v12" stroke-width="1"/>${X.t(85, 10, 'balance hydrostatique', { a: 'middle', s: 10 })}<path d="M85 40v${st >= 3 ? 70 : 30}" stroke-width=".8"/>`;
      const y = st >= 3 ? 110 : 70;
      g += `<ellipse cx="85" cy="${y + 14}" rx="${st >= 2 ? 24 : 20}" ry="${st >= 2 ? 16 : 13}" ${st >= 2 ? 'stroke-width="3" stroke-opacity=".55"' : 'stroke-width="1.2"'} fill="currentColor" fill-opacity=".22"/>`;
      if (st >= 3) g += `<path d="M40 92v84h90v-84" stroke-width="1.5"/><rect x="41" y="100" width="88" height="75" ${X.wf} stroke="none"/>${X.t(85, 192, 'pesée dans l\'eau', { a: 'middle', s: 10.5 })}`;
      g += `<path d="M200 120q30-20 60 0v40h-60z" stroke-width="1.4"/><path d="M204 130h52" stroke-width="3" stroke-opacity=".5"/>${X.t(230, 180, 'paraffine fondue', { a: 'middle', s: 10.5 })}`;
      g += X.t(85, 60, st >= 2 ? 'motte paraffinée' : 'motte', { a: 'middle', s: 10 });
      return X.svg(g, { h: 200, lab: 'Pesée hydrostatique à la paraffine' });
    };
    const vTE = (T) => Math.PI * T.D * T.D * T.H / 4000;
    ESSAIS.push({
      k: 'teneur-eau-masses', t: 'Teneur en eau et masses volumiques', ch: [1], norme: 'NF P 94-050 · NF P 94-053', famille: 'Paramètres d\'état',
      d: 'Teneur en eau à l\'étuve jusqu\'à masse constante, masse volumique à la trousse coupante et par pesée hydrostatique à la paraffine : w, ρ, ρd, γ, γd et contrôle Sr ≤ 1.',
      ico: '<rect x="12" y="30" width="30" height="16" stroke-width="2"/><path d="M50 24h22v26H50z" stroke-width="1.5"/><path d="M56 30h10" stroke-width="1"/><circle cx="68" cy="30" r="2" fill="currentColor"/><path d="M8 54h66" stroke-width="1.6"/>',
      solTxt: (T) => `${T.type}, prélevé intact`,
      prep: {
        but: '<p>w, ρ et ρ<sub>d</sub> sont trois des paramètres indépendants du sol (cours, § 2.3 ; poly 2026-27, § 1.4.1) : avec ρ<sub>s</sub> ils donnent e, n et S<sub>r</sub> par le formulaire [1]-[27]. Au projet, ils servent à calculer le poids des terres et les contraintes (chapitre 4), à comparer un remblai compacté à l\'optimum Proctor (chapitre 2) et à juger si un sol fin est mou ou consistant (I<sub>c</sub>).</p>',
        principe: '<p><b>Teneur en eau</b> : deux pesées, avant et après étuvage à 105 °C (cours, § 2.3.1) ; on sèche jusqu\'à ce que la masse ne baisse plus. <b>Masse volumique</b> : il faut la masse et le volume d\'un morceau intact. À la <b>trousse coupante</b>, le volume est celui de l\'anneau (section × hauteur). Par <b>pesée hydrostatique</b>, on enrobe une motte de paraffine pour que l\'eau n\'entre pas dans les vides, et la poussée d\'Archimède donne le volume (cours, § 2.3.2 ; formule F14 reconstituée).</p>',
        grandeurs: [['m<sub>t</sub>, m<sub>h</sub>', 'trousse vide ; trousse + sol humide', 'g', 1], ['m<sub>3</sub>', 'trousse + sol après étuvage (dernière pesée)', 'g', 1], ['D, H', 'diamètre et hauteur intérieurs de la trousse', 'mm', 1], ['m<sub>1</sub>, m<sub>2</sub>, m<sub>3p</sub>', 'motte ; motte paraffinée dans l\'air ; dans l\'eau', 'g', 1], ['w', '(m<sub>h</sub> − m<sub>3</sub>)/(m<sub>3</sub> − m<sub>t</sub>)', '%'], ['ρ, ρ<sub>d</sub>', 'masse humide ou sèche / V', 'g/cm³'], ['γ, γ<sub>d</sub>', 'ρ g, ρ<sub>d</sub> g (g = 9,81 m/s²)', 'kN/m³'], ['S<sub>r</sub>', 'w ρ<sub>s</sub>/(e ρ<sub>w</sub>), e = ρ<sub>s</sub>/ρ<sub>d</sub> − 1', '—']],
        schema: () => X.svg(etuve(20, 30, 1, 105) + `<rect x="140" y="60" width="60" height="28" stroke-width="2"/>${X.t(170, 104, 'trousse coupante', { a: 'middle', s: 10 })}` + X.balance(280, 120, '0,01 g', { lab: 'balance' }) + `<path d="M150 150v40h60v-40" stroke-width="1.4"/><rect x="151" y="160" width="58" height="29" ${X.wf} stroke="none"/>${X.t(180, 206, 'bac (pesée hydrostatique)', { a: 'middle', s: 10 })}`, { h: 215, lab: 'Matériel' }),
        materiel: ['étuve ventilée réglable à 105 °C et à 50 °C ;', 'balance précise au 1/1000 de la pesée (fiche NF P 94-050 lue), ici 0,01 g ;', 'trousse coupante (anneau à bord biseauté, ici Ø 70 mm × 25 mm), couteau et règle à araser, pied à coulisse ;', 'paraffine et bain de fusion thermostaté, balance à pesée hydrostatique et bac d\'eau ;', 'tares (coupelles), dessiccateur, pinces.'],
        echantillon: '<p>Un bloc ou une carotte <b>intact</b>, conservé dans sa teneur en eau (paraffiné ou sous film) jusqu\'à l\'essai. On taille au moins à 10 mm de la surface remaniée (ISO 17892-2 lue) et on vise un volume d\'au moins 50 cm³. La pesée humide se fait <b>immédiatement</b> pour ne pas perdre d\'eau.</p>',
      },
      sheet: {
        scal: [sc('th', 'Température d\'étuve θ', '°C', 0), sc('D', 'Diamètre de la trousse D', 'mm', 2), sc('H', 'Hauteur de la trousse H', 'mm', 2), sc('mt', 'Trousse vide m<sub>t</sub>', 'g'), sc('mh', 'Trousse + sol humide m<sub>h</sub>', 'g'), sc('mp1', 'Motte m<sub>1</sub>', 'g'), sc('mp2', 'Motte paraffinée m<sub>2</sub>', 'g'), sc('mp3', 'Motte paraffinée dans l\'eau m<sub>3p</sub>', 'g'), sc('rhop', 'ρ de la paraffine', 'g/cm³'), sc('rhos', 'ρ<sub>s</sub> supposé', 'g/cm³')],
        tabs: [{ id: 'sec', t: 'Séchage à l\'étuve (pesées successives)', rowHead: 'n°', dyn: true, newRow: (rows) => ({ t: 24 * (rows.length + 1), m3: '' }),
          cols: [col('t', 'Durée cumulée', 'h', 0), col('m3', 'Trousse + sol sec m<sub>3</sub>', 'g'), col('dm', 'Baisse depuis la pesée précédente', '% m<sub>d</sub>', 3, (r, d) => { const P = d.tabs.sec, i = P.indexOf(r); return i > 0 ? ((+P[i - 1].m3 - +r.m3) / (+r.m3 - +d.scal.mt)) * 100 : NaN; })] }],
      },
      blank: () => ({ scal: { th: '', D: '', H: '', mt: '', mh: '', mp1: '', mp2: '', mp3: '', rhop: '', rhos: '' }, tabs: { sec: [] } }),
      mesInit: (d) => { if (!d.tabs.sec.length) d.tabs.sec = [24, 48].map((t) => ({ t, m3: '' })); if (d.scal.rhop === '') d.scal.rhop = 0.9; if (d.scal.rhos === '') d.scal.rhos = 2.7; return d; },
      gen: (R) => C.genTE(R),
      calc: (d) => C.teneur(d),
      steps: [
        { t: 'Choisir la température de l\'étuve',
          faire: 'Regarde le sol : odeur et couleur sombre (matière organique), cristaux brillants (gypse), latérite ? Règle l\'étuve à <b>105 °C</b> pour un sol insensible à la chaleur, à <b>50 °C</b> pour un sol gypseux, latéritique ou organique (fiche NF P 94-050 lue).',
          pourquoi: 'À 105 °C, la matière organique brûle lentement et le gypse perd son eau de cristallisation : la masse « sèche » baisse trop et w est surestimée.',
          erreur: 'Mettre tous les sols à 105 °C par habitude, ou sortir un sol séché à 50 °C au bout de 24 h alors qu\'il sèche plus lentement.',
          scene: (c) => X.svg(etuve(40, 40, !!c.v.th, c.v.th) + X.t(250, 70, c.T.type, { a: 'middle', s: 12, b: 1 }) + X.t(250, 90, 'aspect du sol', { a: 'middle', s: 10 }) + sol(205, 100, 90, 50), { h: 170 }),
          acts: [105, 50].map((th) => ({ id: 't' + th, lab: `Étuve à ${th} °C`, max: 1, en: (c) => !c.v.th, run: (c) => {
            c.v.th = th; c.d.scal.th = th; c.d.scal.rhos = 2.7; c.d.scal.rhop = 0.9;
            if (th === 105) return c.T.sens ? msg(`${c.T.type} à 105 °C : la masse sèche va baisser en continu (matière organique ou eau du gypse), <b>w sera surestimée</b>.`, 'ko') : msg('105 °C : la température normale pour ce sol.');
            return c.T.sens ? msg(`50 °C : la bonne température pour un ${c.T.type}.`) : msg('50 °C pour un sol courant : admis mais le séchage sera bien plus long ; la norme prévoit 105 °C.', 'warn');
          } })), done: (c) => !!c.v.th },
        { t: 'Prélever à la trousse coupante et peser',
          faire: 'Pèse la trousse vide (m<sub>t</sub>) et mesure D et H au pied à coulisse. Enfonce-la <b>verticalement et sans à-coups</b> dans le bloc en dégageant le sol autour, arase les deux faces à la règle, essuie l\'extérieur et pèse aussitôt (m<sub>h</sub>).',
          pourquoi: 'V = π D² H / 4 n\'est juste que si le sol remplit exactement l\'anneau ; la pesée immédiate évite l\'évaporation.',
          erreur: 'Enfoncer au marteau (le sol se tasse : ρ surestimée) ou laisser un creux à l\'arasage (V surestimé, ρ sous-estimée).',
          scene: (c) => trousse(c.n('pes') ? 4 : c.n('enf') ? 3 : c.n('tare') ? 1 : 0, c.d.scal.mh),
          acts: [
            { id: 'tare', lab: 'Peser la trousse, mesurer D et H', max: 1, run: (c) => { const S = c.d.scal; S.D = +(c.T.D + c.R.n(0, 0.02)).toFixed(2); S.H = +(c.T.H + c.R.n(0, 0.02)).toFixed(2); S.mt = c.T.mt; return msg(`m<sub>t</sub> = ${f(S.mt, 2)} g ; D = ${f(S.D, 2)} mm ; H = ${f(S.H, 2)} mm.`); } },
            { id: 'enf', lab: 'Enfoncer et araser', max: 1, en: (c) => c.n('tare') > 0, run: () => msg('Trousse pleine, faces arasées au ras du métal.') },
            { id: 'pes', lab: 'Peser trousse + sol', max: 1, en: (c) => c.n('enf') > 0, run: (c) => { c.d.scal.mh = +(c.T.mt + c.T.rho * vTE(c.T) + c.R.n(0, 0.004)).toFixed(2); return msg(`m<sub>h</sub> = ${f(c.d.scal.mh, 2)} g, inscrit dans la feuille.`); } },
          ] },
        { t: 'Contrôle par pesée hydrostatique à la paraffine',
          faire: 'Sur une motte voisine, taillée à la main : pèse-la (m<sub>1</sub>), trempe-la dans la paraffine fondue jusqu\'à un enrobage continu, laisse figer et pèse (m<sub>2</sub>), puis pèse-la suspendue <b>dans l\'eau</b> (m<sub>3p</sub>).',
          pourquoi: 'La paraffine empêche l\'eau d\'entrer dans les vides : la perte apparente de masse dans l\'eau, m<sub>2</sub> − m<sub>3p</sub>, vaut ρ<sub>w</sub> (V + V<sub>paraffine</sub>). C\'est la méthode des sols qu\'on ne peut pas tailler à la trousse (sol caillouteux, friable).',
          erreur: 'Laisser des bulles sous la paraffine (V surestimé) ou une paraffine trop chaude qui pénètre dans le sol et le sèche.',
          scene: (c) => paraf(c.n('p3') ? 3 : c.n('p2') ? 2 : 1),
          acts: [
            { id: 'p1', lab: 'Peser la motte', max: 1, run: (c) => { c.d.scal.mp1 = c.T.mp1; return msg(`m<sub>1</sub> = ${f(c.T.mp1, 2)} g.`); } },
            { id: 'p2', lab: 'Paraffiner et peser', max: 1, en: (c) => c.n('p1') > 0, run: (c) => { c.d.scal.mp2 = +(c.T.mp1 + c.T.cire).toFixed(2); return msg(`m<sub>2</sub> = ${f(c.d.scal.mp2, 2)} g (ρ<sub>paraffine</sub> = 0,90 g/cm³, valeur usuelle).`); } },
            { id: 'p3', lab: 'Peser dans l\'eau', max: 1, en: (c) => c.n('p2') > 0, run: (c) => { const T = c.T; c.d.scal.mp3 = +(T.mp1 + T.cire - (T.mp1 / T.rho + T.cire / T.rhop) * C.rhoW(T.th) + c.R.n(0, 0.004)).toFixed(2); return msg(`m<sub>3p</sub> = ${f(c.d.scal.mp3, 2)} g (eau à ${f(T.th, 1)} °C).`); } },
          ] },
        { t: 'Sécher jusqu\'à masse constante',
          faire: 'Mets la trousse et son sol à l\'étuve. Toutes les 24 h, sors-la, laisse refroidir au dessiccateur et pèse (m<sub>3</sub>). On arrête quand deux pesées successives diffèrent de moins de <b>0,1 % de la masse sèche</b> (critère de l\'appli : la fiche lue dit « poids stable » sans chiffre).',
          pourquoi: 'Le temps de séchage dépend du sol et de la température (de quelques heures à plusieurs jours) : seule la masse constante prouve que l\'eau libre est partie.',
          erreur: 'Peser chaud (courants d\'air, la balance dérive) ou s\'arrêter après 24 h sans seconde pesée.',
          scene: (c) => X.svg(etuve(30, 40, !C.teneur(c.d).cst, c.v.th) + X.balance(260, 140, c.d.tabs.sec.length ? `${f(c.d.tabs.sec[c.d.tabs.sec.length - 1].m3, 2)} g` : '— g', { lab: 'balance 0,01 g' }) + `<rect x="232" y="118" width="56" height="18" stroke-width="1.6"/>`, { h: 190 }),
          acts: [{ id: 'sec', lab: 'Étuver 24 h puis peser', en: (c) => !C.teneur(c.d).cst && c.d.tabs.sec.length < 8, run: (c) => {
            const n = c.d.tabs.sec.length + 1; c.d.tabs.sec.push({ t: 24 * n, m3: C.peseeTE(c.T, n, c.v.th, c.R) });
            const R = C.teneur(c.d), dm = R.dm[R.dm.length - 1];
            return n < 2 ? msg(`Après 24 h : m<sub>3</sub> = ${f(R.m3, 2)} g. Une seconde pesée est nécessaire.`, 'warn') : msg(`Après ${24 * n} h : m<sub>3</sub> = ${f(R.m3, 2)} g, baisse de ${f(dm, 3)} % de la masse sèche. ${R.cst ? 'Masse constante : séchage terminé.' : 'Encore plus de 0,1 % : on continue.'}`, R.cst ? 'ok' : 'warn');
          } }],
          done: (c) => C.teneur(c.d).cst,
          state: (c) => `Pesées : ${c.d.tabs.sec.length}.` },
      ],
      inputs: (R, d) => {
        if (R.err) return [];
        const S = d.scal;
        return [
          { k: 'V', lab: 'Volume de la trousse V', u: 'cm³', tol: { rel: 0.005 }, val: R.V, ref: 'Cours, § 2.3.2 (méthode de la trousse coupante)', how: [tx`V = \dfrac{\pi\,D^2 H}{4} = \dfrac{\pi\times${k(+S.D, 2)}^2\times${k(+S.H, 2)}}{4}\ \text{mm}^3 = ${k(R.V, 2)}\ \text{cm}^3`] },
          { k: 'w', lab: 'Teneur en eau w', u: '%', tol: { abs: 0.1 }, val: R.w, ref: 'Cours, § 2.3.1 (formulaire ch. 1, F9)', how: [tx`w = \dfrac{m_h - m_3}{m_3 - m_t} = \dfrac{${k(+S.mh, 2)} - ${k(R.m3, 2)}}{${k(R.m3, 2)} - ${k(+S.mt, 2)}} = ${k(R.w, 2)}\ \%`, '<p class="mut">m<sub>3</sub> : dernière pesée, à masse constante.</p>'] },
          { k: 'rho', lab: 'Masse volumique ρ (trousse)', u: 'g/cm³', tol: { abs: 0.005 }, val: R.rho, ref: 'Cours, § 2.3.2', how: [tx`\rho = \dfrac{m_h - m_t}{V} = \dfrac{${k(R.m, 2)}}{${k(R.V, 2)}} = ${k(R.rho, 3)}\ \text{g/cm}^3`] },
          { k: 'rhod', lab: 'Masse volumique sèche ρ<sub>d</sub>', u: 'g/cm³', tol: { abs: 0.005 }, val: R.rhod, ref: 'Cours, § 2.2 (relation [18])', how: [tx`\rho_d = \dfrac{m_3 - m_t}{V} = \dfrac{${k(R.md, 2)}}{${k(R.V, 2)}} = ${k(R.rhod, 3)}\ \text{g/cm}^3`, tx`\text{contrôle : } \rho/(1+w) = ${k(R.rho / (1 + R.w / 100), 3)}`] },
          { k: 'gd', lab: 'Poids volumique sec γ<sub>d</sub>', u: 'kN/m³', tol: { abs: 0.05 }, val: R.gd, ref: 'Conventions : g = 9,81 m/s² des masses aux poids', how: [tx`\gamma_d = \rho_d\,g = ${k(R.rhod, 3)}\times 9{,}81 = ${k(R.gd, 2)}\ \text{kN/m}^3`, tx`\gamma = \rho\,g = ${k(R.g, 2)}\ \text{kN/m}^3`] },
          { k: 'rhoP', lab: 'Masse volumique ρ (paraffine)', u: 'g/cm³', tol: { abs: 0.01 }, val: R.rhoP, na: 'Il faut m₁, m₂, m₃p et la masse volumique de la paraffine.', ref: 'Cours, § 2.3.2 ; F14 (reconstituée), ρ<sub>w</sub> pris à 1,00 g/cm³', how: [tx`V = \dfrac{m_2 - m_{3p}}{\rho_w} - \dfrac{m_2 - m_1}{\rho_p} = ${k(R.Vp, 2)}\ \text{cm}^3`, tx`\rho = \dfrac{m_1}{V} = ${k(R.rhoP, 3)}\ \text{g/cm}^3`] },
          { k: 'Sr', lab: 'Degré de saturation S<sub>r</sub> (avec ρ<sub>s</sub> supposé)', u: '', tol: { abs: 0.01 }, val: R.Sr, na: 'Il faut ρs.', ref: 'Cours, § 2.2 (relations [7] et [14])', how: [tx`e = \dfrac{\rho_s}{\rho_d} - 1 = \dfrac{${k(R.rs, 2)}}{${k(R.rhod, 3)}} - 1 = ${k(R.e, 3)}`, tx`S_r = \dfrac{w\,\rho_s}{e\,\rho_w} = \dfrac{${k(R.w / 100, 4)}\times${k(R.rs, 2)}}{${k(R.e, 3)}} = ${k(R.Sr, 3)}`] },
        ];
      },
      interp: (R) => {
        if (R.err) return '<p class="empty">Réalise l\'essai (ou saisis tes mesures).</p>';
        const Vs = R.md / R.rs, Vw = (R.m - R.md) / 1;
        let h = '<h2>Diagramme des phases de l\'échantillon de la trousse</h2>' + figBox({ type: 'phases', V: { a: Math.max(0, R.V - Vs - Vw), w: Vw, s: Vs }, W: { w: R.m - R.md, s: R.md }, unite_V: 'cm³', unite_W: 'g', txt: `ρs supposé ${f(R.rs, 2)} g/cm³` });
        h += `<div class="kvs kvs-c">${kv('w', R.w, 1, '%', 'kv-b')}${kv('ρ', R.rho, 3, 'g/cm³')}${kv('ρ<sub>d</sub>', R.rhod, 3, 'g/cm³')}${kv('γ', R.g, 2, 'kN/m³')}${kv('γ<sub>d</sub>', R.gd, 2, 'kN/m³', 'kv-b')}${kv('e', R.e, 3)}${kv('S<sub>r</sub>', R.Sr * 100, 0, '%')}</div>`;
        return h + obs([`Le sol est à w = ${f(R.w, 1)} % pour un poids volumique γ = ${f(R.g, 1)} kN/m³ : c\'est la valeur à prendre pour les contraintes au-dessus de la nappe.`, isN(R.Sr) ? (R.Sr > 1.02 ? 'S<sub>r</sub> dépasse 1 : impossible. Soit ρ<sub>s</sub> supposé est faux (sol organique ou gypseux plus léger : mesure-le au pycnomètre), soit une pesée ou le volume est faux.' : R.Sr > 0.9 ? 'Sol presque saturé : il se comportera comme un sol saturé (chapitre 5).' : `Sol non saturé (S<sub>r</sub> ≈ ${f(R.Sr * 100, 0)} %) : il reste de l'air dans les vides.`) : '', isN(R.ecartP) ? `Les deux méthodes donnent ρ à ${f(Math.abs(R.ecartP), 1)} % près.` : '']);
      },
      checks: (R, d, c) => {
        if (R.err) return [na('Données', esc(R.err))];
        const L = [], S = d.scal;
        L.push(R.P.length < 2 ? { s: 'ko', t: 'Masse constante', why: 'Une seule pesée après étuvage : rien ne prouve que le sol était sec.' } : ck(R.cst, 'Masse constante', `Dernière baisse ${f(R.dm[R.dm.length - 1], 3)} % ≤ ${f(C.CSTE, 1)} % de la masse sèche.`, `Dernière baisse ${f(R.dm[R.dm.length - 1], 3)} % &gt; ${f(C.CSTE, 1)} % : il reste de l'eau, w est sous-estimée. Continue le séchage.`));
        if (c.mode === 'sim' && c.v.th) L.push(c.T.sens ? ck(c.v.th === 50, 'Température d\'étuve adaptée au sol', `${c.T.type} séché à 50 °C : pas de perte de matière autre que l'eau.`, `${c.T.type} séché à 105 °C : matière organique brûlée ou gypse déshydraté, w surestimée (ici d'environ ${f(c.T.xs * 100 * (1 + c.T.w / 100), 0)} points de masse sèche perdus).`) : ck(c.v.th === 105, 'Température d\'étuve adaptée au sol', 'Sol courant séché à 105 °C, comme le prévoit la norme.', 'Sol courant séché à 50 °C : résultat correct si la masse est constante, mais la norme prévoit 105 °C.', 'warn'));
        else L.push(+S.th === 50 || +S.th === 105 ? { s: +S.th === 50 ? 'ok' : 'warn', t: 'Température d\'étuve adaptée au sol', why: +S.th === 50 ? '50 °C : convient à tous les sols, y compris organiques, gypseux et latéritiques.' : '105 °C : correct seulement si le sol n\'est ni organique, ni gypseux, ni latéritique ; vérifie-le.' } : na('Température d\'étuve adaptée au sol', 'Indique 105 ou 50 °C dans la feuille.'));
        L.push(!isN(R.Sr) ? na('S<sub>r</sub> ≤ 1', 'ρ<sub>s</sub> manquant.') : { s: R.Sr <= 1 ? 'ok' : R.Sr <= 1.03 ? 'warn' : 'ko', t: 'S<sub>r</sub> ≤ 1 avec ρ<sub>s</sub> supposé', why: `S<sub>r</sub> = ${f(R.Sr, 3)}. ${R.Sr <= 1 ? 'Cohérent : le volume d\'eau tient dans les vides.' : 'Le volume d\'eau dépasse celui des vides : ρ<sub>s</sub> supposé (' + f(R.rs, 2) + ') est sans doute trop fort pour ce sol, ou une mesure est fausse. Mesure ρ<sub>s</sub> au pycnomètre.'}` });
        L.push(ck(R.V >= 50, 'Volume d\'éprouvette suffisant', `V = ${f(R.V, 1)} cm³ ≥ 50 cm³ (ISO 17892-2 lue).`, `V = ${f(R.V, 1)} cm³ &lt; 50 cm³ : un défaut d'arasage pèse trop sur ρ.`, 'warn'));
        if (isN(R.ecartP)) { const a = Math.abs(R.ecartP); L.push({ s: a <= 2 ? 'ok' : a <= 5 ? 'warn' : 'ko', t: 'Trousse et paraffine concordent', why: `Écart ${f(R.ecartP, 1)} % (seuil de l'appli : 2 %). ${a <= 2 ? 'Les deux volumes sont fiables.' : 'Cherche un arasage imparfait, une bulle sous la paraffine ou une motte remaniée.'}` }); }
        else L.push(na('Trousse et paraffine concordent', 'Pesées à la paraffine incomplètes.'));
        const inc = [];
        if (!(+S.mh > R.m3 && R.m3 > +S.mt)) inc.push('il faut m<sub>t</sub> &lt; m<sub>3</sub> &lt; m<sub>h</sub>');
        if (isN(+S.mp2) && isN(+S.mp3) && !(+S.mp2 > +S.mp1 && +S.mp1 > +S.mp3)) inc.push('il faut m<sub>3p</sub> &lt; m<sub>1</sub> &lt; m<sub>2</sub>');
        L.push(ck(!inc.length, 'Pesées cohérentes', 'Ordre des masses respecté.', inc.join(' ; ') + '.'));
        return L;
      },
      comprendre: {
        points: ['w se rapporte à la <b>masse sèche</b> : w = (m<sub>h</sub> − m<sub>3</sub>)/(m<sub>3</sub> − m<sub>t</sub>), pas à la masse humide.', 'Le sol est sec quand sa masse ne baisse plus : c\'est la <b>masse constante</b>, pas une durée fixe.', 'Sols organiques, gypseux, latéritiques : étuve à <b>50 °C</b>, sinon w est surestimée.', 'La masse volumique demande un échantillon <b>intact</b> : un sol remanié n\'a plus son volume de vides.', 'Paraffine : on retranche le volume de la paraffine, (m<sub>2</sub> − m<sub>1</sub>)/ρ<sub>p</sub>, du volume déplacé.', 'ρ<sub>d</sub> = ρ/(1 + w) est le meilleur contrôle de cohérence entre les trois pesées.', 'S<sub>r</sub> ≤ 1 contrôle à la fois w, ρ<sub>d</sub> et ρ<sub>s</sub> : un S<sub>r</sub> &gt; 1 révèle une erreur.'],
        erreurs: [['Pesée humide faite plus tard (évaporation)', 'm<sub>h</sub> trop faible : w et ρ <b>sous-estimées</b>.'], ['Séchage arrêté avant masse constante', 'm<sub>3</sub> trop forte : w <b>sous-estimée</b>, ρ<sub>d</sub> surestimée.'], ['Sol organique à 105 °C', 'Matière brûlée : m<sub>3</sub> trop faible, w <b>surestimée</b>.'], ['Sol tassé en enfonçant la trousse', 'ρ et ρ<sub>d</sub> <b>surestimées</b>.'], ['Volume de paraffine oublié', 'V surestimé : ρ <b>sous-estimée</b>.']],
        oral: [['Pourquoi peser la trousse dès qu\'elle est arasée ?', 'Parce que le sol perd son eau à l\'air libre : la masse humide et donc w et ρ seraient trop faibles.'], ['Pourquoi paraffiner la motte avant de la peser dans l\'eau ?', 'Sinon l\'eau entre dans les vides : la poussée d\'Archimède ne mesurerait plus que le volume des grains et le sol se déliterait.'], ['Comment savoir que le séchage est fini ?', 'Deux pesées successives, séparées par un nouveau séjour à l\'étuve, donnent la même masse à la précision près.']],
        quiz: [
          { q: 'm<sub>t</sub> = 100 g, m<sub>h</sub> = 290 g, m<sub>3</sub> = 260 g. w vaut…', c: ['10,3 %', '18,75 %', '11,5 %', '15,8 %'], b: 1, x: 'w = (290 − 260)/(260 − 100) = 30/160 = 18,75 %.' },
          { q: 'Un sol organique est séché à 105 °C. w est…', c: ['surestimée', 'sous-estimée', 'inchangée'], b: 0, x: 'La matière organique part avec l\'eau : la masse sèche est trop faible et la masse d\'« eau » trop forte.' },
          { q: 'ρ = 1,95 g/cm³ et w = 25 %. ρ<sub>d</sub> vaut…', c: ['1,56 g/cm³', '2,44 g/cm³', '1,46 g/cm³'], b: 0, x: 'ρ<sub>d</sub> = ρ/(1 + w) = 1,95/1,25 = 1,56 g/cm³.' },
          { q: 'On trouve S<sub>r</sub> = 1,08. Quelle est la conclusion ?', c: ['Le sol est sursaturé', 'Une donnée est fausse (souvent ρ<sub>s</sub> supposé)', 'Il faut arrondir à 1'], b: 1, x: 'S<sub>r</sub> ne peut pas dépasser 1 : le volume d\'eau ne tient pas dans les vides, une donnée est fausse.' },
          { q: 'Pourquoi la paraffine ?', c: ['Pour alourdir la motte', 'Pour empêcher l\'eau d\'entrer dans les vides pendant la pesée dans l\'eau', 'Pour sécher la motte'], b: 1, x: 'Elle rend la motte étanche : la poussée d\'Archimède donne alors le volume total.' },
        ],
      },
      sources: [
        COURS('§ 2.3.1 Teneur en eau, § 2.3.2 Poids volumique (immersion avec paraffine, trousse coupante, moule), formulaire [1]-[27]', 'Leçon et formulaire du chapitre 1 (F9, F14 reconstituée) ; polycopié 2026-2027, § 1.4.1 « Les paramètres indépendants ».'),
        { t: 'Université Mohamed Boudiaf de M\'sila — TP « Détermination de la teneur en eau des sols (NF P 94-050) »', u: 'https://elearning.univ-msila.dz/moodle/mod/resource/view.php?id=159304', note: 'Lu : étuve à 105 °C pour les matériaux insensibles à la chaleur, 50 °C pour les matériaux gypseux, latéritiques ou organiques ; séchage jusqu\'à poids stable (quelques heures à plusieurs jours) ; balance au 1/1000 ; w = (m2 − m3)/(m3 − m1).' },
        { t: 'ISO 17892-2:2014 (extrait iTeh) — Essais de laboratoire sur les sols, partie 2 : masse volumique d\'un sol fin', u: 'https://cdn.standards.iteh.ai/samples/55244/d60c082a49474668922c424fff89e8fa/ISO-17892-2-2014.pdf', note: 'Lu : volume d\'éprouvette d\'au moins 50 cm³, découpe à au moins 10 mm de la surface du bloc, pied à coulisse au 0,02 mm, méthode par immersion avec paraffine, pesée à 0,01 g ou 0,1 %.' },
        USU('Critère de masse constante (0,1 % de la masse sèche entre deux pesées à 24 h), trousse Ø 70 × 25 mm, ρ de la paraffine 0,90 g/cm³ et de l\'eau 1,00 g/cm³ dans F14, ρs supposé 2,70, accord trousse/paraffine à 2 %.'),
      ],
    });

    // ================================================================ 2. pycnomètre
    const flacon = (x, st, air, lab) => {
      const fill = st >= 2 ? 120 : 200;
      let g = `<path d="M${x - 10} 30v40q-34 14-34 64v62h88v-62q0-50-34-64v-40" stroke-width="1.6"/><path d="M${x - 13} 30h26" stroke-width="2"/>`;
      if (st >= 3) g += `<path d="M${x - 9} 34v37q-34 14-34 63v61h86v-61q0-49-34-63v-37z" ${X.wf} stroke="none"/>`;
      else if (st >= 1) g += `<rect x="${x - 43}" y="${fill}" width="86" height="${196 - fill}" ${X.wf} stroke="none"/>`;
      if (st >= 1 || st === -1) g += `<path d="M${x - 40} 196q40-16 80 0z" fill="currentColor" fill-opacity=".45" stroke="none"/>`;
      if (air > 0.01) g += bulles(x - 15, 186, Math.min(14, Math.round(air * 30)));
      return g + X.t(x, 214, lab, { a: 'middle', s: 10.5 });
    };
    ESSAIS.push({
      k: 'pycnometre', t: 'Masse volumique des particules solides (pycnomètre)', ch: [1], norme: 'NF P 94-054', famille: 'Paramètres d\'état',
      d: 'Deux déterminations au pycnomètre à eau : désaération, température, ρs = ms ρw/(m1 + ms − m2), γs et contrôle de la plage du cours.',
      ico: '<path d="M36 6h8v12q14 6 14 22v18H22V40q0-16 14-22z" stroke-width="1.6"/><path d="M24 44h32" stroke-width="1"/><path d="M26 56q14-6 28 0" fill="currentColor" fill-opacity=".4"/>',
      solTxt: (T) => T.type,
      prep: {
        but: '<p>ρ<sub>s</sub> (ou γ<sub>s</sub>, G<sub>s</sub>) relie la masse des grains à leur volume. Sans lui on ne calcule ni e, ni n, ni S<sub>r</sub>, ni la courbe de saturation du Proctor, ni la sédimentométrie (loi de Stokes). Pour la plupart des sols 26 &lt; γ<sub>s</sub> &lt; 28 kN/m³ ; des valeurs plus faibles signalent de la matière organique (cours, § 2.3.3).</p>',
        principe: '<p>Le pycnomètre est un flacon dont on remplit toujours le <b>même volume</b>. On pèse le flacon plein d\'eau seule (m<sub>1</sub>), puis avec la prise de sol sec m<sub>s</sub> et de l\'eau jusqu\'au même trait (m<sub>2</sub>). Les grains ont chassé un volume d\'eau égal au leur : sa masse vaut m<sub>1</sub> + m<sub>s</sub> − m<sub>2</sub>, d\'où V<sub>s</sub> = (m<sub>1</sub> + m<sub>s</sub> − m<sub>2</sub>)/ρ<sub>w</sub> (cours, F15). Il faut chasser l\'air piégé entre les grains et faire les deux pesées à la même température.</p>',
        grandeurs: [['m<sub>s</sub>', 'masse de la prise sèche', 'g', 1], ['m<sub>1</sub>', 'pycnomètre + eau jusqu\'au trait', 'g', 1], ['m<sub>2</sub>', 'pycnomètre + sol + eau jusqu\'au trait', 'g', 1], ['θ<sub>1</sub>, θ<sub>2</sub>', 'températures de l\'eau aux deux pesées', '°C', 1], ['ρ<sub>w</sub>(θ)', 'masse volumique de l\'eau à θ', 'g/cm³'], ['ρ<sub>s</sub>', 'm<sub>s</sub> ρ<sub>w</sub>/(m<sub>1</sub> + m<sub>s</sub> − m<sub>2</sub>)', 'g/cm³'], ['γ<sub>s</sub>, G<sub>s</sub>', 'ρ<sub>s</sub> g ; ρ<sub>s</sub>/ρ<sub>w</sub>', 'kN/m³, —']],
        schema: () => X.svg(flacon(70, 3, 0, 'pycnomètre 100 cm³') + `<path d="M170 60h70v120h-70z" stroke-width="1.4"/><path d="M180 60v-20h50v20" stroke-width="1.2"/>${X.t(205, 196, 'cloche à vide', { a: 'middle', s: 10.5 })}<path d="M300 40v130" stroke-width="3"/><circle cx="300" cy="176" r="6"/>${X.t(300, 196, 'thermomètre 0,1 °C', { a: 'middle', s: 10 })}`, { h: 222, lab: 'Pycnomètre et cloche à vide' }),
        materiel: ['deux pycnomètres de 100 cm³ avec bouchon capillaire (TP de M\'sila lu) ;', 'balance au centième de gramme ;', 'pompe à vide et cloche (ou dessiccateur à vide) pour chasser l\'air ;', 'eau distillée désaérée, pissette, entonnoir à long col ;', 'thermomètre au 0,1 °C (ISO 17892-3 lue) ; étuve, dessiccateur.'],
        echantillon: '<p>Sol séché à l\'étuve et refroidi au dessiccateur, désagrégé au pilon sans casser les grains. Deux prises d\'environ 25 à 30 g (le TP lu prend 30 g pour 100 cm³ ; ISO 17892-3 demande au moins 10 g de matière sèche). Pour un sol organique, sécher à 50 °C.</p>',
      },
      sheet: { tabs: [{ id: 'p', t: 'Déterminations', rowHead: 'prise', dyn: true, rowLab: (r, i) => 'ab'[i] || i + 1, newRow: () => ({ ms: '', m1: '', m2: '', t1: '', t2: '' }),
        cols: [col('ms', 'm<sub>s</sub>', 'g'), col('m2', 'm<sub>2</sub> sol + eau', 'g'), col('t2', 'θ<sub>2</sub>', '°C', 1), col('m1', 'm<sub>1</sub> eau seule', 'g'), col('t1', 'θ<sub>1</sub>', '°C', 1),
          col('rw', 'ρ<sub>w</sub>(θ)', 'g/cm³', 4, (r, d) => C.pycno({ tabs: { p: [r] } }).rows[0].rw), col('rs', 'ρ<sub>s</sub>', 'g/cm³', 3, (r) => C.pycno({ tabs: { p: [r] } }).rows[0].rs)] }] },
      blank: () => ({ scal: {}, tabs: { p: [] } }),
      mesInit: (d) => { if (!d.tabs.p.length) d.tabs.p = [0, 1].map(() => ({ ms: '', m1: '', m2: '', t1: '', t2: '' })); return d; },
      gen: (R) => C.genPy(R),
      calc: (d) => C.pycno(d),
      steps: [
        { t: 'Sécher et peser deux prises', faire: 'Sèche le sol à l\'étuve, laisse-le refroidir au dessiccateur, puis pèse deux prises d\'environ 25 à 30 g (m<sub>s</sub>), une par pycnomètre.', pourquoi: 'ρ<sub>s</sub> se rapporte aux grains secs ; deux déterminations permettent de contrôler la répétabilité.', erreur: 'Peser une prise tiède (la balance dérive) ou perdre des grains en les versant dans le col.',
          scene: (c) => X.svg(etuve(30, 40, !c.n('ms'), 105) + X.balance(260, 150, c.n('ms') ? `${f(c.T.P[0].ms, 2)} g` : '— g', { lab: 'balance 0,01 g' }) + X.tare(260, 134, true), { h: 200 }),
          acts: [{ id: 'ms', lab: 'Peser les deux prises', max: 1, run: (c) => { c.d.tabs.p = c.T.P.map((p) => ({ ms: p.ms, m1: '', m2: '', t1: '', t2: '' })); return msg(`m<sub>s</sub> = ${f(c.T.P[0].ms, 2)} g (a) et ${f(c.T.P[1].ms, 2)} g (b).`); } }] },
        { t: 'Verser le sol et l\'eau distillée', faire: 'Verse chaque prise dans son pycnomètre avec l\'entonnoir, rince l\'entonnoir, puis remplis à moitié d\'eau distillée et agite doucement pour mouiller tous les grains.', pourquoi: 'Un sol bien imbibé libère plus facilement l\'air piégé à l\'étape suivante.', erreur: 'Remplir tout de suite jusqu\'au trait : l\'air ne peut plus s\'échapper.',
          scene: (c) => X.svg(flacon(100, c.n('eau') ? 2 : -1, c.n('eau') ? c.T.P[0].a0 : 0, 'a') + flacon(250, c.n('eau') ? 2 : -1, c.n('eau') ? c.T.P[1].a0 : 0, 'b'), { h: 222 }),
          acts: [{ id: 'eau', lab: 'Verser et mouiller', max: 1, run: () => msg('Sol et eau dans les pycnomètres ; des bulles d\'air restent piégées entre les grains.', 'warn') }] },
        { t: 'Désaérer sous vide', faire: 'Place les pycnomètres sous la cloche et fais le vide par cycles de 15 min, en agitant entre deux cycles, jusqu\'à ce qu\'<b>aucune bulle</b> ne remonte (ISO 17892-3 lue : pompe à vide ou trompe à eau).', pourquoi: 'Chaque bulle prend la place d\'eau : m<sub>2</sub> est trop faible, le volume des grains paraît trop grand et ρ<sub>s</sub> est <b>sous-estimée</b>.', erreur: 'Faire le vide trop brutalement (la suspension mousse et déborde) ou s\'arrêter tant que des bulles montent.',
          scene: (c) => { const kk = c.n('vide'); return X.svg(`<g class="${kk ? 'es-a-shake' : ''}">${flacon(100, 2, C.airPy(c.T.P[0], kk), 'a') + flacon(250, 2, C.airPy(c.T.P[1], kk), 'b')}</g>` + X.t(175, 16, kk ? `vide : ${kk} cycle(s) de 15 min` : 'sous la cloche', { a: 'middle', s: 11 }), { h: 222 }); },
          acts: [{ id: 'vide', lab: 'Faire le vide 15 min', en: (c) => C.airPy(c.T.P[0], c.n('vide')) >= 0.01, run: (c) => { const kk = c.n('vide') + 1, a = Math.max(C.airPy(c.T.P[0], kk), C.airPy(c.T.P[1], kk)); return a < 0.01 ? msg(`Cycle ${kk} : plus aucune bulle ne remonte.`) : msg(`Cycle ${kk} : des bulles remontent encore (≈ ${f(a, 2)} cm³ d'air). Refais un cycle.`, 'warn'); } }],
          done: (c) => C.airPy(c.T.P[0], c.n('vide')) < 0.01 && C.airPy(c.T.P[1], c.n('vide')) < 0.01, state: (c) => `Cycles de vide : ${c.n('vide')}.` },
        { t: 'Compléter au trait, lire la température, peser m<sub>2</sub>', faire: 'Complète à l\'eau distillée désaérée, laisse prendre la température de la salle, mets le bouchon capillaire (l\'eau déborde par le trou), essuie l\'extérieur, <b>lis θ<sub>2</sub></b> et pèse m<sub>2</sub>.', pourquoi: 'Le volume d\'eau dépend de la température : ρ<sub>w</sub>(θ) entre dans le calcul et m<sub>1</sub> devra être pesée à la même température (± 0,5 °C, ISO 17892-3 lue).', erreur: 'Peser avec des gouttes sur le flacon ou une bulle sous le bouchon.',
          scene: (c) => X.svg(flacon(100, 3, 0, 'a') + flacon(250, 3, 0, 'b') + (c.n('m2') ? X.t(175, 16, `θ₂ = ${f(c.d.tabs.p[0].t2, 1)} °C`, { a: 'middle', s: 11, b: 1 }) : ''), { h: 222 }),
          acts: [{ id: 'm2', lab: 'Peser m₂ et lire θ₂', max: 1, run: (c) => { c.v.L = C.mesPy(c.T, c.st.acts['2:vide'] || 0, c.R); c.d.tabs.p.forEach((r, i) => { r.m2 = c.v.L[i].m2; r.t2 = c.v.L[i].t2; }); return msg(`m<sub>2</sub> = ${f(c.v.L[0].m2, 2)} g (a) et ${f(c.v.L[1].m2, 2)} g (b) ; θ<sub>2</sub> = ${f(c.v.L[0].t2, 1)} °C.`); } }] },
        { t: 'Vider, remplir d\'eau seule, peser m<sub>1</sub>', faire: 'Vide et rince chaque pycnomètre, remplis-le d\'eau distillée désaérée jusqu\'au même trait, bouche, essuie, lis θ<sub>1</sub> et pèse m<sub>1</sub>.', pourquoi: 'm<sub>1</sub> donne le volume du flacon en masse d\'eau ; la différence avec m<sub>2</sub> − m<sub>s</sub> est la masse d\'eau chassée par les grains.', erreur: 'Utiliser une valeur de m<sub>1</sub> pesée un autre jour, à une autre température.',
          scene: (c) => X.svg(flacon(100, 3, 0, 'a').replace(/fill-opacity=".45"/, 'fill-opacity="0"') + flacon(250, 3, 0, 'b').replace(/fill-opacity=".45"/, 'fill-opacity="0"') + (c.n('m1') ? X.t(175, 16, `θ₁ = ${f(c.d.tabs.p[0].t1, 1)} °C`, { a: 'middle', s: 11, b: 1 }) : ''), { h: 222 }),
          acts: [{ id: 'm1', lab: 'Peser m₁ et lire θ₁', max: 1, run: (c) => { c.d.tabs.p.forEach((r, i) => { r.m1 = c.v.L[i].m1; r.t1 = c.v.L[i].t1; }); return msg(`m<sub>1</sub> = ${f(c.v.L[0].m1, 2)} g (a) et ${f(c.v.L[1].m1, 2)} g (b) ; θ<sub>1</sub> = ${f(c.v.L[0].t1, 1)} °C.`); } }] },
      ],
      inputs: (R) => {
        if (R.err) return [];
        const a = R.V[0], b = R.V[1], L = [];
        L.push({ k: 'rw', lab: `ρ<sub>w</sub> à θ = ${f(a.th, 2)} °C (prise a)`, u: 'g/cm³', tol: { abs: 0.0002 }, val: a.rw, ref: 'Formule de Thiesen (table de l\'eau) ; θ = moyenne de θ<sub>1</sub> et θ<sub>2</sub>', how: [tx`\rho_w(\theta) = 0{,}999972\left[1 - \dfrac{\theta + 288{,}94}{508\,929\,(\theta + 68{,}13)}(\theta - 3{,}986)^2\right] = ${k(a.rw, 5)}\ \text{g/cm}^3`] });
        R.V.slice(0, 2).forEach((r, i) => L.push({ k: 'rs' + i, lab: `ρ<sub>s</sub> prise ${'ab'[i]}`, u: 'g/cm³', tol: { abs: 0.003 }, val: r.rs, ref: 'Cours, § 2.3.3 (formulaire ch. 1, F15)', how: [tx`m_1 + m_s - m_2 = ${k(r.m1, 2)} + ${k(r.ms, 2)} - ${k(r.m2, 2)} = ${k(r.den, 2)}\ \text{g}`, tx`\rho_s = \dfrac{m_s\,\rho_w}{m_1 + m_s - m_2} = \dfrac{${k(r.ms, 2)}\times${k(r.rw, 4)}}{${k(r.den, 2)}} = ${k(r.rs, 3)}\ \text{g/cm}^3`] }));
        L.push({ k: 'rsm', lab: 'ρ<sub>s</sub> retenue (moyenne)', u: 'g/cm³', tol: { abs: 0.003 }, val: R.rs, ref: 'Moyenne des déterminations (cours : « il faut réaliser des moyennes »)', how: [tx`\rho_s = ${k(R.rs, 3)}\ \text{g/cm}^3`] });
        L.push({ k: 'gs', lab: 'Poids volumique des grains γ<sub>s</sub>', u: 'kN/m³', tol: { abs: 0.05 }, val: R.gs, ref: 'g = 9,81 m/s²', how: [tx`\gamma_s = \rho_s\,g = ${k(R.rs, 3)}\times 9{,}81 = ${k(R.gs, 2)}\ \text{kN/m}^3`, tx`G_s = \rho_s/\rho_w = ${k(R.Gs, 3)}`] });
        if (b) L.push({ k: 'ec', lab: 'Écart entre les deux prises', u: 'g/cm³', tol: { abs: 0.002 }, val: R.ecart, ref: 'Contrôle de répétabilité', how: [tx`|\rho_{s,a} - \rho_{s,b}| = |${k(a.rs, 3)} - ${k(b.rs, 3)}| = ${k(R.ecart, 3)}`] });
        return L;
      },
      interp: (R) => {
        if (R.err) return '<p class="empty">Réalise l\'essai (ou saisis tes mesures).</p>';
        let h = '<h2>ρ<sub>s</sub> face à la plage du cours</h2>' + echelle({ titre: 'Masse volumique des grains ρs (g/cm³)', min: 2.2, max: 3.1, band: [2.6, 2.8, 'majorité des sols (cours)'], marks: [[2.3, '2,3'], [2.5, '2,5'], [2.65, 'quartz'], [2.9, '2,9'], [3.1, '3,1']], vals: R.V.slice(0, 2).map((r, i) => [r.rs, `${'ab'[i]} : ${f(r.rs, 3)}`]) });
        h += `<div class="kvs kvs-c">${kv('ρ<sub>s</sub>', R.rs, 3, 'g/cm³', 'kv-b')}${kv('γ<sub>s</sub>', R.gs, 2, 'kN/m³', 'kv-b')}${kv('G<sub>s</sub>', R.Gs, 3)}${kv('écart a/b', R.ecart, 3, 'g/cm³')}</div>`;
        return h + obs([R.rs < 2.6 ? 'ρ<sub>s</sub> &lt; 2,6 : sol riche en matière organique (ou gypseux) ; il sera compressible, et il faut le sécher à 50 °C.' : R.rs > 2.8 ? 'ρ<sub>s</sub> &gt; 2,8 : minéraux lourds (oxydes de fer des latérites, par exemple) ; valeur plausible si le sol le justifie.' : 'ρ<sub>s</sub> dans la plage habituelle des sols minéraux (quartz : 2,65).', 'Cette valeur remplace la valeur « supposée » dans le calcul de e, S<sub>r</sub>, de la courbe de saturation et de la sédimentométrie.']);
      },
      checks: (R, d, c) => {
        if (R.err) return [na('Données', esc(R.err))];
        const L = [];
        L.push({ s: R.rs >= 2.6 && R.rs <= 2.8 ? 'ok' : 'warn', t: 'Plage usuelle 2,6 – 2,8 g/cm³', why: `ρ<sub>s</sub> = ${f(R.rs, 3)} g/cm³. Le cours donne 26 &lt; γ<sub>s</sub> &lt; 28 kN/m³ pour la majorité des sols (γ<sub>w</sub> = 10 kN/m³, soit 2,6 – 2,8). ${R.rs < 2.6 ? 'Plus faible : matière organique ? sinon de l\'air resté piégé.' : R.rs > 2.8 ? 'Plus fort : minéraux lourds (latérite) ou erreur de pesée.' : ''}` });
        L.push(isN(R.ecart) ? ck(R.ecart <= C.REPY, 'Répétabilité des deux déterminations', `Écart ${f(R.ecart, 3)} ≤ ${f(C.REPY, 2)} g/cm³ (seuil de l'appli).`, `Écart ${f(R.ecart, 3)} &gt; ${f(C.REPY, 2)} g/cm³ : une des deux déterminations est fausse (air, température, pesée) ; refais-en une troisième.`) : { s: 'ko', t: 'Répétabilité des deux déterminations', why: 'Une seule détermination : le cours demande des moyennes, fais-en au moins deux.' });
        const dT = Math.max(...R.V.map((r) => r.dT).filter(isN)), th = R.V.map((r) => r.th);
        L.push(isN(dT) ? ck(dT <= 0.5, 'Même température aux deux pesées', `|θ<sub>1</sub> − θ<sub>2</sub>| ≤ ${f(dT, 1)} °C ≤ 0,5 °C (ISO 17892-3 lue).`, `|θ<sub>1</sub> − θ<sub>2</sub>| = ${f(dT, 1)} °C &gt; 0,5 °C : le volume d'eau du flacon a changé entre m<sub>1</sub> et m<sub>2</sub>, ρ<sub>s</sub> est faussée ; repèse à la même température.`, 'warn') : na('Même température aux deux pesées', 'Saisis θ<sub>1</sub> et θ<sub>2</sub>.'));
        L.push(ck(th.every((t) => t >= 10 && t <= 30), 'Température dans la plage 10 – 30 °C', 'Plage de fonctionnement prévue par ISO 17892-3 (lue).', 'Hors de 10 – 30 °C (ISO 17892-3 lue).', 'warn'));
        if (c.mode === 'sim') { const kk = c.st.acts['2:vide'] || 0; L.push(ck(kk >= 3, 'Désaération complète', `${kk} cycles de vide : plus aucune bulle.`, 'Des bulles restaient : ρ<sub>s</sub> sous-estimée.')); }
        else L.push(na('Désaération complète', 'Non vérifiable sur la feuille : au TP, refais le vide tant qu\'une bulle remonte.'));
        L.push(ck(R.V.every((r) => r.ms >= 10 && r.ms > r.m2 - r.m1 && r.m2 > r.m1), 'Pesées cohérentes', 'm<sub>s</sub> ≥ 10 g (ISO 17892-3 lue) et 0 &lt; m<sub>2</sub> − m<sub>1</sub> &lt; m<sub>s</sub> (les grains sont plus denses que l\'eau).', 'Il faut m<sub>s</sub> ≥ 10 g et 0 &lt; m<sub>2</sub> − m<sub>1</sub> &lt; m<sub>s</sub> : vérifie les pesées et l\'ordre m<sub>1</sub> / m<sub>2</sub>.'));
        return L;
      },
      comprendre: {
        points: ['Le pycnomètre mesure un <b>volume par une masse d\'eau</b> : toujours remplir jusqu\'au même trait.', 'La masse d\'eau chassée par les grains vaut m<sub>1</sub> + m<sub>s</sub> − m<sub>2</sub>.', 'L\'air piégé est l\'ennemi : il fait paraître les grains plus volumineux, ρ<sub>s</sub> trop faible.', 'm<sub>1</sub> et m<sub>2</sub> à la même température ; ρ<sub>w</sub>(θ) entre dans la formule.', 'La plupart des sols : 2,6 &lt; ρ<sub>s</sub> &lt; 2,8 ; plus bas, matière organique ; plus haut, oxydes de fer.', 'Deux déterminations au moins, et leur écart doit être faible.'],
        erreurs: [['Bulles d\'air restées dans le sol', 'm<sub>2</sub> trop faible : ρ<sub>s</sub> <b>sous-estimée</b>.'], ['Gouttes sur la paroi extérieure à la pesée m<sub>2</sub>', 'm<sub>2</sub> trop forte : ρ<sub>s</sub> <b>surestimée</b>.'], ['Prise humide prise pour sèche', 'm<sub>s</sub> trop forte : ρ<sub>s</sub> faussée.'], ['m<sub>1</sub> pesée plus chaude que m<sub>2</sub>', 'm<sub>1</sub> trop faible : ρ<sub>s</sub> <b>sous-estimée</b>.']],
        oral: [['Pourquoi la tare du flacon n\'apparaît-elle pas dans la formule ?', 'Elle est dans m<sub>1</sub> et dans m<sub>2</sub> : elle s\'élimine dans m<sub>1</sub> + m<sub>s</sub> − m<sub>2</sub>.'], ['Que vaut γ<sub>s</sub> du quartz ?', 'Environ 26,7 kN/m³ d\'après le cours (ρ<sub>s</sub> ≈ 2,65 g/cm³).'], ['Pourquoi désaérer sous vide plutôt que secouer ?', 'Les bulles collées aux grains fins ne partent pas en secouant ; le vide les fait gonfler et remonter.']],
        quiz: [
          { q: 'm<sub>s</sub> = 25 g, m<sub>1</sub> = 150 g, m<sub>2</sub> = 165,6 g, ρ<sub>w</sub> = 1. ρ<sub>s</sub> vaut…', c: ['2,60', '2,66', '2,72', '1,60'], b: 1, x: 'ρ<sub>s</sub> = 25/(150 + 25 − 165,6) = 25/9,4 = 2,66 g/cm³.' },
          { q: 'Il reste des bulles d\'air dans le pycnomètre. ρ<sub>s</sub> est…', c: ['surestimée', 'sous-estimée', 'inchangée'], b: 1, x: 'L\'air prend la place d\'eau : m<sub>2</sub> baisse, le dénominateur augmente.' },
          { q: 'On trouve ρ<sub>s</sub> = 2,40 g/cm³. Hypothèse la plus probable ?', c: ['Sol riche en matière organique', 'Sable quartzeux', 'Latérite'], b: 0, x: 'Le cours signale des valeurs plus faibles pour les sols organiques.' },
          { q: 'Pourquoi lire la température ?', c: ['Pour corriger la viscosité', 'Parce que ρ<sub>w</sub> et le volume d\'eau du flacon en dépendent', 'Pour savoir si le sol est sec'], b: 1, x: 'ρ<sub>w</sub>(θ) est dans la formule, et m<sub>1</sub>, m<sub>2</sub> doivent être pesées à la même température.' },
        ],
      },
      sources: [
        COURS('§ 2.3.3 Poids volumique des particules solides γs (pycnomètre, F15) ; ordres de grandeur 26 – 28 kN/m³, quartz 26,7', 'Leçon et formulaire du chapitre 1 (F15) ; polycopié 2026-2027, § 1.4.1.'),
        { t: 'Université de M\'sila — TP de mécanique des sols « Masses volumiques »', u: 'https://elearning.univ-msila.dz/moodle/mod/resource/view.php?id=159305', note: 'Lu : pycnomètre de 100 cm³, prise de 30 g de sable séché et refroidi, demi-remplissage et agitation pour chasser l\'air, remplissage jusqu\'au trou du bouchon, pesées M1, M2, M3, trois essais.' },
        { t: 'ISO 17892-3:2015 (extrait iTeh) — Essais de laboratoire sur les sols, partie 3 : masse volumique des grains', u: 'https://cdn.standards.iteh.ai/samples/55245/a2d098f9538944a1ba4c7cbc06cedbec/ISO-17892-3-2015.pdf', note: 'Lu : au moins 10 g de matière sèche, appareil de vide (pompe ou trompe à eau), thermomètre au 0,1 °C, plage 10 – 30 °C, variation de température ≤ ± 0,5 °C pendant l\'essai.' },
        USU('Écart admissible de 0,02 g/cm³ entre deux déterminations (la norme NF P 94-054, payante, n\'a pas pu être lue), cycles de vide de 15 min, ρw(θ) par la formule de Thiesen.'),
      ],
    });

    // ================================================================ 3. sédimentométrie
    const eprouv = (o) => {
      let g = `<path d="M70 30v178h70V30" stroke-width="1.6"/><path d="M64 208h82" stroke-width="2"/><rect x="71" y="44" width="68" height="163" ${X.wf} stroke="none"/>`;
      if (o.susp) { const tt = o.susp; for (let i = 0; i < 8; i++) { const y = 46 + i * 20, op = Math.max(0.03, Math.min(0.32, 0.28 * (1 - Math.exp(-(i + 1) * 0.5 / tt)) + 0.03)); g += `<rect x="71" y="${y}" width="68" height="20" fill="currentColor" fill-opacity="${op.toFixed(2)}" stroke="none"/>`; } }
      if (o.dens) g += `<g class="es-a-drop"><path d="M104 20v60" stroke-width="2.2"/><ellipse cx="104" cy="104" rx="11" ry="24" stroke-width="1.6"/><path d="M104 128v6" stroke-width="2"/></g>${X.t(150, 40, o.R ? `R = ${o.R}` : 'densimètre', { s: 10.5, b: o.R ? 1 : 0 })}`;
      g += X.t(105, 226, o.lab || 'éprouvette 2 000 cm³', { a: 'middle', s: 10.5 });
      if (o.tem) g += `<path d="M200 60v148h56V60" stroke-width="1.4"/><rect x="201" y="74" width="54" height="133" ${X.wf} stroke="none"/>${X.t(228, 226, 'témoin', { a: 'middle', s: 10.5 })}`;
      if (o.t !== undefined) g += `<circle cx="300" cy="70" r="24" stroke-width="1.4"/><path d="M300 70V52M300 70l12 6" stroke-width="1.6"/>${X.t(300, 112, o.t, { a: 'middle', s: 11, b: 1 })}`;
      if (o.th) g += X.t(300, 140, `θ = ${o.th} °C`, { a: 'middle', s: 10.5 });
      return X.svg(g, { h: 236, lab: 'Éprouvette de sédimentation' });
    };
    const tLab = (t) => (t < 1 ? '30 s' : t < 60 ? `${t} min` : `${t / 60} h`);
    const jRef = (R) => { const i = R.V.findIndex((r) => Math.abs(r.t - 20) < 1e-9); return i >= 0 ? i : Math.floor(R.V.length / 2); };
    ESSAIS.push({
      k: 'sedimentometrie', t: 'Analyse granulométrique par sédimentométrie', ch: [1], norme: 'NF P 94-057', famille: 'Identification des sols fins',
      d: 'Densimètre dans une suspension défloculée : lectures de 30 s à 24 h, loi de Stokes avec η(θ), pourcentages corrigés, raccord au tamisage à 80 µm et pourcentage d\'argile < 2 µm.',
      ico: '<path d="M28 6v52h24V6" stroke-width="1.6"/><path d="M40 4v18" stroke-width="2"/><ellipse cx="40" cy="30" rx="5" ry="9" stroke-width="1.4"/><path d="M30 46h20M30 52h20" stroke-width=".8"/>',
      solTxt: (T) => `${T.type}, ${f(T.f80, 1)} % de passant à 80 µm`.replace(/\./g, ','),
      prep: {
        but: '<p>Sous 80 µm les tamis ne marchent plus (cours, § 3.3.1 ; diapo p. 16). La sédimentométrie complète la courbe granulométrique : elle sépare <b>limons et argiles</b>, donne D<sub>10</sub> d\'un sol fin et le pourcentage d\'<b>argile &lt; 2 µm</b>, qui commande la plasticité, la sensibilité à l\'eau, le gonflement et la perméabilité.</p>',
        principe: '<p>Une particule sphérique qui chute dans l\'eau atteint vite une vitesse limite donnée par la <b>loi de Stokes</b> : v = g (ρ<sub>s</sub> − ρ<sub>w</sub>) D²/(18 η). Au temps t, à la profondeur H<sub>r</sub>, il ne reste en suspension que des grains plus fins que D = √(18 η H<sub>r</sub> / (g (ρ<sub>s</sub> − ρ<sub>w</sub>) t)). Le <b>densimètre</b> lit la masse volumique de la suspension à cette profondeur : elle donne la masse de grains encore suspendus, donc le pourcentage p plus fin que D (cours, F16, F28).</p>',
        grandeurs: [['m', 'masse sèche de la prise (passant à 80 µm)', 'g', 1], ['V', 'volume de la suspension', 'cm³', 1], ['R', 'lecture du densimètre au sommet du ménisque', 'g/cm³', 1], ['θ', 'température de la suspension', '°C', 1], ['C<sub>t</sub>, C<sub>m</sub>, C<sub>d</sub>', 'corrections de température, de ménisque, de défloculant', 'g/cm³', 1], ['R<sub>c</sub>', 'R + C<sub>t</sub> + C<sub>m</sub> + C<sub>d</sub>', 'g/cm³'], ['H<sub>r</sub>', 'profondeur effective du centre de poussée du bulbe', 'cm'], ['D', 'diamètre équivalent (Stokes)', 'mm'], ['p, P', '% de la prise plus fin que D ; P = p × (passant à 80 µm)/100', '%']],
        schema: () => eprouv({ dens: 1, tem: 1, t: 'chrono' }),
        materiel: ['éprouvette de 2 000 cm³ (Ø intérieur 85 mm, fiche d\'Annaba lue) et éprouvette témoin ;', 'densimètre gradué de 0,995 à 1,030 g/cm³ par 0,0005 (fiche d\'Annaba lue), étalonné (profondeur H<sub>r</sub> en fonction de la lecture) ;', 'agitateur mécanique (10 000 tr/min), défloculant : hexamétaphosphate de sodium en solution à 5 % ;', 'thermomètre au 0,1 °C, chronomètre, eau distillée ;', 'tamis de 80 µm, étuve, balance au centième.'],
        echantillon: '<p>On prélève le <b>passant au tamis de 80 µm</b> (récupéré au lavage du tamisage), séché : une prise de <b>80 g</b> dans 2 L, soit 40 g/L (fiche d\'Annaba lue, qui admet 30 à 100 g pour 2 L). On note le passant à 80 µm de l\'échantillon complet, donné par le tamisage : il sert au raccord.</p>',
      },
      sheet: {
        scal: [sc('m', 'Masse sèche de la prise m', 'g'), sc('V', 'Volume de la suspension V', 'cm³', 0), sc('rhos', 'ρ<sub>s</sub> (pycnomètre)', 'g/cm³'), sc('f80', 'Passant à 80 µm (tamisage)', '%', 1), sc('Cm', 'Correction de ménisque C<sub>m</sub>', '', 4), sc('Cd', 'Correction de défloculant C<sub>d</sub>', '', 4), sc('H0', 'H pour R = 1,000 (étalonnage)', 'cm', 2), sc('a', 'Variation de H par 0,001 de R', 'cm', 2), sc('Hc', 'Correction d\'immersion V<sub>b</sub>/2A', 'cm', 2)],
        tabs: [{ id: 'L', t: 'Lectures du densimètre', rowHead: 'n°', dyn: true, newRow: (rows) => ({ t: C.TSED[rows.length] || '', R: '', th: '', Ct: '' }),
          cols: [col('t', 't', 'min', 1), col('R', 'R', 'g/cm³', 4), col('th', 'θ', '°C', 1), col('Ct', 'C<sub>t</sub>', '', 4), col('Rc', 'R<sub>c</sub>', '', 4, (r, d) => C.sedRow(r, d.scal).Rc), col('Hr', 'H<sub>r</sub>', 'cm', 2, (r, d) => C.sedRow(r, d.scal).Hr), col('D', 'D', 'mm', 4, (r, d) => C.sedRow(r, d.scal).D), col('p', 'p', '%', 1, (r, d) => C.sedRow(r, d.scal).p), col('P', 'P', '%', 1, (r, d) => C.sedRow(r, d.scal).P)] }],
      },
      blank: () => ({ scal: { m: '', V: '', rhos: '', f80: '', Cm: '', Cd: '', H0: '', a: '', Hc: '' }, tabs: { L: [] } }),
      mesInit: (d) => { if (!d.tabs.L.length) d.tabs.L = C.TSED.map((t) => ({ t, R: '', th: '', Ct: '' })); return d; },
      gen: (R) => C.genSed(R),
      calc: (d) => C.sedim(d),
      steps: [
        { t: 'Préparer la prise d\'essai', faire: 'Récupère le passant à 80 µm du tamisage, sèche-le et pèse <b>80 g</b> (m). Note le passant à 80 µm de l\'échantillon complet et ρ<sub>s</sub> mesuré au pycnomètre.', pourquoi: 'p se calcule sur la prise ; le raccord au tamisage le ramène à l\'échantillon complet. ρ<sub>s</sub> entre dans Stokes et dans p.', erreur: 'Prendre trop de sol : les grains se gênent en chutant (Stokes ne vaut plus) et la lecture sort de l\'échelle du densimètre.',
          scene: (c) => X.svg(X.balance(180, 150, c.n('m') ? `${f(c.T.m, 2)} g` : '— g', { lab: 'balance 0,01 g' }) + X.tare(180, 134, true) + X.t(180, 60, 'passant au tamis de 80 µm, sec', { a: 'middle', s: 11 }), { h: 200 }),
          acts: [{ id: 'm', lab: 'Peser la prise', max: 1, run: (c) => { const S = c.d.scal, T = c.T; Object.assign(S, { m: T.m, rhos: T.rhos, f80: T.f80 }); return msg(`m = ${f(T.m, 2)} g ; passant à 80 µm de l'échantillon : ${f(T.f80, 1)} % ; ρ<sub>s</sub> = ${f(T.rhos, 2)} g/cm³.`); } }] },
        { t: 'Imbiber avec le défloculant', faire: 'Mets la prise dans le bol de l\'agitateur avec <b>60 cm³</b> de solution d\'hexamétaphosphate de sodium à 5 % (fiche d\'Annaba) et de l\'eau distillée (500 cm³ au total, fiche de Mila), et laisse <b>imbiber 15 h</b> (fiche de Mila).', pourquoi: 'Les particules d\'argile s\'attirent et forment des flocons qui tombent comme de gros grains. Le défloculant les charge et les sépare : chaque particule chute seule.', erreur: 'Une solution de défloculant périmée (plus d\'un mois) : floculation, courbe décalée vers les gros diamètres, argile sous-estimée.',
          scene: (c) => X.svg(`<path d="M120 80v90q0 20 20 20h80q20 0 20-20V80" stroke-width="1.6"/><rect x="121" y="${c.n('imb') ? 110 : 140}" width="118" height="${c.n('imb') ? 78 : 48}" ${X.wf} stroke="none"/>${X.dots(130, 160, 100, 26, 40, 1)}${X.t(180, 214, c.n('imb') ? 'imbibition 15 h' : 'bol de l\'agitateur', { a: 'middle', s: 10.5 })}`, { h: 224 }),
          acts: [{ id: 'imb', lab: 'Imbiber 15 h', max: 1, run: () => msg('Prise imbibée 15 h avec le défloculant.') }] },
        { t: 'Disperser et compléter à 2 000 cm³', faire: 'Agite <b>3 min à 10 000 tr/min</b>, verse dans l\'éprouvette en rinçant le bol à l\'eau distillée, et complète exactement à <b>2 000 cm³</b> (fiches de Mila et d\'Annaba).', pourquoi: 'L\'agitation casse les agrégats ; V doit être connu exactement, il est au numérateur de p.', erreur: 'Laisser du sol dans le bol : m réelle plus petite, tous les p sous-estimés.',
          scene: (c) => eprouv({ susp: c.n('disp') ? 0.01 : 0 }),
          acts: [{ id: 'disp', lab: 'Disperser et compléter', max: 1, run: (c) => { c.d.scal.V = 2000; return msg('Suspension homogène de 2 000 cm³.'); } }] },
        { t: 'Éprouvette témoin et corrections', faire: 'Prépare une éprouvette témoin avec de l\'eau distillée et la même dose de défloculant, à la même température. Lis le densimètre au sommet puis à la base du ménisque (C<sub>m</sub>) et dans la solution de défloculant (C<sub>d</sub>). Relève les constantes d\'étalonnage du densimètre (H en fonction de R).', pourquoi: 'On lit au sommet du ménisque car la suspension est opaque ; le défloculant alourdit le liquide ; la température change ρ<sub>w</sub>. Ces corrections ramènent la lecture à la seule masse de grains (cours, F28).', erreur: 'Oublier C<sub>d</sub> : tous les p sont surestimés.',
          scene: (c) => eprouv({ susp: 0.01, tem: 1, dens: c.n('tem') }),
          acts: [{ id: 'tem', lab: 'Lire le témoin et l\'étalonnage', max: 1, run: (c) => { const T = c.T; Object.assign(c.d.scal, { Cm: T.Cm, Cd: T.Cd, H0: T.H0, a: T.a, Hc: T.Hc }); return msg(`C<sub>m</sub> = +${f(T.Cm, 4)} (fiche de Mila) ; C<sub>d</sub> = ${f(T.Cd, 4)} ; H = ${f(T.H0, 1)} cm pour R = 1,000, ${f(T.a, 2)} cm par 0,001 ; correction d'immersion ${f(T.Hc, 2)} cm.`); } }] },
        { t: 'Agiter, lancer le chronomètre et lire', faire: 'Retourne l\'éprouvette bouchée pendant 1 min, pose-la et déclenche le chronomètre. Lis R (sommet du ménisque) et θ à <b>30 s, 1, 2, 5, 10, 20, 40, 80 min, 4 h et 24 h</b> (fiche de Mila). Laisse le densimètre en place jusqu\'à 2 min ; ensuite plonge-le 15 à 20 s avant chaque lecture puis retire-le et rince-le (fiche d\'Annaba).', pourquoi: 'Chaque lecture donne un point (D, p) : plus le temps passe, plus D est petit. La température change η et ρ<sub>w</sub>, d\'où une correction C<sub>t</sub> à chaque lecture.', erreur: 'Laisser le densimètre dans la suspension entre les lectures : des grains se déposent sur le bulbe et faussent les lectures suivantes.',
          scene: (c) => { const n = c.d.tabs.L.length, t = n ? C.TSED[n - 1] : 0; return eprouv({ susp: c.n('ag') ? Math.max(0.01, t) : 0.01, dens: n > 0, R: n ? f(c.d.tabs.L[n - 1].R, 4) : '', t: c.n('ag') ? (n ? tLab(t) : '0 s') : '—', th: n ? f(c.d.tabs.L[n - 1].th, 1) : '' }); },
          acts: [
            { id: 'ag', lab: 'Agiter 1 min et lancer le chrono', max: 1, run: () => msg('Suspension homogénéisée : le chronomètre tourne.') },
            { id: 'lec', lab: 'Lecture suivante', count: false, en: (c) => c.n('ag') > 0 && c.d.tabs.L.length < C.TSED.length, run: (c) => { const i = c.d.tabs.L.length, L = C.lectSed(c.T, i, c.R); c.d.tabs.L.push(L); return msg(`t = ${tLab(L.t)} : R = ${f(L.R, 4)}, θ = ${f(L.th, 1)} °C (C<sub>t</sub> = ${f(L.Ct, 4)} d'après l'étalonnage).${i === C.TSED.length - 1 ? ' Dernière lecture : passe à l\'onglet Calculer.' : ''}`); } },
          ],
          done: (c) => c.d.tabs.L.length >= C.TSED.length, state: (c) => `Lectures : ${c.d.tabs.L.length}/${C.TSED.length}.` },
      ],
      inputs: (R, d) => {
        if (R.err) return [];
        const j = R.V[jRef(R)], S = d.scal, L = [];
        L.push({ k: 'Rc', lab: `R<sub>c</sub> à t = ${tLab(j.t)}`, u: '', tol: { abs: 0.00005 }, val: j.Rc, ref: 'Cours, diapo p. 17 (formulaire ch. 1, F28)', how: [tx`R_c = R + C_t + C_m + C_d = ${k(j.R, 4)} + ${k(j.Ct, 4)} + ${k(+S.Cm, 4)} + (${k(+S.Cd, 4)}) = ${k(j.Rc, 4)}`] });
        L.push({ k: 'Hr', lab: `H<sub>r</sub> à t = ${tLab(j.t)}`, u: 'cm', tol: { abs: 0.05 }, val: j.Hr, ref: 'Étalonnage du densimètre (forme de la fiche de Mila : H<sub>t</sub> = H − … − H<sub>c</sub>)', how: [tx`H_r = H_0 - 1000\,a\,(R + C_m - 1) - H_c = ${k(+S.H0, 2)} - 1000\times${k(+S.a, 2)}\times${k(j.R + +S.Cm - 1, 4)} - ${k(+S.Hc, 2)} = ${k(j.Hr, 2)}\ \text{cm}`] });
        L.push({ k: 'D', lab: `Diamètre équivalent D à t = ${tLab(j.t)}`, u: 'mm', tol: { rel: 0.02 }, val: j.D, ref: 'Cours, § 3.3.1 : loi de Stokes et η(θ) (formulaire ch. 1, F16)', how: [tx`\eta(\theta) = \dfrac{0{,}00179}{1 + 0{,}03368\,\theta + 0{,}00022\,\theta^2} = ${k(j.eta * 1000, 4)}\times10^{-3}\ \text{Pa·s}\quad(\theta = ${k(j.th, 1)}\ °\text{C})`, tx`D = \sqrt{\dfrac{18\,\eta\,H_r}{g\,(\rho_s - \rho_w)\,t}} = \sqrt{\dfrac{18\times${k(j.eta, 6)}\times${k(j.Hr / 100, 4)}}{9{,}81\times${k((+S.rhos - j.rw) * 1000, 1)}\times${k(j.t * 60, 0)}}}`, tx`D = ${k(j.D / 1000, 7)}\ \text{m} = ${k(j.D, 4)}\ \text{mm}`] });
        L.push({ k: 'p', lab: `p à t = ${tLab(j.t)} (% de la prise)`, u: '%', tol: { abs: 0.5 }, val: j.p, ref: 'Cours, diapo p. 17 (formulaire ch. 1, F28)', how: [tx`p = \dfrac{V}{m}\cdot\dfrac{\rho_s}{\rho_s - \rho_w}\cdot\rho_w\,(R_c - 1) = \dfrac{${k(+S.V, 0)}}{${k(+S.m, 2)}}\cdot\dfrac{${k(+S.rhos, 2)}}{${k(+S.rhos - j.rw, 4)}}\cdot${k(j.rw, 4)}\times${k(j.Rc - 1, 4)} = ${k(j.p, 1)}\ \%`] });
        L.push({ k: 'P', lab: `P à t = ${tLab(j.t)} (% de l'échantillon complet)`, u: '%', tol: { abs: 0.5 }, val: j.P, ref: 'Raccord au tamisage (fiche d\'Annaba lue : p multiplié par le passant au tamis)', how: [tx`P = p\times\dfrac{T_{80}}{100} = ${k(j.p, 1)}\times\dfrac{${k(+S.f80, 1)}}{100} = ${k(j.P, 1)}\ \%`] });
        L.push({ k: 'arg', lab: 'Pourcentage d\'argile &lt; 2 µm (échantillon complet)', u: '%', tol: { abs: 1.5 }, tolWhy: 'lecture sur la courbe', val: R.arg, na: 'La courbe ne descend pas jusqu\'à 2 µm : il manque la lecture à 24 h.', ref: 'Interpolation en log D entre les deux lectures qui encadrent 2 µm (convention de l\'appli)', how: (() => { const a = R.asc, i = a.findIndex((x, n) => n < a.length - 1 && x.D <= 0.002 && a[n + 1].D >= 0.002); return i < 0 ? [] : [tx`(${k(a[i].D, 4)}\ \text{mm} ; ${k(a[i].P, 1)}\ \%)\ \text{et}\ (${k(a[i + 1].D, 4)}\ \text{mm} ; ${k(a[i + 1].P, 1)}\ \%)`, tx`P_{2\,\mu m} = ${k(R.arg, 1)}\ \%`]; })() });
        return L;
      },
      interp: (R) => {
        if (R.err) return '<p class="empty">Réalise l\'essai (ou saisis tes mesures).</p>';
        const pts = R.asc.map((r) => [r.D, r.P]);
        let h = '<h2>Courbe granulométrique de la fraction fine</h2>' + (pts.length >= 2 ? figBox({ type: 'courbe', titre: 'Sédimentométrie raccordée au tamisage', x: { titre: 'Diamètre équivalent D (mm, échelle log)', log: true, min: 0.0005, max: 0.1 }, y: { titre: 'Passant P (% de l\'échantillon)', min: 0, max: 100 }, series: [{ points: pts, marques: true, nom: 'sédimentométrie' }], reperes: isN(R.f80) ? [{ x: 0.08, y: R.f80, txt: 'tamisage' }] : [], verticales: [{ x: 0.002, txt: '2 µm' }, { x: 0.08, txt: '80 µm' }] }) : '');
        h += `<div class="kvs kvs-c">${kv('Argile &lt; 2 µm', R.arg, 1, '%', 'kv-b')}${kv('Limon 2 – 80 µm', R.f80 - R.arg, 1, '%')}${kv('Passant 80 µm', R.f80, 1, '%')}${kv('D le plus fin lu', R.Dmin * 1000, 2, 'µm')}</div>`;
        return h + obs([isN(R.arg) ? `${f(R.arg, 0)} % d'argile (&lt; 2 µm) et ${f(R.f80 - R.arg, 0)} % de limon : ${R.arg > 30 ? 'sol nettement argileux, à confirmer par les limites d\'Atterberg ou la VBS (activité de l\'argile).' : R.arg > 10 ? 'sol limoneux à limono-argileux.' : 'sol surtout limoneux : peu d\'argile, plasticité faible attendue.'}` : 'Sans la lecture à 24 h, la fraction &lt; 2 µm n\'est pas atteinte.', 'La granulométrie donne la <b>quantité</b> d\'argile, pas sa nature : une même teneur en kaolinite ou en montmorillonite donne des comportements très différents (cours, tableau des surfaces spécifiques).']);
      },
      checks: (R, d, c) => {
        if (R.err) return [na('Données', esc(R.err))];
        const S = d.scal, L = [], miss = ['Cm', 'Cd'].filter((x) => !isN(+S[x]) || S[x] === '').concat(R.V.some((r) => !isN(r.Ct)) ? ['Ct'] : []);
        L.push(ck(!miss.length, 'Corrections de température, de ménisque et de défloculant', `R<sub>c</sub> = R + C<sub>t</sub> + C<sub>m</sub> + C<sub>d</sub> appliquée à chaque lecture (C<sub>t</sub> de ${f(Math.min(...R.V.map((r) => r.Ct)), 4)} à ${f(Math.max(...R.V.map((r) => r.Ct)), 4)}).`, `Correction(s) manquante(s) : ${miss.join(', ')}. Sans elles, les p sont faux (C<sub>d</sub> oubliée : p surestimés).`));
        L.push({ s: R.Remax < 1 && R.Dmin >= 0.0002 ? 'ok' : 'warn', t: 'Domaine de validité de la loi de Stokes', why: `Reynolds maximal Re = ρ<sub>w</sub> v D/η = ${f(R.Remax, 3)} ${R.Remax < 1 ? '&lt; 1 : écoulement laminaire autour des grains' : '≥ 1 : grains trop gros, la traînée n\'est plus celle de Stokes'} ; D le plus fin ${f(R.Dmin * 1000, 2)} µm ${R.Dmin >= 0.0002 ? '≥ 0,2 µm' : '&lt; 0,2 µm : le mouvement brownien domine'} (bornes de l'appli, valeurs usuelles).` });
        L.push(ck(R.Dmax <= 0.08, 'Toutes les lectures sous 80 µm', `D de la première lecture : ${f(R.Dmax, 4)} mm ≤ 0,080 mm.`, `D de la première lecture : ${f(R.Dmax, 4)} mm &gt; 0,080 mm : ces grains ont été retirés par le tamis, le point est hors domaine.`, 'warn'));
        L.push(isN(R.ext) && isN(R.f80) ? { s: Math.abs(R.ext - R.f80) <= 5 ? 'ok' : Math.abs(R.ext - R.f80) <= 10 ? 'warn' : 'ko', t: 'Raccord continu avec le tamisage', why: `Prolongée jusqu'à 80 µm, la courbe donne ${f(R.ext, 1)} % pour ${f(R.f80, 1)} % au tamisage (écart ${f(R.ext - R.f80, 1)} points ; seuil de l'appli : 5). ${Math.abs(R.ext - R.f80) <= 5 ? 'Les deux branches se raccordent.' : 'Saut : m, ρ<sub>s</sub>, une correction ou la défloculation sont à revoir.'}` } : na('Raccord continu avec le tamisage', 'Il faut le passant à 80 µm et deux lectures.'));
        L.push(ck(R.mono, 'p décroît avec le temps', 'Chaque lecture donne un p plus faible que la précédente.', 'Un p augmente avec le temps : floculation (défloculant insuffisant), lecture ou correction fausse.'));
        const cg = R.m / R.Vs * 1000;
        L.push(isN(cg) ? ck(cg >= 15 && cg <= 50, 'Concentration de la suspension', `${f(cg, 1)} g/L, dans la plage de 15 à 50 g/L (30 à 100 g pour 2 L, fiche d'Annaba lue).`, `${f(cg, 1)} g/L hors de 15 – 50 g/L : trop concentré, les grains se gênent ; trop dilué, les lectures sont imprécises.`, 'warn') : na('Concentration de la suspension', 'm ou V manquant.'));
        L.push(ck(R.thMax - R.thMin <= 2, 'Température stable', `θ de ${f(R.thMin, 1)} à ${f(R.thMax, 1)} °C : variation ≤ 2 °C (seuil de l'appli).`, `θ varie de ${f(R.thMax - R.thMin, 1)} °C : la fiche d'Annaba conseille alors un bain d'eau.`, 'warn'));
        return L;
      },
      comprendre: {
        points: ['Le diamètre « équivalent » est celui de la sphère de même ρ<sub>s</sub> qui tombe à la même vitesse : les plaquettes d\'argile ne sont pas des sphères.', 'D décroît avec √t : il faut des lectures jusqu\'à 24 h pour atteindre 2 µm.', 'η dépend fortement de θ : 1 °C change η d\'environ 2 %.', 'Le défloculant est indispensable : des flocons tombent comme de gros grains.', 'R<sub>c</sub> = R + C<sub>t</sub> + C<sub>m</sub> + C<sub>d</sub> ramène la lecture à la seule masse des grains.', 'p est rapporté à la prise ; P = p × passant à 80 µm le rapporte à l\'échantillon complet.', 'Les deux branches (tamisage, sédimentométrie) doivent se raccorder à 80 µm.'],
        erreurs: [['Défloculation insuffisante', 'Flocons : D surestimés, argile <b>sous-estimée</b>.'], ['C<sub>d</sub> oubliée', 'R<sub>c</sub> trop fort : tous les p <b>surestimés</b>.'], ['Température non relevée (η à 20 °C par défaut dans une salle à 28 °C)', 'η surestimée : D <b>surestimés</b>.'], ['Densimètre laissé dans la suspension', 'Dépôt sur le bulbe : lectures trop fortes.'], ['Prise trop grosse', 'Chute gênée, lecture hors échelle : courbe fausse.']],
        oral: [['Pourquoi lire au sommet du ménisque ?', 'Parce que la suspension est opaque : on ne voit pas la base du ménisque. C<sub>m</sub> corrige l\'écart.'], ['Pourquoi H<sub>r</sub> change-t-elle d\'une lecture à l\'autre ?', 'Le densimètre flotte plus ou moins selon la masse volumique de la suspension : son centre de poussée descend quand la suspension s\'éclaircit.'], ['Que donne la sédimentométrie que les limites d\'Atterberg ne donnent pas ?', 'La quantité de grains fins par taille ; Atterberg renseigne sur leur activité vis-à-vis de l\'eau.']],
        quiz: [
          { q: 'À un même temps, la suspension est plus chaude de 5 °C. Le diamètre calculé est…', c: ['plus grand', 'plus petit', 'inchangé'], b: 1, x: 'η diminue quand θ augmente : D = √(18 η H<sub>r</sub>/(g Δρ t)) diminue.' },
          { q: 'Pourquoi ajoute-t-on de l\'hexamétaphosphate de sodium ?', c: ['Pour alourdir l\'eau', 'Pour défloculer les argiles', 'Pour tuer les bactéries'], b: 1, x: 'Il sépare les particules d\'argile qui, sinon, s\'agglomèrent et chutent trop vite.' },
          { q: 'p = 60 % à une lecture et le passant à 80 µm vaut 70 %. P vaut…', c: ['60 %', '42 %', '86 %', '70 %'], b: 1, x: 'P = 60 × 70/100 = 42 % de l\'échantillon complet.' },
          { q: 'Jusqu\'à quand faut-il lire pour atteindre 2 µm ?', c: ['20 min', '2 h', '24 h environ'], b: 2, x: 'Avec H<sub>r</sub> ≈ 10 cm, D atteint 2 µm vers une dizaine d\'heures : la lecture à 24 h encadre ce point.' },
        ],
      },
      sources: [
        COURS('§ 3.3.1 Sédimentométrie : loi de Stokes, η(θ), pourcentage p et corrections Ct, Cm, Cd (diapo p. 16-17)', 'Leçon et formulaire du chapitre 1 (F16, F28) ; polycopié 2026-2027, § 1.4.2.'),
        { t: 'Centre universitaire de Mila — TP d\'analyse granulométrique (NF P 94-056 et NF P 94-057)', u: 'https://elearning.centre-univ-mila.dz/a2024/mod/resource/view.php?id=29358', note: 'Lu : particules inférieures à 0,08 mm, imbibition dans 500 cm³ d\'eau distillée et défloculant pendant 15 h, agitation 3 min à 10 000 tr/min, éprouvette complétée à 2 000 cm³, lectures à 0,5 – 1 – 2 – 5 – 10 – 20 – 40 – 80 – 240 – 1 440 min, Cm = 4·10⁻⁴, Rc = R + Ct + Cm + Cd, Ht = H − … − Hc avec Hc = 0,5 Vd/A.' },
        { t: 'Université d\'Annaba — TP « Analyse granulométrique par sédimentométrie »', u: 'https://elearning-deprecated.univ-annaba.dz/mod/resource/view.php?id=18007', note: 'Lu : 80 g pour 2 L (30 à 100 g admis), hexamétaphosphate de sodium à 5 %, éprouvette Ø 85 mm, densimètre 0,995 – 1,030 gradué par 0,0005, lecture au sommet du ménisque, densimètre laissé en place jusqu\'à 2 min puis plongé 15 à 20 s avant chaque lecture, température au 1/10 °C, bain d\'eau si elle varie, p multiplié par le passant au tamis.' },
        USU('Constantes d\'étalonnage du densimètre simulé (H = 16,5 cm pour R = 1,000, 0,30 cm par 0,001, correction d\'immersion 0,60 cm), Ct = ρw(20 °C) − ρw(θ) (dilatation du verre négligée), bornes de Stokes (Re &lt; 1, D ≥ 0,2 µm), écart de raccord de 5 points, variation de température de 2 °C.'),
      ],
    });

    // ================================================================ 4. valeur au bleu de méthylène
    const papier = (L) => {
      let g = `<rect x="200" y="40" width="140" height="140" stroke-width="1.2"/>${X.t(270, 196, 'papier filtre', { a: 'middle', s: 10.5 })}`;
      L.slice(-9).forEach((r, i) => { const x = 222 + (i % 3) * 46, y = 64 + Math.floor(i / 3) * 44; g += `<circle cx="${x}" cy="${y}" r="9" fill="${X.W}" fill-opacity=".85" stroke="none"/>${r.res ? `<circle cx="${x}" cy="${y}" r="15" ${X.ws} stroke-width="3" stroke-opacity=".45"/>` : ''}${X.t(x, y + 30, `${f(r.V, 0)}`, { a: 'middle', s: 8.5 })}`; });
      return g;
    };
    const becher = (on, V, bleu) => `<path d="M40 70v110q0 10 10 10h90q10 0 10-10V70" stroke-width="1.6"/><rect x="41" y="96" width="108" height="93" fill="${X.W}" fill-opacity="${bleu ? Math.min(0.6, 0.12 + V / 400).toFixed(2) : '.1'}" stroke="none"/><g class="${on ? 'es-a-shake' : ''}"><path d="M95 20v150M80 170h30" stroke-width="2"/></g><path d="M150 10v50" stroke-width="2.4"/><path d="M147 60l3 8 3-8" stroke-width="1.2"/>${X.t(150, 8, `burette ${V ? f(V, 0) + ' cm³' : ''}`, { a: 'middle', s: 9.5 })}${X.t(95, 206, on ? 'agitateur 400 tr/min' : 'bécher', { a: 'middle', s: 10.5 })}`;
    const vbsSt = (c) => c.v.b || (c.v.b = { V: 0, mn: 0, last: null, cons: 0 });
    ESSAIS.push({
      k: 'vbs', t: 'Valeur au bleu de méthylène (VBS)', ch: [1], norme: 'NF P 94-068', famille: 'Identification des sols fins',
      d: 'Dosage du bleu adsorbé par l\'argile, test de la tache confirmé 5 fois à 1 min : VBS en g de bleu pour 100 g de sol (fraction 0/2 mm du cours) et classement.',
      ico: '<path d="M18 16v34q0 4 4 4h24q4 0 4-4V16" stroke-width="1.6"/><rect x="19" y="30" width="30" height="23" fill="currentColor" fill-opacity=".35" stroke="none"/><circle cx="64" cy="22" r="5" fill="currentColor"/><circle cx="64" cy="22" r="10" stroke-width="2" stroke-opacity=".5"/>',
      solTxt: (T) => T.aspect,
      prep: {
        but: '<p>La VBS traduit <b>la quantité et l\'activité</b> de la fraction argileuse (cours, § 6.3 ; poly 2026-27, § 1.4.3). Elle classe le sol de sableux (insensible à l\'eau) à très argileux, et c\'est l\'un des deux critères de la classification GTR des remblais (A1 à A4, B, avec I<sub>P</sub>) : elle décide si un sol sera réutilisable et s\'il faudra le traiter à la chaux.</p>',
        principe: '<p>Le bleu de méthylène s\'adsorbe sur la surface des particules d\'argile ; tant qu\'il est adsorbé, il ne colore pas l\'eau. On injecte la solution par doses et on dépose une goutte de suspension sur un papier filtre : centre bleu foncé (sol + bleu adsorbé) entouré d\'une zone humide <b>incolore</b>. Quand toute la surface est saturée, l\'excès de bleu forme une <b>auréole bleu clair</b> autour de la tache. La quantité de bleu consommée mesure la surface spécifique, donc l\'argilosité (cours, § 6.3).</p>',
        grandeurs: [['m<sub>1</sub>', 'masse humide de la prise (fraction 0/2 mm)', 'g', 1], ['w', 'teneur en eau de la fraction', '%', 1], ['C', 'proportion de la fraction 0/2 mm dans le sol sec', '%', 1], ['V', 'volume de solution à 10 g/L injecté au virage', 'cm³', 1], ['m<sub>0</sub>', 'm<sub>1</sub>/(1 + w), masse sèche de la prise', 'g'], ['B', 'masse de bleu : V × 0,01', 'g'], ['VBS', '100 B/m<sub>0</sub> × C/100, g de bleu pour 100 g de sol', 'g/100 g']],
        schema: () => X.svg(becher(1, 0, 1) + papier([{ V: 20, res: 0 }, { V: 25, res: 1 }]), { h: 214, lab: 'Bécher, burette et papier filtre' }),
        materiel: ['solution de bleu de méthylène à 10 g/L, burette ou seringue graduée ;', 'agitateur à ailettes (700 tr/min puis 400 tr/min) et bécher de 3 L (ici, schéma réduit) ;', 'papier filtre, baguette de verre pour prélever la goutte ;', 'tamis de 2 mm, balance au centième, étuve pour la teneur en eau ;', 'eau déminéralisée ou distillée (500 cm³).'],
        echantillon: '<p>Le cours fait l\'essai sur la <b>fraction 0/2 mm</b> et rapporte la VBS à 100 g de sol : on note la proportion C de cette fraction dans le sol sec. (La norme NF P 94-068 travaille sur la fraction 0/5 mm, avec C = proportion de 0/5 mm dans le 0/50 mm : même principe.) La prise est humide ; sa teneur en eau est mesurée à part. Masse : <b>30 à 60 g</b> pour un sol argileux, <b>60 à 120 g</b> pour un sol peu argileux (fiche de TP et techno-science lues).</p>',
      },
      sheet: {
        scal: [sc('m1', 'Masse humide de la prise m<sub>1</sub>', 'g'), sc('w', 'Teneur en eau de la fraction w', '%', 1), sc('C', 'Proportion de 0/2 mm dans le sol sec C', '%', 1), sc('conc', 'Concentration du bleu', 'g/L', 0)],
        tabs: [{ id: 'inj', t: 'Injections et tests de la tache', rowHead: 'n°', dyn: true, newRow: (rows) => ({ V: rows.length ? rows[rows.length - 1].V : 5, mn: 1, res: '' }),
          cols: [col('V', 'V cumulé', 'cm³', 0), col('mn', 'Minute après l\'injection', 'min', 0), col('res', 'Auréole (1 = oui, 0 = non)', '', 0)] }],
      },
      blank: () => ({ scal: { m1: '', w: '', C: '', conc: '' }, tabs: { inj: [] } }),
      mesInit: (d) => { if (d.scal.conc === '') d.scal.conc = 10; if (!d.tabs.inj.length) d.tabs.inj = [{ V: 5, mn: 1, res: '' }]; return d; },
      gen: (R) => C.genVBS(R),
      calc: (d) => C.vbs(d),
      steps: [
        { t: 'Préparer la fraction 0/2 mm', faire: 'Tamise le sol à 2 mm (en lavant les mottes si besoin), pèse les deux fractions pour connaître la proportion C de 0/2 mm dans le sol sec, et prélève à côté de quoi mesurer la teneur en eau w de la fraction.', pourquoi: 'L\'argile est dans la fraction fine ; C ramène le résultat à 100 g de sol complet, w permet de passer de la masse humide à la masse sèche.', erreur: 'Sécher la fraction à 105 °C avant l\'essai : on peut modifier l\'argile. On travaille sur la prise humide et on corrige par w.',
          scene: (c) => X.svg(`<path d="M110 50h140l-12 40h-116z" stroke-width="1.6"/>${X.dots(130, 62, 100, 18, 26, 1.8)}${X.t(260, 76, 'tamis 2 mm', { s: 10.5 })}` + X.balance(180, 160, c.n('frac') ? `C = ${f(c.T.C, 1)} %` : '— g', { lab: 'balance' }), { h: 210 }),
          acts: [{ id: 'frac', lab: 'Tamiser à 2 mm et peser', max: 1, run: (c) => { Object.assign(c.d.scal, { C: c.T.C, w: c.T.w, conc: 10 }); return msg(`Fraction 0/2 mm : C = ${f(c.T.C, 1)} % du sol sec ; teneur en eau w = ${f(c.T.w, 1)} %.`); } }] },
        { t: 'Choisir et peser la prise', faire: 'D\'après l\'aspect du sol, prends <b>30 à 60 g</b> s\'il est argileux, <b>60 à 120 g</b> s\'il est peu argileux, et pèse-la humide (m<sub>1</sub>).', pourquoi: 'Trop de sol argileux consomme des centaines de cm³ de bleu ; trop peu de sol sableux n\'en consomme que quelques cm³ et l\'erreur d\'une dose devient énorme.', erreur: 'Une prise de sable de 30 g : une seule dose de 5 cm³ représente déjà 0,17 g/100 g, tout le domaine des sols sableux.',
          scene: (c) => X.svg(X.balance(180, 150, c.v.m1 ? `${f(c.v.m1, 2)} g` : '— g', { lab: 'balance 0,01 g' }) + X.tare(180, 134, !!c.v.m1) + X.t(180, 60, c.T.aspect, { a: 'middle', s: 11, b: 1 }), { h: 200 }),
          acts: [['pa', 'Prise de 30 à 60 g (sol argileux)', 35, 55], ['pb', 'Prise de 60 à 120 g (peu argileux)', 70, 110]].map(([id, lab, a, b]) => ({ id, lab, max: 1, en: (c) => !c.v.m1, run: (c) => { c.v.m1 = c.d.scal.m1 = +c.R.r(a, b).toFixed(2); const arg = c.T.vbf * c.T.C / 100 > 2.5, good = (id === 'pa') === arg; return msg(`m<sub>1</sub> = ${f(c.v.m1, 2)} g. ${good ? 'Prise adaptée à l\'aspect du sol.' : 'Prise peu adaptée à ce sol : l\'essai sera ' + (arg ? 'long (beaucoup de bleu).' : 'peu précis (peu de bleu).')}`, good ? 'ok' : 'warn'); } })), done: (c) => !!c.v.m1 },
        { t: 'Disperser dans l\'eau', faire: 'Verse la prise dans <b>500 cm³</b> d\'eau déminéralisée et agite à <b>700 tr/min pendant 5 min</b>, puis garde <b>400 tr/min</b> sans jamais arrêter jusqu\'à la fin de l\'essai (fiches lues).', pourquoi: 'Toutes les particules doivent être dispersées pour offrir leur surface au bleu ; l\'arrêt de l\'agitation laisserait décanter l\'argile.', erreur: 'Agiter trop peu : les mottes cachent leur surface, VBS sous-estimée.',
          scene: (c) => X.svg(becher(c.n('disp') > 0, 0, 0), { h: 214 }),
          acts: [{ id: 'disp', lab: 'Agiter 5 min à 700 tr/min', max: 1, run: () => msg('Suspension dispersée ; agitation maintenue à 400 tr/min.') }] },
        { t: 'Doser le bleu et faire les taches', faire: 'Injecte <b>5 cm³</b> de bleu, attends 1 min, fais la tache. Tant qu\'elle n\'a pas d\'auréole, recommence par 5 cm³. À la première auréole, refais une tache <b>chaque minute</b> sans ajouter de bleu : si elle disparaît, ajoute <b>2 cm³</b> et reprends. L\'essai est fini quand l\'auréole reste visible <b>5 fois de suite, de minute en minute</b> (fiches lues).', pourquoi: 'L\'adsorption n\'est pas instantanée : une auréole peut apparaître puis disparaître quand l\'argile finit d\'adsorber. Seule une auréole qui persiste 5 min marque la saturation.', erreur: 'S\'arrêter à la première auréole : VBS sous-estimée. Ou continuer à doser par 5 cm³ près du virage : VBS surestimée.',
          scene: (c) => { const b = vbsSt(c); return X.svg(becher(1, b.V, 1) + papier(c.d.tabs.inj), { h: 214 }); },
          acts: [
            { id: 'gros', lab: 'Doser par 5 cm³ jusqu\'à la première auréole', max: 1, run: (c) => { const b = vbsSt(c), cap = C.capVBS(c.T, c.v.m1); let n = 0; do { b.V += 5; n++; b.last = C.posVBS(cap, b.V, 1) ? 1 : 0; c.d.tabs.inj.push({ V: b.V, mn: 1, res: b.last }); } while (!b.last && b.V < 2000); b.mn = 1; b.cons = 1; return msg(`${n} injection(s) de 5 cm³ : première auréole à V = ${f(b.V, 0)} cm³ (minute 1). Confirme-la de minute en minute.`, 'warn'); } },
            { id: 'inj2', lab: 'Ajouter 2 cm³ (tache à 1 min)', count: false, en: (c) => { const b = vbsSt(c); return b.last === 0 && c.n('gros') > 0; }, run: (c) => { const b = vbsSt(c); b.V += 2; b.mn = 1; b.last = C.posVBS(C.capVBS(c.T, c.v.m1), b.V, 1) ? 1 : 0; b.cons = b.last; c.d.tabs.inj.push({ V: b.V, mn: 1, res: b.last }); return msg(`V = ${f(b.V, 0)} cm³, minute 1 : ${b.last ? 'auréole.' : 'pas d\'auréole, ajoute encore 2 cm³.'}`, b.last ? 'ok' : 'warn'); } },
            { id: 'conf', lab: 'Tache de la minute suivante', count: false, en: (c) => { const b = vbsSt(c); return b.last === 1 && b.cons < 5; }, run: (c) => { const b = vbsSt(c); b.mn += 1; b.last = C.posVBS(C.capVBS(c.T, c.v.m1), b.V, b.mn) ? 1 : 0; b.cons = b.last ? b.cons + 1 : 0; c.d.tabs.inj.push({ V: b.V, mn: b.mn, res: b.last }); return b.last ? msg(`Minute ${b.mn} : l'auréole persiste (${b.cons}/5).${b.cons >= 5 ? ' Virage confirmé : passe à l\'onglet Calculer.' : ''}`) : msg(`Minute ${b.mn} : l'auréole a disparu, le bleu a encore été adsorbé. Ajoute 2 cm³.`, 'warn'); } },
          ],
          done: (c) => vbsSt(c).cons >= 5, state: (c) => { const b = vbsSt(c); return `V cumulé : ${f(b.V, 0)} cm³ · confirmations : ${b.cons}/5.`; } },
      ],
      inputs: (R) => {
        if (R.err) return [];
        return [
          { k: 'm0', lab: 'Masse sèche de la prise m<sub>0</sub>', u: 'g', tol: { abs: 0.1 }, val: R.m0, ref: 'm<sub>0</sub> = m<sub>1</sub>/(1 + w) (cours, § 2.3.1)', how: [tx`m_0 = \dfrac{m_1}{1 + w} = \dfrac{${k(R.m1, 2)}}{1 + ${k(R.w / 100, 3)}} = ${k(R.m0, 2)}\ \text{g}`] },
          { k: 'B', lab: 'Masse de bleu adsorbée B', u: 'g', tol: { abs: 0.002 }, val: R.B, ref: 'Solution à 10 g/L : 0,01 g par cm³', how: [tx`B = V\times\dfrac{${k(R.conc, 0)}}{1000} = ${k(R.Vf, 0)}\times${k(R.conc / 1000, 3)} = ${k(R.B, 3)}\ \text{g}`, '<p class="mut">V : volume pour lequel l\'auréole a tenu aux minutes 1 à 5.</p>'] },
          { k: 'vbf', lab: 'Valeur de bleu de la fraction 0/2 mm', u: 'g/100 g', tol: { rel: 0.01, abs: 0.01 }, val: R.vbf, ref: 'Cours, § 6.3', how: [tx`VB_{0/2} = 100\,\dfrac{B}{m_0} = 100\times\dfrac{${k(R.B, 3)}}{${k(R.m0, 2)}} = ${k(R.vbf, 3)}`] },
          { k: 'VBS', lab: 'VBS du sol', u: 'g/100 g', tol: { rel: 0.01, abs: 0.01 }, val: R.VBS, ref: 'Cours, § 6.3 : g de bleu pour 100 g de sol (fraction 0/2 mm)', how: [tx`VBS = VB_{0/2}\times\dfrac{C}{100} = ${k(R.vbf, 3)}\times${k(R.C / 100, 3)} = ${k(R.VBS, 3)}`] },
          { k: 'cl', lab: 'Classement du cours', type: 'choice', opts: ['sableux', 'limoneux', 'limono-argileux', 'argileux', 'très argileux'], val: R.cl ? R.cl.s : null, ref: 'Cours, § 6.3 (tableau de la VBS)', how: R.cl ? [`<p>VBS = ${f(R.VBS, 2)} → <b>${R.cl.s}</b> : ${R.cl.n} (bornes 0,2 ; 2,5 ; 6 ; 8).</p>`] : [] },
        ];
      },
      interp: (R) => {
        if (R.err) return `<p class="empty">${esc(R.err)}</p>`;
        let h = '<h2>VBS sur l\'échelle du cours</h2>' + echelle({ titre: 'VBS (g de bleu pour 100 g de sol, échelle log)', log: 1, min: 0.05, max: 15, marks: [[0.2, '0,2'], [2.5, '2,5'], [6, '6'], [8, '8']], band: [0.05, 0.2, 'sableux'], vals: [[R.VBS, `VBS = ${f(R.VBS, 2)}`]] });
        h += `<div class="kvs kvs-c">${kv('VBS', R.VBS, 2, 'g/100 g', 'kv-b')}${kv('V au virage', R.Vf, 0, 'cm³')}${kv('m<sub>0</sub>', R.m0, 2, 'g')}${bigVal('Classement', esc(R.cl.s), '', 'kv-b')}</div>`;
        return h + obs([`${R.cl.n[0].toUpperCase() + R.cl.n.slice(1)} (cours, § 6.3).`, R.VBS > 2.5 ? 'Au sens GTR (NF P 11-300, poly 2026-27), avec plus de 35 % de fines ce serait un sol A2 ou plus : sensible à l\'eau, souvent à traiter avant réemploi en remblai.' : R.VBS > 0.2 ? 'Sol sensible à l\'eau : sa portance chute quand il se mouille.' : 'Sol insensible à l\'eau : bon matériau de remblai du point de vue de l\'argilosité.', 'La VBS mesure surface et activité : 5 % de montmorillonite peuvent consommer autant de bleu que 30 % de kaolinite.']);
      },
      checks: (R, d, c) => {
        if (R.err) return [{ s: 'ko', t: 'Virage confirmé 5 fois à 1 min', why: esc(R.err) }, na('Prise adaptée', '—'), na('Dernier ajout de 2 cm³', '—'), na('Données', '—')];
        const L = [];
        L.push({ s: 'ok', t: 'Virage confirmé 5 fois à 1 min', why: `À V = ${f(R.Vf, 0)} cm³, l'auréole est présente aux minutes 1, 2, 3, 4 et 5 (première auréole à ${f(R.V1, 0)} cm³).` });
        const arg = R.VBS > 2.5, okM = arg ? R.m1 >= 30 && R.m1 <= 60 : R.m1 >= 60 && R.m1 <= 120;
        L.push(ck(okM, 'Prise adaptée au sol', `m<sub>1</sub> = ${f(R.m1, 1)} g dans la plage ${arg ? '30 – 60 g (sol argileux)' : '60 – 120 g (sol peu argileux)'} (fiches lues).`, `m<sub>1</sub> = ${f(R.m1, 1)} g hors de la plage ${arg ? '30 – 60 g conseillée pour un sol argileux : essai très long' : '60 – 120 g conseillée pour un sol peu argileux : une dose de bleu pèse trop dans le résultat'}.`, 'warn'));
        L.push(isN(R.dose) ? ck(R.dose <= 2, 'Dernier ajout de 2 cm³ au plus', `Dernier ajout ${f(R.dose, 0)} cm³ : V est connu à 2 cm³ près, soit ± ${f((2 * R.conc / 10) / R.m0 * R.C / 100, 3)} sur la VBS.`, `Dernier ajout ${f(R.dose, 0)} cm³ : près du virage on ajoute par 2 cm³, sinon la VBS est surestimée d'au plus ${f((R.dose * R.conc / 10) / R.m0 * R.C / 100, 3)}.`, 'warn') : { s: 'warn', t: 'Dernier ajout de 2 cm³ au plus', why: 'Le virage a été atteint dès la première dose : la VBS n\'est connue qu\'à une dose près ; prends une prise plus grosse si le sol est sableux.' });
        L.push(ck(R.C > 0 && R.C <= 100 && R.w >= 0 && R.conc === 10, 'Données de calcul', 'C entre 0 et 100 %, w connue, solution à 10 g/L.', 'Vérifie C (0 à 100 %), w et la concentration (10 g/L).'));
        return L;
      },
      comprendre: {
        points: ['Le bleu s\'adsorbe sur la <b>surface</b> des argiles : la VBS mesure surface spécifique et activité.', 'Auréole bleu clair = bleu en excès = surface saturée.', 'L\'adsorption prend du temps : on confirme l\'auréole 5 fois, de minute en minute.', 'Doses de 5 cm³ loin du virage, de 2 cm³ près du virage.', 'VBS en g de bleu pour 100 g de <b>sol</b> : on multiplie par la proportion C de la fraction testée.', 'Bornes du cours : 0,2 ; 2,5 ; 6 ; 8.'],
        erreurs: [['Arrêt à la première auréole', 'Adsorption pas finie : VBS <b>sous-estimée</b>.'], ['Grosses doses jusqu\'au bout', 'Virage dépassé : VBS <b>surestimée</b>.'], ['m<sub>1</sub> humide prise pour m<sub>0</sub>', 'm<sub>0</sub> trop forte : VBS <b>sous-estimée</b>.'], ['Oubli de C', 'VBS de la fraction et non du sol : <b>surestimée</b> pour un sol graveleux.']],
        oral: [['Pourquoi la zone autour de la tache reste-t-elle incolore au début ?', 'Tout le bleu injecté est fixé sur l\'argile ; l\'eau libre qui diffuse dans le papier n\'en contient pas.'], ['Pourquoi la VBS complète-t-elle les limites d\'Atterberg ?', 'Elle se mesure sur des sols peu plastiques où I<sub>P</sub> est imprécis, et donne directement l\'argilosité ; la GTR emploie l\'une ou l\'autre.'], ['Que signifie VBS = 0,1 ?', 'Sol sableux insensible à l\'eau (VBS ≤ 0,2).']],
        quiz: [
          { q: 'V = 30 cm³ (10 g/L), m<sub>0</sub> = 60 g, C = 100 %. VBS vaut…', c: ['0,3', '0,5', '5', '2'], b: 1, x: 'B = 0,30 g ; VBS = 100 × 0,30/60 = 0,5.' },
          { q: 'Une auréole apparaît puis disparaît à la minute suivante. Que fais-tu ?', c: ['L\'essai est fini', 'J\'ajoute 2 cm³ et je recommence les tests', 'J\'ajoute 10 cm³'], b: 1, x: 'L\'argile a fini d\'adsorber le bleu : on ajoute une petite dose et on reconfirme.' },
          { q: 'VBS = 4 : classement du cours ?', c: ['limoneux', 'limono-argileux', 'argileux'], b: 1, x: '2,5 &lt; 4 ≤ 6 : sol limono-argileux, de plasticité moyenne.' },
          { q: 'Le cours exprime la VBS…', c: ['en g de bleu pour 100 g de fines', 'en g de bleu pour 100 g de sol', 'en cm³ de solution'], b: 1, x: 'Pour 100 g de sol (poly, PDF p. 10) ; l\'ancien texte disait « de fines », c\'est corrigé.' },
        ],
      },
      sources: [
        COURS('§ 6.3 Valeur de bleu de méthylène (définition, test de la tache, tableau des classes) ; classification GTR (A1 à A4)', 'Leçon et formulaire du chapitre 1 (§ 5.9 : g de bleu pour 100 g de sol, fraction 0/2 mm ; correction de « 100 g de fines ») ; polycopié 2026-2027, § 1.4.3.'),
        { t: 'Université de Batna 2, Pr Baheddi — TP de géotechnique appliquée, T.P. n° 1 « Bleu de méthylène »', u: 'https://staff.univ-batna2.dz/sites/default/files/baheddi-mohamed/files/les_t.p._geotechnique_appliquee.pdf', note: 'Lu : dispersion à 700 tr/min pendant 5 min puis 400 tr/min sans interruption, dose initiale de 5 cm³, test de la tache sur papier filtre, auréole = test positif, confirmation par 5 tests successifs de minute en minute sans ajout, ajout réduit si l\'auréole disparaît.' },
        { t: 'Livres TP (blog) — « Essai Valeur de bleu de méthylène des sols »', u: 'https://livrestp.blogspot.com/2021/04/essai-valeur-de-bleu-de-methylene-des.html', note: 'Lu : fraction 0/5 mm, 30 à 60 g (argileux) ou 60 à 120 g (peu argileux), 500 cm³ d\'eau, 700 tr/min 5 min, injection de 5 ml puis ajouts de 2 ml, test chaque minute, B = V × 0,01, m0 = m1/(1 + w), VBS = 100 B/m0 (× C si Dmax &gt; 5 mm).' },
        { t: 'Techno-Science — « Essai au bleu de méthylène »', u: 'https://www.techno-science.net/fr/definitions/essai-au-bleu-de-methylene', note: 'Lu : solution à 10 g/L, 500 mL d\'eau, 5 mL puis 2 mL, test chaque minute, positif 5 minutes consécutives, tache de 8 à 12 mm.' },
        USU('Cinétique d\'adsorption simplifiée du simulateur (une auréole peut apparaître jusqu\'à 4 cm³ avant la saturation puis disparaître) et masses de prise tirées dans les fourchettes lues.'),
      ],
    });

    // ================================================================ 5. équivalent de sable
    const esEp = (x, o, lab) => {
      const y0 = 214, s = 4.4, H = (h) => y0 - h * s;
      let g = `<path d="M${x - 16} 36V${y0}h32V36" stroke-width="1.5"/><path d="M${x - 20} ${H(10)}h6M${x - 20} ${H(38)}h6" stroke-width="1"/>`;
      if (o.liq) g += `<rect x="${x - 15}" y="${H(o.liq)}" width="30" height="${o.liq * s - 1}" ${X.wf} stroke="none"/>`;
      if (o.mix) g += `<rect x="${x - 15}" y="${H(o.liq)}" width="30" height="${o.liq * s - 1}" fill="currentColor" fill-opacity=".28" stroke="none"/>`;
      if (o.h1) g += `<rect x="${x - 15}" y="${H(o.h1)}" width="30" height="${(o.h1 - o.h2) * s}" fill="currentColor" fill-opacity=".14" stroke="none"/>`;
      if (o.h2) g += `<rect x="${x - 15}" y="${H(o.h2)}" width="30" height="${o.h2 * s - 1}" fill="currentColor" fill-opacity=".1" stroke="none"/>${X.dots(x - 15, H(o.h2), 30, o.h2 * s, Math.round(o.h2 * 5), 1)}`;
      if (o.lect) g += `<path d="M${x + 18} ${H(o.h1)}h22M${x + 18} ${H(o.h2)}h22M${x + 34} ${H(o.h1)}V${y0}M${x + 26} ${H(o.h2)}V${y0}" stroke-width=".9"/>${X.t(x + 42, H(o.h1) + 4, 'h1', { s: 10 })}${X.t(x + 30, H(o.h2) - 4, 'h2', { s: 10 })}`;
      if (o.pis) g += `<path d="M${x} 10V${H(o.h2) - 4}M${x - 12} ${H(o.h2) - 2}h24" stroke-width="2.2"/>`;
      return g + X.t(x, 230, lab, { a: 'middle', s: 10.5 });
    };
    ESSAIS.push({
      k: 'equivalent-sable', t: 'Équivalent de sable', ch: [1], norme: 'NF EN 933-8 · NF P 18-598', famille: 'Identification des sols grenus',
      d: 'Deux éprouvettes de solution lavante, agitation 90 cycles en 30 s, lavage, repos 20 min, lectures h1 (total) et h2 (sable) : ES = 100 h2/h1 et interprétation.',
      ico: '<path d="M22 4v52h14V4M46 4v52h14V4" stroke-width="1.5"/><rect x="23" y="38" width="12" height="17" fill="currentColor" fill-opacity=".3" stroke="none"/><rect x="47" y="30" width="12" height="25" fill="currentColor" fill-opacity=".3" stroke="none"/><path d="M18 30h4M42 22h4" stroke-width="1"/>',
      solTxt: (T) => `sable 0/5 mm, w = ${f(T.w, 1)} %`,
      prep: {
        but: '<p>Mesurer simplement la <b>proportion d\'éléments fins</b> d\'un sol grenu ou d\'un sable (cours, § 5.1 ; poly 2026-27, § 1.4.4). Quelques pourcents d\'argile suffisent à rendre un sable sensible à l\'eau, mauvais pour un remblai drainant, une couche de forme ou un béton. Essai rapide de chantier, très employé en géotechnique routière.</p>',
        principe: '<p>Dans une éprouvette, une <b>solution lavante</b> disperse les fines puis les fait floculer. Après agitation et lavage, le sable se dépose vite au fond, tandis que les fines restent au-dessus en un <b>floculat</b> volumineux. Après un temps fixé (20 min), on mesure h<sub>1</sub>, hauteur totale (sable + floculat), et h<sub>2</sub>, hauteur du sable : ES = 100 h<sub>2</sub>/h<sub>1</sub> (cours, F19 : sens des hauteurs d\'après la figure du poly ; sa phrase dit l\'inverse).</p>',
        grandeurs: [['h<sub>1</sub>', 'hauteur totale : sable + floculat', 'cm', 1], ['h<sub>2</sub>\'', 'hauteur du sable lue à vue', 'cm', 1], ['h<sub>2</sub>', 'hauteur du sable lue au piston', 'cm', 1], ['ES', '100 h<sub>2</sub>/h<sub>1</sub> (au piston)', '—'], ['ESV', '100 h<sub>2</sub>\'/h<sub>1</sub> (à vue)', '—']],
        schema: () => X.svg(esEp(110, { liq: 38, h1: 18, h2: 10, lect: 1 }, 'éprouvette') + esEp(250, { liq: 38, h1: 18, h2: 10, pis: 1 }, 'avec piston') + X.t(60, 140, 'trait sup.', { a: 'end', s: 9 }) + X.t(60, 174, 'trait inf.', { a: 'end', s: 9 }), { h: 240, lab: 'Éprouvettes d\'équivalent de sable' }),
        materiel: ['deux éprouvettes graduées (Ø intérieur 32 mm, hauteur 430 mm, deux traits repères ; fiche de Tlemcen lue) et bouchons ;', 'solution lavante (chlorure de calcium, glycérine, formol), bonbonne placée 1 m au-dessus des éprouvettes, tube laveur ;', 'agitateur électrique : 90 allers-retours en 30 s, course 20 cm ;', 'piston taré de 1 kg avec manchon ; règle graduée en mm ;', 'tamis de 5 mm (cours), balance, chronomètre, entonnoir.'],
        echantillon: '<p>On prend la <b>fraction inférieure à 5 mm</b> (cours ; NF P 18-598 : 0/5 mm ; NF EN 933-8 : 0/2 mm ; fiche d\'Annaba : 0/4 mm). Deux prises de <b>120 g de matériau sec</b> ; si le sable est humide, on pèse 120 (1 + w) g (fiche d\'Annaba).</p>',
      },
      sheet: {
        scal: [sc('w', 'Teneur en eau du sable w', '%', 1), sc('t', 'Durée de repos avant lecture', 'min', 0)],
        tabs: [{ id: 'ep', t: 'Lectures', rowHead: 'éprouvette', dyn: true, rowLab: (r, i) => 'AB'[i] || i + 1, newRow: () => ({ h1: '', h2v: '', h2: '' }),
          cols: [col('h1', 'h<sub>1</sub> total', 'cm', 1), col('h2v', 'h<sub>2</sub>\' à vue', 'cm', 1), col('h2', 'h<sub>2</sub> au piston', 'cm', 1), col('ESV', 'ESV', '', 1, (r) => (100 * +r.h2v) / +r.h1), col('ES', 'ES', '', 1, (r) => (100 * +r.h2) / +r.h1)] }],
      },
      blank: () => ({ scal: { w: '', t: '' }, tabs: { ep: [] } }),
      mesInit: (d) => { if (!d.tabs.ep.length) d.tabs.ep = [0, 1].map(() => ({ h1: '', h2v: '', h2: '' })); if (d.scal.t === '') d.scal.t = 20; return d; },
      gen: (R) => C.genES(R),
      calc: (d) => C.equiv(d),
      steps: [
        { t: 'Préparer deux prises de 120 g', faire: 'Tamise à 5 mm, mesure la teneur en eau et pèse deux prises de <b>120 (1 + w) g</b> de sable humide, soit 120 g de sec chacune.', pourquoi: 'La hauteur de sable dépend de la masse introduite ; à masse sèche fixée, les éprouvettes sont comparables.', erreur: 'Sécher le sable à l\'étuve : les fines s\'agglomèrent et se dispersent mal (on corrige plutôt par w).',
          scene: (c) => X.svg(X.balance(180, 150, c.n('pr') ? `${f(120 * (1 + c.T.w / 100), 1)} g` : '— g', { lab: 'balance' }) + X.tare(180, 134, true), { h: 200 }),
          acts: [{ id: 'pr', lab: 'Tamiser et peser les prises', max: 1, run: (c) => { c.d.scal.w = c.T.w; return msg(`w = ${f(c.T.w, 1)} % : chaque prise humide pèse 120 × ${f(1 + c.T.w / 100, 3)} = ${f(120 * (1 + c.T.w / 100), 1)} g.`); } }] },
        { t: 'Remplir et verser le sable', faire: 'Remplis chaque éprouvette de solution lavante jusqu\'au <b>trait inférieur</b>, verse la prise à l\'entonnoir, tapote le fond pour chasser les bulles et laisse reposer <b>10 min</b>.', pourquoi: 'Le repos imbibe les fines et les décolle des grains avant l\'agitation.', erreur: 'Verser trop vite : du sable reste collé à la paroi au-dessus du liquide.',
          scene: (c) => X.svg(esEp(110, { liq: 10, h2: c.n('rem') ? 9 : 0 }, 'A') + esEp(250, { liq: 10, h2: c.n('rem') ? 9 : 0 }, 'B'), { h: 240 }),
          acts: [{ id: 'rem', lab: 'Remplir, verser, repos 10 min', max: 1, run: () => msg('Sable imbibé dans la solution lavante depuis 10 min.') }] },
        { t: 'Agiter 90 cycles en 30 s', faire: 'Bouche l\'éprouvette, fixe-la sur l\'agitateur et lance <b>90 allers-retours en 30 s</b>, course de 20 cm (fiches lues).', pourquoi: 'L\'agitation normalisée décolle toutes les fines de la même façon d\'un essai à l\'autre.', erreur: 'Agiter à la main sans compter : l\'énergie change et l\'ES aussi.',
          scene: (c) => X.svg(`<g class="${c.n('ag') ? 'es-a-shake' : ''}">${esEp(110, { liq: 10, mix: c.n('ag') }, 'A') + esEp(250, { liq: 10, mix: c.n('ag') }, 'B')}</g>`, { h: 240 }),
          acts: [{ id: 'ag', lab: 'Agiter 90 cycles', max: 1, run: () => msg('90 cycles en 30 s : sable et fines en suspension.') }] },
        { t: 'Laver au tube laveur', faire: 'Éprouvette verticale, descends le tube laveur en le tournant pour laver les parois, enfonce-le jusqu\'au fond pour faire remonter les fines, puis remonte-le lentement ; retire-le quand le liquide atteint le <b>trait supérieur</b>.', pourquoi: 'Le lavage fait remonter les fines au-dessus du sable et règle le volume total de liquide.', erreur: 'Retirer le tube trop vite : du sable remonte dans le floculat.',
          scene: (c) => X.svg(esEp(110, { liq: c.n('lav') ? 38 : 10, mix: 1 }, 'A') + esEp(250, { liq: c.n('lav') ? 38 : 10, mix: 1 }, 'B') + `<path d="M180 6v${c.n('lav') ? 30 : 180}" stroke-width="2"/>${X.t(186, 20, 'tube laveur', { s: 10 })}`, { h: 240 }),
          acts: [{ id: 'lav', lab: 'Laver jusqu\'au trait supérieur', max: 1, run: () => msg('Liquide au trait supérieur ; le repos commence.') }] },
        { t: 'Repos 20 min sans vibration', faire: 'Laisse les éprouvettes <b>20 min</b> sans les toucher ni les secouer (fiches lues).', pourquoi: 'Le floculat se tasse lentement : la norme fixe la durée pour que les résultats soient comparables. Lu trop tôt, h<sub>1</sub> est trop grand et ES trop faible.', erreur: 'Poser les éprouvettes sur une paillasse qui vibre (agitateur voisin) : le floculat se tasse plus.',
          scene: (c) => { const t = 5 * c.n('att'), L = C.lectES(c.T, t, { n: () => 0 }); return X.svg(esEp(110, { liq: 38, h1: L[0].h1, h2: L[0].h2 }, 'A') + esEp(250, { liq: 38, h1: L[1].h1, h2: L[1].h2 }, 'B') + X.t(180, 20, `repos : ${t} min`, { a: 'middle', s: 11, b: 1 }), { h: 240 }); },
          acts: [{ id: 'att', lab: 'Attendre 5 min', count: false, en: (c) => c.n('att') < 4, run: (c) => { const t = 5 * c.n('att') + 5; c.d.scal.t = t; return msg(`${t} min de repos.${t >= 20 ? ' Les lectures sont possibles.' : ' Le floculat se tasse encore.'}`, t >= 20 ? 'ok' : 'warn'); } }],
          done: (c) => c.n('att') >= 4, state: (c) => `Repos : ${5 * c.n('att')} min / 20.` },
        { t: 'Lire h<sub>1</sub>, h<sub>2</sub>\' puis h<sub>2</sub> au piston', faire: 'À la règle, lis h<sub>1</sub> (haut du floculat) et h<sub>2</sub>\' (haut du sable, à vue). Descends ensuite lentement le piston jusqu\'au contact du sable, et lis h<sub>2</sub> au manchon.', pourquoi: 'La limite sable/floculat est floue à l\'œil ; le piston s\'enfonce dans les fines et s\'arrête sur le sable : h<sub>2</sub> au piston est plus objectif.', erreur: 'Laisser tomber le piston : il s\'enfonce dans le sable et h<sub>2</sub> est trop faible.',
          scene: (c) => { const L = c.v.L; return X.svg(esEp(110, L ? { liq: 38, h1: L[0].h1, h2: L[0].h2, lect: 1, pis: c.n('pis') } : { liq: 38, h1: 0 }, 'A') + esEp(250, L ? { liq: 38, h1: L[1].h1, h2: L[1].h2, lect: 1, pis: c.n('pis') } : { liq: 38 }, 'B'), { h: 240 }); },
          acts: [
            { id: 'reg', lab: 'Lire h1 et h2\' à la règle', max: 1, run: (c) => { c.v.L = C.lectES(c.T, 5 * (c.st.acts['4:att'] || 0), c.R); c.d.tabs.ep = c.v.L.map((x) => ({ h1: x.h1, h2v: x.h2v, h2: '' })); return msg(`A : h<sub>1</sub> = ${f(c.v.L[0].h1, 1)} cm, h<sub>2</sub>' = ${f(c.v.L[0].h2v, 1)} cm ; B : h<sub>1</sub> = ${f(c.v.L[1].h1, 1)} cm, h<sub>2</sub>' = ${f(c.v.L[1].h2v, 1)} cm.`); } },
            { id: 'pis', lab: 'Descendre le piston, lire h2', max: 1, en: (c) => c.n('reg') > 0, run: (c) => { c.d.tabs.ep.forEach((r, i) => { r.h2 = c.v.L[i].h2; }); return msg(`h<sub>2</sub> au piston : A ${f(c.v.L[0].h2, 1)} cm, B ${f(c.v.L[1].h2, 1)} cm.`); } },
          ] },
      ],
      inputs: (R) => {
        if (R.err) return [];
        const L = R.V.slice(0, 2).map((r, i) => ({ k: 'ES' + i, lab: `ES éprouvette ${'AB'[i]}`, u: '', tol: { abs: 0.2 }, val: r.ES, ref: 'Cours, § 5.1 (formulaire ch. 1, F19)', how: [tx`ES = 100\,\dfrac{h_2}{h_1} = 100\times\dfrac{${k(r.h2, 1)}}{${k(r.h1, 1)}} = ${k(r.ES, 1)}`] }));
        L.push({ k: 'ES', lab: 'ES retenu (moyenne)', u: '', tol: { abs: 0.3 }, val: R.ES, ref: 'Moyenne des deux éprouvettes (fiche d\'Annaba lue)', how: [tx`ES = ${R.V.slice(0, 2).map((r) => k(r.ES, 1)).join('\\ ;\\ ')} \Rightarrow ${k(R.ES, 1)}`] });
        L.push({ k: 'ESV', lab: 'ESV (lecture à vue, moyenne)', u: '', tol: { abs: 0.3 }, val: R.ESV, na: 'Lectures à vue manquantes.', ref: 'Fiches lues : ESV = 100 h₂\'/h₁', how: [tx`ESV = 100\,\dfrac{h_2'}{h_1} \Rightarrow ${k(R.ESV, 1)}`] });
        L.push({ k: 'cl', lab: 'Interprétation', type: 'choice', opts: ['très argileux', 'plastique', 'non plastique', 'propre'], val: R.cl ? R.cl.s : null, ref: 'Repères du cours (0, 20, 40, 100) ; intervalles de l\'appli', how: R.cl ? [`<p>ES = ${f(R.ES, 1)} : <b>${R.cl.s}</b>, ${R.cl.n}. Intervalles de l'appli entre les repères du cours : &lt; 20, 20 – 40, 40 – 70, ≥ 70.</p>`] : [] });
        return L;
      },
      interp: (R) => {
        if (R.err) return '<p class="empty">Réalise l\'essai (ou saisis tes mesures).</p>';
        let h = '<h2>ES sur l\'échelle du cours</h2>' + echelle({ titre: 'Équivalent de sable ES', min: 0, max: 100, marks: [[0, 'argile'], [20, 'plastique'], [40, 'non plastique'], [100, 'sable propre']], vals: [[R.ES, `ES = ${f(R.ES, 0)}`], [R.ESV, `ESV = ${f(R.ESV, 0)}`]] });
        h += `<div class="kvs kvs-c">${kv('ES (piston)', R.ES, 1, '', 'kv-b')}${kv('ESV (à vue)', R.ESV, 1)}${kv('écart A/B', R.ecart, 1)}${bigVal('Interprétation', esc(R.cl.s), '', 'kv-b')}</div>`;
        return h + obs([`ES = ${f(R.ES, 0)} : ${R.cl.n}.`, R.ES >= 70 ? 'Sable propre : convient aux usages exigeants (béton, drainage) du point de vue des fines (fiche d\'Annaba : sable propre à partir de 70 au piston).' : R.ES >= 40 ? 'Quelques fines non plastiques : acceptable pour un remblai courant, à surveiller pour un béton (fiche d\'Annaba : moins de 60 = sable argileux pour bétons de qualité).' : 'Beaucoup de fines plastiques : le sol est sensible à l\'eau ; complète par une VBS ou les limites d\'Atterberg.', 'L\'ES compare des <b>volumes</b> : un floculat d\'argile active est très volumineux, d\'où un ES faible même pour quelques pourcents d\'argile.']);
      },
      checks: (R, d, c) => {
        if (R.err) return [na('Données', esc(R.err))];
        const L = [];
        L.push(isN(R.t) ? ck(R.t >= 20 && R.t <= 21, 'Repos de 20 min', `Lecture après ${f(R.t, 0)} min de repos, comme le prévoient les fiches lues.`, `Lecture après ${f(R.t, 0)} min : ${R.t < 20 ? 'trop tôt, le floculat n\'est pas tassé : h<sub>1</sub> trop grand, ES sous-estimé' : 'trop tard, le floculat s\'est trop tassé : ES surestimé'}.`) : na('Repos de 20 min', 'Indique la durée de repos dans la feuille.'));
        L.push(R.V.length >= 2 ? ck(R.ecart <= 4, 'Deux éprouvettes concordantes', `Écart ${f(R.ecart, 1)} ≤ 4 (fiche d'Annaba lue).`, `Écart ${f(R.ecart, 1)} &gt; 4 : l'essai est à refaire (fiche d'Annaba lue).`) : { s: 'ko', t: 'Deux éprouvettes concordantes', why: 'Une seule éprouvette : l\'essai se fait sur deux prises en parallèle.' });
        L.push(ck(R.rows.every((r) => !(r.h1 > 0) || ((!isN(r.h2) || r.h2 <= r.h1) && (!isN(r.h2v) || r.h2v <= r.h1))), 'h<sub>2</sub> ≤ h<sub>1</sub>', 'Le sable est sous le floculat : 0 ≤ ES ≤ 100.', 'Une hauteur de sable dépasse h<sub>1</sub> : lecture inversée ? (h<sub>1</sub> = total, h<sub>2</sub> = sable, figure du cours).'));
        L.push(ck(R.rows.every((r) => !isN(r.h2) || !isN(r.h2v) || r.h2 <= r.h2v + 0.05), 'Piston sous la lecture à vue (ES ≤ ESV)', 'Le piston traverse les fines déposées sur le sable : h<sub>2</sub> ≤ h<sub>2</sub>\'.', 'h<sub>2</sub> au piston dépasse la lecture à vue : piston posé sur le floculat, ou lecture inversée.', 'warn'));
        L.push(ck(R.rows.every((r) => !(r.h1 > 0) || r.h1 < 38), 'Floculat sous le trait supérieur', 'h<sub>1</sub> &lt; hauteur du liquide : lecture possible.', 'h<sub>1</sub> atteint le liquide : sol trop argileux pour cet essai, fais une VBS.', 'warn'));
        return L;
      },
      comprendre: {
        points: ['h<sub>1</sub> = hauteur totale, h<sub>2</sub> = hauteur du sable (figure du cours) : ES = 100 h<sub>2</sub>/h<sub>1</sub> ≤ 100.', 'La solution lavante disperse puis flocule les fines : le floculat occupe un grand volume.', 'Agitation, lavage et repos de 20 min sont normalisés : l\'ES dépend du mode opératoire.', 'Le piston donne une lecture du sable plus objective que l\'œil.', 'Deux éprouvettes, écart ≤ 4, on garde la moyenne.', 'ES faible = beaucoup de fines ou fines actives ; la VBS précise leur nature.'],
        erreurs: [['Lecture avant 20 min', 'Floculat pas tassé : h<sub>1</sub> trop grand, ES <b>sous-estimé</b>.'], ['Vibrations pendant le repos', 'Floculat trop tassé : ES <b>surestimé</b>.'], ['Piston lâché brusquement', 'h<sub>2</sub> trop faible : ES <b>sous-estimé</b>.'], ['h<sub>1</sub> et h<sub>2</sub> inversés (phrase du poly)', 'ES &gt; 100 : résultat absurde.']],
        oral: [['Pourquoi le floculat est-il si haut alors qu\'il y a peu de fines ?', 'Les flocons d\'argile emprisonnent beaucoup de solution : leur volume apparent est très supérieur à leur masse.'], ['Pourquoi deux lectures, à vue et au piston ?', 'La limite sable/floculat est floue à l\'œil ; le piston s\'arrête sur le sable et donne une valeur plus reproductible.'], ['Un ES de 25 : que fais-tu ensuite ?', 'Sol plastique : je mesure la VBS ou les limites d\'Atterberg sur les fines pour classer le sol.']],
        quiz: [
          { q: 'h<sub>1</sub> = 25 cm, h<sub>2</sub> = 10 cm. ES vaut…', c: ['40', '250', '60', '15'], b: 0, x: 'ES = 100 × 10/25 = 40 : sol non plastique (repère du cours).' },
          { q: 'On lit après 10 min au lieu de 20. ES est…', c: ['surestimé', 'sous-estimé', 'inchangé'], b: 1, x: 'Le floculat n\'est pas encore tassé : h<sub>1</sub> est trop grand.' },
          { q: 'Les deux éprouvettes donnent 52 et 60. Que fais-tu ?', c: ['Je garde 56', 'Je refais l\'essai', 'Je garde 60'], b: 1, x: 'Écart 8 &gt; 4 : l\'essai est à refaire.' },
          { q: 'Un sable pur et propre donne…', c: ['ES = 0', 'ES = 40', 'ES ≈ 100'], b: 2, x: 'Pas de floculat : h<sub>1</sub> = h<sub>2</sub>, ES = 100.' },
        ],
      },
      sources: [
        COURS('§ 5.1 Essai d\'équivalent de sable (F19, figure de l\'éprouvette, repères 0, 20, 40, 100)', 'Leçon et formulaire du chapitre 1 (F19 : h1 total, h2 sable d\'après la figure ; la phrase du poly inverse les hauteurs) ; polycopié 2026-2027, § 1.4.4.'),
        { t: 'Université d\'Annaba — TP « Équivalent de sable » (EN 933-8)', u: 'https://elearning-deprecated.univ-annaba.dz/mod/resource/view.php?id=14773', note: 'Lu : 120 g de sable sec (120 (1 + w) si humide), solution au trait inférieur, repos 10 min, agitation 90 allers-retours en 30 s course 20 cm, lavage au tube jusqu\'au trait supérieur, repos 20 min sans vibration, h1, h2\' à vue, h2 au piston de 1 kg, deux éprouvettes, essai à répéter si elles diffèrent de plus de 4, moyenne ; classes 60, 70, 80 (piston).' },
        { t: 'Université de M\'sila, Dr Amriou — TP n° 6 « Équivalent de sable, NF P 18-598 »', u: 'https://elearning.univ-msila.dz/moodle/mod/resource/view.php?id=66858', note: 'Lu : 120 g de la fraction 0/5 mm, solution au premier trait, repos 10 min, 90 cycles en 30 s, lavage, repos 20 min, h1 (sable + floculat), h2 (sable), ESV et ESP au piston, ES = h2/h1 × 100.' },
        { t: 'Université de Tlemcen — TP de matériaux, « Propreté des granulats » (NF P 18-597)', u: 'https://ft.univ-tlemcen.dz/assets/uploads/pdf/departement/gc/tp/proprete_granulats.pdf', note: 'Lu : éprouvettes Ø 32 mm × 430 mm à deux traits, 2 éprouvettes, solution lavante (chlorure de calcium, glycérine, formol), course 20 cm, piston de 1 kg.' },
        USU('Intervalles d\'interprétation &lt; 20, 20 – 40, 40 – 70, ≥ 70 construits entre les repères du cours ; tolérance de 20 à 21 min sur le repos.'),
      ],
    });
  })();

// ---- essais/e3.ui.js
  // ================================================================ Lot E3 : compactage (Proctor, CBR, densité en place) et eau (perméamètres, pompage)
  (function () {
    const C = E3C, X = ESX, k = X.k, f = X.f;
    const isN = (v) => typeof v === 'number' && isFinite(v);
    const ck = (s, t, why) => ({ s, t, why });
    const pc = (v, d = 1) => `${f(v, d)} %`;
    // puissance de 10 : HTML et KaTeX
    const sciH = (v, d = 2) => { if (!isN(v) || v <= 0) return '—'; const e = Math.floor(Math.log10(v)); return `${f(v / 10 ** e, d)} × 10<sup>${e < 0 ? '−' + -e : e}</sup>`; };
    const kS = (v, d = 3) => { if (!isN(v)) return '\\text{—}'; if (v !== 0 && Math.abs(v) < 0.01) { const e = Math.floor(Math.log10(Math.abs(v))); return `${k(v / 10 ** e, d)}\\cdot10^{${e}}`; } return k(v, d); };
    const obs = (L) => `<div class="lab-obs"><div class="lab-obs-h">Conclusion</div>${L.map((x) => `<p>${x}</p>`).join('')}</div>`;
    const kv = (L) => `<div class="kvs kvs-c">${L.map(([a, b, u]) => bigVal(a, b, u || '', 'kv-b')).join('')}</div>`;
    const empty = '<p class="empty">Réalise l\'essai (ou saisis tes mesures) pour obtenir les courbes et la conclusion.</p>';
    // colonnes de teneur en eau (tare, humide, sec)
    const WC = [{ k: 'm1', lab: 'm<sub>1</sub> tare', u: 'g' }, { k: 'm2', lab: 'm<sub>2</sub> humide', u: 'g' }, { k: 'm3', lab: 'm<sub>3</sub> sec', u: 'g' }];
    const wTex = (m1, m2, m3, w) => `w = \\dfrac{m_2 - m_3}{m_3 - m_1}\\times100 = \\dfrac{${k(m2, 2)} - ${k(m3, 2)}}{${k(m3, 2)} - ${k(m1, 2)}}\\times100 = ${k(w, 2)}\\ \\%`;
    const REFW = 'Cours, partie 1°, § 2.3.1 (formulaire ch. 1, F9)';
    // ---------------------------------------------------------------- sources communes (lues)
    const S = {
      c2: { t: 'Cours de mécanique des sols du Pr Makhaly Ba (UFR SI), chapitre 2 — Le compactage des sols : essai Proctor, courbe de saturation, CBR, contrôle du compactage, spécifications', note: 'Leçon et formulaire du chapitre 2 (G1 à G17, § 2 et 5) ; polycopié 2026-2027, ch. 2 (§ 2.1 à 2.4).' },
      c3: { t: 'Cours de mécanique des sols du Pr Makhaly Ba (UFR SI), chapitre 3 — Loi de Darcy, perméamètres, ordres de grandeur de k, essai de pompage (Dupuit)', note: 'Leçon et formulaire du chapitre 3 (F6, F7, F8, F8b, F8c) ; polycopié 2026-2027, § 3.7 et 3.9 ; corrigé de l\'exercice 9 du TD 3 (td3-v3-ex9).' },
      msila: { t: 'Université de M\'sila — TP « Essai Proctor (NF P 94-093) »', u: 'https://elearning.univ-msila.dz/moodle/mod/resource/view.php?id=159311', note: 'Lu : 5 essais au moins, 6 de préférence ; environ 15 kg (moule Proctor) ou 33 kg (moule CBR) pour 6 points ; choix du moule selon D (≤ 5 mm : Proctor admis ; 5 à 20 mm : CBR) ; moule Proctor 101,6 × 117 mm, 948 cm³ ; moule posé sur un bloc d\'au moins 100 kg ; après la dernière couche le sol doit dépasser d\'environ 1 cm ; arasement depuis le centre ; deux prises de teneur en eau (haut et bas) ; écart de 2 % entre points, 4 % au plus ; départ 4 à 5 % sous l\'optimum.' },
      msilaCbr: { t: 'Université de M\'sila — page de cours « Essai CBR »', u: 'https://elearning.univ-msila.dz/moodle/mod/resource/view.php?id=142227', note: 'Lu : indices IPI, CBR immédiat et CBR après immersion ; lectures à 0,625 – 1,25 – 2 – 2,5 – 5 – 7,5 – 10 mm ; immersion de 4 jours avec lecture du gonflement au comparateur ; ICBR = max(I2,5 ; I5) ; force de référence 19,93 kN à 5 mm (le cours retient 19,95).' },
      afnorCbr: { t: 'AFNOR — fiche de la norme NF P 94-078 (titre)', u: 'https://norminfo.afnor.org/consultation/nf-p94-078/sols-reconnaissance-et-essais-indice-cbr-apres-immersion-indice-cbr-immediat-indice-portant-immediat-mesure-sur-echantillon-compacte-dans-le-moule-cbr/48275', note: 'Lu seulement le titre : « Indice CBR après immersion — Indice CBR immédiat — Indice portant immédiat — Mesure sur échantillon compacté dans le moule CBR ». Le texte de la norme est payant et n\'a pas été lu.' },
      tpub: { t: 'US Navy, Engineering Aid — « Adjusting the zero point of the curve » (essai CBR)', u: 'https://engineeringtraining.tpub.com/14070/css/Figure-13-12-Adjusting-The-Zero-Point-Of-The-Curve-281.htm', note: 'Lu : si la courbe commence concave, tracer la tangente à la partie la plus raide, la prolonger jusqu\'à l\'axe des enfoncements : ce point devient la nouvelle origine, et les lectures de référence sont décalées d\'autant ; si l\'indice à 5 mm (0,2 in) dépasse celui à 2,5 mm, refaire l\'essai.' },
      slide: { t: 'Présentation « Les essais géotechniques en laboratoire et in situ » (SlideShare)', u: 'https://fr.slideshare.net/slideshow/les-essais-gotechniques-en-laboratoire-et-in-situ/67084567', note: 'Lu : CBR (NF P 94-078) immergé 4 jours (96 h), surcharge par disques annulaires de 2,265 kg, piston de 19,35 cm² ; densitomètre à membrane : embase fixée, lecture V₁, trou d\'environ 10 cm, tout le matériau recueilli dans un seau couvert, lecture V₂, teneur en eau au réchaud sur place.' },
      utaSc: { t: 'University of Texas at Arlington — Soil Mechanics Lab Manual, « Sand Cone Test » (ASTM D1556)', u: 'https://uta.pressbooks.pub/soilmechanics/?p=291', note: 'Lu : étalonnage du sable dans un moule de volume connu (V = 0,00095 m³), masse de sable remplissant le cône mesurée à part, trou de 10 à 15 cm, sol recueilli en sac, V = (W₅ − W₆ − W<sub>cône</sub>)/ρ<sub>sable</sub>, ρ<sub>d</sub> = ρ/(1 + w).' },
      utaPerm: { t: 'University of Texas at Arlington — Soil Mechanics Lab Manual, « Permeability Test »', u: 'https://uta.pressbooks.pub/soilmechanics/chapter/permeability-test/', note: 'Lu : charge constante pour les sols perméables, charge variable pour les sols peu perméables ; désaération ; trois mesures de volume et de temps ; correction k₂₀ = k<sub>T</sub> η<sub>T</sub>/η₂₀ avec la table de viscosité (18 °C : 0,01056 ; 20 : 0,01005 ; 22 : 0,00958 ; 25 : 0,00894 ; 28 : 0,00836 ; 30 : 0,00801 poise).' },
      d2434: { t: 'ASTM D2434 — Permeability of granular soils (constant head), copie de l\'Université d\'Utah', u: 'https://my.civil.utah.edu/~bartlett/PLCC/General%20Info/ASTM%20D-2434%20Constant%20Head%20Test.pdf', note: 'Lu : régime permanent sans dérive des manomètres avant de mesurer ; gradient h/L de 0,2 à 0,3 (lâche) et 0,3 à 0,5 (dense) ; écoulement laminaire = proportionnalité v–i ; correction à 20 °C par le rapport des viscosités ; diamètre ≥ 8 à 12 fois le plus gros grain.' },
      d5084: { t: 'ASTM D5084-00 (extrait iTeh) — Hydraulic conductivity of saturated porous materials using a flexible wall permeameter', u: 'https://cdn.standards.iteh.ai/samples/16731/e873afe827fb47aeb81396e11555da1a/ASTM-D5084-00.pdf', note: 'Lu : gradient maximal recommandé 2 (k de 10⁻⁵ à 10⁻⁶ m/s), 5 (10⁻⁶ à 10⁻⁷), 10 (10⁻⁷ à 10⁻⁸), 20 (10⁻⁸ à 10⁻⁹), 30 (moins de 10⁻⁹) ; arrêt quand quatre valeurs successives de k sont à ± 25 % de leur moyenne (k ≥ 10⁻¹⁰ m/s) ; température lue à 0,1 °C.' },
      oieau: { t: 'Office International de l\'Eau — « Essais de pompage » (2007), support de formation', u: 'https://www.pseau.org/outils/ouvrages/oieau_essais_de_pompage_2007.pdf', note: 'Lu : régime permanent = rabattements devenus négligeables aux piézomètres ; piézomètres en général à 10 à 100 m de l\'ouvrage, plus près en nappe libre ; rabattement maximal b/3 en nappe libre ; rayon d\'action = distance où le rabattement est nul ; débit constant supposé ; mêmes pas de temps pour la remontée que pour la descente.' },
    };
    const USU = (t) => ({ t: 'Valeurs usuelles de l\'appli (non normatives)', note: t });

    // ---------------------------------------------------------------- scènes communes
    // moule (Proctor ou CBR) : couches compactées, rehausse, dame
    function moule(o = {}) {
      const cbr = o.cbr, x = cbr ? 116 : 130, w = cbr ? 128 : 100, y = 92, h = cbr ? 104 : 96, n = o.nl || 3, fil = o.fill || 0;
      let g = `<rect x="${x - 14}" y="${y + h}" width="${w + 28}" height="10" stroke-width="1.6"/>${X.t(x + w + 22, y + h + 9, 'embase', { s: 10.5 })}`;
      g += `<rect x="${x}" y="${y}" width="${w}" height="${h}" stroke-width="1.8"/>${X.t(x + w + 22, y + h / 2, cbr ? 'moule CBR' : 'moule Proctor', { s: 10.5 })}`;
      if (!o.sansRehausse) g += `<rect x="${x}" y="${y - 30}" width="${w}" height="30" stroke-width="1.3" stroke-dasharray="${o.arase ? '3 3' : '0'}"/>${X.t(x + w + 22, y - 12, o.arase ? 'rehausse retirée' : 'rehausse', { s: 10.5 })}`;
      const hl = (h + (o.arase ? 0 : 8)) / n;
      for (let i = 0; i < Math.min(fil, n); i++) { const yy = y + h - (i + 1) * hl; g += `<rect x="${x + 1}" y="${yy.toFixed(1)}" width="${w - 2}" height="${hl.toFixed(1)}" fill="currentColor" fill-opacity="${0.18 + 0.05 * (i % 2)}" stroke-width=".6" stroke-dasharray="2 2"/>`; }
      if (cbr && o.disque) g += `<rect x="${x + 1}" y="${y + h - 14}" width="${w - 2}" height="14" stroke-width="1"/>${X.t(x - 6, y + h - 4, 'disque', { s: 10, a: 'end' })}`;
      if (o.dame) {
        const ytop = y - 30, cx = x + w / 2;
        g += `<rect x="${cx - 7}" y="${ytop - 62}" width="14" height="10" stroke-width="1.2"/><g class="es-a-drop"><path d="M${cx} ${ytop - 52}v28" stroke-width="2.2"/><rect x="${cx - 16}" y="${ytop - 26}" width="32" height="20" rx="2" fill="currentColor" fill-opacity=".45" stroke-width="1.4"/></g>`;
        (o.dame + (o.coups ? ' · ' + o.coups : '')).split(' · ').forEach((t, i) => { g += X.t(x + w + 22, 16 + i * 14, t, { s: 10.5 }); });
      }
      if (o.bal) g += X.balance(x + w / 2, y + h + 34, o.bal, { lab: 'balance 1 g' });
      if (o.txt) g += X.t(180, 228, o.txt, { a: 'middle', s: 11, b: 1 });
      return X.svg(g, { lab: 'Moule de compactage', h: o.bal ? 246 : 232 });
    }
    function etuvePesee(on, txt) {
      return X.svg(X.etuve(30, 50, on, 'étuve 105 °C') + X.tare(110, 100, true) + X.balance(250, 150, txt, { lab: 'balance 0,01 g' }) + X.tare(250, 136, true), { lab: 'Étuve et balance', h: 200 });
    }
    // bac de malaxage avec ajout d'eau
    function bac(txt, eau) {
      let g = `<path d="M90 120h180l-14 56h-152z" stroke-width="1.6"/><path d="M106 130q74-26 148 0v40h-148z" fill="currentColor" fill-opacity=".26" stroke="none"/>${X.dots(110, 136, 140, 30, 40, 1.2)}`;
      if (eau) g += `<g class="es-a-shake"><path d="M214 40l30 10-6 30-28-8z" stroke-width="1.3"/><path d="M218 56l20 6" ${X.ws}/></g>${X.arrow(220, 86, 200, 116, { w: 1 })}${X.t(250, 40, 'éprouvette graduée', { s: 10.5 })}`;
      g += X.t(180, 200, txt || 'bac de malaxage', { a: 'middle', s: 11, b: 1 });
      return X.svg(g, { lab: 'Préparation d\'une portion', h: 214 });
    }

    // ================================================================ 1. PROCTOR
    const prRow = (r, d) => { const w = C.wDe(+r.m1, +r.m2, +r.m3), g = (C.G * (+r.Mt - +d.scal.Mm)) / +d.scal.V; return { w, gd: g / (1 + w / 100) }; };
    const ENOM = { normal: 'Proctor normal', modifie: 'Proctor modifié' };
    ESSAIS.push({
      k: 'proctor', t: 'Essai Proctor normal et modifié', ch: [2], norme: 'NF P 94-093', famille: 'Compactage', lab: 'proctor',
      d: 'Compactage de 5 à 6 portions à teneurs en eau croissantes, pesées, teneurs en eau, courbe γ<sub>d</sub>(w), optimum, courbe de saturation et contrôle de l\'énergie.',
      ico: '<rect x="24" y="22" width="32" height="30" stroke-width="1.6"/><path d="M18 52h44" stroke-width="2"/><path d="M40 4v12" stroke-width="2"/><rect x="33" y="14" width="14" height="8" fill="currentColor" fill-opacity=".4"/><path d="M26 40h28M26 31h28" stroke-width=".8" stroke-dasharray="2 2"/>',
      solTxt: (T) => `${T.type}, ${ENOM[T.en]} demandé, moule ${T.moule === 'cbr' ? 'CBR' : 'Proctor'}`,
      prep: {
        but: '<p>Trouver la <b>teneur en eau optimale</b> w<sub>opt</sub> et le <b>poids volumique sec maximal</b> (γ<sub>d</sub>)<sub>max</sub> d\'un sol pour une énergie de compactage donnée. Ce sont les références du chantier : on arrose ou on aère l\'emprunt pour l\'amener près de w<sub>opt</sub>, et on contrôle le compactage en place par rapport à (γ<sub>d</sub>)<sub>max</sub> (spécification « γ<sub>d</sub> &gt; 95 % du Proctor modifié », cours). Proctor normal pour les <b>remblais</b>, Proctor modifié pour les compactages plus poussés (<b>routes, pistes d\'aérodrome</b>).</p>',
        principe: '<p>On compacte le sol <b>par couches</b> dans un moule de volume connu avec une <b>dame</b> de masse donnée qui tombe d\'une hauteur constante : l\'énergie par unité de volume est fixée (cours, tableau des énergies). On pèse le sol compacté et on mesure sa teneur en eau : on en tire γ<sub>d</sub> = γ/(1 + w). On recommence à des teneurs en eau croissantes. Côté sec, l\'eau lubrifie les grains et γ<sub>d</sub> augmente ; côté humide, l\'eau prend la place des grains et γ<sub>d</sub> diminue. Aucun point ne peut dépasser la <b>courbe de saturation</b> γ<sub>d</sub> = G<sub>s</sub>γ<sub>w</sub>/(1 + wG<sub>s</sub>) (zone « impossible »).</p>',
        grandeurs: [['M<sub>m</sub>, M<sub>t</sub>', 'moule vide avec embase ; moule + sol compacté arasé', 'g', 1], ['V', 'volume du moule (948 ou 2 296 cm³)', 'cm³', 1], ['m<sub>1</sub>, m<sub>2</sub>, m<sub>3</sub>', 'pesées de la prise de teneur en eau', 'g', 1], ['w', 'teneur en eau du point', '%'], ['γ, γ<sub>d</sub>', 'poids volumique humide g(M<sub>t</sub> − M<sub>m</sub>)/V ; sec γ/(1 + w)', 'kN/m³'], ['w<sub>opt</sub>, (γ<sub>d</sub>)<sub>max</sub>', 'sommet de la courbe', '%, kN/m³'], ['S<sub>r</sub>', 'degré de saturation w G<sub>s</sub>/e à l\'optimum', '%'], ['E', 'énergie M g h N<sub>coups</sub> N<sub>couches</sub>/V', 'kJ/dm³']],
        schema: () => moule({ fill: 2, nl: 3, dame: 'dame 2,490 kg · chute 30,5 cm', coups: '25 coups/couche' }),
        materiel: ['moule Proctor (Ø 10,2 cm, h 11,7 cm, 948 cm³) ou moule CBR (Ø 15,2 cm, 2 296 cm³ utiles) avec embase et rehausse (collier) ;', 'dame Proctor normal (2,490 kg, chute 30,5 cm) ou modifié (4,540 kg, chute 45,7 cm) ;', 'bloc ou dalle de béton rigide sous le moule (au moins 100 kg selon le TP de M\'sila) ;', 'règle à araser, bacs de malaxage, éprouvette graduée, truelle ;', 'balance au gramme (moule) et au centième (tares), étuve à 105 °C, tamis de 5 et 20 mm.'],
        echantillon: '<p>Prévoir environ <b>15 kg</b> (moule Proctor) ou <b>33 kg</b> (moule CBR) pour 6 points (TP de M\'sila, NF P 94-093). Le matériau est émotté sans écraser les grains, séché à l\'air pour partir <b>4 à 5 % sous l\'optimum</b>, puis partagé en 5 ou 6 portions. Choix du moule par le plus gros grain D : D ≤ 5 mm, moule Proctor admis ; 5 &lt; D ≤ 20 mm, moule CBR ; au-delà de 20 mm, écrêter à 20 mm (refus ≤ 25 %). γ<sub>s</sub> est connu par l\'essai au pycnomètre (chapitre 1).</p>',
      },
      sheet: {
        scal: [{ k: 'Mm', lab: 'Moule vide + embase M<sub>m</sub>', u: 'g', dec: 0 }, { k: 'V', lab: 'Volume du moule V', u: 'cm³', dec: 0 }, { k: 'gs', lab: 'γ<sub>s</sub> (pycnomètre)', u: 'kN/m³', dec: 1 }, { k: 'M', lab: 'Masse de la dame', u: 'kg', dec: 3 }, { k: 'H', lab: 'Hauteur de chute', u: 'cm', dec: 1 }, { k: 'Nc', lab: 'Coups par couche', u: '', dec: 0 }, { k: 'Nl', lab: 'Nombre de couches', u: '', dec: 0 }],
        tabs: [{ id: 'pts', t: 'Points de compactage', rowHead: 'Point', dyn: true, newRow: () => ({ Mt: '', m1: '', m2: '', m3: '' }),
          cols: [{ k: 'Mt', lab: 'M<sub>t</sub> moule + sol', u: 'g', dec: 0 }, ...WC, { k: 'w', lab: 'w', u: '%', calc: (r, d) => prRow(r, d).w }, { k: 'gd', lab: 'γ<sub>d</sub>', u: 'kN/m³', calc: (r, d) => prRow(r, d).gd }] }],
      },
      blank: () => ({ scal: { Mm: '', V: '', gs: '', M: '', H: '', Nc: '', Nl: '' }, tabs: { pts: [] } }),
      mesInit: (d) => { if (!d.tabs.pts || !d.tabs.pts.length) d.tabs.pts = Array.from({ length: 5 }, () => ({ Mt: '', m1: '', m2: '', m3: '' })); return d; },
      gen: (R) => C.genProctor(R),
      calc: (d) => C.proctor(d),
      steps: [
        {
          t: 'Préparer le matériau, choisir le moule et l\'énergie',
          faire: 'Émotte le sol, sèche-le à l\'air, passe-le au tamis de 20 mm (écrêtage) et repère le plus gros grain D. Choisis le moule (D ≤ 5 mm : Proctor ; sinon CBR) et l\'énergie demandée par le projet, puis relève dans le tableau du cours la dame, la chute, le nombre de coups et de couches. Pèse le moule vide avec son embase : M<sub>m</sub>.',
          pourquoi: 'Le moule fixe le volume et le nombre de coups (25 ou 55) ; l\'énergie par unité de volume reste voisine d\'un moule à l\'autre (0,59 / 0,53 kJ/dm³ en normal, cours). La tare du moule sert à chaque pesée.',
          erreur: 'Utiliser le moule Proctor avec des grains de plus de 5 mm (un gros grain sous la dame fausse le compactage), ou se tromper de dame (énergie 4,6 fois plus grande).',
          acts: [
            { id: 'prep', lab: 'Émotter, sécher, tamiser', max: 1, run: (c) => ({ h: `Matériau : ${c.T.type}, D ≈ ${c.T.Dmax} mm → <b>moule ${c.T.moule === 'cbr' ? 'CBR' : 'Proctor'}</b>. Le projet demande un <b>${ENOM[c.T.en]}</b>. γ<sub>s</sub> = ${f(c.T.gs, 1)} kN/m³ (pycnomètre).`, anim: 1 }) },
            { id: 'moule', lab: 'Peser le moule vide', max: 1, en: (c) => c.n('prep') > 0, run: (c) => {
              const T = c.T; Object.assign(c.d.scal, { Mm: T.Mm, V: T.V, gs: T.gs, M: T.M, H: T.H, Nc: T.Nc, Nl: T.Nl });
              return `M<sub>m</sub> = ${f(T.Mm, 0)} g ; V = ${f(T.V, 0)} cm³ ; dame ${f(T.M, 3)} kg, chute ${f(T.H, 1)} cm, ${T.Nl} couches de ${T.Nc} coups (inscrit dans la feuille).`;
            } },
          ],
          scene: (c) => (c.n('moule') ? moule({ cbr: c.T.moule === 'cbr', bal: `${f(c.T.Mm, 0)} g`, sansRehausse: 1 }) : bac(c.n('prep') ? 'sol émotté, séché à l\'air, tamisé' : 'sol prélevé (mottes)')),
        },
        {
          t: 'Compacter 5 à 6 portions à teneurs en eau croissantes',
          faire: 'Pour chaque portion : ajoute l\'eau calculée (environ <b>+2 %</b> par point, 4 % au plus), malaxe et homogénéise. Monte la rehausse, compacte chaque couche avec le nombre de coups prescrit répartis sur toute la surface (moule Proctor : 3 séries de 8 coups et le 25<sup>e</sup> au centre ; moule CBR : 8 séries de 7 coups), le moule posé sur un socle rigide. Après la dernière couche, retire la rehausse : le sol doit dépasser d\'environ 1 cm. Arase à la règle depuis le centre, pèse (M<sub>t</sub>), démoule et prélève la teneur en eau (haut et bas de l\'éprouvette).',
          pourquoi: 'Chaque portion donne un point (w, γ<sub>d</sub>). Des points tous les 2 % environ, de part et d\'autre de l\'optimum, décrivent la cloche ; au moins 5 points (6 de préférence) selon le TP de M\'sila. L\'arasement donne exactement le volume du moule.',
          erreur: 'Couches inégales (la dernière déborde trop ou pas assez), coups concentrés au centre, moule posé sur une table qui absorbe l\'énergie, trou laissé à l\'arasement, ou pesée de la prise de teneur en eau retardée (elle sèche).',
          acts: [
            { id: 'hum', lab: 'Humidifier une portion', count: false, en: (c) => !c.v.ph && c.d.tabs.pts.length < 6, run: (c) => {
              const prev = isN(c.v.w) ? c.v.w : c.T.w0 - c.R.r(1.5, 2.5);
              c.v.w = isN(c.v.w) ? c.v.w + c.R.r(1.9, 2.2) : c.T.w0; c.v.ph = 1; c.v.nl = 0;
              const eau = ((c.v.w - prev) / 100) * c.T.ms;
              return { h: `Portion ${c.d.tabs.pts.length + 1} : on vise w ≈ ${f(c.v.w, 0)} %. Ajoute ${f(eau, 0)} g d'eau à ${f(c.T.ms, 0)} g de sol sec, malaxe et laisse l'eau se répartir.`, anim: 1 };
            } },
            { id: 'couche', lab: 'Compacter une couche', count: false, en: (c) => c.v.ph === 1 && c.v.nl < c.T.Nl, run: (c) => { c.v.nl++; return { h: `Couche ${c.v.nl}/${c.T.Nl} : ${c.T.Nc} coups de dame répartis${c.v.nl === c.T.Nl ? '. Retire la rehausse et arase.' : '.'}`, anim: 1 }; } },
            { id: 'ara', lab: 'Araser et peser', count: false, en: (c) => c.v.ph === 1 && c.v.nl >= c.T.Nl, run: (c) => {
              const p = C.pointProctor(c.T, c.v.w, c.R); c.v.p = p; c.v.ph = 2;
              c.d.tabs.pts.push({ Mt: p.Mt, m1: '', m2: '', m3: '' });
              return `Le sol dépassait d'environ 1 cm : arasé. <b>M<sub>t</sub> = ${f(p.Mt, 0)} g</b>.`;
            } },
            { id: 'pre', lab: 'Prélever la teneur en eau', count: false, en: (c) => c.v.ph === 2, run: (c) => {
              const r = c.d.tabs.pts[c.d.tabs.pts.length - 1], p = c.v.p; Object.assign(r, { m1: p.m1, m2: p.m2, _m3: p.m3 }); c.v.ph = 0;
              const n = c.d.tabs.pts.length;
              return `Prise de teneur en eau : m<sub>1</sub> = ${f(p.m1, 2)} g, m<sub>2</sub> = ${f(p.m2, 2)} g (la tare attend l'étuve).${n < 5 ? ' Portion suivante.' : n === 5 ? ' Cinq points : tu peux en faire un sixième si l\'optimum n\'est pas encadré.' : ''}`;
            } },
          ],
          done: (c) => c.d.tabs.pts.length >= 5 && !c.v.ph,
          state: (c) => `Points faits : ${c.d.tabs.pts.length} (5 au moins, 6 au plus).${c.v.ph === 1 ? ` Couches compactées : ${c.v.nl}/${c.T.Nl}.` : ''}`,
          scene: (c) => {
            const T = c.T, cb = T.moule === 'cbr';
            if (!c.v.ph) return bac(c.d.tabs.pts.length ? `portion ${c.d.tabs.pts.length + 1} à humidifier` : 'portion 1', c.d.tabs.pts.length > 0 || c.n('hum') > 0);
            if (c.v.ph === 1) return moule({ cbr: cb, nl: T.Nl, fill: c.v.nl, dame: `dame ${f(T.M, 3)} kg · chute ${f(T.H, 1)} cm`, coups: `${T.Nc} coups/couche · couche ${Math.min(c.v.nl + 1, T.Nl)}/${T.Nl}` });
            return moule({ cbr: cb, nl: T.Nl, fill: T.Nl, arase: 1, bal: `${f(c.v.p.Mt, 0)} g` });
          },
        },
        {
          t: 'Étuver les prises et peser les masses sèches',
          faire: 'Place toutes les tares à l\'étuve à 105 °C jusqu\'à masse constante, laisse refroidir au dessiccateur, pèse : m<sub>3</sub>. Calcule w et γ<sub>d</sub> de chaque point.',
          pourquoi: 'γ<sub>d</sub> = γ/(1 + w) exige la vraie teneur en eau de chaque point, pas la teneur en eau visée au malaxage.',
          erreur: 'Utiliser la teneur en eau visée au lieu de la teneur en eau mesurée, ou w en % dans 1 + w.',
          acts: [{ id: 'etu', lab: 'Étuver puis peser', max: 1, run: (c) => { for (const r of c.d.tabs.pts) if (r._m3 !== undefined) { r.m3 = r._m3; delete r._m3; } return { h: 'Masses sèches inscrites. Passe à l\'onglet Calculer.', c: 'ok', anim: 1 }; } }],
          scene: (c) => etuvePesee(!c.n('etu'), c.n('etu') ? 'm₃' : '— g'),
        },
      ],
      inputs: (R, d) => {
        const L = [], p = R.pts && R.pts[0];
        if (p) {
          const r = d.tabs.pts[p.i];
          L.push({ k: 'w1', lab: 'Teneur en eau du point 1', u: '%', tol: { abs: 0.05 }, val: p.w, ref: REFW, how: [wTex(+r.m1, +r.m2, +r.m3, p.w)] });
          L.push({ k: 'gd1', lab: 'γ<sub>d</sub> du point 1', u: 'kN/m³', tol: { abs: 0.02 }, val: p.gd, ref: 'Cours, chapitre 2 (formulaire ch. 2, G1-G2)', how: [`\\rho = \\dfrac{M_t - M_m}{V} = \\dfrac{${k(+r.Mt, 0)} - ${k(R.Mm, 0)}}{${k(R.V, 0)}} = ${k(p.rho, 4)}\\ \\text{g/cm}^3`, `\\gamma = \\rho\\,g = ${k(p.rho, 4)}\\times9{,}81 = ${k(p.g, 3)}\\ \\text{kN/m}^3`, `\\gamma_d = \\dfrac{\\gamma}{1+w} = \\dfrac{${k(p.g, 3)}}{1 + ${k(p.w / 100, 4)}} = ${k(p.gd, 3)}\\ \\text{kN/m}^3`] });
        }
        const P = R.par, Q = R.sorted || [];
        const how = P ? [`<p>Le point le plus haut et ses deux voisins (lecture graphique sur la copie) : ${[-1, 0, 1].map((j) => `(${f(Q[R.im + j].w, 2)} % ; ${f(Q[R.im + j].gd, 3)})`).join(', ')}.</p>`, `\\gamma_d \\approx a\\,w^2 + b\\,w + c :\\quad a = ${k(P.a, 5)},\\ b = ${k(P.b, 4)},\\ c = ${k(P.c, 3)}`, `w_{opt} = -\\dfrac{b}{2a} = ${k(R.wopt, 2)}\\ \\% \\qquad (\\gamma_d)_{max} = c - \\dfrac{b^2}{4a} = ${k(R.gdmax, 3)}\\ \\text{kN/m}^3`] : [];
        const na = 'Optimum non encadré : il faut un point de part et d\'autre du point le plus haut.';
        L.push({ k: 'wopt', lab: 'Teneur en eau optimale w<sub>opt</sub>', u: '%', tol: { abs: 0.5 }, tolWhy: 'lecture graphique', val: R.wopt, na, ref: 'Cours, chapitre 2 (optimum Proctor) ; sommet de la parabole passant par trois points (étape ajoutée)', how });
        L.push({ k: 'gdmax', lab: '(γ<sub>d</sub>)<sub>max</sub>', u: 'kN/m³', tol: { abs: 0.1 }, tolWhy: 'lecture graphique', val: R.gdmax, na, ref: 'Cours, chapitre 2', how });
        L.push({ k: 'Sr', lab: 'S<sub>r</sub> à l\'optimum', u: '%', tol: { abs: 2 }, val: R.Sropt * 100, na, ref: 'Cours, chapitre 2 (formulaire ch. 2, G3, G8)', how: R.par ? [`e = \\dfrac{\\gamma_s}{(\\gamma_d)_{max}} - 1 = \\dfrac{${k(R.gs, 2)}}{${k(R.gdmax, 3)}} - 1 = ${k(R.eopt, 4)}`, `S_r = \\dfrac{w\\,G_s}{e} = \\dfrac{${k(R.wopt / 100, 4)}\\times${k(R.gs / 9.81, 4)}}{${k(R.eopt, 4)}} = ${k(R.Sropt * 100, 1)}\\ \\%\\quad(G_s = \\gamma_s/9{,}81)`] : [] });
        L.push({ k: 'gsat', lab: 'γ<sub>d</sub> de la courbe de saturation à w<sub>opt</sub>', u: 'kN/m³', tol: { abs: 0.05 }, val: R.gsatOpt, na, ref: 'Cours, chapitre 2 (formulaire ch. 2, G7)', how: R.par ? [`\\gamma_{d,sat} = \\dfrac{\\gamma_s}{1 + w\\,\\gamma_s/\\gamma_w} = \\dfrac{${k(R.gs, 2)}}{1 + ${k(R.wopt / 100, 4)}\\times${k(R.gs, 2)}/9{,}81} = ${k(R.gsatOpt, 3)}\\ \\text{kN/m}^3`, `<p>${f(R.gdmax, 2)} &lt; ${f(R.gsatOpt, 2)} : l'optimum est bien sous la courbe de saturation.</p>`] : [] });
        L.push({ k: 'E', lab: 'Énergie de compactage E', u: 'kJ/dm³', tol: { rel: 0.01 }, val: R.E, na: 'Paramètres de la dame ou du moule manquants.', ref: 'Cours, chapitre 2, tableau des énergies (formulaire ch. 2, G17)', how: [`E = \\dfrac{M\\,g\\,h\\,N_{coups}\\,N_{couches}}{V} = \\dfrac{${k(+d.scal.M, 3)}\\times9{,}81\\times${k(+d.scal.H / 100, 3)}\\times${k(+d.scal.Nc, 0)}\\times${k(+d.scal.Nl, 0)}}{${k(R.V / 1000, 3)}} = ${k(R.E * 1000, 0)}\\ \\text{J/dm}^3 = ${k(R.E, 3)}\\ \\text{kJ/dm}^3`, `<p>Tableau du cours pour ce cas : ${f(R.Etab, 2)} kJ/dm³ (valeurs arrondies à 1 % près).</p>`] });
        return L;
      },
      interp: (R) => {
        if (!R.pts || R.pts.length < 2 || !isN(R.gs)) return empty;
        const P = R.sorted || R.pts, ws = P.map((p) => p.w), w0 = Math.floor(Math.min(...ws) - 2), w1 = Math.ceil(Math.max(...ws) + 3);
        const sat = (Sr, nom) => ({ nom, points: Array.from({ length: 25 }, (_, i) => { const w = w0 + ((w1 - w0) * i) / 24; return [w, C.gdSat(w, R.gs, Sr)]; }), lisse: true, marques: false, pointille: true });
        const gds = P.map((p) => p.gd), lo = Math.floor((Math.min(...gds) - 0.5) * 2) / 2, hi = Math.ceil((Math.max(...gds) + 1.2) * 2) / 2;
        const ser = [{ nom: 'Points de l\'essai', points: P.map((p) => [p.w, p.gd]), lisse: true }, sat(1, 'Sr = 100 %'), sat(0.8, 'Sr = 80 %')];
        let h = '<h2>Courbe Proctor</h2>' + figBox({ type: 'courbe', titre: 'Poids volumique sec en fonction de w', x: { titre: 'Teneur en eau w (%)', min: w0, max: w1 }, y: { titre: 'γd (kN/m³)', min: lo, max: hi }, series: ser, reperes: R.par ? [{ x: R.wopt, y: R.gdmax, txt: 'optimum' }] : [], horizontales: R.par ? [{ y: 0.95 * R.gdmax, txt: '95 %' }] : [] });
        if (!R.par) return h + obs(['L\'optimum n\'est pas encadré : ajoute un point du côté où la courbe monte encore.']);
        h += kv([['w<sub>opt</sub>', f(R.wopt, 1), '%'], ['(γ<sub>d</sub>)<sub>max</sub>', f(R.gdmax, 2), 'kN/m³'], ['S<sub>r</sub> optimum', f(R.Sropt * 100, 0), '%'], ['95 % (γ<sub>d</sub>)<sub>max</sub>', f(0.95 * R.gdmax, 2), 'kN/m³'], ['E', f(R.E, 2), 'kJ/dm³']]);
        const mod = R.ekey.startsWith('modifie');
        return h + obs([`Optimum ${mod ? 'Proctor modifié (OPM)' : 'Proctor normal (OPN)'} : w<sub>opt</sub> = ${f(R.wopt, 1)} %, (γ<sub>d</sub>)<sub>max</sub> = ${f(R.gdmax, 2)} kN/m³. À l'optimum, il reste ${f(100 - R.Sropt * 100, 0)} % des vides remplis d'air : le compactage chasse l'air, jamais l'eau.`, `Sur chantier, le sol est mis en place près de w<sub>opt</sub> (arrosage si w<sub>nat</sub> &lt; w<sub>opt</sub>, aération sinon) ; la spécification (b) du cours accepte γ<sub>d</sub> &gt; 95 % de (γ<sub>d</sub>)<sub>max</sub> modifié avec w dans w<sub>opt</sub> ± 2 %${mod ? ` : ici γ<sub>d</sub> &gt; ${f(0.95 * R.gdmax, 2)} kN/m³ et w entre ${f(R.wopt - 2, 1)} et ${f(R.wopt + 2, 1)} %` : ' (il faudrait l\'essai modifié)'}.`, mod ? 'Un Proctor normal sur le même sol donnerait un γ<sub>d max</sub> plus faible et un w<sub>opt</sub> plus fort (cours : effet de l\'énergie).' : 'Un Proctor modifié sur le même sol donnerait un γ<sub>d max</sub> plus fort et un w<sub>opt</sub> plus faible, courbe plus pointue (cours).', 'Valeurs typiques du cours (à ne jamais utiliser pour dimensionner) : sable argileux SC 19 kN/m³ à 12 %, argile peu plastique CL 18 kN/m³ à 15 %.']);
      },
      checks: (R, d) => {
        const L = [], P = R.pts || [];
        const bad = (d.tabs.pts || []).filter((r) => r.m3 !== '' && r.m3 !== undefined && !isN(C.wDe(+r.m1, +r.m2, +r.m3)));
        L.push(bad.length ? ck('ko', 'Pesées cohérentes', `${bad.length} prise(s) de teneur en eau impossible(s) (il faut m<sub>1</sub> &lt; m<sub>3</sub> ≤ m<sub>2</sub>).`) : ck('ok', 'Pesées cohérentes', 'Chaque prise vérifie m<sub>1</sub> &lt; m<sub>3</sub> ≤ m<sub>2</sub>.'));
        L.push(P.length >= 5 ? ck('ok', 'Nombre de points', `${P.length} points : au moins 5 (6 de préférence) selon le TP de M'sila.`) : ck(P.length >= 4 ? 'warn' : 'ko', 'Nombre de points', `${P.length} point(s) seulement : il en faut au moins 5 pour décrire la cloche.`));
        L.push(!R.par ? ck('ko', 'Optimum encadré', 'Le point le plus haut est en bout de série : l\'optimum est extrapolé, il faut un point de plus de ce côté.') : R.sec >= 2 && R.hum >= 2 ? ck('ok', 'Points de part et d\'autre de l\'optimum', `${R.sec} point(s) côté sec, ${R.hum} côté humide.`) : ck('warn', 'Points de part et d\'autre de l\'optimum', `${R.sec} côté sec, ${R.hum} côté humide : vise au moins 2 de chaque côté pour que la forme du sommet soit sûre.`));
        L.push(!isN(R.gs) ? ck('na', 'Points sous la courbe de saturation', 'γ<sub>s</sub> manquant : la courbe de saturation n\'est pas calculable.') : R.dessus.length ? ck('ko', 'Points sous la courbe de saturation', `${R.dessus.length} point(s) au-dessus de S<sub>r</sub> = 100 % : physiquement impossible (cours). Vérifie γ<sub>s</sub>, w en décimal dans 1 + w, la tare du moule.`) : ck('ok', 'Points sous la courbe de saturation', 'Tous les points ont S<sub>r</sub> &lt; 100 % : aucun ne tombe dans la zone « impossible ».'));
        if (R.par && isN(R.Sropt)) L.push(R.Sropt >= 0.75 && R.Sropt <= 0.95 ? ck('ok', 'S<sub>r</sub> à l\'optimum plausible', `S<sub>r</sub> = ${f(R.Sropt * 100, 0)} % (repère de l'appli : 75 à 95 % ; l'optimum garde un peu d'air).`) : ck('warn', 'S<sub>r</sub> à l\'optimum plausible', `S<sub>r</sub> = ${f(R.Sropt * 100, 0)} %, hors du repère 75 à 95 % de l'appli : contrôle γ<sub>s</sub> et la lecture de l'optimum.`));
        const dw = R.dw || [];
        if (dw.length) { const mx = Math.max(...dw), mn = Math.min(...dw); L.push(mx <= 4 && mn >= 1 ? ck('ok', 'Écart de teneur en eau entre points', `Écarts de ${f(mn, 1)} à ${f(mx, 1)} % (TP de M'sila : environ 2 %, 4 % au plus).`) : ck('warn', 'Écart de teneur en eau entre points', `Écarts de ${f(mn, 1)} à ${f(mx, 1)} % : vise environ 2 %, jamais plus de 4 % (TP de M'sila).`)); }
        const s = d.scal, Ex = C.ENERG[R.ekey], vOk = Math.abs(R.V - (R.ekey.endsWith('cbr') ? 2296 : 948)) < 5;
        if (isN(R.E)) { const good = vOk && +s.Nc === Ex[2] && +s.Nl === Ex[3] && Math.abs(+s.H - Ex[1]) < 0.2 && Math.abs(R.E / Ex[4] - 1) <= 0.03; L.push(good ? ck('ok', 'Énergie cohérente avec le moule', `Dame ${f(+s.M, 3)} kg, ${f(+s.H, 1)} cm, ${s.Nl} × ${s.Nc} coups dans ${f(R.V, 0)} cm³ : E = ${f(R.E, 2)} kJ/dm³, valeur du tableau du cours ${f(Ex[4], 2)}.`) : ck('ko', 'Énergie cohérente avec le moule', `E = ${f(R.E, 2)} kJ/dm³ : la combinaison dame / chute / coups / couches / volume ne correspond pas au tableau du cours (attendu ${Ex[2]} coups × ${Ex[3]} couches, ${f(Ex[1], 1)} cm, ${f(Ex[4], 2)} kJ/dm³). L'optimum ne vaut que pour l'énergie réellement appliquée.`)); }
        return L;
      },
      comprendre: {
        points: ['Il n\'y a pas une courbe Proctor par sol, mais une par <b>énergie</b> : plus d\'énergie donne un (γ<sub>d</sub>)<sub>max</sub> plus fort et un w<sub>opt</sub> plus faible.', 'On porte γ<sub>d</sub>, pas γ : le compactage se juge sur le squelette solide.', 'La teneur en eau d\'un point est celle <b>mesurée</b> après compactage, pas celle visée.', 'La courbe de saturation borne tous les points ; un point au-dessus signale une erreur.', 'L\'énergie dépend du moule, de la dame, de la chute, des coups et des couches : changer un seul paramètre change l\'optimum.', 'L\'optimum sert de référence au chantier : teneur en eau de mise en œuvre et seuil de contrôle (95 % OPM).'],
        erreurs: [['w en % dans 1 + w', 'γ<sub>d</sub> divisé par 13 au lieu de 1,13 : résultat absurde.'], ['Moule non arasé (sol en excès)', 'Masse trop forte pour le volume : γ<sub>d</sub> surestimé, point parfois au-dessus de la saturation.'], ['Socle souple sous le moule', 'Une part de l\'énergie est perdue : γ<sub>d</sub> sous-estimé, w<sub>opt</sub> décalé vers l\'humide.'], ['Teneur en eau visée au lieu de mesurée', 'Points décalés en abscisse : optimum faux.'], ['Réutiliser plusieurs fois le même sol', 'Les grains se brisent : γ<sub>d</sub> augmente artificiellement d\'un point à l\'autre.']],
        oral: [['Pourquoi γ<sub>d</sub> diminue-t-il côté humide ?', 'L\'eau, incompressible et évacuée trop lentement pendant le compactage, prend la place des grains : le sol s\'approche de la saturation et ne peut plus se densifier (cours).'], ['Que change le passage du moule Proctor au moule CBR ?', 'Volume 2 296 au lieu de 948 cm³, 55 coups par couche au lieu de 25 : l\'énergie par unité de volume reste voisine (0,53 au lieu de 0,59 kJ/dm³ en normal).'], ['Pourquoi part-on du côté sec ?', 'On ajoute de l\'eau d\'un point à l\'autre : c\'est facile et précis ; sécher un sol trop humide entre deux points est long et peu homogène.']],
        quiz: [
          { q: 'On passe du Proctor normal au Proctor modifié sur le même sol. Que deviennent w<sub>opt</sub> et (γ<sub>d</sub>)<sub>max</sub> ?', c: ['w<sub>opt</sub> augmente, (γ<sub>d</sub>)<sub>max</sub> augmente', 'w<sub>opt</sub> diminue, (γ<sub>d</sub>)<sub>max</sub> augmente', 'Les deux diminuent', 'Rien ne change'], b: 1, x: 'Plus d\'énergie : la courbe monte, devient plus pointue et se décale vers la gauche (cours).' },
          { q: 'γ = 20,6 kN/m³ et w = 12 %. γ<sub>d</sub> vaut…', c: ['18,4 kN/m³', '18,1 kN/m³', '1,58 kN/m³', '23,1 kN/m³'], b: 0, x: 'γ<sub>d</sub> = 20,6/1,12 = 18,39 kN/m³.' },
          { q: 'Un point tombe au-dessus de la courbe de saturation. La cause la plus probable ?', c: ['Le sol était très bien compacté', 'Une erreur de mesure ou de calcul (γ<sub>s</sub>, tare, w)', 'L\'énergie était trop forte', 'Le sol est grenu'], b: 1, x: 'La zone au-dessus de S<sub>r</sub> = 100 % est impossible : il y aurait plus d\'eau que de vides.' },
          { q: 'Le sol contient des grains de 15 mm. Quel moule et combien de coups par couche ?', c: ['Moule Proctor, 25 coups', 'Moule CBR, 55 coups', 'Moule CBR, 25 coups', 'Moule Proctor, 55 coups'], b: 1, x: 'Au-delà de 5 mm, moule CBR ; 55 coups par couche (cours).' },
          { q: 'Proctor modifié dans le moule Proctor : énergie ?', c: ['0,59 kJ/dm³', '2,71 kJ/dm³', '0,53 kJ/dm³', '2,41 kJ/dm³'], b: 1, x: '4,540 kg × 9,81 × 0,457 m × 25 × 5 / 0,948 dm³ ≈ 2,68 kJ/dm³ ; le cours arrondit à 2,71.' },
        ],
      },
      sources: [S.c2, S.msila, USU('Repère de S<sub>r</sub> à l\'optimum (75 à 95 %), tolérance de 3 % sur l\'énergie, sommet lu par la parabole passant par le point le plus haut et ses deux voisins, masses de moule simulées : choix pédagogiques signalés comme tels (la norme payante n\'a pas été lue).')],
    });

    // ================================================================ 2. CBR / IPI
    function immersion(o = {}) {
      const gf = o.gonfl || 0;
      let g = `<path d="M20 96v104h220V96" stroke-width="1.6"/><rect x="21" y="${o.eau ? 104 : 196}" width="218" height="${o.eau ? 95 : 3}" ${X.wf} stroke="none"/>${o.eau ? `<path d="M21 104h218" ${X.ws}/>` : ''}${X.t(24, 216, o.eau ? 'bac d\'immersion : eau au-dessus du moule' : 'bac d\'immersion', { s: 10.5 })}`;
      g += `<rect x="68" y="112" width="124" height="86" stroke-width="1.8"/><rect x="69" y="${126 - gf}" width="122" height="${71 + gf}" fill="currentColor" fill-opacity=".22" stroke="none"/><rect x="100" y="${116 - gf}" width="60" height="10" fill="currentColor" fill-opacity=".5" stroke-width="1"/>`;
      g += `<path d="M62 112V60h136v52" stroke-width="1.3"/><path d="M130 60v${56 - gf}" stroke-width="1.6"/><circle cx="130" cy="40" r="18" stroke-width="1.5"/><path d="M130 40l${o.lec ? 9 : 0} ${o.lec ? -11 : -14}" stroke-width="1.6"/>`;
      g += `${X.t(248, 36, 'comparateur', { s: 10.5 })}${o.lec ? X.t(248, 50, o.lec, { s: 11, b: 1 }) : ''}${X.t(248, 70, 'trépied', { s: 10.5 })}${X.t(248, 120, 'disques de', { s: 10.5 })}${X.t(248, 133, 'surcharge', { s: 10.5 })}${X.t(248, 170, 'moule CBR', { s: 10.5 })}<path d="M160 121h84M192 166h52" stroke-width=".6" stroke-dasharray="2 2"/>`;
      return X.svg(g, { lab: 'Mesure du gonflement en immersion', h: 226 });
    }
    function presse(d, F) {
      let g = '<path d="M40 206h200M60 206V24h160v182M60 24h160" stroke-width="1.8"/>';
      g += `<ellipse cx="140" cy="62" rx="26" ry="18" stroke-width="1.6"/><path d="M140 24v20M140 80v${42 + d * 2}" stroke-width="2"/>`;
      g += `<g class="es-a-shake"><rect x="132" y="${122 + d * 2}" width="16" height="18" fill="currentColor" fill-opacity=".55" stroke-width="1"/></g>`;
      g += `<rect x="84" y="132" width="112" height="70" stroke-width="1.8"/><rect x="85" y="140" width="110" height="61" fill="currentColor" fill-opacity=".22" stroke="none"/><rect x="98" y="132" width="24" height="8" fill="currentColor" fill-opacity=".5" stroke="none"/><rect x="158" y="132" width="24" height="8" fill="currentColor" fill-opacity=".5" stroke="none"/>`;
      g += `${X.t(228, 58, 'anneau', { s: 10.5 })}${X.t(228, 71, 'dynamométrique', { s: 10.5 })}${X.t(228, 116, 'piston 19,3 cm²', { s: 10.5 })}${X.t(228, 160, 'moule CBR', { s: 10.5 })}${X.t(228, 173, '+ surcharges', { s: 10.5 })}<path d="M166 64h58M150 ${128 + d * 2}h74M196 156h28" stroke-width=".6" stroke-dasharray="2 2"/>`;
      g += X.t(140, 226, `enfoncement ${f(d, 3)} mm · ${F === undefined ? 'force —' : `force ${f(F, 3)} kN`} · 1,27 mm/min`, { a: 'middle', s: 11, b: 1 });
      return X.svg(g, { lab: 'Presse CBR', h: 238 });
    }
    const cbrRow = (d) => C.cbr(d);
    ESSAIS.push({
      k: 'cbr', t: 'Essai CBR après immersion et IPI', ch: [2], norme: 'NF P 94-078', famille: 'Compactage et portance',
      d: 'Compactage au moule CBR, immersion 4 jours avec gonflement, poinçonnement à 1,27 mm/min, correction de l\'origine, indices à 2,5 et 5 mm, I.CBR et IPI.',
      ico: '<path d="M10 56h60M18 56V6h44v50M18 6h44" stroke-width="1.6"/><ellipse cx="40" cy="16" rx="8" ry="5" stroke-width="1.3"/><path d="M40 21v14" stroke-width="2"/><rect x="26" y="36" width="28" height="18" stroke-width="1.5"/>',
      solTxt: (T) => `${T.type} compacté à l'optimum Proctor modifié`,
      prep: {
        but: '<p>Mesurer la <b>portance</b> d\'un sol compacté, c\'est-à-dire sa résistance au poinçonnement (cours). L\'indice CBR sert, avec des abaques, à fixer l\'<b>épaisseur des couches de chaussée</b> selon le sol support et le trafic ; il sert aussi à juger une couche de forme ou un remblai. L\'<b>IPI</b> (indice portant immédiat, sans surcharge ni immersion) juge l\'aptitude du sol à porter les engins de chantier ; le <b>CBR après immersion</b> (4 jours) représente la portance dans le pire état hydrique.</p>',
        principe: '<p>Un piston de <b>19,3 cm²</b> s\'enfonce à la vitesse constante de <b>1,27 mm/min</b> dans l\'éprouvette compactée dans le moule CBR. On relève les forces à 2,5 et 5 mm et on les rapporte aux forces d\'un matériau de référence : 13,35 kN et 19,95 kN (cours). I.CBR<sub>2,5</sub> = 100 F<sub>2,5</sub>/13,35 ; I.CBR<sub>5</sub> = 100 F<sub>5</sub>/19,95 ; I.CBR est <b>par définition</b> le plus grand des deux. Si la courbe effort–enfoncement commence par une partie concave (mise en place du piston), on déplace l\'origine au pied de la tangente à la partie la plus raide.</p>',
        grandeurs: [['F', 'force lue sur l\'anneau à chaque enfoncement', 'kN', 1], ['L<sub>0</sub>, L<sub>j</sub>', 'lectures du comparateur de gonflement (début, jour j)', 'mm', 1], ['H<sub>0</sub>', 'hauteur initiale de l\'éprouvette', 'mm'], ['G', 'gonflement relatif (L<sub>4</sub> − L<sub>0</sub>)/H<sub>0</sub>', '%'], ['x<sub>0</sub>', 'décalage d\'origine (concavité initiale)', 'mm'], ['I.CBR<sub>2,5</sub>, I.CBR<sub>5</sub>, I.CBR', 'indices du cours (sans unité)', '—'], ['IPI', 'même calcul sur une éprouvette poinçonnée aussitôt, sans surcharge', '—'], ['γ<sub>d</sub>', 'poids volumique sec de l\'éprouvette', 'kN/m³']],
        schema: () => presse(0),
        materiel: ['moule CBR (Ø 15,2 cm) avec embase, rehausse et disque d\'espacement (volume utile 2 296 cm³) ; dame Proctor modifié ;', 'disques de surcharge annulaires (2,265 kg chacun selon la présentation lue), trépied porte-comparateur, comparateur au 1/100 mm ;', 'bac d\'immersion ;', 'presse CBR à vitesse constante 1,27 mm/min, piston de 19,3 cm², anneau dynamométrique étalonné, comparateur d\'enfoncement ;', 'balance, étuve, règle à araser.'],
        echantillon: '<p>Le sol est amené à la teneur en eau visée (pour le CBR après immersion : w<sub>opt</sub> du Proctor modifié, cours) et compacté dans le moule CBR à l\'énergie prescrite (ici 5 couches de 55 coups, dame modifiée). Une éprouvette jumelle compactée de la même façon sert à l\'IPI. Les grains de plus de 20 mm sont écrêtés.</p>',
      },
      sheet: {
        scal: [{ k: 'Mm', lab: 'Moule + embase M<sub>m</sub>', u: 'g', dec: 0 }, { k: 'Mt', lab: 'Moule + sol compacté M<sub>t</sub>', u: 'g', dec: 0 }, { k: 'V', lab: 'Volume utile V', u: 'cm³', dec: 0 }, { k: 'w', lab: 'Teneur en eau de compactage w', u: '%', dec: 1 }, { k: 'gdOPM', lab: '(γ<sub>d</sub>)<sub>max</sub> OPM', u: 'kN/m³', dec: 2 }, { k: 'H0', lab: 'Hauteur H<sub>0</sub>', u: 'mm', dec: 0 }, { k: 'L0', lab: 'Comparateur au début L<sub>0</sub>', u: 'mm', dec: 2 }, { k: 'Fi25', lab: 'IPI : force à 2,5 mm', u: 'kN', dec: 3 }, { k: 'Fi50', lab: 'IPI : force à 5 mm', u: 'kN', dec: 3 }],
        tabs: [
          { id: 'gon', t: 'Gonflement pendant l\'immersion', rowHead: 'n°', dyn: true, newRow: (r) => ({ j: r.length + 1, L: '' }), cols: [{ k: 'j', lab: 'Jour', u: 'j', dec: 0 }, { k: 'L', lab: 'Lecture du comparateur', u: 'mm', dec: 2 }] },
          { id: 'poin', t: 'Poinçonnement à 1,27 mm/min', rowHead: 'n°', dyn: true, newRow: () => ({ d: '', F: '' }), cols: [{ k: 'd', lab: 'Enfoncement', u: 'mm', dec: 3 }, { k: 'F', lab: 'Force', u: 'kN', dec: 3 }] },
        ],
      },
      blank: () => ({ scal: { Mm: '', Mt: '', V: '', w: '', gdOPM: '', H0: '', L0: '', Fi25: '', Fi50: '' }, tabs: { gon: [], poin: [] } }),
      mesInit: (d) => { if (!d.tabs.gon.length) d.tabs.gon = [1, 2, 3, 4].map((j) => ({ j, L: '' })); if (!d.tabs.poin.length) d.tabs.poin = C.PROF.map((x) => ({ d: x, F: '' })); return d; },
      gen: (R) => C.genCbr(R),
      calc: (d) => cbrRow(d),
      steps: [
        {
          t: 'Compacter l\'éprouvette au moule CBR et poinçonner l\'éprouvette IPI',
          faire: 'Monte le moule CBR avec son disque d\'espacement et sa rehausse. Compacte le sol à w<sub>opt</sub> en 5 couches de 55 coups (8 séries de 7 coups : 6 en périphérie, le 7<sup>e</sup> au centre). Retire la rehausse, arase, pèse (M<sub>t</sub>). Poinçonne aussitôt une éprouvette jumelle, <b>sans surcharge</b> : c\'est l\'IPI.',
          pourquoi: 'γ<sub>d</sub> et w de l\'éprouvette disent dans quel état on mesure la portance ; l\'indice n\'a de sens que rapporté à cet état. L\'IPI mesure la portance immédiate, à la mise en œuvre.',
          erreur: 'Oublier le disque d\'espacement (le volume n\'est plus 2 296 cm³) ou poinçonner l\'IPI avec les surcharges.',
          acts: [
            { id: 'comp', lab: 'Compacter et peser', max: 1, run: (c) => { const T = c.T; Object.assign(c.d.scal, { Mm: T.Mm, V: T.V, w: T.w, gdOPM: T.gdOPM, Mt: Math.round(T.Mm + (T.gd * (1 + T.w / 100) / C.G) * T.V) }); return { h: `5 couches × 55 coups à w = ${f(T.w, 1)} % (w<sub>opt</sub> = ${f(T.wopt, 1)} %). Arasé : <b>M<sub>t</sub> = ${f(c.d.scal.Mt, 0)} g</b>, M<sub>m</sub> = ${f(T.Mm, 0)} g.`, anim: 1 }; } },
            { id: 'ipi', lab: 'Poinçonner l\'éprouvette IPI', max: 1, en: (c) => c.n('comp') > 0, run: (c) => { const [a, b] = C.ipiForces(c.T, c.R); c.d.scal.Fi25 = a; c.d.scal.Fi50 = b; return `Éprouvette IPI, sans surcharge : F<sub>2,5</sub> = ${f(a, 3)} kN, F<sub>5</sub> = ${f(b, 3)} kN.`; } },
          ],
          scene: (c) => (c.n('ipi') ? presse(5, c.d.scal.Fi50) : moule({ cbr: 1, nl: 5, fill: c.n('comp') ? 5 : 2, disque: 1, arase: c.n('comp') > 0, dame: c.n('comp') ? '' : 'dame 4,540 kg · chute 45,7 cm', coups: '55 coups/couche', bal: c.n('comp') ? `${f(c.d.scal.Mt, 0)} g` : '' })),
        },
        {
          t: 'Mettre en immersion avec les surcharges',
          faire: 'Retourne le moule (le disque d\'espacement laisse place à l\'espace du piston), pose sur le sol les disques de surcharge, place le trépied et son comparateur sur le bord du moule, lis L<sub>0</sub>, puis immerge le tout dans le bac, l\'eau au-dessus du moule.',
          pourquoi: 'Les surcharges représentent le poids de la chaussée future ; l\'immersion met le sol dans l\'état hydrique le plus défavorable. Le comparateur suivra le gonflement.',
          erreur: 'Lire L<sub>0</sub> après l\'immersion (le gonflement a déjà commencé) ou poser le trépied de travers.',
          acts: [{ id: 'imm', lab: 'Poser surcharges, lire L₀, immerger', max: 1, run: (c) => { c.d.scal.H0 = c.T.H0; c.d.scal.L0 = c.T.L0; return { h: `L<sub>0</sub> = ${f(c.T.L0, 2)} mm ; H<sub>0</sub> = ${c.T.H0} mm (hauteur de sol avec le disque d'espacement). Immersion pour 4 jours.`, anim: 1 }; } }],
          scene: (c) => immersion({ eau: c.n('imm') > 0, lec: c.n('imm') ? `${f(c.T.L0, 2)} mm` : '' }),
        },
        {
          t: 'Suivre le gonflement pendant 4 jours',
          faire: 'Chaque jour, à la même heure, lis le comparateur sans toucher au montage et inscris la lecture. Au bout de <b>4 jours</b> (cours), sors le moule.',
          pourquoi: 'Le gonflement montre la sensibilité du sol à l\'eau (argiles) ; s\'il n\'est pas stabilisé au 4<sup>e</sup> jour, la portance mesurée est encore en train de baisser.',
          erreur: 'Bousculer le trépied (saut de lecture) ou oublier une lecture.',
          acts: [{ id: 'jour', lab: 'Lire le comparateur (1 jour)', en: (c) => c.d.tabs.gon.length < 4, run: (c) => { const j = c.d.tabs.gon.length + 1, L = Math.round((c.T.L0 + C.gonfle(c.T, j) + c.R.n(0, 0.004)) * 100) / 100; c.d.tabs.gon.push({ j, L }); return { h: `Jour ${j} : L = ${f(L, 2)} mm.`, anim: 1 }; } }],
          done: (c) => c.d.tabs.gon.length >= 4,
          state: (c) => `Lectures : ${c.d.tabs.gon.length}/4.`,
          scene: (c) => { const n = c.d.tabs.gon.length, L = n ? c.d.tabs.gon[n - 1].L : c.T.L0; return immersion({ eau: 1, gonfl: Math.min(8, (L - c.T.L0) * 4), lec: `${f(L, 2)} mm · jour ${n}` }); },
        },
        {
          t: 'Égoutter et poinçonner à 1,27 mm/min',
          faire: 'Sors le moule, laisse-le égoutter, remets les surcharges et place-le sous la presse. Amène le piston au contact, mets les comparateurs à zéro et lance l\'enfoncement à <b>1,27 mm/min</b>. Lis la force à 0,625 – 1,25 – 2 – 2,5 – 5 – 7,5 – 10 mm.',
          pourquoi: 'La vitesse fixe rend l\'essai comparable au matériau de référence. Les lectures avant 2,5 mm servent à repérer une concavité initiale ; celles au-delà de 5 mm montrent la forme de la courbe.',
          erreur: 'Lire la force en N et la diviser par 13,35 comme des kN (indice 1 000 fois trop grand), ou oublier les surcharges.',
          acts: [
            { id: 'egout', lab: 'Égoutter, surcharges, contact', max: 1, run: () => ({ h: 'Moule égoutté, surcharges remises, piston au contact, comparateurs à zéro.', anim: 1 }) },
            { id: 'lire', lab: 'Enfoncer et lire la force', count: false, en: (c) => c.n('egout') > 0 && c.d.tabs.poin.length < C.PROF.length, run: (c) => { const x = C.PROF[c.d.tabs.poin.length], F = C.forceCbr(c.T, x, c.R); c.d.tabs.poin.push({ d: x, F }); return { h: x ? `${f(x, 3)} mm : F = ${f(F, 3)} kN.` : 'Contact : enfoncement 0, force 0.', anim: 1 }; } },
          ],
          done: (c) => c.d.tabs.poin.length >= C.PROF.length,
          state: (c) => `Lectures : ${c.d.tabs.poin.length}/${C.PROF.length}.`,
          scene: (c) => { const P = c.d.tabs.poin, l = P[P.length - 1]; return presse(l ? l.d : 0, l ? l.F : undefined); },
        },
      ],
      inputs: (R, d) => {
        const s = d.scal, L = [];
        L.push({ k: 'gd', lab: 'γ<sub>d</sub> de l\'éprouvette', u: 'kN/m³', tol: { abs: 0.03 }, val: R.gd, ref: 'Cours, chapitre 2 (formulaire ch. 2, G1-G2)', how: [`\\gamma_d = \\dfrac{g\\,(M_t - M_m)/V}{1+w} = \\dfrac{9{,}81\\times(${k(+s.Mt, 0)} - ${k(+s.Mm, 0)})/${k(+s.V, 0)}}{1 + ${k(+s.w / 100, 3)}} = ${k(R.gd, 3)}\\ \\text{kN/m}^3`] });
        L.push({ k: 'taux', lab: 'γ<sub>d</sub> / (γ<sub>d</sub>)<sub>max</sub> OPM', u: '%', tol: { abs: 0.3 }, val: R.taux, ref: 'Cours, chapitre 2 (spécifications)', how: [`\\dfrac{${k(R.gd, 3)}}{${k(R.gdOPM, 2)}}\\times100 = ${k(R.taux, 1)}\\ \\%`] });
        L.push({ k: 'G', lab: 'Gonflement relatif G', u: '%', tol: { abs: 0.02 }, val: R.G, na: 'Lectures de gonflement ou H<sub>0</sub> manquantes.', ref: 'Étape ajoutée (le cours cite l\'immersion de 4 jours sans formule)', how: [`G = \\dfrac{L_4 - L_0}{H_0}\\times100 = \\dfrac{${k(R.L0 + R.dH, 2)} - ${k(R.L0, 2)}}{${k(R.H0, 0)}}\\times100 = ${k(R.G, 3)}\\ \\%`] });
        const P = R.P || [], i = R.iS;
        const hx = P.length > i + 1 ? [`<p>Pente la plus forte (jusqu'à 5 mm) entre ${f(P[i][0], 3)} et ${f(P[i + 1][0], 3)} mm : ${f(R.smax, 3)} kN/mm.</p>`, `x_0 = d_a - \\dfrac{F_a}{\\text{pente}} = ${k(P[i][0], 3)} - \\dfrac{${k(P[i][1], 3)}}{${k(R.smax, 3)}} = ${k(P[i][0] - P[i][1] / R.smax, 3)}\\ \\text{mm}`, R.concave ? '<p>La courbe commence concave : nouvelle origine en x<sub>0</sub>. On lit les forces à 2,5 + x<sub>0</sub> et 5 + x<sub>0</sub> mm.</p>' : '<p>La partie la plus raide est le premier segment : pas de concavité initiale, x<sub>0</sub> = 0.</p>'] : [];
        L.push({ k: 'x0', lab: 'Décalage d\'origine x<sub>0</sub>', u: 'mm', tol: { abs: 0.1 }, tolWhy: 'tangente tracée au jugé', val: R.x0, na: 'Lectures insuffisantes.', ref: 'Correction d\'origine (Engineering Aid, US Navy) ; le cours ne la décrit pas', how: hx });
        const iF = (x, F) => `F(${k(x, 3)}) \\approx ${k(F, 3)}\\ \\text{kN}\\ \\text{(interpolation linéaire entre deux lectures)}`;
        L.push({ k: 'I25', lab: 'I.CBR<sub>2,5</sub>', u: '', tol: { rel: 0.04, abs: 0.5 }, tolWhy: 'lecture graphique', val: R.I25, na: 'Lectures insuffisantes.', ref: 'Cours, chapitre 2 (formulaire ch. 2, G9)', how: [iF(2.5 + R.x0, R.F25), `I.CBR_{2,5} = 100\\,\\dfrac{F_{2,5}}{13{,}35} = 100\\times\\dfrac{${k(R.F25, 3)}}{13{,}35} = ${k(R.I25, 1)}`] });
        L.push({ k: 'I50', lab: 'I.CBR<sub>5</sub>', u: '', tol: { rel: 0.04, abs: 0.5 }, tolWhy: 'lecture graphique', val: R.I50, na: 'Lectures insuffisantes.', ref: 'Cours, chapitre 2 (formulaire ch. 2, G10)', how: [iF(5 + R.x0, R.F50), `I.CBR_{5} = 100\\,\\dfrac{F_{5}}{19{,}95} = 100\\times\\dfrac{${k(R.F50, 3)}}{19{,}95} = ${k(R.I50, 1)}`] });
        L.push({ k: 'I', lab: 'Indice I.CBR retenu', u: '', tol: { rel: 0.04, abs: 0.5 }, val: R.I, na: 'Lectures insuffisantes.', ref: 'Cours, chapitre 2 (formulaire ch. 2, G11)', how: [`I.CBR = \\max(${k(R.I25, 1)}\\ ;\\ ${k(R.I50, 1)}) = ${k(R.I, 1)}`] });
        L.push({ k: 'IPI', lab: 'IPI', u: '', tol: { rel: 0.02 }, val: R.IPI, na: 'Forces de l\'éprouvette IPI manquantes.', ref: 'Même calcul que I.CBR, sur l\'éprouvette non immergée et sans surcharge (titre de NF P 94-078)', how: [`IPI = \\max\\left(100\\times\\dfrac{${k(+s.Fi25, 3)}}{13{,}35}\\ ;\\ 100\\times\\dfrac{${k(+s.Fi50, 3)}}{19{,}95}\\right) = \\max(${k(R.IPI25, 1)}\\ ;\\ ${k(R.IPI50, 1)}) = ${k(R.IPI, 1)}`] });
        return L;
      },
      interp: (R) => {
        if (!R.P || R.P.length < 3) return empty;
        const P = R.P, xm = Math.max(10, ...P.map((p) => p[0])), Fm = Math.max(...P.map((p) => p[1]));
        const ser = [{ nom: 'Lectures', points: P, lisse: true }];
        if (R.concave) ser.push({ nom: 'Tangente (nouvelle origine)', points: [[R.x0, 0], [P[R.iS + 1][0], P[R.iS + 1][1]]], marques: false, pointille: true });
        let h = '<h2>Courbe effort–enfoncement</h2>' + figBox({ type: 'courbe', titre: 'Poinçonnement CBR', x: { titre: 'Enfoncement (mm)', min: 0, max: xm }, y: { titre: 'Force (kN)', min: 0, max: Math.ceil(Fm * 1.15 * 10) / 10 }, series: ser, verticales: [{ x: 2.5 + R.x0, txt: '2,5' }, { x: 5 + R.x0, txt: '5' }], reperes: isN(R.F25) ? [{ x: 2.5 + R.x0, y: R.F25, txt: `${f(R.F25, 2)} kN` }, { x: 5 + R.x0, y: R.F50, txt: `${f(R.F50, 2)} kN` }] : [] });
        if (!isN(R.I)) return h;
        h += kv([['I.CBR<sub>2,5</sub>', f(R.I25, 1)], ['I.CBR<sub>5</sub>', f(R.I50, 1)], ['I.CBR', f(R.I, 1)], ['IPI', isN(R.IPI) ? f(R.IPI, 1) : '—'], ['Gonflement', isN(R.G) ? f(R.G, 2) : '—', '%']]);
        const o = [`I.CBR après immersion = <b>${f(R.I, 1)}</b> (indice à ${R.gov === 5 ? '5' : '2,5'} mm), sur une éprouvette à γ<sub>d</sub> = ${f(R.gd, 2)} kN/m³ (${f(R.taux, 1)} % de l'OPM) : plus l'indice est élevé, meilleure est la portance et plus minces sont les couches de chaussée au-dessus (cours).`];
        if (isN(R.IPI)) o.push(`IPI = ${f(R.IPI, 1)} : portance immédiate, à la mise en œuvre. L'immersion la réduit ici de ${f(100 - (R.I / R.IPI) * 100, 0)} % : c'est l'effet de l'eau, à prendre en compte si le sol peut se saturer sous la chaussée.`);
        if (isN(R.G)) o.push(`Gonflement de ${f(R.G, 2)} % en 4 jours : ${R.G < 0.5 ? 'faible, sol peu sensible à l\'eau' : R.G < 2 ? 'modéré, sol sensible à l\'eau' : 'fort, sol argileux gonflant à surveiller'} (repères de l'appli).`);
        return h + obs(o);
      },
      checks: (R) => {
        const L = [];
        if (!R.P || R.P.length < 4) return [ck('ko', 'Lectures de poinçonnement', 'Il faut les forces jusqu\'à 5 mm au moins.')];
        L.push(R.mono ? ck('ok', 'Courbe croissante', 'La force croît avec l\'enfoncement : pas de lecture aberrante.') : ck('warn', 'Courbe croissante', 'Une force diminue quand l\'enfoncement augmente : lecture fausse ou rupture du sol ; vérifie l\'anneau.'));
        L.push(R.concave ? ck('warn', 'Correction de l\'origine', `La courbe commence concave (mise en place du piston) : origine déplacée de x<sub>0</sub> = ${f(R.x0, 2)} mm. Les forces sont lues à ${f(2.5 + R.x0, 2)} et ${f(5 + R.x0, 2)} mm ; sans correction, I.CBR serait ${f(Math.max((100 * R.F25b) / 13.35, (100 * R.F50b) / 19.95), 1)} au lieu de ${f(R.I, 1)}.`) : ck('ok', 'Correction de l\'origine', 'Pas de concavité initiale : la partie la plus raide est au départ, aucune correction.'));
        L.push(R.gov === 5 ? ck('warn', 'Choix de l\'indice', `I.CBR<sub>5</sub> (${f(R.I50, 1)}) &gt; I.CBR<sub>2,5</sub> (${f(R.I25, 1)}) : le cours retient le plus grand, donc l'indice à 5 mm. Le manuel de l'US Navy demande dans ce cas de refaire l'essai pour confirmer.`) : ck('ok', 'Choix de l\'indice', `I.CBR<sub>2,5</sub> = ${f(R.I25, 1)} ≥ I.CBR<sub>5</sub> = ${f(R.I50, 1)} : on retient le plus grand des deux (cours), jamais la moyenne.`));
        L.push(R.I > 0 && R.I < 150 ? ck('ok', 'Ordre de grandeur et unités', `I.CBR = ${f(R.I, 1)} : forces bien en kN.`) : ck('ko', 'Ordre de grandeur et unités', `I.CBR = ${f(R.I, 1)} : invraisemblable ; force saisie en N au lieu de kN ?`));
        if (isN(R.G)) {
          L.push(R.jours >= 4 ? ck('ok', 'Durée d\'immersion', `${R.jours} jours : 4 jours en général (cours).`) : ck('warn', 'Durée d\'immersion', `${R.jours} jour(s) : le cours prévoit 4 jours en général.`));
          const frac = R.dH > 0.005 ? R.dLast / R.dH : 0;
          L.push(frac <= 0.15 ? ck('ok', 'Gonflement stabilisé', `Dernière journée : ${f(R.dLast, 2)} mm, ${f(frac * 100, 0)} % du gonflement total (repère de l'appli : ≤ 15 %).`) : ck('warn', 'Gonflement stabilisé', `La dernière journée apporte ${f(frac * 100, 0)} % du gonflement total : le sol gonfle encore, la portance mesurée est optimiste.`));
        } else L.push(ck('na', 'Gonflement', 'Lectures de gonflement absentes.'));
        if (isN(R.taux)) L.push(R.taux >= 95 && R.taux <= 102 ? ck('ok', 'État de l\'éprouvette', `γ<sub>d</sub> = ${f(R.taux, 1)} % de l'OPM : l'indice correspond bien à un sol compacté près de l'optimum.`) : ck('warn', 'État de l\'éprouvette', `γ<sub>d</sub> = ${f(R.taux, 1)} % de l'OPM : l'indice ne vaut que pour cette densité ; recompacte si on vise l'OPM.`));
        if (isN(R.IPI)) L.push(R.IPI >= R.I ? ck('ok', 'IPI et CBR après immersion', `IPI (${f(R.IPI, 1)}) ≥ I.CBR immergé (${f(R.I, 1)}) : l'eau réduit la portance, c'est cohérent.`) : ck('warn', 'IPI et CBR après immersion', `IPI (${f(R.IPI, 1)}) &lt; I.CBR immergé (${f(R.I, 1)}) : inhabituel ; vérifie que les deux éprouvettes ont la même densité et que les surcharges étaient en place.`));
        return L;
      },
      comprendre: {
        points: ['L\'indice CBR compare la portance du sol à celle d\'un matériau de référence (13,35 kN à 2,5 mm, 19,95 kN à 5 mm dans le cours).', 'I.CBR est par définition le plus grand des deux indices, jamais la moyenne.', 'L\'indice dépend de l\'état du sol : γ<sub>d</sub>, w et immersion doivent être donnés avec lui.', 'La correction d\'origine supprime l\'effet de la mise en place du piston ; elle augmente l\'indice.', 'IPI : portance au chantier ; CBR après immersion : portance dans le pire état hydrique.', 'Le gonflement révèle la sensibilité à l\'eau ; un gonflement non stabilisé rend l\'indice optimiste.'],
        erreurs: [['Force en N divisée par 13,35', 'Indice 1 000 fois trop grand.'], ['Pas de correction d\'une courbe concave', 'Forces lues trop tôt sur la courbe : indice sous-estimé.'], ['Moyenne des deux indices', 'Indice sous-estimé quand l\'indice à 5 mm est le plus fort.'], ['Vitesse d\'enfoncement trop rapide', 'Le sol réagit plus raide : force et indice surestimés.'], ['Surcharges oubliées', 'Sol moins confiné : indice sous-estimé, surtout pour les sols grenus.']],
        oral: [['Pourquoi immerger 4 jours ?', 'Pour mesurer la portance dans l\'état hydrique le plus défavorable que le sol pourra connaître sous la chaussée (cours).'], ['À quoi servent les disques de surcharge ?', 'Ils représentent le poids de la chaussée sur le sol support pendant le gonflement et le poinçonnement.'], ['Que vaut la pression de référence à 2,5 mm ?', '13,35 kN / 19,3 cm² ≈ 6,9 MPa (cours, étape ajoutée).']],
        quiz: [
          { q: 'F<sub>2,5</sub> = 1,10 kN et F<sub>5</sub> = 1,80 kN. I.CBR vaut…', c: ['8,2', '9,0', '8,6', '17,2'], b: 1, x: '8,2 et 9,0 : on retient le plus grand, 9,0 (cours).' },
          { q: 'La courbe commence concave. Que fait-on ?', c: ['On garde l\'origine', 'On déplace l\'origine au pied de la tangente à la partie la plus raide', 'On refait l\'essai plus vite', 'On prend la moyenne des forces'], b: 1, x: 'La nouvelle origine est l\'intersection de la tangente avec l\'axe des enfoncements ; les lectures de référence sont décalées d\'autant.' },
          { q: 'Quelle vitesse d\'enfoncement ?', c: ['1 mm/min', '1,27 mm/min', '12,7 mm/min', '5 mm/min'], b: 1, x: '1,27 mm/min (0,05 in/min), cours.' },
          { q: 'Que représente l\'IPI ?', c: ['La portance après 4 jours d\'eau', 'La portance immédiate, sans surcharge ni immersion', 'Le gonflement', 'La densité en place'], b: 1, x: 'Indice portant immédiat : aptitude du sol à porter les engins pendant le chantier.' },
          { q: 'Un sol argileux gonfle encore nettement le 4<sup>e</sup> jour. L\'indice mesuré est…', c: ['pessimiste', 'optimiste', 'exact'], b: 1, x: 'La portance baisse tant que le sol gonfle : l\'indice mesuré surestime la portance à long terme.' },
        ],
      },
      sources: [S.c2, S.msilaCbr, S.afnorCbr, S.tpub, S.slide, USU('Hauteur H<sub>0</sub> = 127 mm (déduite du volume utile 2 296 cm³ du cours et du diamètre 15,2 cm), repères de gonflement (0,5 et 2 %), stabilisation (dernière journée ≤ 15 % du total), plage 95–102 % de l\'OPM, interpolation linéaire entre lectures : choix pédagogiques signalés comme tels.')],
    });

    // ================================================================ 3. MASSE VOLUMIQUE EN PLACE (cône à sable)
    function terrain(o = {}) {
      let g = o.plan ? `<rect x="60" y="150" width="250" height="14" stroke-width="1.6"/><path d="M80 164v50M290 164v50" stroke-width="1.6"/>${X.t(16, 228, 'surface plane et lisse (table)', { s: 10.5 })}` : `<path d="M10 150h340" stroke-width="1.8"/><path d="M10 150v60M350 150v60" stroke-width=".6" stroke-dasharray="2 3"/>${X.dots(14, 154, 330, 50, 60, 0.9)}${X.t(16, 222, 'couche compactée', { s: 10.5 })}`;
      if (o.plaque) g += `<path d="M110 150h140" stroke-width="4"/>${X.t(106, 146, 'plaque', { s: 10.5, a: 'end' })}`;
      if (o.trou) g += `<path d="M150 151v34q30 14 60 0v-34" stroke-width="1.5" fill="${o.sable ? 'currentColor' : 'none'}" fill-opacity=".12"/>${o.sable ? X.dots(154, 156, 52, 30, 26, 1.1) : ''}`;
      if (o.cone) {
        g += `<path d="M150 150l22-30h16l22 30" stroke-width="1.6"/><rect x="171" y="104" width="18" height="16" stroke-width="1.3"/>${X.t(196, 116, 'robinet', { s: 10.5 })}<path d="M156 104q24-70 48 0z" stroke-width="1.6" fill="currentColor" fill-opacity="${o.flacon === 'vide' ? 0.05 : 0.22}"/>${X.t(212, 64, 'flacon de sable', { s: 10.5 })}`;
        if (o.coule) g += `<g class="es-a-shake">${X.dots(172, 122, 16, 26, 10, 1)}</g>`;
      }
      if (o.sac) g += `<path d="M282 150l6-40h40l6 40z" stroke-width="1.4" fill="currentColor" fill-opacity=".2"/>${X.t(286, 102, 'sac étanche', { s: 10.5 })}`;
      if (o.outil) g += `<g class="es-a-shake"><path d="M120 60l40 60" stroke-width="2.4"/><path d="M160 120l-6 8 10-2z" fill="currentColor"/></g>${X.t(70, 56, 'burin, cuillère', { s: 10.5 })}`;
      if (o.bal) g += X.balance(58, 92, o.bal, { lab: 'balance 1 g' });
      return X.svg(g, { lab: 'Mesure de masse volumique en place', h: 230 });
    }
    function etalon(full, txt) {
      let g = `<rect x="120" y="120" width="100" height="78" stroke-width="1.8"/>${full ? `<rect x="121" y="121" width="98" height="76" fill="currentColor" fill-opacity=".14" stroke="none"/>${X.dots(124, 124, 92, 70, 40, 1)}` : ''}${X.t(230, 160, 'récipient d\'étalonnage', { s: 10.5 })}${X.t(230, 174, 'V connu (948 cm³)', { s: 10.5 })}`;
      g += `<path d="M146 120l14-20h20l14 20" stroke-width="1.4"/><path d="M148 100q22-70 44 0z" stroke-width="1.6" fill="currentColor" fill-opacity=".2"/>`;
      if (full) g += `<g class="es-a-shake">${X.dots(160, 100, 20, 20, 8, 1)}</g>`;
      g += X.balance(60, 180, txt || '— g', { lab: 'balance 1 g' });
      return X.svg(g, { lab: 'Étalonnage du sable', h: 220 });
    }
    const SCD = ['Vc', 'Mca', 'Mcp', 'Mav', 'Map', 'Mh', 'm1', 'm2', 'm3', 'perte', 'gdOPM', 'wopt', 'V1', 'V2'];
    ESSAIS.push({
      k: 'densite-en-place', t: 'Masse volumique en place (cône à sable)', ch: [2], norme: 'NF P 94-061', famille: 'Contrôle du compactage',
      d: 'Étalonnage du sable, trou dans la couche compactée, volume par le sable (ou le densitomètre à membrane), γ<sub>d</sub> en place, taux de compactage et conformité à la spécification.',
      ico: '<path d="M4 44h72" stroke-width="1.8"/><path d="M28 44l8-12h8l8 12" stroke-width="1.5"/><path d="M30 32q10-34 20 0z" stroke-width="1.5"/><path d="M30 45v8q10 6 20 0v-8" stroke-width="1.3"/>',
      solTxt: (T) => T.type,
      prep: {
        but: '<p>Contrôler le <b>compactage sur chantier</b> : mesurer le poids volumique sec en place γ<sub>d</sub> d\'une couche compactée et le comparer à (γ<sub>d</sub>)<sub>max</sub> du Proctor modifié. Le cours donne deux spécifications : (a) γ<sub>d</sub> &gt; 95 % de (γ<sub>d</sub>)<sub>max</sub> ; (b) en plus, w dans w<sub>opt</sub> ± 2 %. Le cours cite trois appareils : cône de sable, densitomètre à membrane, densimètre.</p>',
        principe: '<p>On creuse un trou dans la couche et on pèse <b>tout</b> le sol extrait (M<sub>h</sub>) ; sa teneur en eau donne la masse sèche. Le <b>volume du trou</b> est mesuré en le remplissant d\'un sable sec calibré, de masse volumique ρ<sub>sable</sub> connue par étalonnage, versé par un cône : V = M<sub>sable dans le trou</sub>/ρ<sub>sable</sub> (cours, étape ajoutée). Le densitomètre à membrane mesure le même volume avec une membrane remplie d\'eau : V = V<sub>2</sub> − V<sub>1</sub>. On en tire ρ = M<sub>h</sub>/V, γ = ρ g, γ<sub>d</sub> = γ/(1 + w).</p>',
        grandeurs: [['ρ<sub>sable</sub>', 'masse volumique du sable versé (étalonnage)', 'g/cm³'], ['M<sub>cône</sub>', 'sable qui remplit le cône et le trou de la plaque', 'g', 1], ['M<sub>av</sub>, M<sub>ap</sub>', 'flacon avant et après le remplissage du trou', 'g', 1], ['M<sub>h</sub>', 'sol humide extrait', 'g', 1], ['V', 'volume du trou', 'cm³'], ['w', 'teneur en eau du sol extrait', '%'], ['γ<sub>d</sub>', 'poids volumique sec en place', 'kN/m³'], ['taux', 'γ<sub>d</sub>/(γ<sub>d</sub>)<sub>max</sub> OPM', '%']],
        schema: () => terrain({ plaque: 1, trou: 1, cone: 1, sable: 1 }),
        materiel: ['flacon à robinet et cône, plaque de base à trou central ;', 'sable sec, propre, uniforme, de masse volumique connue par étalonnage ;', 'récipient d\'étalonnage de volume connu ;', 'burin, marteau, cuillère, pinceau, sac ou seau étanche couvert ;', 'balance au gramme, réchaud ou étuve pour la teneur en eau ;', 'variante : densitomètre à membrane (embase, cylindre gradué, membrane en caoutchouc remplie d\'eau).'],
        echantillon: '<p>Point de contrôle choisi sur la couche finie, surface plane, sans grain détaché. Le trou fait 10 à 15 cm de profondeur (manuel de l\'UTA ; environ 10 cm au densitomètre) et le diamètre du trou de la plaque. Tout le matériau extrait est gardé dans un sac fermé pour ne rien perdre de son eau.</p>',
      },
      sheet: {
        scal: [{ k: 'Vc', lab: 'Volume du récipient d\'étalonnage', u: 'cm³', dec: 0 }, { k: 'Mca', lab: 'Flacon avant (cône sur plan)', u: 'g', dec: 0 }, { k: 'Mcp', lab: 'Flacon après (cône sur plan)', u: 'g', dec: 0 }, { k: 'Mav', lab: 'Flacon avant (trou) M<sub>av</sub>', u: 'g', dec: 0 }, { k: 'Map', lab: 'Flacon après (trou) M<sub>ap</sub>', u: 'g', dec: 0 }, { k: 'Mh', lab: 'Sol humide extrait M<sub>h</sub>', u: 'g', dec: 0 }, { k: 'm1', lab: 'm<sub>1</sub> tare', u: 'g', dec: 2 }, { k: 'm2', lab: 'm<sub>2</sub> humide', u: 'g', dec: 2 }, { k: 'm3', lab: 'm<sub>3</sub> sec', u: 'g', dec: 2 }, { k: 'perte', lab: 'Sol perdu (non récupéré)', u: 'g', dec: 0 }, { k: 'gdOPM', lab: '(γ<sub>d</sub>)<sub>max</sub> OPM', u: 'kN/m³', dec: 2 }, { k: 'wopt', lab: 'w<sub>opt</sub> OPM', u: '%', dec: 1 }, { k: 'V1', lab: 'Membrane : V<sub>1</sub> (facultatif)', u: 'cm³', dec: 0 }, { k: 'V2', lab: 'Membrane : V<sub>2</sub> (facultatif)', u: 'cm³', dec: 0 }],
        tabs: [{ id: 'cal', t: 'Étalonnage du sable', rowHead: 'Remplissage', dyn: true, newRow: () => ({ Mv: '', Mp: '' }), cols: [{ k: 'Mv', lab: 'Récipient vide', u: 'g', dec: 0 }, { k: 'Mp', lab: 'Récipient + sable', u: 'g', dec: 0 }, { k: 'rs', lab: 'ρ<sub>sable</sub>', u: 'g/cm³', dec: 4, calc: (r, d) => (+r.Mp - +r.Mv) / +d.scal.Vc }] }],
      },
      blank: () => ({ scal: Object.fromEntries(SCD.map((x) => [x, ''])), tabs: { cal: [] } }),
      mesInit: (d) => { if (!d.tabs.cal.length) d.tabs.cal = [{ Mv: '', Mp: '' }, { Mv: '', Mp: '' }]; return d; },
      gen: (R) => C.genDensite(R),
      calc: (d) => C.densite(d),
      steps: [
        {
          t: 'Étalonner le sable (deux remplissages)',
          faire: 'Pèse le récipient d\'étalonnage vide, remplis-le de sable en le versant par le cône, de la même façon qu\'il sera versé dans le trou (hauteur de chute constante, <b>sans choc ni vibration</b>), arase sans tasser et pèse. Recommence une seconde fois.',
          pourquoi: 'La masse volumique d\'un sable versé dépend de la façon de le verser : l\'étalonnage doit reproduire le geste du terrain. Deux remplissages contrôlent la répétabilité.',
          erreur: 'Taper sur le récipient ou le remplir à la main : sable plus dense qu\'au terrain, volume du trou sous-estimé, γ<sub>d</sub> surestimé.',
          acts: [{ id: 'cal', lab: 'Remplir et peser le récipient', en: (c) => c.d.tabs.cal.length < 2, run: (c) => {
            const T = c.T, n = c.d.tabs.cal.length, rho = T.rhoS * (1 + c.R.n(0, 0.002) + (n && T.vib ? 0.022 : 0)), Mv = 4120;
            if (!n) Object.assign(c.d.scal, { Vc: T.Vc, gdOPM: T.gdOPM, wopt: T.wopt });
            c.d.tabs.cal.push({ Mv, Mp: Math.round(Mv + rho * T.Vc) });
            return { h: `Remplissage ${n + 1} : récipient + sable = ${f(c.d.tabs.cal[n].Mp, 0)} g.${n && T.vib ? ' Attention : le récipient a été heurté pendant le remplissage.' : ''}${!n ? ` Référence du chantier : OPM (γ<sub>d</sub>)<sub>max</sub> = ${f(T.gdOPM, 2)} kN/m³, w<sub>opt</sub> = ${f(T.wopt, 1)} %.` : ''}`, c: n && T.vib ? 'warn' : '', anim: 1 };
          } }],
          done: (c) => c.d.tabs.cal.length >= 2,
          scene: (c) => etalon(c.d.tabs.cal.length > 0, c.d.tabs.cal.length ? `${f(c.d.tabs.cal[c.d.tabs.cal.length - 1].Mp, 0)} g` : '— g'),
        },
        {
          t: 'Mesurer la masse de sable qui remplit le cône',
          faire: 'Pèse le flacon plein, pose la plaque sur une surface plane et lisse, retourne le cône dessus, ouvre le robinet, laisse couler jusqu\'à l\'arrêt, ferme et repèse le flacon.',
          pourquoi: 'Une partie du sable versé reste dans le cône et le trou de la plaque, pas dans le trou du sol : il faut la retrancher.',
          erreur: 'Fermer le robinet avant l\'arrêt complet de l\'écoulement.',
          acts: [{ id: 'cone', lab: 'Remplir le cône et peser', max: 1, run: (c) => { const T = c.T; c.d.scal.Mca = T.Mbid; c.d.scal.Mcp = Math.round(T.Mbid - T.Mcone); return { h: `Flacon : ${f(c.d.scal.Mca, 0)} g avant, ${f(c.d.scal.Mcp, 0)} g après : M<sub>cône</sub> = ${f(c.d.scal.Mca - c.d.scal.Mcp, 0)} g.`, anim: 1 }; } }],
          scene: (c) => terrain({ plan: 1, plaque: 1, cone: 1, coule: c.n('cone') > 0, bal: c.n('cone') ? `${f(c.d.scal.Mcp, 0)} g` : '' }),
        },
        {
          t: 'Creuser le trou et peser tout le sol extrait',
          faire: 'Sur le point de contrôle, aplanis la surface, pose la plaque. Creuse par le trou central sur <b>10 à 15 cm</b>, à parois verticales, et mets <b>chaque grain</b> dans le sac étanche (pinceau, cuillère). Ferme le sac et pèse : M<sub>h</sub>. Prélève une prise de teneur en eau.',
          pourquoi: 'La masse extraite et le volume du trou doivent correspondre au même sol : tout grain perdu fausse ρ. Le sac fermé garde l\'eau du sol.',
          erreur: 'Laisser des grains au fond ou les perdre hors du sac (γ<sub>d</sub> sous-estimé), creuser sous les bords de la plaque, laisser le sac ouvert au soleil (w sous-estimée).',
          acts: [
            { id: 'creuser', lab: 'Creuser et peser le sac', max: 1, run: (c) => {
              const T = c.T, Mh = Math.round((T.gd * (1 + T.w / 100) / C.G) * T.Vt), perte = T.perte ? Math.round(c.R.r(15, 45)) : 0;
              c.d.scal.Mh = Mh - perte; c.d.scal.perte = perte;
              return { h: `Trou d'environ ${f(c.R.r(11, 14), 0)} cm. <b>M<sub>h</sub> = ${f(c.d.scal.Mh, 0)} g</b>.${perte ? ` Environ ${perte} g de sol sont tombés hors du sac et n'ont pas pu être récupérés (inscrit).` : ' Aucun grain perdu.'}`, c: perte ? 'warn' : 'ok', anim: 1 };
            } },
            { id: 'w', lab: 'Prélever la teneur en eau', max: 1, en: (c) => c.n('creuser') > 0, run: (c) => { const m1 = Math.round(c.R.r(30, 45) * 100) / 100, ms = c.R.r(150, 220), w = c.T.w + c.R.n(0, 0.08); Object.assign(c.d.scal, { m1, m2: Math.round((m1 + ms * (1 + w / 100)) * 100) / 100 }); c.v.m3 = Math.round((m1 + ms) * 100) / 100; return `Prise : m<sub>1</sub> = ${f(m1, 2)} g, m<sub>2</sub> = ${f(c.d.scal.m2, 2)} g.`; } },
          ],
          scene: (c) => terrain({ plaque: 1, trou: c.n('creuser') > 0, outil: !c.n('creuser'), sac: 1, bal: c.n('creuser') ? `${f(c.d.scal.Mh, 0)} g` : '' }),
        },
        {
          t: 'Remplir le trou de sable',
          faire: 'Pèse le flacon plein (M<sub>av</sub>), pose le cône sur la plaque, ouvre le robinet, laisse le sable remplir le trou et le cône jusqu\'à l\'arrêt, sans marcher ni faire vibrer à proximité. Ferme et repèse (M<sub>ap</sub>). Récupère le sable propre.',
          pourquoi: 'M<sub>av</sub> − M<sub>ap</sub> − M<sub>cône</sub> est la masse de sable dans le trou ; divisée par ρ<sub>sable</sub>, elle donne V.',
          erreur: 'Vibrations (compacteur voisin) pendant l\'écoulement : sable plus dense, V sous-estimé.',
          acts: [{ id: 'rem', lab: 'Remplir le trou et peser', max: 1, run: (c) => { const T = c.T, Ms = T.Vt * T.rhoS * (1 + c.R.n(0, 0.002)); c.d.scal.Mav = T.Mbid; c.d.scal.Map = Math.round(T.Mbid - T.Mcone - Ms); return { h: `Flacon : ${f(c.d.scal.Mav, 0)} g avant, ${f(c.d.scal.Map, 0)} g après.`, anim: 1 }; } }],
          scene: (c) => terrain({ plaque: 1, trou: 1, cone: 1, sable: c.n('rem') > 0, coule: c.n('rem') > 0, flacon: c.n('rem') ? 'vide' : '', bal: c.n('rem') ? `${f(c.d.scal.Map, 0)} g` : '' }),
        },
        {
          t: 'Sécher la prise de teneur en eau',
          faire: 'Sèche la prise (étuve à 105 °C au laboratoire, ou réchaud sur place) jusqu\'à masse constante et pèse m<sub>3</sub>.',
          pourquoi: 'γ<sub>d</sub> = γ/(1 + w) et la spécification (b) portent sur la teneur en eau réelle de la couche.',
          erreur: 'Brûler le sol au réchaud (matières organiques, eau de constitution) : w surestimée.',
          acts: [{ id: 'etu', lab: 'Sécher puis peser', max: 1, run: (c) => { c.d.scal.m3 = c.v.m3; return { h: `m<sub>3</sub> = ${f(c.v.m3, 2)} g. Passe à l'onglet Calculer.`, c: 'ok', anim: 1 }; } }],
          scene: (c) => etuvePesee(!c.n('etu'), c.n('etu') ? 'm₃' : '— g'),
        },
      ],
      inputs: (R, d) => {
        const s = d.scal, L = [];
        L.push({ k: 'rs', lab: 'ρ<sub>sable</sub> (moyenne)', u: 'g/cm³', tol: { abs: 0.003 }, val: R.rhoS, na: 'Étalonnage manquant.', ref: 'Étape ajoutée (manuel de l\'UTA, ASTM D1556)', how: [`\\rho_{sable} = \\dfrac{M_p - M_v}{V_c} :\\ ${R.rhoSi.map((x) => k(x, 4)).join('\\ ;\\ ')}\\ \\text{g/cm}^3`, `\\text{moyenne : } ${k(R.rhoS, 4)}\\ \\text{g/cm}^3`] });
        const memb = R.memb;
        L.push({ k: 'V', lab: 'Volume du trou V', u: 'cm³', tol: { rel: 0.01 }, val: R.V, na: 'Pesées du flacon ou étalonnage manquants.', ref: 'Cours, chapitre 2, principe du cône de sable (formulaire ch. 2, G16)', how: memb ? [`V = V_2 - V_1 = ${k(+s.V2, 0)} - ${k(+s.V1, 0)} = ${k(R.V, 0)}\\ \\text{cm}^3`] : [`M_{\\text{cône}} = ${k(+s.Mca, 0)} - ${k(+s.Mcp, 0)} = ${k(R.Mcone, 0)}\\ \\text{g}`, `M_{trou} = M_{av} - M_{ap} - M_{\\text{cône}} = ${k(+s.Mav, 0)} - ${k(+s.Map, 0)} - ${k(R.Mcone, 0)} = ${k(R.Msab, 0)}\\ \\text{g}`, `V = \\dfrac{M_{trou}}{\\rho_{sable}} = \\dfrac{${k(R.Msab, 0)}}{${k(R.rhoS, 4)}} = ${k(R.V, 0)}\\ \\text{cm}^3`] });
        L.push({ k: 'w', lab: 'Teneur en eau en place w', u: '%', tol: { abs: 0.05 }, val: R.w, ref: REFW, how: [wTex(+s.m1, +s.m2, +s.m3, R.w)] });
        L.push({ k: 'gd', lab: 'γ<sub>d</sub> en place', u: 'kN/m³', tol: { abs: 0.03 }, val: R.gd, ref: 'Cours, chapitre 2 (formulaire ch. 2, G2, G16)', how: [`\\rho = \\dfrac{M_h}{V} = \\dfrac{${k(R.Mh, 0)}}{${k(R.V, 0)}} = ${k(R.rho, 4)}\\ \\text{g/cm}^3 \\qquad \\gamma = 9{,}81\\,\\rho = ${k(R.g, 3)}\\ \\text{kN/m}^3`, `\\gamma_d = \\dfrac{\\gamma}{1+w} = \\dfrac{${k(R.g, 3)}}{1 + ${k(R.w / 100, 4)}} = ${k(R.gd, 3)}\\ \\text{kN/m}^3`] });
        L.push({ k: 'taux', lab: 'Taux de compactage γ<sub>d</sub>/(γ<sub>d</sub>)<sub>max</sub>', u: '%', tol: { abs: 0.3 }, val: R.taux, na: '(γ<sub>d</sub>)<sub>max</sub> de référence manquant.', ref: 'Cours, chapitre 2, spécifications', how: [`\\dfrac{${k(R.gd, 3)}}{${k(R.gdOPM, 2)}}\\times100 = ${k(R.taux, 1)}\\ \\%`] });
        L.push({ k: 'spec', lab: 'Spécification (b) du cours', type: 'choice', opts: ['Accepté', 'Rejeté'], val: isN(R.taux) && isN(R.w) && isN(R.wopt) ? (R.specB ? 'Accepté' : 'Rejeté') : null, na: 'Taux ou teneur en eau de référence manquant.', ref: 'Cours, chapitre 2 (formulaire ch. 2, § 5.3)', how: [`<p>γ<sub>d</sub> ${R.specA ? '&gt;' : '≤'} 95 % de l'OPM (${f(R.taux, 1)} %) ; |w − w<sub>opt</sub>| = |${f(R.w, 2)} − ${f(R.wopt, 1)}| = ${f(Math.abs(R.w - R.wopt), 2)} ${Math.abs(R.w - R.wopt) <= 2 ? '≤' : '&gt;'} 2 % → <b>${R.specB ? 'accepté' : 'rejeté'}</b>.</p>`] });
        return L;
      },
      interp: (R) => {
        if (!isN(R.gd)) return empty;
        let h = '';
        if (isN(R.gdOPM) && isN(R.wopt)) {
          const w0 = Math.floor(Math.min(R.w, R.wopt) - 4), w1 = Math.ceil(Math.max(R.w, R.wopt) + 4), y95 = 0.95 * R.gdOPM;
          h += '<h2>Position du contrôle par rapport à la spécification</h2>' + figBox({ type: 'courbe', titre: 'Spécification (b) du cours', x: { titre: 'Teneur en eau w (%)', min: w0, max: w1 }, y: { titre: 'γd (kN/m³)', min: Math.floor(Math.min(R.gd, y95) - 1), max: Math.ceil(R.gdOPM + 1) }, series: [{ nom: 'Zone acceptée (b)', points: [[R.wopt - 2, y95], [R.wopt - 2, R.gdOPM + 0.6], [R.wopt + 2, R.gdOPM + 0.6], [R.wopt + 2, y95], [R.wopt - 2, y95]], marques: false }], horizontales: [{ y: y95, txt: '95 % OPM' }, { y: R.gdOPM, txt: 'OPM' }], reperes: [{ x: R.w, y: R.gd, txt: 'contrôle' }] });
        }
        h += kv([['V trou', f(R.V, 0), 'cm³'], ['w', f(R.w, 1), '%'], ['γ<sub>d</sub>', f(R.gd, 2), 'kN/m³'], ['Taux', isN(R.taux) ? f(R.taux, 1) : '—', '%']]);
        if (!isN(R.taux)) return h;
        return h + obs([`γ<sub>d</sub> en place = ${f(R.gd, 2)} kN/m³, soit <b>${f(R.taux, 1)} %</b> de l'OPM. Spécification (a) : ${R.specA ? 'acceptée' : 'rejetée'} ; spécification (b) : <b>${R.specB ? 'acceptée' : 'rejetée'}</b>${R.specA && !R.specB ? ` (w = ${f(R.w, 1)} % hors de w<sub>opt</sub> ± 2 %)` : ''}.`, R.specB ? 'La couche peut être réceptionnée en ce point ; on multiplie les points de contrôle sur la planche.' : R.specA ? 'Densité suffisante mais teneur en eau hors fourchette : la couche risque de mal se comporter (gonflement ou retrait, perte de portance) ; corriger la teneur en eau des couches suivantes.' : 'Densité insuffisante : passes de compacteur supplémentaires (ou correction de la teneur en eau), puis nouveau contrôle.']);
      },
      checks: (R) => {
        const L = [];
        L.push(!isN(R.ecartCal) ? ck(R.memb ? 'na' : 'warn', 'Étalonnage du sable répété', R.memb ? 'Volume mesuré au densitomètre à membrane.' : 'Un seul remplissage d\'étalonnage : fais-en au moins deux pour contrôler la répétabilité.') : R.ecartCal <= 1 ? ck('ok', 'Étalonnage du sable répété', `Écart entre remplissages : ${f(R.ecartCal, 2)} % (repère de l'appli ≤ 1 %).`) : ck('ko', 'Étalonnage du sable répété', `Écart de ${f(R.ecartCal, 2)} % entre les remplissages : sable tassé par un choc ou versé autrement. Refais l'étalonnage, sinon le volume du trou est faux du même ordre.`));
        L.push(R.memb ? ck('na', 'Masse de sable du cône', 'Méthode à la membrane : pas de cône.') : R.Mcone > 0 ? ck('ok', 'Masse de sable du cône retranchée', `M<sub>cône</sub> = ${f(R.Mcone, 0)} g, retranchée du sable versé.`) : ck('ko', 'Masse de sable du cône retranchée', 'M<sub>cône</sub> absente ou négative : le volume du trou serait surestimé.'));
        const pp = R.perte / R.Mh * 100;
        L.push(!isN(R.perte) ? ck('na', 'Trou sans perte de matériau', 'Masse perdue non renseignée.') : pp <= 0.5 ? ck('ok', 'Trou sans perte de matériau', 'Tout le sol extrait a été recueilli : masse et volume portent sur le même sol.') : ck(pp <= 2 ? 'warn' : 'ko', 'Trou sans perte de matériau', `${f(R.perte, 0)} g perdus (${f(pp, 1)} % de M<sub>h</sub>) : γ<sub>d</sub> sous-estimé d'autant. ${pp > 2 ? 'Refais le point.' : 'Signale-le sur le procès-verbal.'} (repères de l'appli : 0,5 et 2 %)`));
        L.push(R.V >= 1000 && R.V <= 4000 ? ck('ok', 'Volume du trou plausible', `${f(R.V, 0)} cm³ pour un trou de 10 à 15 cm.`) : ck('warn', 'Volume du trou plausible', `${f(R.V, 0)} cm³ : inhabituel pour un trou de 10 à 15 cm (repère de l'appli 1 000 à 4 000 cm³) ; vérifie les pesées du flacon.`));
        if (isN(R.taux)) L.push(R.taux <= 103 && R.taux >= 80 ? ck('ok', 'Taux de compactage plausible', `${f(R.taux, 1)} % de l'OPM.`) : ck('warn', 'Taux de compactage plausible', `${f(R.taux, 1)} % de l'OPM : ${R.taux > 103 ? 'au-dessus du Proctor modifié, suspect (volume sous-estimé ? sable tassé ? référence OPM d\'un autre sol ?)' : 'très faible : vérifie le volume et la référence'}.`));
        if (isN(R.taux) && isN(R.wopt)) L.push(R.specB ? ck('ok', 'Conformité à la spécification (b)', 'γ<sub>d</sub> &gt; 95 % de l\'OPM et w dans w<sub>opt</sub> ± 2 %.') : ck('ko', 'Conformité à la spécification (b)', `${R.specA ? 'Densité suffisante, mais' : 'Densité insuffisante ;'} w = ${f(R.w, 1)} % pour w<sub>opt</sub> = ${f(R.wopt, 1)} %.`));
        return L;
      },
      comprendre: {
        points: ['Masse et volume doivent porter sur exactement le même sol : rien ne se perd entre le trou et le sac.', 'Le sable est étalonné en le versant comme sur le terrain : sa masse volumique dépend de la façon de le verser.', 'Le sable resté dans le cône n\'est pas dans le trou : on le retranche.', 'Le contrôle se fait sur γ<sub>d</sub>, comparé au Proctor modifié de référence.', 'La spécification (b) ajoute une condition sur w : la densité seule ne suffit pas.', 'Le densitomètre à membrane mesure le même volume par l\'eau : V = V<sub>2</sub> − V<sub>1</sub>.'],
        erreurs: [['Sol perdu hors du sac', 'M<sub>h</sub> trop faible : γ<sub>d</sub> et taux sous-estimés (couche refusée à tort).'], ['Vibrations pendant le remplissage', 'Sable plus dense : V sous-estimé, γ<sub>d</sub> surestimé (couche acceptée à tort).'], ['M<sub>cône</sub> oubliée', 'V surestimé : γ<sub>d</sub> sous-estimé.'], ['Sac laissé ouvert', 'w sous-estimée : γ<sub>d</sub> surestimé.'], ['Référence Proctor normal au lieu de modifié', 'Taux surestimé.']],
        oral: [['Pourquoi verser le sable d\'une hauteur constante ?', 'Parce que sa masse volumique en dépend : elle doit être la même à l\'étalonnage et dans le trou.'], ['Quel est l\'effet d\'un trou à parois irrégulières ?', 'Le sable remplit bien les irrégularités (avantage du cône sur la membrane), mais un trou évasé sous la plaque fausse le volume.'], ['Que faire si le contrôle est rejeté ?', 'Compacter davantage ou corriger la teneur en eau, puis refaire le contrôle au même endroit.']],
        quiz: [
          { q: 'M<sub>av</sub> − M<sub>ap</sub> = 4 600 g, M<sub>cône</sub> = 1 250 g, ρ<sub>sable</sub> = 1,45 g/cm³. V vaut…', c: ['3 172 cm³', '2 310 cm³', '4 034 cm³', '3 350 cm³'], b: 1, x: '(4 600 − 1 250)/1,45 = 2 310 cm³.' },
          { q: 'γ<sub>d</sub> = 18,9 kN/m³, OPM 19,6 kN/m³, w = w<sub>opt</sub> + 2,5 %. Spécification (b) ?', c: ['Acceptée', 'Rejetée'], b: 1, x: 'Taux 96,4 % &gt; 95 % mais w hors de w<sub>opt</sub> ± 2 % : rejetée.' },
          { q: 'Des vibrations pendant le remplissage du trou rendent γ<sub>d</sub>…', c: ['surestimé', 'sous-estimé', 'inchangé'], b: 0, x: 'Le sable se tasse : plus de masse dans le même trou, V calculé trop petit, γ<sub>d</sub> trop grand.' },
          { q: 'Que mesure-t-on au densitomètre à membrane ?', c: ['La masse du sol', 'Le volume du trou par la différence de deux lectures', 'La teneur en eau', 'La portance'], b: 1, x: 'V = V<sub>2</sub> − V<sub>1</sub>, lus avant et après le creusement.' },
        ],
      },
      sources: [S.c2, S.utaSc, S.slide, { t: 'AFNOR — fiche de la norme NF P 94-061-2 (densitomètre à membrane), titre', u: 'https://www.boutique.afnor.org/en-gb/standard/nf-p940612/soils-investigation-and-testing-determination-of-density-of-materials-on-si/fa040227/11069', note: 'Lu seulement le titre (détermination de la masse volumique d\'un matériau en place) ; la partie cône à sable de la série NF P 94-061 n\'a pas été lue.' }, USU('Récipient d\'étalonnage de 948 cm³ (comme le manuel de l\'UTA, qui emploie un moule de compactage), écart d\'étalonnage ≤ 1 %, perte de sol ≤ 0,5 % (alerte) et 2 % (refus), volume de trou 1 000 à 4 000 cm³, taux 80 à 103 % : choix pédagogiques signalés comme tels.')],
    });

    // ================================================================ 4. PERMÉAMÈTRES
    function perm(mode, o = {}) {
      const sx = 140, sw = 80, sy = 120, sh = 76;
      let g = `<rect x="${sx}" y="${sy}" width="${sw}" height="${sh}" fill="currentColor" fill-opacity="${o.sat ? 0.18 : 0.08}" stroke-width="1.7"/>${X.dots(sx + 4, sy + 6, sw - 8, sh - 12, 18, 1)}<path d="M${sx - 6} ${sy}h${sw + 12}M${sx - 6} ${sy + sh}h${sw + 12}" stroke-width="1" stroke-dasharray="3 2"/>${X.t(sx + sw + 10, sy + sh / 2, 'échantillon L', { s: 10.5 })}${X.t(sx + sw + 10, sy + sh / 2 + 13, 'pierres poreuses', { s: 10 })}`;
      if (o.sat) g += `<rect x="${sx + 1}" y="${sy + 1}" width="${sw - 2}" height="${sh - 2}" ${X.wf} stroke="none"/>`;
      if (mode === 1) {
        g += `<rect x="${sx}" y="56" width="${sw}" height="${sy - 56}" ${o.sat ? X.wf : ''} stroke-width="1.4"/><path d="M${sx} 56h${sw}" ${X.ws} stroke-width="1.6"/><path d="M${sx + sw} 56h36v8" stroke-width="1.2"/>${X.t(sx + sw + 40, 54, 'trop-plein', { s: 10.5 })}`;
        g += `${X.arrow(sx + 20, 24, sx + 20, 52, { w: 1 })}${X.t(sx + 28, 30, 'alimentation : niveau constant', { s: 10.5 })}`;
        g += `<path d="M${sx - 30} 56h24M${sx - 30} ${sy + sh + 26}h24M${sx - 18} 58v${sy + sh + 22 - 58}" stroke-width="1"/>${X.t(sx - 24, (56 + sy + sh + 26) / 2, `h = ${o.h ? f(o.h, 1) + ' cm' : 'Δh'}`, { a: 'end', s: 11 })}`;
        g += `<path d="M${sx + sw / 2} ${sy + sh}v20h70v14" ${X.ws} stroke-width="1.6"/><path d="M${sx + sw / 2 + 50} ${sy + sh + 34}v40h40v-40" stroke-width="1.3"/><rect x="${sx + sw / 2 + 51}" y="${sy + sh + 74 - (o.V ? 24 : 4)}" width="38" height="${o.V ? 24 : 4}" ${X.wf} stroke="none"/>${o.V ? X.t(sx + sw / 2 + 96, sy + sh + 52, `V = ${f(o.V, 1)} cm³`, { s: 10.5, b: 1 }) + X.t(sx + sw / 2 + 96, sy + sh + 66, `en t = ${o.t} s`, { s: 10.5 }) : X.t(sx + sw / 2 + 96, sy + sh + 60, 'éprouvette', { s: 10.5 })}`;
        if (o.flow) g += `<g class="es-a-drop"><circle cx="${sx + sw / 2 + 70}" cy="${sy + sh + 40}" r="2" fill="${X.W}" stroke="none"/></g>`;
      } else {
        const tx = sx + sw / 2 - 6, lv = o.hy !== undefined ? o.hy : 30;
        g += `<rect x="${tx}" y="10" width="12" height="${sy - 10}" stroke-width="1.3"/><rect x="${tx}" y="${lv}" width="12" height="${sy - lv}" ${X.wf} stroke="none"/><path d="M${tx} ${lv}h12" ${X.ws} stroke-width="1.8"/>${X.t(tx - 6, 22, 'tube gradué, section a', { a: 'end', s: 10.5 })}`;
        if (o.h) g += X.t(tx + 18, lv + 4, `h = ${f(o.h, 1)} cm${o.t !== undefined ? ` à t = ${f(o.t, 0)} s` : ''}`, { s: 11, b: 1 });
        g += `<path d="M${sx - 40} ${sy + sh + 24}h${sw + 80}" ${X.ws} stroke-width="1.6"/>${X.t(sx - 40, sy + sh + 40, 'niveau aval : référence des charges', { s: 10.5 })}<path d="M${sx + sw / 2} ${sy + sh}v24" ${X.ws}/>`;
      }
      if (o.therm) g += `<rect x="300" y="70" width="10" height="110" rx="5" stroke-width="1.3"/><circle cx="305" cy="188" r="9" stroke-width="1.3" fill="currentColor" fill-opacity=".35"/><path d="M305 182V${o.Tc ? 180 - (o.Tc - 15) * 5 : 130}" stroke-width="3"/>${X.t(296, 64, o.Tc ? `${f(o.Tc, 1)} °C` : 'thermomètre', { a: 'middle', s: 11, b: 1 })}`;
      return X.svg(g, { lab: mode === 1 ? 'Perméamètre à charge constante' : 'Perméamètre à charge variable', h: 270 });
    }
    const KCL = C.KCL.map((c) => c[1]);
    const kCm = (r, d) => (+r.V * +d.scal.L) / (Math.PI * +d.scal.D * +d.scal.D / 4 * +r.h * +r.t);
    ESSAIS.push({
      k: 'permeametre', t: 'Perméamètre à charge constante et à charge variable', ch: [3], norme: 'NF EN ISO 17892-11', famille: 'Eau dans les sols', lab: 'permea',
      d: 'Choix du perméamètre selon le sol, saturation, régime permanent, mesures (V, t ou h₁, h₂, Δt), k par les formules du cours, correction à 20 °C et contrôle des ordres de grandeur.',
      ico: '<rect x="30" y="30" width="20" height="18" stroke-width="1.6"/><rect x="37" y="4" width="6" height="26" stroke-width="1.2"/><path d="M37 12h6" stroke="#2a83ab" stroke-width="2"/><path d="M14 56h52" stroke="#2a83ab" stroke-width="1.6"/><path d="M40 48v8" stroke="#2a83ab"/>',
      solTxt: (T) => T.type,
      prep: {
        but: '<p>Mesurer le <b>coefficient de perméabilité k</b> d\'un sol saturé (loi de Darcy V = k i, cours). k sert à calculer les débits de fuite sous un barrage ou une palplanche, à dimensionner un épuisement de fouille ou un drain, à choisir un matériau de filtre ou d\'étanchéité, et il gouverne la vitesse de consolidation des argiles.</p>',
        principe: '<p><b>Charge constante</b> (sol perméable, k &gt; 10<sup>−3</sup> cm/s) : on maintient une différence de charge h constante sur l\'échantillon de longueur L et de section S, on recueille un volume V en un temps t : k = Q L/(S h), Q = V/t. <b>Charge variable</b> (sol peu perméable, k &lt; 10<sup>−3</sup> cm/s) : l\'eau vient d\'un tube de section s dont le niveau baisse de h<sub>1</sub> à h<sub>2</sub> en Δt ; en écrivant que le débit sortant du tube traverse l\'échantillon, −s dh/dt = k S h/L, on intègre : k = 2,3 (s L/(S Δt)) log<sub>10</sub>(h<sub>1</sub>/h<sub>2</sub>) (cours, polycopié § 3.7). k dépend de la température de l\'eau (viscosité) : on le ramène à 20 °C.</p>',
        grandeurs: [['L, D', 'longueur et diamètre de l\'échantillon (S = πD²/4)', 'cm', 1], ['h', 'différence de charge constante (charge constante)', 'cm', 1], ['V, t', 'volume recueilli et durée', 'cm³, s', 1], ['s (a)', 'section du tube (charge variable)', 'cm²', 1], ['h<sub>1</sub>, h<sub>2</sub>, Δt', 'charges lues au début et à la fin, durée', 'cm, s', 1], ['T', 'température de l\'eau', '°C', 1], ['i, Q', 'gradient h/L ; débit V/t', '—, cm³/s'], ['k, k<sub>20</sub>', 'perméabilité à T et à 20 °C', 'm/s']],
        schema: () => perm(1, { sat: 1 }),
        materiel: ['cellule de perméamètre (cylindre, pierres poreuses ou grilles, couvercle) ;', 'réservoir à niveau constant avec trop-plein et manomètres (charge constante) ;', 'tube gradué de petite section (charge variable) ;', 'éprouvette graduée, chronomètre, thermomètre au 0,1 °C ;', 'eau désaérée, pompe à vide pour la saturation ;', 'règle et pied à coulisse.'],
        echantillon: '<p>Échantillon intact taillé ou sol remanié reconstitué à la densité voulue (couches régulières). Le diamètre doit valoir au moins 8 à 12 fois le plus gros grain (ASTM D2434). L\'échantillon est <b>saturé</b> par le bas, lentement, à l\'eau désaérée, pour chasser l\'air : la loi de Darcy du cours suppose un sol saturé.</p>',
      },
      sheet: {
        scal: [{ k: 'mode', lab: 'Essai (1 = charge constante, 2 = charge variable)', u: '', dec: 0 }, { k: 'nat', lab: 'Nature du sol (ligne 1 à 5 du tableau du cours)', u: '', dec: 0 }, { k: 'L', lab: 'Longueur L', u: 'cm', dec: 1 }, { k: 'D', lab: 'Diamètre D', u: 'cm', dec: 1 }, { k: 'a', lab: 'Section du tube s (charge variable)', u: 'cm²', dec: 2 }, { k: 'T', lab: 'Température de l\'eau', u: '°C', dec: 1 }],
        tabs: [
          { id: 'cst', t: 'Charge constante', rowHead: 'Mesure', dyn: true, newRow: (r) => ({ h: r.length ? r[r.length - 1].h : '', V: '', t: '' }), cols: [{ k: 'h', lab: 'Charge h', u: 'cm', dec: 1 }, { k: 'V', lab: 'Volume V', u: 'cm³', dec: 1 }, { k: 't', lab: 'Durée t', u: 's', dec: 0 }, { k: 'k', lab: 'k', u: 'cm/s', dec: 6, calc: kCm }] },
          { id: 'var', t: 'Charge variable', rowHead: 'Lecture', dyn: true, newRow: () => ({ t: '', h: '' }), cols: [{ k: 't', lab: 'Temps t', u: 's', dec: 0 }, { k: 'h', lab: 'Charge h', u: 'cm', dec: 1 }] },
        ],
      },
      blank: () => ({ scal: { mode: '', nat: '', L: '', D: '', a: '', T: '' }, tabs: { cst: [], var: [] } }),
      mesInit: (d) => { if (!d.tabs.cst.length && !d.tabs.var.length) { d.scal.mode = d.scal.mode || 1; d.tabs.cst = [0, 1, 2].map(() => ({ h: '', V: '', t: '' })); d.tabs.var = Array.from({ length: 5 }, () => ({ t: '', h: '' })); } return d; },
      gen: (R) => C.genPermea(R),
      calc: (d) => C.permea(d),
      steps: [
        {
          t: 'Identifier le sol et choisir le perméamètre',
          faire: 'Lis la description et la granulométrie de l\'échantillon, estime l\'ordre de grandeur de k avec le tableau du cours et choisis l\'appareil : charge constante si k &gt; 10<sup>−3</sup> cm/s (10<sup>−5</sup> m/s), charge variable sinon (polycopié 2026-2027, § 3.7).',
          pourquoi: 'Dans un sol peu perméable, le volume recueilli à charge constante serait minuscule et l\'évaporation le fausserait ; dans un sol perméable, le tube d\'une charge variable se viderait en quelques secondes.',
          erreur: 'Choisir la charge constante pour une argile (des jours pour quelques cm³) ou la charge variable pour un sable propre (niveau impossible à suivre).',
          acts: [
            { id: 'cst', lab: 'Charge constante', pri: false, count: false, en: (c) => !c.v.ok && !c.v.no1, run: (c) => (c.T.mode === 1 ? (c.v.ok = 1, c.v.mode = 1, { h: `Bon choix : ${c.T.type}, k attendu dans la ligne ${c.T.nat} du tableau (${C.KCL[c.T.nat - 1][1]}), au-dessus de 10<sup>−3</sup> cm/s.`, c: 'ok' }) : (c.v.no1 = 1, { h: `Pour un ${c.T.type}, k est sous 10<sup>−3</sup> cm/s : à charge constante, le débit serait trop faible pour être mesuré. Choisis l'autre appareil.`, c: 'warn' })) },
            { id: 'var', lab: 'Charge variable', pri: false, count: false, en: (c) => !c.v.ok && !c.v.no2, run: (c) => (c.T.mode === 2 ? (c.v.ok = 1, c.v.mode = 2, { h: `Bon choix : ${c.T.type}, k attendu dans la ligne ${c.T.nat} du tableau (${C.KCL[c.T.nat - 1][1]}), sous 10<sup>−3</sup> cm/s.`, c: 'ok' }) : (c.v.no2 = 1, { h: `Pour un ${c.T.type}, k dépasse 10<sup>−3</sup> cm/s : le tube se viderait en quelques secondes. Choisis l'autre appareil.`, c: 'warn' })) },
          ],
          done: (c) => !!c.v.ok,
          scene: (c) => perm(c.v.mode || c.T.mode, {}),
        },
        {
          t: 'Monter et saturer l\'échantillon',
          faire: 'Mesure L et D. Place l\'échantillon entre deux pierres poreuses humides, ferme la cellule. Fais le vide puis sature lentement <b>par le bas</b> avec de l\'eau désaérée jusqu\'à ce qu\'elle déborde en haut sans bulle ; purge l\'air des tuyaux.',
          pourquoi: 'Des bulles d\'air bouchent des pores : k mesuré trop faible et instable. Saturer par le bas pousse l\'air vers le haut au lieu de le piéger.',
          erreur: 'Saturer par le haut, avec de l\'eau du robinet chargée d\'air, ou trop vite (l\'écoulement remanie l\'échantillon).',
          acts: [{ id: 'sat', lab: 'Mesurer, monter, saturer', max: 1, run: (c) => { const T = c.T; Object.assign(c.d.scal, { mode: c.v.mode, nat: T.nat, L: T.L, D: T.D, a: c.v.mode === 2 ? T.a : '' }); return { h: `L = ${f(T.L, 1)} cm, D = ${f(T.D, 1)} cm${c.v.mode === 2 ? `, tube s = ${f(T.a, 2)} cm²` : ''}. Saturation par le bas : l'eau déborde sans bulle.`, anim: 1 }; } }],
          scene: (c) => perm(c.v.mode, { sat: c.n('sat') > 0 }),
        },
        {
          t: 'Établir le régime et mesurer',
          faire: 'Charge constante : règle le réservoir pour un gradient h/L modéré (0,2 à 0,5 pour un sol granulaire, ASTM D2434), attends que les niveaux soient stables, puis mesure plusieurs fois le volume V recueilli en un temps t, jusqu\'à trois valeurs de k concordantes. Tu peux changer la charge pour vérifier que v reste proportionnel à i. Charge variable : remplis le tube, ouvre le robinet et lis la charge h à intervalles réguliers (au moins six lectures).',
          pourquoi: 'La formule suppose un écoulement permanent et laminaire. Au début, l\'air résiduel et le réarrangement donnent des débits qui varient : on ne garde que les mesures stabilisées.',
          erreur: 'Mesurer dès l\'ouverture (régime transitoire), ou monter la charge très haut (écoulement turbulent, érosion interne).',
          acts: [
            { id: 'h2', lab: 'Augmenter la charge', pri: false, count: false, en: (c) => c.v.mode === 1 && c.d.tabs.cst.length > 0 && !c.v.h2, run: (c) => { c.v.h2 = 1; c.v.hh = Math.round(c.T.h * 13) / 10; return `Nouvelle charge h = ${f(c.v.hh, 1)} cm (i = ${f(c.v.hh / c.T.L, 2)}). Attends la stabilisation et refais des mesures : k doit rester le même.`; } },
            { id: 'lire', lab: 'Lire la charge h', count: false, en: (c) => c.v.mode === 2 && c.d.tabs.var.length < 8, run: (c) => { const n = c.d.tabs.var.length, r = C.lecVar(c.T, n, c.R); c.d.tabs.var.push(r); return { h: n ? `t = ${f(r.t, 0)} s : h = ${f(r.h, 1)} cm.` : `Robinet ouvert à t = 0 : h<sub>1</sub> = ${f(r.h, 1)} cm.`, anim: 1 }; } },
            { id: 'mes', lab: 'Mesurer V en t', count: false, en: (c) => c.v.mode === 1 && c.d.tabs.cst.length < 10, run: (c) => { c.v.n = (c.v.n || 0); const h = c.v.hh || c.T.h, r = C.mesCst(c.T, c.v.n++, h, c.R); c.d.tabs.cst.push(r); return { h: `h = ${f(h, 1)} cm : V = ${f(r.V, 1)} cm³ en ${r.t} s.`, anim: 1 }; } },
          ],
          done: (c) => { if (c.v.mode === 2) return c.d.tabs.var.length >= 6; const R = C.permea(c.d); return c.d.tabs.cst.length >= 3 && R.disp <= 5; },
          state: (c) => { if (c.v.mode === 2) return `Lectures : ${c.d.tabs.var.length} (6 au moins).`; const R = C.permea(c.d); return `Mesures : ${c.d.tabs.cst.length}.${isN(R.disp) ? ` Écart entre les trois dernières valeurs de k : ${f(R.disp, 1)} % (à ramener sous 5 %).` : ''}`; },
          scene: (c) => {
            if (c.v.mode === 2) { const L = c.d.tabs.var, r = L[L.length - 1], h1 = L.length ? L[0].h : c.T.h1; return perm(2, { sat: 1, hy: r ? 30 + (1 - r.h / h1) * 80 : 30, h: r ? r.h : h1, t: r ? r.t : undefined }); }
            const r = c.d.tabs.cst[c.d.tabs.cst.length - 1]; return perm(1, { sat: 1, h: c.v.hh || c.T.h, V: r && r.V, t: r && r.t, flow: 1 });
          },
        },
        {
          t: 'Mesurer la température de l\'eau',
          faire: 'Lis la température de l\'eau qui traverse l\'échantillon (au 0,1 °C, ASTM D5084).',
          pourquoi: 'La viscosité de l\'eau baisse quand la température monte : k mesuré à 28 °C est environ 20 % plus grand qu\'à 20 °C. On ramène k à 20 °C pour comparer les sols.',
          erreur: 'Oublier la température : au Sénégal, l\'eau du laboratoire est souvent à 25–30 °C.',
          acts: [{ id: 'temp', lab: 'Lire le thermomètre', max: 1, run: (c) => { c.d.scal.T = c.T.T; return { h: `T = ${f(c.T.T, 1)} °C.`, c: 'ok' }; } }],
          scene: (c) => perm(c.v.mode, { sat: 1, therm: 1, Tc: c.n('temp') ? c.T.T : 0 }),
        },
      ],
      inputs: (R, d) => {
        const L = [];
        if (R.err) return L;
        if (R.mode === 1) {
          const r = R.ex;
          L.push({ k: 'Q', lab: 'Débit Q (dernière mesure)', u: 'cm³/s', tol: { rel: 0.01 }, val: r.Q, ref: 'Cours, chapitre 3 (formulaire ch. 3, F7)', how: [`Q = \\dfrac{V}{t} = \\dfrac{${k(r.V, 1)}}{${k(r.t, 0)}} = ${kS(r.Q, 4)}\\ \\text{cm}^3/\\text{s}`] });
          L.push({ k: 'i', lab: 'Gradient i (dernière mesure)', u: '', tol: { abs: 0.005 }, val: r.i, ref: 'Cours, chapitre 3 (formulaire ch. 3, F3)', how: [`i = \\dfrac{h}{L} = \\dfrac{${k(r.h, 1)}}{${k(R.L, 1)}} = ${k(r.i, 3)}`] });
          L.push({ k: 'k', lab: 'k à la température de l\'essai (moyenne des trois dernières mesures)', u: 'm/s', tol: { rel: 0.02 }, val: R.k, ref: 'Cours, chapitre 3, § 2.3.1 (5) (formulaire ch. 3, F7)', how: [`S = \\dfrac{\\pi D^2}{4} = \\dfrac{\\pi\\times${k(R.D, 1)}^2}{4} = ${k(R.S, 2)}\\ \\text{cm}^2`, ...R.used.map((x, j) => `k_${j + 1} = \\dfrac{V\\,L}{S\\,h\\,t} = \\dfrac{${k(x.V, 1)}\\times${k(R.L, 1)}}{${k(R.S, 2)}\\times${k(x.h, 1)}\\times${k(x.t, 0)}} = ${kS(x.k)}\\ \\text{cm/s}`), `k = ${kS(R.kcm)}\\ \\text{cm/s} = ${kS(R.k)}\\ \\text{m/s}`] });
        } else {
          L.push({ k: 'k', lab: 'k à la température de l\'essai (première et dernière lectures)', u: 'm/s', tol: { rel: 0.02 }, val: R.k, ref: 'Cours, chapitre 3, § 2.3.1 (6) (formulaire ch. 3, F8)', how: [`S = \\dfrac{\\pi D^2}{4} = ${k(R.S, 2)}\\ \\text{cm}^2`, `k = 2{,}3\\,\\dfrac{s\\,L}{S\\,\\Delta t}\\,\\log_{10}\\dfrac{h_1}{h_2} = 2{,}3\\times\\dfrac{${k(R.a, 2)}\\times${k(R.L, 1)}}{${k(R.S, 2)}\\times${k(R.dt, 0)}}\\times\\log_{10}\\dfrac{${k(R.h1, 1)}}{${k(R.h2, 1)}}`, `k = ${kS(R.kcm)}\\ \\text{cm/s} = ${kS(R.k)}\\ \\text{m/s}`, '<p>Démonstration (cours) : pendant dt, le volume −s dh sorti du tube traverse l\'échantillon : −s dh = k S (h/L) dt. On sépare les variables, dh/h = −(k S/(s L)) dt, et on intègre de (t<sub>1</sub>, h<sub>1</sub>) à (t<sub>2</sub>, h<sub>2</sub>) : ln(h<sub>1</sub>/h<sub>2</sub>) = k S Δt/(s L) ; ln = 2,3 log<sub>10</sub>.</p>'] });
        }
        L.push({ k: 'eta', lab: 'Rapport η<sub>T</sub>/η<sub>20</sub>', u: '', tol: { abs: 0.005 }, val: R.ratio, na: 'Température hors de la table (18 à 30 °C) ou manquante.', ref: 'Table de viscosité du manuel de l\'UTA ; interpolation linéaire', how: [`<p>Table : ${C.VISC.map((v) => `${v[0]} °C : ${f(v[1], 5)}`).join(' ; ')} poise.</p>`, `\\dfrac{\\eta_{${k(R.T, 1)}}}{\\eta_{20}} = \\dfrac{${k(R.ratio * 0.01005, 5)}}{0{,}01005} = ${k(R.ratio, 4)}`] });
        L.push({ k: 'k20', lab: 'k<sub>20</sub> (ramené à 20 °C)', u: 'm/s', tol: { rel: 0.02 }, val: R.k20, na: 'Température manquante.', ref: 'ASTM D2434 § 8.2 ; manuel de l\'UTA (le cours dit seulement que k dépend de la température)', how: [`k_{20} = k_T\\,\\dfrac{\\eta_T}{\\eta_{20}} = ${kS(R.k)}\\times${k(R.ratio, 4)} = ${kS(R.k20)}\\ \\text{m/s}`] });
        L.push({ k: 'cl', lab: 'Ligne du tableau du cours', type: 'choice', opts: KCL, val: KCL[R.cl], ref: 'Cours, chapitre 3, tableau des ordres de grandeur (5 lignes)', how: [`<p>k<sub>20</sub> = ${sciH(R.k20)} m/s → « ${C.KCL[R.cl][1]} », perméabilité ${C.KCL[R.cl][2]}.</p>`] });
        return L;
      },
      interp: (R) => {
        if (R.err || !R.rows) return empty;
        let h;
        if (R.mode === 1) {
          const pts = R.rows.map((r) => [r.i, r.Q / R.S]), im = Math.max(...pts.map((p) => p[0])) * 1.3;
          h = '<h2>Vitesse de Darcy en fonction du gradient</h2>' + figBox({ type: 'courbe', titre: 'v = Q/S en fonction de i', x: { titre: 'Gradient i', min: 0, max: im }, y: { titre: 'v (cm/s)', min: 0, max: Math.max(...pts.map((p) => p[1])) * 1.3 }, series: [{ nom: 'Mesures', points: pts, trait: false }, { nom: 'Darcy : v = k i', points: [[0, 0], [im, R.kcm * im]], marques: false }] });
        } else {
          const pts = R.rows.map((r) => [r.t, r.h]), tm = R.rows[R.rows.length - 1].t;
          h = '<h2>Baisse de la charge dans le tube</h2>' + figBox({ type: 'courbe', titre: 'h(t), échelle log : une droite si k est constant', x: { titre: 't (s)', min: 0, max: tm * 1.05 }, y: { titre: 'h (cm)', log: true, min: Math.pow(10, Math.floor(Math.log10(R.h2))), max: Math.pow(10, Math.ceil(Math.log10(R.h1 * 1.01))) }, series: [{ nom: 'Lectures', points: pts, trait: false }, { nom: 'Loi exponentielle', points: Array.from({ length: 11 }, (_, j) => { const t = (tm * j) / 10; return [t, R.h1 * Math.exp((-R.kcm * R.S * t) / (R.a * R.L))]; }), lisse: true, marques: false }] });
        }
        h += kv([['k (T)', sciH(R.k), 'm/s'], ['T', f(R.T, 1), '°C'], ['k<sub>20</sub>', sciH(R.k20), 'm/s'], ['i max', f(R.imax, 2)]]);
        return h + obs([`k<sub>20</sub> = ${sciH(R.k20)} m/s : ligne « ${C.KCL[R.cl][1]} » du tableau du cours, perméabilité <b>${C.KCL[R.cl][2]}</b>.`, R.cl <= 1 ? 'Matériau drainant : filtres, drains, couches de forme ; une fouille dans ce sol sous la nappe demande un épuisement important.' : R.cl >= 3 ? 'Matériau peu perméable : il peut servir de noyau ou de couche d\'étanchéité ; sous charge, il se consolidera lentement.' : 'Perméabilité intermédiaire : l\'eau circule, mais lentement ; attention au gradient de sortie sous les ouvrages.', 'Un ordre de grandeur juste vaut mieux que trois chiffres significatifs : k varie de 11 puissances de 10 d\'un sol à l\'autre (cours).']);
      },
      checks: (R) => {
        if (R.err || !R.rows) return [ck('ko', 'Mesures', R.err || 'Aucune mesure.')];
        const L = [];
        L.push(R.modeOk ? ck('ok', 'Appareil adapté au sol', `k = ${sciH(R.kcm)} cm/s, ${R.mode === 1 ? 'au-dessus' : 'au-dessous'} de 10<sup>−3</sup> cm/s : ${R.mode === 1 ? 'charge constante' : 'charge variable'}, comme le prévoit le cours.`) : ck('warn', 'Appareil adapté au sol', `k = ${sciH(R.kcm)} cm/s : le cours prévoit plutôt la ${R.mode === 1 ? 'charge variable' : 'charge constante'} (seuil 10<sup>−3</sup> cm/s) ; la mesure est peu précise.`));
        if (R.mode === 1) {
          L.push(R.rows.length < 3 ? ck('ko', 'Régime permanent atteint', 'Moins de trois mesures : impossible de vérifier que le débit est stabilisé.') : R.disp <= 5 ? ck('ok', 'Régime permanent atteint', `Les trois dernières valeurs de k s'écartent de ${f(R.disp, 1)} % (repère de l'appli ≤ 5 %) : débit stabilisé.${R.rows.length > 3 ? ` Les ${R.rows.length - 3} première(s) mesure(s), prises en régime transitoire, sont écartées.` : ''}`) : ck('ko', 'Régime permanent atteint', `Écart de ${f(R.disp, 1)} % entre les trois dernières valeurs : le débit varie encore (air, réarrangement) ; continue les mesures.`));
          L.push(R.imax <= 0.5 ? ck('ok', 'Gradient modéré', `i max = ${f(R.imax, 2)} : dans la plage 0,2 à 0,5 de l'ASTM D2434, l'écoulement reste laminaire.`) : ck('warn', 'Gradient modéré', `i max = ${f(R.imax, 2)} &gt; 0,5 (ASTM D2434 : 0,2 à 0,5) : vérifie la linéarité v–i, sinon k est faussé par la turbulence ou l'érosion.`));
          L.push(R.heads.length < 2 ? ck('na', 'Régime laminaire (v proportionnel à i)', 'Une seule charge essayée : refais une série à une autre charge pour vérifier que k ne change pas.') : R.lin <= 5 ? ck('ok', 'Régime laminaire (v proportionnel à i)', `k identique à ${f(R.lin, 1)} % près pour ${R.heads.length} charges : v ∝ i, la loi de Darcy s'applique.`) : ck('warn', 'Régime laminaire (v proportionnel à i)', `k varie de ${f(R.lin, 1)} % d'une charge à l'autre : écoulement non laminaire ou régime non établi après le changement de charge.`));
        } else {
          L.push(R.nInt < 4 ? ck('warn', 'Régime et répétabilité', 'Moins de quatre intervalles de lecture : fais au moins six lectures.') : R.dev <= 25 ? ck('ok', 'Régime et répétabilité', `Les quatre derniers intervalles donnent des k à ${f(R.dev, 1)} % de leur moyenne (ASTM D5084 : ± 25 %).${Math.abs(R.int[0] / R.mInt - 1) > 0.05 ? ` Le premier intervalle donne ${f((R.int[0] / R.mInt - 1) * 100, 0)} % : saturation encore incomplète au départ.` : ''}`) : ck('ko', 'Régime et répétabilité', `Écart de ${f(R.dev, 1)} % entre intervalles : k n'est pas constant (air, fuite au joint, gonflement).`));
          L.push(R.imax <= R.iRec ? ck('ok', 'Gradient raisonnable', `i initial = ${f(R.imax, 1)} ≤ ${R.iRec}, gradient maximal recommandé pour ce k par l'ASTM D5084.`) : ck('warn', 'Gradient raisonnable', `i initial = ${f(R.imax, 1)} &gt; ${R.iRec} (ASTM D5084 pour ce k) : risque de consolidation ou d'érosion de l'échantillon ; baisse h<sub>1</sub>.`));
        }
        const exp = R.nat - 1;
        if (R.nat >= 1 && R.nat <= 5) L.push(R.cl === exp ? ck('ok', 'Cohérence avec le tableau du cours', `k<sub>20</sub> tombe dans la ligne ${R.nat} attendue pour ce sol (« ${C.KCL[exp][1]} »).`) : Math.abs(R.cl - exp) === 1 ? ck('warn', 'Cohérence avec le tableau du cours', `k<sub>20</sub> tombe dans la ligne ${R.cl + 1} au lieu de ${R.nat} : à la limite des ordres de grandeur, acceptable si le sol est en bordure de classe.`) : ck('ko', 'Cohérence avec le tableau du cours', `k<sub>20</sub> tombe dans la ligne ${R.cl + 1} au lieu de ${R.nat} : écart de plusieurs puissances de 10, erreur probable (unités cm/m, section, air).`));
        L.push(isN(R.ratio) ? ck('ok', 'Correction de température', `T = ${f(R.T, 1)} °C : k ramené à 20 °C par η<sub>T</sub>/η<sub>20</sub> = ${f(R.ratio, 3)}.`) : ck('na', 'Correction de température', 'Température absente ou hors de la table 18 à 30 °C.'));
        return L;
      },
      comprendre: {
        points: ['k est la vitesse de Darcy pour un gradient de 1 ; ce n\'est pas la vitesse de l\'eau.', 'Charge constante pour les sols perméables, charge variable pour les sols peu perméables (seuil 10<sup>−3</sup> cm/s, cours).', 'L\'échantillon doit être saturé : l\'air diminue k et le rend instable.', 'On ne mesure qu\'en régime permanent ; les premières mesures sont écartées.', 'Le gradient doit rester modéré pour que l\'écoulement soit laminaire et l\'échantillon intact.', 'k dépend de la température par la viscosité : on le ramène à 20 °C.', 'k au laboratoire porte sur quelques centimètres ; en place, les couches et fissures peuvent changer k d\'un facteur 10 ou plus : d\'où l\'essai de pompage.'],
        erreurs: [['Air dans l\'échantillon', 'k sous-estimé, mesures qui dérivent.'], ['Fuite le long de la paroi', 'k surestimé (écoulement préférentiel).'], ['Confusion cm/s et m/s', 'Erreur d\'un facteur 100.'], ['log<sub>10</sub> sans le facteur 2,3', 'k charge variable 2,3 fois trop faible.'], ['Pas de correction de température à 28 °C', 'k<sub>20</sub> surestimé d\'environ 20 %.']],
        oral: [['Pourquoi le petit tube rend-il la charge variable adaptée aux argiles ?', 'Le niveau baisse de s/S fois plus vite que ne le ferait un tube de la section de l\'échantillon : une très faible infiltration devient une baisse de niveau mesurable.'], ['Comment vérifier le régime laminaire ?', 'En changeant la charge : si l\'écoulement est laminaire, v reste proportionnel à i et k ne change pas (ASTM D2434).'], ['Pourquoi saturer par le bas ?', 'L\'eau monte et pousse l\'air devant elle vers le haut ; par le haut, elle piège des bulles.']],
        quiz: [
          { q: 'S = 81 cm², h = 105 cm, L = 11,7 cm, 200 cm³ en 500 s. k vaut…', c: ['5,5 × 10<sup>−4</sup> cm/s', '5,5 × 10<sup>−4</sup> m/s', '2,4 × 10<sup>−2</sup> cm/s', '4,7 × 10<sup>−3</sup> cm/s'], b: 0, x: 'k = 0,4 × 11,7/(81 × 105) = 5,5 × 10<sup>−4</sup> cm/s = 5,5 × 10<sup>−6</sup> m/s (exemple du cours).' },
          { q: 'Sol limoneux, k attendu ≈ 10<sup>−7</sup> m/s. Quel essai ?', c: ['Charge constante', 'Charge variable', 'Essai de pompage seulement'], b: 1, x: '10<sup>−7</sup> m/s = 10<sup>−5</sup> cm/s &lt; 10<sup>−3</sup> cm/s : charge variable.' },
          { q: 'L\'eau est à 28 °C. k<sub>20</sub> est…', c: ['plus grand que k mesuré', 'plus petit que k mesuré', 'égal'], b: 1, x: 'L\'eau chaude est moins visqueuse : k mesuré est trop fort ; k<sub>20</sub> = k × η<sub>28</sub>/η<sub>20</sub> ≈ 0,83 k.' },
          { q: 'Les trois premières mesures à charge constante donnent k croissant. Pourquoi ?', c: ['Le sol se colmate', 'L\'air résiduel se dissout : régime pas encore établi', 'La température baisse', 'Erreur de formule'], b: 1, x: 'Tant que des bulles bouchent des pores, k mesuré est plus faible ; on attend la stabilisation.' },
          { q: 'k = 3 × 10<sup>−8</sup> m/s. Ligne du tableau du cours ?', c: ['sable très fin, sable limoneux, loess', 'limon compact, argile silteuse', 'argile franche'], b: 1, x: 'Entre 10<sup>−9</sup> et 10<sup>−7</sup> m/s : limon compact, argile silteuse, perméabilité très faible.' },
        ],
      },
      sources: [S.c3, S.utaPerm, S.d2434, S.d5084, USU('Stabilisation à charge constante : trois dernières valeurs de k à 5 % près ; linéarité v–i à 5 % ; interpolation linéaire de la viscosité ; dimensions d\'échantillon simulées. La norme française de référence (NF EN ISO 17892-11) est payante et n\'a pas été lue : sa référence est donnée pour information.')],
    });

    // ================================================================ 5. ESSAI DE POMPAGE (DUPUIT)
    function coupe(T, o = {}) {
      const x0 = 40, x1 = 340, yb = 196, yH = 78, Rm = Math.max(1.3 * T.r2, Math.min(T.R || 3 * T.r2, 3 * T.r2));
      const ks = 70 / (T.s0 ? T.s0 * (1 + (T.perte || 0)) : 3); // rabattements exagérés
      const X1 = (r) => x0 + ((x1 - x0) * r) / Rm, Y = (h) => yH + (T.H - h) * ks;
      let g = `<path d="M10 50h340" stroke-width="1.6"/>${X.t(346, 64, 'terrain naturel', { a: 'end', s: 10.5 })}<path d="M10 ${yb}h340" stroke-width="2"/>${Array.from({ length: 17 }, (_, i) => `<path d="M${14 + i * 20} ${yb + 2}l-8 10" stroke-width=".8"/>`).join('')}${X.t(346, yb + 24, 'substratum imperméable', { a: 'end', s: 10.5 })}${X.t(14, yb + 24, 'rabattements exagérés', { s: 9.5 })}<path d="M350 ${yH}V${yb}M346 ${yH}h8M346 ${yb}h8" stroke-width=".8"/>${X.t(345, (yH + yb) / 2, 'H', { a: 'end', s: 11, b: 1 })}`;
      const s = o.s || [0, 0, 0];
      const hAt = (r) => { if (!o.s || !(s[1] > s[2])) return T.H; const a = (T.H - s[1]) ** 2, b = (T.H - s[2]) ** 2; return Math.min(T.H, Math.sqrt(Math.max(0.01, a + ((b - a) * Math.log(r / T.r1)) / Math.log(T.r2 / T.r1)))); };
      let path = '';
      for (let j = 0; j <= 40; j++) { const r = j === 0 ? T.r0 : T.r0 + ((Rm - T.r0) * j) / 40, h = j === 0 && o.s ? T.H - s[0] : hAt(r); path += `${j ? 'L' : 'M'}${X1(r).toFixed(1)} ${Y(h).toFixed(1)}`; }
      g += `<path d="${path}L${x1} ${yb}L${x0} ${yb}Z" ${X.wf} stroke="none"/><path d="${path}" ${X.ws} stroke-width="1.8"/><path d="M${x0} ${yH}h${x1 - x0}" ${X.ws} stroke-width=".8" stroke-dasharray="4 3"/>`;
      g += `<rect x="${x0 - 6}" y="40" width="12" height="${yb - 40}" stroke-width="1.5"/>${X.t(x0 + 10, 14, o.Q ? `puits : Q = ${f(o.Q, 2)} L/s` : 'puits de pompage', { s: 10.5, b: 1 })}`;
      if (o.Q) g += `<g class="es-a-drop">${X.arrow(x0, 50, x0, 14, { w: 1 })}</g>`;
      for (const [r, n, si] of [[T.r1, 'P1', s[1]], [T.r2, 'P2', s[2]]]) { const x = X1(r); g += `<path d="M${x - 3} 44V${yb}M${x + 3} 44V${yb}" stroke-width="1"/>${X.t(x, 40, n, { a: 'middle', s: 10.5, b: 1 })}${X.t(x + 6, yb - 20, `r = ${f(r, 1)} m`, { s: 9.5 })}${o.s && si > 0 ? X.t(x + 6, Y(T.H - si) + 14, `s = ${f(si, 3)} m`, { s: 9.5 }) : ''}`; }
      if (o.t !== undefined) g += X.t(346, 14, `t = ${o.t} min`, { a: 'end', s: 11, b: 1 });
      return X.svg(g, { lab: 'Coupe de l\'essai de pompage', h: 228 });
    }
    ESSAIS.push({
      k: 'pompage-dupuit', t: 'Essai de pompage en nappe libre (Dupuit)', ch: [3], norme: 'NF P 94-130', famille: 'Eau dans les sols (in situ)',
      d: 'Pompage à débit constant dans un puits, suivi des rabattements dans deux piézomètres jusqu\'à stabilisation, perméabilité en place par la formule de Dupuit et contrôle du rayon d\'action.',
      ico: '<path d="M4 14h72M4 56h72" stroke-width="1.6"/><path d="M12 22v34M18 22v34" stroke-width="1.3"/><path d="M15 42Q30 26 76 24" stroke="#2a83ab" stroke-width="1.8"/><path d="M48 18v38M66 18v38" stroke-width=".9"/>',
      solTxt: (T) => `nappe libre de ${f(T.H, 1)} m sur substratum`,
      prep: {
        but: '<p>Mesurer la <b>perméabilité moyenne en place</b> d\'une nappe libre, à l\'échelle de l\'ouvrage (plusieurs mètres de terrain, avec ses couches et ses hétérogénéités), et non sur un petit échantillon. k sert à prévoir le débit d\'un rabattement de nappe pour une fouille (aiguilles filtrantes, puits) et le rayon d\'influence sur les ouvrages voisins (cours, § 3.9 et 3.10).</p>',
        principe: '<p>On pompe dans un forage à <b>débit constant q</b> jusqu\'au <b>régime permanent</b>. L\'eau converge vers le puits à travers des cylindres de rayon r et de hauteur h : q = 2π r h k dh/dr (Darcy). En séparant les variables et en intégrant entre deux piézomètres (r<sub>1</sub>, h<sub>1</sub>) et (r<sub>2</sub>, h<sub>2</sub>), hauteurs comptées depuis le substratum : <b>k = (q/π) ln(r<sub>2</sub>/r<sub>1</sub>)/(h<sub>2</sub>² − h<sub>1</sub>²)</b> (formule de Dupuit, cours). Le rayon d\'action R, où le rabattement s\'annule, s\'estime par la formule de Sichard R = 3 000 (H − h<sub>0</sub>) √k.</p>',
        grandeurs: [['q (Q)', 'débit pompé, constant', 'L/s → m³/s', 1], ['H', 'hauteur de la nappe au repos au-dessus du substratum', 'm', 1], ['r<sub>0</sub>, r<sub>1</sub>, r<sub>2</sub>', 'rayon du puits ; distances des piézomètres P1, P2 à l\'axe', 'm', 1], ['s<sub>0</sub>, s<sub>1</sub>, s<sub>2</sub>', 'rabattements dans le puits et les piézomètres', 'm', 1], ['h<sub>i</sub> = H − s<sub>i</sub>', 'hauteur d\'eau au-dessus du substratum', 'm'], ['k', 'perméabilité moyenne en place', 'm/s'], ['R', 'rayon d\'action', 'm']],
        schema: () => coupe({ H: 12, r0: 0.15, r1: 6, r2: 20, R: 70, s0: 2 }, { s: [2.4, 0.9, 0.45] }),
        materiel: ['forage de pompage crépiné sur toute la hauteur de la nappe, jusqu\'au substratum ;', 'pompe immergée, vanne de réglage, compteur ou bac jaugé pour le débit, conduite de rejet loin de l\'essai ;', 'deux piézomètres (ou plus) alignés à des distances différentes, crépinés dans la nappe ;', 'sonde piézométrique (ou capteurs de pression), chronomètre, décamètre ;', 'coupe géologique du forage (épaisseur de la nappe H, substratum).'],
        echantillon: '<p>Pas d\'échantillon : on teste le terrain en place. Avant de pomper, on mesure le niveau statique dans le puits et les piézomètres (il doit être le même : nappe au repos) et la profondeur du substratum. Les piézomètres sont placés en général à 10 à 100 m de l\'ouvrage, plus près en nappe libre (OIEau), toujours à l\'intérieur du rayon d\'action.</p>',
      },
      sheet: {
        scal: [{ k: 'H', lab: 'Nappe au repos H (au-dessus du substratum)', u: 'm', dec: 2 }, { k: 'r0', lab: 'Rayon du puits r<sub>0</sub>', u: 'm', dec: 2 }, { k: 'r1', lab: 'Distance de P1 r<sub>1</sub>', u: 'm', dec: 1 }, { k: 'r2', lab: 'Distance de P2 r<sub>2</sub>', u: 'm', dec: 1 }],
        tabs: [{ id: 'rab', t: 'Suivi du pompage', rowHead: 'n°', dyn: true, newRow: () => ({ t: '', Q: '', s0: '', s1: '', s2: '' }), cols: [{ k: 't', lab: 'Temps', u: 'min', dec: 0 }, { k: 'Q', lab: 'Débit Q', u: 'L/s', dec: 2 }, { k: 's0', lab: 's<sub>0</sub> puits', u: 'm', dec: 2 }, { k: 's1', lab: 's<sub>1</sub> (P1)', u: 'm', dec: 3 }, { k: 's2', lab: 's<sub>2</sub> (P2)', u: 'm', dec: 3 }] }],
      },
      blank: () => ({ scal: { H: '', r0: '', r1: '', r2: '' }, tabs: { rab: [] } }),
      mesInit: (d) => { if (!d.tabs.rab.length) d.tabs.rab = [60, 120, 180].map((t) => ({ t, Q: '', s0: '', s1: '', s2: '' })); return d; },
      gen: (R) => C.genDupuit(R),
      calc: (d) => C.dupuit(d),
      steps: [
        {
          t: 'Installer et mesurer le niveau statique',
          faire: 'Vérifie que le puits atteint le substratum et que les piézomètres sont crépinés dans la nappe. Mesure au décamètre r<sub>0</sub>, r<sub>1</sub>, r<sub>2</sub> (depuis l\'axe du puits) et, à la sonde, le niveau statique dans les trois ouvrages ; déduis H de la profondeur du substratum.',
          pourquoi: 'La formule de Dupuit compte les hauteurs depuis le substratum et suppose une nappe au repos au départ : un niveau statique différent d\'un ouvrage à l\'autre signale un écoulement naturel ou un piézomètre mal raccordé.',
          erreur: 'Mesurer les distances au bord du puits plutôt qu\'à son axe, ou prendre les hauteurs depuis le terrain naturel au lieu du substratum.',
          acts: [{ id: 'inst', lab: 'Mesurer distances et niveau statique', max: 1, run: (c) => { const T = c.T; Object.assign(c.d.scal, { H: T.H, r0: T.r0, r1: T.r1, r2: T.r2 }); return { h: `H = ${f(T.H, 2)} m ; r<sub>0</sub> = ${f(T.r0, 2)} m ; P1 à ${f(T.r1, 1)} m, P2 à ${f(T.r2, 1)} m. Même niveau statique dans les trois ouvrages : nappe au repos.`, anim: 1 }; } }],
          scene: (c) => coupe(c.T, {}),
        },
        {
          t: 'Démarrer le pompage à débit constant',
          faire: 'Démarre la pompe et règle la vanne sur le débit choisi ; contrôle-le au compteur ou au bac jaugé (volume / temps) et rejette l\'eau loin de la zone d\'essai.',
          pourquoi: 'La formule suppose un débit constant ; une eau rejetée trop près se réinfiltrerait et fausserait les rabattements.',
          erreur: 'Laisser le débit dériver (pompe qui s\'use, colmatage de la crépine) sans le noter.',
          acts: [{ id: 'pomp', lab: 'Démarrer la pompe', max: 1, run: (c) => ({ h: `Pompe en marche : débit réglé à ${f(c.T.Q * 1000, 2)} L/s.`, anim: 1 }) }],
          scene: (c) => coupe(c.T, { Q: c.n('pomp') ? c.T.Q * 1000 : 0 }),
        },
        {
          t: 'Suivre les rabattements jusqu\'à stabilisation',
          faire: 'Lis le débit et les rabattements dans le puits, P1 et P2, à pas de temps serrés au début (1, 2, 5, 10, 15 min…) puis espacés (toutes les 30 à 60 min). Continue jusqu\'à ce que les rabattements ne bougent plus : ici, moins de <b>1 cm en une heure</b> dans chaque ouvrage.',
          pourquoi: 'Dupuit vaut en régime permanent seulement ; tant que les rabattements augmentent, la nappe se vide encore autour du puits et k calculé serait faux.',
          erreur: 'Arrêter dès que le rabattement semble ralentir, ou ne lire que le puits (ses pertes de charge le rendent trompeur).',
          acts: [{ id: 'lire', lab: 'Lire débit et rabattements', count: false, en: (c) => c.d.tabs.rab.length < C.TLEC.length, run: (c) => { const t = C.TLEC[c.d.tabs.rab.length], r = C.lecDupuit(c.T, t, c.R); c.d.tabs.rab.push(r); const R = C.dupuit(c.d); return { h: `t = ${t} min : Q = ${f(r.Q, 2)} L/s ; s<sub>0</sub> = ${f(r.s0, 2)} m, s<sub>1</sub> = ${f(r.s1, 3)} m, s<sub>2</sub> = ${f(r.s2, 3)} m.${R.stable ? ' Variation inférieure à 1 cm en une heure : <b>régime permanent atteint</b>.' : ''}`, c: R.stable ? 'ok' : '', anim: 1 }; } }],
          done: (c) => C.dupuit(c.d).stable,
          state: (c) => { const R = C.dupuit(c.d); return `Lectures : ${c.d.tabs.rab.length}.${isN(R.ds) ? ` Variation sur la dernière heure : ${f(R.ds * 100, 1)} cm (objectif ≤ 1 cm).` : ''}`; },
          scene: (c) => { const L = c.d.tabs.rab, r = L[L.length - 1]; return coupe(c.T, { Q: c.T.Q * 1000, s: r ? [r.s0, r.s1, r.s2] : [0, 0, 0], t: r ? r.t : 0 }); },
        },
        {
          t: 'Arrêter le pompage et contrôler la remontée',
          faire: 'Arrête la pompe et suis la remontée des niveaux avec les mêmes pas de temps qu\'à la descente (OIEau), jusqu\'au retour près du niveau statique.',
          pourquoi: 'La remontée donne un second jeu de mesures, sans l\'incertitude du débit, et vérifie que la nappe revient à son état initial.',
          erreur: 'Laisser l\'eau de la conduite refluer dans le puits (clapet anti-retour absent).',
          acts: [{ id: 'stop', lab: 'Arrêter la pompe', max: 1, run: () => ({ h: 'Pompe arrêtée : les niveaux remontent vers le niveau statique (mesures de contrôle non exploitées ici).', c: 'ok', anim: 1 }) }],
          scene: (c) => { const L = c.d.tabs.rab, r = L[L.length - 1]; return coupe(c.T, c.n('stop') || !r ? {} : { Q: c.T.Q * 1000, s: [r.s0, r.s1, r.s2] }); },
        },
      ],
      inputs: (R) => {
        if (R.err && !isN(R.h1)) return [];
        const L = [], l = R.last || {};
        L.push({ k: 'Q', lab: 'Débit moyen q', u: 'm³/s', tol: { rel: 0.01 }, val: R.Q, ref: 'Moyenne des débits lus', how: [`q = \\dfrac{1}{n}\\sum Q_i = ${kS(R.Q * 1000, 3)}\\ \\text{L/s} = ${kS(R.Q, 4)}\\ \\text{m}^3/\\text{s}`] });
        L.push({ k: 'h1', lab: 'h<sub>1</sub> (P1, fin d\'essai)', u: 'm', tol: { abs: 0.005 }, val: R.h1, ref: 'Hauteurs comptées depuis le substratum (cours, F8b)', how: [`h_1 = H - s_1 = ${k(R.H, 2)} - ${k(l.s1, 3)} = ${k(R.h1, 3)}\\ \\text{m}`] });
        L.push({ k: 'h2', lab: 'h<sub>2</sub> (P2, fin d\'essai)', u: 'm', tol: { abs: 0.005 }, val: R.h2, ref: 'Cours, F8b', how: [`h_2 = H - s_2 = ${k(R.H, 2)} - ${k(l.s2, 3)} = ${k(R.h2, 3)}\\ \\text{m}`] });
        L.push({ k: 'k', lab: 'Perméabilité en place k', u: 'm/s', tol: { rel: 0.02 }, val: R.k, ref: 'Cours, chapitre 3, formule de Dupuit (formulaire ch. 3, F8b)', how: [`k = \\dfrac{q}{\\pi}\\,\\dfrac{\\ln(r_2/r_1)}{h_2^2 - h_1^2} = \\dfrac{${kS(R.Q, 4)}}{\\pi}\\times\\dfrac{\\ln(${k(R.r2, 1)}/${k(R.r1, 1)})}{${k(R.h2, 3)}^2 - ${k(R.h1, 3)}^2}`, `k = \\dfrac{${kS(R.Q, 4)}\\times${k(Math.log(R.r2 / R.r1), 4)}}{\\pi\\times${k(R.h2 * R.h2 - R.h1 * R.h1, 4)}} = ${kS(R.k)}\\ \\text{m/s}`, '<p>Démonstration (cours) : à la distance r, q = 2π r h k dh/dr ; séparation des variables, q dr/r = 2π k h dh ; intégration de r<sub>1</sub> à r<sub>2</sub> : q ln(r<sub>2</sub>/r<sub>1</sub>) = π k (h<sub>2</sub>² − h<sub>1</sub>²).</p>'] });
        L.push({ k: 'Rp', lab: 'Rayon d\'action tiré des piézomètres', u: 'm', tol: { rel: 0.03 }, val: R.Rp, ref: 'Méridienne de Dupuit prolongée jusqu\'à h = H (corrigé td3-v3-ex9)', how: [`\\ln\\dfrac{R}{r_2} = \\dfrac{H^2 - h_2^2}{h_2^2 - h_1^2}\\,\\ln\\dfrac{r_2}{r_1} = \\dfrac{${k(R.H * R.H - R.h2 * R.h2, 4)}}{${k(R.h2 * R.h2 - R.h1 * R.h1, 4)}}\\times${k(Math.log(R.r2 / R.r1), 4)}`, `R = ${k(R.r2, 1)}\\times e^{${k(Math.log(R.Rp / R.r2), 4)}} = ${k(R.Rp, 1)}\\ \\text{m}`] });
        L.push({ k: 'Rs', lab: 'Rayon d\'action de Sichard', u: 'm', tol: { rel: 0.03 }, val: R.Rs, ref: 'Cours, formule de Sichard (formulaire ch. 3, F8c)', how: [`R = 3000\\,(H - h_0)\\sqrt{k} = 3000\\times${k(l.s0, 2)}\\times\\sqrt{${kS(R.k)}} = ${k(R.Rs, 1)}\\ \\text{m}`] });
        L.push({ k: 'cl', lab: 'Ligne du tableau du cours', type: 'choice', opts: KCL, val: KCL[C.kClasse(R.k)], ref: 'Cours, chapitre 3, tableau des ordres de grandeur', how: [`<p>k = ${sciH(R.k)} m/s → « ${C.KCL[C.kClasse(R.k)][1]} ».</p>`] });
        return L;
      },
      interp: (R) => {
        if (!R.rows || !R.rows.length) return empty;
        const L = R.rows, tm = L[L.length - 1].t;
        let h = '<h2>Rabattements en fonction du temps</h2>' + figBox({ type: 'courbe', titre: 'Stabilisation des rabattements', x: { titre: 't (min), échelle log', log: true, min: 1, max: Math.pow(10, Math.ceil(Math.log10(tm * 1.01))) }, y: { titre: 's (m)', min: 0, max: Math.ceil(Math.max(...L.map((r) => r.s1)) * 1.25 * 10) / 10 }, series: [{ nom: 'P1', points: L.filter((r) => r.t > 0).map((r) => [r.t, r.s1]) }, { nom: 'P2', points: L.filter((r) => r.t > 0).map((r) => [r.t, r.s2]) }] });
        if (!isN(R.k) || R.err) return h;
        const Rm = Math.max(R.Rp, R.r2) * 1.1, H = R.H, q = R.Q, kk = R.k;
        const mer = Array.from({ length: 30 }, (_, j) => { const x = R.r0 * Math.pow(Rm / R.r0, j / 29); return [x, Math.sqrt(Math.max(0, R.h1 * R.h1 + (q / (Math.PI * kk)) * Math.log(x / R.r1)))]; }).filter((p) => p[1] <= H + 0.01);
        h += '<h2>Méridienne de la nappe rabattue</h2>' + figBox({ type: 'courbe', titre: 'z(x) = √(h₁² + (q/πk) ln(x/r₁))', x: { titre: 'Distance à l\'axe du puits (m), échelle log', log: true, min: Math.pow(10, Math.floor(Math.log10(R.r0))), max: Math.pow(10, Math.ceil(Math.log10(Rm))) }, y: { titre: 'Hauteur au-dessus du substratum (m)', min: 0, max: Math.ceil(H + 1) }, series: [{ nom: 'Méridienne (Dupuit)', points: mer, lisse: true, marques: false }, { nom: 'Piézomètres', points: [[R.r1, R.h1], [R.r2, R.h2]], trait: false }, ...(isN(L[L.length - 1].s0) ? [{ nom: 'Puits (mesuré)', points: [[R.r0, R.h0]], trait: false }] : [])], horizontales: [{ y: H, txt: 'H' }], verticales: [{ x: R.Rp, txt: 'R' }] });
        h += kv([['k', sciH(R.k), 'm/s'], ['R (piézomètres)', f(R.Rp, 0), 'm'], ['R (Sichard)', f(R.Rs, 0), 'm'], ['q', f(R.Q * 1000, 2), 'L/s']]);
        return h + obs([`k = ${sciH(R.k)} m/s en place : ligne « ${C.KCL[C.kClasse(R.k)][1]} » du tableau du cours. C'est une moyenne sur toute l'épaisseur de la nappe et sur des dizaines de mètres.`, `Dans le puits, le niveau mesuré (s<sub>0</sub> = ${f(R.last.s0, 2)} m) est plus bas que ne le prévoit la méridienne : pertes de charge à la traversée de la crépine. C'est pourquoi on calcule k avec deux piézomètres et non avec le puits (k tiré du puits et de P1 : ${sciH(R.kw)} m/s, sous-estimé).`, 'Pour un rabattement de fouille, on inverse la formule : q = π k (H² − h<sub>0</sub>²)/ln(R/r<sub>0</sub>) donne le débit à pomper (cours).']);
      },
      checks: (R) => {
        if (!R.rows || !R.rows.length) return [ck('ko', 'Lectures', 'Aucune lecture.')];
        const L = [], l = R.last;
        L.push(R.stable ? ck('ok', 'Stabilisation des rabattements', `Variation de ${f(R.ds * 100, 1)} cm sur ${f(R.dt, 0)} min (repère de l'appli : ≤ 1 cm en une heure) : régime permanent, Dupuit s'applique.`) : ck('ko', 'Stabilisation des rabattements', isN(R.ds) ? `Les rabattements varient encore de ${f(R.ds * 100, 1)} cm en ${f(R.dt, 0)} min : régime transitoire, k serait surestimé. Continue le pompage.` : 'Pas assez de durée de lecture pour juger la stabilisation (il faut au moins une heure entre deux lectures comparées).'));
        L.push(!isN(R.Qdisp) ? ck('na', 'Débit constant', 'Un seul débit lu.') : R.Qdisp <= 5 ? ck('ok', 'Débit constant', `Débits lus à ${f(R.Qdisp, 1)} % près (repère de l'appli ≤ 5 %).`) : ck('warn', 'Débit constant', `Le débit a varié de ${f(R.Qdisp, 1)} % : la formule suppose un débit constant ; régler la vanne et reprendre.`));
        L.push(l.s1 > l.s2 && l.s2 > 0 && (!isN(l.s0) || l.s0 > l.s1) ? ck('ok', 'Cohérence des deux piézomètres', `s<sub>0</sub> &gt; s<sub>1</sub> &gt; s<sub>2</sub> &gt; 0 : le rabattement décroît en s'éloignant du puits, comme le veut le cône de rabattement.`) : ck('ko', 'Cohérence des deux piézomètres', 'Les rabattements ne décroissent pas avec la distance : piézomètre colmaté, mal raccordé ou distances inversées.'));
        if (isN(R.Rp) && isN(R.Rs)) { const q = R.Rp / R.Rs; L.push(q >= 0.5 && q <= 2 ? ck('ok', 'Rayon d\'action', `R tiré des piézomètres (${f(R.Rp, 0)} m) et R de Sichard (${f(R.Rs, 0)} m) concordent à un facteur 2 près (repère de l'appli) ; P2 (${f(R.r2, 1)} m) est bien à l'intérieur.`) : ck('warn', 'Rayon d\'action', `R tiré des piézomètres (${f(R.Rp, 0)} m) et R de Sichard (${f(R.Rs, 0)} m) diffèrent de plus d'un facteur 2 : limite d'alimentation, nappe non homogène ou régime non permanent. Sichard n'est qu'une estimation empirique.`)); }
        if (isN(l.s0)) L.push(l.s0 <= R.H / 3 ? ck('ok', 'Rabattement modéré dans le puits', `s<sub>0</sub> = ${f(l.s0, 2)} m ≤ H/3 = ${f(R.H / 3, 2)} m (OIEau, nappe libre) : hypothèses de Dupuit acceptables.`) : ck('warn', 'Rabattement modéré dans le puits', `s<sub>0</sub> = ${f(l.s0, 2)} m &gt; H/3 : écoulement vers le puits trop peu horizontal, Dupuit devient approximatif ; réduis le débit.`));
        if (isN(R.kw)) L.push(R.kw < R.k ? ck('ok', 'Pertes de charge du puits', `k tiré du puits et de P1 (${sciH(R.kw)} m/s) est plus faible que k des piézomètres : le niveau dans le puits est abaissé par les pertes à la crépine, d'où l'emploi des piézomètres.`) : ck('warn', 'Pertes de charge du puits', 'k tiré du puits n\'est pas plus faible que celui des piézomètres : inhabituel, vérifie r<sub>0</sub> et s<sub>0</sub>.'));
        return L;
      },
      comprendre: {
        points: ['Dupuit suppose une nappe libre sur substratum horizontal, un sol homogène, un écoulement radial horizontal et un régime permanent.', 'Les hauteurs h sont comptées depuis le substratum, pas depuis le terrain naturel.', 'On n\'exploite les mesures qu\'une fois les rabattements stabilisés.', 'Deux piézomètres suffisent pour k ; le puits seul est faussé par ses pertes de charge.', 'Le rayon d\'action R (rabattement nul) se lit en prolongeant la méridienne ; Sichard l\'estime.', 'k en place est une moyenne sur un grand volume : il peut différer beaucoup de k au perméamètre.'],
        erreurs: [['Hauteurs comptées depuis le terrain naturel', 'h² faux : k faux, parfois de signe absurde.'], ['Mesures prises avant stabilisation', 'h<sub>2</sub>² − h<sub>1</sub>² trop faible : k surestimé.'], ['Débit en L/s laissé tel quel', 'k 1 000 fois trop grand.'], ['Distances mesurées au bord du puits', 'Erreur sur ln(r<sub>2</sub>/r<sub>1</sub>), surtout pour un piézomètre proche.'], ['Utiliser le niveau du puits', 'k sous-estimé (pertes de charge à la crépine).']],
        oral: [['Pourquoi la nappe forme-t-elle un « entonnoir » ?', 'Le même débit traverse des cylindres de plus en plus petits en s\'approchant du puits : la vitesse, donc le gradient, augmente, et la surface libre s\'incurve.'], ['Que vaut le débit si k est connu ?', 'q = π k (h<sub>2</sub>² − h<sub>1</sub>²)/ln(r<sub>2</sub>/r<sub>1</sub>), ou avec le puits et le rayon d\'action q = π k (H² − h<sub>0</sub>²)/ln(R/r<sub>0</sub>) (cours).'], ['Pourquoi un essai en place plutôt qu\'au laboratoire ?', 'Il mesure la perméabilité de tout le terrain (couches, lentilles, fissures) à l\'échelle de l\'ouvrage, alors qu\'un échantillon de quelques centimètres peut ne pas être représentatif.']],
        quiz: [
          { q: 'Q = 3,8 L/s, h = 7 m dans le puits (r = 0,15 m), H = 15 m à R = 30 m. k vaut environ…', c: ['3,6 × 10<sup>−5</sup> m/s', '3,6 × 10<sup>−2</sup> m/s', '1,1 × 10<sup>−4</sup> m/s', '7,2 × 10<sup>−6</sup> m/s'], b: 0, x: 'k = 0,0038 × ln(200)/(π × (225 − 49)) = 3,6 × 10<sup>−5</sup> m/s (TD 3, ex. 9).' },
          { q: 'Les hauteurs de la formule de Dupuit sont comptées…', c: ['depuis le terrain naturel', 'depuis le substratum imperméable', 'depuis le niveau statique'], b: 1, x: 'h est l\'épaisseur d\'eau saturée au-dessus du substratum, celle qui transmet le débit.' },
          { q: 'On calcule k alors que les rabattements augmentent encore. k est…', c: ['surestimé', 'sous-estimé', 'exact'], b: 0, x: 'Les rabattements, donc h<sub>2</sub>² − h<sub>1</sub>², n\'ont pas atteint leur valeur finale : le dénominateur est trop petit.' },
          { q: 'Pourquoi préférer deux piézomètres au puits ?', c: ['Ils sont moins chers', 'Le niveau dans le puits est faussé par les pertes de charge à la crépine', 'Le puits n\'est pas dans la nappe'], b: 1, x: 'Le puits est plus bas que la méridienne théorique : il donnerait un k trop faible.' },
        ],
      },
      sources: [S.c3, S.oieau, USU('Critère de stabilisation (≤ 1 cm en une heure), débit constant à 5 % près, concordance des rayons d\'action à un facteur 2, pertes de charge du puits simulées (8 à 25 %) : choix pédagogiques signalés comme tels. La norme NF P 94-130 (essai de pompage) est citée pour référence ; son texte payant n\'a pas été lu.')],
    });
  })();

// ---- essais/e4.ui.js
  // ================================================================ Lot E4 : essais de cisaillement (chapitre 6)
  (function () {
    const C = E4C, X = ESX, k = X.k, f = X.f, T_ = X.t, N_ = C.num;
    const isN = (v) => typeof v === 'number' && isFinite(v);
    const box = (x, y, lab, val, w = 84) => `<rect x="${x}" y="${y}" width="${w}" height="20" rx="3" stroke-width="1.1"/>${T_(x + w / 2, y + 14, val, { a: 'middle', s: 11, b: 1 })}${lab ? T_(x + w / 2, y - 4, lab, { a: 'middle', s: 9.5 }) : ''}`;
    const ck = (s, t, why) => ({ s, t, why });
    const kv = (l, v, u) => bigVal(l, v, u, 'kv-b');
    const obs = (L) => `<div class="lab-obs"><div class="lab-obs-h">Conclusion</div>${L.map((x) => `<p>${x}</p>`).join('')}</div>`;
    const rowsOf = (d, id) => (d.tabs[id] = d.tabs[id] || []);
    const empty = (n, o) => Array.from({ length: n }, () => Object.assign({}, o));
    const COURS = (s) => ({ t: `Cours de mécanique des sols du Pr Makhaly Ba (UFR SI), chapitre 6 « Rupture » — ${s}`, note: 'Leçon et formulaire du chapitre 6 ; polycopié 2026-2027, chapitre 5 « Résistance au cisaillement des sols ».' });
    const S = {
      guelma: { t: 'Université 8 Mai 1945 Guelma — Polycopié de TP de mécanique des sols 2 (Lekouaghet), TP3 « Cisaillement à la boîte de Casagrande »', u: 'https://dspace.univ-guelma.dz/jspui/bitstream/123456789/15867/1/Polycopi%c3%a9%20MDS2%203A%20LMD%20Lekouaghet%20V2.pdf', note: 'Lu : boîte de 6 ou 10 cm ; 6 d<sub>max</sub> ≤ h &lt; l/2 (pulvérulents), 20 mm ≤ h &lt; l/2 (cohérents) ; plaques perforées si drainé ; 100-200-300 kPa ; 1,5 mm/min (pulvérulents, UU, CU) ; CD : V<sub>max</sub> = 125/t<sub>100</sub> µm/min avec V<sub>max</sub> &lt; 25 ; arrêt au palier ou à 5 mm ; A<sub>c</sub> = l(l − Δl).' },
      msila: { t: 'Université de M\'sila — Polycopié de TP de mécanique des sols, TP n° 3 « Cisaillement rectiligne à la boîte (NF P 94-071-1) »', u: 'https://depot.univ-msila.dz/bitstreams/cb965f33-11ba-467a-b058-c5ec69c63931/download', note: 'Lu : éprouvette de 6 cm, 100-200-400 kPa, 1 mm/min pour un essai rapide, arrêt au palier ou vers 10 % (au moins 5 mm), section corrigée A<sub>c</sub> = l(l − Δl), au moins trois éprouvettes.' },
      iso10: { t: 'ISO 17892-10:2018 (extrait iTeh) — Essais de laboratoire sur les sols, partie 10 : essais de cisaillement direct', u: 'https://cdn.standards.iteh.ai/samples/72015/3f592d53d88c44788bb7b1d957763bed/ISO-17892-10-2018.pdf', note: 'Lu : largeur ≥ 50 mm ; hauteur ≥ 20 mm et ≥ 6 fois le plus gros grain ; largeur/hauteur ≥ 2,5 ; au moins trois éprouvettes sous trois contraintes verticales.' },
      tex: { t: 'TxDOT, Tex-131-E — Consolidated Undrained Triaxial Compression Test for Undisturbed Soils', u: 'https://ftp.dot.state.tx.us/pub/txdot-info/cst/TMS/100-E_series/pdfs/soi131.pdf', note: 'Lu : D ≥ 33 mm, H/D de 2 à 3 ; B ≥ 0,95 par paliers de contre-pression ; vitesse = ε<sub>f</sub>/(10 t<sub>50</sub>) avec ε<sub>f</sub> = 4 % par défaut ; rupture au déviateur maximal ou à 15 % ; ε<sub>1</sub> ≈ ε<sub>v</sub>/3 après consolidation isotrope. Document américain, cité pour comparaison avec NF P 94-074.' },
      a2166: { t: 'ASTM D2166/D2166M-16 (extrait iTeh) — Unconfined Compressive Strength of Cohesive Soil', u: 'https://cdn.standards.iteh.ai/samples/94791/55c0a7ad962440cdb164b6ebac3f0033/ASTM-D2166-D2166M-16.pdf', note: 'Lu : D ≥ 30 mm, H/D de 2 à 2,5 ; 0,5 à 2 %/min, rupture en 15 min au plus ; arrêt à la chute de charge ou à 15 % ; A = A<sub>0</sub>/(1 − ε) ; s<sub>u</sub> = q<sub>u</sub>/2 ; sensibilité q<sub>u</sub> intact/remanié.' },
      afnor77: { t: 'AFNOR — fiche de la norme NF P94-077 (essai de compression uniaxiale)', u: 'https://www.boutique.afnor.org/en-gb/standard/nf-p94077/soil-investigation-and-testing-uniaxial-compressive-test/fa045583/11057', note: 'Lu : norme de 1997, annulée et remplacée par NF EN ISO 17892-7 (2018). Le texte de la norme n\'a pas pu être lu.' },
      a4648: { t: 'ASTM D4648/D4648M-16 (extrait iTeh) — Laboratory Miniature Vane Shear Test for Saturated Fine-Grained Clayey Soil', u: 'https://cdn.standards.iteh.ai/samples/93304/43962d7abaeb4ae48d12bbf879061078/ASTM-D4648-D4648M-16.pdf', note: 'Lu : moulinet de 12,7 à 25,4 mm, H = 2D ; 60 à 90 °/min (ressort) ou 20 à 30 °/min (capteur) ; rupture en 2 à 3 min ; remaniement par 5 à 10 tours rapides. Équivalent américain de NF P 94-072 (scissomètre de laboratoire), dont le texte n\'a pas pu être lu.' },
      a2573: { t: 'ASTM D2573/D2573M-15 (extrait iTeh) — Field Vane Shear Test in Saturated Fine-Grained Soils', u: 'https://cdn.standards.iteh.ai/samples/91835/cea469af8a0d4fa2aa487a324fbf840a/ASTM-D2573-D2573M-15.pdf', note: 'Lu : D de 35 à 100 mm, 1 ≤ H/D ≤ 2,5 ; accouplement à friction engagé après environ 15° ; essai adapté à s<sub>u</sub> &lt; 200 kPa ; sensibilité = s<sub>u</sub>/s<sub>ur</sub>, le remanié étant mesuré après 5 à 10 tours.' },
      iso22: { t: 'ISO 22476-9:2020 (extrait iTeh) — Essais en place, partie 9 : essai au scissomètre de chantier', u: 'https://cdn.standards.iteh.ai/samples/73643/47a93eb43b55451fa17a453f16002cc8/ISO-22476-9-2020.pdf', note: 'Lu : moulinet rectangulaire de rapport H/D = 2, pales à 90° ; sensibilité = c<sub>fv</sub>/c<sub>rv</sub>.' },
      ncl: { t: 'University of Newcastle (Australie) — Fundamentals of Foundation Engineering, § 1.9 « The Vane Shear test »', u: 'https://newcastle.pressbooks.pub/fundamentals-of-foundation-engineering/chapter/1-9-the-vane-shear-test/', note: 'Lu : moulinet standard H = 2D ; 6 °/min ; 8 à 10 tours rapides pour le remanié ; frottement des tiges retranché du couple ; correction de Bjerrum λ fonction de I<sub>P</sub> ; s<sub>u</sub> = 6T/(7πD³), identique à 3M/(28πr³) du cours.' },
      wiki: { t: 'Wikipédia (en) — « Shear vane test »', u: 'https://en.wikipedia.org/wiki/Shear_vane_test', note: 'Lu : vitesse de rotation de 6 à 12 °/min.' },
      ti: { t: 'Techniques de l\'Ingénieur, C220 v3 — « Propriétés mécaniques des sols déterminées en place », essai au scissomètre de chantier (partie visible)', u: 'https://techniques-ingenieur.fr/en/resources/article/ti541/mechanical-properties-of-soils-determined-in-situ-c220/v3/site-scissometer-test-2', note: 'Lu : moulinet à quatre pales foncé sans avant-trou, immobilisé 2 à 5 min à la cote d\'essai avant la rotation ; norme NF EN ISO 22476-9.' },
      sk: { t: 'Skempton et Northey, « The Sensitivity of Clays » (résumé, Emerald)', u: 'https://www.emerald.com/books/book/12901/chapter/83274853/The-Sensitivity-of-Clays', note: 'Lu : sensibilité = résistance intacte/remaniée, d\'environ 1 (argiles très surconsolidées) à plus de 100 (argiles « quick »).' },
    };
    // ---------------------------------------------------------------- démarches communes (KaTeX)
    const tabPts = (P, hx, hy) => `<div class="tbl"><table class="es-t"><thead><tr><th>${hx}</th><th>${hy}</th></tr></thead><tbody>${P.map((p) => `<tr><td>${f(p[0], 2)}</td><td>${f(p[1], 2)}</td></tr>`).join('')}</tbody></table></div>`;
    const regHow = (F, P, x, y) => [tabPts(P, `${x} (kPa)`, `${y} (kPa)`), `\\bar ${x} = ${k(F.mx, 2)} \\qquad \\bar ${y} = ${k(F.my, 2)}`, `b = \\dfrac{\\sum(${x}_i-\\bar ${x})(${y}_i-\\bar ${y})}{\\sum(${x}_i-\\bar ${x})^2} = \\dfrac{${k(F.sxy, 1)}}{${k(F.sxx, 1)}} = ${k(F.b, 4)} \\qquad a = \\bar ${y} - b\\,\\bar ${x} = ${k(F.a, 2)}`];
    const coulHow = (Q, P) => (Q ? [...regHow(Q.F, P, '\\sigma', '\\tau'), `\\varphi = \\arctan b = ${k(Q.phi, 2)}^\\circ \\qquad c = a = ${k(Q.c, 2)}\\ \\text{kPa}`, '<p class="mut">Droite des moindres carrés (calculatrice). Sur papier, on trace la droite au jugé dans le plan (σ, τ) : l\'écart peut alors dépasser la tolérance.</p>'] : []);
    const lambeHow = (L, Cs, pr) => (L ? [`<p>Plan de Lambe (formulaire ch. 6, G17) : chaque cercle donne son sommet s = (σ<sub>1</sub>${pr} + σ<sub>3</sub>${pr})/2, t = (σ<sub>1</sub>${pr} − σ<sub>3</sub>${pr})/2 ; on ajuste t = t<sub>0</sub> + s tan θ.</p>`, ...regHow(L.F, Cs.map(([a, b]) => [(a + b) / 2, (b - a) / 2]), 's', 't'), `\\sin\\varphi${pr} = \\tan\\theta = ${k(L.F.b, 4)} \\Rightarrow \\varphi${pr} = ${k(L.phi, 2)}^\\circ \\qquad c${pr} = \\dfrac{t_0}{\\cos\\varphi${pr}} = \\dfrac{${k(L.F.a, 2)}}{${k(Math.cos(L.phi * Math.PI / 180), 4)}} = ${k(L.c, 2)}\\ \\text{kPa}`] : []);
    // grains en quinconce (remplissage de sol)
    const grains = (x, y, w, h, r = 1.1) => { let g = ''; for (let j = 0, yy = y + 4; yy < y + h - 2; j++, yy += 7) for (let xx = x + 4 + (j % 2) * 4.5; xx < x + w - 2; xx += 9) g += `<circle cx="${xx.toFixed(1)}" cy="${yy}" r="${r}" fill="currentColor" stroke="none"/>`; return g; };
    const ser = (L, fx, fy, nom) => ({ nom, points: L.map((r) => [fx(r), fy(r)]), lisse: true });

    // ================================================================ 1. boîte de Casagrande
    function boxScene(o) {
      const dx = Math.min(30, (o.d || 0) * 5), up = (o.dh || 0) * 12;
      let g = `<path d="M20 196h320" stroke-width="2"/><path d="M28 196v-22h304v22" stroke-width="1"/>${o.bain ? `<rect x="88" y="112" width="184" height="62" ${X.wf} stroke="none"/>` : ''}<path d="M86 112v62h188v-62" stroke-width="1.3"/>`;
      g += `<g><rect x="${110 + dx}" y="128" width="130" height="38" stroke-width="1.8"/>${grains(112 + dx, 129, 126, 36)}<path d="M${116 + dx} 162h118" stroke-dasharray="3 2" stroke-width=".8"/></g>`;
      g += `<rect x="110" y="88" width="130" height="40" stroke-width="1.8"/>${grains(112, 90, 126, 37)}`;
      g += `<path d="M100 128h150" stroke-dasharray="6 3" stroke-width=".9"/>${T_(26, 106, 'plan imposé', { s: 9.5 })}`;
      if (o.vis) g += '<path d="M104 120v16M246 120v16" stroke-width="3"/>';
      g += `<g transform="translate(0 ${(-up).toFixed(1)})"><rect x="122" y="74" width="106" height="12" stroke-width="1.4"/><path d="M126 86h98" stroke-dasharray="2 2" stroke-width=".8"/><path d="M175 74v-14" stroke-width="2.2"/></g>`;
      if (o.N) g += X.arrow(175, 20, 175, 56, { sw: 2 }) + T_(182, 34, o.N, { s: 11, b: 1 });
      g += `<path d="M240 104h34" stroke-width="1.4"/><circle cx="288" cy="104" r="14" stroke-width="1.6"/><path d="M302 104h22v70" stroke-width="1.4"/>${T_(288, 82, 'anneau', { a: 'middle', s: 9.5 })}`;
      g += `<g class="${o.anim ? 'es-a-shake' : ''}"><path d="M40 147h${68 + dx}" stroke-width="2"/>${X.arrow(44, 147, 104 + dx, 147, { sw: 1.4 })}</g>${T_(30, 140, 'moteur', { s: 9.5 })}`;
      g += box(4, 62, 'déplacement δ', o.d !== undefined ? `${f(o.d, 2)} mm` : '—', 78) + box(278, 44, 'force T', o.T !== undefined ? `${o.T} N` : '—', 78) + box(4, 18, 'Δh (+ gonfle)', o.dh !== undefined ? `${o.dh >= 0 ? '+' : ''}${f(o.dh, 2)} mm` : '—', 80);
      return X.svg(g, { lab: 'Boîte de Casagrande', h: 206 });
    }
    const epN = (T, i) => Math.round(C.BSN[i] * T.l * T.l / 1000);
    const boxShear = (c, i) => {
      const N = epN(c.T, i), L = C.shearBoite(c.T, N, +c.d.scal.v, c.R);
      L.forEach((r) => c.d.tabs.cis.push(Object.assign({ e: i + 1 }, r)));
      c.v.last = L[L.length - 1];
      const pk = L.reduce((a, b) => (b.T > a.T ? b : a)), dur = 6 / c.d.scal.v;
      return `Éprouvette ${i + 1} (σ<sub>n</sub> ≈ ${C.BSN[i]} kPa) cisaillée jusqu'à 6 mm en ${dur < 120 ? f(dur, 0) + ' min' : f(dur / 60, 1) + ' h'} : force maximale ${pk.T} N à δ = ${f(pk.d, 2)} mm ; Δh final ${f(L[L.length - 1].dh, 2)} mm. ${L.length} lectures inscrites.`;
    };
    const boxCons = (c, i) => { const N = epN(c.T, i), dhc = C.consBoite(c.T, C.BSN[i], c.R); c.d.tabs.ep.push({ N, dhc }); return { N, dhc }; };
    ESSAIS.push({
      k: 'boite-casagrande', t: 'Cisaillement direct à la boîte de Casagrande', ch: [6], norme: 'NF P 94-071-1', famille: 'Résistance au cisaillement', lab: 'mohr',
      d: 'Trois éprouvettes consolidées sous σ<sub>n</sub> puis cisaillées à vitesse constante : courbes τ–δ et Δh–δ, pics et paliers, droite de Coulomb c, φ.',
      ico: '<rect x="14" y="20" width="44" height="14" stroke-width="1.8"/><rect x="20" y="34" width="44" height="14" stroke-width="1.8"/><path d="M8 34h64" stroke-dasharray="4 2" stroke-width="1"/><path d="M36 4v12" stroke-width="2"/><path d="M32 12l4 5 4-5" stroke-width="1.4"/><path d="M4 41h12M12 37l4 4-4 4" stroke-width="1.4"/>',
      solTxt: (T) => (T.type === 'argile' ? 'limon argileux surconsolidé (essai consolidé drainé)' : 'sable propre sec, 0/2 mm'),
      prep: {
        but: '<p>Obtenir les paramètres de résistance au cisaillement <b>c</b> et <b>φ</b> d\'un sol, en conditions <b>drainées</b> (long terme) : stabilité d\'un talus ou d\'un remblai, poussée sur un mur, portance d\'une fondation sur sable. Dans le projet fil rouge (TP3 cisaillement direct), c\'est l\'essai qui donne les paramètres long terme du remblai et de la couche sous-jacente.</p>',
        principe: '<p>L\'éprouvette est placée dans une boîte en deux demi-boîtes séparées par un plan horizontal (cours, § 551). On applique une force normale <b>N</b> constante, puis on déplace une demi-boîte à vitesse constante en mesurant la force de cisaillement <b>T</b>, le déplacement horizontal <b>δ</b> et la variation de hauteur <b>Δh</b>. On calcule σ = N/S et τ = T/S. Le maximum de τ (le <b>pic</b>) donne τ<sub>r</sub>. Trois éprouvettes sous trois σ<sub>n</sub> donnent trois points (σ, τ<sub>r</sub>) alignés sur la droite de Coulomb τ = c + σ tan φ.</p><p>Le plan de rupture est <b>imposé</b> (horizontal), les plans principaux tournent pendant l\'essai et le drainage n\'est pas contrôlé : l\'essai n\'est indicatif qu\'en <b>drainage complet</b> (cours). On choisit donc une vitesse assez lente pour que l\'eau ait le temps de s\'évacuer.</p>',
        grandeurs: [['N', 'force normale constante', 'N', 1], ['T', 'force de cisaillement (anneau dynamométrique)', 'N', 1], ['δ', 'déplacement horizontal de la demi-boîte', 'mm', 1], ['Δh', 'variation de hauteur (+ gonflement, − tassement)', 'mm', 1], ['t<sub>100</sub>', 'durée de la consolidation primaire (sol fin)', 'min', 1], ['S<sub>c</sub>', 'section cisaillée corrigée l(l − δ)', 'mm²'], ['σ, τ', 'contraintes N/S<sub>c</sub> et T/S<sub>c</sub> sur le plan de cisaillement', 'kPa'], ['c, φ', 'cohésion et angle de frottement (pic) ; φ au palier', 'kPa, °']],
        schema: () => boxScene({ N: 'N', vis: true, bain: false }),
        materiel: ['boîte carrée de 60 mm de côté (ou 100 mm si les grains dépassent 5 mm), en deux demi-boîtes, avec vis de solidarisation et vis d\'écartement ;', 'plaques drainantes perforées et striées (plaques pleines si l\'essai est non drainé), pierres poreuses, papier filtre ;', 'bâti avec piston et dispositif de chargement normal (poids sur levier) ;', 'moteur à vitesse constante réglable, anneau dynamométrique (ou capteur de force) ;', 'deux comparateurs (ou capteurs) : déplacement horizontal δ et vertical Δh ;', 'balance, pied à coulisse, chronomètre, bac d\'eau pour un sol fin saturé.'],
        echantillon: '<p>Trois éprouvettes <b>aussi semblables que possible</b> (cours, remarques sur les mesures au laboratoire). Sol fin : éprouvette intacte taillée à la trousse coupante, hauteur d\'au moins 20 mm. Sable : mis en place à la densité voulue (pluviation ou damage), avec une hauteur d\'au moins 6 fois le plus gros grain et inférieure à l/2 (TP de Guelma ; ISO 17892-10 : hauteur ≥ 20 mm, largeur/hauteur ≥ 2,5). Les grains de plus de 5 mm imposent la boîte de 100 mm.</p>',
      },
      sheet: {
        scal: [{ k: 'l', lab: 'Côté de la boîte l', u: 'mm', dec: 1 }, { k: 'h0', lab: 'Hauteur initiale h<sub>0</sub>', u: 'mm', dec: 1 }, { k: 'dmax', lab: 'Plus gros grain d<sub>max</sub>', u: 'mm', dec: 1 }, { k: 'corr', lab: 'Section corrigée (1 oui, 0 non)', u: '', dec: 0 }, { k: 'v', lab: 'Vitesse de cisaillement v', u: 'mm/min', dec: 4 }, { k: 't100', lab: 't<sub>100</sub> de consolidation (sol fin)', u: 'min', dec: 1 }],
        tabs: [
          { id: 'ep', t: 'Éprouvettes — force normale et consolidation', rowHead: 'Ép.', dyn: true, newRow: () => ({ N: '', dhc: '' }), cols: [{ k: 'N', lab: 'N', u: 'N', dec: 0 }, { k: 'dhc', lab: 'Tassement de consolidation', u: 'mm', dec: 2 }, { k: 'sn', lab: 'σ<sub>n</sub> = N/l²', u: 'kPa', dec: 1, calc: (r, d) => (+r.N / (+d.scal.l) ** 2) * 1000 }] },
          { id: 'cis', t: 'Cisaillement — lectures', dyn: true, newRow: (rows) => ({ e: rows.length ? rows[rows.length - 1].e : 1, d: '', T: '', dh: '' }),
            cols: [{ k: 'e', lab: 'Ép.', dec: 0 }, { k: 'd', lab: 'δ', u: 'mm', dec: 2 }, { k: 'T', lab: 'T', u: 'N', dec: 0 }, { k: 'dh', lab: 'Δh', u: 'mm', dec: 2 },
              { k: 'Sc', lab: 'S<sub>c</sub>', u: 'mm²', dec: 0, calc: (r, d) => (N_(d.scal.corr) === 0 ? d.scal.l ** 2 : d.scal.l * (d.scal.l - r.d)) },
              { k: 'tau', lab: 'τ = T/S<sub>c</sub>', u: 'kPa', dec: 1, calc: (r, d) => (r.T / (N_(d.scal.corr) === 0 ? d.scal.l ** 2 : d.scal.l * (d.scal.l - r.d))) * 1000 }] },
        ],
      },
      blank: () => ({ scal: { l: '', h0: '', dmax: '', corr: 1, v: '', t100: '' }, tabs: { ep: [], cis: [] } }),
      mesInit: (d) => { if (d.scal.l === '' || d.scal.l === undefined) Object.assign(d.scal, { l: 60, corr: 1 }); if (!rowsOf(d, 'ep').length) d.tabs.ep = empty(3, { N: '', dhc: '' }); if (!rowsOf(d, 'cis').length) d.tabs.cis = [1, 2, 3].map((e) => ({ e, d: '', T: '', dh: '' })); return d; },
      gen: (R) => C.genBoite(R),
      calc: (d) => C.boite(d),
      steps: [
        { t: 'Mesurer et monter la boîte',
          faire: 'Mesure le côté intérieur l de la boîte et note le plus gros grain du sol. Solidarise les deux demi-boîtes avec les vis, pose la plaque drainante perforée (stries perpendiculaires au sens du cisaillement), mets le sol en place (sable à la densité voulue, ou éprouvette intacte taillée) sur la hauteur h<sub>0</sub>, puis la seconde plaque et le piston.',
          pourquoi: 'La hauteur fixe l\'épaisseur de la bande cisaillée : avec des grains trop gros par rapport à h, ce sont quelques grains qui commandent la résistance. Les plaques perforées laissent l\'eau sortir : condition d\'un essai drainé.',
          erreur: 'Oublier de mettre les vis de solidarisation (la boîte s\'ouvre pendant le montage) ou placer le plan de séparation hors de la mi-hauteur.',
          acts: [{ id: 'mes', lab: 'Mesurer', max: 1, run: (c) => { Object.assign(c.d.scal, { l: c.T.l, h0: c.T.h0, dmax: c.T.dmax, corr: 1 }); return `l = ${c.T.l} mm, h<sub>0</sub> = ${c.T.h0} mm, d<sub>max</sub> = ${f(c.T.dmax, 1)} mm (inscrits).`; } },
            { id: 'mont', lab: 'Monter la boîte', max: 1, en: (c) => c.n('mes') > 0, run: () => ({ h: 'Boîte montée, vis de solidarisation en place, plaques drainantes posées.', anim: 1 }) }],
          scene: (c) => boxScene({ vis: true, bain: c.T.type === 'argile' && c.n('mont') }) },
        { t: 'Consolider l\'éprouvette 1 sous la force normale',
          faire: 'Applique la force normale N = σ<sub>n</sub> × l² (ici σ<sub>n</sub> ≈ 100 kPa, soit N = 360 N) et suis le tassement Δh au comparateur vertical à 0,1 – 0,25 – 0,5 – 1 – 2 – 4 – 8 – 15 – 30 min… Un sol fin saturé est noyé dans le bac. La consolidation est finie quand Δh ne bouge plus : note t<sub>100</sub> sur la courbe Δh–log t.',
          pourquoi: 'L\'essai est consolidé : on cisaille un sol qui a fini de se tasser sous σ<sub>n</sub>, sans surpression interstitielle. t<sub>100</sub> mesure la vitesse de drainage du sol et fixe la vitesse de cisaillement admissible.',
          erreur: 'Cisailler avant la fin de la consolidation : il reste une surpression interstitielle et σ\' est inférieure à σ<sub>n</sub>.',
          acts: [{ id: 'cons', lab: 'Appliquer N et lire Δh', max: 1, run: (c) => {
            const { N, dhc } = boxCons(c, 0);
            if (c.T.type !== 'argile') return { h: `N = ${N} N appliquée. Tassement immédiat de ${f(dhc, 2)} mm, stable dès 0,25 min : un sable sec se « consolide » instantanément, t<sub>100</sub> n'a pas de sens.`, anim: 1 };
            c.d.scal.t100 = c.T.t100;
            const L = [0.25, 1, 4, 15, 60].map((t) => `${f(t, 2)} min : ${f(-dhc * Math.min(1, Math.sqrt(t / c.T.t100)), 2)} mm`);
            return { h: `N = ${N} N appliquée, éprouvette noyée. Lectures Δh : ${L.join(' ; ')}. Fin de la consolidation primaire lue sur la courbe : <b>t<sub>100</sub> = ${f(c.T.t100, 1)} min</b> (inscrit), tassement ${f(dhc, 2)} mm.`, anim: 1 };
          } }],
          scene: (c) => boxScene({ vis: true, N: c.n('cons') ? `N = ${epN(c.T, 0)} N` : 'N', dh: c.n('cons') ? -c.d.tabs.ep[0].dhc : undefined, bain: c.T.type === 'argile' }) },
        { t: 'Choisir la vitesse de cisaillement',
          faire: 'Pour un sable (drainage instantané), une vitesse rapide convient : 1,5 mm/min (TP de Guelma ; 1 mm/min dans celui de M\'sila). Pour un sol fin en essai consolidé drainé, la vitesse doit laisser l\'eau s\'évacuer : v ≤ 125/t<sub>100</sub> µm/min, et moins de 25 µm/min.',
          pourquoi: 'Cisailler un sol fin trop vite crée des surpressions (positives s\'il est contractant, négatives s\'il est dilatant) : la résistance mesurée n\'est plus la résistance drainée.',
          erreur: 'Garder la vitesse rapide pour une argile : l\'essai devient partiellement non drainé et c, φ sont faux.',
          acts: [{ id: 'vr', lab: 'Rapide : 1,5 mm/min', count: false, run: (c) => { c.d.scal.v = 1.5; return c.T.type === 'argile' ? { h: 'v = 1,5 mm/min : beaucoup trop rapide pour ce sol fin (comparer à 125/t<sub>100</sub>).', c: 'warn' } : { h: 'v = 1,5 mm/min : convient à un sable propre, qui se draine instantanément.', c: 'ok' }; } },
            { id: 'vl', lab: 'Lente : 125/t<sub>100</sub>', count: false, en: (c) => isN(c.d.scal.t100), run: (c) => { const vm = C.vmaxBoite(c.d.scal.t100); c.d.scal.v = Math.floor(vm * 1000) / 1000; return { h: `v<sub>max</sub> = min(125/${f(c.d.scal.t100, 1)} ; 25) = ${f(vm * 1000, 1)} µm/min. Vitesse réglée : <b>${f(c.d.scal.v, 3)} mm/min</b>. Il faudra ${f(6 / c.d.scal.v / 60, 1)} h pour atteindre 6 mm.`, c: 'ok' }; } }],
          done: (c) => isN(c.d.scal.v) && c.d.scal.v > 0,
          scene: (c) => boxScene({ vis: true, N: `N = ${epN(c.T, 0)} N`, bain: c.T.type === 'argile' }) },
        { t: 'Cisailler l\'éprouvette 1',
          faire: 'Retire les vis de solidarisation, écarte légèrement les demi-boîtes avec les vis d\'écartement (pour éviter le frottement métal contre métal), mets les comparateurs à zéro et lance le moteur. Lis T, δ et Δh régulièrement (toutes les 0,25 mm au début) jusqu\'à ce que τ devienne constant, ou au moins jusqu\'à 5 mm (environ 10 % du côté).',
          pourquoi: 'Le pic peut arriver tôt (sable dense : 1 à 3 mm) ; le palier qui suit est la résistance aux grands déplacements. Δh dit si le sol se contracte ou se dilate.',
          erreur: 'Laisser les vis de solidarisation (la boîte ne se cisaille pas : T énorme) ou arrêter juste après le pic, sans voir le palier.',
          acts: [{ id: 'dev', lab: 'Retirer les vis, écarter', max: 1, run: () => 'Vis de solidarisation retirées, demi-boîtes écartées de quelques dixièmes de millimètre, comparateurs à zéro.' },
            { id: 'cis', lab: 'Cisailler jusqu\'à 6 mm', max: 1, en: (c) => c.n('dev') > 0, run: (c) => ({ h: boxShear(c, 0), c: 'ok', anim: 1 }) }],
          scene: (c) => { const L = c.n('cis') ? c.v.last : null; return boxScene({ vis: !c.n('dev'), N: `N = ${epN(c.T, 0)} N`, d: L ? L.d : 0, T: L ? L.T : undefined, dh: L ? L.dh : undefined, anim: c.n('cis'), bain: c.T.type === 'argile' }); } },
        { t: 'Éprouvettes 2 et 3',
          faire: 'Recommence le montage, la consolidation et le cisaillement sur deux éprouvettes identiques, sous σ<sub>n</sub> ≈ 200 puis 300 kPa, à la même vitesse.',
          pourquoi: 'Trois points (σ, τ<sub>r</sub>) au moins sont nécessaires pour tracer la droite de Coulomb et contrôler l\'alignement (deux points donnent toujours une droite).',
          erreur: 'Changer de densité ou de teneur en eau d\'une éprouvette à l\'autre : les trois points ne sont plus sur la même droite.',
          acts: [{ id: 'next', lab: 'Essai complet suivant', max: 2, run: (c) => { const i = c.d.tabs.ep.length; boxCons(c, i); return { h: boxShear(c, i), c: 'ok', anim: 1 }; } }],
          done: (c) => (c.d.tabs.ep || []).length >= 3,
          state: (c) => `Éprouvettes cisaillées : ${(c.d.tabs.ep || []).length}/3.`,
          scene: (c) => { const i = (c.d.tabs.ep || []).length - 1, L = c.v.last; return boxScene({ N: `N = ${epN(c.T, Math.max(0, i))} N`, d: L ? L.d : 0, T: L ? L.T : undefined, dh: L ? L.dh : undefined, anim: c.n('next'), bain: c.T.type === 'argile' }); } },
        { t: 'Démonter et observer',
          faire: 'Décharge, retire le piston et sépare les demi-boîtes. Observe la surface de cisaillement (lisse et striée dans une argile, grains réarrangés dans un sable) et l\'état de l\'éprouvette.',
          pourquoi: 'La surface confirme que la rupture s\'est faite dans le plan imposé ; un sable dense desserré au voisinage du plan confirme la dilatance lue sur Δh.',
          erreur: 'Oublier de nettoyer les plaques perforées : elles se colmatent et l\'essai suivant n\'est plus drainé.',
          acts: [{ id: 'obs', lab: 'Démonter', max: 1, run: (c) => ({ h: c.T.type === 'argile' ? 'Surface de cisaillement plane, lustrée, striée dans le sens du déplacement.' : c.T.type === 'dense' ? 'Le sable est nettement desserré dans une bande de quelques millimètres autour du plan : il s\'est dilaté.' : 'Le sable s\'est tassé ; pas de bande desserrée visible.', c: 'ok' }) }],
          scene: () => boxScene({ d: 6 }) },
      ],
      inputs: (R, d) => {
        const L = [], e = R.E[0];
        if (e && e.n) {
          const p = e.pk;
          L.push({ k: 's1', lab: `σ au pic, éprouvette 1 (δ = ${f(p.d, 2)} mm)`, u: 'kPa', tol: { rel: 0.01 }, val: p.s, ref: 'Cours, § 551 (formulaire ch. 6, G8) ; section corrigée (TP de Guelma et de M\'sila)',
            how: [`S_c = ${R.corr ? `l\\,(l-\\delta) = ${k(R.l, 1)}\\times(${k(R.l, 1)} - ${k(p.d, 2)})` : 'l^2'} = ${k(p.S, 1)}\\ \\text{mm}^2`, `\\sigma = \\dfrac{N}{S_c} = \\dfrac{${k(e.N, 0)}}{${k(p.S, 1)}}\\times 1000 = ${k(p.s, 2)}\\ \\text{kPa}`] });
          L.push({ k: 't1', lab: 'τ au pic, éprouvette 1', u: 'kPa', tol: { rel: 0.01 }, val: p.t, ref: 'Cours, § 551 (G8)', how: [`\\tau = \\dfrac{T}{S_c} = \\dfrac{${k(p.T, 0)}}{${k(p.S, 1)}}\\times 1000 = ${k(p.t, 2)}\\ \\text{kPa}`, `<p>La plus grande valeur de τ de l'éprouvette 1 est à δ = ${f(p.d, 2)} mm${e.peakEnd ? ' : c\'est la dernière lecture, il n\'y a pas de pic (sol lâche) ; on prend la valeur au palier' : ''}.</p>`] });
        }
        const tol = { abs: 0.2, rel: 0.03 };
        L.push({ k: 'phi', lab: 'Angle de frottement au pic φ', u: '°', tol: { abs: 0.5 }, val: R.fp ? R.fp.phi : NaN, na: 'Il faut au moins deux éprouvettes.', ref: 'Cours, § 551 et 5.3 (G4, G9) ; moindres carrés (étape ajoutée)', how: coulHow(R.fp, R.pts) });
        L.push({ k: 'c', lab: 'Cohésion au pic c', u: 'kPa', tol, tolWhy: 'régression', val: R.fp ? R.fp.c : NaN, na: 'Il faut au moins deux éprouvettes.', ref: 'Cours, § 551 (G9)', how: R.fp ? [`c = a = ${k(R.fp.c, 2)}\\ \\text{kPa}`, `<p>${R.fp.c < 0 ? 'c légèrement négatif : sans signification physique ; pour un sable on retient c = 0 et on refait passer la droite par l\'origine (tan φ = Σστ/Σσ²).' : 'Ordonnée à l\'origine de la droite (σ, τ<sub>r</sub>).'}</p>`] : [] });
        L.push({ k: 'phiu', lab: 'Angle de frottement au palier (fin d\'essai) φ<sub>palier</sub>', u: '°', tol: { abs: 0.5 }, val: R.fu ? R.fu.phi : NaN, na: 'Il faut au moins deux éprouvettes.', ref: 'Même méthode sur les points de fin d\'essai', how: coulHow(R.fu, R.ptsU) });
        if (isN(R.t100) && R.t100 > 0) L.push({ k: 'vmax', lab: 'Vitesse maximale pour un essai drainé v<sub>max</sub>', u: 'mm/min', tol: { rel: 0.02 }, val: R.vmax, ref: 'Polycopié de TP de Guelma (TP3)', how: [`v_{max} = \\min\\left(\\dfrac{125}{t_{100}} ;\\ 25\\right)\\ \\mu\\text{m/min} = \\min\\left(\\dfrac{125}{${k(R.t100, 1)}} ;\\ 25\\right) = ${k(R.vmax * 1000, 2)}\\ \\mu\\text{m/min} = ${k(R.vmax, 4)}\\ \\text{mm/min}`] });
        return L;
      },
      interp: (R) => {
        if (!R.fp) return '<p class="empty">Réalise l\'essai (ou saisis tes mesures) pour tracer les courbes.</p>';
        let h = '<h2>Courbes de cisaillement</h2>';
        h += figBox({ type: 'courbe', titre: 'τ en fonction de δ', x: { titre: 'Déplacement δ (mm)', min: 0 }, y: { titre: 'τ (kPa)', min: 0 }, series: R.V.map((e) => ser([{ d: 0, t: 0 }, ...e.L], (r) => r.d, (r) => r.t, `Ép. ${e.k + 1}`)) });
        h += figBox({ type: 'courbe', titre: 'Δh en fonction de δ (+ : gonflement)', x: { titre: 'Déplacement δ (mm)', min: 0 }, y: { titre: 'Δh (mm)' }, series: R.V.map((e) => ser([{ d: 0, dh: 0 }, ...e.L], (r) => r.d, (r) => r.dh, `Ép. ${e.k + 1}`)), horizontales: [{ y: 0 }] });
        h += '<h2>Droite de Coulomb</h2>' + figBox({ type: 'mohr_sol', unite: 'kPa', points: R.pts.map((p, i) => ({ s: p[0], t: p[1], txt: `${i + 1}` })), enveloppe: { c: Math.max(0, R.fp.c), phi: R.fp.phi, txt: 'τ = c + σ tan φ (pic)' } });
        h += `<div class="kvs kvs-c">${kv('c (pic)', f(R.fp.c, 1), 'kPa')}${kv('φ (pic)', f(R.fp.phi, 1), '°')}${kv('φ (palier)', R.fu ? f(R.fu.phi, 1) : '—', '°')}</div>`;
        const dense = R.V.some((e) => e.pk.t > 1.05 * e.last.t);
        return h + obs([
          `Résistance au pic : τ = ${f(R.fp.c, 1)} + σ tan ${f(R.fp.phi, 1)}°. ${R.fp.c < 3 ? 'Cohésion pratiquement nulle : comportement de sol pulvérulent (droite par l\'origine, cours § 5.4).' : 'Cohésion effective non nulle : sol fin surconsolidé (adhésion due à la préconsolidation, cours § 5523).'}`,
          dense ? `Pic marqué puis baisse vers un palier (φ<sub>palier</sub> = ${R.fu ? f(R.fu.phi, 1) : '—'}°) et gonflement : comportement de <b>sol dense</b> (cours, « Sables denses et sables lâches »). Pour un ouvrage où de grands déplacements sont possibles, on retient la valeur au palier.` : 'Pas de pic : τ croît jusqu\'au palier et l\'éprouvette se contracte : comportement de <b>sol lâche</b> ; pic et palier se confondent.',
          'Limites de l\'essai (cours, § 551) : plan de rupture imposé, rotation des plans principaux, drainage non contrôlé : les valeurs sont des paramètres drainés, à confirmer à l\'appareil triaxial pour un ouvrage important.',
        ]);
      },
      checks: (R) => {
        const L = [], n = R.V.length;
        L.push(ck(n >= 3 ? 'ok' : 'ko', 'Au moins trois éprouvettes', `${n} éprouvette(s) cisaillée(s). Il en faut au moins trois sous trois σ<sub>n</sub> différentes (ISO 17892-10, TP de M'sila) : deux points donnent toujours une droite, le troisième contrôle l'alignement.`));
        if (n >= 2) {
          const mono = R.pts.every((p, i) => !i || (p[0] > R.pts[i - 1][0] && p[1] > R.pts[i - 1][1]));
          L.push(ck(mono ? 'ok' : 'ko', 'σ et τ<sub>r</sub> croissent ensemble', mono ? 'Plus la contrainte normale est forte, plus la résistance est grande : cohérent avec le frottement.' : 'Une éprouvette plus chargée résiste moins qu\'une autre : éprouvettes différentes, erreur de force normale ou de lecture.'));
        }
        if (R.fp && n >= 3) {
          const e = Math.max(...R.fp.F.res.map(Math.abs)), tm = Math.max(...R.pts.map((p) => p[1]));
          L.push(ck(e <= Math.max(3, 0.03 * tm) ? 'ok' : e <= Math.max(6, 0.06 * tm) ? 'warn' : 'ko', 'Alignement des trois points', `Écart maximal d'un point à la droite : ${f(e, 1)} kPa (R² = ${f(R.fp.F.r2, 4)}). Seuil de l'appli (valeur usuelle) : 3 % de τ<sub>max</sub> ou 3 kPa. Au-delà, une éprouvette diffère des autres ou l'enveloppe est courbe (grand écart de σ).`));
        }
        if (R.fp) L.push(ck(R.fp.c >= -3 ? 'ok' : 'warn', 'Cohésion physiquement possible', R.fp.c >= -3 ? `c = ${f(R.fp.c, 1)} kPa${R.fp.c < 0 ? ' : très légèrement négatif, à lire c = 0 (sol pulvérulent)' : ''}.` : `c = ${f(R.fp.c, 1)} kPa : une cohésion négative n'existe pas ; points mal alignés ou enveloppe courbe aux faibles σ.`));
        if (isN(R.v)) {
          if (isN(R.t100) && R.t100 > 0) L.push(ck(R.v <= R.vmax * 1.001 ? 'ok' : 'ko', 'Vitesse compatible avec le drainage', `v = ${f(R.v * 1000, 1)} µm/min pour v<sub>max</sub> = ${f(R.vmax * 1000, 1)} µm/min (125/t<sub>100</sub>, &lt; 25 ; TP de Guelma). ${R.v <= R.vmax * 1.001 ? 'Les surpressions ont le temps de se dissiper : essai drainé.' : 'Trop rapide : des surpressions subsistent, la résistance mesurée n\'est pas la résistance drainée.'}`));
          else L.push(ck(R.v <= 1.5 ? 'ok' : 'warn', 'Vitesse compatible avec le drainage', `v = ${f(R.v, 3)} mm/min. Sans t<sub>100</sub> (sol grenu qui se draine instantanément), 1,5 mm/min convient (TP de Guelma). ${R.v > 1.5 ? 'Plus vite, la lecture des pics devient imprécise.' : ''}`));
        } else L.push(ck('na', 'Vitesse compatible avec le drainage', 'Vitesse non renseignée.'));
        if (n) {
          const bad = R.V.filter((e) => { const r = e.pk.t / e.last.t; return (e.last.dh < -0.02 && r > 1.05) || (e.last.dh > 0.02 && r < 1.005); });
          L.push(ck(bad.length ? 'warn' : 'ok', 'Dilatance cohérente avec dense ou lâche', bad.length ? `Éprouvette(s) ${bad.map((e) => e.k + 1).join(', ')} : un pic suivi d'une baisse s'accompagne d'un gonflement (sol dense), une courbe sans pic d'un tassement (sol lâche). Ici un tassement accompagne un pic marqué, ou un gonflement une courbe sans pic : vérifie le signe des lectures Δh.` : 'Sol à pic → gonflement (dilatance) ; sol sans pic → contraction (cours, « Sables denses et sables lâches ») : les lectures Δh concordent avec les courbes τ–δ.'));
          const dm = Math.min(...R.V.map((e) => e.last.d));
          L.push(ck(dm >= 5 ? 'ok' : 'warn', 'Déplacement suffisant', `Dernier déplacement lu : ${f(dm, 2)} mm. On poursuit jusqu'au palier de τ ou au moins 5 mm (TP de Guelma, de M'sila) pour voir le pic et la résistance aux grands déplacements.`));
        }
        if (isN(R.h0) && isN(R.l)) { const lo = Math.max(isN(R.dmax) && R.dmax > 0.5 ? 6 * R.dmax : 20, 6 * (R.dmax || 0)); L.push(ck(R.h0 >= Math.min(lo, 20) - 1e-9 && R.h0 >= 6 * (R.dmax || 0) && R.h0 < R.l / 2 ? 'ok' : 'warn', 'Hauteur de l\'éprouvette', `h<sub>0</sub> = ${f(R.h0, 1)} mm ; il faut h ≥ 6 d<sub>max</sub> (sable) ou ≥ 20 mm (sol fin) et h &lt; l/2 = ${f(R.l / 2, 0)} mm (TP de Guelma ; ISO 17892-10 : h ≥ 20 mm).`)); }
        L.push(ck(R.corr ? 'ok' : 'warn', 'Section corrigée', R.corr ? 'τ et σ sont calculées sur la section réellement en contact l(l − δ) (TP) ; le cours écrit τ = T/S, ce qui revient au même au début de l\'essai.' : 'Section non corrigée : à δ = 6 mm sur 60 mm, τ et σ sont sous-estimées de 10 % ; φ change peu (les deux varient ensemble) mais c est faussé.'));
        return L;
      },
      comprendre: {
        points: ['σ = N/S et τ = T/S ; chaque éprouvette donne un seul point (σ, τ<sub>r</sub>) : il faut au moins trois éprouvettes pour la droite de Coulomb.', 'L\'essai donne des paramètres <b>drainés</b> : la vitesse doit laisser l\'eau sortir (rapide pour un sable, v ≤ 125/t<sub>100</sub> µm/min pour un sol fin).', 'Le pic est la résistance de rupture ; le palier, la résistance aux grands déplacements.', 'Sable dense : pic puis baisse et gonflement (dilatance) ; sable lâche : pas de pic et contraction ; les deux tendent vers le même palier.', 'Un sable a c = 0 : une petite cohésion de régression n\'a pas de sens physique.', 'Le plan de rupture est imposé et les plans principaux tournent : l\'essai est simple et économique, mais moins représentatif que le triaxial.', 'Dans la boîte, σ<sub>1</sub>, σ<sub>2</sub>, σ<sub>3</sub> numérotent les <b>essais</b>, pas les contraintes principales (cours).'],
        erreurs: [['Vis de solidarisation laissées en place', 'T très grand, sans rapport avec le sol : résultat inutilisable.'], ['Sol fin cisaillé trop vite', 'Surpressions non dissipées : résistance surestimée (sol dilatant, u &lt; 0) ou sous-estimée (sol contractant, u &gt; 0).'], ['Section non corrigée', 'σ et τ sous-estimées aux grands δ ; c faussé.'], ['Éprouvettes de densités différentes', 'Points mal alignés, droite et φ faux.'], ['Arrêt juste après le pic', 'Palier inconnu : impossible de choisir une valeur pour les grands déplacements.']],
        oral: [['Pourquoi l\'essai à la boîte n\'est-il indicatif qu\'en drainage complet ?', 'Parce qu\'on ne mesure pas la pression interstitielle et qu\'on ne peut pas empêcher l\'eau de sortir par les jeux de la boîte : on ne connaît σ\' que si u = 0, c\'est-à-dire en drainage complet (cours, § 551).'], ['Que montre une courbe Δh–δ qui monte après une petite descente ?', 'Une dilatance : les grains d\'un sol dense doivent se soulever les uns au-dessus des autres pour cisailler ; c\'est ce qui crée le pic.'], ['Deux essais donnent τ = 88 et 195 kPa sous 150 et 300 kPa. φ et c ?', 'tan φ = (195 − 88)/(300 − 150) = 0,713, φ = 35,5° ; c = 88 − 150 × 0,713 = −19 kPa : impossible, d\'où l\'intérêt d\'un troisième point (TD 5, ex. 1 donne 275 kPa sous 450).']],
        quiz: [
          { q: 'Dans la boîte de Casagrande, le plan de rupture est…', c: ['incliné à 45° + φ/2', 'imposé : le plan horizontal entre les demi-boîtes', 'vertical', 'choisi par le sol'], b: 1, x: 'La boîte impose le plan de séparation des deux demi-boîtes (cours, § 551) ; c\'est une des limites de l\'essai.' },
          { q: 'Un sable donne un pic à 2 mm puis un palier, et Δh devient positif. Il est…', c: ['lâche', 'dense', 'saturé non drainé', 'argileux'], b: 1, x: 'Pic + gonflement = dilatance : sable dense (diapo p. 36 du cours).' },
          { q: 'Argile, t<sub>100</sub> = 12,5 min, essai consolidé drainé. Vitesse maximale ?', c: ['1,5 mm/min', '10 µm/min', '25 µm/min', '125 µm/min'], b: 1, x: 'v<sub>max</sub> = 125/12,5 = 10 µm/min, inférieur à 25 µm/min.' },
          { q: 'σ = 100 kPa, τ<sub>r</sub> = 70 kPa ; σ = 300 kPa, τ<sub>r</sub> = 190 kPa. φ vaut environ…', c: ['31°', '35°', '40°', '27°'], b: 0, x: 'tan φ = 120/200 = 0,6 → φ = 31,0° ; c = 70 − 60 = 10 kPa.' },
          { q: 'Pourquoi corrige-t-on la section par l(l − δ) ?', c: ['Parce que l\'éprouvette se tasse', 'Parce que la surface de contact entre les deux moitiés diminue quand elles glissent', 'Pour tenir compte de l\'eau', 'Ce n\'est jamais utile'], b: 1, x: 'Les deux demi-boîtes se décalent de δ : la surface commune vaut l(l − δ).' },
        ],
      },
      sources: [COURS('§ 551 « Essai de cisaillement direct », § 5.3-5.4, « Sables denses et sables lâches », court terme / long terme'), S.guelma, S.msila, S.iso10],
    });

    // ================================================================ 2. triaxial
    const MD = C.MODES;
    function triScene(o) {
      const e = Math.min(0.15, o.eps || 0), Hs = 92 * (1 - e), top = 172 - Hs, bulge = o.rupt === 'tonneau' ? 10 : o.eps ? 4 * e / 0.15 : 0;
      let g = `<path d="M60 196h200" stroke-width="2.2"/><rect x="96" y="30" width="128" height="160" rx="6" stroke-width="1.6"/>`;
      if (o.eau) g += `<rect x="98" y="40" width="124" height="148" ${X.wf} stroke="none"/>`;
      g += `<rect x="130" y="172" width="60" height="10" stroke-width="1.2"/><rect x="138" y="${top - 8}" width="44" height="8" stroke-width="1.2"/>`;
      if (o.mont) {
        g += `<path d="M140 172Q${140 - bulge} ${(172 + top) / 2} 140 ${top}H180Q${180 + bulge} ${(172 + top) / 2} 180 172Z" fill="currentColor" fill-opacity=".22" stroke-width="1.7"/>`;
        if (o.rupt === 'plan') g += `<path d="M139 ${172 - 0.18 * Hs}L181 ${top + 0.22 * Hs}" stroke-width="1.6"/>`;
        g += `<path d="M138 ${top + 6}h44M138 166h44" stroke-width=".8" stroke-dasharray="2 2"/>`;
      }
      g += `<path d="M160 ${top - 8}V6" stroke-width="3"/>${o.F ? X.arrow(172, 8, 172, 26, { sw: 1.6 }) + T_(178, 20, 'F', { s: 11, b: 1 }) : ''}`;
      g += `<path d="M160 182v6h80v-36" stroke-width="1.2"/><circle cx="240" cy="146" r="7" stroke-width="1.2"/>${T_(252, 150, o.mode === 3 ? 'burette ΔV' : 'capteur u', { s: 9.5 })}`;
      if (o.eau) g += `${X.arrow(100, 110, 128, 110, { w: 1 })}${X.arrow(220, 110, 196, 110, { w: 1 })}${T_(104, 104, 'σ₃', { s: 10, b: 1 })}`;
      g += box(244, 34, 'σ₃ cellule', o.s3 !== undefined ? `${f(o.s3, 0)} kPa` : '—', 90) + box(244, 76, o.mode === 3 ? 'ΔV' : 'u / B', o.r2 || '—', 90) + box(4, 34, 'ε axiale', o.eps !== undefined ? `${f(e * 100, 1)} %` : '—', 78) + box(4, 76, 'q = F/A', o.q !== undefined ? `${f(o.q, 0)} kPa` : '—', 78);
      return X.svg(g, { lab: 'Cellule triaxiale', h: 202 });
    }
    // une éprouvette complète (éprouvettes 2 et 3) : saturation, consolidation, cisaillement
    function triOne(c, i) {
      const m = +c.d.scal.mode, s3 = C.TS3[m][i], T = c.T;
      let row;
      if (m === 1) row = { sc: s3, u0: '', B: '', dVc: '', t50: '' };
      else { const u0 = c.v.u0 || 300, cs = C.triCons(T, s3, c.R); row = { sc: s3 + u0, u0, B: Math.round(Math.max(0.951, Math.min(0.995, C.triB(T, u0) + c.R.n(0, 0.006))) * 1000) / 1000, dVc: cs.dVc, t50: cs.t50 }; }
      c.d.tabs.ep.push(row);
      const L = C.triShear(T, m, s3, row.dVc || 0, +c.d.scal.v, c.R);
      L.forEach((r) => c.d.tabs.cis.push(Object.assign({ e: i + 1 }, r)));
      c.v.last = L[L.length - 1]; c.v.s3 = row.sc;
      const R = C.triax(c.d), E = R.E[i];
      return `Éprouvette ${i + 1} : σ<sub>3</sub> ${m === 1 ? '' : 'net '}= ${s3} kPa${m === 1 ? '' : ` (cellule ${row.sc} kPa, contre-pression ${row.u0} kPa, B = ${f(row.B, 3)}, ΔV<sub>c</sub> = ${f(row.dVc, 2)} cm³)`}. Rupture : q<sub>max</sub> ≈ ${f(E.qf, 0)} kPa à ε = ${f(E.ef * 100, 1)} %${m === 2 ? `, Δu = ${f(E.uf, 1)} kPa` : ''}. ${L.length} lectures inscrites.`;
    }
    ESSAIS.push({
      k: 'triaxial', t: 'Essai triaxial UU, CU, CD', ch: [6], norme: 'NF P 94-070 / NF P 94-074', famille: 'Résistance au cisaillement', lab: 'mohr',
      d: 'Cellule triaxiale : saturation (B de Skempton), consolidation, cisaillement à vitesse contrôlée, cercles de Mohr totaux et effectifs, c<sub>u</sub>, c\', φ\', plan de Lambe.',
      ico: '<rect x="20" y="10" width="40" height="48" rx="3" stroke-width="1.6"/><rect x="32" y="22" width="16" height="28" fill="currentColor" fill-opacity=".25" stroke-width="1.4"/><path d="M40 2v20" stroke-width="2.4"/><path d="M60 50h14" stroke-width="1.2"/>',
      solTxt: (T) => `argile saturée ${T.oc ? 'surconsolidée' : 'normalement consolidée'}, carottier à paroi mince`,
      prep: {
        but: '<p>Mesurer la résistance au cisaillement d\'un sol fin saturé <b>dans les conditions de drainage du projet</b> : à court terme (UU → c<sub>u</sub>, stabilité d\'un remblai juste après sa construction sur la vase du fil rouge) et à long terme (CD, ou CU avec mesure de u → c\', φ\', stabilité en fin de consolidation). Le CU donne aussi la croissance de c<sub>u</sub> avec la consolidation, qui permet de phaser la montée d\'un remblai.</p>',
        principe: '<p>Une éprouvette cylindrique, dans une membrane étanche, est placée dans une cellule remplie d\'eau (cours, § 552). La pression de l\'eau applique une contrainte isotrope σ<sub>3</sub> ; un piston ajoute le déviateur q = σ<sub>1</sub> − σ<sub>3</sub> = F/A. On contrôle le drainage : pendant la consolidation (C) ou non (U), puis pendant le cisaillement (D drainé : on mesure ΔV ; U non drainé : on mesure u). Il n\'y a pas de rotation des plans principaux et le plan de rupture est libre.</p><p>À la rupture (déviateur maximal), chaque éprouvette donne un cercle de Mohr de σ<sub>3</sub> à σ<sub>1</sub>. En effectives, σ\' = σ − u : le cercle effectif a le même diamètre, translaté de u. L\'enveloppe tangente aux cercles donne c<sub>u</sub> (UU, φ<sub>u</sub> = 0), C<sub>cu</sub>, φ<sub>cu</sub> (CU totales) ou c\', φ\' (CD, CU effectives).</p>',
        grandeurs: [['σ<sub>3</sub>', 'pression de confinement nette (cellule − contre-pression)', 'kPa', 1], ['B', 'coefficient de Skempton Δu/Δσ<sub>3</sub> (saturation)', '—', 1], ['ΔV<sub>c</sub>, t<sub>50</sub>', 'volume expulsé et temps de 50 % de consolidation', 'cm³, min', 1], ['ΔH, F', 'raccourcissement et force du piston', 'mm, N', 1], ['Δu ou ΔV', 'surpression (non drainé) ou volume expulsé (drainé)', 'kPa, cm³', 1], ['ε, A', 'déformation axiale ΔH/H<sub>c</sub>, section corrigée', '%, mm²'], ['q', 'déviateur F/A ; q<sub>max</sub> à la rupture', 'kPa'], ['c<sub>u</sub> ; c\', φ\'', 'cohésion non drainée ; paramètres effectifs', 'kPa, °']],
        schema: () => triScene({ mont: 1, eau: 1, mode: 2, F: 1 }),
        materiel: ['cellule triaxiale (embase, cylindre transparent, chapeau, piston) et système de pression de cellule ;', 'contrôleur de contre-pression et burette ou contrôleur de volume (ΔV) ;', 'capteur de pression interstitielle relié à la base de l\'éprouvette ;', 'presse à vitesse de déplacement constante, capteur de force, capteur de déplacement ;', 'membrane en latex, joints toriques (bracelets), pierres poreuses saturées, papier filtre, embouts ;', 'trousse coupante, scie à fil, moule, pied à coulisse, balance, étuve.'],
        echantillon: '<p>Éprouvettes intactes taillées dans un carottier à paroi mince, d\'élancement H/D = 2 à 3 (ici D = 38 mm, H = 76 mm ; Tex-131-E : D ≥ 33 mm, grain le plus gros &lt; D/10). Trois éprouvettes aussi semblables que possible (cours). Le sol prélevé est décomprimé : on le remet sous contraintes avant l\'essai (cours, remarques sur les mesures).</p>',
      },
      sheet: {
        scal: [{ k: 'mode', lab: 'Type (1 UU, 2 CU, 3 CD)', dec: 0 }, { k: 'D', lab: 'Diamètre D', u: 'mm', dec: 1 }, { k: 'H', lab: 'Hauteur H', u: 'mm', dec: 1 }, { k: 'v', lab: 'Vitesse de déformation', u: '%/min', dec: 3 }, { k: 'th', lab: 'Angle du plan de rupture mesuré (sur l\'horizontale)', u: '°', dec: 0 }],
        tabs: [
          { id: 'ep', t: 'Éprouvettes — saturation et consolidation', rowHead: 'Ép.', dyn: true, newRow: () => ({ sc: '', u0: '', B: '', dVc: '', t50: '' }),
            cols: [{ k: 'sc', lab: 'Pression de cellule', u: 'kPa', dec: 0 }, { k: 'u0', lab: 'Contre-pression u<sub>0</sub>', u: 'kPa', dec: 0 }, { k: 'B', lab: 'B', dec: 3 }, { k: 'dVc', lab: 'ΔV<sub>c</sub>', u: 'cm³', dec: 2 }, { k: 't50', lab: 't<sub>50</sub>', u: 'min', dec: 1 },
              { k: 's3', lab: 'σ<sub>3</sub> net', u: 'kPa', dec: 0, calc: (r) => +r.sc - (N_(r.u0) || 0) }] },
          { id: 'cis', t: 'Cisaillement — lectures', dyn: true, newRow: (rows) => ({ e: rows.length ? rows[rows.length - 1].e : 1, dH: '', F: '', u: '', dV: '' }),
            cols: [{ k: 'e', lab: 'Ép.', dec: 0 }, { k: 'dH', lab: 'ΔH', u: 'mm', dec: 2 }, { k: 'F', lab: 'F', u: 'N', dec: 1 }, { k: 'u', lab: 'Δu', u: 'kPa', dec: 1 }, { k: 'dV', lab: 'ΔV', u: 'cm³', dec: 2 },
              { k: 'eps', lab: 'ε', u: '%', dec: 2, calc: (r, d) => { const E = triRow(r, d); return E ? E.eps * 100 : NaN; } },
              { k: 'q', lab: 'q = F/A', u: 'kPa', dec: 1, calc: (r, d) => { const E = triRow(r, d); return E ? E.q : NaN; } }] },
        ],
      },
      blank: () => ({ scal: { mode: '', D: '', H: '', v: '', th: '' }, tabs: { ep: [], cis: [] } }),
      mesInit: (d) => { if (!N_(d.scal.mode)) Object.assign(d.scal, { mode: 2, D: 38, H: 76 }); if (!rowsOf(d, 'ep').length) d.tabs.ep = empty(3, { sc: '', u0: '', B: '', dVc: '', t50: '' }); if (!rowsOf(d, 'cis').length) d.tabs.cis = [1, 2, 3].map((e) => ({ e, dH: '', F: '', u: '', dV: '' })); return d; },
      gen: (R) => C.genTri(R),
      calc: (d) => C.triax(d),
      steps: [
        { t: 'Choisir le type d\'essai',
          faire: 'Choisis le mode selon la question du projet : <b>UU</b> (non consolidé, non drainé, rapide) pour le court terme ; <b>CD</b> (consolidé, drainé, très lent) pour le long terme ; <b>CU</b> avec mesure de u (consolidé, non drainé) pour obtenir à la fois C<sub>cu</sub>, φ<sub>cu</sub> et c\', φ\' plus vite qu\'en CD.',
          pourquoi: 'Un même sol fin a deux résistances : à court terme l\'eau ne sort pas, le sol se déforme à volume constant (contraintes totales) ; à long terme seul le squelette travaille (contraintes effectives) (cours, § 5.4.5).',
          erreur: 'Utiliser c\', φ\' pour la stabilité d\'un remblai juste après sa construction sur une argile saturée (il faut c<sub>u</sub>).',
          acts: ['uu', 'cd', 'cu'].map((id, j) => ({ id, lab: ['UU', 'CD', 'CU + u'][j], pri: false, count: false, en: (c) => !N_(c.d.scal.mode), run: (c) => { const m = [1, 3, 2][j]; c.d.scal.mode = m; return { h: `Essai <b>${MD[m]}</b> retenu (inscrit : type ${m}). ${m === 1 ? 'Drainage fermé du début à la fin : pas de saturation par contre-pression ni de consolidation.' : m === 2 ? 'Consolidation drainée, puis cisaillement drainage fermé avec mesure de Δu.' : 'Drainage ouvert du début à la fin, cisaillement très lent : u reste nulle.'}`, c: 'ok' }; } })),
          done: (c) => !!MD[N_(c.d.scal.mode)],
          scene: () => triScene({ mode: 2 }) },
        { t: 'Tailler et monter l\'éprouvette',
          faire: 'Taille l\'éprouvette (D = 38 mm, H = 76 mm), pèse-la et mesure-la. Sur l\'embase : pierre poreuse saturée, papier filtre, éprouvette, papier filtre, pierre, chapeau. Enfile la membrane avec le tendeur, serre-la par des joints toriques en haut et en bas, monte le cylindre et remplis la cellule d\'eau désaérée.',
          pourquoi: 'L\'élancement de 2 évite que le frottement des embouts gêne le plan de rupture. La membrane sépare l\'eau de la cellule (qui donne σ<sub>3</sub>) de l\'eau des pores (u).',
          erreur: 'Une membrane percée ou mal serrée : l\'eau de la cellule entre dans l\'éprouvette, u = σ<sub>3</sub> et l\'essai est perdu.',
          acts: [{ id: 'mont', lab: 'Monter l\'éprouvette', max: 1, run: (c) => { Object.assign(c.d.scal, { D: c.T.D, H: c.T.H }); return { h: `D = ${c.T.D} mm, H = ${c.T.H} mm (H/D = 2), inscrits. Membrane et joints en place, cellule remplie.`, anim: 1 }; } }],
          scene: (c) => triScene({ mode: N_(c.d.scal.mode), mont: c.n('mont'), eau: c.n('mont') }) },
        { t: 'Saturer : contre-pression et coefficient B',
          faire: 'CU et CD seulement. Monte ensemble la pression de cellule et la contre-pression (paliers de 100 kPa, cellule toujours un peu au-dessus) pour dissoudre l\'air. Puis vérifie la saturation : drainage fermé, augmente σ<sub>3</sub> de Δσ<sub>3</sub> = 50 kPa et lis Δu : B = Δu/Δσ<sub>3</sub>. Recommence jusqu\'à <b>B ≥ 0,95</b>.',
          pourquoi: 'Dans un sol saturé, l\'eau prend toute la variation de σ<sub>3</sub> (Δu = Δσ<sub>3</sub>). Si B &lt; 1, il reste de l\'air : les u mesurées en CU et les ΔV en CD sont faussées.',
          erreur: 'Monter la contre-pression au-dessus de la pression de cellule : contrainte effective négative, l\'éprouvette gonfle.',
          acts: [{ id: 'sat', lab: 'Contre-pression +100 kPa', pri: false, en: (c) => N_(c.d.scal.mode) > 1 && !(c.v.B >= 0.95) && !c.v.satOk, run: (c) => { c.v.u0 = (c.v.u0 || 0) + 100; c.v.satOk = 1; return `Contre-pression u<sub>0</sub> = ${c.v.u0} kPa, cellule ${c.v.u0 + 10} kPa. Attends l'équilibre puis mesure B.`; } },
            { id: 'B', lab: 'Mesurer B', en: (c) => N_(c.d.scal.mode) > 1 && c.v.satOk && !(c.v.B >= 0.95), run: (c) => { const B = Math.round(Math.min(0.995, C.triB(c.T, c.v.u0) + c.R.n(0, 0.006)) * 1000) / 1000; c.v.B = B; c.v.satOk = 0; return { h: `Δσ<sub>3</sub> = 50 kPa → Δu = ${f(B * 50, 1)} kPa : <b>B = ${f(B, 3)}</b>. ${B >= 0.95 ? 'Saturation acceptée (B ≥ 0,95).' : 'Insuffisant : monte encore la contre-pression.'}`, c: B >= 0.95 ? 'ok' : 'warn' }; } }],
          done: (c) => N_(c.d.scal.mode) === 1 || c.v.B >= 0.95,
          state: (c) => (N_(c.d.scal.mode) === 1 ? 'Essai UU : pas de saturation par contre-pression, passe à l\'étape suivante.' : `u<sub>0</sub> = ${c.v.u0 || 0} kPa ; dernier B = ${c.v.B ? f(c.v.B, 3) : '—'}.`),
          scene: (c) => triScene({ mode: N_(c.d.scal.mode), mont: 1, eau: 1, s3: c.v.u0 ? c.v.u0 + 10 : undefined, r2: c.v.B ? `B = ${f(c.v.B, 3)}` : undefined }) },
        { t: 'Consolider (CU, CD) ou appliquer σ<sub>3</sub> (UU)',
          faire: 'CU, CD : porte la cellule à σ<sub>3</sub> + u<sub>0</sub> (ici σ<sub>3</sub> net = 100 kPa pour l\'éprouvette 1), ouvre le drainage et lis le volume expulsé à la burette à 0,1 – 0,25 – 0,5 – 1 – 2 – 4 – 8 – 15 – 30 min… jusqu\'à la stabilisation ; note t<sub>50</sub> sur la courbe ΔV–log t. UU : applique σ<sub>3</sub> drainage fermé, sans attendre.',
          pourquoi: 'La consolidation amène le sol sous la contrainte effective voulue (σ\'<sub>3</sub> = σ<sub>3</sub>). t<sub>50</sub> mesure la vitesse de drainage et fixe la vitesse de cisaillement.',
          erreur: 'Cisailler avant la fin de la consolidation : la contrainte effective n\'est pas celle annoncée.',
          acts: [{ id: 'cons', lab: 'Consolider / confiner', max: 1, run: (c) => {
            const m = N_(c.d.scal.mode), s3 = C.TS3[m][0];
            if (m === 1) { c.d.tabs.ep.push({ sc: s3, u0: '', B: '', dVc: '', t50: '' }); c.v.s3 = s3; return { h: `σ<sub>3</sub> = ${s3} kPa appliquée, drainage fermé : l'eau reprend σ<sub>3</sub>, rien ne bouge (cours, § 5521).`, anim: 1 }; }
            const cs = C.triCons(c.T, s3, c.R); c.d.tabs.ep.push({ sc: s3 + c.v.u0, u0: c.v.u0, B: c.v.B, dVc: cs.dVc, t50: cs.t50 }); c.v.s3 = s3 + c.v.u0;
            return { h: `Cellule ${s3 + c.v.u0} kPa (σ<sub>3</sub> net = ${s3} kPa). Volume expulsé : ${[0.25, 1, 4, 15, 60].map((t) => `${f(t, 2)} min : ${f(cs.dVc * Math.min(1, 0.5 * Math.sqrt(t / cs.t50)), 2)} cm³`).join(' ; ')} ; stabilisé à <b>ΔV<sub>c</sub> = ${f(cs.dVc, 2)} cm³</b>, <b>t<sub>50</sub> = ${f(cs.t50, 1)} min</b> (inscrits).`, anim: 1 };
          } }],
          scene: (c) => triScene({ mode: N_(c.d.scal.mode), mont: 1, eau: 1, s3: c.v.s3, r2: c.n('cons') && N_(c.d.scal.mode) === 3 ? `${f(c.d.tabs.ep[0].dVc, 2)} cm³` : undefined }) },
        { t: 'Régler la vitesse et cisailler l\'éprouvette 1',
          faire: 'UU : environ 1 %/min de la hauteur (cours, diapo p. 46 : 1 mm/min). CU : assez lent pour que u s\'égalise dans l\'éprouvette, v ≤ ε<sub>f</sub>/(10 t<sub>50</sub>) avec ε<sub>f</sub> ≈ 4 % (Tex-131-E). CD : encore plus lent pour que u reste nulle (ici 5 fois moins que le critère CU, valeur usuelle de l\'appli). Lance la presse et lis F, ΔH et Δu (CU) ou ΔV (CD) jusqu\'au pic de q, ou jusqu\'à 15 % s\'il n\'y en a pas.',
          pourquoi: 'En non drainé, u n\'est mesurée qu\'à la base : si l\'on va trop vite elle n\'est pas égale à u au milieu de l\'éprouvette. En drainé, une vitesse trop grande crée des surpressions qui faussent σ\'.',
          erreur: 'Cisailler un CD à 1 %/min : l\'essai devient en partie non drainé.',
          acts: [{ id: 'vr', lab: '1 %/min', pri: false, count: false, en: (c) => !c.v.sh, run: (c) => { c.d.scal.v = 1; return N_(c.d.scal.mode) === 1 ? { h: 'v = 1 %/min (0,76 mm/min) : vitesse du cours pour un essai non drainé rapide.', c: 'ok' } : { h: `v = 1 %/min : beaucoup trop rapide pour un essai ${MD[N_(c.d.scal.mode)]} (t<sub>50</sub> = ${f(c.d.tabs.ep[0].t50, 1)} min).`, c: 'warn' }; } },
            { id: 'vl', lab: 'Vitesse déduite de t<sub>50</sub>', pri: false, count: false, en: (c) => !c.v.sh && N_(c.d.scal.mode) > 1, run: (c) => { const m = N_(c.d.scal.mode), t = c.d.tabs.ep[0].t50, v = m === 2 ? C.vCU(t) : C.vCD(t); c.d.scal.v = Math.floor(v * 1000) / 1000; return { h: `${m === 2 ? `v ≤ 4 %/(10 × ${f(t, 1)} min) = ${f(v, 3)} %/min` : `v ≤ 4 %/(50 × ${f(t, 1)} min) = ${f(v, 4)} %/min`} → réglée à <b>${f(c.d.scal.v, 3)} %/min</b> : 15 % en ${f(15 / c.d.scal.v / 60, 1)} h.`, c: 'ok' }; } },
            { id: 'cis', lab: 'Cisailler', en: (c) => !c.v.sh && N_(c.d.scal.v) > 0, run: (c) => {
              const m = N_(c.d.scal.mode), L = C.triShear(c.T, m, C.TS3[m][0], c.d.tabs.ep[0].dVc || 0, +c.d.scal.v, c.R);
              L.forEach((r) => c.d.tabs.cis.push(Object.assign({ e: 1 }, r))); c.v.sh = 1; c.v.last = L[L.length - 1];
              const E = C.triax(c.d).E[0];
              return { h: `Cisaillement terminé : ${L.length} lectures inscrites. q<sub>max</sub> ≈ ${f(E.qf, 0)} kPa à ε = ${f(E.ef * 100, 1)} %${E.net ? ' (pic net)' : ' (palier sans pic net)'}${m === 2 ? `, Δu = ${f(E.uf, 1)} kPa à la rupture` : ''}.`, c: 'ok', anim: 1 };
            } }],
          done: (c) => !!c.v.sh,
          scene: (c) => { const L = c.v.last, m = N_(c.d.scal.mode), E = c.v.sh ? C.triax(c.d).E[0] : null; return triScene({ mode: m, mont: 1, eau: 1, F: 1, s3: c.v.s3, eps: E ? E.L[E.L.length - 1].eps : undefined, q: E ? E.L[E.L.length - 1].q : undefined, r2: L ? (m === 3 ? `${f(L.dV, 2)} cm³` : m === 2 ? `Δu ${f(L.u, 1)} kPa` : undefined) : undefined }); } },
        { t: 'Éprouvettes 2 et 3',
          faire: 'Recommence montage, saturation, consolidation et cisaillement sur deux autres éprouvettes, sous σ<sub>3</sub> nets plus forts (UU : 200 et 300 kPa ; CU, CD : 200 et 400 kPa), à la même vitesse.',
          pourquoi: 'Trois cercles sont nécessaires pour tracer l\'enveloppe et contrôler qu\'elle leur est bien tangente.',
          erreur: 'Choisir des σ<sub>3</sub> trop proches : les cercles se recouvrent et φ est mal défini.',
          acts: [{ id: 'next', lab: 'Essai complet suivant', max: 2, run: (c) => ({ h: triOne(c, c.d.tabs.ep.length), c: 'ok', anim: 1 }) }],
          done: (c) => (c.d.tabs.ep || []).length >= 3,
          state: (c) => `Éprouvettes cisaillées : ${(c.d.tabs.ep || []).length}/3.`,
          scene: (c) => { const R = C.triax(c.d), E = R.E && R.E[R.E.length - 1]; return triScene({ mode: N_(c.d.scal.mode), mont: 1, eau: 1, F: 1, s3: c.v.s3, eps: E && E.n ? E.L[E.L.length - 1].eps : undefined, q: E && E.n ? E.L[E.L.length - 1].q : undefined }); } },
        { t: 'Démonter et observer la rupture',
          faire: 'Vide la cellule, retire la membrane, dessine la forme de rupture et mesure au rapporteur l\'angle du plan de rupture sur l\'horizontale. Pèse l\'éprouvette avant et après étuvage (teneur en eau finale).',
          pourquoi: 'Rupture fragile avec plan incliné ou rupture plastique « en tonneau » (cours, diapo p. 47). L\'angle du plan se compare à θ = 45° + φ/2 (cours, G5).',
          erreur: 'Mesurer l\'angle par rapport à la verticale (on obtient 45° − φ/2).',
          acts: [{ id: 'obs', lab: 'Observer', max: 1, run: (c) => {
            const m = N_(c.d.scal.mode), T = c.T, plan = m === 1 ? T.cu >= 45 : T.oc;
            if (!plan) { c.d.scal.th = ''; c.v.rupt = 'tonneau'; return { h: 'Rupture plastique « en tonneau » : l\'éprouvette s\'est renflée sans plan net. Pas d\'angle à mesurer ; q<sub>max</sub> est pris au pic ou à 15 %.', c: 'ok' }; }
            const th = Math.round((m === 1 ? 45 : 45 + T.phi / 2) + c.R.n(0, 1.5)); c.d.scal.th = th; c.v.rupt = 'plan';
            return { h: `Rupture fragile le long d'un plan net incliné de <b>${th}°</b> sur l'horizontale (inscrit).`, c: 'ok' };
          } }],
          scene: (c) => triScene({ mode: N_(c.d.scal.mode), mont: 1, eau: 0, eps: 0.12, rupt: c.v.rupt }) },
      ],
      inputs: (R) => {
        const L = [], E = (R.V || [])[0];
        if (E) {
          const r = E.f, m = R.mode;
          L.push({ k: 'q1', lab: `Déviateur à la rupture, éprouvette 1 (ΔH = ${f(r.dH, 2)} mm)`, u: 'kPa', tol: { rel: 0.01 }, val: E.qf, ref: 'Cours, § 552 (formulaire ch. 6, G10) ; section corrigée (étape ajoutée, géométrie : A = volume/hauteur)',
            how: [`H_c = H\\,(1 - \\varepsilon_{vc}/3) = ${k(R.H, 1)}\\times(1 - ${k(E.evc, 4)}/3) = ${k(E.Hc, 2)}\\ \\text{mm} ;\\quad A_c = \\dfrac{V_0\\,(1-\\varepsilon_{vc})}{H_c} = ${k(E.Ac, 1)}\\ \\text{mm}^2`, `\\varepsilon = \\dfrac{\\Delta H}{H_c} = \\dfrac{${k(r.dH, 2)}}{${k(E.Hc, 2)}} = ${k(r.eps, 4)}`,
              m === 3 ? `A = A_c\\,\\dfrac{1-\\varepsilon_v}{1-\\varepsilon} = ${k(E.Ac, 1)}\\times\\dfrac{1 - ${k(r.ev, 4)}}{1 - ${k(r.eps, 4)}} = ${k(r.A, 1)}\\ \\text{mm}^2` : `A = \\dfrac{A_c}{1-\\varepsilon} = \\dfrac{${k(E.Ac, 1)}}{1 - ${k(r.eps, 4)}} = ${k(r.A, 1)}\\ \\text{mm}^2\\quad(\\text{volume constant})`,
              `q = \\sigma_1 - \\sigma_3 = \\dfrac{F}{A} = \\dfrac{${k(r.F, 1)}}{${k(r.A, 1)}}\\times1000 = ${k(r.q, 1)}\\ \\text{kPa}`, `<p>ε<sub>vc</sub> = ΔV<sub>c</sub>/V<sub>0</sub> (nul en UU) ; ${m === 3 ? 'ε<sub>v</sub> = ΔV/V<sub>c</sub> pendant le cisaillement ; ' : ''}rupture = plus grand q lu jusqu'à 15 % (Tex-131-E).</p>`] });
          if (m === 1) L.push({ k: 'cu', lab: 'Cohésion non drainée c<sub>u</sub> (moyenne)', u: 'kPa', tol: { rel: 0.02 }, val: R.cu, ref: 'Cours, § 5521 (formulaire ch. 6, G12)', how: [`c_u = \\dfrac{1}{n}\\sum\\dfrac{(\\sigma_1-\\sigma_3)_r}{2} = \\dfrac{${R.V.map((e) => k(e.qf / 2, 2)).join(' + ')}}{${R.V.length}} = ${k(R.cu, 2)}\\ \\text{kPa}`, '<p>Sol fin saturé non drainé : φ<sub>u</sub> = 0, enveloppe horizontale tangente au sommet des cercles.</p>'] });
          if (m === 2 && E.eff) L.push({ k: 's3e', lab: 'σ\'<sub>3</sub> à la rupture, éprouvette 1', u: 'kPa', tol: { abs: 1 }, val: E.eff[0], ref: 'Cours, § 5522 (G14)', how: [`\\sigma'_3 = \\sigma_3 - \\Delta u_r = ${k(E.s3, 1)} - (${k(E.uf, 1)}) = ${k(E.eff[0], 1)}\\ \\text{kPa} ;\\quad \\sigma'_1 = \\sigma'_3 + q = ${k(E.eff[1], 1)}\\ \\text{kPa}`] });
          if (m === 2) L.push({ k: 'phicu', lab: 'φ<sub>cu</sub> (contraintes totales)', u: '°', tol: { abs: 0.5 }, val: R.ft ? R.ft.phi : NaN, na: 'Il faut deux cercles.', ref: 'Cours, § 5522 ; plan de Lambe (G17)', how: lambeHow(R.ft, R.V.map((e) => e.tot), '') });
          if (m > 1) {
            L.push({ k: 'phi', lab: 'Angle de frottement effectif φ\'', u: '°', tol: { abs: 0.5 }, val: R.phiE, na: 'Il faut deux cercles effectifs.', ref: 'Cours, § 5522-5523, plan de Lambe (G17)', how: lambeHow(R.fe, R.V.filter((e) => e.eff).map((e) => e.eff), "'") });
            L.push({ k: 'c', lab: 'Cohésion effective c\'', u: 'kPa', tol: { abs: 0.2, rel: 0.03 }, tolWhy: 'régression', val: R.cE, na: 'Il faut deux cercles effectifs.', ref: 'Cours, G17', how: R.fe ? [`c' = \\dfrac{t_0}{\\cos\\varphi'} = ${k(R.cE, 2)}\\ \\text{kPa}`] : [] });
            L.push({ k: 'th', lab: 'Inclinaison théorique du plan de rupture θ (sur l\'horizontale)', u: '°', tol: { abs: 0.5 }, val: R.theta, ref: 'Cours, § 5.3 (G5)', how: [`\\theta_r = 45^\\circ + \\dfrac{\\varphi'}{2} = 45 + \\dfrac{${k(R.phiE, 2)}}{2} = ${k(R.theta, 2)}^\\circ`] });
            const t50 = E.t50;
            if (isN(t50)) { const vm = m === 2 ? C.vCU(t50) : C.vCD(t50); L.push({ k: 'vm', lab: `Vitesse maximale (${R.M})`, u: '%/min', tol: { rel: 0.03 }, val: vm, ref: m === 2 ? 'Tex-131-E (ε<sub>f</sub> = 4 %)' : 'Valeur usuelle de l\'appli (5 fois le critère CU)', how: [m === 2 ? `v_{max} = \\dfrac{\\varepsilon_f}{10\\,t_{50}} = \\dfrac{4}{10\\times${k(t50, 1)}} = ${k(vm, 4)}\\ \\%/\\text{min}` : `v_{max} = \\dfrac{\\varepsilon_f}{50\\,t_{50}} = \\dfrac{4}{50\\times${k(t50, 1)}} = ${k(vm, 4)}\\ \\%/\\text{min}`] }); }
          }
        }
        return L;
      },
      interp: (R) => {
        if (!R.V || !R.V.length) return '<p class="empty">Réalise l\'essai (ou saisis tes mesures) pour tracer les courbes.</p>';
        const m = R.mode, lab = (e) => `σ₃ = ${f(e.s3, 0)}`;
        let h = '<h2>Courbes de cisaillement</h2>' + figBox({ type: 'courbe', titre: 'Déviateur q en fonction de ε', x: { titre: 'ε axiale (%)', min: 0 }, y: { titre: 'q (kPa)', min: 0 }, series: R.V.map((e) => ser([{ eps: 0, q: 0 }, ...e.L], (r) => r.eps * 100, (r) => r.q, lab(e))) });
        if (m === 2) h += figBox({ type: 'courbe', titre: 'Surpression Δu en fonction de ε', x: { titre: 'ε axiale (%)', min: 0 }, y: { titre: 'Δu (kPa)' }, series: R.V.map((e) => ser([{ eps: 0, u: 0 }, ...e.L.filter((r) => isN(r.u))], (r) => r.eps * 100, (r) => r.u, lab(e))), horizontales: [{ y: 0 }] });
        if (m === 3) h += figBox({ type: 'courbe', titre: 'Déformation volumique εv (+ : contraction)', x: { titre: 'ε axiale (%)', min: 0 }, y: { titre: 'εv (%)' }, series: R.V.map((e) => ser([{ eps: 0, ev: 0 }, ...e.L], (r) => r.eps * 100, (r) => r.ev * 100, lab(e))), horizontales: [{ y: 0 }] });
        const cer = [...R.V.map((e, i) => ({ s3: e.tot[0], s1: e.tot[1], txt: m === 2 ? '' : `${i + 1}`, effectif: m === 3 })), ...(m === 2 ? R.V.filter((e) => e.eff).map((e, i) => ({ s3: e.eff[0], s1: e.eff[1], txt: `${i + 1}`, effectif: true })) : [])];
        const env = m === 1 ? { c: R.cu, phi: 0, txt: 'τ = cu' } : R.fe && isN(R.phiE) ? { c: Math.max(0, R.cE), phi: R.phiE, txt: "τ' = c' + σ' tan φ'" } : null;
        h += '<h2>Cercles de Mohr à la rupture</h2>' + figBox(Object.assign({ type: 'mohr_sol', unite: 'kPa', cercles: cer }, env ? { enveloppe: env } : {}));
        const ptsT = R.V.map((e) => [(e.tot[0] + e.tot[1]) / 2, (e.tot[1] - e.tot[0]) / 2]), ptsE = m === 2 ? R.V.filter((e) => e.eff).map((e) => [(e.eff[0] + e.eff[1]) / 2, (e.eff[1] - e.eff[0]) / 2]) : [];
        const line = (Lf, P, nom) => { const xs = P.map((p) => p[0]), x1 = Math.max(...xs) * 1.1; return { nom, points: [[0, Lf.F.a], [x1, Lf.F.a + Lf.F.b * x1]], marques: false }; };
        const sr = [{ nom: m === 3 ? "Sommets (s', t)" : 'Sommets, totales', points: ptsT, trait: false }];
        if (R.ft) sr.push(line(R.ft, ptsT, m === 3 ? 'Droite effective' : 'Droite totale'));
        if (ptsE.length) { sr.push({ nom: "Sommets, effectives (s', t)", points: ptsE, trait: false }); if (R.fe) sr.push(line(R.fe, ptsE, 'Droite effective')); }
        h += '<h2>Plan de Lambe s–t</h2>' + figBox({ type: 'courbe', titre: 'Sommets des cercles : t = t₀ + s tan θ', x: { titre: 's = (σ1 + σ3)/2 (kPa)', min: 0 }, y: { titre: 't = (σ1 − σ3)/2 (kPa)', min: 0 }, series: sr });
        h += `<div class="kvs kvs-c">${m === 1 ? kv('c<sub>u</sub>', f(R.cu, 1), 'kPa') + kv('φ<sub>u</sub> (ajusté)', R.ft ? f(R.ft.phi, 1) : '—', '°') : (m === 2 ? kv('C<sub>cu</sub>', R.ft ? f(R.ft.c, 1) : '—', 'kPa') + kv('φ<sub>cu</sub>', R.ft ? f(R.ft.phi, 1) : '—', '°') : '') + kv("c'", f(R.cE, 1), 'kPa') + kv("φ'", f(R.phiE, 1), '°')}</div>`;
        const o = [];
        if (m === 1) o.push(`c<sub>u</sub> = ${f(R.cu, 1)} kPa, φ<sub>u</sub> = 0 : paramètre de <b>court terme</b>, en contraintes totales (cours, § 5521). C'est lui qui dit si le remblai du fil rouge peut être monté d'un seul coup sur la vase. c<sub>u</sub> dépend de la compacité du sol : ce n'est pas une caractéristique intrinsèque.`);
        else {
          o.push(`c' = ${f(R.cE, 1)} kPa, φ' = ${f(R.phiE, 1)}° : paramètres de <b>long terme</b>, en contraintes effectives. ${R.cE < 3 ? 'c\' ≈ 0 : comportement d\'argile normalement consolidée (cours, § 5523).' : 'c\' &gt; 0 : argile surconsolidée (adhésion due à la préconsolidation).'}`);
          if (m === 2) { const neg = R.V.some((e) => e.uf < 0); o.push(`${neg ? 'Δu négative pour au moins une éprouvette : le sol tend à se dilater (surconsolidé) ; ' : 'Δu positive partout : le sol tend à se contracter (normalement consolidé) ; '}cercles effectifs décalés de Δu par rapport aux cercles totaux, même diamètre (cours, § 5522). C<sub>cu</sub>, φ<sub>cu</sub> (totales) sont un intermédiaire ; ce sont c', φ' qu'on utilise.`); }
          o.push(`Plan de rupture prévu à θ = 45° + φ'/2 = ${f(R.theta, 1)}° sur l'horizontale${isN(R.th) ? ` ; mesuré ${f(R.th, 0)}°` : ''}.`);
        }
        return h + obs(o);
      },
      checks: (R) => {
        const L = [], m = R.mode, V = R.V || [];
        if (isN(R.D) && isN(R.H)) { const el = R.H / R.D; L.push(ck(el >= 2 - 1e-9 && el <= 3 ? 'ok' : 'warn', 'Élancement H/D entre 2 et 3', `H/D = ${f(el, 2)} (Tex-131-E : 2 à 3, 2 recommandé ; D = ${f(R.D, 1)} mm ≥ 33 mm). Plus trapue, l'éprouvette est gênée par le frottement des embouts et q<sub>max</sub> est surestimé.`)); }
        if (m > 1) { const bad = V.filter((e) => !(e.B >= 0.95)); L.push(ck(V.length && !bad.length ? 'ok' : 'ko', 'Saturation : B ≥ 0,95', bad.length ? `Éprouvette(s) ${bad.map((e) => e.k + 1).join(', ')} : B = ${bad.map((e) => (isN(e.B) ? f(e.B, 3) : '—')).join(', ')} &lt; 0,95 (Tex-131-E) : air résiduel, Δu ou ΔV faux. Monter la contre-pression.` : `B = ${V.map((e) => f(e.B, 3)).join(' ; ')} : sol saturé, Δu = Δσ<sub>3</sub>.`)); }
        else L.push(ck('na', 'Saturation : B ≥ 0,95', 'Essai UU : pas de saturation par contre-pression ; on cisaille le sol tel qu\'il a été prélevé.'));
        if (isN(R.v)) {
          if (m === 1) L.push(ck(R.v >= 0.5 && R.v <= 2 ? 'ok' : 'warn', 'Vitesse (UU)', `v = ${f(R.v, 3)} %/min ; cours : environ 1 %/min (1 mm/min) pour un essai non drainé ; fourchette de 0,5 à 2 %/min en compression simple (ASTM D2166).`));
          else { const t = V[0] && V[0].t50, vm = isN(t) ? (m === 2 ? C.vCU(t) : C.vCD(t)) : NaN; L.push(ck(!isN(vm) ? 'na' : R.v <= vm * 1.001 ? 'ok' : 'ko', `Vitesse compatible avec le drainage (${R.M})`, isN(vm) ? `v = ${f(R.v, 4)} %/min pour v<sub>max</sub> = ${f(vm, 4)} %/min (${m === 2 ? 'ε<sub>f</sub>/(10 t<sub>50</sub>), Tex-131-E' : 'ε<sub>f</sub>/(50 t<sub>50</sub>), valeur usuelle de l\'appli'}). ${R.v <= vm * 1.001 ? 'Vitesse correcte.' : m === 2 ? 'Trop rapide : u mesurée à la base n\'est pas représentative, φ\' faussé.' : 'Trop rapide : des surpressions apparaissent, σ\' est inférieure à σ<sub>3</sub>.'}` : 't<sub>50</sub> non renseigné.')); }
        }
        if (m === 3) { const bad = V.filter((e) => e.dumax > 0.05 * e.s3); L.push(ck(V.some((e) => isN(e.dumax) && e.dumax > 0) ? (bad.length ? 'ko' : 'ok') : 'na', 'Dissipation : Δu ≈ 0 pendant le CD', `Surpression maximale à la base : ${V.map((e) => (isN(e.dumax) ? f(e.dumax, 1) : '—')).join(' ; ')} kPa. Seuil de l'appli (valeur usuelle) : 5 % de σ<sub>3</sub>. ${bad.length ? 'Dépassé : l\'essai n\'est pas drainé, ralentir.' : 'u reste pratiquement nulle : σ\' = σ (cours, § 5523).'}`)); }
        if (m === 2 && V.length) { const u = V.map((e) => e.uf); L.push(ck('ok', 'Signe de Δu à la rupture', `Δu<sub>r</sub> = ${u.map((x) => f(x, 1)).join(' ; ')} kPa. Positive : sol contractant (normalement consolidé) ; négative : sol dilatant (surconsolidé, faibles σ<sub>3</sub>). ${u.some((x) => x < 0) && u.some((x) => x > 0) ? 'Passage du négatif au positif quand σ<sub>3</sub> augmente : surconsolidation décroissante, cohérent.' : ''}`)); }
        if (m === 1 && V.length >= 2) { const q = V.map((e) => e.qf), mn = Math.min(...q), mx = Math.max(...q), mo = q.reduce((a, b) => a + b, 0) / q.length; L.push(ck((mx - mn) / mo <= 0.1 ? 'ok' : 'warn', 'Cercles UU de même diamètre', `Diamètres ${q.map((x) => f(x, 0)).join(' ; ')} kPa, écart ${f(((mx - mn) / mo) * 100, 1)} % (seuil de l'appli : 10 %, valeur usuelle). Sol saturé non drainé : l'accroissement de σ<sub>3</sub> est repris par l'eau, même cercle effectif (cours, § 5521)${R.ft ? ` ; φ<sub>u</sub> ajusté = ${f(R.ft.phi, 1)}°` : ''}.`)); }
        const Lf = m === 1 ? null : R.fe;
        if (Lf && V.length >= 3) { const e = Math.max(...Lf.F.res.map(Math.abs)), tm = Lf.F.my; L.push(ck(e <= 0.03 * tm ? 'ok' : e <= 0.06 * tm ? 'warn' : 'ko', 'Enveloppe tangente aux cercles', `Écart maximal d'un sommet à la droite de Lambe : ${f(e, 1)} kPa (${f((e / tm) * 100, 1)} % de t moyen ; seuil de l'appli 3 %). ${e <= 0.03 * tm ? 'La droite est tangente aux trois cercles.' : 'Un cercle s\'écarte : éprouvette différente, rupture mal choisie ou enveloppe courbe.'}`)); }
        if (Lf && isN(R.phiE)) { const errs = V.filter((e) => e.eff).map((e) => Math.abs(C.s1f(e.eff[0], R.cE, R.phiE) - e.eff[1]) / e.eff[1]); const mx = Math.max(...errs); L.push(ck(mx <= 0.05 ? 'ok' : 'warn', 'Relation σ\'<sub>1</sub>–σ\'<sub>3</sub> du cours', `σ'<sub>1</sub> recalculé par σ'<sub>3</sub> tan²(45° + φ'/2) + 2c' tan(45° + φ'/2) (cours, G6) : écart maximal ${f(mx * 100, 1)} % avec les mesures (seuil de l'appli 5 %).`)); }
        if (V.length) { const pe = V.filter((e) => !e.net); L.push(ck('ok', 'Critère de rupture', pe.length ? `Éprouvette(s) ${pe.map((e) => e.k + 1).join(', ')} sans pic net (palier) : q<sub>max</sub> est le plus grand q lu jusqu'à 15 % (Tex-131-E).${pe.length < V.length ? ' Les autres ont un pic net.' : ''}` : 'Toutes les éprouvettes ont un pic net de q avant 15 %.')); }
        if (m > 1 && isN(R.cE)) L.push(ck(R.cE >= -5 ? 'ok' : 'warn', 'Cohésion effective possible', `c' = ${f(R.cE, 1)} kPa${R.cE < 0 ? ' : légèrement négative, à lire c\' = 0 (dispersion des cercles)' : ''}${R.cE < -5 ? ' : négative, impossible ; cercles mal choisis ou enveloppe courbe' : ''}.`));
        if (isN(R.th) && isN(R.theta)) L.push(ck(Math.abs(R.th - R.theta) <= 5 ? 'ok' : 'warn', 'Plan de rupture observé', `Mesuré ${f(R.th, 0)}°, prévu ${f(R.theta, 1)}° (45° + φ/2, cours G5) ; tolérance de lecture de l'appli : 5°.`));
        return L;
      },
      comprendre: {
        points: ['UU : non consolidé, non drainé, rapide → c<sub>u</sub> (court terme, totales) ; CD : consolidé, drainé, lent → c\', φ\' (long terme) ; CU + u : consolidé, non drainé → C<sub>cu</sub>, φ<sub>cu</sub> et c\', φ\'.', 'q = σ<sub>1</sub> − σ<sub>3</sub> = F/A, avec la section corrigée A = A<sub>c</sub>/(1 − ε) à volume constant.', 'σ\' = σ − u et τ\' = τ : le cercle effectif a le même diamètre que le cercle total, décalé de u.', 'Un sol saturé non drainé donne des cercles UU de même diamètre : φ<sub>u</sub> = 0, c<sub>u</sub> = (σ<sub>1</sub> − σ<sub>3</sub>)/2.', 'B ≥ 0,95 garantit que l\'eau reprend toute variation de σ<sub>3</sub> : condition pour que u et ΔV aient un sens.', 'La vitesse dépend du drainage : t<sub>50</sub> de la consolidation la fixe en CU et en CD.', 'Argile NC : Δu &gt; 0 et c\' = 0 ; argile surconsolidée : Δu &lt; 0 aux faibles σ<sub>3</sub> et c\' &gt; 0.', 'Le plan de Lambe (s, t) donne sin φ\' = tan θ et c\' = t<sub>0</sub>/cos φ\'.'],
        erreurs: [['Retrancher u au déviateur', 'Cercle effectif de diamètre faux : φ\' complètement faux (le décalage porte sur σ<sub>1</sub> et σ<sub>3</sub>, pas sur q).'], ['B &lt; 0,95 en CU', 'Δu sous-estimée : σ\' surestimée, cercles effectifs trop à droite ; φ\' sous-estimé et c\' faussé.'], ['CD cisaillé trop vite', 'Surpressions positives (NC) : σ\' plus faible, q<sub>max</sub> et φ\' sous-estimés.'], ['Section non corrigée', 'q surestimé de 10 à 15 % aux grandes déformations.'], ['Utiliser c\', φ\' à court terme sur une argile saturée', 'Stabilité d\'un remblai neuf largement surestimée : il faut c<sub>u</sub>.']],
        oral: [['Pourquoi l\'essai UU donne-t-il φ<sub>u</sub> = 0 sur une argile saturée ?', 'Drainage fermé : tout accroissement de σ<sub>3</sub> est repris par l\'eau (Δu = Δσ<sub>3</sub>) ; la contrainte effective, donc la résistance, ne change pas ; les cercles totaux ont le même diamètre (cours, § 5521).'], ['CU : σ<sub>3</sub> = 200 kPa, σ<sub>1r</sub> = 350 kPa, u = 80 kPa. Cercle effectif ?', 'σ\'<sub>3</sub> = 120 kPa, σ\'<sub>1</sub> = 270 kPa, diamètre 150 kPa inchangé (cours, STOP du § 5522).'], ['À quoi sert la contre-pression ?', 'À dissoudre l\'air des pores et des circuits pour saturer l\'éprouvette sans changer sa contrainte effective (la cellule monte avec elle) ; on le vérifie par B.'], ['Pourquoi le CU est-il plus économique que le CD ?', 'Le cisaillement non drainé peut être beaucoup plus rapide ; la mesure de u donne quand même les contraintes effectives.']],
        quiz: [
          { q: 'Pour vérifier la stabilité d\'un remblai juste après sa construction sur une argile saturée, quel essai ?', c: ['CD', 'UU (ou compression simple, scissomètre)', 'CU sans mesure de u', 'Boîte rapide sur sable'], b: 1, x: 'Court terme : l\'eau n\'a pas le temps de sortir, on utilise c<sub>u</sub> en contraintes totales (cours, STOP du § 5.4.5).' },
          { q: 'Trois essais UU à 100, 200, 300 kPa donnent q<sub>max</sub> = 82, 80, 84 kPa. c<sub>u</sub> ?', c: ['82 kPa', '41 kPa', '164 kPa', 'impossible sans u'], b: 1, x: 'c<sub>u</sub> = moyenne de q/2 = 41 kPa ; φ<sub>u</sub> = 0.' },
          { q: 'B mesuré = 0,82. Que fais-tu ?', c: ['Je cisaille', 'J\'augmente la contre-pression et je remesure B', 'Je diminue la pression de cellule', 'Je passe en UU'], b: 1, x: 'B &lt; 0,95 : sol non saturé ; on monte la contre-pression (avec la cellule) jusqu\'à B ≥ 0,95.' },
          { q: 'En CU sur argile normalement consolidée, Δu à la rupture est…', c: ['positive', 'négative', 'nulle', 'égale à σ<sub>3</sub>'], b: 0, x: 'Une argile NC tend à se contracter ; volume bloqué → u augmente.' },
          { q: 'φ\' = 26°. Inclinaison du plan de rupture sur l\'horizontale ?', c: ['45°', '58°', '32°', '26°'], b: 1, x: 'θ = 45° + φ\'/2 = 58° par rapport au plan principal majeur, horizontal (cours, G5).' },
        ],
      },
      sources: [COURS('§ 552 « Essai triaxial » (5521 UU, 5522 CU, 5523 CD, bilan), § 5.3 (G5, G6), plans de Lambe et de Cambridge'), S.tex, S.a2166],
    });
    function triRow(r, d) {
      const S = d.scal, D = N_(S.D), H = N_(S.H), m = Math.round(N_(S.mode)), p = (d.tabs.ep || [])[N_(r.e) - 1];
      if (!(D > 0 && H > 0) || !p) return null;
      const V0 = (Math.PI * D * D / 4) * H, evc = m === 1 || !isN(N_(p.dVc)) ? 0 : (N_(p.dVc) * 1000) / V0, Hc = H * (1 - evc / 3), Ac = (V0 * (1 - evc)) / Hc;
      const eps = N_(r.dH) / Hc, ev = m === 3 && isN(N_(r.dV)) ? (N_(r.dV) * 1000) / (V0 * (1 - evc)) : 0, A = (Ac * (1 - ev)) / (1 - eps);
      return { eps, q: (N_(r.F) / A) * 1000 };
    }

    // ================================================================ 3. compression simple
    function pressScene(o) {
      const e = Math.min(0.15, o.eps || 0), Hs = 96 * (1 - e), top = 170 - Hs, b = o.rupt === 'tonneau' ? 10 : 3 * e / 0.15;
      let g = `<path d="M60 194h240M80 194V20M280 194V20M74 20h212" stroke-width="2"/><rect x="130" y="170" width="100" height="10" stroke-width="1.4"/><rect x="134" y="180" width="92" height="14" stroke-width="1.2"/>${T_(180, 191, 'plateau mobile ↑', { a: 'middle', s: 9 })}`;
      g += `<path d="M180 20v14" stroke-width="2"/><ellipse cx="180" cy="${top - 30}" rx="16" ry="12" stroke-width="1.6"/>${T_(204, top - 26, 'anneau', { s: 9.5 })}<path d="M180 ${top - 18}v8M140 ${top - 10}h80" stroke-width="2"/>`;
      if (o.ep) { g += `<path d="M160 170Q${160 - b} ${(170 + top) / 2} 160 ${top}H200Q${200 + b} ${(170 + top) / 2} 200 170Z" fill="currentColor" fill-opacity=".22" stroke-width="1.7"/>`; if (o.rupt === 'plan') g += `<path d="M159 ${170 - 0.2 * Hs}L201 ${top + 0.22 * Hs}" stroke-width="1.6"/>`; }
      g += `<g class="${o.anim ? 'es-a-shake' : ''}">${X.arrow(110, 186, 110, 160, { sw: 1.4 })}</g>`;
      g += box(4, 34, 'ε', o.eps !== undefined ? `${f(e * 100, 1)} %` : '—', 70) + box(286, 34, 'σ = F/A', o.s !== undefined ? `${f(o.s, 0)} kPa` : '—', 70) + box(286, 84, 'vitesse', o.v ? `${f(o.v, 1)} %/min` : '—', 70);
      return X.svg(g, { lab: 'Presse de compression simple', h: 200 });
    }
    ESSAIS.push({
      k: 'compression-simple', t: 'Compression simple', ch: [6], norme: 'NF P 94-077 (remplacée par NF EN ISO 17892-7)', famille: 'Résistance au cisaillement', lab: null,
      d: 'Éprouvette d\'argile non confinée écrasée à vitesse constante : R<sub>c</sub>, c<sub>u</sub> = R<sub>c</sub>/2, déformation et mode de rupture.',
      ico: '<path d="M8 6h64M8 58h64" stroke-width="2"/><rect x="30" y="14" width="20" height="36" fill="currentColor" fill-opacity=".25" stroke-width="1.6"/><path d="M30 44L50 22" stroke-width="1.4"/><path d="M40 8v4" stroke-width="2"/>',
      solTxt: (T) => `argile saturée ${T.stiff ? 'ferme' : 'molle'}, éprouvette intacte`,
      prep: {
        but: '<p>Obtenir vite et à faible coût la <b>cohésion non drainée</b> c<sub>u</sub> d\'une argile saturée (court terme) : stabilité d\'un remblai ou d\'une fouille juste après les travaux, portance à court terme d\'une fondation. C\'est une variante de l\'essai UU (cours, § 5521).</p>',
        principe: '<p>Cellule ouverte (σ<sub>3</sub> = 0), drainage de fait fermé (essai rapide) : on écrase l\'éprouvette par σ<sub>1</sub> = F/A jusqu\'à la rupture. La contrainte axiale maximale est la <b>résistance à la compression simple R<sub>c</sub></b>. Le cercle de Mohr à la rupture passe par l\'origine ; avec φ<sub>u</sub> = 0, l\'enveloppe horizontale est tangente à son sommet : <b>c<sub>u</sub> = R<sub>c</sub>/2</b>. Selon la diapo p. 49 du cours, c<sub>u</sub> ainsi obtenue est surestimée d\'environ 15 %, mais reste satisfaisante dans de nombreuses applications.</p><p>Il faut un sol qui se tienne seul : argile saturée intacte. Un sable sec ou un limon non saturé ne donne pas c<sub>u</sub>.</p>',
        grandeurs: [['D, H', 'diamètre et hauteur de l\'éprouvette', 'mm', 1], ['ΔH, F', 'raccourcissement et force', 'mm, N', 1], ['ε', 'déformation axiale ΔH/H', '%'], ['A', 'section corrigée A<sub>0</sub>/(1 − ε)', 'mm²'], ['σ', 'contrainte axiale F/A', 'kPa'], ['R<sub>c</sub>', 'σ maximale (ou à 15 %)', 'kPa'], ['c<sub>u</sub>', 'R<sub>c</sub>/2', 'kPa']],
        schema: () => pressScene({ ep: 1 }),
        materiel: ['presse à vitesse de déplacement constante, plateaux plans ;', 'anneau dynamométrique ou capteur de force ; comparateur ou capteur de déplacement (lecture 0,01 mm) ;', 'trousse coupante, scie à fil, moule de taille, pied à coulisse, balance, chronomètre.'],
        echantillon: '<p>Éprouvette intacte, faces planes et perpendiculaires à l\'axe, d\'<b>élancement H/D = 2</b> (ASTM D2166 : 2 à 2,5 ; D ≥ 30 mm ; plus gros grain &lt; D/10). Elle est taillée et essayée rapidement pour qu\'elle ne sèche pas.</p>',
      },
      sheet: {
        scal: [{ k: 'D', lab: 'Diamètre D', u: 'mm', dec: 1 }, { k: 'H', lab: 'Hauteur H', u: 'mm', dec: 1 }, { k: 'v', lab: 'Vitesse de déformation', u: '%/min', dec: 2 }, { k: 'th', lab: 'Angle du plan de rupture (sur l\'horizontale)', u: '°', dec: 0 }],
        tabs: [{ id: 'lec', t: 'Lectures', dyn: true, newRow: () => ({ dH: '', F: '' }), cols: [{ k: 'dH', lab: 'ΔH', u: 'mm', dec: 2 }, { k: 'F', lab: 'F', u: 'N', dec: 1 },
          { k: 'eps', lab: 'ε', u: '%', dec: 2, calc: (r, d) => (r.dH / d.scal.H) * 100 }, { k: 'A', lab: 'A', u: 'mm²', dec: 0, calc: (r, d) => (Math.PI * d.scal.D ** 2 / 4) / (1 - r.dH / d.scal.H) },
          { k: 's', lab: 'σ = F/A', u: 'kPa', dec: 1, calc: (r, d) => (r.F / ((Math.PI * d.scal.D ** 2 / 4) / (1 - r.dH / d.scal.H))) * 1000 }] }],
      },
      blank: () => ({ scal: { D: '', H: '', v: '', th: '' }, tabs: { lec: [] } }),
      mesInit: (d) => { if (!rowsOf(d, 'lec').length) d.tabs.lec = empty(6, { dH: '', F: '' }); return d; },
      gen: (R) => C.genComp(R),
      calc: (d) => C.comp(d),
      steps: [
        { t: 'Tailler et mesurer l\'éprouvette',
          faire: 'Extrais la carotte, taille une éprouvette cylindrique de D ≈ 38 mm et H ≈ 2D à la trousse coupante et à la scie à fil, dresse les faces. Mesure D (trois mesures sur la hauteur) et H (trois mesures), pèse.',
          pourquoi: 'Avec H/D = 2, le frottement des plateaux ne gêne pas la formation d\'un plan de rupture incliné ; une éprouvette trop trapue paraît plus résistante.',
          erreur: 'Laisser des faces non parallèles : la charge se concentre sur un bord et l\'éprouvette rompt trop tôt.',
          acts: [{ id: 'tai', lab: 'Tailler et mesurer', max: 1, run: (c) => { Object.assign(c.d.scal, { D: c.T.D, H: c.T.H }); return { h: `D = ${f(c.T.D, 1)} mm, H = ${f(c.T.H, 1)} mm : élancement H/D = ${f(c.T.H / c.T.D, 2)} (inscrits).`, anim: 1 }; } }],
          scene: (c) => pressScene({ ep: c.n('tai') }) },
        { t: 'Placer sous la presse et régler la vitesse',
          faire: 'Centre l\'éprouvette sur le plateau, approche jusqu\'au contact (force presque nulle), mets les comparateurs à zéro. Règle la vitesse : environ <b>1 %/min</b> de la hauteur (cours : 1 mm/min en non drainé ; ASTM D2166 : 0,5 à 2 %/min, rupture en 15 min au plus).',
          pourquoi: 'L\'essai doit être assez rapide pour rester non drainé et ne pas laisser sécher l\'éprouvette, assez lent pour lire la courbe. Plus vite, la résistance mesurée augmente (effet de vitesse).',
          erreur: 'Écraser à 5 %/min : R<sub>c</sub> surestimée et pic mal lu.',
          acts: [['v5', 5], ['v05', 0.5], ['v1', 1]].map(([id, v]) => ({ id, lab: `${f(v, 1)} %/min`, pri: false, count: false, run: (c) => { c.d.scal.v = v; return v === 1 ? { h: 'v = 1 %/min (0,76 mm/min) : vitesse usuelle.', c: 'ok' } : v > 2 ? { h: `v = ${f(v, 1)} %/min : au-delà de 2 %/min, la résistance mesurée est surestimée.`, c: 'warn' } : { h: `v = ${f(v, 1)} %/min : admis (0,5 à 2 %/min), mais l'éprouvette risque de sécher si la rupture tarde.`, c: 'ok' }; } })),
          done: (c) => N_(c.d.scal.v) > 0,
          scene: (c) => pressScene({ ep: 1, v: c.d.scal.v }) },
        { t: 'Écraser et lire',
          faire: 'Lance la presse ; lis F et ΔH à 0,25 – 0,5 – 1 – 1,5 – 2 – 3 % … de déformation. Arrête quand la force baisse nettement après le pic, ou à 15 % de déformation s\'il n\'y a pas de pic.',
          pourquoi: 'Le pic donne R<sub>c</sub>. Une argile molle se tasse en tonneau sans pic : on convient de prendre σ à 15 % (ASTM D2166).',
          erreur: 'Oublier de corriger la section : σ surestimée aux grandes déformations, R<sub>c</sub> d\'une argile molle faussée.',
          acts: [{ id: 'ecr', lab: 'Écraser', max: 1, en: (c) => N_(c.d.scal.v) > 0, run: (c) => {
            const L = C.shearComp(c.T, c.d.scal.D, c.d.scal.H, c.d.scal.v, c.R); c.d.tabs.lec = L.slice(); const R = C.comp(c.d);
            return { h: `${L.length} lectures inscrites, arrêt à ε = ${f(R.L[R.L.length - 1].eps * 100, 1)} %. ${R.net ? 'La force a nettement baissé après le pic.' : 'Pas de pic net : on retiendra le maximum lu (critère des 15 %).'} Durée : ${f(R.L[R.L.length - 1].eps * 100 / c.d.scal.v, 1)} min.`, c: 'ok', anim: 1 };
          } }],
          scene: (c) => { const R = c.n('ecr') ? C.comp(c.d) : null, l = R && R.L[R.L.length - 1]; return pressScene({ ep: 1, v: c.d.scal.v, eps: l ? l.eps : undefined, s: l ? l.s : undefined, anim: c.n('ecr') }); } },
        { t: 'Observer la rupture',
          faire: 'Démonte et dessine l\'éprouvette : plan de rupture net (mesure son angle sur l\'horizontale) ou renflement en tonneau. Mets un morceau à l\'étuve pour la teneur en eau.',
          pourquoi: 'Argile ferme : rupture fragile le long d\'un plan à environ 45° + φ<sub>u</sub>/2 ≈ 45° ou un peu plus ; argile molle : rupture plastique en tonneau (cours, diapo p. 47).',
          erreur: 'Mesurer l\'angle par rapport à la verticale.',
          acts: [{ id: 'obs', lab: 'Observer', max: 1, run: (c) => { if (!c.T.stiff) { c.d.scal.th = ''; c.v.rupt = 'tonneau'; return 'Rupture plastique en tonneau : renflement sans plan net.'; } const th = Math.round(c.T.th); c.d.scal.th = th; c.v.rupt = 'plan'; return `Rupture fragile, plan net incliné de <b>${th}°</b> sur l'horizontale (inscrit).`; } }],
          scene: (c) => pressScene({ ep: 1, eps: 0.08, rupt: c.v.rupt }) },
      ],
      inputs: (R) => {
        if (!R.f) return [];
        const r = R.f;
        return [
          { k: 'A', lab: `Section corrigée à la rupture (ε = ${f(r.eps * 100, 2)} %)`, u: 'mm²', tol: { rel: 0.01 }, val: r.A, ref: 'ASTM D2166, § 9.2', how: [`A_0 = \\dfrac{\\pi D^2}{4} = \\dfrac{\\pi\\times${k(R.D, 1)}^2}{4} = ${k(R.A0, 1)}\\ \\text{mm}^2`, `\\varepsilon = \\dfrac{\\Delta H}{H} = \\dfrac{${k(r.dH, 2)}}{${k(R.H, 1)}} = ${k(r.eps, 4)} \\qquad A = \\dfrac{A_0}{1-\\varepsilon} = ${k(r.A, 1)}\\ \\text{mm}^2`] },
          { k: 'Rc', lab: 'Résistance à la compression simple R<sub>c</sub>', u: 'kPa', tol: { rel: 0.01 }, val: R.Rc, ref: 'Cours, § 5521 variante (G13)', how: [`R_c = \\dfrac{F}{A} = \\dfrac{${k(r.F, 1)}}{${k(r.A, 1)}}\\times1000 = ${k(R.Rc, 1)}\\ \\text{kPa}`, `<p>Plus grande σ lue ${R.net ? '(pic)' : '(pas de pic net : maximum lu jusqu\'à 15 %)'}.</p>`] },
          { k: 'cu', lab: 'Cohésion non drainée c<sub>u</sub>', u: 'kPa', tol: { rel: 0.01 }, val: R.cu, ref: 'Cours, G13', how: [`c_u = \\dfrac{R_c}{2} = \\dfrac{${k(R.Rc, 1)}}{2} = ${k(R.cu, 1)}\\ \\text{kPa}`, '<p>Rayon du cercle passant par l\'origine (φ<sub>u</sub> = 0), pas son diamètre.</p>'] },
          { k: 'ef', lab: 'Déformation à la rupture ε<sub>f</sub>', u: '%', tol: { abs: 0.05 }, val: R.ef * 100, how: [`\\varepsilon_f = ${k(R.ef * 100, 2)}\\ \\%`] },
        ];
      },
      interp: (R) => {
        if (!R.f) return '<p class="empty">Réalise l\'essai (ou saisis tes mesures) pour tracer la courbe.</p>';
        const cl = R.Rc < 25 ? 'très molle' : R.Rc < 50 ? 'molle' : R.Rc < 100 ? 'moyenne' : R.Rc < 200 ? 'raide' : R.Rc < 400 ? 'très raide' : 'dure';
        let h = '<h2>Courbe contrainte-déformation</h2>' + figBox({ type: 'courbe', titre: 'σ = F/A en fonction de ε', x: { titre: 'ε (%)', min: 0 }, y: { titre: 'σ (kPa)', min: 0 }, series: [ser([{ eps: 0, s: 0 }, ...R.L], (r) => r.eps * 100, (r) => r.s, 'Éprouvette')], reperes: [{ x: R.ef * 100, y: R.Rc, txt: 'Rc' }] });
        h += '<h2>Cercle de Mohr</h2>' + figBox({ type: 'mohr_sol', unite: 'kPa', cercles: [{ s3: 0, s1: R.Rc, txt: 'σ3 = 0', effectif: false }], enveloppe: { c: R.cu, phi: 0, txt: 'τ = cu' } });
        h += `<div class="kvs kvs-c">${kv('R<sub>c</sub>', f(R.Rc, 1), 'kPa')}${kv('c<sub>u</sub>', f(R.cu, 1), 'kPa')}${kv('ε<sub>f</sub>', f(R.ef * 100, 1), '%')}</div>`;
        return h + obs([`c<sub>u</sub> = R<sub>c</sub>/2 = ${f(R.cu, 1)} kPa : paramètre de court terme, en contraintes totales. Selon la diapo p. 49 du cours, la compression simple surestime c<sub>u</sub> d'environ 15 % ; à comparer à l'UU et au scissomètre.`, `Consistance « ${cl} » d'après R<sub>c</sub> (classes usuelles de Terzaghi et Peck, valeurs usuelles de l'appli, non lues dans une source en ligne).`, !R.net ? 'Pas de pic net : rupture plastique, la valeur retenue (au maximum ou à 15 %) est conventionnelle.' : `Pic à ε = ${f(R.ef * 100, 1)} % : rupture fragile.`]);
      },
      checks: (R) => {
        const L = [];
        L.push(ck(R.el >= 2 - 1e-9 && R.el <= 2.5 ? 'ok' : 'warn', 'Élancement H/D ≈ 2', `H/D = ${f(R.el, 2)} ; ASTM D2166 : 2 à 2,5. Plus trapue, l'éprouvette paraît plus résistante (frottement des plateaux).`));
        L.push(ck(R.D >= 30 ? 'ok' : 'warn', 'Diamètre suffisant', `D = ${f(R.D, 1)} mm (ASTM D2166 : au moins 30 mm).`));
        if (isN(R.v)) L.push(ck(R.v >= 0.5 && R.v <= 2 ? 'ok' : 'warn', 'Vitesse de déformation', `v = ${f(R.v, 2)} %/min ; cours : environ 1 %/min ; ASTM D2166 : 0,5 à 2 %/min. ${R.v > 2 ? 'Trop rapide : R<sub>c</sub> surestimée.' : ''}`));
        if (isN(R.tf)) L.push(ck(R.tf <= 15 ? 'ok' : 'warn', 'Durée jusqu\'à la rupture', `t<sub>f</sub> = ${f(R.tf, 1)} min (ASTM D2166 : 15 min au plus, pour que l'éprouvette ne sèche pas et reste non drainée).`));
        L.push(ck('ok', 'Critère de rupture', !R.net ? `Pas de pic net avant ${f(R.L[R.L.length - 1].eps * 100, 1)} % : R<sub>c</sub> prise à la dernière lecture ${R.L[R.L.length - 1].eps >= 0.149 ? '(15 %, ASTM D2166)' : '— poursuivre jusqu\'à 15 %'}.` : 'Pic net suivi d\'une baisse de la force : R<sub>c</sub> = σ au pic.'));
        if (R.L.length) { const l = R.L[R.L.length - 1]; if (!R.net && l.eps < 0.149) L[L.length - 1].s = 'warn'; }
        L.push(isN(R.th) ? ck(R.th >= 43 && R.th <= 62 ? 'ok' : 'warn', 'Mode de rupture', `Plan de rupture à ${f(R.th, 0)}° sur l'horizontale : rupture fragile. Avec φ<sub>u</sub> = 0, la théorie donne 45° (cours, G5) ; un peu plus est courant. ${!R.net ? 'Mais la courbe n\'a pas de pic net : vérifie la cohérence.' : ''}`) : ck(!R.net ? 'ok' : 'warn', 'Mode de rupture', !R.net ? 'Rupture en tonneau et courbe sans pic : comportement plastique d\'argile molle, cohérent.' : 'Pas d\'angle noté alors que la courbe montre un pic net : observe et note le plan de rupture.'));
        L.push(ck('ok', 'Cercle par l\'origine', `σ<sub>3</sub> = 0 : le cercle va de 0 à R<sub>c</sub> = ${f(R.Rc, 1)} kPa et c<sub>u</sub> est son rayon (${f(R.cu, 1)} kPa).`));
        return L;
      },
      comprendre: {
        points: ['C\'est un essai UU avec σ<sub>3</sub> = 0 : il ne donne que c<sub>u</sub> (court terme), pour une argile saturée qui tient seule.', 'c<sub>u</sub> = R<sub>c</sub>/2 : rayon du cercle passant par l\'origine (φ<sub>u</sub> = 0).', 'Section corrigée A = A<sub>0</sub>/(1 − ε) : l\'éprouvette se raccourcit à volume constant et s\'élargit.', 'Élancement 2, vitesse d\'environ 1 %/min, rupture en moins de 15 min.', 'Rupture au pic, ou à 15 % de déformation s\'il n\'y a pas de pic.', 'Selon le cours, c<sub>u</sub> est surestimée d\'environ 15 % : on la compare aux autres essais (UU, scissomètre).'],
        erreurs: [['Prendre c<sub>u</sub> = R<sub>c</sub>', 'c<sub>u</sub> doublée : très dangereux.'], ['Vitesse trop grande', 'R<sub>c</sub> surestimée.'], ['Éprouvette desséchée ou remaniée', 'Desséchée : R<sub>c</sub> trop forte ; remaniée : trop faible.'], ['Élancement inférieur à 2', 'Frottement des plateaux : R<sub>c</sub> surestimée.'], ['Section non corrigée', 'σ surestimée aux grandes déformations (argile molle).']],
        oral: [['Pourquoi la compression simple ne convient-elle pas à un sable ?', 'Sans confinement, un sable sans cohésion ne tient pas : son cercle à σ<sub>3</sub> = 0 serait réduit à un point.'], ['R<sub>c</sub> = 120 kPa. c<sub>u</sub> ?', '60 kPa : le rayon du cercle (cours, STOP du § 5521).'], ['Pourquoi corrige-t-on la section par 1/(1 − ε) ?', 'L\'essai est non drainé : volume constant ; si la hauteur diminue de ε, la section augmente dans le rapport 1/(1 − ε).']],
        quiz: [
          { q: 'R<sub>c</sub> = 90 kPa. c<sub>u</sub> =', c: ['90 kPa', '45 kPa', '180 kPa', '30 kPa'], b: 1, x: 'c<sub>u</sub> = R<sub>c</sub>/2 = 45 kPa (cours, G13).' },
          { q: 'Une argile molle ne montre pas de pic. R<sub>c</sub> est prise…', c: ['à 5 %', 'à 15 % de déformation', 'à la fin de l\'essai, quelle que soit ε', 'impossible à définir'], b: 1, x: 'Critère conventionnel : σ à 15 % (ASTM D2166).' },
          { q: 'F = 120 N, ΔH = 3,04 mm, H = 76 mm, D = 38 mm. σ ≈', c: ['106 kPa', '101 kPa', '110 kPa', '58 kPa'], b: 1, x: 'A<sub>0</sub> = 1134 mm², ε = 0,04, A = 1181 mm², σ = 120/1181 × 1000 ≈ 101,6 kPa ; sans correction 105,8 kPa.' },
          { q: 'La compression simple mesure un paramètre…', c: ['de long terme (c\', φ\')', 'de court terme (c<sub>u</sub>)', 'de compressibilité', 'de perméabilité'], b: 1, x: 'Essai rapide non drainé, contraintes totales : court terme.' },
        ],
      },
      sources: [COURS('§ 5521, « Variante de l\'essai UU : essai de compression simple » (diapo p. 49) ; modes de rupture (diapo p. 47)'), S.a2166, S.afnor77],
    });

    // ================================================================ 4. scissomètre
    function vaneScene(o) {
      const a = o.a || 0;
      let g = `<path d="M10 52h200" stroke-width="2"/>${X.dots(14, 56, 190, 140, 40, 0.8)}<path d="M96 52v${o.z ? 70 : 20}M124 52v${o.z ? 70 : 20}" stroke-width="1.2"/>`;
      const y0 = o.z ? 136 : 72;
      g += `<path d="M110 14v${y0 - 14}" stroke-width="2.2"/><rect x="92" y="8" width="36" height="12" rx="2" stroke-width="1.4"/>${T_(132, 18, 'tête de mesure', { s: 9.5 })}`;
      g += `<g><rect x="${110 - 14 * Math.abs(Math.cos(a * Math.PI / 180))}" y="${y0}" width="${28 * Math.abs(Math.cos(a * Math.PI / 180)) + 0.5}" height="56" fill="currentColor" fill-opacity=".18" stroke-width="1.5"/><path d="M110 ${y0}v56" stroke-width="2"/></g>`;
      g += `<path d="M150 ${y0}h8M150 ${y0 + 56}h8M154 ${y0}v56" stroke-width=".9"/>${T_(160, y0 + 32, 'h = 140', { s: 9.5 })}`;
      g += `<circle cx="290" cy="150" r="34" stroke-width="1" stroke-dasharray="3 3"/><g transform="rotate(${a} 290 150)"><path d="M262 150h56M290 122v56" stroke-width="3"/></g>${T_(290, 200, 'vue de dessus, 2r = 70', { a: 'middle', s: 9.5 })}`;
      if (o.rot) g += `<path d="M258 116A44 44 0 0 1 322 116" stroke-width="1.2"/>` + X.arrow(316, 112, 324, 118, { sw: 1.2 });
      g += box(250, 14, 'angle', `${f(a, 0)}°`, 70) + box(250, 58, 'couple M', o.M !== undefined ? `${f(o.M, 2)} N·m` : '—', 92);
      return X.svg(g, { lab: 'Scissomètre', h: 210 });
    }
    ESSAIS.push({
      k: 'scissometre', t: 'Scissomètre', ch: [6], norme: 'NF P 94-072 (laboratoire) ; NF EN ISO 22476-9 (in situ)', famille: 'Résistance au cisaillement', lab: null,
      d: 'Moulinet à quatre pales tourné dans une argile molle : couple maximal, c<sub>u</sub> = 3M/(28πr³), c<sub>u</sub> remaniée et sensibilité.',
      ico: '<path d="M40 2v34" stroke-width="2.2"/><rect x="31" y="36" width="18" height="24" fill="currentColor" fill-opacity=".2" stroke-width="1.5"/><path d="M40 36v24" stroke-width="2"/><path d="M58 10a14 14 0 0 1 0 14" stroke-width="1.2"/><path d="M4 30h72" stroke-width="1.2"/>',
      solTxt: () => 'vase argileuse molle, essai sous le fond d\'un forage',
      prep: {
        but: '<p>Mesurer en place la <b>cohésion non drainée</b> c<sub>u</sub> des argiles molles et des vases, que l\'on prélève mal sans les remanier, puis leur <b>sensibilité</b> au remaniement. Dans le projet fil rouge (onglet Scissometre), c\'est l\'essai qui dit si la vase supporte le remblai monté d\'un seul coup, ou s\'il faut le phaser.</p>',
        principe: '<p>On enfonce un <b>moulinet</b> à quatre pales au bout de tiges, puis on le fait tourner en mesurant le <b>couple</b> (cours, § 553). Le sol cisaille sur le cylindre décrit par les pales (rayon r, hauteur h), avec τ = c<sub>u</sub> partout à la rupture. Le moment résistant vaut M = c<sub>u</sub>(2πr²h + 4πr³/3) : surface latérale et deux disques (démonstration du cours). Pour h = 4r : <b>c<sub>u</sub> = 3M/(28πr³)</b>. Après une dizaine de tours rapides, le couple stabilisé donne c<sub>u</sub> remaniée et la <b>sensibilité</b> S<sub>t</sub> = c<sub>u</sub>/c<sub>u,r</sub>.</p><p>Au laboratoire (NF P 94-072), un mini-moulinet (12,7 à 25,4 mm, H = 2D) est tourné dans l\'échantillon à 60–90 °/min (ASTM D4648) ; même formule.</p>',
        grandeurs: [['r, h', 'rayon et hauteur des pales (cours : 35 et 140 mm)', 'mm', 1], ['θ, M', 'angle de rotation et couple lu', '°, N·m', 1], ['M<sub>f</sub>', 'couple de frottement des tiges', 'N·m', 1], ['M<sub>r</sub>', 'couple après remaniement', 'N·m', 1], ['M<sub>net</sub>', 'M<sub>max</sub> − M<sub>f</sub>', 'N·m'], ['c<sub>u</sub>, c<sub>u,r</sub>', 'cohésion non drainée intacte et remaniée', 'kPa'], ['S<sub>t</sub>', 'sensibilité c<sub>u</sub>/c<sub>u,r</sub>', '—']],
        schema: () => vaneScene({ z: 1, a: 20 }),
        materiel: ['moulinet du cours : quatre pales à 90°, hauteur 140 mm, largeur 70 mm (r = 35 mm, h = 4r), épaisseur 2 mm, noyau d\'au plus 7 mm ;', 'tube de fonçage et tiges de torsion, avec accouplement à friction (glissement des premiers degrés) ;', 'tête de mise en rotation à vitesse constante, couplemètre, rapporteur d\'angle, chronomètre ;', 'au laboratoire : appareil de scissomètre de laboratoire et mini-moulinets.'],
        echantillon: '<p>In situ : essai au fond d\'un forage, le moulinet foncé sans avant-trou sous le fond du trou, dans le sol non remanié. Au laboratoire : échantillon intact dans son tube, avec une distance d\'au moins deux diamètres de pale entre la surface cisaillée et la paroi (ASTM D4648). L\'essai convient aux sols fins saturés mous à fermes (s<sub>u</sub> &lt; 200 kPa, ASTM D2573).</p>',
      },
      sheet: {
        scal: [{ k: 'r', lab: 'Rayon des pales r', u: 'mm', dec: 1 }, { k: 'h', lab: 'Hauteur des pales h', u: 'mm', dec: 1 }, { k: 'att', lab: 'Attente avant rotation', u: 'min', dec: 1 }, { k: 'Mf', lab: 'Frottement des tiges M<sub>f</sub>', u: 'N·m', dec: 2 }, { k: 'w', lab: 'Vitesse de rotation', u: '°/min', dec: 1 }, { k: 'nt', lab: 'Tours de remaniement', u: 'tours', dec: 0 }, { k: 'Mr', lab: 'Couple remanié lu M<sub>r</sub>', u: 'N·m', dec: 2 }],
        tabs: [{ id: 'rot', t: 'Rotation — lectures', dyn: true, newRow: () => ({ a: '', M: '' }), cols: [{ k: 'a', lab: 'θ', u: '°', dec: 0 }, { k: 'M', lab: 'M lu', u: 'N·m', dec: 2 },
          { k: 'Mn', lab: 'M − M<sub>f</sub>', u: 'N·m', dec: 2, calc: (r, d) => r.M - (N_(d.scal.Mf) || 0) }]}],
      },
      blank: () => ({ scal: { r: '', h: '', att: '', Mf: '', w: '', nt: '', Mr: '' }, tabs: { rot: [] } }),
      mesInit: (d) => { if (d.scal.r === '' || d.scal.r === undefined) Object.assign(d.scal, { r: 35, h: 140 }); if (!rowsOf(d, 'rot').length) d.tabs.rot = empty(6, { a: '', M: '' }); return d; },
      gen: (R) => C.genSci(R),
      calc: (d) => C.sci(d),
      steps: [
        { t: 'Foncer le moulinet et attendre',
          faire: 'Fore jusqu\'à la cote d\'essai, puis fonce le moulinet protégé par son tube sans avant-trou, d\'au moins quelques diamètres de forage sous le fond du trou, et sors-le du tube. Immobilise le dispositif <b>2 à 5 min</b> avant de tourner (Techniques de l\'Ingénieur).',
          pourquoi: 'Le fond du forage est remanié : on mesure plus bas. L\'attente laisse se dissiper les surpressions dues au fonçage.',
          erreur: 'Tourner dans le sol remanié du fond de forage : c<sub>u</sub> sous-estimée.',
          acts: [{ id: 'fon', lab: 'Foncer', max: 1, run: (c) => { Object.assign(c.d.scal, { r: c.T.r, h: c.T.h }); return { h: 'Moulinet foncé à 0,50 m sous le fond du forage (cote d\'essai 3,0 m). r = 35 mm, h = 140 mm (inscrits).', anim: 1 }; } },
            { id: 'att', lab: 'Attendre 3 min', max: 1, en: (c) => c.n('fon') > 0, run: (c) => { c.d.scal.att = 3; return 'Attente de 3 min (inscrite).'; } }],
          scene: (c) => vaneScene({ z: c.n('fon') }) },
        { t: 'Mesurer le frottement des tiges',
          faire: 'Grâce à l\'accouplement à friction, les tiges tournent seules sur les premiers degrés (environ 15°, ASTM D2573) : le couple lu pendant ce glissement est le frottement des tiges M<sub>f</sub>. (Sans accouplement : essai à vide des tiges sans moulinet à la même cote.)',
          pourquoi: 'Le couple lu en tête comprend le frottement des tiges sur le sol et le tube : il faut le retrancher (cours de Newcastle, ASTM D2573).',
          erreur: 'Oublier M<sub>f</sub> : c<sub>u</sub> surestimée, surtout dans une vase très molle où M<sub>f</sub> pèse lourd.',
          acts: [{ id: 'mf', lab: 'Lire M<sub>f</sub>', max: 1, run: (c) => { c.d.scal.Mf = c.T.Mf; return `Couple pendant le glissement : M<sub>f</sub> = ${f(c.T.Mf, 2)} N·m (inscrit).`; } }],
          scene: (c) => vaneScene({ z: 1, M: c.n('mf') ? c.T.Mf : undefined }) },
        { t: 'Régler la vitesse de rotation',
          faire: 'In situ : environ <b>6 °/min</b> (6 à 12 °/min selon Wikipédia, 6 °/min selon le cours de Newcastle), pour une rupture en quelques minutes. Au laboratoire (mini-moulinet) : 60 à 90 °/min (ASTM D4648).',
          pourquoi: 'L\'essai doit rester non drainé sans être trop rapide : plus on tourne vite, plus le couple mesuré est élevé (effet visqueux).',
          erreur: 'Tourner in situ à la vitesse du laboratoire : c<sub>u</sub> surestimée.',
          acts: [['w60', 60], ['w6', 6]].map(([id, w]) => ({ id, lab: `${w} °/min`, pri: false, count: false, run: (c) => { c.d.scal.w = w; return w === 6 ? { h: 'w = 6 °/min : vitesse usuelle in situ.', c: 'ok' } : { h: 'w = 60 °/min : vitesse du scissomètre de laboratoire (mini-moulinet) ; trop rapide pour le moulinet de chantier.', c: 'warn' }; } })),
          done: (c) => N_(c.d.scal.w) > 0,
          scene: (c) => vaneScene({ z: 1, rot: 1 }) },
        { t: 'Tourner et lire le couple',
          faire: 'Tourne à vitesse constante et lis le couple tous les 3° jusqu\'à ce que le couple ait nettement baissé après son maximum.',
          pourquoi: 'Le maximum M<sub>max</sub> correspond à la rupture du sol sur le cylindre des pales (c<sub>u</sub> intacte).',
          erreur: 'S\'arrêter avant le maximum, ou le noter alors que le couple monte encore.',
          acts: [{ id: 'rot', lab: 'Tourner', max: 1, en: (c) => N_(c.d.scal.w) > 0, run: (c) => {
            const L = C.rotSci(c.T, c.d.scal.w, c.R); c.d.tabs.rot = L.slice(); const p = L.reduce((a, b) => (b.M > a.M ? b : a)); c.v.a = L[L.length - 1].a; c.v.M = L[L.length - 1].M;
            return { h: `${L.length} lectures inscrites ; maximum ${f(p.M, 2)} N·m à θ = ${p.a}° (${f(p.a / c.d.scal.w, 1)} min).`, c: 'ok', anim: 1 };
          } }],
          scene: (c) => vaneScene({ z: 1, rot: 1, a: c.v.a, M: c.v.M }) },
        { t: 'Remanier et mesurer le couple remanié',
          faire: 'Fais faire au moulinet <b>8 à 10 tours rapides</b> (5 à 10 selon ASTM D2573), puis reprends la rotation à la vitesse d\'essai et lis le couple stabilisé M<sub>r</sub>.',
          pourquoi: 'Le sol autour des pales est alors complètement remanié : M<sub>r</sub> donne c<sub>u,r</sub> et la sensibilité S<sub>t</sub>.',
          erreur: 'Trop peu de tours : le sol n\'est pas entièrement remanié et S<sub>t</sub> est sous-estimée.',
          acts: [{ id: 'rem', lab: '10 tours rapides', max: 1, run: (c) => { c.d.scal.nt = 10; c.v.a = 0; return { h: '10 tours rapides effectués (inscrits).', anim: 1 }; } },
            { id: 'lir', lab: 'Lire M<sub>r</sub>', max: 1, en: (c) => c.n('rem') > 0, run: (c) => { c.d.scal.Mr = C.remSci(c.T, c.d.scal.w, c.R); c.v.M = c.d.scal.Mr; return { h: `Couple remanié stabilisé : M<sub>r</sub> = ${f(c.d.scal.Mr, 2)} N·m (inscrit).`, c: 'ok' }; } }],
          scene: (c) => vaneScene({ z: 1, rot: 1, a: c.n('rem') ? 3600 : c.v.a, M: c.v.M }) },
      ],
      inputs: (R) => {
        if (!R.p) return [];
        const kf = 2 * Math.PI * (R.r / 1000) ** 2 * (R.h / 1000) + (4 / 3) * Math.PI * (R.r / 1000) ** 3;
        return [
          { k: 'Mn', lab: 'Couple net à la rupture M<sub>net</sub>', u: 'N·m', tol: { rel: 0.01 }, val: R.Mnet, ref: 'Frottement retranché (cours de Newcastle)', how: [`M_{net} = M_{max} - M_f = ${k(R.p.M, 2)} - ${k(R.Mf, 2)} = ${k(R.Mnet, 2)}\\ \\text{N·m}`] },
          { k: 'cu', lab: 'Cohésion non drainée c<sub>u</sub>', u: 'kPa', tol: { rel: 0.01 }, val: R.cu, ref: 'Cours, § 553 (formulaire ch. 6, G15, G15b)', how: [`c_u = \\dfrac{M_{net}}{2\\pi r^2 h + \\frac{4}{3}\\pi r^3} = \\dfrac{${k(R.Mnet, 2)}}{${k(kf * 1e6, 1)}\\times10^{-6}\\ \\text{m}^3} = ${k(R.cu, 2)}\\ \\text{kPa}`, Math.abs(R.h - 4 * R.r) < 0.01 ? `h = 4r :\\ c_u = \\dfrac{3M}{28\\pi r^3} = \\dfrac{3\\times${k(R.Mnet, 2)}}{28\\pi\\times0{,}035^3} = ${k(R.cuC, 2)}\\ \\text{kPa}` : '<p>h ≠ 4r : la formule 3M/(28πr³) du cours ne s\'applique pas, on garde la forme générale.</p>'] },
          { k: 'cur', lab: 'Cohésion remaniée c<sub>u,r</sub>', u: 'kPa', tol: { rel: 0.02 }, val: R.cur, na: 'Couple remanié non mesuré.', how: [`c_{u,r} = \\dfrac{M_r - M_f}{2\\pi r^2 h + \\frac{4}{3}\\pi r^3} = \\dfrac{${k(R.Mr, 2)} - ${k(R.Mf, 2)}}{${k(kf * 1e6, 1)}\\times10^{-6}} = ${k(R.cur, 2)}\\ \\text{kPa}`] },
          { k: 'St', lab: 'Sensibilité S<sub>t</sub>', u: '', tol: { rel: 0.02 }, val: R.St, na: 'Couple remanié non mesuré.', ref: 'ISO 22476-9 ; ASTM D2573', how: [`S_t = \\dfrac{c_u}{c_{u,r}} = \\dfrac{${k(R.cu, 2)}}{${k(R.cur, 2)}} = ${k(R.St, 2)}`] },
        ];
      },
      interp: (R) => {
        if (!R.p) return '<p class="empty">Réalise l\'essai (ou saisis tes mesures) pour tracer la courbe.</p>';
        const x1 = Math.max(...R.L.map((x) => x.a));
        let h = '<h2>Couple en fonction de l\'angle</h2>' + figBox({ type: 'courbe', titre: 'M en fonction de θ', x: { titre: 'Angle de rotation θ (°)', min: 0 }, y: { titre: 'Couple M (N·m)', min: 0 }, series: [ser(R.L, (r) => r.a, (r) => r.M, 'Intact'), { nom: 'Frottement Mf', points: [[0, R.Mf], [x1, R.Mf]], marques: false, pointille: true }, ...(isN(R.Mr) ? [{ nom: 'Remanié Mr', points: [[0, R.Mr], [x1, R.Mr]], marques: false, pointille: true }] : [])], reperes: [{ x: R.p.a, y: R.p.M, txt: 'Mmax' }] });
        const st = R.St, cl = !isN(st) ? '—' : st < 2 ? 'peu sensible' : st < 4 ? 'moyennement sensible' : st < 8 ? 'sensible' : st < 16 ? 'très sensible' : 'extra-sensible (« quick »)';
        h += `<div class="kvs kvs-c">${kv('c<sub>u</sub>', f(R.cu, 1), 'kPa')}${kv('c<sub>u,r</sub>', isN(R.cur) ? f(R.cur, 1) : '—', 'kPa')}${kv('S<sub>t</sub>', isN(st) ? f(st, 1) : '—', '')}</div>`;
        return h + obs([`c<sub>u</sub> = ${f(R.cu, 1)} kPa à la cote d'essai : argile ${R.cu < 12.5 ? 'très molle' : R.cu < 25 ? 'molle' : R.cu < 50 ? 'moyenne' : 'ferme'} (classes usuelles, valeurs de l'appli). Paramètre de court terme, en contraintes totales : il sert à vérifier un remblai monté sur la vase sans attendre la consolidation.`, `S<sub>t</sub> = ${isN(st) ? f(st, 1) : '—'} : sol ${cl} (classes usuelles de l'appli ; Skempton et Northey : de 1 pour une argile très surconsolidée à plus de 100 pour une argile « quick »). Un sol sensible perd l'essentiel de sa résistance s'il est remanié (battage, terrassement, glissement).`, 'Pour le calcul, c<sub>u</sub> au scissomètre est souvent corrigée par le coefficient de Bjerrum λ, fonction de I<sub>P</sub> (cours de Newcastle) ; le cours ne la donne pas.']);
      },
      checks: (R) => {
        const L = [];
        L.push(ck(Math.abs(R.h - 4 * R.r) < 0.01 ? 'ok' : 'warn', 'Géométrie h = 4r (H = 2D)', `h = ${f(R.h, 1)} mm, r = ${f(R.r, 1)} mm : ${Math.abs(R.h - 4 * R.r) < 0.01 ? 'h = 4r, formule 3M/(28πr³) du cours applicable (ISO 22476-9 : H/D = 2).' : 'h ≠ 4r : utiliser M = c<sub>u</sub>(2πr²h + 4πr³/3).'}`));
        if (isN(R.w)) L.push(ck(R.w >= 6 && R.w <= 12 ? 'ok' : 'warn', 'Vitesse de rotation', `w = ${f(R.w, 1)} °/min ; in situ 6 à 12 °/min (Wikipédia ; 6 °/min pour Newcastle). ${R.w > 12 ? 'Trop rapide pour le moulinet de chantier : c<sub>u</sub> surestimée (60 à 90 °/min est la vitesse du mini-moulinet de laboratoire, ASTM D4648).' : ''}`));
        if (isN(R.tf)) L.push(ck(R.tf >= 1 && R.tf <= 5 ? 'ok' : 'warn', 'Durée jusqu\'au couple maximal', `t<sub>f</sub> = ${f(R.tf, 1)} min. Seuils de l'appli : 1 à 5 min (valeur usuelle ; 2 à 3 min au laboratoire selon ASTM D4648).`));
        L.push(ck(R.peakEnd ? 'warn' : 'ok', 'Maximum encadré', R.peakEnd ? 'Le couple maximal est la dernière lecture : la rotation a été arrêtée trop tôt.' : `Maximum à θ = ${f(R.p.a, 0)}°, suivi d'une baisse : M<sub>max</sub> bien identifié.`));
        if (isN(R.att)) L.push(ck(R.att >= 2 && R.att <= 5 ? 'ok' : 'warn', 'Attente après fonçage', `${f(R.att, 1)} min (2 à 5 min, Techniques de l'Ingénieur).`));
        L.push(ck(R.Mf > 0 ? 'ok' : 'warn', 'Frottement des tiges retranché', R.Mf > 0 ? `M<sub>f</sub> = ${f(R.Mf, 2)} N·m, soit ${f((R.Mf / R.p.M) * 100, 0)} % du couple maximal.` : 'M<sub>f</sub> nul ou non mesuré : c<sub>u</sub> risque d\'être surestimée.'));
        if (isN(R.cur)) { L.push(ck(isN(R.nt) && R.nt >= 5 ? 'ok' : 'warn', 'Remaniement complet', `${isN(R.nt) ? f(R.nt, 0) : '—'} tours rapides avant la lecture de M<sub>r</sub> (5 à 10 selon ASTM D2573, 8 à 10 selon Newcastle).`)); L.push(ck(R.St >= 1 ? 'ok' : 'ko', 'Sensibilité ≥ 1', `S<sub>t</sub> = ${f(R.St, 2)}. ${R.St >= 1 ? 'Le remaniement fait baisser la résistance, comme attendu.' : 'Un sol plus résistant remanié qu\'intact : lecture ou frottement erronés.'}`)); }
        L.push(ck(R.cu < 200 ? 'ok' : 'ko', 'Domaine de l\'essai', `c<sub>u</sub> = ${f(R.cu, 1)} kPa : l'essai convient aux sols fins saturés avec s<sub>u</sub> &lt; 200 kPa (ASTM D2573), surtout mous (le cours de Newcastle cite s<sub>u</sub> &lt; 50 kPa).`));
        return L;
      },
      comprendre: {
        points: ['Le sol cisaille sur le cylindre décrit par les pales, avec τ = c<sub>u</sub> partout : M = c<sub>u</sub>(2πr²h + 4πr³/3), soit c<sub>u</sub> = 3M/(28πr³) pour h = 4r.', 'On retranche le frottement des tiges M<sub>f</sub> au couple lu.', 'La vitesse (environ 6 °/min in situ) donne une rupture en quelques minutes : essai non drainé, mais pas trop rapide.', 'Le couple après une dizaine de tours rapides donne c<sub>u,r</sub> ; S<sub>t</sub> = c<sub>u</sub>/c<sub>u,r</sub>.', 'C\'est un essai de court terme, idéal dans les vases et argiles molles difficiles à prélever.', 'Le moulinet du cours : 140 × 70 mm, quatre pales à 90°, r = 35 mm.'],
        erreurs: [['Oublier M<sub>f</sub>', 'c<sub>u</sub> surestimée.'], ['Rotation trop rapide', 'c<sub>u</sub> surestimée (effet visqueux).'], ['Essai dans le fond remanié du forage', 'c<sub>u</sub> sous-estimée.'], ['Remaniement incomplet', 'c<sub>u,r</sub> trop forte, S<sub>t</sub> sous-estimée.'], ['Utiliser 3M/(28πr³) avec h ≠ 4r', 'c<sub>u</sub> fausse : reprendre la forme générale.']],
        oral: [['Démontrez c<sub>u</sub> = 3M/(28πr³).', 'Surface latérale : force c<sub>u</sub>·2πrh, bras r → 2πr²h c<sub>u</sub> ; chaque disque : ∫c<sub>u</sub>·2πρ dρ·ρ = 2πr³c<sub>u</sub>/3. Avec h = 4r : M = c<sub>u</sub>πr³(8 + 4/3) = 28πr³c<sub>u</sub>/3 (cours, démonstration du § 553).'], ['Que signifie S<sub>t</sub> = 8 ?', 'Le sol remanié n\'a plus que 1/8 de sa résistance intacte : sol très sensible, à ne pas remanier.'], ['Pourquoi préférer le scissomètre au prélèvement dans une vase ?', 'La vase est remaniée par le carottage et le transport : c<sub>u</sub> au laboratoire serait sous-estimée ; in situ on la mesure dans son état naturel.']],
        quiz: [
          { q: 'Moulinet du cours (r = 35 mm, h = 140 mm), M<sub>net</sub> = 25,1 N·m. c<sub>u</sub> ≈', c: ['10 kPa', '20 kPa', '40 kPa', '200 kPa'], b: 1, x: 'c<sub>u</sub> = 3 × 25,1/(28π × 0,035³) = 75,3/(28π × 4,29·10⁻⁵) ≈ 20 000 Pa = 20 kPa.' },
          { q: 'c<sub>u</sub> = 24 kPa, c<sub>u,r</sub> = 4 kPa. S<sub>t</sub> =', c: ['0,17', '6', '20', '28'], b: 1, x: 'S<sub>t</sub> = 24/4 = 6.' },
          { q: 'Pourquoi retranche-t-on M<sub>f</sub> ?', c: ['C\'est le couple dû au poids du moulinet', 'C\'est le frottement des tiges, qui ne cisaille pas le sol testé', 'Pour corriger la température', 'On ne le retranche pas'], b: 1, x: 'Le couplemètre en tête mesure aussi le frottement des tiges sur le sol et le tube.' },
          { q: 'In situ, on tourne à…', c: ['6 °/min environ', '60 °/min', '1 tour par seconde', 'peu importe'], b: 0, x: '6 à 12 °/min : rupture en quelques minutes, en conditions non drainées.' },
        ],
      },
      sources: [COURS('§ 553 « Essai au scissomètre » (diapos p. 55-56) et sa démonstration'), S.ncl, S.wiki, S.ti, S.iso22, S.a2573, S.a4648, S.sk],
    });
  })();

// ---- essais/e5.ui.js
// ================================================================ Lot E5 : essai œdométrique et coefficient de consolidation (définitions)
(function () {
  const C = E5C, X = ESX, k = X.k, f = X.f;
  const isN = (v) => typeof v === 'number' && isFinite(v);
  const L = Math.log10;
  const sci = (v, d = 2) => { if (!isN(v) || v === 0) return f(v, d); const e = Math.floor(L(Math.abs(v))); return `${f(v / 10 ** e, d)} × 10<sup>${e}</sup>`; };
  const fx = (v, d) => (isN(v) ? v.toFixed(d).replace('.', ',') : '—');
  const tl = (t) => (t < 1 ? `${f(t * 60, 0)} s` : t < 60 ? `${f(t, 0)} min` : `${f(t / 60, 0)} h`);
  const SRC5 = { t: 'Cours de mécanique des sols du Pr Makhaly Ba (UFR SI), chapitre 5 — § 4.3 (œdomètre, 431 courbe œdométrique, 432 σ\'p et classification NC/SC), § 4.4 (solution de Terzaghi, détermination de c<sub>v</sub> : méthodes de Casagrande et de Taylor), § 4.5 (ordres de grandeur), consolidation secondaire', note: 'Leçon et formulaire du chapitre 5 (F11 à F15, F23b, F27, F28, F28b, F30) ; polycopié 2026-2027, § 6.2.1, 6.2.2, 6.2.3, 6.3.5 et 6.4.' };
  const SRC_TD = { t: 'TD 6 « Tassement et consolidation des sols » du Pr Ba, exercices 2 et 5 (corrigés de l\'appli td6-ex2, td6-ex5)', note: 'Tableaux types : lectures cumulées par palier (ex. 2), lecture finale à 24 h et e<sub>0</sub> par la teneur en eau et ρ<sub>s</sub> (ex. 5), construction de Casagrande sur e–log σ\'.' };
  const SRC_LPC = { t: 'LCPC — Méthodes d\'essai LPC n° 13 « Essais œdométriques » (J.-P. Magnan, C. Mieussens, B. Soyez, J. Vautrain, 1985)', u: 'https://forums.futura-sciences.com/attachments/geologie-catastrophes-naturelles/134380d1297196811-durete-roche-me_13.pdf', note: 'Lu : cellule Ø 70 mm, hauteur 12 ou 24 mm (24 mm préféré) ; trousse coupante, arasage au fil, pesée de la cellule ; comparateur au 1/100 mm ; première charge vers 5 kPa ; charge doublée à chaque palier, 24 h par palier ; lectures à 0, 15 s, 30 s, 1, 2, 4, 8, 15, 30, 60 min, 2, 4, 8, 24 h ; au moins 3 points alignés sur la partie vierge ; σ\'p à l\'intersection de la droite vierge et de la parallèle au cycle de déchargement issue du premier point (sinon échantillon remanié) ; σ\'p &lt; σ\'v0 = anomalie ; Taylor : D2 1,15 fois moins pentue, fin de la partie linéaire vers 60 % ; C<sub>α</sub> sur la partie finale linéaire en log t ; séchage 24 h à 105 °C.' };
  const SRC_ISO = { t: 'ISO 17892-5:2017 « Essai œdométrique par paliers » — extrait public (articles 1 à 6.2)', u: 'https://cdn.standards.iteh.ai/samples/55247/1251c19d45c14ab5a77cafbd791f53d1/ISO-17892-5-2017.pdf', note: 'Lu : bague Ø ≥ 35 mm, hauteur ≥ 12 mm, rapport D/H ≥ 2,5 ; plus gros grain &lt; H/5 ; pierres poreuses saturées (20 min dans l\'eau bouillante) ; résolution du déplacement 0,01 % de H, exactitude 0,1 % de H ; charge appliquée en moins de 2 s ; eau de la cellule au-dessus de la pierre supérieure ; teneur en eau initiale sur les chutes. Les articles sur la durée des paliers ne sont pas dans l\'extrait.' };
  const SRC_ASTM = { t: 'ASTM D2435/D2435M-11 « One-Dimensional Consolidation Properties of Soils Using Incremental Loading » — extrait public', u: 'https://cdn.standards.iteh.ai/samples/77487/c0f57ed84d9f421b94e73305db8a8254/ASTM-D2435-D2435M-11.pdf', note: 'Lu (comparaison) : D/H ≥ 2,5 (plus de 4 préférable), hauteur ≥ 12 mm ; rapport d\'incrément de charge traditionnel égal à 1 (contrainte doublée) ; durée traditionnelle de 24 h par palier.' };
  const SRC_MUS = { t: 'Mustansiriyah University — fiche de TP « One-Dimensional Consolidation Test » (ASTM D 2435)', u: 'https://uomustansiriyah.edu.iq/media/lectures/5/5_2022_03_19!04_35_14_PM.pdf', note: 'Lu : chargements 25, 50, 100, 200, 400, 800, 1600 kPa, puis déchargement ; 24 h par palier ; lectures à 0,25, 0,5, 1, 2, 4, 8, 15, 30, 60, 120 min, puis 4, 8, 16 h…' };

  // ---------------------------------------------------------------- scènes
  // œdomètre à bras de levier : cellule (bague, pierres poreuses, éprouvette, piston), comparateur, poids
  function oedo(o = {}) {
    const h = Math.min(0.45, o.h || 0), yt = 188 + 20 * h; // dessus de l'éprouvette
    let g = '<path d="M14 234h332" stroke-width="2"/><path d="M60 234V70M52 234h16" stroke-width="2.2"/><circle cx="60" cy="70" r="4"/>';
    g += '<rect x="52" y="66" width="294" height="7" rx="2" stroke-width="1.5"/>' + X.t(196, 60, 'bras de levier (1/10)', { a: 'middle', s: 10 });
    // poids sur le plateau de la suspente
    g += '<path d="M330 73V206M312 206h36" stroke-width="1.5"/>';
    let w = '';
    for (let i = 0; i < (o.n || 0); i++) w += `<rect x="314" y="${198 - 8 * i}" width="32" height="7" rx="1.5" fill="currentColor" fill-opacity=".28" stroke-width="1"/>`;
    g += `<g class="${o.anim ? 'es-a-drop' : ''}">${w}</g>` + X.t(330, 224, o.n ? `${o.n} poids` : 'plateau', { a: 'middle', s: 10 });
    // cuve et eau
    g += '<path d="M94 168V226H206V168" stroke-width="1.6"/>';
    if (o.eau) g += `<rect x="95" y="174" width="110" height="51" ${X.wf} stroke="none"/><path d="M95 174h110" ${X.ws} stroke-width="1"/>`;
    // pierre inférieure, bague, éprouvette, pierre supérieure, piston, tige
    const dots = (x, y, w2, n) => X.dots(x, y, w2, 6, n, 0.7);
    g += `<rect x="118" y="208" width="64" height="8" stroke-width="1"/>${dots(118, 209, 64, 14)}`;
    g += '<rect x="111" y="178" width="7" height="38" fill="currentColor" fill-opacity=".5" stroke-width="1"/><rect x="182" y="178" width="7" height="38" fill="currentColor" fill-opacity=".5" stroke-width="1"/>';
    if (o.ech !== false) {
      g += `<rect x="118" y="${yt.toFixed(1)}" width="64" height="${(208 - yt).toFixed(1)}" fill="currentColor" fill-opacity=".22" stroke-width="1"/>${X.dots(120, yt + 2, 60, 208 - yt - 3, 18, 0.9)}`;
      if (o.mont) {
        g += `<g class="${o.anim ? 'es-a-drop' : ''}"><rect x="119" y="${(yt - 7).toFixed(1)}" width="62" height="7" stroke-width="1"/>${dots(119, yt - 6.5, 62, 12)}<rect x="127" y="${(yt - 16).toFixed(1)}" width="46" height="9" rx="1" stroke-width="1.4"/><path d="M150 ${(yt - 16).toFixed(1)}V73" stroke-width="2"/></g>`;
        g += `<path d="M150 140H245" stroke-width="1.2"/><path d="M245 140V128" stroke-width="1.4"/>`;
      }
    }
    if (o.drain) for (const x of [134, 166]) g += X.arrow(x, yt - 1, x, yt - 22, { w: 1 }) + X.arrow(x, 216, x, 230, { w: 1 });
    // comparateur (1 tour = 1 mm) fixé au bâti
    const a = ((o.R || 0) % 1) * 2 * Math.PI - Math.PI / 2;
    g += `<circle cx="245" cy="108" r="20" stroke-width="1.5"/><path d="M245 88v4M265 108h-4M245 128v-4M225 108h4" stroke-width="1"/><path d="M245 108L${(245 + 16 * Math.cos(a)).toFixed(1)} ${(108 + 16 * Math.sin(a)).toFixed(1)}" stroke-width="1.6"/><circle cx="245" cy="108" r="1.8" fill="currentColor"/><path d="M265 100H300V234" stroke-width="1" stroke-dasharray="3 3"/>`;
    g += X.t(245, 160, o.lect || 'comparateur', { a: 'middle', s: 10.5, b: 1 });
    if (o.clock !== undefined) g += `<circle cx="30" cy="30" r="13" stroke-width="1.3"/><path d="M30 30V20M30 30l7 4" stroke-width="1.4"/>${X.t(48, 34, o.clock, { s: 11, b: 1 })}`;
    g += X.t(150, 248, 'cellule œdométrique dans sa cuve d\'eau', { a: 'middle', s: 10 });
    return X.svg(g, { h: 252, lab: 'Œdomètre à bras de levier' });
  }
  function trousse(done) {
    let g = `<rect x="70" y="${done ? 150 : 120}" width="180" height="70" fill="currentColor" fill-opacity=".14" stroke-width="1.3"/>${X.dots(74, done ? 154 : 124, 172, 62, 40, 0.9)}${X.t(160, 236, 'carotte intacte (cylindre 2 à 4 fois la hauteur)', { a: 'middle', s: 10 })}`;
    if (!done) g += `<g class="es-a-drop"><path d="M115 92h90v26h-90z" stroke-width="2"/><path d="M115 118l6 8h78l6-8" stroke-width="1.6"/>${X.arrow(160, 60, 160, 88)}</g>${X.t(214, 100, 'bague + trousse coupante', { s: 10.5 })}${X.t(168, 70, 'enfoncer sans forcer', { s: 10 })}`;
    else g += `<rect x="115" y="104" width="90" height="24" stroke-width="2"/><rect x="117" y="106" width="86" height="20" fill="currentColor" fill-opacity=".3" stroke="none"/><path d="M100 104h120M100 128h120" stroke-width=".9" stroke-dasharray="3 2"/>${X.t(226, 108, 'faces arasées au fil', { s: 10.5 })}${X.t(160, 96, 'H₀ = 24 mm · Ø 70 mm', { a: 'middle', s: 10.5, b: 1 })}`;
    return X.svg(g + X.balance(300, 196, done ? 'm₁' : '— g', { lab: '0,01 g' }), { h: 246, lab: 'Trousse coupante' });
  }

  // ---------------------------------------------------------------- essai œdométrique
  const SC1 = [['D', 'Diamètre de la bague D', 'mm', 1], ['H0', 'Hauteur initiale H<sub>0</sub>', 'mm', 2], ['mb', 'Masse de la bague m<sub>b</sub>', 'g', 2], ['m1', 'Bague + sol humide m<sub>1</sub>', 'g', 2], ['w0', 'Teneur en eau sur les chutes w<sub>0</sub>', '%', 1], ['rs', 'Masse volumique des grains ρ<sub>s</sub>', 'g/cm³', 2], ['md', 'Masse sèche finale m<sub>d</sub>', 'g', 2], ['sv0', 'Contrainte en place σ\'<sub>v0</sub> (site)', 'kPa', 0]];
  const nL = C.SIG.length, nD = C.DEC.length;
  ESSAIS.push({
    k: 'oedometre', t: 'Essai œdométrique (compressibilité)', ch: [5], norme: 'XP P 94-090-1 / NF EN ISO 17892-5', famille: 'Compressibilité', lab: 'consol',
    d: 'Chargement par paliers doublés de 24 h, déchargement, courbe e–log σ\', indices C<sub>c</sub> et C<sub>s</sub>, contrainte de préconsolidation σ\'<sub>p</sub>, OCR, m<sub>v</sub> et E<sub>oed</sub>.',
    ico: '<path d="M10 58h60M16 58V12M10 12h60" stroke-width="1.4"/><path d="M28 40h24v12H28z" stroke-width="1.6"/><path d="M30 36h20M40 36V12" stroke-width="1.6"/><circle cx="60" cy="26" r="7" stroke-width="1.3"/><path d="M60 26l4-4" stroke-width="1.3"/>',
    solTxt: (T) => `${T.type} prélevée intacte (carottier)`,
    prep: {
      but: '<p>Mesurer la <b>compressibilité</b> d\'un sol fin saturé pour calculer le tassement d\'un remblai ou d\'une fondation (méthode des couches, cours § 433). L\'essai donne la <b>courbe œdométrique</b> e–log σ\' et ses trois caractéristiques : l\'<b>indice de compression C<sub>c</sub></b> (pente de la courbe vierge), l\'<b>indice de gonflement C<sub>s</sub></b> (pente d\'un déchargement) et la <b>contrainte de préconsolidation σ\'<sub>p</sub></b>. Comparée à la contrainte en place σ\'<sub>v0</sub>, σ\'<sub>p</sub> dit si le sol est normalement consolidé, surconsolidé ou sous-consolidé, donc quelle formule de tassement employer (F16, F17).</p>',
      principe: '<p>L\'éprouvette saturée est confinée dans une <b>bague rigide</b> : aucune déformation latérale, comme une couche de grande étendue (état K<sub>0</sub>). Elle est placée entre deux <b>pierres poreuses</b> qui la drainent par ses deux faces. On applique une charge constante et on attend que la surpression interstitielle se dissipe (24 h) : la contrainte appliquée F/S est alors une <b>contrainte effective</b> (cours, § 4.3). On recommence en doublant la charge.</p><p>Les grains et l\'eau étant incompressibles, le tassement vient de la réduction des vides : Δh/h<sub>0</sub> = Δe/(1 + e<sub>0</sub>) (F11). Chaque lecture finale du comparateur donne donc un indice des vides e, et la suite des paliers trace e en fonction de log σ\'.</p>',
      grandeurs: [['D, H<sub>0</sub>', 'diamètre et hauteur initiale de l\'éprouvette (bague)', 'mm', 1], ['m<sub>b</sub>, m<sub>1</sub>, m<sub>d</sub>', 'bague vide ; bague + sol humide ; masse sèche finale (après étuve)', 'g', 1], ['ρ<sub>s</sub>', 'masse volumique des grains (pycnomètre)', 'g/cm³', 1], ['σ\'', 'contrainte effective du palier (charge / section)', 'kPa', 1], ['Δh', 'lecture du comparateur : tassement cumulé en fin de palier', 'mm', 1], ['H<sub>s</sub>', 'hauteur équivalente des grains m<sub>d</sub>/(ρ<sub>s</sub> S)', 'mm'], ['e<sub>0</sub>, e', 'indice des vides initial et en fin de palier', '—'], ['C<sub>c</sub>, C<sub>s</sub>', 'pentes de la courbe vierge et du déchargement', '—'], ['σ\'<sub>p</sub>, OCR', 'contrainte de préconsolidation ; σ\'<sub>p</sub>/σ\'<sub>v0</sub>', 'kPa, —'], ['m<sub>v</sub>, E<sub>oed</sub>', 'coefficient de compressibilité ; module œdométrique 1/m<sub>v</sub>', 'MPa⁻¹, MPa']],
      schema: () => oedo({ mont: 1, eau: 1, n: 3, lect: 'comparateur 1/100 mm' }),
      materiel: ['cellule œdométrique : bague rigide en acier (Ø 70 mm, hauteur 24 mm pour la cellule de Terzaghi du LPC), pierres poreuses saturées, papiers filtres, piston, cuve d\'eau ;', 'bâti de chargement à bras de levier et jeu de poids (ou presse pneumatique) qui maintient chaque charge constante ;', 'comparateur au 1/100 mm (ou capteur de déplacement) dont la course dépasse l\'épaisseur de l\'éprouvette ;', 'trousse coupante, fil à araser, spatule, chronomètre ;', 'balance au 1/100 g, étuve à 105 °C, tares ; ρ<sub>s</sub> mesurée au pycnomètre.'],
      echantillon: '<p>Un échantillon <b>intact</b> (carottier, sol saturé), taillé sans le remanier : on découpe un cylindre de 2 à 4 fois la hauteur de l\'éprouvette, on y enfonce la bague munie de sa trousse coupante, on arase les deux faces au fil (LPC n° 13). Exigences de l\'ISO 17892-5 : Ø ≥ 35 mm, H ≥ 12 mm, <b>D/H ≥ 2,5</b> (le frottement sur la bague reste faible), plus gros grain &lt; H/5. La teneur en eau initiale se mesure sur les chutes de taillage.</p>',
    },
    sheet: {
      scal: SC1.map(([kk, lab, u, dec]) => ({ k: kk, lab, u, dec })),
      tabs: [{ id: 'p', t: 'Paliers : lectures du comparateur (tassement cumulé depuis le zéro)', rowHead: 'Palier', dyn: true, newRow: () => ({ s: '', r8: '', r: '' }), rowLab: (r, i) => `${i + 1}`,
        cols: [{ k: 's', lab: 'σ\'', u: 'kPa', dec: 1 }, { k: 'r8', lab: 'Δh à 8 h', u: 'mm', dec: 2 }, { k: 'r', lab: 'Δh à 24 h', u: 'mm', dec: 2 }, { k: 'e', lab: 'e', u: '', dec: 3, calc: (r, d) => { if (r.r === '' || r.r === undefined) return NaN; const R = C.oedo({ scal: d.scal, tabs: { p: [] } }); return R.e0 - (1 + R.e0) * (+r.r) / (+d.scal.H0); } }] }],
    },
    blank: () => ({ scal: Object.fromEntries(SC1.map((x) => [x[0], ''])), tabs: { p: [] } }),
    mesInit: (d) => { if (!d.tabs.p || !d.tabs.p.length) d.tabs.p = [...C.SIG, ...C.DEC].map((s) => ({ s, r8: '', r: '' })); return d; },
    gen: (R) => C.genSol(R),
    calc: (d) => C.oedo(d),
    steps: [
      {
        t: 'Tailler l\'éprouvette dans la bague',
        faire: 'Pèse la bague vide (m<sub>b</sub>). Découpe dans la carotte un cylindre un peu plus grand, enfonce la bague munie de sa trousse coupante <b>sans forcer</b>, en dégageant le sol autour au couteau. Arase les deux faces au fil, sans lisser. Pèse bague + sol (m<sub>1</sub>) et mets les chutes à l\'étuve pour la teneur en eau w<sub>0</sub>. Note la contrainte en place σ\'<sub>v0</sub> calculée au point de prélèvement.',
        pourquoi: 'L\'essai doit mesurer le sol tel qu\'il est en place : tout remaniement écrase la cassure de la courbe et fausse σ\'<sub>p</sub> et C<sub>c</sub>. La masse m<sub>1</sub> et la masse sèche finale donneront e<sub>0</sub> et le degré de saturation.',
        erreur: 'Enfoncer la bague au marteau (remaniement), laisser sécher l\'éprouvette à l\'air, lisser les faces à la spatule (colmatage du drainage).',
        acts: [
          { id: 'tail', lab: 'Enfoncer la bague et araser', max: 1, run: () => ({ h: 'Éprouvette taillée et arasée : 70 mm de diamètre, 24 mm de hauteur (D/H = 2,9).', anim: 1 }) },
          { id: 'pes', lab: 'Peser et mesurer w<sub>0</sub>', max: 1, en: (c) => c.n('tail') > 0, run: (c) => {
            const p = C.preparation(c.T, c.R); c.v.md = p.md;
            Object.assign(c.d.scal, { D: c.T.D, H0: c.T.H0, mb: c.T.mb, m1: p.m1, w0: p.w0, rs: c.T.rs, sv0: c.T.sv0 });
            return `m<sub>b</sub> = ${f(c.T.mb, 2)} g, m<sub>1</sub> = ${f(p.m1, 2)} g, w<sub>0</sub> = ${f(p.w0, 1)} % (chutes), ρ<sub>s</sub> = ${f(c.T.rs, 2)} g/cm³ (pycnomètre), σ'<sub>v0</sub> = ${c.T.sv0} kPa (site). Inscrits dans la feuille.`;
          } },
        ],
        scene: (c) => trousse(c.n('tail') > 0),
      },
      {
        t: 'Monter la cellule et la mettre en eau',
        faire: 'Pose dans la cellule la pierre poreuse inférieure saturée et un papier filtre, la bague avec l\'éprouvette, un papier filtre, la pierre supérieure et le piston. Installe la cellule sous le bras de levier, règle le comparateur au contact du piston, applique une petite <b>charge d\'assise</b> (quelques kPa) et fais le <b>zéro</b>. Remplis la cuve d\'eau jusqu\'au-dessus de la pierre supérieure.',
        pourquoi: 'Les pierres saturées drainent l\'éprouvette par ses deux faces sans la dessécher ; l\'eau de la cuve la maintient saturée pendant tout l\'essai. Le zéro sous charge d\'assise supprime les jeux de l\'appareil.',
        erreur: 'Pierres sèches (elles aspirent l\'eau de l\'éprouvette), cuve remplie avant la charge d\'assise sur une argile gonflante (elle gonfle librement), comparateur en fin de course.',
        acts: [
          { id: 'mont', lab: 'Monter la cellule', max: 1, run: () => ({ h: 'Cellule montée sous le bâti : pierres poreuses, filtres, piston en place.', anim: 1 }) },
          { id: 'eau', lab: 'Mettre en eau', max: 1, en: (c) => c.n('mont') > 0, run: () => 'Cuve remplie : l\'eau recouvre la pierre supérieure.' },
          { id: 'zero', lab: 'Charge d\'assise et zéro', max: 1, en: (c) => c.n('eau') > 0, run: () => ({ h: 'Charge d\'assise appliquée, comparateur mis à zéro (Δh = 0,00 mm).', c: 'ok' }) },
        ],
        scene: (c) => oedo({ mont: c.n('mont') > 0, eau: c.n('eau') > 0, n: c.n('zero') ? 1 : 0, lect: c.n('zero') ? 'Δh = 0,00 mm' : 'comparateur' }),
      },
      {
        t: 'Charger par paliers doublés de 24 h',
        faire: `Applique les paliers <b>${C.SIG.map((s) => f(s, 1)).join(' – ')} kPa</b> : chaque charge est le double de la précédente (rapport d'incrément 1), posée d'un coup, sans choc. Garde chaque palier <b>24 h</b> ; relève le comparateur aux instants prévus (au moins à 8 h et à 24 h ici), puis passe au palier suivant.`,
        pourquoi: 'Doubler la charge donne des points régulièrement espacés en log σ\'. Les 24 h laissent finir la consolidation primaire : la lecture finale correspond à u = 0, donc à σ\' = F/S. La lecture de 8 h sert à vérifier que le tassement est presque stabilisé.',
        erreur: 'Changer de palier avant la fin de la consolidation primaire (le point est trop haut sur la courbe), oublier le rapport du bras de levier dans la charge, laisser la cuve s\'assécher.',
        acts: [{ id: 'pal', lab: 'Appliquer le palier suivant (24 h)', max: nL, run: (c) => {
          const i = c.d.tabs.p.length, x = C.lirePalier(c.T, i, c.R);
          c.d.tabs.p.push(x);
          return { h: `Palier ${i + 1} : σ' = ${f(x.s, 1)} kPa. Lectures : ${fx(x.r8, 2)} mm à 8 h, <b>${fx(x.r, 2)} mm à 24 h</b>.${i + 1 < nL ? '' : ' Dernier palier de chargement.'}`, anim: 1 };
        } }],
        done: (c) => c.d.tabs.p.length >= nL,
        state: (c) => `Paliers de chargement faits : ${Math.min(nL, c.d.tabs.p.length)}/${nL}.`,
        scene: (c) => { const r = (c.d.tabs.p[c.d.tabs.p.length - 1] || { r: 0 }).r; return oedo({ mont: 1, eau: 1, n: 1 + c.d.tabs.p.length, anim: 1, h: r / 24, R: r, drain: c.d.tabs.p.length > 0, lect: `Δh = ${fx(r, 2)} mm` }); },
      },
      {
        t: 'Décharger par paliers',
        faire: `Retire la charge par paliers : <b>${C.DEC.join(' – ')} kPa</b>, en relevant la lecture stabilisée de chaque palier (le gonflement est plus rapide que la compression).`,
        pourquoi: 'La courbe de déchargement donne l\'indice de gonflement C<sub>s</sub> ; sa pente sert aussi à tracer la droite de recompression qui fixe σ\'<sub>p</sub> (LPC n° 13).',
        erreur: 'Décharger d\'un coup jusqu\'à zéro (un seul point, gonflement brutal), oublier de garder l\'éprouvette sous l\'eau.',
        acts: [{ id: 'dec', lab: 'Palier de déchargement suivant', max: nD, run: (c) => {
          const j = c.d.tabs.p.length - nL, x = C.lireDecharge(c.T, j, c.R);
          c.d.tabs.p.push(x);
          return { h: `Déchargement à σ' = ${x.s} kPa : Δh = <b>${fx(x.r, 2)} mm</b> (l'éprouvette regonfle un peu).`, anim: 1 };
        } }],
        done: (c) => c.d.tabs.p.length >= nL + nD,
        state: (c) => `Paliers de déchargement faits : ${Math.max(0, c.d.tabs.p.length - nL)}/${nD}.`,
        scene: (c) => { const r = (c.d.tabs.p[c.d.tabs.p.length - 1] || { r: 0 }).r, j = c.d.tabs.p.length - nL; return oedo({ mont: 1, eau: 1, n: Math.max(1, 8 - 2 * j), h: r / 24, R: r, lect: `Δh = ${fx(r, 2)} mm` }); },
      },
      {
        t: 'Démonter, étuver, peser la masse sèche',
        faire: 'Vide la cuve, démonte la cellule, essuie l\'eau libre, place la bague avec le sol à l\'étuve à 105 °C pendant 24 h, laisse refroidir au dessiccateur et pèse : la masse sèche m<sub>d</sub> = (bague + sol sec) − m<sub>b</sub>.',
        pourquoi: 'm<sub>d</sub> donne la hauteur équivalente des grains H<sub>s</sub> = m<sub>d</sub>/(ρ<sub>s</sub> S), constante pendant tout l\'essai : e<sub>0</sub> = H<sub>0</sub>/H<sub>s</sub> − 1 et chaque e se calcule sans hypothèse sur la saturation (forme intégrée de F11, TD 6 ex. 5).',
        erreur: 'Perdre du sol au démontage (m<sub>d</sub> trop faible, e<sub>0</sub> surestimé) ; peser chaud.',
        acts: [{ id: 'etu', lab: 'Étuver 24 h et peser', max: 1, run: (c) => { c.d.scal.md = c.v.md; return { h: `Masse sèche m<sub>d</sub> = <b>${f(c.v.md, 2)} g</b>. La feuille est complète : passe à l'onglet Calculer.`, c: 'ok' }; } }],
        scene: (c) => X.svg(X.etuve(30, 50, !c.n('etu'), 'étuve 105 °C') + X.tare(110, 100, true) + X.balance(250, 150, c.n('etu') ? 'm_b + m_d' : '— g', { lab: 'balance 0,01 g' }), { h: 200 }),
      },
    ],
    inputs: (R) => {
      const I = [], S = R.S, lp = R.load && R.load[R.load.length - 1];
      I.push({ k: 'e0', lab: 'Indice des vides initial e<sub>0</sub>', u: '', tol: { abs: 0.005 }, val: R.e0, na: 'Il faut D, H₀, ρs et m_d.', ref: 'Cours, § 431 (F11) ; TD 6 ex. 5 (hauteur des grains)',
        how: [`S = \\dfrac{\\pi D^2}{4} = \\dfrac{\\pi\\times ${k(R.D / 10, 2)}^2}{4} = ${k(S, 3)}\\ \\text{cm}^2`, `H_s = \\dfrac{m_d}{\\rho_s\\,S} = \\dfrac{${k(R.md, 2)}}{${k(R.rs, 2)}\\times ${k(S, 3)}} = ${k(R.Hs / 10, 4)}\\ \\text{cm} = ${k(R.Hs, 3)}\\ \\text{mm}`, `e_0 = \\dfrac{H_0}{H_s} - 1 = \\dfrac{${k(R.H0, 2)}}{${k(R.Hs, 3)}} - 1 = ${k(R.e0, 4)}`] });
      I.push({ k: 'Sr', lab: 'Degré de saturation initial S<sub>r</sub> (avec w = (m<sub>1</sub> − m<sub>b</sub> − m<sub>d</sub>)/m<sub>d</sub>)', u: '%', tol: { abs: 1 }, val: R.Sr, ref: 'Cours, chapitre 1 (S<sub>r</sub> e = w G<sub>s</sub>)',
        how: [`w = \\dfrac{m_1 - m_b - m_d}{m_d} = ${k(R.wm, 2)}\\ \\%`, `S_r = \\dfrac{w\\,\\rho_s/\\rho_w}{e_0} = \\dfrac{${k(R.wm / 100, 4)}\\times ${k(R.rs, 2)}}{${k(R.e0, 4)}} = ${k(R.Sr, 1)}\\ \\%`] });
      if (lp) I.push({ k: 'eL', lab: `Indice des vides en fin de palier σ' = ${f(lp.s, 1)} kPa`, u: '', tol: { abs: 0.003 }, val: lp.e, ref: 'Cours, § 431 (F11)', how: [`e = e_0 - (1+e_0)\\dfrac{\\Delta h}{H_0} = ${k(R.e0, 4)} - ${k(1 + R.e0, 4)}\\times\\dfrac{${k(lp.r, 2)}}{${k(R.H0, 2)}} = ${k(lp.e, 4)}`] });
      const V = R.vir || [];
      I.push({ k: 'Cc', lab: 'Indice de compression C<sub>c</sub> (trois derniers paliers de chargement)', u: '', tol: { rel: 0.05 }, tolWhy: 'droite tracée au jugé', val: R.Cc, na: 'Il faut au moins trois paliers sur la partie vierge.', ref: 'Cours, § 431 (F13) ; LPC n° 13 : au moins 3 points alignés',
        how: R.fv ? [`<p>Points de la partie vierge : ${V.map((x) => `(${f(x.s, 1)} kPa ; ${f(x.e, 4)})`).join(', ')} ; droite des moindres carrés e = a + b log σ'.</p>`, `C_c = -\\dfrac{\\Delta e}{\\Delta\\log\\sigma'} = -b = ${k(R.Cc, 4)}`, `<p class="mut">À la main : C<sub>c</sub> = (e<sub>1</sub> − e<sub>3</sub>)/log(σ'<sub>3</sub>/σ'<sub>1</sub>) = (${f(V[0].e, 4)} − ${f(V[2].e, 4)})/log(${f(V[2].s / V[0].s, 0)}) = ${f((V[0].e - V[2].e) / L(V[2].s / V[0].s), 4)}.</p>`] : [] });
      I.push({ k: 'Cs', lab: 'Indice de gonflement C<sub>s</sub> (déchargement)', u: '', tol: { rel: 0.1 }, tolWhy: 'petite pente lue au jugé', val: R.Cs, na: 'Pas de palier de déchargement.', ref: 'Cours, § 431 (définition de C<sub>s</sub>)',
        how: R.fu ? [`<p>Droite des moindres carrés sur le palier maximal et les ${R.unl.length} paliers de déchargement.</p>`, `C_s = -\\dfrac{\\Delta e}{\\Delta\\log\\sigma'} = ${k(R.Cs, 4)}`] : [] });
      I.push({ k: 'spC', lab: 'σ\'<sub>p</sub> — méthode du cours (droite de pente C<sub>s</sub> issue du 1<sup>er</sup> point ∩ droite vierge)', u: 'kPa', tol: { rel: 0.12 }, tolWhy: 'construction graphique', val: R.spC, na: 'C<sub>c</sub> et C<sub>s</sub> nécessaires (C<sub>c</sub> &gt; C<sub>s</sub>).', ref: 'Cours, § 432 (intersection des deux directions asymptotiques) ; LPC n° 13',
        how: isN(R.spC) ? [`e_1 - C_s(x - x_1) = a - C_c\\,x \\quad (x = \\log\\sigma')`, `x = \\dfrac{a - e_1 - C_s\\,x_1}{C_c - C_s} = \\dfrac{${k(R.fv.a, 4)} - ${k(R.load[0].e, 4)} - ${k(R.Cs, 4)}\\times${k(L(R.load[0].s), 4)}}{${k(R.Cc, 4)} - ${k(R.Cs, 4)}} = ${k(L(R.spC), 4)}`, `\\sigma'_p = 10^{x} = ${k(R.spC, 1)}\\ \\text{kPa}`] : [] });
      I.push({ k: 'spK', lab: 'σ\'<sub>p</sub> — construction de Casagrande (à l\'échelle de la figure)', u: 'kPa', tol: { rel: 0.2 }, tolWhy: 'point de plus forte courbure choisi à l\'œil', val: R.spK, na: 'Construction impossible avec ces points.', ref: 'Cours, § 432 (méthode de Casagrande, étape ajoutée) ; corrigé TD 6 ex. 2',
        how: isN(R.spK) ? [`<p>Échelle de la figure : 1 décade de σ' a la même longueur que Δe = λ = ${f(R.lam, 3)}. Point de plus forte courbure M : σ' = ${f(R.M.s, 1)} kPa, e = ${f(R.M.e, 4)} (plus grand changement de pente entre deux segments).</p>`, `\\text{tangente en M : pente } ${k(R.st, 4)}\\ \\text{par décade, soit un angle } \\varphi = ${k(R.phi * 180 / Math.PI, 1)}^\\circ\\ \\text{avec l'horizontale (à l'échelle de la figure)}`, `\\text{bissectrice : } \\lambda\\tan(\\varphi/2) = ${k(R.sb, 4)}\\ \\text{par décade}`, `\\sigma'_p = 10^{\\frac{a - e_M + s_b x_M}{s_b + C_c}} = ${k(R.spK, 1)}\\ \\text{kPa}`] : [] });
      I.push({ k: 'OCR', lab: 'Rapport de surconsolidation OCR = σ\'<sub>p</sub>/σ\'<sub>v0</sub> (σ\'<sub>p</sub> du cours)', u: '', tol: { rel: 0.12 }, val: R.OCR, na: 'σ\'p ou σ\'v0 manquant.', ref: 'Cours, § 432', how: [`OCR = \\dfrac{${k(R.spC, 1)}}{${k(R.sv0, 0)}} = ${k(R.OCR, 3)}`] });
      I.push({ k: 'etat', lab: 'État de consolidation', type: 'choice', opts: ['normalement consolidé', 'surconsolidé', 'sous-consolidé'], val: R.etat || null, ref: 'Cours, § 432 (NC, SC, sous-consolidé)', how: [`<p>OCR = ${f(R.OCR, 2)} : ${R.etat}. Seuils de l'appli : OCR &lt; 0,9 sous-consolidé, 0,9 à 1,2 normalement consolidé (σ'<sub>p</sub> ≈ σ'<sub>v0</sub> à l'incertitude de la construction près), au-delà surconsolidé.</p>`] });
      const M = R.mvI;
      I.push({ k: 'mv', lab: M ? `m<sub>v</sub> sur le palier ${f(M[0].s, 1)} → ${f(M[1].s, 1)} kPa (qui contient σ'<sub>v0</sub>)` : 'm<sub>v</sub>', u: 'MPa⁻¹', tol: { rel: 0.02 }, val: R.mv, na: 'σ\'v0 hors des paliers.', ref: 'Cours, § 431 (F15)',
        how: M ? [`m_v = \\dfrac{-\\Delta e}{(1+e)\\,\\Delta\\sigma'} = \\dfrac{${k(M[0].e, 4)} - ${k(M[1].e, 4)}}{(1 + ${k(M[0].e, 4)})\\times(${k(M[1].s, 1)} - ${k(M[0].s, 1)})} = ${k(R.mv / 1000, 3)}\\ \\text{kPa}^{-1} = ${k(R.mv, 4)}\\ \\text{MPa}^{-1}`] : [] });
      I.push({ k: 'Eoed', lab: 'Module œdométrique E<sub>oed</sub> sur le même palier', u: 'MPa', tol: { rel: 0.02 }, val: R.Eoed, na: 'σ\'v0 hors des paliers.', ref: 'Cours, § 431 (F15)', how: [`E_{oed} = \\dfrac{1}{m_v} = \\dfrac{1}{${k(R.mv, 4)}} = ${k(R.Eoed, 3)}\\ \\text{MPa}`] });
      return I;
    },
    interp: (R) => {
      if (!R.load || R.load.length < 4) return '<p class="empty">Réalise l\'essai (ou saisis tes mesures) pour tracer la courbe.</p>';
      const xl = 10, xh = 3000, S = [];
      S.push({ nom: 'Chargement (24 h)', points: R.load.map((x) => [x.s, x.e]), lisse: true });
      if (R.unl.length) S.push({ nom: 'Déchargement', points: [R.load[R.load.length - 1], ...R.unl].map((x) => [x.s, x.e]), pointille: true });
      const line = (a, b, x1, x2) => [[10 ** x1, a + b * x1], [10 ** x2, a + b * x2]];
      if (R.fv) S.push({ nom: `Droite vierge, Cc = ${f(R.Cc, 3)}`, points: line(R.fv.a, R.fv.b, L(R.vir[0].s) - 1, L(xh)), marques: false });
      if (isN(R.spC)) { const p = R.load[0]; S.push({ nom: `Pente Cs = ${f(R.Cs, 3)} depuis le 1er point`, points: line(p.e + R.Cs * L(p.s), -R.Cs, L(p.s), L(R.spC) + 0.3), marques: false, pointille: true }); }
      if (isN(R.spK)) { const xm = L(R.M.s), em = R.M.e; S.push({ nom: 'Casagrande : tangente, horizontale, bissectrice', points: [[10 ** (xm - 0.4), em - 0.4 * R.st], [10 ** (xm + 0.5), em + 0.5 * R.st]], marques: false, pointille: true }); S.push({ points: [[R.M.s, em], [10 ** (xm + 0.6), em]], marques: false, pointille: true }); S.push({ points: [[R.M.s, em], [R.spK, R.eK]], marques: false, pointille: true }); }
      let h = '<h2>Courbe œdométrique e–log σ\'</h2>' + figBox({ type: 'courbe', titre: 'Indice des vides en fin de palier', x: { titre: 'σ\' (kPa) — échelle log', log: true, min: xl, max: xh }, y: { titre: 'Indice des vides e', min: R.ymin, max: R.ymax }, series: S,
        verticales: isN(R.sv0) ? [{ x: R.sv0, txt: `σ'v0` }] : [], reperes: isN(R.spC) ? [{ x: R.spC, y: R.eP, txt: `σ'p = ${f(R.spC, 0)}` }] : [], horizontales: [{ y: R.e0, txt: `e0 = ${f(R.e0, 3)}` }] });
      h += `<p class="mut">Construction de Casagrande à l'échelle de cette figure (1 décade ↔ Δe = ${f(R.lam, 3)}) : σ'<sub>p</sub> ≈ ${f(R.spK, 0)} kPa ; méthode du cours (intersection des asymptotes) : ${f(R.spC, 0)} kPa.</p>`;
      h += `<div class="kvs kvs-c">${bigVal('e<sub>0</sub>', f(R.e0, 3), '', 'kv-b')}${bigVal('C<sub>c</sub>', f(R.Cc, 3), '', 'kv-b')}${bigVal('C<sub>s</sub>', f(R.Cs, 3), '', 'kv-b')}${bigVal('σ\'<sub>p</sub>', f(R.spC, 0), 'kPa', 'kv-b')}${bigVal('OCR', f(R.OCR, 2), '', 'kv-b')}${bigVal('E<sub>oed</sub>', f(R.Eoed, 2), 'MPa', 'kv-b')}</div>`;
      const o = [`C<sub>c</sub> = ${f(R.Cc, 3)} : sol <b>${R.comp}</b> (cours, tableau 2). C<sub>s</sub>/C<sub>c</sub> = ${f(R.Cs / R.Cc, 2)}.`];
      if (R.etat) o.push(`σ'<sub>v0</sub> = ${f(R.sv0, 0)} kPa et σ'<sub>p</sub> = ${f(R.spC, 0)} kPa : sol <b>${R.etat}</b>. ${R.etat === 'surconsolidé' ? `Tant que σ'<sub>v0</sub> + Δσ' reste sous ${f(R.spC, 0)} kPa, le tassement se calcule avec C<sub>s</sub> seul (F17b) ; au-delà, terme C<sub>s</sub> jusqu'à σ'<sub>p</sub> puis C<sub>c</sub> (F17).` : R.etat === 'normalement consolidé' ? 'Toute surcharge se fait sur la courbe vierge : tassement avec C<sub>c</sub> (F16).' : 'Le sol tasse encore sous son propre poids : vérifie d\'abord l\'essai (remaniement, σ\'<sub>v0</sub>) ; si c\'est confirmé, sol inconstructible sans traitement (cours, § 432).'}`);
      o.push(`Contrôle par la corrélation du cours C<sub>c</sub> ≈ 0,009 (w<sub>L</sub> − 10) : il faudrait w<sub>L</sub> ≈ ${f(R.Cc / 0.009 + 10, 0)} % (à comparer aux limites d'Atterberg du même sol).`);
      return h + `<div class="lab-obs"><div class="lab-obs-h">Conclusion</div>${o.map((x) => `<p>${x}</p>`).join('')}</div>`;
    },
    checks: (R) => {
      const L2 = [];
      L2.push(R.D / R.H0 >= 2.5 && R.H0 >= 12 && R.D >= 35 ? { s: 'ok', t: 'Géométrie de l\'éprouvette', why: `D/H<sub>0</sub> = ${f(R.D / R.H0, 2)} ≥ 2,5, H<sub>0</sub> ≥ 12 mm, D ≥ 35 mm (ISO 17892-5, art. 5.1) : le frottement sur la bague reste faible.` } : { s: isN(R.D / R.H0) ? 'ko' : 'na', t: 'Géométrie de l\'éprouvette', why: 'L\'ISO 17892-5 demande D ≥ 35 mm, H ≥ 12 mm et D/H ≥ 2,5 ; sinon le frottement latéral fausse la contrainte réellement transmise.' });
      L2.push(!isN(R.Sr) ? { s: 'na', t: 'e<sub>0</sub> cohérent avec S<sub>r</sub> = 1', why: 'Masses incomplètes.' } : { s: Math.abs(R.Sr - 100) <= 5 ? 'ok' : Math.abs(R.Sr - 100) <= 10 ? 'warn' : 'ko', t: 'e<sub>0</sub> cohérent avec S<sub>r</sub> = 1', why: `S<sub>r</sub> = w ρ<sub>s</sub>/(ρ<sub>w</sub> e<sub>0</sub>) = ${f(R.Sr, 1)} %. Une argile prélevée sous la nappe est saturée ; seuil de l'appli ± 5 points (valeur usuelle). ${R.Sr > 105 ? 'S<sub>r</sub> &gt; 100 % : sol perdu au démontage (m<sub>d</sub> trop faible), ρ<sub>s</sub> trop faible ou H<sub>0</sub> sous-estimée.' : R.Sr < 95 ? 'S<sub>r</sub> &lt; 100 % : éprouvette desséchée ou non saturée, ρ<sub>s</sub> trop forte ou H<sub>0</sub> surestimée.' : ''}` });
      if (isN(R.w0) && isN(R.wm)) L2.push({ s: Math.abs(R.w0 - R.wm) <= 2 ? 'ok' : 'warn', t: 'Teneur en eau des chutes ≈ teneur en eau de l\'éprouvette', why: `w<sub>0</sub> (chutes) = ${f(R.w0, 1)} % ; w par les masses = ${f(R.wm, 1)} %. Écart ${f(Math.abs(R.w0 - R.wm), 1)} point (seuil de l'appli : 2 points). Un grand écart signale une éprouvette qui a séché pendant le taillage ou une erreur de pesée.` });
      const mono = R.load.every((x, i) => !i || (x.s > R.load[i - 1].s && x.r >= R.load[i - 1].r)) && R.unl.every((x, i) => x.r <= (i ? R.unl[i - 1].r : R.load[R.load.length - 1].r));
      L2.push({ s: R.load.length < 2 ? 'na' : mono ? 'ok' : 'ko', t: 'Sens des lectures', why: mono ? 'Le tassement cumulé croît à chaque chargement et diminue au déchargement (gonflement).' : 'Une lecture recule au chargement ou avance au déchargement : erreur de relevé, de palier ou comparateur déréglé.' });
      const D = R.dur.filter((x) => { const i = R.load.findIndex((y) => y.s === x.s); return i > 0 && isN(R.spC) && R.load[i - 1].s >= 1.3 * R.spC; });
      if (!D.length) L2.push({ s: 'na', t: 'Paliers assez longs (fin de la consolidation primaire)', why: 'Il faut les lectures à 8 h et à 24 h de paliers situés sur la partie vierge.' });
      else { const q = Math.max(...D.map((x) => x.q)); L2.push({ s: q <= 0.2 ? 'ok' : q <= 0.35 ? 'warn' : 'ko', t: 'Paliers assez longs (fin de la consolidation primaire)', why: `Sur la partie vierge, la part du tassement du palier faite entre 8 h et 24 h vaut au plus ${f(q * 100, 0)} %. Après la consolidation primaire il ne reste que la compression secondaire (≈ C<sub>α</sub> log 3, environ 5 à 10 % du palier quand C<sub>α</sub>/C<sub>c</sub> ≈ 0,05). Seuils de l'appli : 20 % (bon), 35 % (à surveiller) ; au-delà le palier a été arrêté trop tôt et le point est trop haut.` }); }
      if (R.fv) { const e = Math.max(...R.fv.res.map(Math.abs)); L2.push({ s: e <= 0.005 ? 'ok' : 'warn', t: 'Trois points alignés sur la courbe vierge', why: `Écart maximal à la droite : ${f(e, 4)} en e (seuil de l'appli 0,005). Le LPC n° 13 demande au moins trois points alignés sur la partie rectiligne pour définir C<sub>c</sub>.` }); }
      if (isN(R.Cc)) L2.push({ s: R.Cc >= 0.02 && R.Cc <= 2.5 ? 'ok' : 'warn', t: 'C<sub>c</sub> dans les ordres de grandeur du cours', why: `C<sub>c</sub> = ${f(R.Cc, 3)} : ${R.comp}. Le cours donne 0,01 à 0,1 pour les sables, 0,1 à 0,25 (kaolinites), 0,25 à 0,8 (illites), 0,8 à 2,5 (montmorillonites).` });
      if (isN(R.Cs) && isN(R.Cc)) { const q = R.Cs / R.Cc; L2.push({ s: q < 1 && q >= 0.04 && q <= 0.35 ? 'ok' : q < 1 ? 'warn' : 'ko', t: 'C<sub>s</sub> &lt; C<sub>c</sub>', why: `C<sub>s</sub>/C<sub>c</sub> = ${f(q, 2)}. Le cours impose C<sub>s</sub> ≪ C<sub>c</sub> ; plage usuelle de l'appli 0,04 à 0,35. ${q >= 1 ? 'Impossible : vérifie le repérage des paliers de déchargement.' : ''}` }); }
      if (isN(R.spC)) L2.push({ s: R.spC > R.load[0].s && R.spC < R.load[R.load.length - 1].s ? 'ok' : 'ko', t: 'Échantillon non remanié (la droite C<sub>s</sub> coupe la courbe)', why: `La droite de pente C<sub>s</sub> issue du premier point coupe la droite vierge à ${f(R.spC, 0)} kPa, entre le premier et le dernier palier. Sinon le LPC n° 13 considère l'échantillon comme remanié.` });
      if (isN(R.OCR)) L2.push({ s: R.OCR >= 0.9 ? 'ok' : 'warn', t: 'σ\'<sub>p</sub> cohérent avec σ\'<sub>v0</sub>', why: `OCR = ${f(R.OCR, 2)}. ${R.OCR < 0.9 ? 'σ\'<sub>p</sub> &lt; σ\'<sub>v0</sub> : anomalie selon le LPC n° 13 (σ\'<sub>v0</sub> mal estimé ou échantillon remanié) avant de conclure à un sol sous-consolidé.' : 'σ\'<sub>p</sub> ≥ σ\'<sub>v0</sub> : un sol a au moins supporté le poids des terres actuel.'}` });
      if (isN(R.spK) && isN(R.spC)) { const q = R.spK / R.spC; L2.push({ s: q > 0.75 && q < 1.33 ? 'ok' : 'warn', t: 'Deux constructions de σ\'<sub>p</sub> concordantes', why: `Casagrande ${f(R.spK, 0)} kPa, méthode du cours ${f(R.spC, 0)} kPa (rapport ${f(q, 2)} ; seuil de l'appli ± 25 %). Un fort désaccord signale une courbe peu marquée (sol remanié) ou un point de courbure mal choisi.` }); }
      if (R.unl.length) { const g = R.unl.every((x) => x.e > R.load[R.load.length - 1].e); L2.push({ s: g ? 'ok' : 'ko', t: 'Gonflement au déchargement', why: g ? 'L\'indice des vides augmente quand on décharge : comportement attendu (pente C<sub>s</sub>).' : 'e diminue au déchargement : lectures ou ordre des paliers à revoir.' }); }
      return L2;
    },
    comprendre: {
      points: ['Chaque point de la courbe est une lecture <b>stabilisée</b> (24 h) : la surpression est dissipée, la contrainte appliquée est effective.', 'La bague empêche toute déformation latérale : Δh/h<sub>0</sub> = Δe/(1 + e<sub>0</sub>), d\'où e = e<sub>0</sub> − (1 + e<sub>0</sub>) Δh/H<sub>0</sub>.', 'e<sub>0</sub> se calcule par la hauteur des grains H<sub>s</sub> = m<sub>d</sub>/(ρ<sub>s</sub> S), et se contrôle par S<sub>r</sub> = w G<sub>s</sub>/e<sub>0</sub> ≈ 1.', 'Les charges sont doublées : les points sont équidistants en log σ\' ; C<sub>c</sub> est la pente <b>par décade</b> de la partie vierge (logarithme décimal).', 'σ\'<sub>p</sub> est la plus grande contrainte effective déjà supportée : on la lit à la cassure de la courbe (asymptotes, ou Casagrande).', 'OCR = σ\'<sub>p</sub>/σ\'<sub>v0</sub> choisit la formule de tassement : C<sub>s</sub> sous σ\'<sub>p</sub>, C<sub>c</sub> au-delà.', 'La qualité de l\'échantillon décide de tout : un sol remanié donne une courbe arrondie, un σ\'<sub>p</sub> trop faible et un C<sub>c</sub> trop faible.'],
      erreurs: [['Échantillon remanié au taillage', 'Cassure effacée : σ\'<sub>p</sub> et C<sub>c</sub> <b>sous-estimés</b>, compression sous σ\'<sub>p</sub> surestimée.'], ['Palier arrêté avant la fin de la consolidation primaire', 'Points trop hauts (e trop grand) ; décalage variable selon les paliers, C<sub>c</sub> faussé.'], ['Paliers trop longs (plusieurs jours)', 'Compression secondaire incluse : courbe plus basse, σ\'<sub>p</sub> un peu plus faible.'], ['Masse sèche perdue au démontage', 'H<sub>s</sub> trop petit : e<sub>0</sub> et tous les e <b>surestimés</b>, S<sub>r</sub> &gt; 100 %.'], ['Déformabilité de l\'appareil non corrigée', 'Δh surestimé, surtout sous fortes charges : C<sub>c</sub> surestimé.'], ['Utiliser e final au lieu de e<sub>0</sub> dans Δh = h<sub>0</sub> Δe/(1 + e<sub>0</sub>)', 'Tassement mal calculé (erreur de quelques %).']],
      oral: [['Pourquoi trace-t-on e en fonction de log σ\' et pas de σ\' ?', 'Parce que la courbe vierge devient alors une droite (pente C<sub>c</sub>) et la recompression une autre droite (pente C<sub>s</sub>) : deux paramètres suffisent à décrire le sol, et la cassure σ\'<sub>p</sub> apparaît nettement.'], ['Pourquoi la contrainte d\'un palier est-elle effective ?', 'Parce qu\'on lit à l\'équilibre : u = 0, donc σ\' = σ = F/S (cours, § 4.3).'], ['À quoi sert le déchargement ?', 'À mesurer C<sub>s</sub> (gonflement) et à tracer la droite de recompression qui fixe σ\'<sub>p</sub> ; il sert aussi pour les terrassements (déchargement du sol).'], ['Un sol a σ\'<sub>v0</sub> = 60 kPa et σ\'<sub>p</sub> = 150 kPa. On ajoute 50 kPa. Quel indice ?', 'σ\'<sub>v0</sub> + Δσ\' = 110 &lt; 150 : on reste sur la recompression, C<sub>s</sub> seul (cours, STOP du § 432).'], ['Pourquoi l\'éprouvette est-elle mince ?', 'Pour que la consolidation de chaque palier se termine en quelques heures (t ∝ H<sub>dr</sub>²) tout en gardant D/H ≥ 2,5 contre le frottement latéral.']],
      quiz: [
        { q: 'Les charges successives d\'un essai œdométrique classique sont…', c: ['augmentées de 50 kPa à chaque palier', 'doublées à chaque palier', 'appliquées en une seule fois', 'augmentées jusqu\'à la rupture'], b: 1, x: 'Rapport d\'incrément égal à 1 (charge doublée), 24 h par palier : les points sont équidistants en log σ\' (LPC n° 13, ASTM D2435).' },
        { q: 'H<sub>0</sub> = 24 mm, e<sub>0</sub> = 1,00, Δh = 1,2 mm. e vaut…', c: ['0,95', '0,90', '0,975', '0,80'], b: 1, x: 'e = e<sub>0</sub> − (1 + e<sub>0</sub>) Δh/H<sub>0</sub> = 1 − 2 × 1,2/24 = 0,90.' },
        { q: 'Entre 200 et 800 kPa (partie vierge), e passe de 0,90 à 0,72. C<sub>c</sub> vaut…', c: ['0,18', '0,30', '0,09', '0,60'], b: 1, x: 'C<sub>c</sub> = 0,18/log(800/200) = 0,18/0,602 = 0,30.' },
        { q: 'σ\'<sub>p</sub> = 180 kPa, σ\'<sub>v0</sub> = 60 kPa. Le sol est…', c: ['normalement consolidé', 'surconsolidé (OCR = 3)', 'sous-consolidé', 'gonflant'], b: 1, x: 'OCR = 180/60 = 3 &gt; 1 : sol surconsolidé.' },
        { q: 'Le degré de saturation calculé avec e<sub>0</sub> vaut 112 %. La cause la plus probable est…', c: ['une argile très plastique', 'du sol perdu au démontage (m<sub>d</sub> trop faible)', 'un palier trop long', 'une charge mal doublée'], b: 1, x: 'Une masse sèche trop faible compte le sol perdu comme de l\'eau : w et e<sub>0</sub> sont surestimés, et S<sub>r</sub> = V<sub>w</sub>/V<sub>v</sub> dépasse 100 %, ce qui est physiquement impossible.' },
      ],
    },
    sources: [SRC5, SRC_TD, SRC_LPC, SRC_ISO, SRC_ASTM, SRC_MUS, { t: 'Valeurs usuelles de l\'appli (non normatives)', note: 'Seuils de S<sub>r</sub> (± 5 points), d\'écart des teneurs en eau (2 points), de durée des paliers (part 8 h–24 h ≤ 20 %), d\'alignement (0,005 en e), de C<sub>s</sub>/C<sub>c</sub> (0,04 à 0,35), de concordance des deux σ\'<sub>p</sub> (± 25 %), d\'état NC (OCR de 0,9 à 1,2) ; échelle de la construction de Casagrande fixée par la figure. Paliers de 12,5 à 1600 kPa : choix de l\'appli conforme au doublement (le LPC commence vers 5 kPa).' }],
  });

  // ---------------------------------------------------------------- palier dans le temps : cv et Cα
  const SC2 = [['s1', 'σ\' du palier précédent σ\'<sub>1</sub>', 'kPa', 0], ['s2', 'σ\' du palier étudié σ\'<sub>2</sub>', 'kPa', 0], ['H', 'Hauteur de l\'éprouvette au début du palier H', 'mm', 2], ['e1', 'Indice des vides au début du palier e<sub>1</sub>', '', 3], ['Cc', 'C<sub>c</sub> de la courbe œdométrique (contrôle)', '', 3]];
  const NT = C.TIMES.length;
  ESSAIS.push({
    k: 'consolidation-cv', t: 'Consolidation d\'un palier : cv et Cα', ch: [5], norme: 'XP P 94-090-1 / NF EN ISO 17892-5', famille: 'Compressibilité', lab: 'consol',
    d: 'Lectures du comparateur de 6 s à 24 h sur un palier, méthodes de Casagrande (log t, t<sub>50</sub>) et de Taylor (√t, t<sub>90</sub>), coefficient de consolidation c<sub>v</sub>, compression secondaire C<sub>α</sub>, contrôle par la série de Terzaghi.',
    ico: '<path d="M8 8v50h66" stroke-width="1.3"/><path d="M10 12C22 13 28 18 34 30S48 46 72 50" stroke-width="2"/><path d="M8 30h26M34 30v28" stroke-width="1" stroke-dasharray="3 3"/>',
    solTxt: (T) => `${T.type}, palier ${T.s1} → ${T.s2} kPa`,
    prep: {
      but: '<p>Mesurer la <b>vitesse</b> du tassement : le coefficient de consolidation c<sub>v</sub> donne le temps de tassement d\'une couche, t = T<sub>v</sub> H<sub>dr</sub>²/c<sub>v</sub> (F29), et décide s\'il faut des drains ou un préchargement. Le même palier donne l\'indice de compression secondaire C<sub>α</sub> (tassement différé de fluage) et, avec m<sub>v</sub>, une estimation de la perméabilité k = c<sub>v</sub> m<sub>v</sub> γ<sub>w</sub> (F21).</p>',
      principe: '<p>Pendant un palier, la charge est d\'abord portée par l\'eau, qui s\'évacue par les deux pierres poreuses : le tassement suit la théorie de Terzaghi, Δh(t) = U(T<sub>v</sub>) Δh<sub>100</sub>, avec T<sub>v</sub> = c<sub>v</sub> t/H<sub>dr</sub>² et <b>H<sub>dr</sub> = H/2</b> (drainage par les deux faces). U ne dépend que de T<sub>v</sub> : en comparant la courbe mesurée à la courbe théorique en un point repère, on obtient c<sub>v</sub>. Casagrande repère U = 50 % (T<sub>v</sub> = 0,197) sur la courbe Δh–log t ; Taylor repère U = 90 % (T<sub>v</sub> = 0,848) sur la courbe Δh–√t, où le début est une droite (U ≈ 2√(T<sub>v</sub>/π) jusque vers 60 %). Après la consolidation primaire, le tassement continue en ligne droite en log t : c\'est la compression secondaire.</p>',
      grandeurs: [['t', 'temps depuis l\'application de la charge', 'min', 1], ['Δh(t)', 'lecture du comparateur depuis le début du palier', 'mm', 1], ['H, e<sub>1</sub>', 'hauteur et indice des vides au début du palier', 'mm, —', 1], ['d<sub>0</sub>, d<sub>100</sub>', 'lectures à 0 % et 100 % de consolidation primaire (constructions)', 'mm'], ['t<sub>50</sub>, t<sub>90</sub>', 'temps à 50 % et 90 % de consolidation', 'min'], ['c<sub>v</sub>', 'coefficient de consolidation 0,197 H<sub>dr</sub>²/t<sub>50</sub> ou 0,848 H<sub>dr</sub>²/t<sub>90</sub>', 'm²/s'], ['C<sub>α</sub>', 'Δe par cycle de log t après le primaire', '—'], ['k', 'perméabilité c<sub>v</sub> m<sub>v</sub> γ<sub>w</sub>', 'm/s']],
      schema: () => oedo({ mont: 1, eau: 1, n: 6, drain: 1, h: 0.25, R: 0.35, clock: 't', lect: 'comparateur 1/1000 mm' }),
      materiel: ['l\'œdomètre de l\'essai de compressibilité, en cours d\'essai (éprouvette consolidée sous le palier précédent) ;', 'comparateur au 1/1000 mm ou capteur de déplacement (le LPC exige au moins le 1/100 mm ; les premières lectures demandent plus de finesse) ;', 'chronomètre déclenché au moment exact où l\'on pose la charge ;', 'feuille de lectures préparée aux instants 6 s, 15 s, 30 s, 1, 2, 4, 8, 15, 30 min, 1, 2, 4, 8 et 24 h.'],
      echantillon: '<p>On choisit un palier situé <b>sur la partie vierge</b> (au-delà de σ\'<sub>p</sub>) : c\'est là que le LPC n° 13 exploite c<sub>v</sub>, le tassement y est grand et la courbe nette. L\'éprouvette reste saturée sous l\'eau de la cuve. On note sa hauteur H et son indice des vides e<sub>1</sub> au début du palier (fin du palier précédent).</p>',
    },
    sheet: {
      scal: SC2.map(([kk, lab, u, dec]) => ({ k: kk, lab, u, dec })),
      tabs: [{ id: 't', t: 'Lectures du comparateur pendant le palier', rowHead: 'Instant', dyn: true, newRow: () => ({ t: '', r: '' }), rowLab: (r) => (isN(+r.t) && r.t !== '' ? (+r.t === 0 ? '0' : tl(+r.t)) : '—'),
        cols: [{ k: 't', lab: 't', u: 'min', dec: 2 }, { k: 'r', lab: 'Δh', u: 'mm', dec: 3 }, { k: 'sq', lab: '√t', u: '√min', dec: 3, calc: (r) => Math.sqrt(+r.t) }, { k: 'lg', lab: 'log t', u: '', dec: 3, calc: (r) => (+r.t > 0 ? L(+r.t) : NaN) }] }],
    },
    blank: () => ({ scal: Object.fromEntries(SC2.map((x) => [x[0], ''])), tabs: { t: [] } }),
    mesInit: (d) => { if (!d.tabs.t || !d.tabs.t.length) d.tabs.t = C.TIMES.map((t) => ({ t, r: '' })); return d; },
    gen: (R) => C.genPal(R),
    calc: (d) => C.palier(d),
    steps: [
      {
        t: 'Préparer le palier et faire le zéro',
        faire: 'L\'éprouvette a fini de se consolider sous le palier précédent σ\'<sub>1</sub> (24 h). Note sa hauteur H et son indice des vides e<sub>1</sub> (feuille de l\'essai de compressibilité), prépare les poids du palier σ\'<sub>2</sub> = 2 σ\'<sub>1</sub>, et remets le comparateur à zéro (ou note la lecture de départ).',
        pourquoi: 'Les lectures du palier sont comptées depuis cet instant : la courbe Δh(t) ne contient que le tassement dû à l\'incrément Δσ\' = σ\'<sub>2</sub> − σ\'<sub>1</sub>. H donne la longueur de drainage H<sub>dr</sub> = H/2.',
        erreur: 'Prendre H<sub>0</sub> du début de l\'essai au lieu de la hauteur au début du palier : H<sub>dr</sub> trop grand et c<sub>v</sub> surestimé (en H<sub>dr</sub>²).',
        acts: [{ id: 'zero', lab: 'Noter H, e<sub>1</sub> et faire le zéro', max: 1, run: (c) => {
          Object.assign(c.d.scal, { s1: c.T.s1, s2: c.T.s2, H: c.T.H, e1: c.T.e1, Cc: c.T.CcL }); c.d.tabs.t.push({ t: 0, r: 0 });
          return `σ'<sub>1</sub> = ${c.T.s1} kPa → σ'<sub>2</sub> = ${c.T.s2} kPa ; H = ${f(c.T.H, 2)} mm, e<sub>1</sub> = ${f(c.T.e1, 3)} ; C<sub>c</sub> de l'essai = ${f(c.T.CcL, 3)}. Comparateur à 0,000 mm.`;
        } }],
        scene: (c) => oedo({ mont: 1, eau: 1, n: 4, h: 0.15, lect: c.n('zero') ? 'Δh = 0,000 mm' : 'comparateur', clock: c.n('zero') ? '0 s' : undefined }),
      },
      {
        t: 'Poser la charge et déclencher le chronomètre',
        faire: 'Pose les poids du nouveau palier d\'un seul geste, sans choc, en moins de 2 s, et déclenche le chronomètre <b>au même instant</b>.',
        pourquoi: 'La théorie suppose une charge instantanée (t = 0 au moment du chargement). Les premières lectures, à quelques secondes, sont très sensibles à l\'origine des temps.',
        erreur: 'Déclencher le chronomètre en retard (les premiers points glissent vers la gauche en log t) ou poser la charge avec un choc (compression initiale parasite).',
        acts: [{ id: 'load', lab: 'Poser la charge (t = 0)', max: 1, run: () => ({ h: 'Charge posée, chronomètre lancé. L\'eau commence à sortir par les deux pierres poreuses.', anim: 1 }) }],
        scene: (c) => oedo({ mont: 1, eau: 1, n: c.n('load') ? 5 : 4, anim: 1, h: 0.15, drain: c.n('load') > 0, lect: 'Δh = 0,000 mm', clock: '0 s' }),
      },
      {
        t: 'Lire le comparateur aux instants prévus',
        faire: 'Relève Δh à <b>6 s, 15 s, 30 s, 1, 2, 4, 8, 15, 30 min, 1, 2, 4, 8 et 24 h</b> (instants doublés environ : points réguliers en log t). Note l\'instant <b>réel</b> si tu lis en retard.',
        pourquoi: 'Les lectures rapprochées du début décrivent la partie parabolique (Taylor, zéro corrigé) ; celles de 1 à 24 h décrivent la fin du primaire et la compression secondaire (Casagrande, C<sub>α</sub>).',
        erreur: 'Rater les lectures de 6 s à 1 min (Taylor et le zéro corrigé deviennent impossibles), noter l\'instant prévu au lieu de l\'instant réel.',
        acts: [{ id: 'lire', lab: 'Lire à l\'instant suivant', en: (c) => c.d.tabs.t.length < NT, run: (c) => {
          const t = C.TIMES[c.d.tabs.t.length], r = C.lireTemps(c.T, t, c.R);
          c.d.tabs.t.push({ t, r });
          return `t = <b>${tl(t)}</b> : Δh = <b>${fx(r, 3)} mm</b>.`;
        } }],
        done: (c) => c.d.tabs.t.length >= NT,
        state: (c) => (c.d.tabs.t.length < NT ? `Prochaine lecture : ${tl(C.TIMES[c.d.tabs.t.length])} (${c.d.tabs.t.length - 1}/${NT - 1} faites).` : 'Toutes les lectures sont faites.'),
        scene: (c) => { const L0 = c.d.tabs.t[c.d.tabs.t.length - 1] || { t: 0, r: 0 }; return oedo({ mont: 1, eau: 1, n: 5, h: 0.15 + L0.r / 20, R: L0.r, drain: L0.t < 240, lect: `Δh = ${fx(L0.r, 3)} mm`, clock: L0.t ? tl(L0.t) : '0 s' }); },
      },
      {
        t: 'Clore le palier',
        faire: 'À 24 h, vérifie que les dernières lectures (4, 8, 24 h) avancent régulièrement en log t (compression secondaire seule). Le palier suivant peut alors être posé ; garde la lecture de 24 h comme lecture finale du palier pour la courbe œdométrique.',
        pourquoi: 'Si le tassement accélère encore entre 8 h et 24 h, la consolidation primaire n\'est pas finie : il faudrait prolonger le palier, et ni d<sub>100</sub> ni C<sub>α</sub> ne seraient mesurables.',
        erreur: 'Clore le palier sans regarder la courbe Δh–log t.',
        acts: [{ id: 'fin', lab: 'Contrôler et clore le palier', max: 1, run: (c) => { const P = c.d.tabs.t, a = P[NT - 3].r, b = P[NT - 2].r, e = P[NT - 1].r; return { h: `Lectures 4 h, 8 h, 24 h : ${fx(a, 3)} ; ${fx(b, 3)} ; ${fx(e, 3)} mm. Avance par décade ≈ ${f((e - b) / L(3), 3)} mm (8–24 h) contre ${f((b - a) / L(2), 3)} mm (4–8 h) : régime secondaire.`, c: 'ok' }; } }],
        scene: () => oedo({ mont: 1, eau: 1, n: 5, h: 0.3, R: 0.5, lect: 'palier terminé', clock: '24 h' }),
      },
    ],
    inputs: (R) => {
      const I = [], Hm = R.Hdr / 1000, cv8 = (v) => v * 1e8;
      I.push({ k: 'd0', lab: 'Zéro corrigé d<sub>0</sub> (U = 0 %)', u: 'mm', tol: { abs: 0.004 }, val: R.d0, ref: 'Cours, § 4.4, méthode de Casagrande (construction de S<sub>c</sub>, étape ajoutée)',
        how: isN(R.t1) ? [`<p>Début parabolique : avec t<sub>1</sub> = ${tl(R.t1)} et 4 t<sub>1</sub> = ${tl(4 * R.t1)}, on reporte au-dessus de la lecture à t<sub>1</sub> l'écart entre les lectures à t<sub>1</sub> et 4 t<sub>1</sub>.</p>`, `d_0 = 2\\,\\Delta h(t_1) - \\Delta h(4t_1) = 2\\times${k(R.r1, 3)} - ${k(R.r4, 3)} = ${k(R.d0, 4)}\\ \\text{mm}`] : ['<p>Pas de couple de lectures t<sub>1</sub>, 4 t<sub>1</sub> : d<sub>0</sub> = lecture à t = 0.</p>'] });
      I.push({ k: 'd100', lab: 'd<sub>100</sub> (fin de la consolidation primaire, Casagrande)', u: 'mm', tol: { abs: 0.01 }, tolWhy: 'intersection de deux droites tracées', val: R.d100, na: 'Tangente et droite secondaire non sécantes.', ref: 'Cours, § 4.4 (construction de H<sub>100</sub>)',
        how: R.fs ? [`<p>Droite de compression secondaire (lectures de ${R.P.slice(-3).map((x) => tl(x.t)).join(', ')}) : Δh = ${f(R.fs.a, 4)} + ${f(R.fs.b, 4)} log t. Tangente de plus forte pente (entre ${tl(R.P[R.tg.i].t)} et ${tl(R.P[R.tg.i + 1].t)}) : ${f(R.tg.m, 4)} mm par décade.</p>`, `\\log t_{100} = \\dfrac{a_s - \\Delta h_i + m\\,x_i}{m - b_s} = ${k(L(R.t100), 4)} \\Rightarrow t_{100} = ${k(R.t100, 2)}\\ \\text{min}`, `d_{100} = a_s + b_s\\log t_{100} = ${k(R.d100, 4)}\\ \\text{mm}`] : [] });
      I.push({ k: 't50', lab: 't<sub>50</sub> (lu sous d<sub>50</sub> = (d<sub>0</sub> + d<sub>100</sub>)/2)', u: 'min', tol: { rel: 0.12 }, tolWhy: 'lecture graphique en log t', val: R.t50, na: 'd₅₀ non encadré par deux lectures.', ref: 'Cours, § 4.4 (F28)',
        how: [`d_{50} = \\dfrac{${k(R.d0, 4)} + ${k(R.d100, 4)}}{2} = ${k(R.d50, 4)}\\ \\text{mm}`, '<p>Interpolation linéaire en log t entre les deux lectures qui encadrent d<sub>50</sub>.</p>', `t_{50} = ${k(R.t50, 3)}\\ \\text{min} = ${k(R.t50 * 60, 1)}\\ \\text{s}`] });
      I.push({ k: 'cvC', lab: 'c<sub>v</sub> par Casagrande', u: '× 10⁻⁸ m²/s', tol: { rel: 0.12 }, val: cv8(R.cvC), na: 't₅₀ manquant.', ref: 'Cours, § 4.4 (F28) : H<sub>dr</sub> = demi-épaisseur de l\'éprouvette',
        how: [`H_{dr} = \\dfrac{H}{2} = \\dfrac{${k(R.H, 2)}}{2} = ${k(R.Hdr, 3)}\\ \\text{mm}`, `c_v = 0{,}197\\,\\dfrac{H_{dr}^2}{t_{50}} = 0{,}197\\times\\dfrac{(${k(Hm, 5)})^2}{${k(R.t50 * 60, 1)}} = ${k(R.cvC, 3)}\\ \\text{m}^2/\\text{s}`, `= ${k(cv8(R.cvC), 3)}\\times10^{-8}\\ \\text{m}^2/\\text{s} = ${k(R.cvC * 3.156e7, 3)}\\ \\text{m}^2/\\text{an}`] });
      I.push({ k: 't90', lab: 't<sub>90</sub> par Taylor (droite D<sub>2</sub> aux abscisses × 1,15)', u: 'min', tol: { rel: 0.12 }, tolWhy: 'construction graphique en √t', val: R.t90, na: 'Construction de Taylor impossible.', ref: 'Cours, § 4.4 (F28b) ; LPC n° 13',
        how: R.D1 ? [`<p>D<sub>1</sub> : droite des ${R.kT} premières lectures alignées (de ${tl(R.P[0].t)} à ${tl(R.P[R.kT - 1].t)}) : Δh = ${f(R.D1.a, 4)} + ${f(R.D1.b, 4)} √t. D<sub>2</sub> part du même point avec une pente 1,15 fois plus faible.</p>`, `D_2 : \\Delta h = ${k(R.D1.a, 4)} + \\dfrac{${k(R.D1.b, 4)}}{1{,}15}\\sqrt t`, `\\sqrt{t_{90}} = ${k(R.st90, 4)} \\Rightarrow t_{90} = ${k(R.t90, 3)}\\ \\text{min}`] : [] });
      I.push({ k: 'cvT', lab: 'c<sub>v</sub> par Taylor', u: '× 10⁻⁸ m²/s', tol: { rel: 0.12 }, val: cv8(R.cvT), na: 't₉₀ manquant.', ref: 'Cours, § 4.4 (F28b)',
        how: [`c_v = 0{,}848\\,\\dfrac{H_{dr}^2}{t_{90}} = 0{,}848\\times\\dfrac{(${k(Hm, 5)})^2}{${k(R.t90 * 60, 1)}} = ${k(R.cvT, 3)}\\ \\text{m}^2/\\text{s} = ${k(cv8(R.cvT), 3)}\\times10^{-8}\\ \\text{m}^2/\\text{s}`] });
      I.push({ k: 'U8', lab: 'U théorique à t = 8 min avec c<sub>v</sub> de Casagrande (série de Terzaghi)', u: '%', tol: { abs: 1.5 }, tolWhy: 'lecture sur l\'abaque U(T<sub>v</sub>)', val: R.U8, ref: 'Cours, § 4.4 (F23b, F24)',
        how: [`T_v = \\dfrac{c_v\\,t}{H_{dr}^2} = \\dfrac{${k(R.cvC, 3)}\\times 480}{(${k(Hm, 5)})^2} = ${k(R.cvC * 480 / (Hm * Hm), 4)}`, `U = 1 - \\sum_{m\\ge0}\\dfrac{2}{M^2}e^{-M^2T_v},\\ M = \\tfrac{\\pi}{2}(2m+1) \\;\\Rightarrow\\; U = ${k(R.U8, 2)}\\ \\%`] });
      I.push({ k: 'Ca', lab: 'Indice de compression secondaire C<sub>α</sub>', u: '', tol: { rel: 0.1 }, val: R.Ca, na: 'Il faut les trois dernières lectures.', ref: 'Cours, consolidation secondaire (F30)',
        how: R.fs ? [`\\Delta h \\text{ par décade de } t = b_s = ${k(R.fs.b, 4)}\\ \\text{mm}`, `C_\\alpha = \\dfrac{\\Delta e}{\\Delta\\log t} = b_s\\,\\dfrac{1+e_1}{H} = ${k(R.fs.b, 4)}\\times\\dfrac{${k(1 + R.e1, 3)}}{${k(R.H, 2)}} = ${k(R.Ca, 4)}`] : [] });
      I.push({ k: 'k', lab: 'Perméabilité k = c<sub>v</sub> m<sub>v</sub> γ<sub>w</sub> (c<sub>v</sub> de Casagrande, m<sub>v</sub> du palier)', u: '× 10⁻¹⁰ m/s', tol: { rel: 0.12 }, val: R.k * 1e10, ref: 'Cours, F15 et F21 (c<sub>v</sub> = k E<sub>oed</sub>/γ<sub>w</sub>), γ<sub>w</sub> = 10 kN/m³',
        how: [`m_v = \\dfrac{d_{100}/H}{\\sigma'_2 - \\sigma'_1} = \\dfrac{${k(R.d100, 4)}/${k(R.H, 2)}}{${k(R.s2 - R.s1, 0)}} = ${k(R.mv, 3)}\\ \\text{kPa}^{-1}`, `k = c_v\\,m_v\\,\\gamma_w = ${k(R.cvC, 3)}\\times${k(R.mv, 3)}\\times 10 = ${k(R.k, 3)}\\ \\text{m/s}`] });
      return I;
    },
    interp: (R) => {
      if (!R.P || R.P.length < 6 || R.err) return '<p class="empty">Réalise l\'essai (ou saisis tes mesures) pour tracer les courbes.</p>';
      const pts = R.P.map((x) => [x.t, x.r]), ymax = Math.max(...R.P.map((x) => x.r)) * 1.08, Y = { titre: 'Tassement Δh (mm)', min: 0, max: Math.ceil(ymax * 100) / 100, inverse: true };
      const S = [{ nom: 'Lectures', points: pts, lisse: true }];
      if (R.fs && isN(R.t100)) {
        const ln = (a, b, x1, x2) => [[10 ** x1, a + b * x1], [10 ** x2, a + b * x2]];
        S.push({ nom: 'Tangente et droite secondaire', points: ln(R.tg.r - R.tg.m * R.tg.x, R.tg.m, R.tg.x - 0.5, L(R.t100) + 0.3), marques: false, pointille: true });
        S.push({ points: ln(R.fs.a, R.fs.b, L(R.t100) - 0.6, L(1440)), marques: false, pointille: true });
      }
      let h = '<h2>Méthode de Casagrande : Δh–log t</h2>' + figBox({ type: 'courbe', titre: 'Tassement en fonction de log t', x: { titre: 't (min) — échelle log', log: true, min: 0.1, max: 2000 }, y: Y, series: S,
        horizontales: [{ y: R.d0, txt: 'd0' }, { y: R.d50, txt: 'd50' }, { y: R.d100, txt: 'd100' }].filter((x) => isN(x.y)), verticales: isN(R.t50) ? [{ x: R.t50, txt: `t50 = ${f(R.t50, 2)} min` }] : [] });
      const sm = Math.min(Math.sqrt(1440), Math.max(Math.sqrt(30), 2.2 * (R.st90 || 3))), P2 = R.P.filter((x) => Math.sqrt(x.t) <= sm + 1e-9).map((x) => [Math.sqrt(x.t), x.r]), S2 = [{ nom: 'Lectures', points: P2, lisse: true }];
      if (R.D1) { S2.push({ nom: 'D1', points: [[0, R.D1.a], [sm, R.D1.a + R.D1.b * sm]], marques: false }); S2.push({ nom: 'D2 (abscisses × 1,15)', points: [[0, R.D1.a], [sm, R.D1.a + R.D1.b / 1.15 * sm]], marques: false, pointille: true }); }
      h += '<h2>Méthode de Taylor : Δh–√t</h2>' + figBox({ type: 'courbe', titre: 'Tassement en fonction de √t', x: { titre: '√t (√min)', min: 0, max: Math.ceil(sm) }, y: { ...Y, max: Math.ceil(Math.max(...P2.map((p) => p[1]), R.D1 ? R.D1.a : 0) * 108) / 100 }, series: S2, verticales: isN(R.st90) ? [{ x: R.st90, txt: `√t90 = ${f(R.st90, 2)}` }] : [] });
      if (R.Ucmp && R.Ucmp.length > 2) {
        const tv = []; for (let x = -3; x <= 0.5; x += 0.05) tv.push([10 ** x, 100 * C.U(10 ** x)]);
        h += '<h2>Contrôle par la théorie de Terzaghi</h2>' + figBox({ type: 'courbe', titre: 'U mesuré et U(Tv) théorique', x: { titre: 'Tv (c_v de Casagrande) — échelle log', log: true, min: 0.001, max: 3 }, y: { titre: 'U (%)', min: 0, max: 110 }, series: [{ nom: 'Série exacte de Terzaghi', points: tv, marques: false }, { nom: 'Mesures (d0, d100 de Casagrande)', points: R.Ucmp.filter((x) => x.Tv > 0.001).map((x) => [x.Tv, 100 * x.Um]), trait: false }] });
      }
      h += `<div class="kvs kvs-c">${bigVal('c<sub>v</sub> Casagrande', f(R.cvC * 1e8, 2), '10⁻⁸ m²/s', 'kv-b')}${bigVal('c<sub>v</sub> Taylor', f(R.cvT * 1e8, 2), '10⁻⁸ m²/s', 'kv-b')}${bigVal('C<sub>α</sub>', f(R.Ca, 4), '', 'kv-b')}${bigVal('k', sci(R.k), 'm/s', 'kv-b')}</div>`;
      const cv = (R.cvC + R.cvT) / 2, t1 = 0.197 * 25 / cv / 86400 / 365.25, t9 = 0.848 * 25 / cv / 86400 / 365.25;
      return h + `<div class="lab-obs"><div class="lab-obs-h">Conclusion</div><p>c<sub>v</sub> ≈ ${sci(cv)} m²/s (${f(cv * 3.156e7, 2)} m²/an) : ${cv > 2e-7 ? 'consolidation rapide (argile peu plastique, kaolinite)' : cv > 1e-7 ? 'ordre de grandeur des illites et argiles sableuses' : 'consolidation lente (argile plastique, montmorillonite)'} (cours, § 4.5).</p><p>Sur le chantier, une couche de 10 m drainée par ses deux faces (H<sub>dr</sub> = 5 m) atteindrait U = 50 % en ${f(t1, 1)} an(s) et U = 90 % en ${f(t9, 1)} an(s) (t = T<sub>v</sub> H<sub>dr</sub>²/c<sub>v</sub>, F29). ${t9 > 2 ? 'Durée longue : drains verticaux ou préchargement à étudier.' : ''}</p><p>C<sub>α</sub> = ${f(R.Ca, 4)}${isN(R.CcL) ? ` ; C<sub>α</sub>/C<sub>c</sub> = ${f(R.Ca / R.CcL, 3)} (le cours donne environ 0,05 pour les argiles normalement consolidées)` : ''}.</p></div>`;
    },
    checks: (R) => {
      const L2 = [];
      if (!R.P || R.P.length < 6 || R.err) return [{ s: 'na', t: 'Lectures', why: R.err || 'Pas assez de lectures.' }];
      const tm = R.P[R.P.length - 1].t, cr = R.P.every((x, i) => !i || (x.t > R.P[i - 1].t && x.r >= R.P[i - 1].r - 0.002));
      L2.push({ s: cr ? 'ok' : 'ko', t: 'Lectures croissantes dans le temps', why: cr ? 'Le tassement ne recule jamais (à 2 µm près, résolution et bruit du comparateur).' : 'Une lecture recule : instant mal noté, comparateur bousculé ou erreur de recopie.' });
      L2.push({ s: tm >= 1440 && R.P[0].t <= 0.25 ? 'ok' : 'warn', t: 'Programme de lectures complet', why: `Première lecture à ${tl(R.P[0].t)}, dernière à ${tl(tm)}. Il faut des lectures dès les premières secondes (Taylor, zéro corrigé) et jusqu'à 24 h (LPC n° 13 : 15 s à 24 h ; l'appli ajoute 6 s).` });
      if (isN(R.cvC) && isN(R.cvT)) { const q = R.cvT / R.cvC; L2.push({ s: q > 0.67 && q < 1.5 ? 'ok' : 'warn', t: 'Accord des méthodes de Casagrande et de Taylor', why: `c<sub>v</sub> Taylor / c<sub>v</sub> Casagrande = ${f(q, 2)}. Les deux repèrent le même phénomène à deux niveaux de U ; un écart de plus de 50 % (seuil de l'appli) signale une courbe éloignée de la théorie (compression secondaire forte, lectures du début manquantes, mauvais zéro). Le LPC préfère Taylor quand la compression secondaire est forte.` }); }
      if (R.Ucmp && R.Ucmp.length > 2) { const e = Math.max(...R.Ucmp.map((x) => Math.abs(x.Um - x.Ut))); L2.push({ s: e <= 0.08 ? 'ok' : e <= 0.15 ? 'warn' : 'ko', t: 'U mesuré conforme à U(T<sub>v</sub>) de Terzaghi', why: `Écart maximal entre U mesuré = (Δh − d<sub>0</sub>)/(d<sub>100</sub> − d<sub>0</sub>) et U(T<sub>v</sub>) de la série exacte du cours, avec c<sub>v</sub> de Casagrande : ${f(e * 100, 1)} points (seuils de l'appli 8 et 15). Le sol suit ${e <= 0.08 ? 'bien' : 'mal'} la théorie de la consolidation primaire.` }); }
      if (isN(R.ci)) L2.push({ s: R.ci <= 0.15 ? 'ok' : R.ci <= 0.3 ? 'warn' : 'ko', t: 'Compression initiale limitée', why: `Tassement « instantané » d<sub>0</sub> = ${f(R.d0 - R.r0, 3)} mm, soit ${f(R.ci * 100, 0)} % du tassement primaire. Une forte compression initiale (seuil de l'appli 15 %) signale de l'air (sol non saturé), un mauvais contact des pierres ou un choc au chargement.` });
      if (isN(R.U60)) L2.push({ s: R.U60 >= 0.45 && R.U60 <= 0.8 ? 'ok' : 'warn', t: 'Partie rectiligne de Taylor jusque vers 60 %', why: `La dernière lecture retenue pour D<sub>1</sub> est à U ≈ ${f(R.U60 * 100, 0)} %. Le LPC n° 13 demande de vérifier que la fin de la partie linéaire est proche de 60 % ; sinon on reprend le choix des points.` });
      if (isN(R.t50) && isN(R.d0)) { const P4 = R.P.find((x) => Math.abs(x.t - 4 * R.t1) <= 0.08 * R.t1); const u = P4 ? (P4.r - R.d0) / (R.d100 - R.d0) : NaN; L2.push({ s: u <= 0.6 ? 'ok' : 'warn', t: 'Zéro corrigé pris dans la partie parabolique', why: `À 4 t<sub>1</sub> = ${tl(4 * R.t1)}, U ≈ ${f(u * 100, 0)} %. La construction suppose Δh ∝ √t, vraie jusque vers 60 % ; au-delà, d<sub>0</sub> est faux.` }); }
      if (isN(R.t100)) L2.push({ s: R.t100 < R.P[R.P.length - 3].t ? 'ok' : 'warn', t: 'Fin du primaire atteinte bien avant 24 h', why: `t<sub>100</sub> ≈ ${tl(R.t100)} : les trois dernières lectures (${R.P.slice(-3).map((x) => tl(x.t)).join(', ')}) sont ${R.t100 < R.P[R.P.length - 3].t ? 'toutes' : 'pas toutes'} après la fin du primaire, ce qu'il faut pour C<sub>α</sub> et pour d<sub>100</sub>.` });
      const cv = R.cvC;
      if (isN(cv)) L2.push({ s: cv >= 1e-8 && cv <= 5e-6 ? 'ok' : 'warn', t: 'c<sub>v</sub> dans les ordres de grandeur du cours', why: `c<sub>v</sub> = ${sci(cv)} m²/s ; le cours donne de 2·10<sup>−8</sup> (montmorillonites) à 5·10<sup>−6</sup> m²/s (limons).` });
      if (isN(R.Ca) && isN(R.CcL)) { const q = R.Ca / R.CcL; L2.push({ s: q >= 0.02 && q <= 0.1 ? 'ok' : 'warn', t: 'C<sub>α</sub>/C<sub>c</sub> ≈ 0,05', why: `C<sub>α</sub>/C<sub>c</sub> = ${f(q, 3)}. Le cours indique un rapport à peu près constant, de l'ordre de 0,05 pour les argiles normalement consolidées (plage de l'appli 0,02 à 0,10).` }); }
      return L2;
    },
    comprendre: {
      points: ['U ne dépend que de T<sub>v</sub> = c<sub>v</sub> t/H<sub>dr</sub>² : un repère de la courbe mesurée (50 % ou 90 %) suffit pour obtenir c<sub>v</sub>.', 'À l\'œdomètre, l\'éprouvette est drainée par ses deux faces : <b>H<sub>dr</sub> = H/2</b>, avec H la hauteur au début du palier.', 'Casagrande : courbe Δh–log t ; d<sub>100</sub> à l\'intersection de la tangente d\'inflexion et de la droite secondaire, d<sub>0</sub> par la parabole (t<sub>1</sub>, 4 t<sub>1</sub>), t<sub>50</sub> sous d<sub>50</sub>, c<sub>v</sub> = 0,197 H<sub>dr</sub>²/t<sub>50</sub>.', 'Taylor : courbe Δh–√t ; D<sub>1</sub> sur la partie rectiligne, D<sub>2</sub> aux abscisses × 1,15, t<sub>90</sub> à l\'intersection avec la courbe, c<sub>v</sub> = 0,848 H<sub>dr</sub>²/t<sub>90</sub>.', 'Le facteur 1,15 vient de la théorie : à U = 90 %, √T<sub>v</sub> vaut 1,15 fois la valeur que donnerait le début rectiligne U = 2√(T<sub>v</sub>/π).', 'Après le primaire, Δh avance en ligne droite en log t : C<sub>α</sub> = Δe par décade de temps.', 'c<sub>v</sub> mesuré sur 1 cm d\'éprouvette sert pour des couches de plusieurs mètres : le temps varie comme H<sub>dr</sub>².'],
      erreurs: [['Prendre H<sub>dr</sub> = H (simple drainage) à l\'œdomètre', 'c<sub>v</sub> <b>4 fois trop grand</b>.'], ['Prendre H<sub>0</sub> du début de l\'essai au lieu de H au début du palier', 'H<sub>dr</sub> trop grand : c<sub>v</sub> surestimé (souvent 10 à 40 %).'], ['Chronomètre déclenché en retard', 'Premières lectures attribuées à des temps trop courts : d<sub>0</sub> et la pente de D<sub>1</sub> faussés, c<sub>v</sub> de Taylor surtout.'], ['Lectures du début manquantes', 'Construction de Taylor impossible, zéro corrigé arbitraire.'], ['Palier arrêté trop tôt', 'Pas de droite secondaire : d<sub>100</sub> et C<sub>α</sub> indéterminés.'], ['Confondre t en minutes et en secondes dans c<sub>v</sub>', 'c<sub>v</sub> faux d\'un facteur 60.']],
      oral: [['Pourquoi deux méthodes pour c<sub>v</sub> ?', 'Elles exploitent deux parties de la courbe (50 % et 90 %) ; leur accord vérifie que le sol suit la théorie de Terzaghi. Elles diffèrent quand la compression secondaire est forte.'], ['D\'où vient 0,197 ?', 'C\'est T<sub>v</sub> pour U = 50 % dans la solution de Terzaghi (T<sub>50</sub> ≈ π/16 ≈ 0,196).'], ['Que devient t<sub>50</sub> si l\'éprouvette est deux fois plus épaisse ?', 'Il est multiplié par 4 (t ∝ H<sub>dr</sub>²) ; c<sub>v</sub> calculé reste le même.'], ['Pourquoi la courbe Δh–√t est-elle droite au début ?', 'Parce que, tant que la surpression n\'a pas atteint le centre de l\'éprouvette, U ≈ 2√(T<sub>v</sub>/π), proportionnel à √t (jusque vers U = 60 %).'], ['Qu\'est-ce que la compression secondaire ?', 'Le fluage du squelette après dissipation de la surpression : tassement à contrainte effective constante, linéaire en log t (C<sub>α</sub>).']],
      quiz: [
        { q: 'Éprouvette de 20 mm drainée par les deux faces, t<sub>50</sub> = 5 min. c<sub>v</sub> vaut…', c: ['6,6 × 10<sup>−8</sup> m²/s', '2,6 × 10<sup>−7</sup> m²/s', '1,6 × 10<sup>−8</sup> m²/s', '3,9 × 10<sup>−6</sup> m²/s'], b: 0, x: 'H<sub>dr</sub> = 10 mm ; c<sub>v</sub> = 0,197 × 0,01²/300 = 6,6 × 10<sup>−8</sup> m²/s.' },
        { q: 'Sur la courbe de Taylor, la droite D<sub>2</sub>…', c: ['est parallèle à D<sub>1</sub>', 'a des abscisses 1,15 fois plus grandes que D<sub>1</sub>', 'passe par l\'origine des lectures brutes', 'est la droite de compression secondaire'], b: 1, x: 'D<sub>2</sub> part du même point que D<sub>1</sub> avec des abscisses × 1,15 ; elle coupe la courbe à U = 90 %.' },
        { q: 'Dans la méthode de Casagrande, d<sub>100</sub> est…', c: ['la lecture à 24 h', 'l\'intersection de la tangente d\'inflexion et de la droite secondaire', 'le double de d<sub>50</sub>', 'la lecture à t<sub>90</sub>'], b: 1, x: 'La lecture à 24 h contient de la compression secondaire ; d<sub>100</sub> est la fin conventionnelle du primaire.' },
        { q: 'À U fixé, si H<sub>dr</sub> double, le temps…', c: ['double', 'est multiplié par 4', 'ne change pas', 'est divisé par 2'], b: 1, x: 't = T<sub>v</sub> H<sub>dr</sub>²/c<sub>v</sub> : proportionnel à H<sub>dr</sub>².' },
        { q: 'Entre 8 h et 24 h, Δh passe de 1,200 à 1,226 mm (H = 20 mm, e<sub>1</sub> = 1,0). C<sub>α</sub> vaut environ…', c: ['0,0054', '0,0026', '0,013', '0,026'], b: 0, x: 'Par décade : 0,026/log 3 = 0,0545 mm ; Δe = 0,0545 × 2/20 = 0,0054.' },
      ],
    },
    sources: [SRC5, SRC_LPC, SRC_ISO, SRC_ASTM, SRC_MUS, { t: 'Valeurs usuelles de l\'appli (non normatives)', note: 'Lecture à 6 s (0,1 min : la figure de Casagrande du polycopié place t<sub>1</sub> = 0,1 min) ; zéro corrigé avec t<sub>1</sub> = 15 s et 4 t<sub>1</sub> = 1 min ; droite secondaire sur les lectures de 4, 8 et 24 h ; tolérance d\'alignement de D<sub>1</sub> (max(4 µm ; 2 %)) ; seuils d\'accord des deux c<sub>v</sub> (rapport 0,67 à 1,5), d\'écart à U(T<sub>v</sub>) (8 et 15 points), de compression initiale (15 %), de C<sub>α</sub>/C<sub>c</sub> (0,02 à 0,10).' }],
  });
})();

  // ================================================================ démarrage
  applyTheme();
  drawNav();
  route();
}
