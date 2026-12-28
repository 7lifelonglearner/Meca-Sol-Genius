  // ================================================================ gabarits d'impression (fabrication des PDF seulement, non livré)
  const PREF = { triaxial: ['cu', 'vl'], 'compression-simple': ['v1'], scissometre: ['w6'] };
  function autoRun(def, seed) {
    const st = { seed, mode: 'sim', step: 0, view: 0, acts: {}, sv: {}, sim: blankOf(def), mes: null, ans: { sim: {}, mes: {} }, ver: { sim: {}, mes: {} }, msg: null, calc: true, quiz: {} };
    const scenes = [], R = EssaiRng.rng(seed + 77);
    def.steps.forEach((s, i) => {
      st.step = i; st.view = i;
      let guard = 0, first = null;
      const sc = () => { try { return s.scene ? s.scene(stepCtx(def, st, i)) : ''; } catch (e) { return ''; } };
      first = sc();
      while (!stepDone(def, st, i) && guard++ < 400) {
        const c = stepCtx(def, st, i);
        let L = (s.acts || []).filter((a) => { try { return (!a.en || a.en(c)) && !(a.max && c.n(a.id) >= a.max); } catch (e) { return false; } });
        if (!L.length) break;
        const id = (x) => L.find((a) => a.id === x);
        let a = null;
        if (def.k === 'atterberg' && id('coups')) a = id('coups');
        if (def.k === 'atterberg' && typeof st.sv.N === 'number') { const N = st.sv.N; a = N < 15 ? id('sec') : N > 35 ? id('eau') : id('pre'); }
        else if (def.k === 'atterberg' && s.acts.some((x) => x.id === 'coups') && (st.sim.tabs.wl || []).length && st._w !== st.sim.tabs.wl.length) { st._w = st.sim.tabs.wl.length; a = id('sec'); }
        if (def.k === 'atterberg' && st.sv.fil === 'casse') a = id('rehu') || a;
        for (const x of PREF[def.k] || []) if (!a && id(x) && !c.n(x)) a = id(x);
        if (def.k === 'tamisage' && id('vib')) a = c.n('vib') < 4 ? id('vib') : id('ctl');
        if (!a) { const P = L.filter((x) => x.pri !== false); const least = Math.min(...(P.length ? P : L).map((x) => c.n(x.id))); a = (P.length ? P : L).find((x) => c.n(x.id) === least); }
        const key = `${i}:${a.id}`, n = st.acts[key] || 0;
        const cc = stepCtx(def, st, i, { R: EssaiRng.rng(st.seed).sub(`${key}:${n}`) });
        try { a.run(cc); } catch (e) { return { err: `${def.k} étape ${i} ${a.id} : ${e.message}` }; }
        st.acts[key] = n + 1;
      }
      scenes.push({ first, last: sc(), done: stepDone(def, st, i), guard });
    });
    return { st, scenes };
  }
  function checksOf(def, st) { const R = esCompute(def, st.sim); let ch = []; try { ch = def.checks ? def.checks(R, st.sim, esCtx(def, st)) : []; } catch (e) { ch = [{ s: 'ko', t: 'Contrôles', why: e.message }]; } return { R, ch }; }
  // échantillon d'exemple : tous les contrôles bons si possible
  function pickSeed(def) {
    let best = null;
    for (let s = 1; s <= 160; s++) {
      const r = autoRun(def, 1000 + s * 37); if (r.err) return { err: r.err };
      const { R, ch } = checksOf(def, r.st); const bad = (R.err ? 50 : 0) + r.scenes.filter((x) => !x.done).length * 20 + ch.filter((c) => c.s === 'ko').length * 5 + ch.filter((c) => c.s === 'warn').length + esInputs(def, R, r.st.sim).filter((x) => /cohésion/i.test(x.lab) && x.val < 0).length;
      if (!best || bad < best.bad) best = { seed: 1000 + s * 37, bad, r, R, ch };
      if (!bad) break;
    }
    return best;
  }
  function blankSheet(def, ex) {
    const sh = def.sheet || {}, d0 = def.mesInit ? def.mesInit(blankOf(def)) : blankOf(def);
    let h = '';
    if (sh.scal && sh.scal.length) h += `<div class="bl-scal">${sh.scal.map((c) => `<div><span>${c.lab}</span><i></i><small>${c.u || ''}</small></div>`).join('')}</div>`;
    for (const tb of sh.tabs || []) {
      const rows = (d0.tabs[tb.id] || []).slice(); const fixed = rows.length && !tb.dyn; if (tb.dyn) while (rows.length < Math.max(5, Math.min(26, ((ex.tabs || {})[tb.id] || []).length))) rows.push({});
      if (!rows.length) for (let i = 0; i < 6; i++) rows.push({});
      h += `<div class="es-tb"><div class="es-tb-h">${tb.t}</div><table class="es-t bl"><thead><tr><th>${tb.rowHead || 'n°'}</th>${tb.cols.map((c) => `<th${c.calc ? ' class="es-calc"' : ''}>${c.lab}${c.u ? `<br><span class="u">${c.u}</span>` : ''}</th>`).join('')}</tr></thead><tbody>`
        + rows.map((r, i) => { let l; try { l = tb.rowLab ? tb.rowLab(r, i) : i + 1; } catch (e) { l = i + 1; } if (/undefined|NaN/.test(String(l))) l = i + 1; return `<tr><td>${l}</td>${tb.cols.map((c) => { const v = c.calc || !c.ro ? '' : r[c.k]; return `<td${c.calc ? ' class="es-calc"' : ''}>${v === '' || v === undefined ? '' : esFmt(v, c.dec)}</td>`; }).join('')}</tr>`; }).join('') + '</tbody></table></div>';
    }
    return h;
  }
  window.__fiche = (k) => {
    const def = esDef(k), p = def.prep || {}, B = pickSeed(def);
    if (B.err) return { err: B.err };
    const { r, R, ch } = B, st = r.st, d = st.sim, S2 = [];
    const sec = (id, t, b, c = '') => { S2.push([id, t]); return `<section class="${c}"><h2 id="${id}">${t}</h2>${b}</section>`; };
    let h = '';
    if (p.but) h += sec('but', 'But de l\'essai', p.but);
    if (p.principe) h += sec('principe', 'Principe', p.principe);
    if (p.grandeurs) h += sec('grandeurs', 'Grandeurs mesurées et calculées', `<table><thead><tr><th>Grandeur</th><th>Définition</th><th>Unité</th><th>Origine</th></tr></thead><tbody>${p.grandeurs.map((g) => `<tr><td>${g[0]}</td><td>${g[1]}</td><td>${g[2] || ''}</td><td>${g[3] ? '<b>mesurée</b>' : 'calculée'}</td></tr>`).join('')}</tbody></table>`);
    if (p.materiel) h += sec('materiel', 'Matériel', `<div class="mat">${p.schema ? `<div class="sch">${p.schema()}</div>` : ''}<ul class="chk">${p.materiel.map((m) => `<li>${m}</li>`).join('')}</ul></div>`);
    if (p.echantillon) h += sec('echantillon', 'Préparation de l\'échantillon', p.echantillon);
    h += sec('mode', 'Mode opératoire', def.steps.map((s, i) => `<div class="st"><h3><span>${i + 1}</span>${s.t}</h3><div class="st-g"><div class="sch">${r.scenes[i].last || r.scenes[i].first}</div><div><p>${s.faire}</p><p class="why"><b>Pourquoi.</b> ${s.pourquoi}</p><p class="err"><b>À éviter.</b> ${s.erreur}</p></div></div></div>`).join(''));
    h += sec('feuille', 'Feuille d\'essai à remplir', `<div class="bl-id"><div>Date<i></i></div><div>Groupe<i></i></div><div>Opérateurs<i></i></div><div>Échantillon<i></i></div><div>Provenance et profondeur<i></i></div></div>${blankSheet(def, d)}<div class="bl-obs">Observations<i></i><i></i><i></i></div>`, 'pg');
    st.calc = true;
    let ex = `<p class="note">Lectures produites par l'appareil simulé de l'appli (échantillon n° ${st.seed % 100000}${def.solTxt ? ', ' + esc(def.solTxt(esTruth(def, st))) : ''}). Refais les calculs sur la feuille vierge avant de comparer.</p>${esSheet(def, st, false).replace(/<label class="check es-showcalc">.*?<\/label>/, '')}`;
    const ins = esInputs(def, R, d);
    ex += '<h3>Calculs détaillés</h3>' + ins.map((inp) => {
      const na = inp.val === null || inp.val === undefined || (typeof inp.val === 'number' && !isFinite(inp.val));
      const val = na ? 'non calculable' : inp.type === 'choice' ? esc(inp.val) : '';
      return `<div class="cal"><h4>${inp.lab}${val ? ` : <b>${val}</b>` : ''}</h4>${na ? `<p>${inp.na || ''}</p>` : (inp.how || []).map((t) => (t.startsWith('<') ? t : `<div class="fx">${kx(t, true)}</div>`)).join('')}${inp.ref ? `<p class="ref">${inp.ref}</p>` : ''}</div>`;
    }).join('');
    h += sec('exemple', 'Exemple traité', ex, 'pg');
    let it = ''; try { it = def.interp ? def.interp(R, d, esCtx(def, st)) : ''; } catch (e) { it = `<p>${esc(e.message)}</p>`; }
    if (it) h += sec('interp', 'Interprétation de l\'exemple', it.replace(/<(\/?)h2/g, '<$1h3'));
    h += sec('controles', 'Contrôles de validité', `<table><thead><tr><th>Contrôle</th><th>Résultat</th><th>Ce qu'il vérifie, et pourquoi</th></tr></thead><tbody>${ch.map((c) => `<tr><td><b>${c.t}</b></td><td class="c-${c.s}">${(ES_ST[c.s] || ES_ST.na)[1]}</td><td>${c.why}</td></tr>`).join('')}</tbody></table>`);
    const c = def.comprendre || {};
    if (c.points) h += sec('comprendre', 'Ce qu\'il faut avoir compris', `<ol>${c.points.map((x) => `<li>${x}</li>`).join('')}</ol>`);
    if (c.erreurs) h += sec('erreurs', 'Erreurs fréquentes et leur effet', `<table><thead><tr><th>Erreur</th><th>Effet sur le résultat</th></tr></thead><tbody>${c.erreurs.map((e) => `<tr><td>${e[0]}</td><td>${e[1]}</td></tr>`).join('')}</tbody></table>`);
    if (c.oral) h += sec('oral', 'Questions d\'oral', `<dl>${c.oral.map((q) => `<dt>${q[0]}</dt><dd>${q[1]}</dd>`).join('')}</dl>`);
    h += sec('sources', 'Sources', `<ul class="srcl">${(def.sources || []).map((s) => `<li><b>${s.t}</b>${s.u ? `<br><a href="${esc(s.u)}">${esc(s.u)}</a>` : ''}${s.note ? `<br>${s.note}` : ''}</li>`).join('')}</ul>`);
    return { k, t: def.t, ch: def.ch, norme: def.norme, fam: def.famille, d: def.d, ico: def.ico, html: h, toc: S2, bad: B.bad, seed: st.seed, warn: ch.filter((x) => x.s !== 'ok').map((x) => `${x.s} ${strip(x.t)} : ${strip(x.why).slice(0, 160)}`), und: r.scenes.map((x, i) => (x.done ? null : i)).filter((x) => x !== null) };
  };
