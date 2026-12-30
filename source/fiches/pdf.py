"""Met les fiches en page (A4, deux pages au plus) : lit fiches.json, écrit les PDF et leur meta.json.
Usage : python3 fiches.py && python3 pdf.py [4 7 …]     (les chemins de l'appli sont dans conf.json)"""
import asyncio, functools, html, http.server, json, os, re, shutil, sys, threading, unicodedata
from playwright.async_api import async_playwright
ICI = os.path.dirname(os.path.abspath(__file__)) + '/'; C = json.load(open(ICI + 'conf.json', encoding='utf8')); R = ICI
while not os.path.exists(R + '.git'): R = os.path.dirname(R.rstrip('/')) + '/'
class H(http.server.SimpleHTTPRequestHandler):
    def log_message(s, *a): pass
SV = http.server.ThreadingHTTPServer(('127.0.0.1', 0), functools.partial(H, directory=R)); threading.Thread(target=SV.serve_forever, daemon=True).start(); U = f'http://127.0.0.1:{SV.server_port}/'
F = json.load(open(ICI + 'fiches.json', encoding='utf8')); TMP = ICI + '_tmp/'
ACC = {int(k): (a, b) for k, a, b in re.findall(r'^\[data-ch="(\d)"\] \{ --acc: (#\w+); --acc-bg: (#\w+)', open(R + C['style'], encoding='utf8').read(), re.M)}
P = '/' + C['polices']; ff = lambda fam, f, w=400, st='normal': f'@font-face{{font-family:"{fam}";font-weight:{w};font-style:{st};src:url("{P}{f}")}}'
FONTS = ''.join([ff('Commissioner P', 'p-com-Regular.ttf'), ff('Commissioner P', 'p-com-SemiBold.ttf', 600), ff('Commissioner P', 'p-com-SemiBold.ttf', 700), ff('Commissioner P', 'p-com-Italic.ttf', 400, 'italic'), ff('Commissioner P', 'p-com-SemiBoldItalic.ttf', 600, 'italic'), ff('Sym P', 'p-sym.ttf'), f'@font-face{{font-family:"Archivo P";font-weight:100 900;font-stretch:62% 125%;src:url("/{C["titres"]}")}}'])
def nom(n, t): t = re.sub('<[^>]+>', '', t); s = unicodedata.normalize('NFD', t).encode('ascii', 'ignore').decode(); return f'{C["prefixe"]}-Fiche-{n}-{re.sub("[^A-Za-z0-9]+", "-", s).strip("-")}.pdf'
def page(n, f):
    a, b = ACC[n]; t = html.unescape(f['t']); css = open(ICI + 'print.css', encoding='utf8').read().replace('TEX', '/' + C['texture'].format(n=n)).replace('FOOT', f'{C["app"]}. {C["source"]}')
    h = f['html']; q = re.findall(r'<li><details><summary>(.*?)</summary><p>(.*?)</p></details></li>', h, re.S)
    h = re.sub(r'<section class="fch-q">.*?</section>', lambda m: '<section class="fch-q"><h2>Vérifie-toi</h2><ol>' + ''.join(f'<li>{x}</li>' for x, _ in q) + '</ol><p class="rep"><b>Réponses.</b> ' + ' '.join(f'<b>{i}.</b> {y}' for i, (_, y) in enumerate(q, 1)) + '</p></section>', h, flags=re.S)
    return f'<!DOCTYPE html><html lang="fr"><head><meta charset="utf-8"><title>Fiche {n} : {html.escape(t)}</title><link rel="stylesheet" href="/{C["katex"]}.css"><style>{FONTS}:root{{--acc:{a};--acc-bg:{b}}}{css}</style></head><body><div class="cov"></div><div class="tete"><h1>{f["t"]}</h1><p><b>Fiche {n}</b></p></div>{h}<script src="/{C["katex"]}.js"></script></body></html>'
FIT = '''async()=>{ for(const e of document.querySelectorAll('.tex')) katex.render(e.textContent,e,{displayMode:e.classList.contains('d'),throwOnError:false,strict:'ignore'});
 await document.fonts.ready; await new Promise(r=>setTimeout(r,150)); const W=794-13*96/25.4, bad=[];
 const large=(t)=>{ let w=0; for(const x of t.querySelectorAll('.katex-html > .base')) w+=x.getBoundingClientRect().width; return w; };
 for(const d of document.querySelectorAll('.fch-f dd')){ const T=[...d.querySelectorAll('.tex.d')], s=d.querySelector('small'), L=T.map(large), w=L.reduce((a,b)=>a+b,0)+34*(T.length-1), m=Math.max(...L); if(s&&w>d.clientWidth*.56) d.classList.add('haut'); if(m>d.clientWidth+1){ for(const t of T) t.querySelector('.katex').style.fontSize=(1.05*d.clientWidth/m*.985)+'em'; bad.push('réduite '+(d.clientWidth/m).toFixed(2)+' '+d.previousElementSibling.textContent); } }
 for(const e of document.querySelectorAll('body *')){ if(e.closest('svg,.katex-mathml,.vlist')||e.className==='cov') continue; const r=e.getBoundingClientRect(); if(r.right>W+2&&r.width>0) bad.push('déborde '+e.textContent.slice(0,40)); }
 return {bad:bad.slice(0,6),err:document.querySelectorAll('.katex-error').length}; }'''
async def main(only):
    import pikepdf
    os.makedirs(TMP, exist_ok=True); os.makedirs(R + C['sortie'], exist_ok=True); M = R + C['meta']; meta = json.load(open(M, encoding='utf8')) if os.path.exists(M) else {}
    async with async_playwright() as p:
        b = await p.chromium.launch(channel='chrome', args=['--no-sandbox'])
        for n, f in F.items():
            if only and n not in only: continue
            out = R + C['sortie'] + nom(n, f['t']); open(TMP + '_.html', 'w', encoding='utf8').write(page(int(n), f))
            pg = await b.new_page(viewport={'width': 794, 'height': 1123}); await pg.emulate_media(media='print'); await pg.goto(U + os.path.relpath(TMP, R) + '/_.html'); r = await pg.evaluate(FIT); await pg.wait_for_timeout(200)
            old = meta.get(f'ch{n}', {}).get('f'); await pg.pdf(path=out, prefer_css_page_size=True, print_background=True, tagged=False, outline=False); await pg.close()
            if old and old != os.path.basename(out) and os.path.exists(R + C['sortie'] + old): os.remove(R + C['sortie'] + old)
            N = len(pikepdf.open(out).pages); meta[f'ch{n}'] = {'f': os.path.basename(out), 'p': N, 'b': os.path.getsize(out)}; print(f'fiche {n}', N, 'p.', os.path.getsize(out) // 1024, 'Ko', r, '' if N <= 2 else '<<< PLUS DE 2 PAGES')
        await b.close()
    shutil.rmtree(TMP); json.dump(meta, open(M, 'w', encoding='utf8'), ensure_ascii=False, indent=1)
asyncio.run(main(sys.argv[1:]))
