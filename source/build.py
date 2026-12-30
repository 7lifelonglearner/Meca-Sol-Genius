"""Fabrique l'appli à partir de source/.
  python3 source/build.py              -> index.html (site : images et PDF chargés à la demande) + sw.js
  python3 source/build.py hors-ligne   -> hors-ligne/mecasol.html (un seul fichier, tout inclus)
Bibliothèque standard de Python seulement."""
import base64, gzip, hashlib, json, os, sys, datetime
S = os.path.dirname(os.path.abspath(__file__)) + '/'
R = os.path.dirname(S[:-1]) + '/'
NOM = 'Meca-Sol-Genius'
lire = lambda p: open(p, encoding='utf8').read()
b64 = lambda p: base64.b64encode(open(p, 'rb').read()).decode()
gz = lambda s: base64.b64encode(gzip.compress(s.encode('utf8'), 9, mtime=0)).decode()
js = lambda o: json.dumps(o, ensure_ascii=False, separators=(',', ':'))
solo = 'hors-ligne' in sys.argv[1:]

imgs = sorted(f[:-5] for f in os.listdir(R + 'img') if f.endswith('.webp'))
d = json.loads(lire(S + 'data.json'))
d['built'] = os.environ.get('BUILT') or datetime.date.today().isoformat()
d['tex'] = [f'data:image/webp;base64,{b64(S + f"textures/t{i}.webp")}' for i in range(7)]
d['pdf'] = json.loads(lire(S + 'pdf/meta.json'))
d['fiches'] = json.loads(lire(S + 'fiches/fiches.json'))
fpdf = js({k: b64(R + 'pdf/' + v['f']) for k, v in d['pdf'].items() if k.startswith('ch')}) if solo else ''
carte = {k: (f'data:image/webp;base64,{b64(R + f"img/{k}.webp")}' if solo else f'img/{k}.webp') for k in imgs}
police = lambda fam, f, plus: f'@font-face{{font-family:"{fam}";{plus}font-display:swap;src:url(data:font/woff2;base64,{b64(S + "polices/" + f)}) format("woff2")}}'
polices = police('Commissioner', 'w-com.woff2', 'font-weight:400 700;font-style:oblique 0deg 12deg;') + police('Archivo', 'w-arc.woff2', 'font-weight:500 850;font-stretch:62% 125%;') + police('Sols Sym', 'w-sym.woff2', '')
marque = '<svg class="brand-ico" viewBox="0 0 26 34" width="24" height="32" aria-hidden="true"><path d="M2 2h22v7c-7 2-15-1-22 1z" fill="#4b3322"/><path d="M2 10c7-2 15 1 22-1v8H2z" fill="#d9a441"/><path d="M2 17h22v7c-8-2-14 2-22 0z" fill="#1d6f94"/><path d="M2 24c8 2 14-2 22 0v8H2z" fill="#6b817b"/><path d="M8 11.5h10L13 17z" fill="#fff"/><path d="M2 2h22v30H2z" fill="none" stroke="currentColor" stroke-width="2.4"/></svg>'
web = '' if solo else '<link rel="manifest" href="manifest.webmanifest">\n<link rel="icon" href="icones/icone-192.png" type="image/png">\n<link rel="apple-touch-icon" href="icones/icone-180.png">\n<meta name="apple-mobile-web-app-title" content="Meca-Sol">\n'
reg = '' if solo else "<script>if('serviceWorker' in navigator&&(location.protocol==='https:'||location.hostname==='localhost'))addEventListener('load',()=>navigator.serviceWorker.register('sw.js').then(()=>navigator.serviceWorker.ready).then((r)=>setTimeout(()=>r.active&&r.active.postMessage('images'),6000)).catch(()=>{}));</script>\n"
page = f'''<!DOCTYPE html>
<html lang="fr">
<head>
<meta charset="utf-8">
<title>{NOM} : mécanique des sols, cours, exercices et essais</title>
<meta name="description" content="Appli de révision de mécanique des sols (L3 génie civil) : cours, exercices corrigés, 18 essais de laboratoire, labos de calcul, fiches de révision.">
<meta name="robots" content="noindex, nofollow">
<meta name="viewport" content="width=device-width, initial-scale=1, viewport-fit=cover">
<meta name="color-scheme" content="light dark">
<meta name="theme-color" content="#eceee7" media="(prefers-color-scheme: light)">
<meta name="theme-color" content="#17110c" media="(prefers-color-scheme: dark)">
{web}<style>{polices}</style>
<style>{lire(S + 'katex.css')}</style>
<style>{lire(S + 'style.css')}</style>
</head>
<body>
<div id="app" class="app">
<header class="top"><a class="brand" href="#accueil">{marque}<span>{NOM}</span></a><button type="button" class="theme-btn" data-act="theme" aria-label="Changer de thème">Auto</button></header>
<nav class="side" aria-label="Navigation principale"></nav>
<main id="main" tabindex="-1"><noscript><p>Cette page a besoin de JavaScript.</p></noscript><p class="loading">Chargement…</p></main>
<nav class="bottom" aria-label="Navigation"></nav>
</div>
<div id="lightbox" class="lightbox" hidden><button type="button" class="lb-close" data-act="lb-close" aria-label="Fermer">Fermer</button><div class="lb-body"><img alt=""></div></div>
<script type="application/json" id="ms-img">{js(carte)}</script>
<script type="text/plain" id="ms-z">{gz(js(d))}</script>
<script type="text/plain" id="ms-zjs">{gz(lire(S + 'app.js'))}</script>
{f'<script type="text/plain" id="ms-pdf">{lire(S + "pdf/store.b64")}</script><script type="application/json" id="ms-pdff">{fpdf}</script>' if solo else ''}
<script>{lire(S + 'katex.js')}</script>
<script>{lire(S + 'demarrage.js')}</script>
{reg}</body>
</html>
'''
if solo:
    os.makedirs(R + 'hors-ligne', exist_ok=True); cible = R + 'hors-ligne/mecasol.html'
else:
    cible = R + 'index.html'
    v = hashlib.sha256(page.encode('utf8')).hexdigest()[:12]
    open(R + 'sw.js', 'w', encoding='utf8').write(lire(S + 'sw.modele.js').replace('__VERSION__', v).replace('__IMAGES__', js([f'img/{k}.webp' for k in imgs])))
open(cible, 'w', encoding='utf8').write(page)
print(cible, round(os.path.getsize(cible) / 1e6, 2), 'Mo')
