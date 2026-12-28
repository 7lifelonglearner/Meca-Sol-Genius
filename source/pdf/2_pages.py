"""2/3. Met en page les chapitres et les fiches (A4) avec Chrome. Argument facultatif : ch3 es-proctor…"""
import asyncio,json,re,sys,base64,io,os,html
from PIL import Image
from playwright.async_api import async_playwright
import pikepdf
from chemins import *
OUT=TRAV+'docs/'
d=json.load(open(S+'data.json')); fi={f['k']:f for f in json.load(open(TRAV+'fiches.json'))}
b64=lambda p: base64.b64encode(open(p,'rb').read()).decode()
def ff(fam,file,w=400,st='normal'): return f'@font-face{{font-family:"{fam}";font-weight:{w};font-style:{st};src:url(data:font/ttf;base64,{b64(POLICES+file)})}}'
FONTS=''.join([ff('Commissioner P','p-com-Regular.ttf'),ff('Commissioner P','p-com-SemiBold.ttf',600),ff('Commissioner P','p-com-Italic.ttf',400,'italic'),ff('Commissioner P','p-com-SemiBoldItalic.ttf',600,'italic'),ff('Archivo P','p-arc-Bold.ttf',700),ff('Sym P','p-sym.ttf')])
ACC=[('#5a3f29','#e8dfd4'),('#7d5000','#f6e8c6'),('#96330f','#f6e0d5'),('#115a7e','#d3e6ee'),('#67481b','#ebdfc8'),('#34574f','#d7e4df'),('#574669','#e5deec')]
TER=['terre végétale','sable sec','remblai latéritique compacté','sable saturé','limon, chaînes de forces','argile feuilletée','marne cisaillée']
for i in range(7):
    p=TRAV+f'img/t{i}.jpg'
    if not os.path.exists(p):
        T=Image.open(S+f'textures/t{i}.png').convert('RGB'); B=Image.new('RGB',(2560,512)); [B.paste(T,(x,0)) for x in range(0,2560,512)]
        B.crop((0,0,2560,472)).resize((1380,254),Image.LANCZOS).save(p,quality=74)
JP={}
def jpg(k):
    if k not in JP:
        p=TRAV+f'img/{k}.jpg'
        if not os.path.exists(p):
            im=Image.open(io.BytesIO(base64.b64decode(IMG[k].split(',')[1]))).convert('RGB'); im.save(p,quality=80,optimize=True)
        JP[k]='data:image/jpeg;base64,'+b64(p)
    return JP[k]
def nb(s): # espaces insécables hors balises et hors formules
    out=[];tex=0
    for t in re.split(r'(<span class="tex[^"]*">.*?</span>|<[^>]+>)',s,flags=re.S):
        if t.startswith('<'): out.append(t)
        else: out.append(re.sub(r' (?=[:;?!»%])','\u00a0',t).replace('« ','«\u00a0'))
    return ''.join(out)
def page(ch,title,foot,body,extra=''):
    a,b=ACC[ch]; css=open(ICI+'print.css',encoding='utf8').read().replace('url(TEX)',f'url(data:image/jpeg;base64,{b64(TRAV+f"img/t{ch}.jpg")})').replace('FOOT',foot.replace('"','\\"'))
    return f'<!DOCTYPE html><html lang="fr"><head><meta charset="utf-8"><title>{html.escape(html.unescape(title))}</title><style>{FONTS}</style>{KCSS}<style>:root{{--acc:{a};--acc-bg:{b}}}{css}</style></head><body><div class="cov"></div>{nb(body)}{KJS}</body></html>'
FIT='''()=>{ const W=176*96/25.4+17*96/25.4, over=[];
 for(const e of document.querySelectorAll('.tex')) if(!e.dataset.k){e.dataset.k=1; katex.render(e.textContent,e,{displayMode:e.classList.contains('d'),throwOnError:false,strict:'ignore'});}
 const px=210/297; const H=(297-36)*96/25.4;
 const inner=(e)=>{const p=e.parentElement; const cs=getComputedStyle(p); return p.clientWidth-parseFloat(cs.paddingLeft)-parseFloat(cs.paddingRight);};
 for(const e of document.querySelectorAll('.tex.d, .fx')){ const k=e.querySelector('.katex-html'); if(!k) continue; let w=0; const r0=e.getBoundingClientRect(); for(const b of k.children){const r=b.getBoundingClientRect(); w=Math.max(w,r.right-Math.min(r0.left,b.getBoundingClientRect().left));} const av=e.clientWidth; const kw=[...k.querySelectorAll(':scope > .base')].reduce((a,b)=>a+b.getBoundingClientRect().width,0); if(kw>av+0.5){ const f=Math.max(.6,av/kw*.985); e.querySelector('.katex').style.fontSize=(1.06*f)+'em'; over.push(['tex',f.toFixed(2),e.textContent.slice(0,40)]); } }
 for(const t of document.querySelectorAll('table')){ if(t.closest('.katex')) continue; const av=inner(t.closest('.tbl')||t); let fs=parseFloat(getComputedStyle(t).fontSize), n=0; while(t.offsetWidth>av+1 && n<14){ fs*=.95; t.style.fontSize=fs+'px'; n++; if(n>3) for(const c of t.querySelectorAll('th,td')) c.style.padding='1mm 1.1mm'; } if(n) over.push(['table',n,t.offsetWidth>av+1?'DEBORDE':'ok']); if(t.classList.contains('bl')&&t.rows.length>12) t.classList.add('dense'); }
 for(const b of document.querySelectorAll('.box,.ans,.cal')) if(b.offsetHeight>H*.34) b.classList.add('big');
 const bad=[]; for(const e of document.querySelectorAll('body *')){ if(e.closest('.katex')||e.closest('svg')||e.classList.contains('cov')) continue; const r=e.getBoundingClientRect(); if(r.right>W+3&&!e.closest('.cov')&&r.width>0) bad.push(e.tagName+'.'+e.className+' '+Math.round(r.right-W)); }
 return {over,bad:bad.slice(0,6),err:document.querySelectorAll('.katex-error').length}; }'''
def chapter(c,pn):
    n=c['n']; h=c['html']
    m=re.match(r'<details class="srcs"><summary>.*?</summary>(.*?)</details>',h,re.S); src=m.group(1); h=h[m.end():]
    h=re.sub(r'<details class="box box-demo"[^>]*><summary>(.*?)</summary>',lambda m:f'<div class="box box-demo"><div class="box-h">{m.group(1)}</div>',h,flags=re.S)
    h=h.replace('</details>','</div>'); assert '<details' not in h
    ans=[]
    def st(m):
        s=m.group(0); i=len(ans)+1
        q=re.search(r'<div class="stop-h">(.*?)</div><div class="stop-act">',s,re.S).group(1); q=re.sub(r'<span class="stop-tag">STOP</span>\s*','',q)
        a=re.search(r'<div class="stop-a" hidden>(.*?)<div class="stop-eval">',s,re.S).group(1); ans.append((q,a))
        return f'<div class="stop" id="q{i}"><div class="stop-h"><span class="stop-tag">STOP {i}</span> {q}</div><p class="stop-r">Réponds par écrit, puis vérifie : <a href="#a{i}">réponse page {pn.get(f"a{i}","00")}</a></p></div>'
    h=re.sub(r'<div class="stop" data-stop=.*?<div class="stop-eval">.*?</div>\s*</div>\s*</div>',st,h,flags=re.S); assert len(ans)==len(c['stops']),(n,len(ans),len(c['stops']))
    assert 'stop-eval' not in h and '<button' not in h
    h=re.sub(r'<img data-img="([^"]+)"[^>]*?alt="[^"]*">',lambda m:f'<img src="{jpg(m.group(1))}">',h); assert 'data-img' not in h
    toc=[(t['id'],t['h']) for t in c['toc']]+[('reponses','Réponses aux points STOP'),('srcs','Sources du chapitre')]
    T=''.join(f'<a href="#{i}"><span>{t}</span><b>{pn.get(i,"00")}</b></a>' for i,t in toc)
    b=f'<p class="k">Mécanique des sols, cours du Pr Makhaly Ba (UFR SI) / <b>chapitre {n}</b>, terrain : {TER[n]}</p><h1>{c["title"]}</h1>'
    b+=f'<p class="lead">Leçon complète, démonstrations développées. {len(ans)} points STOP pour te tester en cours de lecture, avec les réponses à la fin.</p><nav class="toc">{T}</nav>{h}'
    b+=f'<section class="pg"><h2 id="reponses">Réponses aux points STOP</h2>'+''.join(f'<div class="ans" id="a{i}"><p>STOP {i}. {q}</p>{a}</div>' for i,(q,a) in enumerate(ans,1))+f'</section><h2 id="srcs">Sources du chapitre</h2><div class="srcs">{src}</div>'
    return page(n,f'Mécanique des sols, chapitre {n} : {re.sub("<[^>]+>","",c["title"])}',f'Mécanique des sols, chapitre {n} : {html.unescape(re.sub("<[^>]+>","",c["title"]))}',b),toc+[(f'a{i}','') for i in range(1,len(ans)+1)]
def essai(f,pn):
    n=f['ch'][0]; T=''.join(f'<a href="#{i}"><span>{t}</span><b>{pn.get(i,"00")}</b></a>' for i,t in f['toc'])
    ico=f'<svg viewBox="0 0 80 64" fill="none" stroke="currentColor" stroke-linecap="round" stroke-linejoin="round">{f["ico"]}</svg>'
    b=f'<div class="hd">{ico}<div><p class="k">Fiche d\'essai de laboratoire / <b>chapitre {", ".join(map(str,f["ch"]))}</b> / {f["norme"]}</p><h1>{f["t"]}</h1></div></div><p class="lead">{f["d"]}</p><nav class="toc two">{T}</nav>'+f['html']
    return page(n,f'Fiche d\'essai : {html.unescape(re.sub("<[^>]+>","",f["t"]))}',f'Fiche d\'essai : {html.unescape(re.sub("<[^>]+>","",f["t"]))} ({html.unescape(f["norme"])})',b),f['toc']
def dests(path,ids):
    pdf=pikepdf.open(path); pages={p.objgen:i+1 for i,p in enumerate(pdf.pages)}; D={}
    def add(k,v):
        v=v.get('/D') if isinstance(v,pikepdf.Dictionary) else v; D[str(k).lstrip('/')]=pages.get(v[0].objgen)
    r=pdf.Root
    if '/Dests' in r: [add(k,v) for k,v in r.Dests.items()]
    if '/Names' in r and '/Dests' in r.Names:
        t=pikepdf.NameTree(r.Names.Dests); [add(k,v) for k,v in t.items()]
    return {i:D.get(i) for i in ids},len(pdf.pages)
async def main(only):
    docs=[(f'ch{c["n"]}',(lambda c:(lambda pn:chapter(c,pn)))(c)) for c in d['chapters']]+[(f'es-{k}',(lambda f:(lambda pn:essai(f,pn)))(f)) for k,f in fi.items()]
    if only: docs=[x for x in docs if x[0] in only]
    async with async_playwright() as p:
        b=await p.chromium.launch(channel='chrome',args=['--no-sandbox']); meta={}
        for k,mk in docs:
            pn={}
            for it in range(3):
                h,ids=mk(pn); pg=await b.new_page(viewport={'width':794,'height':1123}); await pg.emulate_media(media='print'); await pg.set_content(h); await pg.evaluate('document.fonts.ready')
                r=await pg.evaluate(FIT); await pg.pdf(path=OUT+k+'.pdf',prefer_css_page_size=True,print_background=True,tagged=False); await pg.close()
                D,N=dests(OUT+k+'.pdf',[i for i,_ in ids])
                if D==pn: break
                pn=D
            print(k,N,'p.',os.path.getsize(OUT+k+'.pdf')//1024,'Ko','passes',it+1,r, [i for i,v in D.items() if not v])
            json.dump({'toc':[(i,html.unescape(re.sub('<[^>]+>','',t)) ,D[i]) for i,t in ids if t],'n':N},open(OUT+k+'.json','w'),ensure_ascii=False)
        await b.close()
asyncio.run(main(sys.argv[1:]))
