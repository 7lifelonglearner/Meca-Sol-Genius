"""1/3. Fait tourner chaque essai simulé dans l'appli et en tire le contenu des fiches."""
import asyncio,json,re,sys,base64,gzip,os
from chemins import *
from playwright.async_api import async_playwright
js=open(S+'app.js',encoding='utf8').read(); pr=open(ICI+'print.js',encoding='utf8').read()
m="  // ================================================================ démarrage"; assert js.count(m)==1
js=js.replace(m,pr+m)
h=open(R+'index.html',encoding='utf8').read()
h=re.sub(r'(<script type="text/plain" id="ms-zjs">)[^<]*',lambda x:x.group(1)+base64.b64encode(gzip.compress(js.encode())).decode(),h)
open(TRAV+'app-print.html','w',encoding='utf8').write(h)
async def main():
    async with async_playwright() as p:
        b=await p.chromium.launch(channel='chrome',args=['--no-sandbox']); pg=await b.new_page(); er=[]
        pg.on('pageerror',lambda e:er.append(str(e)[:300]))
        await pg.goto('file://'+TRAV+'app-print.html'); await pg.wait_for_function('!!window.__fiche'); 
        ks=await pg.evaluate('MSEssais.list.map(e=>e.k)'); out=[]
        for k in ks:
            r=await pg.evaluate('k=>__fiche(k)',k); out.append(r)
            print(k, r.get('err') or (len(r['html']),'bad',r['bad'],'non finies',r['und'],r['warn'][:4], 'NaN' if re.search(r'NaN|undefined',re.sub('<[^>]+>','',r['html'])) else ''))
        json.dump(out,open(TRAV+'fiches.json','w'),ensure_ascii=False); print(er); await b.close()
asyncio.run(main())
