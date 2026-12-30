"""3/3. Allège les PDF (texte compacté, polices communes), écrit pdf/, meta.json et store.b64."""
import pikepdf,glob,re,os,json,hashlib,zlib,base64,io,sys,html,collections
from fontTools.ttLib import TTFont
from fontTools import subset
from chemins import *
D=TRAV+'docs/'; O=R+'pdf/'; os.makedirs(O,exist_ok=True); [os.remove(x) for x in glob.glob(O+'Essai_*.pdf')]
keys=[os.path.basename(f)[:-4] for f in sorted(glob.glob(D+'*.pdf'))]
def num(v): s=f'{v:.4f}'.rstrip('0').rstrip('.'); return s if s not in('-0','') else '0'
def widths(font):
    df=font.DescendantFonts[0]; dw=float(df.get('/DW',1000)); w={}; A=list(df.get('/W',[])); i=0
    while i<len(A):
        c=int(A[i])
        if isinstance(A[i+1],pikepdf.Array):
            for j,x in enumerate(A[i+1]): w[c+j]=float(x)
            i+=2
        else:
            for x in range(c,int(A[i+1])+1): w[x]=float(A[i+2])
            i+=3
    return w,dw
RB=re.compile(rb'BT\n/(\w+) ([\d.]+) Tf\n([-\d.]+ [-\d.]+ [-\d.]+ [-\d.]+ [-\d.]+ [-\d.]+) Tm\n((?:(?:[-\d.]+ [-\d.]+ Td )?<[0-9A-F]+> Tj\n)+)ET')
RT=re.compile(rb'(?:([-\d.]+) ([-\d.]+) Td )?<([0-9A-F]+)> Tj\n')
ST=collections.Counter()
def compact(c,fonts,used):
    def f(m):
        fn,sz,tm,body=m.groups()
        if fn.decode() not in fonts: ST['autre '+fn.decode()]+=1; return m.group(0)
        W_,dw=fonts[fn.decode()]; sz_=float(sz); T=RT.findall(body)
        for _,_,g in T:
            for i in range(0,len(g),4): used[fn.decode()].add(int(g[i:i+4],16))
        if any(y and float(y)!=0 for _,y,_ in T): ST['dy']+=1; return m.group(0)
        out=[];pen=0.;x=0.;cur=''
        for i,(dx,_,g) in enumerate(T):
            if dx: x+=float(dx)
            gl=[int(g[j:j+4],16) for j in range(0,len(g),4)]
            adj=round((pen-x)*1000/sz_)            # n = -(décalage)·1000/taille
            if abs(adj)>=3: out.append((f'<{cur}>' if cur else '')+str(adj)); cur=''; pen-=adj*sz_/1000
            cur+=g.decode()
            for q in gl: pen+=W_.get(q,dw)*sz_/1000
        ST['ok']+=1
        t=(f'[{"".join(out)}<{cur}>]TJ' if out else f'<{cur}>Tj')
        return b'BT\n/'+fn+b' '+num(sz_).encode()+b' Tf\n'+b' '.join(num(float(v)).encode() for v in tm.split())+b' Tm\n'+t.encode()+b'\nET'
    c=RB.sub(f,c); return rnd(c,2)
def rnd(c,d):
    # arrondit les coordonnées des tracés (jamais les matrices ni les couleurs)
    def g(m):
        def q(x): v=round(float(x.group(0)),d); return (num(v) if d else str(int(v))).encode()
        return re.sub(rb'-?\d*\.\d+',q,m.group(0))
    return re.sub(rb'(?m)^[-\d. ]+ (?:m|l|c|v|y|re)$',g,c)
# polices d'origine (mêmes numéros de glyphes)
SRC={}
for m in re.finditer(r'@font-face\{([^}]*)\}',KCSS):
    b=re.search(r'base64,([^)"\']+)',m.group(1)); t=TTFont(io.BytesIO(base64.b64decode(b.group(1)))); SRC[t['name'].getDebugName(6)]=t
for f in glob.glob(POLICES+'p-*.ttf'): t=TTFont(f); SRC[t['name'].getDebugName(6)]=t
USED=collections.defaultdict(set); docs={}
for k in keys:
    p=pikepdf.open(D+k+'.pdf'); meta=json.load(open(D+k+'.json'))
    for pg in p.pages:
        fs={}; nm={}
        for n,ft in pg.Resources.get('/Font',{}).items():
            if ft.Subtype=='/Type0': fs[n[1:]]=widths(ft); nm[n[1:]]=str(ft.BaseFont).split('+')[-1]
        used=collections.defaultdict(set); c=compact(pg.Contents.read_bytes(),fs,used) if fs else pg.Contents.read_bytes()
        for a,b in used.items(): USED[nm[a]]|=b
        # glyphes non captés par le motif
        for m in re.finditer(rb'/(\w+) [\d.]+ Tf|<([0-9A-F]+)>',re.sub(rb'/ActualText\s*<[^>]*>',b'',c)):
            if m.group(1): cur=m.group(1).decode()
            elif cur in nm: USED[nm[cur]]|={int(m.group(2)[i:i+4],16) for i in range(0,len(m.group(2)),4)}
        pg.Contents=p.make_stream(zlib.compress(c,9),Filter=pikepdf.Name.FlateDecode)
    docs[k]=(p,meta)
print(dict(ST)); FP={}
for k,(p,_) in docs.items():
    T3={str(ft.Subtype)+' '+str(ft.get('/FontDescriptor',{}).get('/FontName','') if '/FontDescriptor' in ft else '') for pg in p.pages for ft in pg.Resources.get('/Font',{}).values() if ft.Subtype!='/Type0'}
    if T3: print(k,T3)
for n,g in USED.items():
    src=SRC.get(n); 
    if src is None: print('police sans source',n); continue
    b=io.BytesIO(); src.save(b) if src.flavor is None else (setattr(src,'flavor',None),src.save(b)); b.seek(0); t=TTFont(b)
    o=subset.Options(); o.retain_gids=True; o.notdef_outline=True; o.hinting=False; o.drop_tables+=['GSUB','GPOS','GDEF','name','post','OS/2','cmap','FFTM','DSIG','kern','gasp']; o.layout_features=[]; o.glyph_names=False
    s=subset.Subsetter(o); s.populate(gids=sorted(g)); s.subset(t); z=io.BytesIO(); t.save(z); FP[n]=z.getvalue()
print({n:len(zlib.compress(v,9)) for n,v in FP.items()}, sum(len(zlib.compress(v,9)) for v in FP.values()))
JH={hashlib.sha1(open(f,'rb').read()).hexdigest():os.path.basename(f)[:-4] for f in glob.glob(TRAV+'img/*.jpg')}
blob=bytearray(); shared={}; store={}; META={}
def put(b):
    h=hashlib.sha1(b).hexdigest()
    if h not in shared: shared[h]=(len(blob),len(b)); blob.extend(b)
    return shared[h]
slug=lambda s: re.sub(r'[^A-Za-z0-9]+','-',__import__('unicodedata').normalize('NFD',re.sub('^Essai ','',s).replace('œ','oe').replace('α','alpha')).encode('ascii','ignore').decode()).strip('-')
app=json.load(open(S+'data.json')); CT={c['n']:html.unescape(re.sub('<[^>]+>','',c['title'])) for c in app['chapters']}; FT={f['k']:html.unescape(re.sub('<[^>]+>','',f['t'])) for f in json.load(open(TRAV+'fiches.json'))}
KT=lambda s: re.sub(r'\\Delta\s*','Δ',s).replace("\\sigma'","σ′").replace('\\','').replace('{','').replace('}','')
for k,(p,meta) in docs.items():
    title=f'Mécanique des sols, chapitre {k[2:]} : {CT[int(k[2:])]}' if k.startswith('ch') else f"Fiche d'essai : {FT[k[3:]]}"
    fn=f'Mecanique-des-sols_Chapitre-{k[2:]}_{slug(CT[int(k[2:])])}.pdf' if k.startswith('ch') else f'Essai_{slug(FT[k[3:]])}.pdf'
    for a in('/StructTreeRoot','/MarkInfo','/Names'):
        if a in p.Root and a!='/Names': del p.Root[a]
    # bandes de matière des encadrés STOP : JPEG au lieu d'un bitmap brut
    for o in list(p.objects):
        if isinstance(o,pikepdf.Stream) and o.get('/Subtype')=='/Image' and str(o.get('/Filter'))=='/FlateDecode' and int(o.Width)>1000:
            im=pikepdf.PdfImage(o).as_pil_image().convert('RGB'); z=io.BytesIO(); im.save(z,'JPEG',quality=80); o.write(z.getvalue(),filter=pikepdf.Name.DCTDecode); o.ColorSpace=pikepdf.Name.DeviceRGB
    fd=set()
    for o in list(p.objects):
        if isinstance(o,pikepdf.Dictionary) and o.get('/Type')=='/Font' and o.get('/Subtype')=='/Type3':
            for a,v in o.CharProcs.items(): v.write(rnd(v.read_bytes(),0))
    for o in list(p.objects):
        if isinstance(o,pikepdf.Dictionary) and o.get('/Type')=='/FontDescriptor' and '/FontFile2' in o:
            n=str(o.FontName).split('+')[-1]
            if n in FP: o.FontFile2=p.make_stream(zlib.compress(FP[n],9),Filter=pikepdf.Name.FlateDecode,Length1=len(FP[n])); o.FontFile2.MSF=n
    with p.open_outline() as ol: ol.root.extend(pikepdf.OutlineItem(KT(t),pg-1) for _,t,pg in meta['toc'])
    p.Root.Lang='fr'; p.docinfo['/Title']=title; p.docinfo['/Author']='Cours du Pr Makhaly Ba (UFR SI), Atelier de Mécanique des sols'; p.Root.ViewerPreferences=pikepdf.Dictionary(DisplayDocTitle=True)
    if '/PageMode' in p.Root: del p.Root.PageMode
    for a in('/Producer','/Creator'):
        if a in p.docinfo: del p.docinfo[a]
    p.remove_unreferenced_resources()
    b=io.BytesIO(); p.save(b,object_stream_mode=pikepdf.ObjectStreamMode.disable,compress_streams=True,recompress_flate=False); b.seek(0); q=pikepdf.open(b)
    objs=[]; imgs=0
    for o in q.objects:
        i=o.objgen[0]
        if isinstance(o,pikepdf.Stream):
            sd=pikepdf.Dictionary({a:v for a,v in o.items() if a not in('/Length','/MSF')}); raw=o.read_raw_bytes(); h=hashlib.sha1(raw).hexdigest()
            if o.get('/Subtype')=='/Image' and h in JH: objs.append([i,sd.unparse().decode('latin1'),'t'+JH[h][1:] if re.fullmatch(r't\d',JH[h]) else 'i'+JH[h]]); imgs+=1
            else: objs.append([i,sd.unparse().decode('latin1'),*put(raw)])
        else: objs.append([i,o.unparse(resolved=True).decode('latin1') if not isinstance(o,(int,str)) else str(o)])
    store[k]={'o':objs,'r':q.trailer.Root.objgen[0],'i':q.trailer.Info.objgen[0]}
    for o in q.objects:
        if isinstance(o,pikepdf.Stream) and '/MSF' in o: del o.MSF
    q.save(O+fn,object_stream_mode=pikepdf.ObjectStreamMode.generate,compress_streams=True)
    META[k]={'f':fn,'p':meta['n'],'s':os.path.getsize(O+fn)}
META={**{k:v for k,v in json.load(open(ICI+'meta.json')).items() if k.startswith('ch')},**META}; json.dump(META,open(ICI+'meta.json','w'),ensure_ascii=False)
ix=zlib.compress(json.dumps(store,ensure_ascii=False,separators=(',',':')).encode('utf8'),9)
import gzip
ix=gzip.compress(json.dumps(store,ensure_ascii=False,separators=(',',':')).encode('utf8'),9,mtime=0)
pack=len(ix).to_bytes(4,'little')+ix+bytes(blob); open(ICI+'store.b64','w').write(base64.b64encode(pack).decode())
print('index',len(ix),'flux',len(blob),'b64',len(base64.b64encode(pack))); print('PDF finaux',sum(m['s'] for m in META.values())/1e6,'Mo')
