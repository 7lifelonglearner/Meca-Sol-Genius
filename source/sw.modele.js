// Hors ligne : la page et les images sont gardées après la première visite, les PDF dès qu'on les a téléchargés une fois.
// Fichier produit par source/build.py à partir de source/sw.modele.js.
const PAGE = 'msg-page-__VERSION__', FICHIERS = 'msg-fichiers-v1';
const IMAGES = __IMAGES__;
self.addEventListener('install', (e) => {
  e.waitUntil(caches.open(PAGE).then((c) => c.addAll(['./', 'manifest.webmanifest', 'icones/icone-192.png'])).then(() => self.skipWaiting()));
});
self.addEventListener('activate', (e) => {
  e.waitUntil((async () => {
    for (const k of await caches.keys()) if (k.startsWith('msg-page-') && k !== PAGE) await caches.delete(k);
    await self.clients.claim();
  })());
});
self.addEventListener('message', (e) => { if (e.data === 'images') e.waitUntil(garderImages()); });
// images prises par petits paquets, sans gêner la page ; ce qui manque sera repris au prochain lancement
async function garderImages() {
  const c = await caches.open(FICHIERS), deja = new Set((await c.keys()).map((r) => new URL(r.url).pathname));
  const reste = IMAGES.filter((u) => !deja.has(new URL(u, self.registration.scope).pathname));
  for (let i = 0; i < reste.length; i += 4) await Promise.all(reste.slice(i, i + 4).map((u) => c.add(u).catch(() => {})));
}
self.addEventListener('fetch', (e) => {
  const r = e.request, u = new URL(r.url);
  if (r.method !== 'GET' || u.origin !== location.origin) return;
  if (r.mode === 'navigate') { // page : réseau d'abord (toujours la dernière version), copie gardée sinon
    e.respondWith((async () => {
      const c = await caches.open(PAGE);
      try {
        const x = await Promise.race([fetch(r), new Promise((_, ko) => setTimeout(() => ko(new Error('lent')), 6000))]);
        if (x.ok) c.put('./', x.clone());
        return x;
      } catch (err) { return (await c.match('./')) || Response.error(); }
    })());
    return;
  }
  if (/\/(img|pdf)\//.test(u.pathname)) {
    e.respondWith((async () => {
      const c = await caches.open(FICHIERS), g = await c.match(r);
      if (u.pathname.includes('/pdf/')) { // PDF : le plus récent si le réseau répond
        try { const x = await fetch(r); if (x.ok) c.put(r, x.clone()); return x; } catch (err) { return g || Response.error(); }
      }
      if (g) return g;
      const x = await fetch(r); if (x.ok) c.put(r, x.clone()); return x;
    })());
    return;
  }
  e.respondWith(caches.match(r).then((g) => g || fetch(r)));
});
