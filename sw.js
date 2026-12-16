// JalRekha service worker: app works offline; map tiles cached as you view them.
const V='jr-v17';
const SHELL=['./','index.html','lab.html','about.html','analysis.html','leaflet.css','leaflet.js','data.js?v=11','scan.js?v=12','data.js?v=10','lab.js?v=6','vendor/three.min.js','vendor/OrbitControls.js','manifest.json','icon.png','icon-192.png'];
const TILE=/arcgisonline\.com|elevation-tiles-prod|tile\.openstreetmap/;
const TMAX=1500;
self.addEventListener('install',e=>{e.waitUntil(caches.open(V).then(c=>c.addAll(SHELL)).then(()=>self.skipWaiting()))});
self.addEventListener('activate',e=>{e.waitUntil(caches.keys().then(ks=>Promise.all(ks.filter(k=>k!==V&&k!=='jr-tiles').map(k=>caches.delete(k)))).then(()=>self.clients.claim()))});
async function trim(c){const ks=await c.keys();for(let i=0;i<ks.length-TMAX;i++)await c.delete(ks[i])}
self.addEventListener('fetch',e=>{
  const r=e.request; if(r.method!=='GET')return;
  const u=r.url;
  if(TILE.test(u)){ // tiles: cache first
    e.respondWith(caches.open('jr-tiles').then(async c=>{const hit=await c.match(r);if(hit)return hit;
      try{const res=await fetch(r);if(res.ok||res.type==='opaque'){c.put(r,res.clone());trim(c)}return res}catch(err){return hit||Response.error()}}));
    return;
  }
  if(/supabase\.co/.test(u))return; // live Bhuvan proxy: network only
  if(new URL(u).origin===location.origin){ // app files: network first, fall back to cache
    e.respondWith(fetch(r,{cache:'no-cache'}).then(res=>{if(res.ok){const cp=res.clone();caches.open(V).then(c=>c.put(r,cp))}return res}).catch(()=>caches.match(r,{ignoreSearch:false}).then(h=>h||caches.match('index.html'))));
  }
});
