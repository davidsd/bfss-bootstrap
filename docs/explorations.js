function transverse(m,z){
 let a=1,b=z
 for(let n=2;n<=m;n++) [a,b]=[b,(2*(n-.7)*z*b-(n-1)*a)/(n-.4)]
 return m?b:1
}
function traceCurve(f,x0,dx,y0,dy){
 return 'M'+Array.from({length:201},(_,i)=>{
   const u=(1-Math.cos(Math.PI*i/200))/2
   return (x0+dx*u).toFixed(4)+' '+(y0-dy*f(u)).toFixed(4)
 }).join('L')
}
const tailModels=[
 ['16',9,9,16,'BFSS has one invariant channel. A nonzero amplitude gives a finite eighth moment and a linearly divergent tenth moment. The unfiltered exclusion is numerical.'],
 ['8',5,null,6,'The decaying candidate is odd under exchange of the two branes. The remaining state would have to decay faster than any power. Level 6 gives an exact contradiction.'],
 ['4',3,null,8,'The invariant solutions of the leading equation are constant. Normalizability rules them out. With all equations imposed, level 8 is numerically strongly infeasible.'],
 ['2a',2,1.5,12,'A nonzero tail in this sector would make even the second moment diverge. The restricted equations give no contradiction through level 14 when this divergence is allowed.'],
 ['2b',2,3.5,6,'At fixed |j| = 13/4, even the restricted equations exclude the entire sector at level 6, including states with a nonzero tail.'],
 ['2c',2,null,12,'The other seven angular sectors admit no normalizable power law, so the zero-amplitude test rules them out.']
]
function tableHead(n,name){
 return `<div class="vhead"><h3>${name}</h3>${paperLink(paperLocations.table[n],'Table '+n,'small-link')||'<span>Table '+n+'</span>'}</div>`
}
function tailPanel(){
 return `<section id="tails" class="lab" data-lab="tails">${tableHead(6,'Which equations survive?')}
 <div class="lab-controls"><div class="lab-choice"><span>Supercharges</span>
 <div class="options" role="group" aria-label="Supercharges">${[16,8,4,2].map(n=>`<button type="button" data-model="${n}" aria-pressed="${n===16}">${n}</button>`).join('')}</div></div>
 <label class="lab-choice" hidden>Angular sector <select aria-label="Angular sector"><option value="2a">|j| = 5/4</option><option value="2b">|j| = 13/4</option><option value="2c">Other |j|</option></select></label></div>
 <div class="tail-stats" aria-live="polite"></div>
 <label class="growth">${rich('Multiplier growth $g$')} <input type="range" aria-label="Multiplier growth" min="0" max="14" step=".5" value="10"><output>10</output></label>
 <div class="tail-test" aria-live="polite"></div>
 <p class="lab-note"></p>
 <div class="lab-links"><a href="#section/4/g-4.4">Counting states ${icon('right',15)}</a><a href="#appendix/E">Derive the tail ${icon('right',15)}</a></div></section>`
}
function updateTail(box){
 const model=box.querySelector('[data-model][aria-pressed="true"]').dataset.model,sector=box.querySelector('select')
 sector.parentElement.hidden=model!=='2'
 const [,d,nu,level,note]=tailModels.find(m=>m[0]===(model==='2'?sector.value:model))
 const a=nu?2*nu-d:Infinity,g=+box.querySelector('input').value
 const stat=(k,v)=>`<div><span>${k}</span><strong>${v}</strong></div>`
 const exponent=nu===1.5?'3/2':nu===3.5?'7/2':nu
 box.querySelector('.tail-stats').innerHTML=stat('Allowed tail',nu?mathHTML('r^{-'+exponent+'}'):'None')+
   stat('Shell probability',nu?mathHTML('R^{-'+a+'}'):'Rapid decay')+
   stat(model!=='2'?rich('Exclude $\\mathcal A=0$'):sector.value==='2b'?'Exclude this sector':rich('$\\mathcal A=0$, all $j$'),'Level '+level)
 box.querySelector('output').textContent=g
 box.querySelector('.tail-test').innerHTML=['Q_\\alpha','H'].map((s,i)=>{
   const bound=a+i+1,ok=g<bound
   return `<div class="${ok?'allowed':'check'}"><div>${mathHTML(s)} <span>${nu?mathHTML('g<'+bound):'All multipliers'}</span></div><b>${ok?'Error vanishes':'No guarantee'}</b><span>${nu?mathHTML('O(R^{'+(g-bound)+'})'):'Any power'}</span></div>`
 }).join('')
 const joint=model==='2'?rich(' Without fixing $j$, the full equations exclude $\\mathcal A=0$ at level 12.'):''
 box.querySelector('.lab-note').innerHTML=note+joint+(nu?' At the threshold, the estimate alone cannot guarantee that the error vanishes.':'')
}
function modePanel(){
 return `<section class="lab" id="modes" data-lab="modes">${tableHead(15,'One-row oscillator spectrum')}
 <div class="lab-controls"><div class="lab-choice"><span>${rich('Mode $m$')}</span>
 <div class="counter"><button type="button" data-step="-1" aria-label="Previous mode">−</button><output>1</output><button type="button" data-step="1" aria-label="Next mode">+</button></div></div>
 <input type="range" aria-label="Mode number" min="0" max="20" step="1" value="1"></div>
 <div class="mode-grid" aria-live="polite"></div>
 <details class="mode-formulas"><summary>Frequency formulas</summary>${['\\sqrt{15/2+25m(m+13/5)/4}','\\sqrt{1+25m(m+3/5)/4}','3+5m/2'].map((t,i)=>`<div>${['Radial','Transverse','Fermion'][i]} ${mathHTML(t)}</div>`).join('')}</details>
 <div class="mode-profile"></div><p class="lab-note"></p>
 <div class="lab-links"><a href="#section/6/e-6.34">Transverse modes ${icon('right',15)}</a><a href="#section/6/spin">Spinning string animation ${icon('right',15)}</a></div></section>`
}
function updateModes(box){
 const m=+box.querySelector('input').value
 box.querySelector('output').textContent=m
 for(const b of box.querySelectorAll('[data-step]'))b.disabled=+b.dataset.step<0?m===0:m===20
 const f=[Math.sqrt(7.5+6.25*m*(m+2.6)),Math.sqrt(1+6.25*m*(m+.6)),3+2.5*m]
 box.querySelector('.mode-grid').innerHTML=`<div class="mode-line"><span>Fluctuation</span><span>Spin(7)</span><span>${mathHTML('\\alpha_{a,m}/\\omega_1')}</span></div>`+
   f.map((v,i)=>`<div class="mode-line"><strong>${['Radial boson','Transverse bosons','Fermions'][i]}</strong><span>${mathHTML('\\mathbf{'+[1,7,8][i]+'}')}</span><span><i style="--percent:${100*v/Math.max(...f)}%;--hue:${['#00887b','#396cc5','#9760bd'][i]}"></i>${v.toFixed(4)}</span></div>`).join('')
 box.querySelector('.mode-profile').innerHTML=`<div><strong>${rich('Transverse profile $F_{'+m+'}(z)$')}</strong><span>${m%2?'Odd':'Even'} across the fold</span></div>
 <svg viewBox="0 0 460 118" role="img" aria-label="Transverse mode ${m} from z minus one to one. The fold is at zero.">
 <g stroke="#c6d6e3"><path d="M16 51h428"/><path d="M230 6v90" stroke-dasharray="3 3"/></g>
 <path d="${traceCurve(u=>transverse(m,2*u-1),16,428,51,43)}" fill="none" stroke="#396cc5" stroke-linejoin="round" stroke-width="2"/>
 <g text-anchor="middle" fill="#536775" font-size="13"><text x="16" y="113">−1</text><text x="230" y="113">0</text><text x="444" y="113">1</text></g></svg>`
 box.querySelector('.lab-note').innerHTML=rich(m===0?'The constant transverse profile tilts the whole string. It is omitted when constructing highest weights. The radial oscillator and the fermions are physical excitations.':m===1?'The two sheets move in opposite directions. One circularly polarized quantum costs $\\sqrt{11}\\,\\omega_1$ and gives the second row one box.': 'The transverse profile has '+m+' interior nodes. A circular polarization can still carry a second spin, at a higher energy per unit spin than the first mode.')
}
function initLabs(){
 for(const box of main.querySelectorAll('[data-lab]')){
   const refresh=()=>box.id==='tails'?updateTail(box):updateModes(box)
   box.oninput=refresh
   box.onchange=refresh
   box.onclick=evt=>{
     const btn=evt.target.closest('button')
     if(!btn)return
     if(btn.dataset.model)for(const b of box.querySelectorAll('[data-model]'))b.setAttribute('aria-pressed',String(b===btn))
     if(btn.dataset.step)box.querySelector('input').stepUp(+btn.dataset.step)
     refresh()
   }
   refresh()
 }
}
