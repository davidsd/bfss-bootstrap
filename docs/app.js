'use strict'
const $=s=>document.querySelector(s), $$=s=>[...document.querySelectorAll(s)]
for(const e of equations) e.page=onPage[e.id]||e.page
const main=$('#main'), popup=$('#popup')
function icon(name,size=18){
 const glyph={
 right:'M3 12h17m-6-6 6 6-6 6', up:'M5 19 19 5M6 5h13v13', search:'M20 20l-5-5M17 10a7 7 0 1 1-14 0 7 7 0 0 1 14 0',
 down:'M6 9l6 6 6-6',plus:'M5 12h14M12 5v14',close:'M6 6l12 12M6 18 18 6',paper:'M5 3h9l5 5v13H5z M13 3v6h6M8 13h8m-8 4h5',
 play:'M7 4v16l12-8z',pause:'M8 5v14M16 5v14',menu:'M3 7h18M3 16h18',expand:'M4 10V4h6m4 0h6v6m0 4v6h-6M4 14v6h6',copy:'M9 9h11v12H9zM15 6V3H4v12h2',back:'M20 12H3l6 6M3 12l6-6',more:'M12 2a10 10 0 1 1 0 20 10 10 0 0 1 0-20M12 17v-6M12 7v.3'
 }
 return `<svg aria-hidden="true" width="${size}" height="${size}" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.65" stroke-linejoin="round" stroke-linecap="round"><path d="${glyph[name]}"/></svg>`
}
window.mathHTML=(math,displayMode=false)=>katex.renderToString(math,{displayMode,macros,strict:'ignore',throwOnError:true})
const esc=s=>String(s).replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;').replaceAll('"','&quot;')
const rich=s=>s.split('$').map((s,i)=>i%2?mathHTML(s):esc(s)).join('')
const clean=s=>s.replace(/\$|\\mathrm|[{}]/g,'')
const byId=Object.fromEntries(equations.flatMap(e=>[e.id,...e.numbers].map(n=>[n,e])))
const groups={...chapters,...appendices}
const title=id=>rich(groups[id][0])
const ids=Object.keys(chapters), keys=Object.keys(appendices).sort(), order=[...ids,...keys]
const label=id=>chapters[id]?'Section '+id:'Appendix '+id
const withPaper=typeof paperView==='function'
function paperLink(page,text,cls='',size=15){
 return withPaper?`<a class="${cls}" href="#paper/${page}">${text} ${icon('right',size)}</a>`:''
}
const pdf=(page=1,name='Paper PDF')=>!withPaper?'':`<a class="pdf" href="paper.pdf#page=${page}" target="_blank" rel="noopener">${icon('paper',17)} ${name} ${icon('up',14)}</a>`
const short=id=>`<span class="num">${isNaN(id)?id:'0'+id}</span>`
for(let id of ids) for(let [n,t] of chapters[id].slice(4))if(n)groupNames[n]=t
const plates=[null,
['1','An island and a peninsula',null],['2','Nine admissible weight paths',null],['2','Comb channel notation',null],
['3','Planar bounds through level 13',null],['3','The fourth-moment valley',null],['3','The fourth moment at fixed size',null],['3','A shell and a bound core',null],
['4','The $\\mathrm{SU}(2)$ island',null],['4','Higher moments at $N=2$',null],['4','Commutators and island closure',null],['4','The $\\mathrm{SU}(3)$ island',null],['4','Bounds at $N=4$',null],['4','Eight supercharges',null],['4','Four supercharges',null],
['5','The vector adjoint gap',null],['5','Extrapolations and Monte Carlo',null],
['6','The single folded string',null],['6','The two-row string',null],['6','Binding energy at fixed first spin',null],
['F','Two supercharges at infinite $N$',null],['I','Angular fluctuations of a straight string',null]]
for(const id of Object.keys(groups))groups[id][1]=+contents[id]
plates.forEach((plate,i)=>{if(plate)plate[2]=paperLocations.figure[i]})
const plateNotes={
 1:'Gray marks level 5 and teal marks level 9. At level 9 the two-color region closes, while the planar region remains open.',
 2:'The steps follow two spinors, two vectors and a final spinor. A small loop is a zero-weight step.',
 4:'The printed dots use the earlier scan. The interactive markers use the refined estimates in Table 10. At $x_2=17/18$ and $1$, the level 13 constraints used in the scan give only an outer bound.',
 5:'The orange surface is a smoothed interpolation of the level 11 samples. The vertical axis is logarithmic.',
 7:'Shell thickness represents the fraction of D0-branes on the sphere. The three configurations are schematic.',
 11:'The printed level 11 contour uses 72 directions. The interactive version uses all 144, with the same four extrema. At level 12 a few relations may be missing.',
 15:'The last level 13 point at $x_2=1$ uses a relaxation. The upper bound still applies.',
 16:'Both panels use the same spin-one points at $c=-1$, maximized over the sampled sizes. At the other spins the left panel bounds the minimum over both signs. Stars extrapolate to infinite level. The Monte Carlo points have arbitrary horizontal positions on the left because their spins are unknown.',
 18:'The folded string turns in the 12-plane. Its two arms rotate in the 34-plane with opposite transverse displacements.'
}
const viewers={
 planar:['3','Planar bounds',4,'Bootstrap levels','Infinite $N$'],
 valley:['3','The fourth-moment valley',5,'3D surface','Level 11'],
 shell:['3','A shell and a bound core',7,'Coulomb branch','Infinite $N$'],
 finite:['4','Finite $N$ islands',8,'Bootstrap levels','Finite $N$'],
 moments:['4','Higher moments',9,'Closed islands','Two colors'],
 gap:['5','Adjoint gap',15,'Bootstrap levels','Vector sector'],
 spin:['6','Spinning strings',18,'Animation','Two spins']
}
const viewerOrder=Object.keys(viewers).sort((a,b)=>viewers[a][0]-viewers[b][0]||viewers[a][2]-viewers[b][2])
const viewFor=i=>[9,10].includes(+i)?'moments':[11,12].includes(+i)?'finite':Object.keys(viewers).find(k=>viewers[k][2]===+i)
function viewerURL(v,n){return '#section/'+viewers[v][0]+'/'+v+(v==='moments'?'/'+(n==10?'O6':'x4'):v==='finite'?'/'+({11:3,12:4}[n]||2):'')}
function activeScanLink(box){
 const v=box.dataset.mount
 const {rank,obs,selected,comparing,detail,focus}=box.saveView()
 const axis=v==='finite'?'/'+rank:v==='moments'?'/'+obs:''
 const view=focus?'focus':detail?'detail':'full'
 return '#section/'+viewers[v][0]+'/'+v+axis+'?levels='+selected.join(',')+'&view='+view+(comparing?'':'&mode=single')
}
function updateFragment(hash){
 if(location.hash===hash)return
 history.replaceState(history.state,'',hash)
 lastHash=location.hash
}
const base=id=>chapters[id]?'#section/'+id:'#appendix/'+id
const list=(items)=>items.map(id=>`<a class="row" href="${base(id)}">${short(id)}<span>${title(id)}</span>${icon('right',18)}</a>`).join('')
const close=`<button aria-label="Close" data-close class="close">${icon('close',21)}</button>`
const cleanups=[]
const $nav=$('#nav')
const navLabels=['Introduction','Group theory','Infinite $N$','Finite $N$','Adjoint gaps','Spinning strings','Discussion']
$nav.innerHTML=ids.map((id,i)=>`<a href="${base(id)}" data-sec="${id}" aria-label="Section ${id}. ${clean(chapters[id][0])}">${rich(navLabels[i])}</a>`).join('')
function navEdges(){
 $nav.classList.toggle('more-left',$nav.scrollLeft>1)
 $nav.classList.toggle('more-right',$nav.scrollWidth-$nav.clientWidth-$nav.scrollLeft>1)
}
$nav.addEventListener('scroll',navEdges,{passive:true})
new ResizeObserver(navEdges).observe($nav)
$('#search').innerHTML=icon('search',19)+'<span>Search</span><kbd>⌘ K</kbd>'
function setNav(page,id,origin){
 let sec=page==='section'||page==='appendix'?id:null
 if(withPaper&&page==='paper')sec=paperGroup(+id,origin)
 if(appendices[sec])sec=ids.find(k=>chapters[k][3].includes(sec))
 for(const link of $nav.children){
   const active=link.dataset.sec===sec
   link.classList.toggle('active',active)
   if(active){
     link.setAttribute('aria-current','location')
     const end=$nav.scrollWidth-$nav.clientWidth
     if(link.offsetLeft+link.offsetWidth<=$nav.clientWidth-22)$nav.scrollLeft=0
     else if(link.offsetLeft>=end+22)$nav.scrollLeft=end
     else $nav.scrollLeft=link.offsetLeft-($nav.clientWidth-link.offsetWidth)/2
   }else link.removeAttribute('aria-current')
 }
 if(!sec)$nav.scrollLeft=0
 navEdges()
}
$('#backtop').onclick=()=>scrollTo({top:0,behavior:'smooth'})
document.addEventListener('click',e=>{

 if(e.target.closest('a[href^="#"]:not([data-plate])')&&popup.open)popup.close()
})
function home(annex){
 main.innerHTML=`<div class="hero">
 <div class="intro"><div class="eyebrow"><i></i> Interactive companion</div>
 <h1>Bootstrapping BFSS<br>at finite and infinite <em>N</em></h1>
 <div class="authors">Kabir Bajaj, Vasiliy Dommes, Henry W. Lin,<br>David Simmons-Duffin, Zechuan Zheng</div>
 <div class="actions"><a class="primary" href="#section/1">Start reading ${icon('right')}</a><div class="paper-links"><a class="pdf" href="https://arxiv.org/pdf/2612.47222" target="_blank" rel="noopener">PDF ${icon('up',15)}</a><a class="pdf" href="https://github.com/davidsd/bfss-bootstrap" target="_blank" rel="noopener">GitHub ${icon('up',15)}</a></div></div></div>
 <figure class="scan-cover" aria-label="Bootstrap bounds at finite and infinite N"></figure></div>
 <div class="home-index" id="contents"><section><div class="linehead"><h2>Contents</h2><div class="tabs"><a href="#contents" class="${annex?'':'selected'}">Sections</a><a href="#appendices" class="${annex?'selected':''}">Appendices</a></div></div>
 <div class="entries">${list(annex?keys:ids)}</div></section>
 <section><div class="linehead"><h2>Interactive figures</h2></div>
 <div class="features">${viewerOrder.map(v=>`<a class="feature" href="${viewerURL(v)}"><img src="${v}.svg" alt=""><div><small>§${viewers[v][0]} &nbsp;·&nbsp; ${viewers[v][3]}</small><strong>${rich(viewers[v][1])}</strong></div>${icon('up',16)}</a>`).join('')}</div></section></div>`
 cleanups.push(cover($('.scan-cover')))
}

function eqNum(e){return e.numbers.length?e.numbers[0]+(e.numbers.length>1?'–'+e.numbers.at(-1):''):''}
function narrowFormula(e){
 const t=String.raw, s=e.math
 switch(e.id){
   case '2.57':return s.replace('B_{ij}','&B_{ij}').replace(' &=',t` \\ &={}`).replace(' [u_1,\\dots,u_k]',t`\\ &\quad\times [u_1,\dots,u_k]`)
   case 'B.11':return s.replace('c(', '&c(').replace(' &=',t`\\ &={}`).replace(t`\qquad (\textrm`,t`\\ &(\textrm`).replace('dominant, ',t`dominant, }\\ &\textrm{`)
   case '3.16':return s.replace(/\\frac\{([^{}]+)\}\{([^{}]+)\}/g,(_,a,b)=>{
     const parts=a.trim().split(/ (?=[+-] )/), lines=[]
     for(let i=0;i<parts.length;i+=3)lines.push(parts.slice(i,i+3).join(' '))
     const denominator=b.includes('lambda_2')?t`\begin{gathered}${b.replace(' (5/2',t`\\ \times (5/2`)}\end{gathered}`:b
     return t`\frac{\begin{gathered}${lines.join('\\\\')}\end{gathered}}{${denominator}}`
   }).replace(t`(1\otimes e_`,t`\\ &\quad\times (1\otimes e_`)
   case '4.7':case '4.9':case '4.15':case '4.16':case '4.20':case '5.6':case '6.34':case 'E.5':case 'E.6':case 'E.9':case 'E.11':case 'J.10':
     if(!s.includes('&')&&s.includes(t`\qquad`))return t`\begin{gathered}${s.replaceAll(t`\qquad`,t`\\`)}\end{gathered}`
     return
   case 'D.1':return s.replace(/(?:\\qquad)+\s*(x_[48]) =/g,t`\\ $1 &=`)
   case 'D.2':return s.replace(t`-\frac{1}{11}\left(`,t`\\ &\quad-\frac{1}{11}\Bigl(`)
     .replaceAll(t`+\delta`,t`\\ &\qquad+\delta`).replace(t`\right),`,t`\Bigr),`)
   case 'D.3':return t`\begin{aligned}${s.replace(t`\qquad`,t`\\`).replaceAll(t`\equiv`,t`&\equiv`)}\end{aligned}`
   case 'D.4':return s.replace(t`+\frac 2 5`,t`\\ &\quad+\frac 2 5`)
 }
}
function formula(e){
 const compact=narrowFormula(e)||reflowDisplay(e), normal=mathHTML(e.math,true)
 const content=compact?`<div class="wide-eq">${normal}</div><div class="narrow-eq">${mathHTML(compact,true)}</div>`:normal
 return `<div class="typeset" tabindex="0">${content}</div>`
}
function equation(e){
 return `<div class="eq" id="e-${e.id}">${formula(e)}
 <button type="button" data-equation="${e.id}" aria-label="${why[e.id]?'Explain':'Inspect'} equation ${eqNum(e)}">${eqNum(e)?'('+eqNum(e)+')':''}${why[e.id]?'<span>Why?</span>':icon('expand',14)}</button></div>`
}
function show(content,cls=''){
 popup.className=cls;popup.innerHTML=content
 if(!popup.open)popup.showModal()
 popup.scrollTop=0;sizeMath(popup)
}
function inspect(e){
 const note=why[e.id], tag=eqNum(e)?'Equation '+eqNum(e):label(e.sec)+' · p. '+e.page
 show(`<div class="dialoghead">${tag}${close}</div><h2 id="dialogtitle">${note?rich(note[0]):rich(groupNames[e.group]||groups[e.sec][0])}</h2>${formula(e)}
 ${note?'<p class="body">'+rich(note[1])+'</p>':''}
 <div class="dialoglinks"><a href="${base(e.sec)}/e-${e.id}">Section guide ${icon('right',16)}</a>${paperLink(e.page+'/'+e.sec,'Read page '+e.page,'',16)}</div>`)
}
const imageSizes=window.plateSizes
function plate(n){
 const [s,name]=plates[n]
 return `<figure class="original"><button type="button" data-plate="${n}" aria-label="Enlarge figure ${n}"><img src="plates/${n}.webp" alt="${clean(name)}" style="aspect-ratio:${imageSizes[n][0]}/${imageSizes[n][1]}" loading="lazy"><span>${icon('expand')}</span></button><figcaption><b>Figure ${n}</b>${rich(name)}${plateNotes[n]?`<span class="caption-note">${rich(plateNotes[n])}</span>`:''} </figcaption></figure>`
}
function openPlate(n,origin){
 const [s,name,page]=plates[n],v=viewFor(n)
 const box=origin?.querySelector('[data-mount]')
 const back=box?.loadSelection&&box.dataset.mount===v?activeScanLink(box):v?viewerURL(v,n):base(s)
 show(`<div class="dialoghead">Figure ${n} &nbsp; / &nbsp; ${label(s)} ${close}</div><h2 id="dialogtitle">${rich(name)}</h2>
 <button class="zoom-plate small-link" aria-pressed="false" type="button">${icon("expand",16)} Zoom in</button><div class="lightbox" tabindex="0"><img src="plates/${n}.webp" alt="${clean(name)}"></div>
 ${plateNotes[n]?`<div class="caption-note">${rich(plateNotes[n])}</div>`:''}
 <div class="dialoglinks"><a href="${esc(back)}">${v?'Interactive version':label(s)} ${icon('right',16)}</a>${pdf(page,'Page '+page)}
 <span class="step"><button data-plate="${n===1?21:n-1}" aria-label="Previous figure">${icon('back')}</button><button data-plate="${n===21?1:n+1}" aria-label="Next figure">${icon('right')}</button></span></div>`,'plateDialog')
 const zoom=popup.querySelector('.zoom-plate')
 zoom.onclick=()=>{
   const enlarged=$('.lightbox').classList.toggle('magnified')
   zoom.setAttribute('aria-pressed',String(enlarged))
   zoom.innerHTML=icon('expand',16)+(enlarged?' Fit figure':' Zoom in')
 }
 $('.lightbox img').onclick=()=>zoom.click()
}
function view(v){
 let [s,t,num,kind]=viewers[v]
 return `<section id="${v}" class="viewer"><div class="vhead"><div><div class="eyebrow">${kind}</div><h3>${rich(t)}</h3></div><button class="small-link" data-plate="${num}">Figure ${num} ${icon('expand',14)}</button></div><div data-mount="${v}"></div></section>`
}
function mount(){
 for(const box of $$('[data-mount]')){
   const v=box.dataset.mount
   const fn=v==='spin'?mountSpin:v==='valley'?mountValley:mountScans
   cleanups.push(fn(box,v))
   if(box.loadSelection){
     const record=evt=>{
       if(!applyingRoute&&evt.target.closest(evt.type==='click'?'button':'select'))updateFragment(activeScanLink(box))
     }
     box.addEventListener('click',record)
     box.addEventListener('change',record)
   }
   if(v==='finite'){
     box.addEventListener('click',evt=>{
      const r=evt.target.closest('[data-rank]')?.dataset.rank
      if(!r)return
      const btn=box.closest('.viewer').querySelector('[data-plate]')
      btn.dataset.plate=({2:8,3:11,4:12})[r]
      btn.innerHTML='Figure '+btn.dataset.plate+' '+icon('expand',14)
     })
   }
 }
}
function minimaPanel(){
 const controls=Object.keys(minima).map(n=>`<button type="button" data-minimum="${n}" aria-pressed="${n==='4'}" aria-label="Minimize moment ${n}">${mathHTML('x_{'+n+'}')}</button>`).join('')
 return `<section class="minima" id="minima"><h3>Expectation values at the minima</h3>
 <p class="body">Each choice of moment gives a separate optimization problem. The highlighted column gives the value of the moment being minimized. The other entries at the numerical solution need not be unique.</p>
 <div class="minima-bar"><div role="group" aria-label="Moment to minimize"><span>Minimize</span>${controls}</div>${paperLink(paperLocations.table[10],'Tables 10–13','small-link')||'<span>Tables 10–13</span>'}</div>
 <div class="minima-table" aria-live="polite">${minimaTable(4)}</div></section>`
}
function minimaTable(n){
 const moment=k=>mathHTML('x_{'+k+'}')
 const labels=['Level',moment(2),mathHTML('\\tfrac19\\langle\\operatorname{tr} P^I P^I\\rangle'),...Array.from({length:n/2-1},(_,i)=>moment(i*2+4)),mathHTML('\\hat A'),mathHTML('\\hat B')]
 const cells=(row,head)=>row.map((s,i)=>{
   const tag=head||!i?'th':'td'
   return `<${tag} ${head?'scope="col"':!i?'scope="row"':''} ${i===row.length-3?'class="goal"':''}>${s==='--'?'—':s}</${tag}>`
 }).join('')
 const note=n===4?String.raw`At levels 11 and 13 the remaining entries come from the computed point closest to the minimum. At level 13 the minimum is approached only as $x_6$ grows without bound. We estimate that it lies about $10^{-5}$ below the value shown. The four-fermion operators first enter after level 5.`:
 String.raw`The remaining entries are those of the computed point nearest the minimum. Its location differs from the quoted one by at most $4\times10^{-6}$ in $x_2$ and $3\times10^{-5}$ in the momentum column.`
 return `<div class="table-scroll" tabindex="0" role="region" aria-label="Table ${8+n/2}, minimum of moment ${n}"><table><thead><tr>${cells(labels,true)}</tr></thead><tbody>${minima[n].map(row=>'<tr>'+cells(row,false)+'</tr>').join('')}</tbody></table></div>
 <p class="table-note">Parentheses give uncertainties in the last digits. ${rich(note)}</p>`
}
function showMinimum(box){
 const scroll=box.querySelector('.table-scroll'),goal=scroll.querySelector('thead .goal')
 if(!scroll.clientWidth)return
 const sticky=scroll.querySelector('th').offsetWidth
 const left=goal.offsetLeft-sticky, right=goal.offsetLeft+goal.offsetWidth-scroll.clientWidth
 if(scroll.scrollLeft<right||scroll.scrollLeft>left)scroll.scrollLeft=Math.max(0,(left+right)/2)
}
main.addEventListener('click',e=>{
 const button=e.target.closest('[data-minimum]')
 if(!button)return
 const box=button.closest('.minima')
 for(const b of box.querySelectorAll('[data-minimum]'))b.setAttribute('aria-pressed',String(button===b))
 box.querySelector('.minima-table').innerHTML=minimaTable(Number(button.dataset.minimum))
 showMinimum(box)
 if(!applyingRoute)updateFragment('#'+location.hash.slice(1).split('/').slice(0,2).join('/')+'/minima/'+button.dataset.minimum)
})
function citationLink(key,expanded=false){
 const [number,author,title,url]=citedWorks[key]
 if(!url){
   const label=esc('['+number+'] '+author+' — '+title)
   return expanded
     ?`<div class="source-link"><span>[${number}]</span><span>${esc(title)}<small>${esc(author)}</small></span></div>`
     :`<span title="${label}" aria-label="${label}">${number}</span>`
 }
 const destination=url.startsWith('https://arxiv.org/abs/')?'arXiv:'+url.split('/abs/')[1]:new URL(url).hostname
 const label=esc('['+number+'] '+author+' — '+title+' ('+destination+')')
 const content=expanded
   ?`<span>[${number}]</span><span>${esc(title)}<small>${esc(author)} · ${esc(destination)}</small></span>${icon('up',14)}`
   :number
 return `<a class="${expanded?'source-link':'cite-link'}" href="${esc(url)}" aria-label="${label}" title="${label}" target="_blank" rel="noopener noreferrer">${content}</a>`
}
function inlineSources(keys){
 return '<span class="cite-group">['+keys.split(',').map(key=>citationLink(key)).join(', ')+']</span>'
}
function referencesFor(id,body){
 const cited=new Set(sectionWorks[id])
 for(const [,keys] of body.matchAll(/\[@([^\]]+)\]/g))for(const k of keys.split(','))cited.add(k)
 if(!cited.size)return ''
 const links=[...cited].sort((a,b)=>citedWorks[a][0]-citedWorks[b][0]).map(key=>citationLink(key,true))
 return `<details class="sources"><summary>${icon('plus',16)} References <small>${links.length}</small></summary>${links.join('')}</details>`
}
function passage(s){
 return s.split('$').map((x,i)=>i%2?mathHTML(x):esc(x).replace(/\(([1-7A-J]\.\d+)\)|\bAppendix ([A-J](?:\.\d+)?)\b|\bTable (\d+)\b/g,(text,k,a,t)=>{
   if(t&&paperLocations.table[t]&&(withPaper||(t>=10&&t<=13)))return `<a class="inline-ref" href="${t>=10&&t<=13?'#appendix/D/minima/'+(2*t-16):'#paper/'+paperLocations.table[t]}">${text}</a>`
   if(a)return `<a class="inline-ref" href="#appendix/${a[0]}${a.includes('.')?'/g-'+a:''}">${text}</a>`
   const e=byId[k]
   return e?`<button class="inline-ref" type="button" data-equation="${e.id}">${text}</button>`:text
 }).replace(/\[@([^\]]+)\]/g,(_,keys)=>inlineSources(keys))).join('')
}
function flow(items,sec){
 return items.map(item=>{
   if(Array.isArray(item)){
     const [heading,...steps]=item
     return `<details class="derivation" id="${foldId(sec,heading)}"><summary>${icon('plus',16)}<span>${rich(heading)}</span></summary><div>${flow(steps,sec)}</div></details>`
   }
   if(byId[item])return equation(byId[item])
   if(item==='@upperProof')return '<p class="body"><a href="https://github.com/davidsd/bfss-bootstrap/blob/main/infinite-n/upper-edge/upper-edge.pdf">Proof of the upper bound (Chapter 2, Theorem A)</a></p>'
   if(item==='@tails')return tailPanel()
   if(item==='@modes')return modePanel()
   if(item==='@modeLink')return `<a class="topic-link" href="#appendix/I/modes">Explore the oscillator spectrum ${icon('right',17)}</a>`
   if(item==='@tailLink')return `<a class="topic-link" href="#section/4/tails">Compare the allowed tails ${icon('right',17)}</a>`
   if(item==='@minima')return minimaPanel()
   if(item.startsWith('!'))return view(item.slice(1))
   if(item.startsWith('@'))return plate(item.slice(1))
   return `<p class="body">${passage(item)}</p>`
 }).join('')
}
function annexBody(id){
 const [_,pg,lead]=appendices[id]
 let content=`<p class="body">${passage(lead)}</p>`
 for (const group of [id,...Object.keys(groupNames).filter(g=>g.startsWith(id+'.'))]){
   if(group!==id)content+=`<h3 id="g-${group}"><span>${group}</span> ${groupNames[group]}</h3>`
   content+=flow(window.reading[group]||[],id)
   if(group!==id)content+=paperLink(contents[group],'Read in paper · p. '+contents[group],'small-link openpage')
 }
 if(id==='G')content+=`<a class="small-link" href="https://github.com/Canonical111/SparseRREF" target="_blank" rel="noopener">sparseRREF ${icon('up',15)}</a>`
 return content
}
function extra(a){
 return `<details class="extra" id="a-${a}"><summary>${short(a)}${title(a)}${icon('plus')}</summary><div class="extraInner"><a class="small-link" href="${base(a)}">Open appendix ${icon('right',16)}</a>${annexBody(a)}</div></details>`
}
function block([n,heading,...items]){
 const body=flow(items,n[0]||'1')+flow(window.reading[n]||[],n[0]||'1')
 return `<section class="block" id="g-${n||'start'}"><h2>${n.includes('.')&&!n.startsWith('7.')?'<span>'+n+'</span> ':''}${rich(heading)}</h2>${body}${paperLink(contents[n]||5,'Read in paper · p. '+(contents[n]||5),'small-link openpage')}</section>`
}

function reader(s){
 const [name,pg,lead,anns,...blocks]=groups[s], appendix=!!appendices[s]
 const next=order[order.indexOf(s)+1],prev=order[order.indexOf(s)-1]
 const intro=`<div class="chapterHead"><div class="eyebrow"><i></i> ${label(s)}${withPaper?`<a class="readpaper" href="#paper/${pg}/${s}">${icon('paper',15)} Read full text</a>`:''}</div><h1>${title(s)}</h1>${appendix?'':'<p class="lead">'+rich(lead)+'</p>'}</div>`
 const localLinks=appendix?Object.entries(groupNames).filter(([g])=>g.startsWith(s+'.')):blocks
 const sidebar=`<aside><div><a class="backlink" href="#${appendix?'appendices':'contents'}">${icon('back',16)} Contents</a>
 ${localLinks.length?'<h4>On this page</h4>':''}${localLinks.map(([g,t])=>`<a href="${base(s)}/g-${g||'start'}">${rich(t)}</a>`).join('')}
 ${(anns||[]).length?`<h4>Appendices</h4>${anns.map(a=>`<a href="${base(s)}/a-${a}">${a} &nbsp; ${title(a)}</a>`).join('')}`:''}
 ${appendix?ids.filter(id=>chapters[id][3].includes(s)).map(id=>`<a href="${base(id)}">§${id} &nbsp; ${title(id)}</a>`).join(''):''}
 ${withPaper?'<div class="sidefoot">'+pdf(pg,'Page '+pg)+'</div>':''}</div></aside>`
 main.innerHTML=`<div class="reader">${sidebar}<article>${intro}
 ${appendix?annexBody(s):blocks.map(block).join('')}
 ${referencesFor(s,JSON.stringify(appendix?Object.entries(window.reading).filter(([id])=>id.split('.')[0]===s):blocks))}
 ${anns?.length?`<section class="related"><h2>Appendices</h2>${anns.map(extra).join('')}</section>`:''}
 <div class="nextprev"><a href="${prev?base(prev):'#home'}">${icon('back',16)}${prev?label(prev):'Overview'}</a>
 <a href="${next?base(next):'#home'}">${next?title(next):'Overview'} ${icon('right')}</a></div></article></div>`
 mount()
 initLabs()
}

function foldId(id,name){
 return 'derive-'+id+'-'+clean(name).toLowerCase().replace(/[^a-z0-9]+/g,'-')
}
const searchIndex=[],foldPages=new Map()
function indexSteps(id,steps,group){
 for(const item of steps){
   if(!Array.isArray(item))continue
   const [head,...nested]=item
   const url=base(id)+'/'+foldId(id,head)
   const first=nested.flat(Infinity).find(x=>byId[x]||/^@\d+$/.test(x))
   foldPages.set(url,byId[first]?.page||plates[first?.slice(1)]?.[2]||Number(contents[group]||contents[id]))
   searchIndex.push([label(id),head,url,nested.filter(x=>typeof x==='string').join(' ')])
   indexSteps(id,nested,group)
 }
}
for(const [id,steps] of Object.entries(window.reading)){
 const sec=id.split('.')[0]
 indexSteps(sec,steps,id)
 if(appendices[sec]){
   if(id!==sec)searchIndex.push(['§ '+id,groupNames[id],base(sec)+'/g-'+id,steps.filter(x=>typeof x==='string').join(' ')])
 }
}
for(const [id,blocks] of Object.entries(chapters))for(const [group, ,...steps] of blocks.slice(4))indexSteps(id,steps,group)
searchIndex.push(['Table 6','Allowed tails and valid equations','#section/4/tails','supercharges power laws power law tails ground states'],
 ['Table 15','One-row oscillator spectrum','#appendix/I/modes','frequency quantization Spin(7) fermions quantizing the string bosonic and fermionic modes'])
if(withPaper){
 searchIndex.push(['Table 7','SU(2) bounds at level 16','#paper/'+paperLocations.table[7],'variational estimates sixth moment'],
  ['References','Bibliography','#paper/'+paperLocations.bibliography,'citations'])
 const paperTables={
   1:'SDP sizes with and without charge conjugation',2:'Planar SDP sizes and facial reduction',
   3:'Tips of the planar peninsulas',4:'Lower edge of the peninsula at large size',
   5:'Finite-rank SDP sizes and facial reduction',8:'Lower bounds on the tenth radial moment',
   9:'First closing levels for finite observables',14:'Peninsula tips in the two-supercharge model'
 }
 for(const [n,heading] of Object.entries(paperTables))searchIndex.push(['Table '+n,heading,'#paper/'+paperLocations.table[n],''])
}
for(let i=10;i<14;i++)searchIndex.push(['Table '+i,'Minimum of $x_{'+(2*i-16)+'}$','#appendix/D/minima/'+(2*i-16),'planar correlators'])

for(const key of viewerOrder){
 const [,n,num,k]=viewers[key]
 searchIndex.push([k,n,viewerURL(key),'interactive figure '+num])
}
for(const n of [2,3,4])searchIndex.push(['§4.3','SU('+n+') bootstrap levels','#section/4/finite/'+n,'compare islands'])
for (let id of order){
 searchIndex.push([label(id),groups[id][0],base(id),groups[id][2]+' '+(window.reading[id]||[]).filter(x=>typeof x==='string').join(' ')])
 if(chapters[id])for (let [g,t,...p] of chapters[id].slice(4))searchIndex.push(['§'+(g||id),t,base(id)+'/g-'+(g||'start'),p.filter(x=>typeof x==='string').join(' ')+' '+(window.reading[g]||[]).filter(x=>typeof x==='string').join(' ')])
}
for(let e of equations) if(e.numbers.length)searchIndex.push(['Equation '+eqNum(e),why[e.id]?.[0]||groupNames[e.group]||groups[e.sec][0],base(e.sec)+'/e-'+e.id,e.numbers.join(' ')+' '+e.tex+' '+(why[e.id]?.[1]||'')])
plates.slice(1).forEach(([s,n],i)=>searchIndex.push(['Figure '+(i+1),n,'@'+(i+1),'']))
for(const entry of searchIndex){
 entry[3]=entry[3].replace(/\[@([^\]]+)\]/g,(_,keys)=>keys.split(',').map(k=>citedWorks[k][1]).join(' '))
}
const browseIndex=order.map(id=>[label(id),groups[id][0],base(id),''])
const displayOrder=new Map(equations.map((e,i)=>[e.id,i]))
function searchPosition([caption,_,url]){
 const [,id,anchor='']=url.split('/')
 if(url.startsWith('@'))return [plates[+url.slice(1)][2],1,+url.slice(1)]
 if(caption.startsWith('Table ')){
   const num=+caption.slice(6)
   return [paperLocations.table[num],2,num]
 }
 if(url.startsWith('#paper/'))return [+id,3,0]
 if(foldPages.has(url))return [foldPages.get(url),-0.5,0]
 if(anchor.startsWith('e-')){
   const eq=byId[anchor.slice(2)]
   return [eq.page,0,displayOrder.get(eq.id)]
 }
 if(viewers[anchor]){
   const num=anchor==='finite'?({3:11,4:12}[url.split('/')[3]]||8):viewers[anchor][2]
   return [plates[num][2],1,num]
 }
 const group=anchor.startsWith('g-')?anchor.slice(2):anchor==='tails'?'4.2':anchor==='modes'?'I.3':id
 return [+(contents[group]||contents[id]),anchor?-1:-2,order.indexOf(id)]
}
const positions=new Map(searchIndex.map(hit=>[hit,searchPosition(hit)]))
searchIndex.sort((a,b)=>{
 const x=positions.get(a),y=positions.get(b)
 return x[0]-y[0]||x[1]-y[1]||x[2]-y[2]
})
function searchText(text){
 return text.normalize('NFKC').toLowerCase()
   .replace(/\\(?:mathrm|mathbf|mathcal|operatorname|textrm)\b/g,'')
   .replace(/[$\\{}()_]/g,'').replace(/\s+/g,' ').trim()
   .replace(/\b(su|so|spin)\s+(?=\d)/g,'$1')
   .replace(/^§\s*/,'section ').replace(/^sec\.?\s+/,'section ').replace(/^eq\.?\s+/,'equation ')
   .replace(/^fig\.?\s+/,'figure ').replace(/^mc$/,'monte carlo')
}
const indexedText=new Map(searchIndex.map(hit=>{
 const [label,title,url,body]=hit
 const anchor=url.split('/')[2]||''
 const section=anchor.startsWith('g-')?anchor.slice(2):''
 const names=[searchText(label)]
 if(section)names.push((isNaN(+section[0])?'appendix ':'section ')+section.toLowerCase())
 if(anchor.startsWith('e-'))for(const number of byId[anchor.slice(2)].numbers)names.push('equation '+number.toLowerCase())
 if(anchor==='finite'&&label==='§4.3')names.push('su'+url.split('/')[3])
 return [hit,{names,title:searchText(label+' '+title),body:searchText(body)}]
}))
function search(){
 show(`<div class="dialoghead" id="dialogtitle">Search the companion ${close}</div>
 <label class="finder">${icon('search',21)}<input aria-label="Search" placeholder="Section, topic or equation number" autofocus type="search"></label><div class="hits"></div>`,'searchDialog')
 let input=$('.finder input')
 const update=()=>{
  const q=searchText(input.value)
  const rank=hit=>{
    const {names,title,body}=indexedText.get(hit)
    if(names.includes(q))return 10
    if(names.includes('equation '+q))return 8
    if(names.some(name=>name.endsWith(' '+q)))return 5
    return title.includes(q)?3:body.includes(q)?1:0
  }
  const category=/^(section|appendi(?:x|ces)|figure|table|equation|interactive(?: figures?)?)s?$/.test(q)
  let hits
  if(!q)hits=browseIndex
  else if(category){
    if(q.startsWith('interactive'))hits=searchIndex.filter(h=>h[3].startsWith('interactive figure '))
    else if(q.startsWith('section')||q.startsWith('appendi'))hits=browseIndex.filter(h=>h[0].toLowerCase().startsWith(q.slice(0,5)))
    else hits=searchIndex.filter(h=>h[0].toLowerCase().startsWith(q.replace(/s$/,'')+' '))
  }else hits=searchIndex.filter(rank).sort((a,b)=>rank(b)-rank(a)).slice(0,40)
  $('.hits').innerHTML=hits.map(([l,t,url])=>`<a ${url.startsWith('@')?'href="'+base(plates[+url.slice(1)][0])+'" data-plate="'+url.slice(1)+'"':'href="'+url+'"'}><small>${l}</small><span>${rich(t)}</span>${icon('right',16)}</a>`).join('')||'<p>No results. Try “spin” or “3.31”.</p>'
 }
 input.oninput=update;input.onkeydown=e=>{if(e.key==='Enter')$('.hits a')?.click()}
 update();input.focus()
}
$('#search').onclick=search
document.addEventListener('keydown',e=>{
 if((e.metaKey||e.ctrlKey)&&e.key.toLowerCase()==='k'){e.preventDefault();search()}
 if(popup.open&&popup.classList.contains('plateDialog')&&['ArrowLeft','ArrowRight'].includes(e.key))popup.querySelector('.step button:'+(e.key==='ArrowLeft'?'first':'last')+'-child').click()
})
document.addEventListener('click',e=>{
 const b=e.target.closest('[data-close],[data-equation],[data-plate],[data-find]')
 if(b){
  e.preventDefault()
  if('close' in b.dataset)popup.close()
  if(b.dataset.equation)inspect(byId[b.dataset.equation])
  if(b.dataset.plate)openPlate(+b.dataset.plate,b.closest('.viewer'))
  if('find' in b.dataset)search()
 }else if(e.target===popup){
  const r=popup.getBoundingClientRect()
  if(e.clientX<r.left||e.clientX>r.right||e.clientY<r.top||e.clientY>r.bottom)popup.close()
 }else if(e.target.closest('a')?.getAttribute('href')===location.hash)render()
})
history.scrollRestoration='manual'
const sessions=new Map()
let current='',pageKey=0,nextKey=0,epoch=0,recordedScroll=0
function preserve(){
 if(!pageKey)return
 const figures={}
 for(const host of main.querySelectorAll('[data-mount]'))figures[host.dataset.mount]=host.saveView?.()
 const labs={}
 for(const box of main.querySelectorAll('[data-lab]'))labs[box.id]={
   model:box.querySelector('[data-model][aria-pressed=true]')?.dataset.model,
   sector:box.querySelector('select')?.value,value:box.querySelector('input').value}
 sessions.set(pageKey,{
   figures,labs,scroll:recordedScroll,
   open:[...main.querySelectorAll('details')].map(d=>d.open),
   minimum:main.querySelector('[data-minimum][aria-pressed=true]')?.dataset.minimum
 })
}
function restore(saved){
 for(const host of main.querySelectorAll('[data-mount]')){
   const view=saved.figures[host.dataset.mount]
   if(view)host.loadView?.(view)
 }
 for(const box of main.querySelectorAll('[data-lab]')){
   const v=saved.labs[box.id]
   if(!v)continue
   if(v.model)box.querySelector('[data-model="'+v.model+'"]').click()
   if(v.sector)box.querySelector('select').value=v.sector
   box.querySelector('input').value=v.value
   box.oninput()
 }
 if(saved.minimum)main.querySelector('[data-minimum="'+saved.minimum+'"]')?.click()
 main.querySelectorAll('details').forEach((d,i)=>d.open=!!saved.open[i])
}
window.addEventListener('scroll',()=>{
 if(history.state?.companion===pageKey)recordedScroll=scrollY
},{passive:true})
let lastHash=''

function sizeMath(root){
 const rows=[...root.querySelectorAll('.typeset')].filter(n=>n.clientWidth>0)
 rows.forEach(n=>{n.style.fontSize='';n.classList.remove('compact','scrollable')})
 const long=rows.filter(n=>n.querySelector('.narrow-eq')&&n.scrollWidth>n.clientWidth*1.065)
 long.forEach(n=>n.classList.add('compact'))
 const sizes=rows.map(n=>[n,n.clientWidth/n.scrollWidth,parseFloat(getComputedStyle(n).fontSize)])
 for(const [n,r,f] of sizes) {
   if(r<1)n.style.fontSize=Math.max(13,f*r*.982)+'px'
 }
 rows.filter(n=>n.scrollWidth>n.clientWidth+1).forEach(n=>n.classList.add('scrollable'))
}
let pendingFit
function fit(){cancelAnimationFrame(pendingFit);pendingFit=requestAnimationFrame(()=>{
 sizeMath(main)
 if(popup.open)sizeMath(popup)
 const table=main.querySelector('.minima')
 if(table)showMinimum(table)
})}
window.addEventListener('resize',fit)
main.addEventListener('toggle',fit,true)
let applyingRoute=false
function render(){
 applyingRoute=true
 try{renderRoute()}finally{applyingRoute=false}
}
function renderRoute(){
 const version=++epoch
 const navigating=lastHash!==location.hash
 if(navigating)preserve()
 const saved=navigating?sessions.get(history.state?.companion):null
 if(!saved){
   pageKey=++nextKey
   history.replaceState({companion:pageKey},'')
 }else pageKey=history.state.companion
 lastHash=location.hash
 const [route,options]=location.hash.slice(1).split('?')
 const [page,id,target,rank]=route.split('/')
 if(page==='main'){location.replace('#home');return}
 if(popup.open)popup.close()
 const reading=(page==='section'&&chapters[id])||(page==='appendix'&&appendices[id])
 let token=page+'/'+id
 if(!reading||token!==current){
   while(cleanups.length){const fn=cleanups.pop();if(typeof fn==='function')fn()}
   if(withPaper&&page==='paper'&&pages[id])paperView(+id,target)
   else if(reading) reader(id)
   else home(page==='appendices')
   current=token
 }
 document.title=withPaper&&page==='paper'?'Page '+id+' · BFSS Bootstrap':reading?clean(groups[id][0])+' · BFSS Bootstrap':'Bootstrapping BFSS at finite and infinite N'
 setNav(page,id,target)
 if(saved){
   restore(saved)
   const resume=()=>{
     if(epoch!==version)return
     if(reading)sizeMath(main)
     scrollTo(0,saved.scroll)
     recordedScroll=saved.scroll
   }
   resume()
   document.fonts.ready.then(()=>requestAnimationFrame(()=>requestAnimationFrame(resume)))
   return
 }
 let anchor=reading&&target?document.getElementById(target):['appendices','contents'].includes(page)?$('#contents'):null
 if(target==='minima'&&Object.hasOwn(minima,rank))main.querySelector('[data-minimum="'+rank+'"]')?.click()
 if(target==='moments'&&['x4','x6','x8','O6','O8','O10'].includes(rank)){
   const list=$('.scans-obs')
   if(list)list.value=rank
   list?.dispatchEvent(new Event('change'))
 }
 if(target==='finite'&&['2','3','4'].includes(rank))document.querySelector('[data-rank="'+rank+'"]')?.click()
 if(options)anchor?.querySelector('[data-mount]')?.loadSelection?.(new URLSearchParams(options))
 for(let d=anchor?.closest('details');d;d=d.parentElement.closest('details'))d.open=true
 if(anchor?.id==='minima')showMinimum(anchor)
 if(!anchor){
   window.scrollTo(0,0)
   if(reading)document.fonts.ready.then(()=>{if(epoch===version)sizeMath(main)})
 }
 if(reading)sizeMath(main)
 if(anchor){
  anchor.scrollIntoView()
  if(anchor.classList.contains('eq'))anchor.animate([{background:'#d9f4ef'},{background:'transparent'}],1700)
  document.fonts.ready.then(()=>{if(epoch===version&&anchor.isConnected){sizeMath(main);if(anchor.id==='minima')showMinimum(anchor);anchor.scrollIntoView()}})
 }
 recordedScroll=scrollY
}
let activeLink
window.addEventListener('scroll',()=>{
 if(!$('.reader article'))return
 const active=$$('article .block,article>.related .extra,article>h3').filter(n=>n.getBoundingClientRect().top<=135).at(-1)
 const link=active&&$$('aside a').find(l=>l.hash.endsWith('/'+active.id))
 if(activeLink===link)return
 activeLink?.classList.remove('here')
 link?.classList.add('here')
 activeLink=link
},{passive:true})
$('.skip').onclick=e=>{e.preventDefault();main.focus({preventScroll:true});main.scrollIntoView()}
window.addEventListener('hashchange',render)
render()
