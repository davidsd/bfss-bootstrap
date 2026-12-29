window.cover = function(root) {
  const levels = [5,6,7,8,9,10,11,12,13]
  const motion = window.matchMedia('(prefers-reduced-motion: reduce)')
  const math = window.mathHTML
  // Levels 8 and 10 match 7 and 9. There is no separate planar scan at 12.
  const planarLevel = l => ({8:7,10:9,12:11}[l] || l)
  const project = ([x,k]) => {
    const p2 = 2*k
    return [240*(x-.16)/.38,208*(1.42-p2)/1.20]
  }
  const bounds = new Map(levels.map(l=>[l,window.coverBounds(false,l).map(project)]))
  const full = {x:120,y:104,z:1}
  function target(l){
    if(l<9)return full
    const points=bounds.get(l)
    const midpoint=i=>{
      const values=points.map(p=>p[i])
      return (Math.max(...values)+Math.min(...values))/2
    }
    return {x:midpoint(0),y:midpoint(1),z:({9:3.5,10:120,11:150,12:4000,13:5200})[l]}
  }
  function outline(points,c){
    return 'M'+points.map(([x,y])=>
      (120+(x-c.x)*c.z).toFixed(3)+','+(104+(y-c.y)*c.z).toFixed(3)
    ).join('L')
  }
  const panel = planar => {
    const name = planar ? 'planar' : 'finite'
    // The camera moves, but each contour stays at its measured coordinates.
    const paths = levels.filter(l=>!planar || planarLevel(l)===l).map(l=>{
      const d=planar?outline(window.coverBounds(true,l).map(project),full):''
      return `<g class="scan-stage" data-step="${l}"><path d="${d?d+'Z':''}" class="wash"/><path d="${d}" class="rim" vector-effect="non-scaling-stroke"/></g>`
    }).join('')
    return `<div class="scan-pane" data-rank="${name}">
      <a class="scan-rank" href="#section/${planar?'3/planar':'4/finite/2'}">${math(planar?'N=\\infty':'N=2')}</a>
      <span class="scan-scale"></span>
      <div class="scan-plane">
        <span class="scan-k">${math('\\langle \\operatorname{tr} P^2\\rangle')}</span>
        <span class="scan-x">${math('\\langle \\operatorname{tr} X^2\\rangle')}</span>
        <svg viewBox="0 0 240 208" preserveAspectRatio="none" aria-hidden="true">
          <defs><clipPath id="cut-${name}"><rect width="240" height="208"/></clipPath></defs>
          <g clip-path="url(#cut-${name})"><g class="scan-view">${paths}</g></g>
          <path class="axes" d="M0,0V208H240M-3,5L0,0L3,5M235,205L240,208L235,211"/>
        </svg>
      </div>
    </div>`
  }
  root.innerHTML=`<div class="scan-pair">${panel(false)}${panel(true)}</div>
    <figcaption class="scan-controls">
     <button class="scan-motion" type="button"></button>
     <span>Level</span>
     <div class="scan-steps" role="group" aria-label="Bootstrap level">
       ${levels.map(n=>`<button type="button" aria-label="Level ${n}" data-l="${n}">${n}</button>`).join('')}
     </div>
    </figcaption>
    <span class="scan-description"></span>`
  const toggle=root.querySelector('.scan-motion')
  const links=root.querySelectorAll('.scan-rank')
  const [zoomLabel,held]=root.querySelectorAll('.scan-scale')
  const choices=root.querySelectorAll('[data-l]')
  const status=root.querySelector('.scan-description')
  const [left,right]=[...root.querySelectorAll('.scan-view')].map(g=>[...g.children])
  let level=motion.matches?13:5, playing=!motion.matches, visible=true, timer,frame,camera=full
  function draw(c){
    camera=c
    for(const g of left){
      const n=+g.dataset.step
      if(g.dataset.state==='off')continue
      const d=outline(bounds.get(n),c)
      g.children[0].setAttribute('d',d+'Z')
      g.children[1].setAttribute('d',n>=9?d+'Z':d)
    }
    zoomLabel.textContent=c.z<=1.01?'':(c.z<10?Number(c.z.toFixed(1)):Math.round(c.z)).toLocaleString('en-US')+'×'
  }
  function zoom(end,delay,duration){
    cancelAnimationFrame(frame)
    const start=camera
    if(motion.matches || duration===0 || end.z===start.z){draw(end);return}
    draw(start)
    const begin=performance.now()+delay
    function step(t){
      const u=Math.max(0,Math.min(1,(t-begin)/duration))
      if(u===1){draw(end);return}
      const ease=u*u*(3-2*u)
      const z=start.z*Math.pow(end.z/start.z,ease)
      // Interpolate in viewport width so the island stays in frame during the zoom.
      const a=(1-start.z/z)/(1-start.z/end.z)
      draw({x:start.x+(end.x-start.x)*a,y:start.y+(end.y-start.y)*a,z})
      frame=requestAnimationFrame(step)
    }
    frame=requestAnimationFrame(step)
  }
  function schedule(){
    clearTimeout(timer)
    if(playing && visible && !document.hidden)timer=setTimeout(()=>{
      level++
      if(level===13)playing=false
      render(true)
    },({8:1550,9:2600,10:2600,11:1500,12:2600})[level]||1350)
  }
  function render(auto=false){
    for(const g of left){
      const n=+g.dataset.step
      // Keep the preceding island in view during each zoom.
      const oldest=level>=12?11:level>=10?9:5
      g.dataset.state=n===level?'active':n<level && n>=oldest?'previous':'off'
    }
    const p=planarLevel(level)
    for(const g of right){
      const n=+g.dataset.step
      g.dataset.state=n===p?'active':n<p?'previous':'off'
    }
    held.textContent=level===12?'Level 11':''
    held.title=level===12?'No level 12 planar scan is available.':''
    for(const b of choices)b.setAttribute('aria-pressed', +b.dataset.l===level)
    links[0].href='#section/4/finite/2?levels='+level+'&view='+(level>=9?'detail':'full')
    links[1].href='#section/3/planar?levels='+p+'&view=full'
    links[0].title='Explore the SU(2) bounds'
    links[1].title='Explore the planar bounds'+(level===12?' at level 11':level!==p?' (identical at levels '+p+' and '+level+')':'')
    toggle.innerHTML=icon(playing?'pause':'play',16)
    toggle.title=(playing?'Pause':level===13?'Replay':'Play')+' bootstrap levels'
    toggle.setAttribute('aria-label',toggle.title)
    const dest=target(level)
    status.textContent='At level '+level+', '+(level>=9?'the SU(2) island is magnified '+dest.z+' times. The planar region stays open.':'both regions are open in the displayed range.')+(level===12?' The planar plot shows level 11.':'')+' Earlier contours are shown in gray.'
    zoom(dest,auto && level===9?620:0,auto?(level===10||level===12?1680:950):level<9?0:780)
    schedule()
  }
  for(const b of choices)b.onclick=()=>{level=+b.dataset.l;playing=false;render()}
  toggle.onclick=()=>{if(level===13)level=5; playing=!playing;render()}
  const observe=new IntersectionObserver(([entry])=>{visible=entry.isIntersecting;schedule()})
  const reduce=()=>{if(motion.matches){level=13;playing=false;render()}}
  observe.observe(root)
  motion.addEventListener('change',reduce)
  document.addEventListener('visibilitychange',schedule)
  render()
  return ()=>{clearTimeout(timer);cancelAnimationFrame(frame);observe.disconnect();document.removeEventListener('visibilitychange',schedule);motion.removeEventListener('change',reduce)}
}
