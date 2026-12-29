
(() => {
  'use strict';
  const chord=1792/1287;
  const slope=p=>(2/3)*Math.sqrt(p)*(2*(1-p)+chord*p);
  const cap=8/9, tip=Math.cbrt(9)/8, gs=.393879;
  const round=(n,d=2)=>Number(n.toFixed(d)).toString();
  const ring=(r,t,c)=>`<svg class="sh-ring" viewBox="-54 -54 108 108" aria-hidden="true">
    <circle class="sh-outer" r="${r}" stroke-width="${t}" fill="none"/><circle class="sh-inner" r="${c}"/></svg>`;
  window.mountShell=(host,scan,outerBounds)=>{
    const rows=scan.filter(([x])=>x<=cap);
    const math=window.mathHTML, q=s=>host.querySelector(s);
    const x2=math('x_2'), K=math('\\langle K\\rangle'), P=math('p');
    const cases=[
      ['Uniform shell','p=1',ring(39,9,0),100],
      ['Core and shell','0<p<1',ring(43,4.5,12),25],
      ['Dilute shell','p\\to0',ring(47,1.5,16),1]
    ];
    let large=false, choice=1, fraction=.25, sample=rows.length-5;
    host.innerHTML=`<div class="sh">
      <div class="sh-top"><div class="sh-tabs" role="group" aria-label="Figure 7 view">
        <button type="button" data-view="scan">Bootstrap data</button>
        <button type="button" data-view="limit">Large ${x2}</button>
      </div><span class="sh-infty">${math('N=\\infty')}</span></div>
      <div class="sh-legend sh-data">
        <span><i class="sh-five"></i>Level 5</span><span><i class="sh-thirteen"></i>Level 13</span>
        <span><i class="sh-dashed"></i>Uniform shell limit</span>
        <span><i class="sh-dotted"></i>Ground state bound</span>
      </div>
      <div class="sh-body">
        <div class="sh-chart">
          <svg role="img" class="sh-graph"></svg><span class="sh-x"></span><span class="sh-y"></span>
        </div>
        <div class="sh-options sh-data" role="group" aria-label="D0-brane configuration">
          ${cases.map(([name,label,pic],i)=>`<button type="button" data-case="${i}">${pic}<span>${name}<small>${math(label)}</small></span></button>`).join('')}
        </div>
        <div class="sh-picture sh-limit" hidden>
          ${ring(40,6,10)}
          <div class="sh-fractions"><span>Shell <b></b></span><span>Core <b></b></span></div>
        </div>
      </div>
      <div class="sh-control">
        <label class="sh-caption" for="shell-control"></label>
        <input id="shell-control" type="range">
        <div class="sh-limit sh-presets" role="group" aria-label="Example shell fractions" hidden>
          ${[1,25,100].map(n=>`<button type="button" data-fraction="${n}">${n}%</button>`).join('')}
        </div>
      </div>
      <div class="sh-results" aria-live="polite" aria-atomic="true"></div>
      <p class="sh-story"></p>
      <div class="sh-note sh-data">Ring thickness represents the fraction ${P} of D0-branes on the shell. The arrows are schematic. The curves join bracket midpoints. The readout rounds the outer endpoints outward. The scan does not determine ${P}.</div>
      <button class="small-link sh-next sh-data" type="button"><span>Vary the shell fraction at large ${x2}</span> <span aria-hidden="true">→</span></button>
      <details class="sh-limit sh-why" hidden>
        <summary>Where does the curve come from? <span aria-hidden="true">+</span></summary>
        <p>Pick two D0-branes independently. With probability ${math('2p(1-p)')} one lies in the core and one on the shell. Their separation is approximately ${math('R')}. With probability ${math('p^2')} both lie on the shell and their mean separation is ${math('1792R/1287')}. At large ${x2} the core size is negligible compared with ${math('R')}.</p>
        <div class="sh-equation">${math('b(p)=\\frac{2}{3}\\sqrt{p}\\left[2(1-p)+\\frac{1792}{1287}p\\right]',true)}</div>
        <p>Using ${math('x_2\\simeq pR^2/9')} and ${math('x_4\\simeq pR^4/81')} gives the other two ratios. See <a href="#appendix/J/e-J.18">Appendix J, Eq. (J.18)</a>.</p>
      </details>
    </div>`;
    const wrap=q('.sh'), graph=q('.sh-graph'), range=q('input'), results=q('.sh-results');
    const setPressed=(el,on)=>el.setAttribute('aria-pressed',String(on));
    let x, y, w=0, h, left, right, top, bottom, narrow, frame, drag;
    function draw(){
      w=graph.clientWidth;
      if(!w)return;
      narrow=wrap.clientWidth<630;
      h=Math.round(Math.min(385,Math.max(260,w*.655)));
      left=48;right=w-(large?18:narrow?10:30);top=14;bottom=h-46;
      const xlo=large?0:.24, xhi=large?1:cap, ylo=large?0:.12, yhi=large?1.04:.96;
      x=v=>left+(v-xlo)/(xhi-xlo)*(right-left);
      y=v=>bottom-(v-ylo)/(yhi-ylo)*(bottom-top);
      graph.setAttribute('viewBox',`0 0 ${w} ${h}`);
      graph.style.height=h+'px';
      const line=(a,b,c,d)=>`<path d="M${a} ${b}L${c} ${d}"/>`;
      const label=(a,b,t,anchor)=>`<text x="${a}" y="${b}" text-anchor="${anchor}">${t}</text>`;
      const coords=pts=>pts.map(([a,b])=>x(a).toFixed(3)+','+y(b).toFixed(3)).join(' ');
      const curve=(a,b,f)=>Array.from({length:161},(_,i)=>{const v=a+(b-a)*i/160;return [v,f(v)]});
      const region=(pts,name)=>{
        const path=coords([...pts.map(([v,a])=>[v,a]).reverse(),...pts.map(([v,,b])=>[v,b])]);
        return `<polyline class="sh-band-${name}" points="${path}" stroke-linejoin="round"/>`;
      };
      const xticks=large?[0,.2,.4,.6,.8,1]:(w<385?[.3,.5,.7,.8]:[.3,.4,.5,.6,.7,.8]);
      const yticks=large?[0,.2,.4,.6,.8,1]:[.2,.3,.4,.5,.6,.7,.8,.9];
      let svg='<g class="sh-grid">'+xticks.map(v=>line(x(v),top,x(v),bottom)).join('')+
        yticks.map(v=>line(left,y(v),right,y(v))).join('')+'</g>';
      svg+='<g class="sh-axes">'+line(left,top,left,bottom)+line(left,bottom,right,bottom)+'</g>'+
        xticks.map(v=>label(x(v),bottom+18,large?(v*100)+'%':v.toFixed(1),'middle')).join('')+
        yticks.map(v=>label(left-8,y(v)+4,v.toFixed(1),'end')).join('');
      if(!large){
        const lvl5=curve(tip,cap,v=>1/(8*v)).map(([v,a])=>[v,a,Math.sqrt(8*v/9)]);
        svg+=region(lvl5,5)+region(rows,13)+
          `<polyline class="sh-prediction" points="${coords(curve(rows[0][0],cap,v=>slope(1)*Math.sqrt(v)))}"/>`+
          `<g class="sh-bound">${line(left,y(gs),right,y(gs))}</g>`+
          label(right-5,y(gs)+16,'0.39388','end').replace('<text','<text class="sh-bound-label"');
        const [a,lo,hi]=rows[rows.length-2], tx=x(a);
        const targets=[slope(1)*Math.sqrt(a),(lo+hi)/2,lo];
        svg+=targets.map((v,i)=>{
          const ty=y(v),sy=narrow?ty:top+(bottom-top)*(i+.5)/3;
          const sx=w-2, ax=tx+7, ay=ty+(i===0?-10:i===2?9:0);
          const d=`M${sx} ${sy} Q${(sx+tx)/2} ${ay} ${ax} ${ty}`;
          return `<g data-arrow="${i}">${narrow?'':`<path d="${d}" class="sh-arrow-outline"/><path d="${d}" class="sh-arrow-line" marker-end="url(#sh-head)"/>`}
            <circle cx="${tx}" cy="${ty}" r="4.4"/></g>`;
        }).join('');
      }else{
        const path=coords(Array.from({length:201},(_,i)=>[(i/200)**2,slope((i/200)**2)]));
        svg+=`<polyline class="sh-curve" points="${path}"/><circle cx="${x(0)}" cy="${y(0)}" r="3.2" class="sh-origin"/>`;
      }
      graph.innerHTML=`<defs><marker id="sh-head" markerWidth="6" markerHeight="6" refX="5.2" refY="3" orient="auto"><path fill="#1b4045" d="M0 0L6 3L0 6L1.5 3Z"/></marker></defs>${svg}<g class="sh-mark"></g>`;
      q('.sh-x').style.left=(left+right)/2+'px';
      q('.sh-y').style.top=(top+bottom)/2+'px';
      update();
    }
    function update(){
      if(!w)return;
      const marker=q('.sh-mark'), story=q('.sh-story');
      const dot=(a,b,r)=>`<circle cx="${x(a)}" cy="${y(b)}" r="${r}"/>`;
      const track=(a,b,c)=>`<path d="M${x(a)} ${y(b)}V${y(c)}"/>`;
      const value=(k,v)=>`<span>${k} <b>${v}</b></span>`;
      if(!large){
        const [v,lo,hi]=rows[sample], pred=slope(1)*Math.sqrt(v);
        range.value=sample;
        range.setAttribute('aria-valuetext',v.toFixed(5));
        q('.sh-current').textContent=v.toFixed(5);
        const [lower,upper]=outerBounds[sample]
        graph.setAttribute('aria-label','Level 5 and level 13 allowed regions. At x squared '+v.toFixed(5)+' the outer limits from the level 13 scan are '+lower+' to '+upper+'.');
        marker.innerHTML=track(v,.12,lo)+`<path class="sh-segment" d="M${x(v)} ${y(lo)}V${y(hi)}"/>`+
          dot(v,lo,3.7)+dot(v,hi,3.7);
        for(const b of host.querySelectorAll('[data-case]'))setPressed(b,Number(b.dataset.case)===choice);
        for(const b of graph.querySelectorAll('[data-arrow]'))b.classList.toggle('sh-chosen',Number(b.dataset.arrow)===choice);
        results.innerHTML=value('Level 13 outer bounds',math(`${lower}\\leq \\langle K\\rangle\\leq ${upper}`))+
          value('Uniform shell',math(`\\langle K\\rangle\\sim ${pred.toFixed(5)}`));
        story.innerHTML=[
          `<strong>Uniform shell.</strong> All D0-branes lie on a sphere. The dashed curve is the large-${x2} prediction. It lies slightly above the level 13 upper edge in this window.`,
          `<strong>Core and shell.</strong> Moving some D0-branes into a bound core lets the others move farther out at fixed ${x2}. This reduces their mean pairwise distance and hence the leading contribution to ${K}.`,
          `<strong>Dilute shell.</strong> A small fraction of distant D0-branes can dominate ${x2} while adding very little kinetic energy. The dotted line bounds the BFSS ground state. It does not locate the lower edge.`
        ][choice];
      }else{
        const p=fraction, b=slope(p), percent=round(100*p,1)+'%';
        choice=p===1?0:p<=.05?2:1;
        range.value=Math.round(1000*p);
        range.setAttribute('aria-valuetext',percent+' on the shell');
        q('.sh-current').textContent=percent;
        graph.setAttribute('aria-label','Asymptotic ratio versus shell fraction. At '+percent+' on the shell the ratio is '+b.toFixed(5)+'.');
        marker.innerHTML=track(p,0,b)+`<path d="M${left} ${y(b)}H${x(p)}"/>`+dot(p,b,6);
        const ring=q('.sh-picture .sh-outer');
        ring.setAttribute('r',48-11*Math.sqrt(p));
        ring.setAttribute('stroke-width',.75+9*Math.sqrt(p));
        q('.sh-picture .sh-inner').setAttribute('r',16*Math.sqrt(1-p));
        q('.sh-fractions span:first-child b').textContent=percent;
        q('.sh-fractions span:last-child b').textContent=round(100*(1-p),1)+'%';
        for(const btn of host.querySelectorAll('[data-fraction]'))setPressed(btn,Number(btn.dataset.fraction)===Math.round(p*1000)/10);
        results.innerHTML=value(math('\\langle K\\rangle/\\sqrt{x_2}\\to b(p)='),b.toFixed(5))+
          value(math('R/(3\\sqrt{x_2})'),round(1/Math.sqrt(p),4))+
          value(math('x_4/x_2^2'),round(1/p,4));
        story.innerHTML=p===1?
          `<strong>Uniform shell.</strong> The mean chord length gives the largest slope, ${math('b(1)=3584/3861')}. The core has disappeared.`:
          p<=.05?
          `<strong>Dilute shell.</strong> At small ${P}, ${math('b(p)\\simeq\\tfrac43\\sqrt p')}. A fixed fraction still gives growth as ${math('\\sqrt{x_2}')}. To approach the core energy in this picture we need ${math('p\\,x_2\\to0')}.`:
          `<strong>Core and shell.</strong> As ${P} decreases, the shell moves outward at fixed ${x2}. Its contribution to ${K} falls while the fourth moment rises.`;
      }
    }
    function switchView(toLimit){
      large=toLimit;
      wrap.classList.toggle('sh-asymptotic',large);
      host.querySelectorAll('.sh-data').forEach(el=>el.hidden=large);
      host.querySelectorAll('.sh-limit').forEach(el=>el.hidden=!large);
      setPressed(q('[data-view="scan"]'),!large);setPressed(q('[data-view="limit"]'),large);
      range.min=large?1:0;
      range.max=large?1000:rows.length-1;
      range.setAttribute('aria-label',large?'Shell fraction':'Level 13 sample');
      range.step=1;
      q('.sh-caption').innerHTML=(large?'Shell fraction '+P:'Sample '+x2)+' <b class="sh-current"></b>';
      q('.sh-x').innerHTML=large?'Shell fraction '+P:x2;
      q('.sh-y').innerHTML=large?math('\\langle K\\rangle/\\sqrt{x_2}'):K;
      draw();
    }
    q('[data-view="scan"]').onclick=()=>switchView(false);
    q('[data-view="limit"]').onclick=()=>switchView(true);
    q('.sh-next').onclick=()=>{switchView(true);q('[data-view="limit"]').focus({preventScroll:true})};
    function choose(i){
      choice=i;
      fraction=cases[choice][3]/100;
      update();
    }
    for(const b of host.querySelectorAll('[data-case]'))b.onclick=()=>choose(Number(b.dataset.case));
    for(const b of host.querySelectorAll('[data-fraction]'))b.onclick=()=>{
      fraction=Number(b.dataset.fraction)/100;
      update();
    };
    range.oninput=()=>{
      if(large)fraction=+range.value/1000;
      else sample=+range.value;
      update();
    };
    function probe(e){
      const box=graph.getBoundingClientRect();
      const t=Math.max(0,Math.min(1,((e.clientX-box.left)*w/box.width-left)/(right-left)));
      if(large) fraction=Math.max(.001,Math.round(t*1000)/1000);
      else{
        const v=.24+t*(cap-.24);
        sample=rows.reduce((idx,r,i)=>Math.abs(r[0]-v)<Math.abs(rows[idx][0]-v)?i:idx,0);
      }
      update();
    }
    graph.onpointerdown=e=>{
      if(e.button!==0)return;
      const arrow=e.target.closest('[data-arrow]');
      if(arrow){choose(Number(arrow.dataset.arrow));return}
      drag=e.pointerId;
      graph.setPointerCapture(drag);
      probe(e);
    };
    graph.onpointermove=e=>{if(e.pointerId===drag)probe(e)};
    graph.onlostpointercapture=()=>{drag=null};
    switchView(false);
    host.saveView=()=>({large,choice,fraction,sample})
    host.loadView=v=>{choice=v.choice;fraction=v.fraction;sample=v.sample;switchView(v.large)}
    const observer=new ResizeObserver(()=>{
      if(w===graph.clientWidth)return;
      cancelAnimationFrame(frame);frame=requestAnimationFrame(draw);
    });
    observer.observe(graph);
    return ()=>{observer.disconnect();cancelAnimationFrame(frame);wrap.remove()};
  };
})();
