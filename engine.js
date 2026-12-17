// Symmetric vergence matrix [xx,xy,yy]; distances in mm; reduced distance in metres/index.
const add=(a,b)=>a.map((x,i)=>x+b[i]), sub=(a,b)=>a.map((x,i)=>x-b[i]);
const iso=x=>[x,0,x];
const mat=(p,q,a)=>{let r=a*Math.PI/180,c=Math.cos(r),s=Math.sin(r);return [p*c*c+q*s*s,(p-q)*c*s,p*s*s+q*c*c]};
function prop(v,d,n){let k=d/1000/n,[a,b,c]=v,det=(1-k*a)*(1-k*c)-k*k*b*b;if(Math.abs(det)<1e-10)throw Error('Optical singularity');return [(a*(1-k*c)+k*b*b)/det,b/det,(c*(1-k*a)+k*b*b)/det]}
function rx(v){let m=(v[0]+v[2])/2,r=Math.hypot((v[0]-v[2])/2,v[1]);return {s:m+r,c:-2*r,a:r<1e-9?null:((Math.atan2(2*v[1],v[0]-v[2])*90/Math.PI+180)%180),se:m}}
const norm=v=>Math.sqrt((v[0]**2+2*v[1]**2+v[2]**2)/2);
function solve(o,data=DATA){
 const aq=1.336,co=1.376,il=1.43,full=o.mode==='full',pachy=o.pachy??o.cct??0.55,ct=full?pachy:0;
 const acdEpi=o.acd+(o.acdref==='endo'?pachy:0),pseudo=o.status==='pseudo';
 const PSEUDO_OFFSET=1.40; // exploratory, not calibrated
 const posteriorDepth=acdEpi-(pseudo?PSEUDO_OFFSET:o.vault);
 if(!Number.isFinite(posteriorDepth)||posteriorDepth>=acdEpi||posteriorDepth<=pachy)throw Error('Invalid add-on posterior depth or clearance.');
 const f=full?add(mat(376/o.r1,0,o.a1),mat(376/o.r2,0,o.a2)):add(mat(o.k1,0,o.k1a),mat(o.k2,0,o.k2a));
 const b=full?add(mat(-40/o.p1,0,o.pa1),mat(-40/o.p2,0,o.pa2)):iso(0);
 // Positive SIA = flatten incision, steepen perpendicular equally; zero SE.
 const fp=add(f,mat(-o.sia/2,o.sia/2,o.inc));
 const pre=add(prop(add(prop(mat(o.s,o.s+o.c,o.axis),o.vd,1),f),ct,co),b);
 const target=mat(o.target,o.target,0);
 let best=[null,null],all=[];
 for(const [s,c,r1,ra,rb,sag,t] of data){
  const depth=posteriorDepth-t;if(depth<=pachy)continue;
  const gap=depth-ct, end=add(prop(pre,gap+t,aq),iso(0)), F1=iso(94/r1),fa=-94/ra,fb=-94/rb;
  const predict=(a,cross=fb)=>{let v=sub(end,mat(fa,cross,a));v=prop(v,-t,il);v=sub(v,F1);v=prop(v,-gap,aq);v=sub(v,b);v=prop(v,-ct,co);v=sub(v,fp);return prop(v,-o.vd,1)};
  let win=null;
  for(let a=0;a<(c===0?1:180);a++){let v=predict(a),score=norm(sub(v,target));if(!Number.isFinite(score))continue;if(!win||score<win.score)win={s,c,a:c===0?null:a,score,rx:rx(v),effect:rx(sub(predict(a,fa),v)),r1,ra,rb,t,sag,depth,actualS:94/r1+fa-t/1000/il*(94/r1)*fa,actualC:(fb-fa)*(1-t/1000/il*94/r1)};}
  if(win){all.push(win);let k=c===0?0:1;if(!best[k]||win.score<best[k].score)best[k]=win;}
 }
 return {best,all:all.sort((a,b)=>a.score-b.score)};
}
if(typeof module!=='undefined')module.exports={solve,prop,mat,rx};
