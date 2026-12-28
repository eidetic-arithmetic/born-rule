/* Finite diagnostic. Exact signed sums and finite floating-point information checks. */
const M=10000n, W=new Map([[1,[20]],...[2,4,8,16,32].map(i=>[i,[250]]),[3,[80,10]],[5,[-50,5]],[10,[60,5]],[20,[-40,4]]]);
const pow=[1n,10000n];
for(let i=2;i<=6;i++)pow[i]=pow[i-1]*M;
const pop=x=>x.toString(2).replaceAll("0","").length;
const memo=new Map();
function z(f,d){
  const k=(f<<6)|d;
  if(memo.has(k))return memo.get(k);
  const req=f&~d;
  if(!req)return 1n;
  const first=req&-req;
  let acc=0n;
  for(const [p,ww] of W)
    if((p&first)&&!(p&d)){
      const n=pop(f&p);
      // numerator at common denominator M^(number of remaining flags)
      acc+=BigInt(ww[n-1])*z(f,d|p)*pow[n-1];
    }
  memo.set(k,acc);
  return acc;
}
let ct=[0,0,0],checks=0,del=0,clear=0;
for(let f=0;f<64;f++)for(let d=0;d<64;d++){
  let v=z(f,d);
  ct[v<0n?0:v===0n?1:2]++;
  if((v<0n)!==((d&7)===2&&(f&5)===1))throw Error("negative sign rule");
  if(d===0&&v<=0n)throw Error("unrestricted positivity");
  for(let i=0;i<6;i++){
    const bit=1<<i;
    if(!(d&bit))continue;
    if(f&bit){
      if(v!==z(f^bit,d))throw Error("clear");
      clear++;
    }else{
      const prev=d^bit;
      let loss=0n;
      for(const [p,ww] of W)
        if((p&bit)&&!(p&prev)&&(p&f)){
          const n=pop(p&f);
          loss+=BigInt(ww[n-1])*z(f,d|p)*pow[n-1];
        }
      if(z(f,prev)!==v+loss)throw Error("delete");
      del++;
    }
    checks++;
  }
}
if(ct.join(",")!=="128,0,3968"||checks!==12288||z(1,2)!==-30n)throw Error("signed count");
console.log({countsNegativeZeroPositive:ct,checks,del,clear,example:"-30/10000"});

const row=(r,s,x,y)=>(1+(x===y?1:-1)*r**s)/2;
const WT=(r,s)=>Math.log1p(r**s);
function kl(p,q){return p.reduce((v,x,i)=>v+(x?x*Math.log(x/q[i]):0),0)}
function pairData(r,L,s){
  const p=[],z=1+r**L;
  for(let x=0;x<2;x++)for(let y=0;y<2;y++)p.push(row(r,s,x,y)*row(r,L-s,x,y)/z);
  return kl(p,[.25,.25,.25,.25]);
}
function tripleData(r,L,s){
  const a=[],b=[],m=[0,0],n=[0,0,0,0],z=1+r**L;
  for(let x=0;x<2;x++)for(let y=0;y<2;y++)for(let v=0;v<2;v++){
    const h=row(r,s,x,v)*row(r,s,x,y)*row(r,L-2*s,v,y)/z;
    a.push(h);m[x]+=h;n[2*y+v]+=h;
  }
  for(let x=0;x<2;x++)for(let y=0;y<2;y++)for(let v=0;v<2;v++)
    b.push(m[x]*n[2*y+v]);
  return kl(a,b);
}
let pairs=0,triples=0,duals=0,least=Infinity,least3=Infinity,err=0;
for(let ir=1;ir<100;ir++){
  const r=ir/100;
  for(let L=6;L<=42;L+=2)for(let s=1;2*s<L;s++){
    let margin=WT(r,2*s)+2*(WT(r,L-s)-WT(r,L))-pairData(r,L,s);
    let margin3=2*WT(r,2*s)+2*(WT(r,L-2*s)-WT(r,L))-tripleData(r,L,s);
    if(margin< -1e-12||margin3< -1e-12)throw Error("trace");
    least=Math.min(least,margin);least3=Math.min(least3,margin3);pairs++;triples++;
  }
  for(let n=1;n<=20;n++){
    const K=[row(r,n,0,0),row(r,n,0,1),row(r,n,1,0),row(r,n,1,1)];
    const Z=K.reduce((v,x)=>v+x*x,0),p=K.map(x=>x/2),tor=K.map(x=>x*x/Z);
    err=Math.max(err,Math.abs(kl(p,[.25,.25,.25,.25])+kl(p,tor)-Math.log(Z)));
    duals++;
  }
}
if(err>1e-12)throw Error("duality");
console.log({pairs,triples,duals,least,least3,err,exampleRatio:tripleData(.7208,60,1)/WT(.7208,2)});
