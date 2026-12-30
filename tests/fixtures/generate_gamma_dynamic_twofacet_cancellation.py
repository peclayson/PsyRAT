"""Independent offline oracle. No PsyRAT, NumPy, or Stan formulas are imported.
Binary64 inputs are frozen in the sibling inputs JSON. Decimal exponentiation
and enumeration of all 63 factor subsets independently recover the seven
support-union channels. Arithmetic is repeated at 90 and 120 digits.
"""
from pathlib import Path
from decimal import Decimal as D, localcontext
import json,struct,hashlib,datetime
P=Path(__file__).resolve().parent
INPUT=P/'gamma_dynamic_twofacet_cancellation_inputs.json'
SUPPORT=[1,2,4,3,5,6]
ORDER=[1,2,4,3,5,6,7]
def flatten(x):
 return x['alpha']+x['log_sigma']+x['scale_sd']+[r[e] for e in range(2) for r in x['mean_sd']]+x['rho']+x['own_log_sigma']+x['counts']+[x['nocc']]
def union_products(logcov):
 q=[v.exp()-1 for v in logcov];out={key:D(0) for key in ORDER}
 for subset in range(1,64):
  union=0;product=D(1)
  for j in range(6):
   if subset&(1<<j):union|=SUPPORT[j];product*=q[j]
  out[union]+=product
 return [out[key] for key in ORDER]
def oracle(case,precision):
 with localcontext() as ctx:
  ctx.prec=precision;x=case['inputs'];a=list(map(D.from_float,x['alpha']));s=[[D.from_float(v) for v in row] for row in x['mean_sd']];r=list(map(D.from_float,x['rho']));v=[[z*z for z in row] for row in s];c=[r[j]*s[j][0]*s[j][1] for j in range(6)];sums=[sum(row[e] for row in v) for e in range(2)];B=[(2*a[e]+sums[e]).exp() for e in range(2)];BC=(sum(a)+sum(sums)/2).exp()
  event=[[B[e]*z for z in union_products([row[e] for row in v])] for e in range(2)];cov=[BC*z for z in union_products(c)];raw=[event[0][j]+event[1][j]-2*cov[j] for j in range(7)]
  n1,n2=map(D.from_float,x['counts']);no=D.from_float(x['nocc'])
  def project(counts,occasions,Q):
   m1,m2=counts;out=[]
   for j,key in enumerate(ORDER):
    if key&4:z=event[0][j]/m1+event[1][j]/m2-2*cov[j]/max(m1,m2)
    else:z=raw[j]
    if key&2:z/=occasions
    out.append(z)
   total=list(out);total[6]+=(Q[0]/m1+Q[1]/m2)/occasions
   return out,total
  def metrics(parts,kind):
   p,o,t,po,pt,ot,e=parts
   if kind==1:u=p+po;rel=pt+e;absolute=rel+t+ot
   elif kind==2:u=p+pt;rel=po+e;absolute=rel+o+ot
   else:u=p;rel=pt+po+e;absolute=rel+t+o+ot
   assert min(u,rel,absolute)>=0 and u+rel>0 and u+absolute>0
   return {'G':u/(u+rel),'D':u/(u+absolute),'sem_gen':rel.sqrt(),'sem_dep':absolute.sqrt(),'universe':u,'relative_error':rel,'absolute_error':absolute}
  targets={}
  for target in ['population_marginal','typical_person','own_person']:
   ell=list(map(D.from_float,x['own_log_sigma'] if target=='own_person' else x['log_sigma']));hetero=list(map(D.from_float,x['scale_sd'])) if target=='population_marginal' else [D(0),D(0)];Q=[(2*ell[e]+2*hetero[e]**2).exp() for e in range(2)]
   projected_mean,projected=project((n1,n2),no,Q);withQ=list(raw);withQ[6]+=sum(Q);_,single=project((D(1),D(1)),D(1),Q)
   surface_counts=(D(int(n1+D('.5'))),D(int(n2+D('.5'))))
   _,surface_projected=project(surface_counts,no,Q)
   allocations=[];surface_allocations=[]
   for kind in [1,2,3]:
    m=metrics(projected,kind);icc=metrics(single,kind);m.update(ICCg=icc['G'],ICCd=icc['D']);allocations.append(m)
    surface=metrics(surface_projected,kind);surface.update(ICCg=icc['G'],ICCd=icc['D']);surface_allocations.append(surface)
   targets[target]={'Q':Q,'pooled_event':[event[e][6]+Q[e] for e in range(2)],'raw':withQ,'projected':projected,'projected_mean':projected_mean,'surface_sd':withQ[6].sqrt(),'allocations':allocations,'surface_allocations':surface_allocations,'surface_counts':list(surface_counts)}
  return {'event1':event[0],'event2':event[1],'covariance':cov,'mean':raw,'targets':targets}
def leaves(x):
 if isinstance(x,dict):
  for key in sorted(x):yield from leaves(x[key])
 elif isinstance(x,list):
  for v in x:yield from leaves(v)
 else:yield x
def serial(x):
 if isinstance(x,dict):return {k:serial(v) for k,v in x.items()}
 if isinstance(x,list):return [serial(v) for v in x]
 return str(x)
source=json.loads(INPUT.read_text());cases=[];maxdiff=D(0)
for case in source['cases']:
 assert [struct.pack('>d',v).hex() for v in flatten(case['inputs'])]==case['input_binary64_hex']
 a=oracle(case,90);b=oracle(case,120)
 with localcontext() as ctx:
  ctx.prec=130
  for x,y in zip(leaves(a),leaves(b)):
   error=abs(x-y)/(abs(y) if y else D(1));maxdiff=max(maxdiff,error)
 assert maxdiff<D('1e-60')
 c=dict(case);c['input_exact_decimal']=[str(D.from_float(v)) for v in flatten(case['inputs'])];c['expected']=serial(b);cases.append(c)
report={'schema':1,'component_order':['P','O','T','PO','PT','OT','POT'],'tolerance':{'relative':1e-11,'ulp_multiple':32,'absolute_floor':2.2250738585072014e-308,'rule':'abs(got-want) <= relative*abs(want) + max(32*eps(abs(want)),realmin); no scaling by large event variance'},'oracle':{'precision_digits':[90,120],'max_relative_precision_difference':str(maxdiff),'inputs_sha256':hashlib.sha256(INPUT.read_bytes()).hexdigest(),'algorithm':'Independent63-subset support-union enumeration and exact nested overlap, applied to exact Decimal.from_float values. No production helper calls. All expected numbers retain120-digit Decimal values.'},'cases':cases}
(P/'gamma_dynamic_twofacet_cancellation.json').write_text(json.dumps(report,indent=2)+'\n')
print('Generated',len(cases),'cases; max90/120relative difference',maxdiff)
