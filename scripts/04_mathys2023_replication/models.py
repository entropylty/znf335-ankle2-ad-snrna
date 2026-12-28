from gate import *
from scipy.stats import t,chi2,rankdata
from numpy.linalg import solve,inv,matrix_rank
from scipy.linalg import block_diag
L=np.log(2)
seed=20261215
def save(x,name):pd.DataFrame(x).to_csv('mathys2023_'+name+'.csv',index=False)
def holm(x):
 a=np.asarray(x);j=a.argsort()
 return np.minimum(1,np.maximum.accumulate(a[j]*np.arange(len(a),0,-1)))[j.argsort()]
def Xmat(idx,key='',group=False,depth=False):
 a=m.loc[idx]
 cols=[np.ones(len(idx))]
 if not group:cols.append(a.AD)
 cols.extend([pd.get_dummies(a.age_death,drop_first=True),a.msex])
 if key!='S1':cols.append(a.pmi)
 if key=='S3':cols.append(a[cats[1:]])
 if key=='S5':cols.append(pd.get_dummies(a.batches,drop_first=True))
 if depth:cols.append(np.log(a[lib]))
 return np.column_stack(cols).astype(float)
def stats(est,se,df):
 r=t.ppf(.975,df)*se
 return dict(beta=est,SE=se,df=df,lo=est-r,hi=est+r,P=2*t.sf(abs(est/se),df))
def fit(x,y,l=None):
 assert matrix_rank(x)==x.shape[1]
 if l is not None:
  b0=np.zeros(x.shape[1]);b0[0]=np.log(y.sum()/l.sum())
  for _ in range(100):
   mu=l*np.exp(x@b0)
   step=solve((x.T*mu)@x,x.T@(y-mu))
   b0+=step
   if abs(step).max()<1e-12:break
  else:raise ValueError('no convergence')
  mu=l*np.exp(x@b0);w=mu;scale=L
 else:
  b0=np.linalg.lstsq(x,y,rcond=None)[0];mu=x@b0;w=1;scale=1
 v=x@inv((x.T*w)@x)
 hat=(v*x).sum(1)*w
 assert hat.max()<1
 infl=v*(y-mu)[:,None]
 se=np.linalg.norm(infl[:,1]/(1-hat))/scale
 return dict(**stats(b0[1]/scale,se,len(y)-len(b0)),max_hat=hat.max()),b0,infl
def de(a,k,rows,blocks=None):
 a=a.loc[(a[nc]>=20)&m.loc[a.index,'S1' if k=='S1' else 'A' if k not in ['S4','S5'] else k]]
 ix=a.index;x=Xmat(ix,k);l=a[lib].values
 for g in genes:
  y=a[g+'_UMI'].values
  r,coef,inf=fit(x,np.log2(1+y*1e6/l)) if k=='S2' else fit(x,y,l)
  rows.append(dict(model=k,gene=g,n=len(ix),AD=int(x[:,1].sum()),nonAD=int(len(ix)-x[:,1].sum()),nuclei=a[nc].sum(),**r))
  if blocks is not None:
   blocks[g].append((coef,pd.DataFrame(inf,index=ix)))
def ac():
 rows=[];cr=[];lr=[];hr=[];sr=[];details=[]
 blocks={g:[] for g in genes}
 for k in 'A S1 S2 S3 S4 S5'.split():de(d,k,rows)
 a=pd.DataFrame(rows);a['Holm2']=a.groupby('model').P.transform(holm);save(a,'primary_de')
 for c in cats:
  de(sub[c],c,cr,blocks)
  de(d[fields]-sub[c],'omit_'+c,lr)
 for r,nm in [(cr,'subclass_de'),(lr,'subclass_loso')]:
  z=pd.DataFrame(r);z['Holm10']=holm(z.P);z['Holm5']=z.groupby('gene').P.transform(holm);save(z,nm)
 weights=[sub[c][nc].sum()/d[nc].sum() for c in cats]
 for g in genes:
  co,ifs=zip(*blocks[g]);q=len(co[0]);N=sum(map(len,ifs))
  F=pd.concat(ifs,axis=1).fillna(0).values;G=len(F)
  cov=F.T@F*(G/(G-1)*(N-1)/(N-5*q))
  R=np.eye(5)[1:]-np.eye(5)[0]
  C=np.kron(R,np.eye(q)[1])/L
  diff=C@np.concatenate(co)
  wald=diff@solve(C@cov@C.T,diff)
  hr.append(dict(gene=g,N=N,G=G,Wald=wald,df=4,P=chi2.sf(wald,4)))
  preds=[];grad=[]
  for ad in [0,1]:
   x=Xmat(I);x[:,1]=ad
   v=np.exp(x@np.array(co).T)*1e6
   avg=v.mean(0)@weights
   preds.append(avg);grad.append(((v.T@x)*np.array(weights)[:,None]/len(I)/avg).ravel()/L)
   for c,w,pred in zip(cats,weights,v.mean(0)):details.append(dict(gene=g,AD=ad,subclass=c,weight=w,CPM=pred))
  grad=grad[1]-grad[0]
  sr.append(dict(gene=g,G=G,CPM0=preds[0],CPM1=preds[1],**stats(np.log2(preds[1]/preds[0]),np.sqrt(grad@cov@grad),G-1)))
 for r,nm in [(hr,'subclass_heterogeneity'),(sr,'subclass_standardization')]:
  z=pd.DataFrame(r);z['Holm2']=holm(z.P);save(z,nm)
 save(details,'fixed_predictions')
 print(a.to_string(index=False));print(hr,sr)
def resid(x,y):return y-x@np.linalg.lstsq(x,y,rcond=None)[0]
def normrank(x,y):
 z=resid(x,rankdata(y,axis=0))
 return z/np.linalg.norm(z,axis=0)
def bc():
 rows=[];draws={}
 for j,level in enumerate(['AD','nonAD']):
  ix=I[m.loc[I,'AD'].values==1-j];n=len(ix)
  y=d.loc[ix,fields[2:4]].values/d.loc[ix,lib].values[:,None]*1e6
  rng=np.random.default_rng(seed+j);boot=rng.integers(n,size=(5000,n))
  for k in ['base','S3']:
   x=Xmat(ix,k,True,True)
   def r(a):
    z=normrank(x[a],y[a])
    return z[:,0]@z[:,1]
   est=r(np.arange(n));bs=np.array([r(a) for a in boot]);loo=np.array([r(np.delete(np.arange(n),i)) for i in range(n)])
   assert np.isfinite(bs).all() and np.isfinite(loo).all()
   df=n-matrix_rank(x)-1
   rows.append(dict(group=level,adjust=k,n=n,r=est,lo=np.quantile(bs,.025),hi=np.quantile(bs,.975),loo_min=loo.min(),loo_max=loo.max(),valid=len(bs),df=df,P=2*t.sf(abs(est)*np.sqrt(df/(1-est**2)),df)))
   draws[level+k]=bs;draws[level+k+'_loo']=loo;draws[level+'_donors']=np.array(list(ix),dtype=str)
 np.savez_compressed('coexpression_draws.npz',**draws);save(rows,'coexpression')
def expression(ix):
 a=pb[ix].values
 y=np.log2(1+a*1e6/d.loc[ix,lib].values)
 return y,np.array([y.mean(1),(a>0).mean(1)]).T,y.std(1,ddof=1)
names=pb.index.to_numpy();gid=pb.index.get_loc
def nearest(pool,metrics,g):
 i=gid(g);ds=np.linalg.norm((metrics[pool]-metrics[i])/metrics[pool].std(0),axis=1)
 z=np.argsort(ds,kind='stable')[:100]
 return pool[z],ds[z]
def background():
 y,a,s=expression(I);pool=np.where((s>0)&(a[:,1]>=.2)&~np.isin(names,genes))[0]
 nei=[];match=[]
 for g in genes:
  ids,ds=nearest(pool,a,g);nei.append(ids)
  for i,dist in zip(ids,ds):match.append([g,names[i],*a[gid(g)],*a[i],dist])
 save(pd.DataFrame(match,columns='target neighbor target_mean target_det mean det distance'.split()),'D_matching')
 pairs=[];seen=set()
 for i in nei[0]:
  for j in nei[1]:
   if i!=j and (j,i) not in seen:pairs.append((i,j));seen.add((i,j))
 pairs=np.array(pairs)[np.random.default_rng(seed).choice(len(pairs),1000,replace=False)]
 ids=np.unique(np.r_[pairs.ravel(),np.ravel(nei),[gid(g) for g in genes]])
 x=Xmat(I);l=d.loc[I,lib].values
 dr=[]
 for i in ids:dr.append(dict(gene=names[i],**fit(x,pb.loc[names[i],I].values,l)[0]))
 z=pd.DataFrame(dr);save(z,'D_fits')
 score=np.zeros(len(names));score[ids]=-z.beta/z.SE
 rows=[]
 def rank(k,v,ref):
  rows.append(dict(statistic=k,observed=v,pool=len(pool),references=len(ref),below=int((ref<v).sum()),percentile=100*(ref<v).mean(),q05=np.quantile(ref,.05),median=np.median(ref),q95=np.quantile(ref,.95)))
 targets=[gid(g) for g in genes]
 for g,i,idx in zip(genes,targets,nei):rank('-Z_'+g,score[i],score[idx])
 out=pd.DataFrame(names[pairs],columns=['ref1','ref2']);out['Tdual']=score[pairs].min(1)
 rank('Tdual',score[targets].min(),out.Tdual.values)
 loc={i:j for j,i in enumerate(ids)}
 for lvl,mask in levels():
  X=Xmat(I[mask],group=lvl!='All',depth=True)
  r=normrank(X,(pb.loc[names[ids],I[mask]].values*1e6/l[mask]).T)
  R=r.T@r
  val=np.array([R[loc[i],loc[j]] for i,j in pairs]);out['rho_'+lvl]=val
  rank('rho_'+lvl,R[loc[targets[0]],loc[targets[1]]],val)
 save(out,'D_pairs');save(rows,'background_specificity')
def levels():
 ad=m.loc[I,'AD'].values==1
 return [('All',np.ones(len(I),bool)),('AD',ad),('nonAD',~ad)]
def e():
 rng=np.random.default_rng(seed);rows=[];matching=[];draws=[];cov=[]
 exclusions=genes+sum(programs.values(),[])
 for lvl,mask in levels():
  ix=I[mask];y,a,s=expression(ix);z=(y-a[:,0,None])/np.where(s>0,s,1)[:,None]
  pool=np.where((s>0)&(names!='')&~np.isin(names,exclusions))[0]
  controls=Xmat(ix,group=lvl!='All')
  predictors=z[[gid(g) for g in genes]]
  for k,members in programs.items():
   idx=[];neighbors=[]
   for g in members:
    ok=g in pb.index and s[gid(g)]>0
    cov.append([lvl,k,g,ok])
    if not ok:continue
    idx.append(gid(g));ids,dist=nearest(pool,a,g);neighbors.append(ids)
    for i,w in zip(ids,dist):matching.append([lvl,k,g,names[i],*a[gid(g)],*a[i],w])
   assert len(idx)>=len(members)*(.8 if k!='E14_5' else 1)
   obs=z[idx].mean(0)
   sets=[]
   for j in range(1000):
    sel=[]
    for candidates in neighbors:
     options=[v for v in candidates if v not in sel]
     sel.append(options[rng.integers(len(options))])
    sets.append(sel)
   bg=z[np.array(sets)].mean(1)
   dr=pd.DataFrame(dict(group=lvl,program=k,draw=np.arange(1000),genes=[';'.join(names[sel]) for sel in sets]))
   for name,v in zip(['AxisScore']+genes,[predictors.mean(0),*predictors]):
    X=np.column_stack([controls[:,0],v,controls[:,1:]])
    result=fit(X,obs)[0];coef=bg@np.linalg.pinv(X)[1]
    dr[name]=coef
    rows.append(dict(group=lvl,program=k,predictor=name,n=len(ix),members=len(idx),**result,percentile=100*(coef<result['beta']).mean(),bg_median=np.median(coef),bg_q95=np.quantile(coef,.95)))
   draws.append(dr)
 tab=pd.DataFrame(rows)
 tab['family']=np.where(tab.program=='E14_5','E14_predictors','programs_'+tab.predictor)
 tab['Holm3']=tab.groupby(['group','family']).P.transform(holm)
 tab['dual_gate']=(tab.beta>0)&(tab.Holm3<.05)&(tab.percentile>=95)
 save(tab,'mechanism_programs');save(pd.DataFrame(cov,columns=['group','program','gene','available']),'E_coverage')
 save(pd.DataFrame(matching,columns='group program target neighbor target_mean target_det mean det distance'.split()),'E_matching')
 pd.concat(draws).to_csv('E_background.csv.gz',index=False,compression={'method':'gzip','mtime':0})
if __name__=='__main__':
 m.to_csv('donor_audit.csv');mp.to_csv('mapping.csv',index=False)
 P('input_QC.json').write_text(json.dumps(qc,indent=2))
 ac();bc();background();e();check()
 print('A-E complete')
