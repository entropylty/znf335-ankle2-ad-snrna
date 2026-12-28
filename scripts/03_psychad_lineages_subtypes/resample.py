from models import *
B=5000
def boot_standard():
 rng=np.random.default_rng(20261215)
 freq=np.zeros((B+1,len(d)),dtype=np.int16);freq[0]=1
 for group in ['AD','Control']:
  ix=np.flatnonzero(d.group==group)
  freq[1:,ix]=rng.multinomial(len(ix),np.ones(len(ix))/len(ix),B)
 target=design(d);target[:,1]=0
 weights=b.groupby('subclass').n_nuclei.sum().loc[S]/344503
 assert np.isclose(weights.sum(),1)
 out=[];details=[]
 for g in genes:
  ad=np.zeros(B+1);ctrl=ad.copy()
  for s in S:
   x=sets[s];X=design(x);y=x[g+'_UMI'].values;lib=x.library_raw_sum.values/1e6
   original=fit(x,g)[3]
   cross=(X[:,:,None]*X[:,None,:]).reshape(len(x),16)
   chunks=[]
   for f in np.array_split(freq[:,ids.get_indexer(x.index)],40):
    beta=np.tile(original,(len(f),1))
    for it in range(40):
     mu=lib*np.exp(beta@X.T)
     step=np.linalg.solve(((f*mu)@cross).reshape(-1,4,4),((f*(y-mu))@X)[:,:,None])[:,:,0]
     beta+=step
     if abs(step).max()<1e-12:break
    else:raise ArithmeticError(s)
    chunks.append(beta)
   coef=np.vstack(chunks);assert np.max(abs(coef[0]-original))<1e-12
   c=np.exp(coef@target.T).mean(axis=1);a1=c*np.exp(coef[:,1])
   ctrl+=weights[s]*c;ad+=weights[s]*a1
   details.append(dict(gene=g,subclass=s,weight=weights[s],Control_CPM=c[0],AD_CPM=a1[0]))
  delta=np.log2(ad/ctrl);assert np.isfinite(delta).all()
  lo,hi=np.quantile(delta[1:],[.025,.975])
  draws['standard_'+g]=delta[1:]
  out.append(dict(method='standardized',model='fixed_mix_QP',gene=g,total_nuclei=344503,n=len(set().union(*(sets[s].index for s in S))),target_n=len(d),AD_CPM=ad[0],Control_CPM=ctrl[0],log2FC=delta[0],CI_low=lo,CI_high=hi,bootstrap_valid=B,seed=20261215))
 pd.DataFrame(details).to_csv('standardization_weights_predictions.csv',index=False)
 pd.concat([pd.DataFrame(out),pd.read_csv('loso.csv',float_precision='round_trip')],ignore_index=True).to_csv('in_subclass_standardization_and_loso.csv',index=False)
 print('Standardization',out)
def partial(x,seed,name):
 n=len(x);dep=x.library_raw_sum.to_numpy()
 X=np.column_stack([np.ones(n),(x.age-80)/10,x.sex=='male',np.log(dep)-np.log(dep).mean()])
 Y=x[u].to_numpy(float)*1e6/dep[:,None]
 def calc(idx):
  A=X[idx];At=A.transpose(0,2,1)
  ranks=stats.rankdata(Y[idx],axis=1,method='average')
  res=ranks-A@np.linalg.solve(At@A,At@ranks)
  v=res.transpose(0,2,1)@res
  return v[:,0,1]/np.sqrt(v[:,0,0]*v[:,1,1])
 ii=np.arange(n)
 r=calc(ii[None,:])[0]
 idx=np.random.default_rng(seed).integers(n,size=(B,n))
 boot=np.concatenate([calc(k) for k in np.array_split(idx,20)])
 loo=calc(np.broadcast_to(ii,(n,n))[~np.eye(n,dtype=bool)].reshape(n,-1))
 assert np.isfinite(boot).all() and np.isfinite(loo).all()
 draws[name]=boot
 lo,hi=np.quantile(boot,[.025,.975])
 df=n-5
 return dict(n=n,r=r,df=df,P=2*stats.t.sf(abs(r)*np.sqrt(df/(1-r*r)),df),CI_low=lo,CI_high=hi,bootstrap_valid=B,seed=seed,LOO_min=min(loo),LOO_max=max(loo),LOO_n=n)
draws={}
boot_standard()
seed=2026121500
for labels,prefix,key in zip([L,S],P,['lineage','subclass']):
 rows=[]
 for k in labels:
  for group in ['AD','Control']:
   x=sets[k]
   rows.append({key:k,'group':group,**partial(x[x.group==group],seed,k+'_'+group)})
   seed+=1
 pd.DataFrame(rows).to_csv(prefix+'_coexpression_results.csv',index=False)
 print(prefix,'coexpression passed',len(rows))
np.savez_compressed('bootstrap_draws.npz',**draws)