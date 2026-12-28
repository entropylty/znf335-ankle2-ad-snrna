from audit import *
from scipy import stats
ln2=np.log(2)
def design(x):
 return np.column_stack([np.ones(len(x)),x.group=='AD',(x.age-80)/10,x.sex=='male'])
def fit(x,g,ols=False,sub=None):
 X=design(x); lib=x.library_raw_sum.values
 y=x[g+'_UMI'].to_numpy(float)
 if ols:
  y=np.log2(1+1e6*y/lib)
  if sub is not None:y-=np.log2(1+1e6*sub[g+'_UMI'].values/sub.library_raw_sum.values)
  coef=np.linalg.lstsq(X,y,rcond=None)[0]
  mu=X@coef; w=np.ones(len(x));scale=1
 else:
  rate=y.sum()/lib.sum()
  coef=np.array([np.log(rate*1e6),0.,0.,0.])
  for i in range(80):
   mu=lib/1e6*np.exp(X@coef)
   step=np.linalg.solve((X.T*mu)@X,X.T@(y-mu))
   if abs(step).max()<1e-14:break
   coef+=step
  else:raise RuntimeError(g)
  w=mu;scale=ln2
 U=X@np.linalg.inv((X.T*w)@X)
 h=w*(X*U).sum(axis=1)
 assert h.max()<1
 score=U[:,1]*(y-mu)/scale
 se=np.linalg.norm(score/(1-h))
 return coef[1]/scale,se,score,coef,h.max()
def ci(b,se,df):
 q=stats.t.ppf(.975,df)
 return dict(SE=se,df=df,CI_low=b-q*se,CI_high=b+q*se,P=2*stats.t.sf(abs(b/se),df))
def nobs(x):return dict(n=len(x),n_AD=sum(x.group=='AD'),n_Control=sum(x.group=='Control'))
def holm(rows,n):
 assert len(rows)==n
 prev=0
 for i,row in enumerate(sorted(rows,key=lambda r:r['P'])):
  prev=min(1,max(prev,(n-i)*row['P']))
  row['Holm'+str(n)]=prev
def de(x,g,k,key,model='QP_HC3'):
 b,se,_,_,h=fit(x,g,model=='OLS_HC3')
 return {key:k,'gene':g,'model':model,**nobs(x),'log2FC':b,**ci(b,se,len(x)-4),'max_hat':h}
def joint(xs,g):
 # score column per type; donor-aligned zeros only for missing score contributions
 Gidx=sorted(set().union(*(x.index for x in xs)))
 G=len(Gidx);N=sum(map(len,xs));p=4*len(xs)
 B=[];U=[]
 for x in xs:
  beta,_,score,*_=fit(x,g)
  B.append(beta); U.append(pd.Series(score,index=x.index).reindex(Gidx,fill_value=0).values)
 U=np.array(U)
 return np.array(B),U@U.T*(G/(G-1))*((N-1)/(N-p)),G,N
def main():
 for labels,prefix,key in zip([L,S],P,['lineage','subclass']):
  rows=[]
  for m in ['QP_HC3','OLS_HC3']:
   h=[de(sets[k],g,k,key,m) for k in labels for g in genes]
   holm(h,len(labels)*2)
   if labels==S:
    for g in genes:holm([r for r in h if r['gene']==g],7)
   else:holm(h[:2],2)
   rows+=h
  df=pd.DataFrame(rows);df.to_csv(prefix+'_de_results.csv',index=False)
  if labels==L:
   old=pd.read_csv(history[0],float_precision='round_trip').query("model=='B_primary'").set_index('gene').rename(columns={'estimate':'log2FC'})
   cur=df.iloc[:2].set_index('gene')
   chk=[]
   for g in genes:
    for k in ['n','df','n_AD','n_Control','log2FC','SE','CI_low','CI_high','P','Holm2']:
     chk.append(dict(gene=g,metric=k,historical=old.loc[g,k],new=cur.loc[g,k],abs_diff=abs(old.loc[g,k]-cur.loc[g,k])))
   c=pd.DataFrame(chk);c.to_csv('historical_IN_check.csv',index=False)
   print('IN max abs diff',c.abs_diff.max())
   assert c.abs_diff.max()<1e-10
 rows=[]
 common=sorted(set.intersection(*(set(sets[k].index) for k in L)))
 for mode in ['paired_CR1','six_common_CR1','paired_OLS_HC3']:
  h=[]
  for k in L[1:]:
   ix=common if mode=='six_common_CR1' else sorted(set(sets['IN'].index)&set(sets[k].index))
   x,y=sets['IN'].loc[ix],sets[k].loc[ix]
   for g in genes:
    if mode=='paired_OLS_HC3':
     B=[fit(t,g,True)[0] for t in (x,y)]
     delta,se,*_=fit(x,g,True,y);df=len(x)-4
    else:
     B,V,G,N=joint([x,y],g)
     delta=B[0]-B[1];se=np.sqrt(V[0,0]+V[1,1]-2*V[0,1]);df=G-1
    h.append(dict(other=k,gene=g,model=mode,**nobs(x),beta_IN=B[0],beta_other=B[1],delta_beta=delta,**ci(delta,se,df)))
  holm(h[:4],4);holm(h[4:],6);rows+=h
 pd.DataFrame(rows).to_csv('lineage_interaction_results.csv',index=False)
 glob=[];avg=[];pairs=[]
 eye=np.eye(7);C=eye[1:]-eye[0]
 for g in genes:
  B,V,G,N=joint([sets[k] for k in S],g)
  q=C@B;w=q@np.linalg.solve(C@V@C.T,q)
  base=dict(gene=g,G=G,N=N)
  glob.append(dict(**base,test='global',contrast='all_equal',Wald=w,df=6,P=stats.chi2.sf(w,6)))
  for i in [5,3]:
   for j in [-1,*range(7)]:
    if i==j or (i==3 and j==5):continue
    c=eye[i]-(eye[j] if j>=0 else (np.ones(7)-eye[i])/6)
    delta=c@B
    (avg if j<0 else pairs).append(dict(**base,test='mean6' if j<0 else 'pair',contrast=S[i]+'-'+(S[j] if j>=0 else 'other6'),delta_beta=delta,**ci(delta,np.sqrt(c@V@c),G-1)))
 holm(glob,2);holm(avg,4);holm(pairs,22)
 pd.DataFrame(glob+avg+pairs).to_csv('in_subclass_heterogeneity.csv',index=False)
 z=nuclei()
 rows=[]
 for s in S:
  x=z[z.subclass!=s].groupby('donor_id')[fields].sum().join(d[meta])
  x=x[x.n_nuclei>=20]
  for g in genes:rows.append(dict(method='LOSO',total_nuclei=x.n_nuclei.sum(),**de(x,g,s,'omitted')))
 holm(rows,14)
 pd.DataFrame(rows).to_csv('loso.csv',index=False)
 print('DE, interaction, heterogeneity and LOSO PASS')
if __name__=='__main__':main()