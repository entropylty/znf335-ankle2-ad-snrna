"""Frozen PsychAD donor-level models; only writes inside this version."""
import csv,gzip,json,math,sys
from pathlib import Path
import numpy as np
import pandas as pd
import patsy,scipy
from scipy import stats
import statsmodels.api as sm
from preflight import B,R,donor,sha,js,dump,protected

genes=('ZNF335','ANKLE2')
boot_n=5000
def emit(name,rows):
    pd.DataFrame(rows).to_csv(B/name,index=False,encoding='utf-8-sig')
def corr(a,v,already_ranked=False):
    n=len(v)
    y=v if already_ranked else stats.rankdata(v,axis=0,method='average')
    b,_,p,_=np.linalg.lstsq(a,y,rcond=None)
    df=n-p-1
    ex=y-a@b
    den=np.linalg.norm(ex,axis=0)
    if p!=a.shape[1] or df<10 or np.any(den<1e-10):
        return np.nan,np.nan,int(p),int(df)
    r=float(np.clip(np.dot(ex[:,0]/den[0],ex[:,1]/den[1]),-1,1))
    pval=float(2*stats.t.sf(abs(r)*np.sqrt(df/max(1e-15,1-r*r)),df))
    return r,pval,int(p),int(df)
def ci(v):
    v=np.asarray(v)[np.isfinite(v)]
    return tuple(np.quantile(v,[.025,.975])) if len(v)>=4500 else (np.nan,np.nan)
def hc3(y,X,at,kind,offset=None):
    n=len(y);p=int(np.linalg.matrix_rank(X));df=n-p
    assert p==X.shape[1] and df>=10
    if kind=='OLS':
        f=sm.OLS(y,X).fit()
        mu=X@f.params;w=np.ones(n);conv=True;nit=0
    else:
        f=sm.GLM(y,X,offset=offset,family=sm.families.Poisson()).fit(maxiter=200,tol=1e-10)
        mu=f.fittedvalues;w=mu;conv=bool(f.converged);nit=int(f.fit_history['iteration'])
    assert conv and np.isfinite(mu).all()
    inv=np.linalg.inv(X.T@(X*w[:,None]))
    influence=(X@inv)[:,at]
    hat=w*np.sum((X@inv)*X,axis=1)
    assert np.min(hat)>-1e-10 and np.max(hat)<1
    resid=y-mu
    v=np.square(influence*resid/(1-hat)).sum()
    adj=1 if kind=='OLS' else math.log(2)
    se=float(np.sqrt(v)/adj); assert se>0
    b=float(f.params[at]/adj); q=stats.t.ppf(.975,df)
    return dict(estimate=b,SE=se,CI_low=b-q*se,CI_high=b+q*se,P=float(2*stats.t.sf(abs(b/se),df)),
                n=n,df=df,converged=conv,max_hat=float(np.max(hat)),iterations=nit,
                Pearson_dispersion=float(np.sum(resid**2/w)/df)),mu
def holm(ps):
    x=np.asarray(ps,dtype=float); x[~np.isfinite(x)]=1
    order=np.argsort(x,kind='stable')
    q=np.empty_like(x);q[order]=np.minimum(1,np.maximum.accumulate(x[order]*np.arange(len(x),0,-1)))
    return q
def save_indices(name,b):
    with gzip.open(B/name,'wt',encoding='ascii',newline='') as f:
        np.savetxt(f,b+1,fmt='%d',delimiter=',')

def main():
    plan_hash=(B/'PLAN.sha256').read_text(encoding='ascii').split()[0]
    assert sha(B/'PLAN.md')==plan_hash
    saved=js(B/'protected_before.json')
    assert saved==protected()
    x=pd.read_csv(donor)
    b=js(B/'baseline_metadata.json')
    assert len(x)==596 and x.n_inhibitory.sum()==344503
    g=x.group.eq('AD').to_numpy()
    wdw=x.age.between(*b['overlap']).to_numpy()
    assert tuple(b['overlap'])==(64.55,96.85) and (int(sum(g&wdw)),int(sum(~g&wdw)))==(286,171)
    counts=x[[q+'_UMI' for q in genes]].to_numpy(dtype=np.int64)
    zero=np.all(counts==0,axis=1)
    assert int(sum(zero))==1 and bool(np.all(g[zero]))
    ll=np.log(x.library_raw_sum.to_numpy())
    pr=np.log2(counts*1e6/x.library_raw_sum.to_numpy()[:,None]+.5)
    age=x.age.to_numpy();a=age-age.mean()
    sex=x.sex.eq('male').astype(int).to_numpy()
    cells=np.log(x.n_inhibitory.to_numpy()); cells-=cells.mean()
    cc=ll-ll.mean(); one=np.ones(len(x))
    knots=tuple(b['spline_interior']); lo,hi=b['spline_bounds']
    spl=np.asarray(patsy.dmatrix('0 + cr(age, knots=knots, lower_bound=lo, upper_bound=hi, constraints="center")',locals()))
    assert spl.shape==(596,3)
    baseA=np.column_stack((one,a,sex,cc))
    baseB=np.column_stack((one,g,a,sex))
    design=np.column_stack((baseA,baseB[:,1],cells,spl))
    dsg=pd.DataFrame(design,columns=['intercept','age_centered','male','ln_depth_centered','AD','ln_nuclei_centered','ns1','ns2','ns3'])
    dsg.insert(0,'donor',x.donor)
    dsg.to_csv(B/'design_matrix.csv',index=False,encoding='utf-8-sig')
    main=[]; sec=[]; sens=[]; loose=[]; boot=[]; groupvals={}; loo_table=[]
    for label,mask,seed in (('AD',g,2026112701),('Control',~g,2026112702)):
        n=int(sum(mask));v=pr[mask];z=baseA[mask]
        r,p,rank,df=corr(z,v); assert np.isfinite(r) and n==(332 if label=='AD' else 264)
        # Same immutable ordering as input; bootstrap of donors, scores re-ranked inside every draw.
        arr=np.random.default_rng(seed).integers(0,n,size=(boot_n,n))
        save_indices('bootstrap_indices_'+label+'.csv.gz',arr)
        samples=np.array([corr(z[ii],v[ii])[0] for ii in arr])
        boot.append(samples)
        lower,upper=ci(samples)
        lv=[]
        for i,don in enumerate(x.loc[mask,'donor']):
            ix=np.arange(n)!=i
            rr,pp,_,dd=corr(z[ix],v[ix]);assert np.isfinite(rr)
            loo_table.append(dict(group=label,omitted_donor=don,omitted_both_zero=bool(zero[np.flatnonzero(mask)[i]]),r=rr,P=pp,df=dd))
            lv.append(rr)
        o=dict(model='A_primary' if label=='AD' else 'Control_within',group=label,endpoint='partial_Spearman_r',
               estimate=r,CI_low=lower,CI_high=upper,P=p,n=n,df=df,rank=rank,bootstrap_attempted=boot_n,
               bootstrap_valid=int(np.isfinite(samples).sum()),loo_n=len(lv),loo_min=min(lv),loo_max=max(lv),
               supported_positive=bool(np.isfinite(lower) and lower>0))
        groupvals[label]=o
        (main if label=='AD' else sec).append(o)
        print(label,'partial Spearman',r,p,'bootstrap',lower,upper,flush=True)
    delta=boot[0]-boot[1]; dl,dh=ci(delta)
    sec.append(dict(model='AD_minus_Control',group='AD - Control',endpoint='difference_in_partial_r',
                    estimate=groupvals['AD']['estimate']-groupvals['Control']['estimate'],CI_low=dl,CI_high=dh,
                    n=596,bootstrap_attempted=boot_n,bootstrap_valid=int(np.isfinite(delta).sum()),
                    difference_supported=bool(np.isfinite(dl) and np.isfinite(dh) and (dl>0 or dh<0))))
    emit('bootstrap_draws.csv',dict(iteration=np.arange(1,5001),AD=boot[0],Control=boot[1],delta=delta))
    emit('loo_diagnostics.csv',loo_table)
    rdiag={}
    k=np.column_stack((one,a,sex))
    v=[]
    for i,gene in enumerate(genes):
        try:
            dd,mu=hc3(counts[g,i],k[g],1,'quasi',ll[g])
            v.append((counts[g,i]-mu)/np.sqrt(mu))
            rdiag[gene]=dd
        except (ValueError,RuntimeError,AssertionError,np.linalg.LinAlgError) as ex:
            print('S1_unavailable',gene,repr(ex),flush=True)
    if len(v)==2:
        rr,pp=stats.spearmanr(*v)
        sens.append(dict(model='S1',group='AD',endpoint='Pearson_count_residual_Spearman_r',n=332,estimate=rr,P=pp,status='estimated'))
    else:sens.append(dict(model='S1',group='AD',endpoint='Pearson_count_residual_Spearman_r',n=332,status='unavailable'))
    for mid,mask,cov in [('S2',g,np.column_stack((baseA,cells))),
                          ('S3',g,np.column_stack((one,spl,sex,cc))),('S4',g&wdw,baseA)]:
        rr,pp,rk,df=corr(cov[mask],pr[mask]); sens.append(dict(model=mid,group='AD',endpoint='partial_Spearman_r',
                     n=int(sum(mask)),estimate=rr,P=pp,df=df,status='estimated' if np.isfinite(rr) else 'unavailable'))
    diag=[]
    for mid,inc,des,mode in [('B_primary',np.ones(len(g),dtype=bool),baseB,'quasi'),
             ('G1',np.ones(len(g),dtype=bool),baseB,'OLS'),('G2',np.ones(len(g),dtype=bool),np.column_stack((one,g,spl,sex)),'quasi'),
             ('G3',np.ones(len(g),dtype=bool),np.column_stack((baseB,cells)),'quasi'),('G4',wdw,baseB,'quasi')]:
        tmp=[]
        for i,gene in enumerate(genes):
            name='adjusted_log2_CPM_difference' if mode=='OLS' else 'adjusted_log2FC'
            basic=dict(model=mid,group='AD vs Control',endpoint=name,gene=gene,n_AD=int(sum(inc&g)),n_Control=int(sum(inc&~g)))
            try:
                dep=(pr if mode=='OLS' else counts)[inc,i]
                o,mu=hc3(dep,des[inc],1,mode,ll[inc])
                tmp.append(basic|{v:o[v] for v in ('estimate','SE','CI_low','CI_high','P','n','df')}|dict(status='estimated'))
                diag.append(basic|{v:o[v] for v in ('converged','max_hat','iterations','Pearson_dispersion')})
            except (ValueError,RuntimeError,AssertionError,np.linalg.LinAlgError) as ex:
                tmp.append(basic|dict(status='unavailable',P=np.nan,error=repr(ex)))
        for o,h in zip(tmp,holm([q['P'] for q in tmp])):
            o['Holm2']=h
        (main if mid=='B_primary' else sens).extend(tmp)
    for gene in genes:
        ratio=x[gene+'_positive_nuclei']/x.n_inhibitory
        aa=ratio[g].quantile([.25,.5,.75]).to_numpy();bb=ratio[~g].quantile([.25,.5,.75]).to_numpy()
        sens.append(dict(model='G5',group='AD vs Control',endpoint='donor_detection_fraction_median_difference',gene=gene,
                         n_AD=332,n_Control=264,estimate=aa[1]-bb[1],AD_q25=aa[0],AD_median=aa[1],AD_q75=aa[2],
                         Control_q25=bb[0],Control_median=bb[1],Control_q75=bb[2],status='descriptive_only'))
    emit('primary_results.csv',main);emit('secondary_results.csv',sec);emit('sensitivity_results.csv',sens)
    emit('model_diagnostics.csv',diag)
    m=main[1:]
    assert all(q.get('status')=='estimated' for q in m), 'B outputs retained but not released: primary unavailable'
    bdir=bool(all(v['Holm2']<.05 for v in m) and m[0]['estimate']*m[1]['estimate']>0)
    assert protected()==saved and sha(B/'PLAN.md')==plan_hash
    dump(B/'execution_receipt.json',dict(status='models_run',plan_sha256=plan_hash,input_protection_pass=True,
          python=sys.version,numpy=np.__version__,scipy=scipy.__version__,statsmodels=sm.__version__,patsy=patsy.__version__,
          simultaneous_signed_B=bdir,retained_zero_pair_AD=int(sum(zero&g)),S1_count_fit_status=len(v)==2))
    print('B primary',m,'consistent',bdir,flush=True)
if __name__=='__main__':main()
