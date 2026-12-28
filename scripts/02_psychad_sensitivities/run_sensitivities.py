from pathlib import Path
import hashlib, json, csv, gzip
import numpy as np
from scipy.stats import rankdata,t
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist

B=Path(__file__).resolve().parent; ROOT=B.parents[1]
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def write(path,header,rows):
    with (B/path).open('w',encoding='utf-8',newline='') as f:
        w=csv.writer(f);w.writerow(header);w.writerows(rows)
def dumps(p,o):(B/p).write_text(json.dumps(o,ensure_ascii=False,allow_nan=False,indent=2)+'\n',encoding='utf-8')
assert sha(B/'PLAN.md')==(B/'PLAN.sha256').read_text().split()[0]
for p in ('frozen_inputs.json','frozen_design.json'):assert sha(B/p) in (B/'PLAN.md').read_text(encoding='utf-8')
hashes=json.loads((B/'frozen_inputs.json').read_text(encoding='utf-8'))
for p,h in hashes.items():assert sha(ROOT/p)==h,p
C=json.loads((B/'frozen_design.json').read_text())
P=ROOT/'results/PsychAD_two_gene_counts_v1_20261125'
XW=ROOT/'results/PsychAD_direct_crosswalk_v1_20261125'/'verified_crosswalk.npz'
genes=('ZNF335','ANKLE2')
K=[s for s in C['subclasses'] if s!=C['reference']]
rows=sorted(read(P/'donor_counts.csv'),key=lambda r:r['donor'])
meta={r['donor']:r for r in read(B/'donor_subclass_proportions.csv')}
D=np.array([r['donor'] for r in rows]); assert len(meta)==len(set(D))==596
g=np.array([r['group']=='AD' for r in rows]); ii=np.flatnonzero(g);jj=np.flatnonzero(~g)
assert (len(ii),len(jj))==(332,264)
age=np.array([float(r['age']) for r in rows]);sex=np.array([r['sex']=='male' for r in rows])
assert {r['sex'] for r in rows}=={'male','female'}
raw=np.array([[int(r[k]) for k in ['ZNF335_UMI','ANKLE2_UMI','library_raw_sum']] for r in rows],dtype='i8')
nn=np.array([int(r['n_inhibitory']) for r in rows])
props=np.array([[float(meta[r][k]) for k in K] for r in D]);src=np.array([meta[r]['Source'] for r in D])
for i,r in enumerate(rows):assert (meta[D[i]]['group'],int(meta[D[i]]['n_inhibitory']))==(r['group'],nn[i])
assert sum(nn)==344503 and np.sum((raw[ii,:2]==0).all(1))==1
source=np.array([src==s for s in C['source_levels'][1:]]).T
summary=[]; diag=[]; boots=[]
def design(parts,n):
    u=np.column_stack(parts).astype(float)
    z=u.std(0)
    v=(u-u.mean(0))/np.where(z>0,z,1)
    return np.column_stack((np.ones(n),v))
def mat(ix,extra,depth=None,de=False):
    d=raw[ix,2] if depth is None else depth
    a=[age[ix],sex[ix]] if de else [age[ix],sex[ix],np.log(d)]
    if de:a+=[g[ix]]
    if extra in ['subclass','source']:a.append(props[ix,:])
    if extra=='source':a.append(source[ix,:])
    return design(a,len(ix))
def des_ok(X):
    s=np.linalg.svd(X,compute_uv=False); r=np.linalg.matrix_rank(X)
    return r==X.shape[1] and len(X)-r>=10 and s[0]/max(s[-1],1e-300)<=1e8, r,s
def audit(label,X):
    ok,k,s=des_ok(X)
    diag.append([label,len(X),X.shape[1],int(k),float(s[0]/max(s[-1],1e-300)),float(s[-1]),ok])
    return ok
def corr(i,ex='',inp=None):
    y=raw[i] if inp is None else inp[i]
    if (y[:,2]<=0).any():return np.nan
    X=mat(i,ex,y[:,2]);ok,_,_=des_ok(X)
    if not ok:return np.nan
    v=rankdata(np.log2(1e6*y[:,:2]/y[:,2,None]+.5),axis=0)
    r=v-X@np.linalg.lstsq(X,v,rcond=None)[0]
    v=np.linalg.norm(r,axis=0)
    return float(r[:,0]@r[:,1]/np.prod(v)) if min(v)>1e-10 else np.nan
def pair_r(a,b,ext='',inp=None):
    ra,rb=corr(a,ext,inp),corr(b,ext,inp)
    return [ra,rb,ra-rb]
def result(model,stat,value,ci=(None,None),p=None,holm=None,n=None,valid=None):
    summary.append([model,stat,value,*ci,p,holm,n,valid])
def ci(a):
    a=np.asarray(a);b=a[np.isfinite(a)]
    return np.quantile(b,[.025,.975]) if len(b)>=C['min_valid'] else (None,None)
def rngdraw(a,b,matched,seed,tag):
    z=np.random.default_rng(seed)
    a2=z.integers(0,len(a),(C['B'],len(a)));b2=a2 if matched else z.integers(0,len(b),(C['B'],len(b)))
    A,Bb=a[a2],b[b2]
    for label,j in [('AD',A),('Control',Bb)]:
        with gzip.open(B/f'boot_{tag}_{label}.csv.gz','wt') as f:np.savetxt(f,j+1,delimiter=',',fmt='%d')
    return A,Bb
def fitcorr(tag,a,b,draw,ex=''):
    stat=pair_r(a,b,ex)
    X=[mat(a,ex),mat(b,ex)]
    for label,x in zip(('AD','Control'),X):audit(tag+'_'+label,x)
    A,Bb=draw
    star=np.array([pair_r(x,y,ex) for x,y in zip(A,Bb)])
    joint_valid = int(np.all(np.isfinite(star), axis=1).sum())
    for i,k in enumerate(('r_AD','r_Control','delta_r')):
        df=[len(a)-X[0].shape[1]-1,len(b)-X[1].shape[1]-1,None][i]
        pv=2*t.sf(abs(stat[i])*np.sqrt(df/max(1-stat[i]**2,1e-15)),df) if df and np.isfinite(stat[i]) else None
        bounds=ci(star[:,i]) if joint_valid>=C['min_valid'] else (None,None)
        result(tag,k,stat[i],bounds,pv,n=[len(a),len(b),len(a)+len(b)][i],valid=int(np.isfinite(star[:,i]).sum()))
    boots.extend((tag,j+1,*q) for j,q in enumerate(star))
    return stat,star
def glm(ix,ext='',inp=None):
    r=raw[ix] if inp is None else inp[ix]; dep=r[:,2].astype(float)
    X=mat(ix,ext,de=True);ok,k,_=des_ok(X);df=len(ix)-k
    if not ok or not np.all(dep>0):return None
    oz=np.log(dep)
    out=[]
    for gene,y in zip(genes,r[:,:2].T.astype(float)):
        if y.sum()<=0:return None
        b=np.zeros(X.shape[1]);b[0]=np.log(y.sum()/dep.sum())
        try:
            for _ in range(80):
                mu=np.exp(oz+X@b)
                H=(X.T*mu)@X
                delta=np.linalg.solve(H,X.T@(y-mu));b+=delta
                if max(abs(delta))<1e-11:break
            else:return None
            mu=np.exp(oz+X@b); inv=np.linalg.inv((X.T*mu)@X)
        except np.linalg.LinAlgError:
            return None
        if not np.all(np.isfinite(inv)):return None
        hat=mu*np.sum((X@inv)*X,axis=1)
        if not np.all(np.isfinite(hat)) or not np.all(1-hat>0):return None
        # AD indicator is scaled by its population SD in design.
        scale=np.log(2)*g[ix].std()
        if not np.isfinite(scale) or not scale>0:return None
        if not np.max(np.abs(y-mu))>1e-10:return None
        se=np.sqrt(sum(((X@inv)[:,3]*(y-mu)/(1-hat))**2))
        if not np.isfinite(se) or not se>1e-12:return None
        crit=t.ppf(.975,df); beta=b[3]
        estimate,lo,hi=beta/scale,(beta-crit*se)/scale,(beta+crit*se)/scale
        pv=float(2*t.sf(abs(beta/se),df))
        scaled_se=se/scale
        if not np.all(np.isfinite([estimate,lo,hi,pv,scaled_se])):return None
        out.append([gene,estimate,lo,hi,pv,None,scaled_se])
    i,j=sorted(range(2),key=lambda i:out[i][4]);q=min(1,2*out[i][4]);out[i][5]=q;out[j][5]=max(q,out[j][4])
    return out
def glm_rows(ix,ext='',inp=None):
    rows=glm(ix,ext,inp)
    return rows if rows is not None else [(gene,None,None,None,None,None,None) for gene in genes]
def reportB(tag,ix,ext=''):
    audit(tag,mat(ix,ext,de=True))
    for ge,b,l,h,p,q,se in glm_rows(ix,ext):result(tag,ge,b,(l,h),p,q,n=len(ix))
def thin(ix,mode,seed,cell,source_index,check,p):
    prob=p[source_index,None]
    rs=np.random.default_rng(seed)
    after=rs.binomial(cell,prob)
    agg=np.zeros((596,3),dtype='i8');np.add.at(agg,source_index,after)
    agg[:,2]=agg.sum(1)
    assert np.all(agg<=raw) and np.array_equal(agg[p==1],raw[p==1])
    return agg
def main():
    traj=[]
    write('donor_analysis.csv',['id','donor','group','age','male','nuclei','lib',*genes,'Source',*K],
          ((i+1,D[i],int(g[i]),age[i],int(sex[i]),nn[i],raw[i,2],*raw[i,:2],src[i],*props[i]) for i in range(596)))
    full=rngdraw(ii,jj,False,C['boot_seed'],'full')
    base,basestar=fitcorr('Full_base',ii,jj,full)
    pre=ROOT/'results/PsychAD_two_gene_models_v1_20261127'
    old=[float(read(pre/'primary_results.csv')[0]['estimate']),float(read(pre/'secondary_results.csv')[0]['estimate']),float(read(pre/'secondary_results.csv')[1]['estimate'])]
    assert np.allclose(base,old,atol=1e-10)
    for ext in ['subclass']+(['source'] if C['source'] else []):
        tag='A_subclass_source' if ext=='source' else 'A_subclass'
        pars,star=fitcorr(tag,ii,jj,full,ext)
        diff=basestar[:,0]-star[:,0]
        result(tag,'r_base_minus_r_adjusted_AD',base[0]-pars[0],ci(diff),n=332,valid=int(np.isfinite(diff).sum()))
        traj.extend((tag,lab,int(z)+1,corr(ix[ix!=z],ext)) for lab,ix in [('AD',ii),('Control',jj)] for z in ix)
        reportB('B_subclass_source' if ext=='source' else 'B_subclass',np.arange(596),ext)
    write('loo.csv',['model','group','id','r'],traj)
    W=(age>=C['age_window'][0])&(age<=C['age_window'][1])
    E=np.column_stack([age,np.log(raw[:,2]),np.log(nn)])
    EC=(E-E[W].mean(0))/E[W].std(0,ddof=1)
    aa,bb=ii[W[ii]],jj[W[jj]]
    fitcorr('D1_window',aa,bb,rngdraw(aa,bb,False,C['boot_seed']+1,'window'))
    pairs=[]
    for s in (False,True):
        a,b=aa[sex[aa]==s],bb[sex[bb]==s]
        dst=cdist(EC[a],EC[b]);n=len(a)
        mx=np.concatenate((np.where(dst<=C['caliper'],dst,1e6),np.full((n,n),1000.)),axis=1)
        i,j=linear_sum_assignment(mx)
        pairs.extend((a[r],b[c],float(dst[r,c])) for r,c in zip(i,j) if c<len(b) and dst[r,c]<=C['caliper'])
    pairs.sort(); assert len(pairs)>=C['min_pairs']
    a,b=np.array([(x,y) for x,y,z in pairs]).T
    assert len(set(a))==len(a)==len(set(b)) and np.array_equal(sex[a],sex[b])
    write('matched_pairs.csv',['pair','AD_index','Control_index','AD_donor','Control_donor','sex','distance'],
          ((j+1,x+1,y+1,D[x],D[y],int(sex[x]),u) for j,(x,y,u) in enumerate(pairs)))
    matched,mboot=fitcorr('D1_matched',a,b,rngdraw(a,b,True,C['boot_seed']+2,'matched'))
    reportB('D1_matched_B',np.r_[a,b])
    with np.load(XW,allow_pickle=False) as cw,np.load(P/'exact_cell_counts.npz',allow_pickle=False) as cc:
        order=np.argsort(cw['census_coordinate']); assert np.array_equal(cc['census_coordinate'],cw['census_coordinate'][order])
        owner=np.searchsorted(D,cw['donor_id'][order]); assert np.array_equal(cw['donor_id'][order],D[owner])
        u,v=[cc[g] for g in genes];l=cw['raw_sum'][order];assert np.array_equal(l,np.rint(l))
        x=np.stack((u,v,l-u-v),axis=1).astype('i8');assert x.min()>=0
        agg=np.zeros((596,3),'i8');np.add.at(agg,owner,x);agg[:,2]=agg.sum(1);assert np.array_equal(agg,raw)
    cap=int(np.floor(np.quantile(raw[ii,2],C['cap_quantile'])))
    prob=np.ones(596); lo=np.min(raw[[a,b],2],axis=0)
    prob[a]=lo/raw[a,2];prob[b]=lo/raw[b,2]
    p2=np.minimum(1,cap/raw[:,2])
    ins=[]; dr=[]
    for sd in C['thin_seeds']:
        for mode,p,ix,jx,seed in [('D2a',prob,a,b,sd),('D2b',p2,ii,jj,sd+100)]:
            th=thin(None,mode,seed,x,owner,None,p)
            inc=np.r_[ix,jx]
            ins.extend((mode,sd,i+1,*th[i],p[i]) for i in inc)
            dr.append((mode,sd,*pair_r(ix,jx,inp=th)))
            if mode=='D2b':
                for ge,beta,lo1,hi,pv,holm,se in glm_rows(inc,inp=th):
                    d2glm.append((mode,sd,ge,beta,lo1,hi,pv,holm))
    with gzip.open(B/'thinned_inputs.csv.gz','wt',newline='') as f:
        w=csv.writer(f);w.writerow(['mode','seed','id',*genes,'lib','p']);w.writerows(ins)
    write('D2_seed_correlations.csv',['mode','seed','r_AD','r_Control','delta_r'],dr)
    write('D2_seed_B.csv',['mode','seed','gene','estimate','CI_low','CI_high','P','Holm2'],d2glm)
    for mode in ('D2a','D2b'):
        z=np.asarray([r[2:] for r in dr if r[0]==mode]);assert np.isfinite(z).all()
        for j,k in enumerate(('r_AD','r_Control','delta_r')):
            result(mode,k,np.median(z[:,j]),(float(z[:,j].min()),float(z[:,j].max())),valid=20)
    for gene in genes:
        vals=[r[3] for r in d2glm if r[2]==gene and r[3] is not None]
        if vals and len(vals)==len(C['thin_seeds']):
            result('D2b_B',gene,np.median(vals),(min(vals),max(vals)),valid=len(vals))
        else:
            result('D2b_B',gene,None,valid=len(vals))
    if not C['source']:
        for name in ['A_subclass_source','Control_subclass_source','Delta_r_subclass_source','B_subclass_source']:
            result(name,'skipped_Source_not_identifiable',None)
    write('sensitivity_summary.csv',['model','stat','estimate','CI_low_or_min','CI_high_or_max','P','Holm2','n','valid'],summary)
    write('design_diagnostics.csv',['model','n','columns','rank','condition','min_singular','estimable'],diag)
    write('bootstrap_draws.csv',['model','draw','r_AD','r_Control','delta_r'],boots)
    dumps('run_summary.json',dict(cap=cap,matched_pairs=len(pairs),caliper=C['caliper'],window=[len(aa),len(bb)],
        case_LOO_range=[min(t[3] for t in traj if t[1]=='AD'),max(t[3] for t in traj if t[1]=='AD')],
        matched_balance={k:[float((EC[aa,j].mean()-EC[bb,j].mean())),float((EC[a,j].mean()-EC[b,j].mean()))]
            for j,k in enumerate(('age','log_library','log_nuclei'))},source=C['source']))
    for p,h in hashes.items():assert sha(ROOT/p)==h,p
    print('PYTHON COMPLETE',cap,len(pairs),flush=True)
d2glm=[]
if __name__=='__main__':main()
