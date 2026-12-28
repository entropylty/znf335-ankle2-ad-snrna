#!/usr/bin/env python3
"""Read-only XLSX audit; Python 3.11+, numpy, scipy, openpyxl. See REPORT.md."""
import argparse, csv, hashlib, json, platform, re, warnings, zipfile
from collections import Counter, defaultdict
from contextlib import contextmanager
from pathlib import Path
import numpy as np
import openpyxl
import scipy
from scipy import stats

OUT=Path(__file__).resolve().parent
CANON=OUT.parents[1]/'research summary.md'
APP='AppNL-G-F'
GT={'WT':'WT','5xFAD':'5xFAD','APP NL-G-F':APP,'NLGF':APP}
RAW='19Batches_raw_uni_prot_R.xlsx'
META='SCTP_TMT18_Sample_information.xlsx'
LM='LCM_NEU_AS_MG_meta.xlsx'
LCM={'Neuron':('LCM_Neuron_proteomics_results.xlsx','S5.5'),
     'Microglia':('LCM_Microglia_proteomics_results.xlsx','S2.17'),
     'Astrocytes':('LCM_astrocytes_proteomics_results.xlsx','S3.8')}
TOKENS={'Ankle2':r'Ankle2|ANKL2_MOUSE|Q6P1H6|Q3UY52|Q9CTK6|Q3V1X7|Q8BRM7|Q3UQF6|Q6ZQ67|Kiaa0692|Lem4|D5Ertd585e|1110001J12Rik|ankyrin repeat and LEM domain[- ]containing protein 2',
        'Zfp335':r'Zfp335|Znf335|ZN335_MOUSE|A2A5K6|Q6P5F4|S4R2J0|V9GXG2|Q9H4Z2|Nif-?1|1810045J01Rik|zinc finger protein 335|NRC[- ]interacting factor 1'}
PAT={k:re.compile(r'(?<![A-Za-z0-9])(?:'+v+r')(?![A-Za-z0-9])',re.I) for k,v in TOKENS.items()}

def sha(p):
    with p.open('rb') as f: return dict(path=str(p.resolve()),bytes=p.stat().st_size,sha256=hashlib.file_digest(f,'sha256').hexdigest())

def jwrite(name,data):
    (OUT/name).write_text(json.dumps(data,ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf-8')

def cwrite(name,rows):
    assert rows,name
    with (OUT/name).open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.DictWriter(f,list(dict.fromkeys(k for r in rows for k in r))); w.writeheader(); w.writerows(rows)

@contextmanager
def wb(p):
    with p.open('rb') as f:
        w=openpyxl.load_workbook(f,read_only=True,data_only=True)
        try: yield w
        finally: w.close()

def header(p,s,i=3):
    with wb(p) as w: return tuple(str(x).strip() if x is not None else '' for x in next(w[s].iter_rows(min_row=i,max_row=i,values_only=True)))

def nv(x):
    return float(x) if type(x) in (int,float) and np.isfinite(x) else np.nan

def num(x): return float(x) if np.isfinite(x) else None

def matrix(rows,js): return np.array([[nv(r[j]) for j in js] for _,r in rows])

def scan(p,s,i,cols,scans,role,keep=False,key=None):
    rows=[]; found={k:[] for k in PAT}; n=0
    with wb(p) as w:
        for row,r in enumerate(w[s].iter_rows(min_row=i,values_only=True),i):
            if key is not None and r[key] is None: continue
            n+=1
            if keep: rows.append((row,r))
            txt='\x01'.join(str(r[j]) for j in (range(len(r)) if cols is None else cols) if isinstance(r[j],str))
            for k,pat in PAT.items():
                matches=list(dict.fromkeys(m.group() for m in pat.finditer(txt)))
                if matches: found[k].append((row,r,len(rows)-1,matches))
    scans.append(dict(role=role, file=p.name,path=str(p.resolve()),sheet=s,first_excel_row=i,rows_scanned=n,
        identity_columns='all' if cols is None else ';'.join(str(j+1) for j in cols),
        **{k+'_hits':len(v) for k,v in found.items()},
        **{k+'_excel_rows':';'.join(str(t[0]) for t in v) for k,v in found.items()},
        **{k+'_matches':json.dumps([[t[0],t[3]] for t in v],ensure_ascii=False) for k,v in found.items()}))
    return rows,found['Ankle2']

def asmat(d,n): return np.column_stack(list(d.values())) if d else np.empty((n,0))

def calc(a,b=None):
    na=np.isfinite(a).sum(1); nb=None if b is None else np.isfinite(b).sum(1)
    with np.errstate(invalid='ignore',divide='ignore'),warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning)
        d=np.nanmean(a,axis=1); va=np.nanvar(a,axis=1,ddof=1)/na
        if b is None: df=na-1.; se=np.sqrt(va); eligible=na>=2
        else:
            d-=np.nanmean(b,axis=1); vb=np.nanvar(b,axis=1,ddof=1)/nb; v=va+vb; se=np.sqrt(v)
            df=v**2/(va**2/(na-1)+vb**2/(nb-1)); eligible=(na>=2)&(nb>=2)
        ok=eligible & np.isfinite(se) & (se>0) & (df>0)
        p=np.full(len(a),np.nan); l=p.copy(); u=p.copy(); q=p.copy()
        p[ok]=2*stats.t.sf(np.abs(d[ok]/se[ok]),df[ok]); m=stats.t.ppf(.975,df[ok])*se[ok]; l[ok]=d[ok]-m; u[ok]=d[ok]+m
        inds=np.flatnonzero(ok); order=inds[np.argsort(p[inds],kind='stable')]
        q[order]=np.minimum(1,np.minimum.accumulate((p[order]*len(order)/np.arange(1,len(order)+1))[::-1])[::-1])
    return d,l,u,p,q,na,nb,ok,df

def mouse_values(x,meta,sel):
    ix=[j for j,m in enumerate(meta) if sel(m)]
    result={meta[j]['mouse']:x[:,j] for j in ix}; assert len(result)==len(ix)
    return result

class Audit:
    def __init__(self):
        self.scans=[]; self.summary=[]; self.design=[]; self.families={}; self.samples=[]; self.values=[]; self.author_rows=[]; self.checks={}

    def run(self,ds,ct,age,contrast,method,sht,ids,an,left,right=None):
        if right is not None: assert not set(left)&set(right)
        a=asmat(left,len(ids)); b=None if right is None else asmat(right,len(ids)); d,l,u,p,q,na,nb,ok,df=calc(a,b)
        ident=f'{ds}|{ct}|{age}M|{contrast}|{method}'; assert ident not in self.families
        seen=int((na>0).sum()) if nb is None else int(((na+nb)>0).sum())
        self.families[ident]=dict(matrix_rows=len(ids),rows_with_comparison_observation=seen,bh_n=int(ok.sum()),fdr_lt_005=int((q<.05).sum()),source_sheet=sht)
        self.tests.writerows((ident,*ids[k],int(na[k]),'' if nb is None else int(nb[k]),d[k],p[k],q[k]) for k in np.flatnonzero(ok))
        for row,_,k,_ in an:
            assert ids[k][0]==row
            if ok[k]:
                va=a[k,np.isfinite(a[k])]; vb=b[k,np.isfinite(b[k])] if b is not None else None
                fit=stats.ttest_1samp(va,0) if vb is None else stats.ttest_ind(va,vb,equal_var=False)
                ci=fit.confidence_interval()
                np.testing.assert_allclose([p[k],l[k],u[k]],[fit.pvalue,ci.low,ci.high],rtol=1e-10,atol=1e-13)
                np.testing.assert_allclose(q[ok],stats.false_discovery_control(p[ok]),rtol=1e-12)
            status='tested' if ok[k] else ('insufficient_quantified_mice' if na[k]<2 or (nb is not None and nb[k]<2) else 'undefined_variance')
            lid=';'.join(m for j,m in enumerate(left) if np.isfinite(a[k,j])); rid=lid if right is None else ';'.join(m for j,m in enumerate(right) if np.isfinite(b[k,j]))
            self.summary.append(dict(record_type='recomputed',dataset=ds,cell_type=ct,age_months=age,contrast=contrast,method=method,
              source_sheet=sht,source_excel_row=row,accession=ids[k][1],status=status,n_left_design=len(left),n_right_design=len(left) if right is None else len(right),
              n_left=int(na[k]),n_right=int(na[k] if nb is None else nb[k]),n_pairs=int(na[k]) if nb is None else None,left_mouse_ids=lid,right_mouse_ids=rid,
              log2FC=num(d[k]),CI95_low=num(l[k]),CI95_high=num(u[k]),P=num(p[k]),BH_FDR=num(q[k]),BH_n=int(ok.sum()),
              family_id=ident,observed_family_rows=seen,matrix_protein_rows=len(ids),df=num(df[k]) if ok[k] else None))

    def author(self,ct,age,contrast,p,s,e,fc=None,pv=None,q=None,z=None,scope=None,flag=None):
        self.summary.append(dict(record_type='author',dataset='publisher',cell_type=ct,age_months=age,contrast=contrast,source_file=p.name,
          source_sheet=s,source_excel_row=e[0] if e else None,status='row_present' if e else 'no_Ankle2_row',log2FC=fc,P=pv,BH_FDR=q,
          author_effect_z=z,author_P_FDR_scope=scope,author_flag=flag))

    def value(self,p,s,row,sid,m,v,scale):
        self.values.append(dict(source_file=p.name,source_sheet=s,excel_row=row,sample_id=sid,cell_type=m['cell'],age_months=m['age'],
           genotype=m.get('genotype'),mouse_id=m.get('mouse'),region=m.get('region'),treatment=m.get('treatment'),source_value=v,scale=scale))

def design(ds,ct,age,g,r,meta,mat,**kw):
    def mids(x): return sorted({m['mouse'] for m in x if m.get('mouse')})
    a,b=mids(meta),mids(mat)
    return dict(dataset=ds,cell_type=ct,age_months=age,genotype=g,region=r,metadata_samples=len(meta),matrix_samples=len(mat),
                independent_mice_meta=len(a) if a or not meta else None,independent_mice_matrix=len(b) if b or not mat else None,
                mice_meta=';'.join(a),mice_matrix=';'.join(b),
                male_matrix_mice=len({m['mouse'] for m in mat if m.get('mouse') and m['sex']=='M'}) if b else None,
                female_matrix_mice=len({m['mouse'] for m in mat if m.get('mouse') and m['sex']=='F'}) if b else None,**kw)

def tmt_meta(p):
    result=[]
    with wb(p) as w:
        for i,r in enumerate(w['S1.2'].iter_rows(min_row=4,values_only=True),4):
            _,mouse,batch,gt,sex,a,ct,c,raw,frac=r
            bi,ch=batch.split('_'); age={1:16,2:8,3:4,4:12}[int(bi[-1])]
            tx=('nonAAV' if c.startswith('nonAAV') else 'AAV') if ct=='Neuron' else 'FACS'
            result.append(dict(mouse=mouse,metadata_id=batch,meta_row=i,age=age,actual_age=a,sex=sex,genotype=GT[gt],
              cell=ct,region='not_spatial',channel=ch,source_meta='SCTP:S1.2',condition=c,treatment=tx,raw_file_basename=raw))
    assert len(result)==288
    return result

def s14_key(m):
    if m['treatment']=='nonAAV': return '12M_Neuron_nonAAV_WT'+m['condition'][-1]
    gt={'WT':'WT',APP:'NLGF','5xFAD':'FAD'}[m['genotype']]
    return f"{m['age']}M_{m['cell']}_{'AAV_' if m['treatment']=='AAV' else ''}{gt}{re.search(r'[0-9]+$',m['condition']).group()}"

def tmt_stats(a,x,md,ds,ct,age,s,ids,an):
    if ct=='Neuron':
        groups=[('AAV_5xFAD_vs_AAV_WT',lambda m:m['treatment']=='AAV' and m['genotype']=='5xFAD',lambda m:m['treatment']=='AAV' and m['genotype']=='WT'),
                ('AAV_vs_nonAAV',lambda m:m['treatment']=='AAV',lambda m:m['treatment']=='nonAAV')]
    else:
        groups=[(g+'_vs_WT',lambda m,g=g:m['genotype']==g,lambda m:m['genotype']=='WT') for g in ('5xFAD',APP)]
    for lab,l,r in groups: a.run(ds,ct,age,lab,'Welch_mouse',s,ids,an,mouse_values(x,md,l),mouse_values(x,md,r))

def run_tmt(a,scratch,pub):
    md=tmt_meta(scratch/META); key={(m['cell'],m['age'],m['channel']):m for m in md}; assert len(key)==288
    with wb(pub) as w:
        pub_rows=list(w['S1.2'].iter_rows(min_row=4,values_only=True)); assert len(pub_rows)==len(md)
        for r,m in zip(pub_rows,md):
            assert (r[1],r[2],GT[r[3]],r[4],r[6])==(m['mouse'],m['metadata_id'],m['genotype'],m['sex'],m['cell']),(r,m)
            m['publisher_age_label']=r[5]; m['publisher_condition']=r[7]
        a.checks['S1.2_release_vs_repository']='288 rows match MouseID, channel, genotype, sex, cell. Publisher age/condition and exact repository ages retained separately.'
        y=[]
        for j,r in enumerate(w['S1.3'].iter_rows(min_row=5,values_only=True),5):
            if isinstance(r[1],str) and isinstance(r[12],(int,float)) and r[12]>0:
                y.append(dict(excel_row=j,mouse=r[1],genotype=r[2],sex=r[3],nominal_age=r[4],negative_sort_yield=r[12]))
        if y: cwrite('NegativeCell_sort_yield_evidence.csv',y)
        a.checks['NegativeCell_sort_yield_records_not_channel_keys']=len(y)
    a.checks['FACS_age_unique_mice']={age:len({m['mouse'] for m in md if m['age']==age}) for age in (4,8,12,16)}
    a.checks['FACS_age_shared_mice_by_cell']={age:len({frozenset(m['mouse'] for m in md if m['age']==age and m['cell']==ct) for ct in ('MG1','MG2','MG3','AS','OPC')})==1 for age in (4,8,16)}
    p=scratch/RAW; s='combined_raw_uni_prot_R'; h=header(p,s,61); ss={}
    with wb(p) as w:
        for r in w[s].iter_rows(min_row=2,max_row=20,max_col=1,values_only=True):
            m=re.fullmatch(r'input_path_(batch\d+)\s*=\s*(\S+)',r[0]); assert m; ss[m[1]]=m[2]
    raw,an=scan(p,s,62,[0,1,2,3],a.scans,'repository_all_19_raw_batches',True,0)
    assert len(raw)==16651 and len(an)==1; row,r,k,_=an[0]; ids=[(j,x[1],x[3]) for j,x in raw]
    counts=Counter(x[1] for _,x in raw); ix={x[1]:j for j,(_,x) in enumerate(raw) if counts[x[1]]==1}; batch_matrices={}
    for batch,name in ss.items():
        age,ct=(12,'Neuron') if name=='Neuron' else (int(name.split('_')[0][:-1]),name.split('_')[1])
        js=[j for j,x in enumerate(h) if x.startswith(batch+'_sig')]; assert len(js)==18
        x=matrix(raw,js); x[x<=0]=np.nan; ns=np.isfinite(x[k])
        m=[]
        for j,c in enumerate(js):
            ch=h[c].split('_sig')[1]
            m0=key.get((ct,age,ch),dict(age=age,cell=ct,channel=ch,mouse=None,genotype=None,source_meta='not linked in S1.2',region='not_spatial'))
            m.append(m0); a.samples.append(dict(dataset='TMT_raw',matrix_sample=h[c],batch=batch,raw_batch_name=name,matrix_present=True,
                  analysis_eligible=ct!='NegativeCell' and (ct,age)!=('OPC',4),**m0)); a.value(p,s,row,h[c],m0,r[c],'TMT raw reporter')
        a.summary.append(dict(record_type='detection',dataset='TMT_raw',cell_type=ct,age_months=age,batch=batch,raw_batch_name=name,
            source_file=p.name,source_sheet=s,source_excel_row=row,protein_group=r[0],accession=r[1],gene=r[3],author_batch_marker=r[h.index(batch)],
            channels_total=18,channels_quantified=int(ns.sum()),status='reported_in_batch' if r[h.index(batch)]==batch else 'not_reported_in_batch',
            **{q:r[h.index(f'{batch}_{q}')] for q in ('PSMs','TotalPeptides','UniquePeptides','Coverage')}))
        if ct=='NegativeCell':
            a.design.append(design('TMT_raw',ct,age,'unknown','not_spatial',[],m,batch=batch,
               note='18 channels; true independent n and channel-level genotype/IDs unavailable in S1.2; sorting yields are not a channel map.'))
            continue
        qc=(ct,age)!=('OPC',4)
        for g,t in sorted({(v['genotype'],v['treatment']) for v in m}):
            sel=[v for v in m if v['genotype']==g and v['treatment']==t]
            a.design.append(design('FACS_PL',ct,age,g,'not_spatial',sel,sel,batch=batch,treatment=t,analysis_eligible_mice=len(sel) if qc else 0,
                  Ankle2_quantified_channels=sum(bool(ns[j]) for j,v in enumerate(m) if v in sel),
                  note='' if qc else 'Author excluded 4M OPC for instrument QC. Detection only.'))
        if qc:
            log=np.log2(x); batch_matrices[(age,ct)]=(m,log)
            tmt_stats(a,log-np.nanmedian(log,axis=0),m,'TMT_raw_median_sensitivity',ct,age,s,ids,an)
    print('Finished 19-batch full scan and raw sensitivity',flush=True)
    p=pub; s='S1.4'; h=header(p,s); cols=[j for j,v in enumerate(h) if re.match(r'\d+M_',v)]
    rows,an=scan(p,s,4,[1,2,3],a.scans,'publisher_normalized_TMT',True,1); assert len(rows)==13411 and len(an)==1
    row,r,k,_=an[0]; ids=[(i,z[1],z[3]) for i,z in rows]
    assert len(cols)==270 and {s14_key(m) for m in md if (m['cell'],m['age'])!=('OPC',4)}=={h[j] for j in cols}
    pairs=[(j,ix[z[1]]) for j,(_,z) in enumerate(rows) if z[1] in ix and str(z[1]).startswith('sp|') and z[3]!='APP']
    kp,kr=np.array(pairs).T
    for (age,ct),(m,log) in batch_matrices.items():
        js=[h.index(s14_key(v)) for v in m]; x=matrix(rows,js)
        l=log[kr]; v=x[kp]; valid=np.isfinite(l).all(1)&np.isfinite(v).all(1); l=l[valid]; v=v[valid]
        l-=l.mean(1,keepdims=True); v-=v.mean(1,keepdims=True)
        cor=np.corrcoef(l.T,v.T)[:18,18:]; failed=[m[j]['channel'] for j in range(18) if np.argmax(cor[:,j])!=j]
        a.checks[f'S1.4_raw_channel_check_{age}M_{ct}']=dict(n_complete=int(valid.sum()),min_matched_channel_r=float(cor.diagonal().min()),not_top_by_r=failed)
        # Cross-channel provenance check: flag any non-top diagnostic; author contrast FC agreement also checked later.
        for j,m0 in zip(js,m):
            a.samples.append(dict(dataset='TMT_publisher_S1.4',matrix_sample=h[j],matrix_present=True,analysis_eligible=True,**m0))
            a.value(p,s,row,h[j],m0,r[j],'author normalized log2')
        a.summary.append(dict(record_type='detection',dataset='TMT_publisher_S1.4',cell_type=ct,age_months=age,source_file=p.name,
          source_sheet=s,source_excel_row=row,accession=r[1],gene=r[3],channels_total=18,channels_quantified=int(np.isfinite(x[k]).sum()),
          status='quantified' if np.isfinite(x[k]).any() else 'no_nonmissing_values'))
        tmt_stats(a,x,m,'TMT_publisher_S1.4',ct,age,s,ids,an)
    print('Finished published S1.4 full scan and animal-level analysis',flush=True)

def lcm_meta(p):
    out=[]
    with wb(p) as w:
        for i,r in enumerate(w.active.iter_rows(min_row=2,values_only=True),2):
            sid,mouse,region,g,ct,actual,age,sex=r; gt=GT[g.split('_')[0]]
            reg='WT' if gt=='WT' else {'distal':'PD','Proximity':'PP'}[region.split('_')[-1]]
            out.append(dict(mouse=mouse,metadata_id=sid,meta_row=i,age=int(age.split('-')[0]),actual_age=actual,sex=sex,genotype=gt,cell=ct,region=reg,source_meta='LCM metadata:Sheet1'))
    assert len(out)==99
    return out

def run_lcm(a,scratch,pub):
    meta=lcm_meta(scratch/LM); global_id=defaultdict(set)
    for m in meta: global_id[m['mouse']].add((m['genotype'],m['age'],m['actual_age'],m['sex']))
    a.checks['LCM_metadata_same_string_cross_cohort_conflicts']={k:sorted(v) for k,v in global_id.items() if len(v)>1}
    for ct,(name,s) in LCM.items():
        p=scratch/name; h=header(p,s); md=[m for m in meta if m['cell']==ct]
        dic={re.sub(r'^KI_', 'NLGF_',m['metadata_id']):m for m in md}; assert len(dic)==len(md)
        cols=[j for j,k in enumerate(h) if k in dic]; used=[dic[h[j]] for j in cols]; matched={h[j] for j in cols}
        assert len(used)==(52 if ct=='Neuron' else 17)
        assert all(k in dic or not re.match(r'(?:(?:WT|NLGF|FAD)_[48]month_|(?:MG|AS)_(?:PP|PD|WT)_)',k) for k in h)
        for sid,m in dic.items(): a.samples.append(dict(dataset='LCM_repository',matrix_sample=sid if sid in matched else None,
             matrix_present=sid in matched,analysis_eligible=sid in matched,**m))
        rows,an=scan(p,s,4,[j for j,k in enumerate(h) if k.startswith('PG.') or k=='Gene'],a.scans,'repository_LCM_protein_matrix',True,h.index('PG.ProteinAccessions'))
        assert len(an)==1; i,r,k,_=an[0]; x=matrix(rows,cols); ids=[(j,t[h.index('PG.ProteinAccessions')],t[h.index('Gene')]) for j,t in rows]
        support=dict(record_type='detection',dataset='LCM_repository',cell_type=ct,source_file=p.name,source_sheet=s,source_excel_row=i,
         accession=ids[k][1],gene=ids[k][2],status='protein_group_detected',channels_total=len(cols),channels_quantified=int(np.isfinite(x[k]).sum()),
         support_note='Peptide count, unique peptide count, PSM and coverage fields not present.')
        a.summary.append(support)
        for col,m in zip(cols,used): a.value(p,s,i,h[col],m,r[col],'LCM normalized log2')
        for age in sorted({m['age'] for m in md}):
            def vals(g,r0): return mouse_values(x,used,lambda m:m['age']==age and m['genotype']==g and m['region']==r0)
            wt=vals('WT','WT')
            for g in sorted({m['genotype'] for m in md if m['age']==age}):
                m0=[m for m in md if m['age']==age and m['genotype']==g]; m1=[m for m in used if m['age']==age and m['genotype']==g]
                for region in sorted({m['region'] for m in m0}):
                    v=vals(g,region); a.design.append(design('LCM_repository',ct,age,g,region,[m for m in m0 if m['region']==region],
                     [m for m in m1 if m['region']==region],Ankle2_quantified_mice=sum(int(np.isfinite(b[k])) for b in v.values())))
                if g=='WT': continue
                P=vals(g,'PP'); D=vals(g,'PD'); pairs=sorted(set(P)&set(D)); union=sorted(set(P)|set(D)); absence=np.full(len(x),np.nan)
                pairmeta={m['mouse'] for m in m0 if m['region']=='PP'}&{m['mouse'] for m in m0 if m['region']=='PD'}
                a.design.append(design('LCM_repository',ct,age,g,'PP_or_PD',m0,m1,pairs_meta=len(pairmeta),pairs_matrix=len(pairs),
                 paired_mouse_ids=';'.join(pairs),PP_only_mouse_ids=';'.join(sorted(set(P)-set(D))),PD_only_mouse_ids=';'.join(sorted(set(D)-set(P))),
                 Ankle2_quantified_mice=sum(int(np.isfinite(P.get(j,absence)[k]) or np.isfinite(D.get(j,absence)[k])) for j in union),
                 Ankle2_quantified_pairs=sum(int(np.isfinite(P[j][k]) and np.isfinite(D[j][k])) for j in pairs),note='MouseID union, not number of samples.'))
                for reg,v in [('PP',P),('PD',D)]: a.run('LCM_repository',ct,age,f'{g}_{reg}_vs_WT','Welch_mouse',s,ids,an,v,wt)
                a.run('LCM_repository',ct,age,f'{g}_PP_vs_PD','paired_t_mouse',s,ids,an,{j:P[j]-D[j] for j in pairs})
                a.run('LCM_repository',ct,age,f'{g}_PP_PD_mean_vs_WT','Welch_mouse_complete_both_regions',s,ids,an,{j:(P[j]+D[j])/2 for j in pairs},wt)
                avail={}
                for j in union:
                    vv=P.get(j,absence); dd=D.get(j,absence); n=np.isfinite(vv).astype(int)+np.isfinite(dd).astype(int)
                    avail[j]=np.divide(np.nan_to_num(vv)+np.nan_to_num(dd),n,out=absence.copy(),where=n>0)
                a.run('LCM_repository',ct,age,f'{g}_PP_PD_mean_vs_WT','Welch_mouse_available_regions',s,ids,an,avail,wt)
        pp=pub[{'Microglia':3,'Astrocytes':4,'Neuron':6}[ct]]; hh=header(pp,s); acc=hh.index('PG.ProteinAccessions')
        _,an2=scan(pp,s,4,[j for j,k0 in enumerate(hh) if k0.startswith('PG.') or k0=='Gene'],a.scans,'publisher_LCM_protein_matrix',key=acc)
        assert len(an2)==1; e=an2[0]; v=e[1]; df=dict(zip(hh,v)); local=dict(zip(h,r))
        pub_sample_cols=range(5,57) if ct=='Neuron' else range(6,23)
        np.testing.assert_allclose(np.sort([nv(v[j]) for j in pub_sample_cols]),np.sort(x[k]),rtol=0,atol=1e-10,equal_nan=True)
        a.checks['published_vs_repository_Ankle2_LCM_value_multiset_'+ct]=True
        a.author_rows.append(dict(file=pp.name,sheet=s,excel_row=e[0],fields={k0:v0 for k0,v0 in df.items() if k0}))
        if ct=='Microglia':
            for cc in ('PP_vs_WT','PD_vs_WT','PP_vs_PD'):
                pref={'PP_vs_WT':'MGP_vs_MGWT','PD_vs_WT':'MGD_vs_MGWT','PP_vs_PD':'MGP_vs_MGD'}[cc]
                fields=[cc+'_log2FC','P.Value','FDR',cc+'_log2FC_zscore']; vals_pub=[df[k0.replace(cc,pref)] for k0 in fields]
                assert vals_pub==[local[k0] for k0 in fields]
                a.author(ct,8,'5xFAD_'+cc,pp,s,e,*vals_pub,scope='omnibus limma ANOVA WT/PP/PD; not pairwise')
        if ct=='Astrocytes':
            fields=['FAD_vs_WT_log2FC','P.Value','FDR','FAD_vs_WT_log2FC_zscore','DAP']; assert all(df[k0]==local[k0] for k0 in fields)
            a.author(ct,8,'5xFAD_PP_PD_pooled_vs_WT',pp,s,e,*[df[k0] for k0 in fields[:-1]],scope='limma; detection-only DAP exception',flag=df['DAP'])
    print('Finished LCM models and cross-version source comparisons',flush=True)

def author_more(a,pub,mmc9):
    sheets=[(3,'S2.1','MG1',(4,8,16),3),(3,'S2.2','MG2',(4,8,16),3),(3,'S2.3','MG3',(4,8,16),3),
            (4,'S3.1','AS',(4,8,16),3),(5,'S4.1','OPC',(8,16),3),(6,'S5.6','Neuron',(4,8),4)]
    for z,s,ct,ages,base in sheets:
        p=pub[z]; _,an=scan(p,s,5,list(range(1,base+1)),a.scans,'publisher_DAP_table'); assert len(an)<=1
        e=an[0] if an else None; r=e[1] if e else None
        if e: a.author_rows.append(dict(file=p.name,sheet=s,excel_row=e[0],column_values_1_based=list(r)))
        for i,age in enumerate(ages):
            j=base+1+i*6
            for q,g in enumerate((APP,'5xFAD')):
                lab=g+'_vs_WT'; v=[r[j+q],r[j+4],r[j+5],r[j+2+q]] if r else [None]*4
                a.author(ct,age,lab,p,s,e,*v,scope='within-age limma ANOVA omnibus; not pairwise' if r else None)
                if r and z!=6 and isinstance(v[0],(int,float)):
                    match=next(x for x in a.summary if x['record_type']=='recomputed' and x['dataset']=='TMT_publisher_S1.4' and
                               x['cell_type']==ct and x['age_months']==age and x['contrast']==lab)
                    np.testing.assert_allclose(v[0],match['log2FC'],atol=1e-10)
    a.checks['published_FACS_Ankle2_log2FC_match_normalized_group_means']=True
    p=pub[6]; s='S5.1'; _,an=scan(p,s,5,[1,2,3],a.scans,'publisher_DAP_table'); assert len(an)==1
    e=an[0]; r=e[1]; a.author_rows.append(dict(file=p.name,sheet=s,excel_row=e[0],column_values_1_based=list(r)))
    a.author('Neuron',12,'AAV_vs_nonAAV',p,s,e,r[4],r[5],r[6],scope='limma moderated pairwise t')
    a.author('Neuron',12,'AAV_5xFAD_vs_AAV_WT',p,s,e,r[7],r[9],r[10],r[8],scope='limma moderated pairwise t')
    s='S5.8'; _,an=scan(p,s,5,[1],a.scans,'publisher_selected_integration'); assert len(an)==1
    e=an[0]; r=e[1]; a.author_rows.append(dict(file=p.name,sheet=s,excel_row=e[0],fields={k:v for k,v in zip(header(p,s)[:13],r) if k}))
    for j,(age,g) in enumerate(((4,'5xFAD'),(4,APP),(8,'5xFAD'),(8,APP)),4):
        a.author('Neuron',age,g+'_vs_WT',p,s,e,pv=r[j],scope='author pairwise P in selected integration; no pairwise FDR supplied here')
    a.author('Neuron',None,'Fisher_five_contrasts_selected',p,s,e,pv=r[9],q=r[10],scope='selected integration; same-study contrasts not independent replication',
             flag=f'AAV_DAP={r[2]}; LCM_DAP={r[3]}; {r[11]}')
    for p,s,i,ix in [(pub[2],'S1.5',6,[1,2,3,4,5]),(pub[2],'S1.7',4,[1,2,3]),(pub[6],'S5.2',5,[1,2,3,4]),(pub[6],'S5.7',5,[1,2,3,4])]:
        _,an=scan(p,s,i,ix,a.scans,'publisher_protein_annotation_or_DAP_subset')
        for e in an: a.author_rows.append(dict(file=p.name,sheet=s,excel_row=e[0],column_values_1_based=list(e[1])))
    for i in range(2,7):
        s=f'S8.{i}'; cols=None if i in (5,6) else list(range(1,6))
        _,an=scan(mmc9,s,4,cols,a.scans,'Ptn_only_not_proteome' if i==5 else 'publisher_cross_omics_or_spatial_subset')
        if i in (2,3): assert not an
        if i==6:
            assert len(an)==1; e=an[0]; d={k:v for k,v in zip(header(mmc9,s),e[1]) if k}
            assert d['Gene']=='Ankle2' and d['FACS/PL_DAPs']=='NONDAP' and round(d['PPS'],4)==-.3019
            mg=next(r for r in a.summary if r['record_type']=='author' and r['source_sheet']=='S2.17' and r['contrast']=='5xFAD_PP_vs_PD')
            assert round(d['LCM_MGP_vs_MGD_log2FC'],4)==round(mg['log2FC'],4)==.3368
            cwrite('mmc9_Ankle2_S8_6.csv',[dict(file=mmc9.name,source_sheet=s,excel_row=e[0],**d)])

def main():
    ps=argparse.ArgumentParser(description=__doc__)
    ps.add_argument('--scratch',type=Path,default=Path(r'C:\Users\Administrator\.gemini\antigravity\brain\b372d835-f940-4dda-9c7f-23df14c0627c\scratch'))
    ps.add_argument('--mmc9',type=Path,default=Path(r'D:\Downloads\1-s2.0-S0896627326008159-mmc9.xlsx'))
    args=ps.parse_args(); scratch=args.scratch
    pub={k:OUT/'author_supplements'/f'mmc{k}.xlsx' for k in range(2,7)}
    sources=[scratch/x for x in (RAW,META,LM,*[v[0] for v in LCM.values()])]+[args.mmc9,*pub.values()]
    xml=scratch/'pmc13778478.xml'
    prior=sha(CANON) if CANON.is_file() else None; hashes=[sha(p) for p in sources]
    for p in sources:
        with zipfile.ZipFile(p) as z: assert z.testzip() is None and 'xl/workbook.xml' in z.namelist(),p
    jwrite('input_hashes.json',dict(algorithm='SHA-256',inputs=hashes,context_article_xml=sha(xml) if xml.is_file() else None,canonical_log_read_only=prior,
            validation='Local fingerprints plus XLSX ZIP CRC; no external SHA dependency.',
            versions=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,openpyxl=openpyxl.__version__)))
    print('Input SHA-256 and XLSX CRC verified',flush=True)
    a=Audit()
    with (OUT/'protein_family_tests.csv').open('w',encoding='utf-8-sig',newline='') as f:
        a.tests=csv.writer(f); a.tests.writerow(('family_id','excel_row','accession','gene','n_left','n_right','log2FC','P','BH_FDR'))
        run_lcm(a,scratch,pub); run_tmt(a,scratch,pub[2])
    author_more(a,pub,args.mmc9)
    assert all(r['Zfp335_hits']==0 for r in a.scans),[r for r in a.scans if r['Zfp335_hits']]
    a.checks['input_before_after_sha256_identical']=hashes==[sha(p) for p in sources]; assert a.checks['input_before_after_sha256_identical']
    a.checks['canonical_log_sha256_unchanged']=prior==(sha(CANON) if CANON.is_file() else None); assert a.checks['canonical_log_sha256_unchanged']
    for name,data in [('sample_design_summary',a.design),('sample_manifest',a.samples),('Ankle2_proteome_summary',a.summary),('Ankle2_source_values',a.values),('detection_scan',a.scans)]:
        cwrite(name+'.csv',data)
    for name,data in [('author_Ankle2_exact_rows',a.author_rows),('statistical_families',a.families),('verification_checks',a.checks)]: jwrite(name+'.json',data)
    print(f'Finished {len(a.scans)} sheet scans and {len(a.families)} families; {len(a.summary)} summary rows.',flush=True)

if __name__=='__main__': main()




