"""Mouse-level sensitivity plus conservative cage-level bounds for the two published panels."""
from pathlib import Path
from argparse import ArgumentParser
import hashlib, json
import numpy as np
import pandas as pd
import openpyxl
from scipy import stats,integrate
import scipy

def analysis(source, out):
    rows=[]
    if source is not None:
        book=openpyxl.load_workbook(source,read_only=True,data_only=True)
        for tab,endpoint in [('Fig. 4a','GTT'),('Fig. 4b','PTT')]:
            table=list(book[tab].values)
            head=table[0]
            time_cols=[(i,float(t)) for i,t in enumerate(head) if isinstance(t,(int,float))]
            for i,row in enumerate(table[1:],2):
                if row[1] not in ('V','R','D'): continue
                for col,t in time_cols:
                    rows.append((endpoint,i,row[1],t,row[col],row[head.index('AUC')]))
        book.close()
        frame=pd.DataFrame(rows,columns=['endpoint','source_row','arm','minute','glucose','published_auc'])
        frame.to_csv(out/'trajectories.tsv',sep='\t',index=False)
    else:
        frame=pd.read_csv(out/'trajectories.tsv',sep='\t')
    result={}
    by_mouse=[]
    for key,group in frame.groupby(['endpoint','source_row','arm']):
        group=group.sort_values('minute')
        assert len(group)==group.minute.nunique() and group.minute.min()==0 and group.minute.max()==120
        assert group.glucose.notna().all() and group.published_auc.nunique()==1
        calc=integrate.trapezoid(group.glucose,x=group.minute)
        by_mouse.append((*key,calc,group.published_auc.iloc[0]))
    auc=pd.DataFrame(by_mouse,columns=['endpoint','source_row','arm','auc','reported'])
    auc.to_csv(out/'per_mouse.tsv',sep='\t',index=False)
    for name,data in auc.groupby('endpoint'):
        sets={k:g.auc.to_numpy() for k,g in data.groupby('arm')}
        d=sets['D'];r=sets['R']
        assert [len(sets[k]) for k in 'VRD']==[18,18,9]
        delta=d.mean()-r.mean()
        def student(x,y,axis=-1):
            return (x.mean(axis=axis)-y.mean(axis=axis))/np.sqrt(x.var(axis=axis,ddof=1)/x.shape[axis]+y.var(axis=axis,ddof=1)/y.shape[axis])
        t=stats.ttest_ind(d,r,equal_var=False)
        perm=stats.permutation_test((d,r),student,vectorized=True,batch=1000,n_resamples=99999,alternative='two-sided',random_state=271828)
        # For any partition into groups of three, the most separated cage means
        # are achieved by grouping adjacent order statistics (rearrangement).
        v,w=[np.var(np.sort(x).reshape(-1,3).mean(axis=1),ddof=1) for x in [d,r]]
        k,l=len(d)//3,len(r)//3
        conservative_se=np.sqrt(v/k+w/l)
        df_lower=min(k-1,l-1)
        worst_t=abs(delta)/conservative_se
        radius=stats.t.ppf(.975,df_lower)*conservative_se
        n_equal=k+l-2
        se_equal=np.sqrt(((k-1)*v+(l-1)*w)/n_equal*(1/k+1/l))
        loo=[np.delete(d,i).mean()-r.mean() for i in range(len(d))]+[d.mean()-np.delete(r,i).mean() for i in range(len(r))]
        result[name]=dict(group_stats={k:dict(n=len(x),mean=x.mean(),sd=x.std(ddof=1)) for k,x in sets.items()},delta=delta,
          relative=delta/r.mean(),mouse_welch_p=t.pvalue,mouse_ci=list(t.confidence_interval()),mouse_permutation_p=perm.pvalue,loo_interval=[min(loo),max(loo)],
          max_source_auc_error=float(np.abs(data.auc-data.reported).max()),cages=[k,l],worst_se=conservative_se,
          cage_conservative_welch_p_bound=min(1,2*stats.t.sf(worst_t,df_lower)),cage_95_envelope=[delta-radius,delta+radius],
          equal_variance_cage_p_bound=2*stats.t.sf(abs(delta/se_equal),n_equal))
    def holm(field):
        ordered=sorted(result,key=lambda x:result[x][field]);prev=0.
        for i,key in enumerate(ordered):
            prev=max(prev,min(1,(len(ordered)-i)*result[key][field])); result[key][field+'_holm']=prev
    for field in ['mouse_welch_p','cage_conservative_welch_p_bound','equal_variance_cage_p_bound']: holm(field)
    result['software']={'numpy':np.__version__,'pandas':pd.__version__,'scipy':scipy.__version__}
    (out/'results.json').write_text(json.dumps(result,indent=2))
    print(json.dumps(result,indent=1))

if __name__=='__main__':
    a=ArgumentParser();a.add_argument('--workbook',type=Path);args=a.parse_args()
    analysis(args.workbook,Path(__file__).resolve().parent)

