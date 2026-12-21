"""按相同的赛道里程逐点检查浙江的圈时差。只使用四种网格共有的原节点。"""
from pathlib import Path
from collections import defaultdict
from check_cases import read,digest,base
import csv,json,numpy as np

def low_length(x,u,threshold):
    """两路线性控制均在给定幅值内的里程，精确求出每格两个不等式的交区间。"""
    lo=np.zeros(len(x)-1)
    hi=lo+1
    for v in u:
        l=v[:-1]
        slope=np.diff(v)
        flat=slope==0
        t=np.divide(threshold-l,slope,out=np.zeros_like(l),where=~flat)
        hi=np.where(slope>0,np.minimum(hi,t),hi)
        lo=np.where(slope<0,np.maximum(lo,t),lo)
        hi[flat & (l>threshold)]=0
    return float(np.dot(np.diff(x),np.maximum(0,hi-lo)))

def emit(out,rows,build):
    if build:
        with out.open('w',newline='',encoding='utf8') as h:
            w=csv.DictWriter(h,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    else:
        for obs,pred in zip(read(out),rows,strict=True):
            assert set(obs)==set(pred)
            for k,v in pred.items():
                if isinstance(v,str):assert v==obs[k]
                else:assert abs(float(v)-float(obs[k]))<2.e-8,(k,v,obs[k])

def compute(root=base,build=False,preview=None):
    ext=preview or root
    stats={}
    for s in read(root/'results/surface_transfer.csv'):
        if s['surface']=='dry' and s['circuit']=='zhejiang' and s['strategy'] in ('constant_dry','fitted_dry'):
            stats[s['trajectory_id']]=s['strategy']
    assert len(stats)==2
    records=[(3.,stats[r['trajectory_id']],r,root) for r in read(root/'trajectories/index.csv') if r['trajectory_id'] in stats]
    records.extend((float(r['spacing_m']),r['method'],r,ext) for r in read(ext/'additional/index.csv') if r['study']=='mesh')
    assert len(records)==(6 if preview else 8)
    scales=np.array(json.loads((root/'diagnostics/pedal_scales.json').read_text('utf8')))
    audit=defaultdict(dict);controls=[];out=ext/'diagnostics'
    for step,mode,q,folder in sorted(records):
        file=folder/q['file']
        assert digest(file)==q['sha256'] and q['circuit']=='zhejiang'
        with np.load(file,allow_pickle=False) as w:
            x,t,k,u=[w[n] for n in ['distance_m','time_s','curvature_per_m','control']]
        assert len(x)==int(3204/step)+1 and np.min(np.diff(t))>0 and abs(t[0])<1.e-10
        stride=(len(x)-1)//534
        assert len(t[::stride])==535 and abs(t[-1]-float(q['lap_time_s']))<1.e-8
        assert mode not in audit[step]
        audit[step][mode]=(x[::stride],k[::stride],t[::stride])
        vv=u[:2]*np.array([[1],[-1]])/scales[:,None]
        assert np.min(vv)>=-1.e-8
        for level in (.005,.01,.02):
            length=low_length(x,vv,level)
            controls.append(dict(spacing_m=step,method=mode,threshold=level,low_distance_m=length,percent=100*length/x[-1]))
    x,k,t=audit[3]['constant_dry']
    curves={};traces=[];report=[]
    for step in sorted(audit,reverse=True):
        for mode in ('constant_dry','fitted_dry'):
            y,o,n=audit[step][mode]
            np.testing.assert_allclose(y,x,atol=1.e-8,rtol=0)
            np.testing.assert_allclose(o,k,atol=1.e-8,rtol=0)
        a,b=[audit[step][mode][2] for mode in ('constant_dry','fitted_dry')]
        curves[step]=a-b
        traces.extend(dict(spacing_m=step,index=i,station_m=x[i],constant_s=a[i],surface_s=b[i],cumulative_gap_s=a[i]-b[i]) for i in range(535))
    for h,j in zip([6.,3.,1.5],[3.,1.5,1.]):
        if j not in curves:continue
        d=curves[h]-curves[j]
        i=int(np.argmax(abs(d)))
        report.append(dict(coarser_m=h,finer_m=j,shared_nodes=len(x),end_change_s=d[-1],
                    max_abs_change_s=abs(d[i]),station_of_max_m=x[i],rms_change_s=np.sqrt(np.mean(d*d))))
    for name,rows in [('mesh_cumulative',traces),('mesh_change',report),('mesh_low_demand',controls)]:
        emit(out/(name+'.csv'),rows,build)
    print('Common mesh nodes and lap pairs',len(x),len(curves))
    return report,controls

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without optimisation flags')
    compute()
