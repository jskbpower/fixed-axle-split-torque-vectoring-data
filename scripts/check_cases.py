"""根据公开轨迹复算时间、轮端扭矩、电机限制、前馈输出及解析踏板峰值。不调用求解器。"""
from pathlib import Path
from collections import Counter
import csv, hashlib, sys, json
import numpy as np
folder=Path(__file__).resolve().parent
base=folder.parent
def read(f):
    with f.open('r',encoding='utf-8-sig',newline='') as h:return list(csv.DictReader(h))
def digest(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()
def forecast(x,u,coeff):
    speed=x[0]
    demand=.65*u[0]
    def B(t):
        z=np.clip(t,0.,1.)
        return np.vstack(((1-z)**3,3*z*(1-z)**2,3*z*z*(1-z),z**3))
    phi=(.495/1.72)*speed**2*u[2]/(9.81*3.*(1.+(speed/50.)**2))
    phi/=1.+.495*u[0]/(.375*2503.*3.*.5*9.81)
    gain=(B(speed/70.)*(coeff@B(demand/6500.))).sum(axis=0)
    z=phi*gain
    a=.5*(z-1+np.sqrt((z+1)**2+1e-6))
    before=demand*.5*(a+1-np.sqrt((a-1)**2+1e-6))
    l,r=np.minimum(2500,250000./np.maximum(x[[7,8]],1.e-3))
    lo=np.maximum(-demand,demand-2.*l)
    hi=np.minimum(demand,2.*r-demand)
    assert np.max(lo-hi)<1.e-4
    return np.minimum(hi,np.maximum(lo,before)),before,gain

def integral(z):
    s,sc,x,xc,t,u=[z[k] for k in ('distance_m','collocation_distance_m','state','collocation_state','time_s','control')]
    ds=np.diff(s)
    assert np.all(ds>0) and len(sc)==3*(len(s)-1)
    assert xc.shape==(10,len(sc)) and x.shape==(10,len(s)) and u.shape==(5,len(s))
    assert np.max(abs(x[:9,0]-x[:9,-1]))<1.e-5
    tt=np.array([.5-np.sqrt(.15),.5,.5+np.sqrt(.15)])
    np.testing.assert_allclose(sc.reshape(-1,3),s[:-1,None]+ds[:,None]*tt,atol=1.e-8,rtol=0.)
    v,vy,_,n,psi=xc[:5]
    scale=(1.-z['collocation_curvature_per_m']*n)/(v*np.cos(psi)-vy*np.sin(psi))
    dt=ds*((scale.reshape(-1,3)*[5.,8.,5.]).sum(1)/18.)
    np.testing.assert_allclose(np.diff(t),dt,rtol=0.,atol=1.e-8)
    assert abs(t[0])<1e-9 and min(dt)>0
    uc=np.vstack([np.interp(sc,s,a) for a in u])
    return x,xc,u,uc,dt

def motor(x,u):
    T,delta=u[0],u[4]
    torques=np.vstack([.35*T,(.65*T-delta)/2,(.65*T+delta)/2])
    speed=np.vstack([.5*(x[5]+x[6]),x[7],x[8]])
    assert np.min(torques)>-1e-4 and np.max(torques)<2500.+1e-4
    assert np.max(torques*speed)<250000.+.01
    np.testing.assert_allclose(torques.sum(axis=0),T,atol=1.e-6,rtol=0.)
    return float(np.max(torques*speed))

def pedal(u,scales):
    a,b=u[0]/scales[0],-u[1]/scales[1]
    x,y=np.diff(a),np.diff(b)
    q=x*y
    h=a[:-1]*y+b[:-1]*x
    t=np.clip(np.divide(-.5*h,q,out=np.zeros_like(h),where=q<0.),0.,1.)
    return max(np.max(a*b),np.max((a[:-1]+t*x)*(b[:-1]+t*y)))

def execute(root=base):
    index={x['trajectory_id']:x for x in read(root/'trajectories/index.csv')}
    Q={x['trajectory_id']:x for x in read(root/'diagnostics/full_collocation.csv')}
    by=read(root/'results/surface_transfer.csv')
    assert len(index)==len(Q)==len(by)==70 and set(index)==set(Q)==set(x['trajectory_id'] for x in by)
    assert Counter((r['surface'],r['strategy']) for r in by)==Counter({(s,m):7 for s in ('dry','wet') for m in ['equal','free','fitted_dry','fitted_wet','constant_dry','constant_wet'] if s=='wet' or not m.endswith('_wet')})
    scales=json.loads((root/'diagnostics/pedal_scales.json').read_text('utf8'))
    free={}
    maps={}
    for r in read(root/'calibration/constant.csv'):
        maps['constant_'+r['surface']]=np.full((4,4),float(r['gain']))
    for r in read(root/'calibration/bernstein_coefficients.csv'):
        a=maps.setdefault('fitted_'+r['surface'],np.full((4,4),np.nan))
        a[int(r['i']),int(r['j'])]=float(r['coefficient'])
    bypair={(r['surface'],r['circuit'],r['strategy']):float(r['lap_time_s']) for r in by}
    assert len(bypair)==70
    seconds=[]
    diff=[]
    bands={}
    watts=[]
    maxlap=0.
    maxpedal=0.
    for r in by:
        sid=r['trajectory_id']
        k,road,tr=r['strategy'],r['surface'],r['circuit']
        info=index[sid]
        q=Q[sid]
        assert q['solver_status']=='Solve_Succeeded' and int(q['node_flags'])==int(q['interior_flags'])==0
        assert float(q['max_constraint_violation'])<=1.e-9 and float(q['max_stationarity'])<=1.e-7 and float(q['max_complementarity'])<=1.e-7
        f=root/info['file']
        assert info['circuit']==tr and digest(f)==info['sha256']
        with np.load(f,allow_pickle=False) as z:
            for name in z.files:assert np.isfinite(z[name]).all()
            x,xc,u,uc,dt=integral(z)
        assert len(dt)+1==int(info['mesh_nodes']) and len(dt)*3==int(info['collocation_points'])
        maxlap=max(maxlap,abs(dt.sum()-float(r['lap_time_s'])))
        assert maxlap<1.e-8
        watts.extend([motor(x,u),motor(xc,uc)])
        overlap=pedal(u,scales)
        assert abs(float(q['max_pedal_product'])-overlap)<1.e-10
        maxpedal=max(maxpedal,overlap)
        assert maxpedal<=1.e-6
        e=bypair[road,tr,'equal']
        gain=e-dt.sum()
        ref=e-bypair[road,tr,'free']
        assert abs(gain-float(r['saving_vs_equal_s']))<1.e-8 and abs(100.*gain/ref-float(r['rear_free_saving_retained_pct']))<1.e-6
        if k=='equal':assert max(abs(u[4]))<.001
        if k in maps:
            nodal=np.abs(forecast(x,u,maps[k])[0]-u[4])
            assert nodal.max()<1.e-4
            interior=np.abs(forecast(xc,uc,maps[k])[0]-uc[4])
            diff.append(interior)
            bands.setdefault((road,k),[]).append(interior)
            seconds.append(dict(trajectory_id=sid,peak_node_Nm=nodal.max(),mean_interior_Nm=interior.mean(),
                p95_interior_Nm=np.percentile(interior,95),peak_interior_Nm=interior.max(),above_50Nm=int(np.sum(interior>50))))
    assert len(seconds)==42
    gap=np.concatenate(diff)
    print('70 laps','max_dt_error_s',maxlap,'max_motor_W',max(watts),'max_pedal',maxpedal)
    print('42 laws','interior_n',len(gap),'mean_Nm',gap.mean(),'p95_Nm',np.percentile(gap,95),'max_Nm',gap.max(),'above_50Nm',int(np.sum(gap>50)))
    summaries=[]
    for (road,k),arr in bands.items():
        a=np.concatenate(arr)
        summaries.append(dict(surface=road,strategy=k,n=len(a),mean_Nm=a.mean(),p95_Nm=np.percentile(a,95),peak_Nm=a.max(),above_50Nm=int(np.sum(a>50))))
    assert len(summaries)==6
    execute.bands=summaries
    return seconds
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without optimisation flags')
    if (base/'manifest_sha256.csv').is_file():
        rows=read(base/'manifest_sha256.csv')
        for rec in rows:
            f=base/rec['file']
            assert digest(f)==rec['sha256'] and f.stat().st_size==int(rec['bytes']),f
        print('SHA256',len(rows))
    results=execute()
    for a,b in zip(results,read(base/'diagnostics/interpolation.csv'),strict=True):
        for k,v in a.items():
            if k=='trajectory_id':assert b[k]==v
            else:assert abs(float(b[k])-float(v))<1.e-6
    for a,b in zip(execute.bands,read(base/'diagnostics/interpolation_groups.csv'),strict=True):
        for k,v in a.items():
            if k in ('surface','strategy'):assert b[k]==v
            else:assert abs(float(b[k])-float(v))<1.e-6
