"""从正式数据的后轴自由轨迹重建开发样本，复算四个标定及十六个留一结果，不调用圈时优化程序。"""
from pathlib import Path
import os, csv, sys, json, hashlib
for var in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[var]='1'
import numpy as np
import scipy
from scipy.optimize import minimize_scalar, nnls, least_squares
folder=Path(__file__).resolve().parent
dev=('zhejiang','shanghai','milford','madrid')
roads=('dry','wet')
def rows(base,name):
    with (base/name).open(encoding='utf-8-sig',newline='') as h:
        return list(csv.DictReader(h))
def extract(base,s,sub=dev):
    # 闭合的最后一个节点不重复计入。按主问题中约 12 m 的基准间距归一各赛道网格间距。
    weights={r['circuit']:float(r['reference_length_m']) for r in rows(base,'calibration/circuits.csv')}
    index={r['trajectory_id']:r for r in rows(base,'trajectories/index.csv')}
    free={r['circuit']:r['trajectory_id'] for r in rows(base,'results/surface_transfer.csv')
          if r['strategy']=='free' and r['surface']==s}
    assert len(free)==7 and len(index)==70
    samples=[]
    for c in sub:
        f=base/'trajectories'/(free[c]+'.npz')
        assert hashlib.sha256(f.read_bytes()).hexdigest()==index[free[c]]['sha256']
        with np.load(f,allow_pickle=False) as z:
            d,u,x=z['distance_m'],z['control'],z['state']
            w=np.mean(np.diff(d))/weights[c]
            for i in np.flatnonzero(.65*u[0,:-1]>50):
                samples.append([s,c,d[i],x[0,i],u[2,i],.65*u[0,i],u[4,i],x[7,i],x[8,i],w])
    return samples

def basis(z):
    z=np.clip(z,0.,1.)
    return np.column_stack(((1-z)**3,3*z*(1-z)**2,3*z*z*(1-z),z**3))
def compute(samples,scalar,excluded,factor='transfer',extra=None):
    circuit=np.array([r[1] for r in samples])
    assert set(circuit)==set(dev) and len({s[0] for s in samples})==1
    assert len({(s[1],s[2]) for s in samples})==len(samples)
    fit=circuit!=excluded
    assert set(circuit[fit])==set(dev)-{excluded}
    full=list(samples)+(list(extra) if extra else [])
    if extra:
        assert not (set(r[1] for r in extra)&set(dev))
        assert len({s[0] for s in full})==1
    v,d,t,y,ol,orr,w=np.array([row[3:] for row in full],float).T.copy()
    assert np.isfinite([v,d,t,y,ol,orr,w]).all() and min(t)>50 and min(w)>0 and min(ol)>0 and min(orr)>0
    fit=np.r_[fit,np.full(len(full)-len(samples),False)]
    ax=(t/.65)*(.35/.375+.65/.375)/2503.
    rear0=2503.*9.81*1.5/3.
    ay=v**2*d/(3.*(1.+(v/50.)**2))
    phi=(.495/1.72)*ay/9.81*rear0/(rear0+2503.*.495*ax/3.)
    if factor=='angle':phi=d
    elif factor=='lateral':phi=(.495/1.72)*ay/9.81
    else:assert factor=='transfer'
    design=phi[:,None]*(basis(v/70.)[:,:,None]*basis(t/6500.)[:,None,:]).reshape(-1,16)
    lo=np.maximum(-t,t-2*np.minimum(2500.,250000./ol))
    hi=np.minimum(t,2*np.minimum(2500.,250000./orr)-t)
    assert max(lo-hi)<.01 and np.max(np.abs(np.clip(y,lo,hi)-y))<.01
    def proj(k,idx):
        z=phi[idx]*k[0] if scalar else design[idx]@k
        a=.5*(z-1+np.sqrt((z+1)**2+1.e-6))
        ratio=.5*(a+1-np.sqrt((a-1)**2+1.e-6))
        return np.minimum(hi[idx],np.maximum(lo[idx],t[idx]*ratio))
    w0=np.sqrt(w[fit])
    y0=y[fit]
    def fun(k):
        return w0*(proj(k,fit)-y0)/2500.
    def loss(k):
        return float(.04**2*np.sum(np.hypot(1.,fun(k)/.04)-1.))
    if scalar:
        grid=np.unique(np.r_[0.,2.,np.geomspace(.001,1.e5,401)])
        vls=np.array([loss([q]) for q in grid])
        candidates=[(vls[0],grid[0]),(vls[-1],grid[-1])]
        for i in range(1,len(grid)-1):
            if vls[i]<=min(vls[i-1],vls[i+1]) and vls[i]<max(vls[i-1],vls[i+1]):
                s=minimize_scalar(lambda z:loss([z]),bounds=(grid[i-1],grid[i+1]),method='bounded',options={'xatol':1.e-10,'maxiter':1000})
                if s.success:candidates.append((s.fun,s.x))
        k=np.array([min(candidates)[1]])
    else:
        # 岭项只用于产生起点，不加入目标函数。同一代价的局部解以训练损失择取。
        target=w0*y0/2500.
        z=w0*t[fit]*phi[fit]/2500.
        gain=max(0.,float((z@target)/(z@z+.1)))
        x=w0[:,None]*t[fit,None]*design[fit]/2500.
        k0=nnls(np.vstack((x,np.sqrt(.1)*np.eye(16))),np.r_[target,np.zeros(16)])[0]
        pool=[]
        for ktry in [k0,np.full(16,gain),np.full(16,2.)]:
            s=least_squares(fun,np.maximum(ktry,1.e-12),loss='soft_l1',f_scale=.04,bounds=(0.,np.inf),
                            ftol=1.e-10,xtol=1.e-10,gtol=1.e-10,max_nfev=1500)
            if s.success:pool.append((s.cost,s.x))
        assert pool
        k=min(pool,key=lambda j:j[0])[1]
    return k,loss,lambda u:proj(u,slice(None)),int(fit.sum())

def run(base):
    reference=json.loads((base/'calibration/refit_reference.json').read_text('utf8'))
    table=[]
    for road in roads:
        data=extract(base,road)
        assert len(data)==dict(dry=4452,wet=4051)[road]
        for m in ('constant','fitted'):
            for out in ('full',*dev):
                k,loss,predict,n=compute(data,m=='constant',out)
                target=np.array(reference[m+'_'+road][out],dtype=float)
                assert k.shape==target.shape and np.isfinite(k).all() and np.min(k)>=0.
                dx=np.max(np.abs(k-target))
                dy=np.abs(predict(k)-predict(target))
                table.append((m,road,out,n,loss(k),loss(target),dx,dy.mean(),dy.max()))
    print('Python',sys.version.split()[0],'NumPy',np.__version__,'SciPy',scipy.__version__)
    print('law,road,omit,n,loss,ref_loss,max_dc,mae_prediction_change_Nm,max_change_Nm')
    csv.writer(sys.stdout,lineterminator='\n').writerows(table)
    assert len(table)==20
    print('max_abs_change_Nm',max(z[-1] for z in table),'max_abs_loss_change',max(abs(z[4]-z[5]) for z in table))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without optimisation flags')
    run(folder.parent)
