"""核对每个内部配点的横摆方程。仅用时空节点、状态、两项合力矩与横摆惯量。"""
from pathlib import Path
import numpy as np
import csv

base=Path(__file__).resolve().parents[1]
def read(f):
    with f.open(encoding='utf-8-sig') as h:return list(csv.DictReader(h))

def tests(data,forces,ident):
    s=data['distance_m'];ds=np.diff(s)
    k=data['collocation_curvature_per_m']
    v,vy,rate,n,psi=data['collocation_state'][:5]
    tau=np.r_[0.,(1+np.polynomial.legendre.leggauss(3)[0])*.5]
    np.testing.assert_allclose(data['collocation_distance_m'].reshape(-1,3),s[:-1,None]+ds[:,None]*tau[1:],atol=2e-8,rtol=0)
    assert forces.shape==(2,len(rate))
    force_moment,align=forces
    # 由区间左节点和三内部点的横摆角速度重新构造三次插值多项式。
    vals=np.column_stack((data['state'][2,:-1],rate.reshape(-1,3)))
    coeff=vals@np.linalg.inv(np.vander(tau,4,increasing=True)).T
    derivative=coeff[:,1:]@(np.arange(1,4)*np.vander(tau[1:],3,increasing=True)).T
    drds=(derivative/ds[:,None]).ravel()
    dtds=(1-k*n)/(v*np.cos(psi)-vy*np.sin(psi))
    assert np.all(dtds>0)
    inertial=4000.*drds/dtds
    error=inertial-force_moment-align
    peak=lambda x:np.max(np.abs(x))
    close=peak(coeff.sum(axis=1)-data['state'][2,1:])
    assert np.isfinite(error).all() and peak(error)<.1 and close<1e-7,(ident,peak(error),close)
    return dict(trajectory_id=ident,n=len(rate),peak_aligning_Nm=peak(align),peak_force_moment_Nm=peak(force_moment),
                peak_yaw_residual_Nm=peak(error),rms_yaw_residual_Nm=np.sqrt(np.mean(error*error)),
                peak_endpoint_error_radps=close)

def run(root=base):
    laps=read(root/'trajectories/index.csv')
    records=[]
    with np.load(root/'diagnostics/yaw_terms.npz',allow_pickle=False) as terms:
        assert len(laps)==len(terms.files)==70
        assert set(terms.files)=={a['trajectory_id'] for a in laps}
        for r in laps:
            tag=r['trajectory_id']
            with np.load(root/r['file'],allow_pickle=False) as z:
                records.append(tests(z,terms[tag],tag))
    assert sum(q['n'] for q in records)==356610
    return records

if __name__=='__main__':
    if not __debug__:raise RuntimeError('须开启断言')
    a=run()
    for x,y in zip(a,read(base/'diagnostics/yaw_balance.csv'),strict=True):
        assert x['trajectory_id']==y['trajectory_id']
        for k,v in x.items():
            if k!='trajectory_id':np.testing.assert_allclose(v,float(y[k]),rtol=2.e-8,atol=2.e-7)
    print('横摆方程复核通过',len(a),'圈',sum(r['n'] for r in a),'处配点，力矩残差峰值 (N·m)',max(t['peak_yaw_residual_Nm'] for t in a))
