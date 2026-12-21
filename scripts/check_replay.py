"""从导出的轨迹、起点和时程核对选窗、轮端请求与成对响应，不包含车辆模型和求解器。"""
from pathlib import Path
import numpy as np
from check_cases import read, integral, forecast
import check_comparisons as cc

folder=Path(__file__).resolve().parents[1]/'checks'/'replay'
def close(a,b,tol=1.e-7):
    np.testing.assert_allclose(np.asarray(a,float),np.asarray(b,float),rtol=1.e-10,atol=tol)

def extract(meta,x0,recorded):
    # 根据区间内三个时间被积函数值积分，独立以二分法恢复操纵输入的时间序列。
    maps=cc.matrix()
    zleg,w=np.polynomial.legendre.leggauss(3)
    zleg=(zleg+1.)*.5
    assert len(meta)==62
    selection=read(folder/'selection.csv')
    assert len(selection)==6
    for r in selection:
        sid=r['trajectory_id']
        with np.load(cc.root/'trajectories'/(sid+'.npz'),allow_pickle=False) as z:
            x,xc,u,uc,dt=integral(z)
            sc=z['collocation_distance_m'];s=z['distance_m'];t=z['time_s'];k=z['collocation_curvature_per_m']
        pr=forecast(xc,uc,maps[r['strategy']])[0]
        err=abs(pr-uc[-1]);indx=np.where(err>50)[0]
        vx,vy,_,d,e=xc[:5]
        integrand=((1.-d*k)/(vx*np.cos(e)-vy*np.sin(e))).reshape(-1,3)
        a,b,c=np.linalg.solve(np.vander(zleg,3,increasing=True),integrand.T*np.diff(s))
        def elapsed(index,z):return z*(a[index]+z*(.5*b[index]+z*c[index]/3))
        i0=np.arange(len(dt))
        close(elapsed(i0,1.),dt,1.e-10)
        times=(t[:-1]+elapsed(i0,zleg[:,None])).T.ravel()
        chosen=[]
        used=[]
        for p in sorted(indx,key=lambda i:-err[i]):
            j=min(np.argmin(abs(t-(times[p]-.25))),np.flatnonzero(t<=t[-1]-.5)[-1])
            if all(abs(t[j]-v)>=.5 for v in used):
                chosen.append((p,j));used.append(t[j])
        close([len(sc),len(indx),len(chosen),max(err)],[r['interior_points'],r['above_50'],r['nonoverlap'],r['peak_Nm']])
        idx=[i for i,v in enumerate(meta) if v['trajectory_id']==sid]
        assert len(idx)==len(chosen) and chosen[0][0]==np.argmax(err)
        for rank,(line,(p,j)) in enumerate(zip(idx,chosen),1):
            v=meta[line]
            assert [int(v[h]) for h in ('rank','node_zero_based','point_zero_based')]==[rank,j,p]
            close([t[j],times[p],sc[p],uc[4,p],pr[p],err[p]],[v[h] for h in ('start_s','peak_time_s','s_m','interpolated_Nm','instantaneous_Nm','peak_discrepancy_Nm')])
            close(x0[:,line],x[[0,1,2,5,6,7,8],j],1.e-10)
            time=t[j]+np.arange(501)*.001; ix=(np.searchsorted(t,time,'right')-1).clip(0,len(dt)-1)
            lo=np.zeros_like(time);hi=lo+1
            for _ in range(46):
                mid=.5*(lo+hi)
                left=(elapsed(ix,mid)<time-t[ix])
                lo=np.where(left,mid,lo);hi=np.where(left,hi,mid)
            close(u[:,ix]*(1-mid)+u[:,ix+1]*mid,recorded[:,:,line],1.e-6)

def inputs(meta,sched,state,applied,power):
    # 数值档中的前轴列为一台前电机驱动扭矩，后轴为左右两台电机各自的扭矩。
    n=len(meta);maps=cc.matrix()
    for pos,v in enumerate(meta):
        for mode in range(3):
            j=mode*n+pos
            x=state[:-1,:,j].T
            z=np.zeros((10,500));z[[0,1,2,5,6,7,8]]=x
            u=sched[:,:-1,pos].copy()
            speed=np.vstack([.5*(x[3]+x[4]),x[5:]])
            f,l,r=np.minimum(2500.,250000./np.maximum(speed,1.e-3))
            if mode<2:u[0]=np.minimum(u[0],np.minimum(f/.35,(l+r)/.65))
            rear=.65*u[0]
            if mode==0:delta=np.clip(u[4],np.maximum(-rear,rear-2*l),np.minimum(rear,2*r-rear))
            if mode==1:delta=forecast(z,u,maps[v['strategy']])[0]
            if mode==2:delta=u[4]
            expected=np.vstack([.35*u[0],(rear-delta)*.5,(rear+delta)*.5,u[1:3]])
            close(applied[:,:,j].T,expected);close(speed*expected[:3],power[:,:,j].T,2.e-6)

def execute():
    rows=read(folder/'window_responses.csv')
    pairs=read(folder/'window_pairs.csv')
    meta=read(folder/'locations.csv')
    with np.load(folder/'inputs.npz',allow_pickle=False) as z:x0=z['initial'];sched=z['control']
    n=len(meta)
    assert len(rows)==6*n and len(pairs)==2*n
    extract(meta,x0,sched)
    pairseries=[]
    for rep,name in enumerate(['response_ms.npz','response_half_ms.npz']):
        with np.load(folder/name,allow_pickle=False) as z:
            st=z['state'];ac=z['control'];diag=z['diagnostics'];modes=z['modes'];power=z['power']
        close(st[0],np.tile(x0,(1,3)),1.e-10)
        assert list(modes)==['projected_interpolation','recomputed','unprojected_interpolation']
        inputs(meta,sched,st,ac,power)
        delta=ac[:,2]-ac[:,1]
        rate=abs(np.diff(delta,axis=0))*1000.
        wheel_rate=abs(np.diff(ac[:,:3],axis=0))*1000.
        wheel_rate[:,0]*=.5
        for j,r in enumerate(rows[3*n*rep:3*n*(rep+1)]):
            v=meta[j%n]
            assert (r['trajectory_id'],r['rank'],r['mode'])==(v['trajectory_id'],v['rank'],modes[j//n])
            assert float(r['integrator_ms'])==1./(1+rep)
            obs=diag[:,:,j]
            for key,value in dict(slip_max=obs[:,0].max(),utilisation_max=obs[:,4].max(),min_wheel_load_N=-obs[:,1].max(),
                        max_wheel_load_N=obs[:,2].max(),closure_max=obs[:,3].max(),drive_wheel_rate_max_Nms=wheel_rate[:,:,j].max(),
                        delta_rate_max_Nms=rate[:,j].max(),delta_rate_above_10000=sum(rate[:,j]>10000.01),
                        power_max_kW=power[:,:,j].max()/1000,vx_end_mps=st[-1,0,j],yaw_end_radps=st[-1,2,j]).items():close(r[key],value)
        dr=st[:,2,n:2*n]-st[:,2,:n]
        du=delta[:,n:2*n]-delta[:,:n]
        dv=st[-1,0,n:2*n]-st[-1,0,:n]
        pairseries.append((abs(dr).max(axis=0),dv))
        for j,v in enumerate(pairs[n*rep:n*(rep+1)]):
            assert (v['trajectory_id'],v['rank'])==(meta[j]['trajectory_id'],meta[j]['rank'])
            for k,x in dict(delta_peak_Nm=max(abs(du[:,j])),delta_mae_Nm=abs(du[:,j]).mean(),
                        yaw_end_diff_radps=dr[-1,j],yaw_peak_diff_radps=abs(dr[:,j]).max(),
                        yaw_rms_diff_radps=np.sqrt(np.mean(dr[:,j]**2)),vx_end_diff_mps=dv[j],
                        peak_rate_interpolated=rate[:,j].max(),peak_rate_recomputed=rate[:,j+n].max()).items():close(v[k],x,1.e-10)
    for k,tol in enumerate([1.9e-8,1.6e-9]):
        assert abs(pairseries[0][k]-pairseries[1][k]).max()<tol
    for r in read(folder/'summary.csv'):
        use=[i for i,v in enumerate(meta) if v['strategy']==r['strategy'] and (r['sample']=='selected' or v['rank']=='1')]
        z=[rows[i+n*list(modes).index(r['mode'])] for i in use]
        for key,label in [('max_slip','slip_max'),('max_utilisation','utilisation_max'),('max_rate_Nms','delta_rate_max_Nms'),('wheel_rate_Nms','drive_wheel_rate_max_Nms')]:
            close(r[key],max(float(a[label]) for a in z))
        for key,label,limit in [('over_one','utilisation_max',1.),('over_101','utilisation_max',1.01),('over_rate','delta_rate_above_10000',0.),('motor_limit_windows','motor_above_limit_steps',0.),('rear_limit_active','active_rear_steps',0.)]:
            assert int(r[key])==sum(float(a[label])>limit for a in z)
        close(r['max_dyaw_mradps'],max(pairseries[0][0][use])*1000);close(r['max_dvx_mps'],max(abs(pairseries[0][1][use])))
        assert int(r['n'])==len(use)
    print('62 个短窗的选取、共用驾驶输入、三种轮端命令及两种积分步长响应复核通过。')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('请启用断言。')
    execute()
