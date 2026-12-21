"""核对铃鹿 3 m 成对重求的时间、命令、阈值标记及重求后的汇总。"""
from pathlib import Path
import numpy as np
import json
from check_cases import read,integral,forecast,pedal,motor
import check_comparisons as cc

def run():
    checks=cc.data
    laws=cc.matrix()
    scales=json.loads((cc.root/'diagnostics/pedal_scales.json').read_text('utf8'))
    primary={r['strategy']:r for r in read(cc.root/'results/surface_transfer.csv') if r['circuit']=='suzuka' and r['surface']=='dry'}
    rows=read(checks/'switch_runs.csv')
    records=read(checks/'switch_criteria.csv')
    assert len(rows)==8 and len(primary)==4 and len(records)==112
    laps={True:{},False:{}}
    for r in rows:
        law=r['strategy'];on=bool(int(r['interior_constraints']));sid=r['trajectory_id']
        a=checks/'trajectories'/(sid+'.npz')
        b=cc.root/'trajectories'/(primary[law]['trajectory_id']+'.npz')
        with np.load(a,allow_pickle=False) as z,np.load(b,allow_pickle=False) as baseline:
            x,xc,u,uc,dt=integral(z)
            for k in ['distance_m','curvature_per_m','collocation_distance_m','collocation_curvature_per_m']:
                np.testing.assert_allclose(z[k],baseline[k],atol=1.e-9,rtol=0.)
            ds=np.diff(z['distance_m']);k=z['collocation_curvature_per_m']
            if on:
                for key in baseline.files:np.testing.assert_allclose(z[key],baseline[key],atol=1.e-7,rtol=0.)
        cc.near(dt.sum(),r['lap_s']);cc.near(pedal(u,scales),r['pedal_peak'],1.e-11)
        motor(x,u)
        if on:motor(xc,uc)
        if law in laws:assert abs(forecast(x,u,laws[law])[0]-u[4]).max()<1.e-6
        if law=='equal':assert abs(u[4]).max()<1.e-6
        for key in ('primal','dynamics','periodicity','continuity'):assert float(r[key])<=1.e-9
        for key in ('stationarity','complementarity','multiplier_sign'):assert float(r[key])<=1.e-7
        assert int(r['node_flags'])==0 and float(r['pedal_peak'])<=1.e-6
        assert int(r['interior_n'])==len(k)==5802
        if on:assert int(r['interior_flags'])==int(r['interval_flags'])==0
        laps[on][law]=dt.sum()
        q={a['criterion']:a for a in records if a['trajectory_id']==sid}
        assert len(q)==14
        for key in ('points','intervals'):
            counts=[int(v['flagged_'+key]) for v in q.values()]
            assert max(counts)<=int(r['interior_flags' if key=='points' else 'interval_flags'])<=sum(counts)
        # 从导出的轨迹重算功率、指令变化率和纵向滑移率，标志与核查表逐项配对。
        omega=xc[5:9];v,vy,y,d,e=xc[:5]
        steer=uc[2];front=np.vstack((v-.86*y,v+.86*y))
        speed=np.vstack((front*np.cos(steer)+(vy+1.5*y)*np.sin(steer),front))
        slip=np.max(abs(.375*omega/speed-1),axis=0)
        cc.near(slip.max(),r['peak_slip'])
        tor=np.vstack([.35*uc[0],.5*(.65*uc[0]-uc[4]),.5*(.65*uc[0]+uc[4])])
        power=tor*np.vstack([omega[:2].mean(0),omega[2:]])
        cc.near(power.max()/1000,r['peak_motor_kW'])
        limits=np.array([1.e4,2.e5,np.pi,np.deg2rad(16.),1.e4])
        rate=abs(np.repeat(np.diff(u)/ds,3,axis=1)*(v*np.cos(e)-vy*np.sin(e))/(1-k*d))
        same={'slip_sq':slip**2-.12**2,'motor_W':power.max(0)-250000.,'torque_Nm':np.maximum(tor.max(0)-2500.,-tor.min(0)),
               'pedal':abs(uc[0]*uc[1])/np.prod(scales)-8.e-7}
        same.update(zip(['drive_rate','brake_rate','steer_rate','balance_rate','difference_rate'],rate-limits[:,None]))
        for flag,vals in same.items():
            test=vals>float(q[flag]['screen_tolerance'])
            assert int(test.sum())==int(q[flag]['flagged_points'])
            assert int(test.reshape(-1,3).any(1).sum())==int(q[flag]['flagged_intervals'])
            cc.near(max(0.,max(vals)),q[flag]['peak_excess'],1.e-6)
    for row in read(checks/'switch_pairs.csv'):
        v=laps[bool(int(row['interior_constraints']))]
        assert set(v)==set(primary)
        eq,g,m,f=[v[k] for k in ['equal','constant_dry','fitted_dry','free']]
        for key,target in dict(scalar_saving_s=eq-g,map_saving_s=eq-m,free_saving_s=eq-f,scalar_minus_map_s=g-m,
                         retention_pct=100*(eq-m)/(eq-f)).items():cc.near(target,row[key])
    print('铃鹿的内部约束成对诊断已通过时间、控制律和分项复算。')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('请启用断言。')
    run()
