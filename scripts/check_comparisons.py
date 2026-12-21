"""公开数值表的独立核算，复核时间、目标差和历史干地标记，常规运行不需优化程序。"""
from collections import defaultdict
from math import fsum
import json
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
from check_cases import read, forecast, integral, motor, pedal

root=Path(__file__).resolve().parents[1]
data=root/'checks'
def near(v,target,atol=1.e-8):
    np.testing.assert_allclose(float(v),float(target),atol=atol,rtol=1.e-10)
def matrix():
    mats={'constant_'+v['surface']:np.full((4,4),float(v['gain'])) for v in read(root/'calibration/constant.csv')}
    for v in read(root/'calibration/bernstein_coefficients.csv'):
        sel=mats.setdefault('fitted_'+v['surface'],np.full((4,4),np.nan))
        sel[int(v['i']),int(v['j'])]=float(v['coefficient'])
    assert len(mats)==4 and np.isfinite(list(mats.values())).all()
    return mats

def power():
    knots=read(data/'derating_knots.csv')
    D=CubicSpline(*[[float(v[k]) for v in knots] for k in ('soc','multiplier')])
    chk={(v['trajectory_id'],v['positions']):v for v in read(data/'power_check.csv')}
    assert len(chk)==140
    for v in read(root/'trajectories/index.csv'):
        with np.load(root/v['file'],allow_pickle=False) as z:
            x,xc,u,uc,dt=integral(z)
        for position,X,U in [('mesh',x,u),('interior',xc,uc)]:
            row=chk.pop((v['trajectory_id'],position))
            speed=.5*(X[5]+X[6])
            front=.35*U[0]
            rear=.65*U[0]
            actual=(front*speed+.5*((rear-U[4])*X[7]+(rear+U[4])*X[8]))/1000.
            limit=np.maximum(0.,923.58764177*D(X[9])/D(.8)-5.)
            assert np.min(limit-actual)>0.
            for k,value in dict(count=len(actual),min_SOC=min(X[9]),peak_drive_kW=max(actual),
                                min_available_kW=min(limit),min_margin_kW=min(limit-actual)).items(): near(row[k],value)
    assert not chk
    print('70 圈的节点和内部配点机械功率、同点可用功率裕度核对通过。')

def versions():
    runs=read(root/'results/surface_transfer.csv')
    held={v['circuit'] for v in runs if v['circuit_role']=='held_out'}
    assert len(held)==3
    principal={(v['surface'],v['circuit'],v['strategy']):float(v['lap_time_s']) for v in runs}
    old={(v['surface'],v['circuit'],v['stage']):v for v in read(data/'version_circuits.csv')}
    lut={'equal':'equal_s','constant_dry':'dry_scalar_s','fitted_dry':'dry_map_s','free':'free_s','fitted_wet':'wet_map_s'}
    assert len(old)==49
    for (s,c,stage),v in old.items():
        if stage=='revision':
            for law,label in lut.items():
                if v[label]:near(v[label],principal[s,c,law])
    seen=set()
    for row in read(data/'version_holdout.csv'):
        s=row['surface']; stage=row['stage']
        assert (s,stage) not in seen
        seen.add((s,stage))
        def total(k):return fsum(float(old[s,c,stage][k]) for c in held)
        q,g,m,f=map(total,('equal_s','dry_scalar_s','dry_map_s','free_s'))
        vals=dict(equal_total_s=q,dry_scalar_total_s=g,dry_map_total_s=m,free_total_s=f,
                  scalar_saving_s=q-g,map_saving_s=q-m,free_saving_s=q-f,dry_map_retention_pct=100*(q-m)/(q-f),
                  scalar_minus_map_s=g-m,dry_map_minus_free_s=m-f)
        if s=='wet':
            vals['wet_map_saving_s']=q-total('wet_map_s')
            vals['wet_map_retention_pct']=100*vals['wet_map_saving_s']/(q-f)
        for k,n in vals.items():near(row[k],n)
    assert len(seen)==7
    parts=defaultdict(list)
    for v in read(data/'version_segments.csv'):parts[v['circuit'],v['strategy']].append(v)
    samples={};flags={}
    assert len(parts)==28
    for key,rows in parts.items():
        s=np.array([[float(r[k]) for r in rows] for k in ['interval','start_m','end_m','flagged_points','submitted_s','resolved_s']])
        np.testing.assert_array_equal(s[0],np.arange(1,len(rows)+1))
        np.testing.assert_allclose(s[1,1:],s[2,:-1])
        assert np.isin(s[3],np.arange(4)).all() and (s[4:]>0).all()
        c,law=key; samples[key]=s;flags[key]=s[3]>0
        for v,name in zip(s[4:],('submitted','original_coefficients')):
            near(fsum(v),old['dry',c,name][lut[law]])
    for r in read(data/'version_flags.csv'):
        c,law=r['circuit'],r['strategy']
        eq=(c,'equal');test=(c,law)
        np.testing.assert_allclose(samples[eq][:3],samples[test][:3])
        a=flags[eq];b=flags[test]
        keep={'both':a&b,'equal_only':a&~b,'comparison_only':~a&b,'neither':~a&~b}[r['flagged']]
        before,after=(samples[eq][4:,keep]-samples[test][4:,keep]).sum(axis=1)
        assert int(r['intervals'])==int(keep.sum())
        near(r['submitted_s'],before);near(r['resolved_s'],after);near(r['change_s'],after-before)
    print('初稿、固定系数重求、更新教师、统一标定和回正模型的三圈合计及干地区间变化核对通过。')

def holdout():
    lookup={v['trajectory_id']:v for v in read(root/'results/surface_transfer.csv')}
    coeff=matrix()
    scales=json.loads((root/'diagnostics/pedal_scales.json').read_text('utf8'))
    interp={r['trajectory_id']:r for r in read(data/'grid_interpolation.csv')}
    groups=defaultdict(dict)
    for v in read(data/'grid_runs.csv'):
        sid=v['trajectory_id'];circuit=v['circuit'];kind=v['variant'];law=v['strategy'];ref=lookup[v['reference_id']]
        for key in ('surface','strategy','circuit'):assert v[key]==ref[key]
        if kind=='primary':
            assert v['reference_id']==sid
            near(v['lap_s'],ref['lap_time_s']);near(v['objective'],ref['objective'])
            src=root/'trajectories'
        else:src=data/'trajectories'
        with np.load(src/(sid+'.npz'),allow_pickle=False) as z:
            x,xc,u,uc,dt=integral(z)
            s=z['distance_m'];t=z['time_s'];k=z['curvature_per_m']
        near(sum(dt),v['lap_s']);near(np.mean(np.diff(s)),v['spacing_m'])
        assert len(s)==int(v['mesh_nodes']) and int(v['collocation_points'])==3*len(dt)
        stride=2 if kind=='refined' else 1
        with np.load(root/'trajectories'/(v['reference_id']+'.npz'),allow_pickle=False) as z:
            for arr,name in [(s,'distance_m'),(k,'curvature_per_m')]:
                np.testing.assert_allclose(arr[::stride],z[name],atol=1.e-9,rtol=0.)
        motor(x,u);motor(xc,uc);near(pedal(u,scales),v['pedal_peak'],1.e-11)
        if law in coeff:
            pred=forecast(x,u,coeff[law])[0]
            di=abs(forecast(xc,uc,coeff[law])[0]-uc[4])
            r=interp.pop(sid);assert np.max(abs(pred-u[4]))<1.e-6
            for key,target in dict(peak_node_Nm=max(abs(pred-u[4])),mean_interior_Nm=di.mean(),p95_interior_Nm=np.percentile(di,95),
                                   peak_interior_Nm=max(di),above_50Nm=sum(di>50)).items():near(r[key],target,1.e-6)
        elif law=='equal':assert np.max(np.abs(u[4]))<1.e-6
        else:assert law=='free'
        for key in ('node_violations','interior_violations'):assert int(v[key])==0
        for key in ('dynamics','continuity','periodicity','primal'):assert abs(float(v[key]))<=1.e-9
        for key in ('stationarity','complementarity','multiplier_sign'):assert abs(float(v[key]))<=1.e-7
        groups[circuit,kind][law.split('_')[0]]=(t[::stride],float(v['objective']),s[::stride])
    assert not interp and len(groups)==5 and sum(len(a) for a in groups.values())==18
    def gain(c,k):return groups[c,k]['constant'][0]-groups[c,k]['fitted'][0]
    def ratio(z):
        q=z['equal'][0][-1]
        return 100*(q-z['fitted'][0][-1])/(q-z['free'][0][-1])
    for r in read(data/'grid_pairs.csv'):
        c=r['circuit'];k=r['variant'];sub=groups[c,k]
        diff=gain(c,k)[-1]
        near(r['scalar_minus_map_s'],diff);near(r['difference_change_s'],diff-gain(c,'primary')[-1])
        near(r['scalar_minus_map_objective'],sub['constant'][1]-sub['fitted'][1])
        if k=='alternative':
            assert not r['retention_pct'] and len(sub)==2
        else:
            near(r['retention_pct'],ratio(sub));near(r['change_pp'],ratio(sub)-ratio(groups[c,'primary']))
            for label,key in zip(('scalar','map','free'),('constant','fitted','free')):
                near(r[label+'_saving_s'],sub['equal'][0][-1]-sub[key][0][-1])
    for r in read(data/'grid_local.csv'):
        c,k=r['circuit'],r['comparison'];s=groups[c,k]['constant'][2]
        a=gain(c,'primary');b=gain(c,k)
        i=np.argmax(abs(a-b))
        near(r['peak_abs_change_s'],abs(a[i]-b[i]));near(r['at_m'],s[i])
    print('两条留出赛道的 8 圈主组和 10 圈追加检查核对通过。')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('请启用断言。')
    power();versions();holdout()
