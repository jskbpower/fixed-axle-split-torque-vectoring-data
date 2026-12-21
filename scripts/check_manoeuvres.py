"""从记录的时程和逐工况输出复算定圆、单周期转向、弯中加速的误差与方向平均增量。
仅需 NumPy。此处核对已导出的响应，不需要商业模型、授权文件或求解器。
"""
from pathlib import Path
from collections import defaultdict
from math import isclose
import csv
import numpy as np

folder=Path(__file__).resolve().parents[1]/'vehicle'
def rows(f):
    with (folder/(f+'.csv')).open(encoding='utf-8-sig') as fp:return list(csv.DictReader(fp))
def near(a,b,atol=3e-10):
    assert isclose(float(a),float(b),rel_tol=5e-10,abs_tol=atol),(a,b)
def check(row,**kw):
    for k,v in kw.items():near(row[k],v)
def rms(x):return np.sqrt(np.mean(np.square(x)))
def ident(r):return tuple(r[k] for k in ('kind','surface','strategy','setting','step_ms','signal'))
def circle():
    records=rows('circle')
    assert len(records)==30 and all(r['setting']=='matched' for r in records)
    shared=defaultdict(set)
    for r in records:
        ok=abs(float(r['speed_error_mps']))<=.1 and abs(float(r['radius_error_m']))<=.5
        assert ok==bool(int(r['matched']))==bool(r['error_deg'])
        if ok:
            near(float(r['plane_deg'])-float(r['carsim_deg']),r['error_deg'])
            shared[r['setting'],r['step_ms']].add(r['case'])
    overlap=set.intersection(*shared.values())
    assert len(overlap)==15
    for q in rows('circle_summary'):
        sub=[r for r in records if float(r['step_ms'])==.5 and q['setting']==r['setting'] and q['surface'] in ['both',r['surface']]]
        a=[float(r['error_deg']) for r in sub if int(r['matched'])]
        b=[float(r['error_deg']) for r in sub if r['case'] in overlap]
        check(q,attempted=len(sub),matched=len(a),rms_deg=rms(a),max_deg=max(map(abs,a)))
    print('定圆误差复核通过',len(records),'共同目标',len(overlap))
def motion():
    by=defaultdict(list)
    data=rows('per_direction')
    for kind,j,n in [('sine',2000,4),('drive',6000,12)]:
        with np.load(folder/(kind+'.npz'),allow_pickle=False) as z:
            X=z['signals'];ctrl=z['command'];t=z['time_s']
        assert X.shape==(n,2,len(t),5) and ctrl.shape==(n,len(t),5)
        assert np.all(np.isfinite(X)) and np.all(np.isfinite(ctrl))
        np.testing.assert_allclose(t,np.arange(len(t))*.001,atol=1e-11)
        for r in data:
            if r['kind']!=kind:continue
            by[ident(r)].append(r)
            if float(r['step_ms'])!=.5:continue
            m=int(r['case'])-1;v=['vx_mps','beta_rad','yaw_radps','ay_mps2','rear_load_N'].index(r['signal'])
            assert r['setting']=='matched'
            c=1
            sign=int(r['sign']) if v in (1,2,3) else 1
            a,b=X[m,0,j:,v]*sign,X[m,c,j:,v]*sign
            check(r,rmse=rms(a-b),mean=np.mean(a-b),peak=np.max(abs(a-b)),plane_end=a[-201:].mean(),carsim_end=b[-201:].mean())
    assert len(data)==160 and len(by)==80
    def collect(k,s):
        assert {int(a['sign']) for a in by[k]}=={1,-1} and len(by[k])==2
        return np.array([float(a[s]) for a in by[k]])
    keys=set()
    for r in rows('pooled'):
        k=ident(r);kind,surf,law,setting,step,signal=k
        assert k not in keys
        keys.add(k)
        x,y=[np.mean(collect(k,s)) for s in ['plane_end','carsim_end']]
        check(r,rmse=rms(collect(k,'rmse')),bias=np.mean(collect(k,'mean')),peak=np.max(collect(k,'peak')),plane_end=x,carsim_end=y)
        if kind=='drive':
            near((x/y-1)*100,r['end_diff_pct'],1e-7)
            if law!='equal' and signal=='yaw_radps':
                baseline=(kind,surf,'equal',setting,step,signal)
                a=x-np.mean(collect(baseline,'plane_end'));b=y-np.mean(collect(baseline,'carsim_end'))
                assert a>0 and b>0
                check(r,plane_increment=a,carsim_increment=b)
                near((a/b-1)*100,r['increment_diff_pct'],1.e-7)
    assert keys==set(by)
    print('转向与弯中加速方向平均复核通过',len(by))
def resample():
    detail=defaultdict(lambda:defaultdict(dict))
    for r in rows('pooled'):
        kind,s,law,tag,step,sig=ident(r)
        for col in ['rmse','plane_end','carsim_end','plane_increment','carsim_increment']:
            if r[col]:detail[kind,tag,sig,col][s,law][float(step)]=float(r[col])
    for r in rows('circle'):
        if int(r['matched']):detail['circle',r['setting'],'steer_deg','matched_difference'][r['case']][float(r['step_ms'])]=float(r['error_deg'])
    for r in rows('resolution'):
        a=detail.pop(tuple(r[k] for k in ['kind','setting','signal','measure']))
        near(max(abs(t[.5]-t[.25]) for t in a.values()),r['max_change'])
    assert not detail
    print('积分步长复核通过')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('须开启断言')
    assert len(rows('input_checks'))==62 and len(rows('plane_checks'))==62
    circle();motion();resample()
