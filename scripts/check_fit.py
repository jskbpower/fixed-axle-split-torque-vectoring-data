"""从后轴自由分配轨迹直接验证训练、留一、迁移与同输入消融统计。"""
from refit_coefficients import extract, dev
from check_cases import forecast,read
from scipy.spatial import ConvexHull
from pathlib import Path
import json, numpy as np

def run(root):
    def tab(k):return read(root/(k+'.csv'))
    circuits=[t['circuit'] for t in tab('calibration/circuits')]
    assert list(circuits[:4])==list(dev)
    group={'development':circuits[:4],'held_out':circuits[4:],'all':circuits,**{k:[k] for k in circuits}}
    cf=json.loads((root/'calibration/refit_reference.json').read_text('utf8'))
    def mat(v):return np.full((4,4),float(v[0])) if len(v)==1 else np.array(v).reshape(4,4)
    data={s:extract(root,s,circuits) for s in ('dry','wet')}
    mats={}
    for t in tab('calibration/factors_at_fixed_inputs'):
        key=t['road'],t['factor'],t['gain']
        v=mats.setdefault(key,[]);assert int(t['term'])==len(v)
        v.append(float(t['coefficient']))
    for v in tab('calibration/constant'):
        assert abs(float(v['gain'])-cf['constant_'+v['surface']]['full'][0])<1.e-10
    for v in tab('calibration/bernstein_coefficients'):
        assert abs(float(v['coefficient'])-mat(cf['fitted_'+v['surface']]['full'])[int(v['i']),int(v['j'])])<1.e-10
    def test(row,**kw):
        for key,val in kw.items():
            assert abs(float(row[key])-val)<1.e-6,(row,key,val)
    def points(db):return np.clip(np.array([[t[3]/70.,t[5]/6500.] for t in db]),0.,1.)
    nr=[0]*3
    for road,db in data.items():
        tr=np.array([row[1] for row in db])
        v,ang,t,y,wl,wr,w=np.array([row[3:] for row in db]).T
        take={k:np.isin(tr,g) for k,g in group.items()}
        ax=.495*t/.65/(.375*3.*2503.*.5*9.81)
        phi=(.495/1.72)*v*v*ang/(9.81*3.*(1.+(v/50.)**2))/(1.+ax)
        x=np.zeros((10,len(t)));x[0]=v;x[7]=wl;x[8]=wr
        def apply(k,method='transfer'):
            steering=ang
            if method=='angle':steering=ang*9.81*3.*(1.+(v/50.)**2)*(1.+ax)*1.72/(v*v*.495)
            if method=='lateral':steering=ang*(1.+ax)
            return forecast(x,[t/.65,None,steering],mat(k))
        def metrics(yhat,row):
            i=take[row['subset']]
            e=(yhat-y)[i]
            test(row,n=len(e),MAE_Nm=np.mean(abs(e)),RMSE_Nm=np.sqrt(np.mean(e**2)))
            return i,e
        for law,spec in cf.items():
            m,s=law.split('_')
            if s=='wet' and road=='dry':continue
            fit=[r for r in data[s] if r[1] in dev]
            planes=ConvexHull(points(fit)).equations
            outside=np.max(points(db)@planes[:,:2].T+planes[:,2],axis=1)>1.e-9
            yhat,yb,g=apply(spec['full'])
            folds=np.array([apply(spec[k])[0] for k in dev])
            assert np.max(abs(mat(spec['full'])-mat(mats[s,'transfer',m])))<1.e-10
            for row in tab('results/matched_inputs'):
                if row['strategy']!=law or row['surface']!=road:continue
                i,e=metrics(yhat,row);nr[0]+=1
                test(row,MAE_before_motor_limits_Nm=abs(yb[i]-y[i]).mean(),mean_error_Nm=e.mean(),
                     weighted_MAE_Nm=np.average(abs(e),weights=w[i]),p95_abs_error_Nm=np.quantile(abs(e),.95),
                     limited_fraction=(abs(yhat[i]-yb[i])>1.).mean(),ratio_beyond_one_fraction=(abs(phi[i]*g[i])>1.).mean(),
                     outside_calibration_hull_fraction=outside[i].mean(),p05_gain=np.quantile(g[i],.05),
                     median_gain=np.median(g[i]),p95_gain=np.quantile(g[i],.95),
                     mean_abs_leave_one_prediction_change_Nm=abs(folds[:,i]-yhat[i]).mean())
            if s!=road:continue
            cv=np.zeros_like(yhat)
            for j,k in enumerate(dev):cv[tr==k]=folds[j,tr==k]
            for row in tab('calibration/training_and_validation'):
                if row['strategy']!=law or row['surface']!=road:continue
                assert row['subset'] in [*dev,'development']
                metrics(cv if row['sample']=='cross_validation' else yhat,row)
                nr[1]+=1
        for row in tab('results/matched_factor_check'):
            if row['surface']!=road:continue
            key=(road,row['factor'],row['gain'])
            k=[2.] if row['gain']=='load_proportional' else mats[key]
            i,e=metrics(apply(k,row['factor'])[0],row);nr[2]+=1
            test(row,q95_abs_Nm=np.quantile(abs(e),.95))
    assert nr==[60,40,100]
    print('Matched input, training and validation, factor comparison rows',*nr)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without optimisation flags')
    run(Path(__file__).resolve().parents[1])
