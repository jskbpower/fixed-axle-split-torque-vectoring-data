"""逐圈重算额外试验的计时、轮端约束和分配，并用独立表格核对时间窗事件及横摆响应。"""
from pathlib import Path
from collections import Counter,defaultdict
from math import fsum
import numpy as np
import json
from check_cases import read,integral,motor,pedal,digest,forecast,base

def near(a,b,tol=1.e-8):
    assert abs(float(a)-float(b))<tol,(a,b)

def readsets(root,more,part=False):
    def tab(f):return read(root/(f+'.csv'))
    def diag(f):
        x='diagnostics/'+f+'.csv'
        return read((more if part and f in ('conventional','mesh','mesh_pairs') else root)/x)
    collection=read(more/'additional/index.csv')
    assert len(set(x['trajectory_id'] for x in collection))==len(collection)
    if not part:
        assert Counter(a['study'] for a in collection)==Counter(dry_steps=21,conventional=6,mesh=6,start=6)
    laps={(r['surface'],r['circuit'],r['strategy']):float(r['lap_time_s']) for r in tab('results/surface_transfer')}
    historical={(a['circuit'],a['strategy']):float(a['lap_time_s']) for a in diag('historical_baseline')}
    main=set(r['sha256'] for r in tab('trajectories/index'))
    assert len(laps)==len(main)==70
    coeff={'load_proportional':np.full((4,4),2.)}
    for r in tab('calibration/constant'):
        coeff['constant_'+r['surface']]=np.full((4,4),float(r['gain']))
    for r in tab('calibration/bernstein_coefficients'):
        coeff.setdefault('fitted_'+r['surface'],np.full((4,4),np.nan))[int(r['i']),int(r['j'])]=float(r['coefficient'])
    for r in diag('dry_step_coefficients'):
        coeff.setdefault(r['method'],np.full((4,4),np.nan))[int(r['speed_index']),int(r['demand_index'])]=float(r['coefficient'])
    assert len(coeff)==8 and all(np.isfinite(a).all() for a in coeff.values())
    norm=json.loads((root/'diagnostics/pedal_scales.json').read_text('utf8'))
    extra={};step={};mesh={};seed={}
    max_error=0.;nn=0;ni=0
    for r in collection:
        f=more/r['file']
        check=digest(f)
        assert check==r['sha256'] and check not in main
        main.add(check)
        road,c,m,mode=[r[x] for x in ['surface','circuit','method','study']]
        assert road=='wet' or not m.endswith('_wet')
        assert r['solver_status']=='Solve_Succeeded'
        assert int(r['node_flags'])==int(r['interior_flags'])==0
        assert float(r['max_constraint_violation'])<=1.e-9 and max(float(r[k]) for k in ['max_stationarity','max_complementarity'])<=(1.e-6 if r['study']=='dry_steps' else 1.e-7)
        with np.load(f,allow_pickle=False) as z:
            x,xc,u,uc,dt=integral(z)
        for j,y in [('mesh_nodes',x),('collocation_points',xc)]:assert int(r[j])==y.shape[1]
        nn+=x.shape[1];ni+=xc.shape[1]
        motor(x,u);motor(xc,uc)
        peak=pedal(u,norm);near(peak,r['max_pedal_product'],1.e-9);assert peak<1.e-6
        seconds=fsum(dt)
        near(seconds,r['lap_time_s']);near(seconds+float(r['regularisation']),r['objective'],1.e-7)
        if m=='yaw_rounded_200ms':
            v=x[0];d=u[0]*.65
            l=.92*9.81/v
            def sm(a,b,e):return (np.hypot(a+b,e)-np.hypot(a-b,e))/2
            target=sm(v*u[2]/(3*(1+(v/50.)**2)),l,l*.001)
            raw=(target-x[2])*4000./.2*.75/1.72
            cl,cr=250000./np.maximum(x[7:9],100.)
            pred=np.clip(sm(raw,d,2.5),np.maximum(-d,d-2*cl),np.minimum(d,2*cr-d))
        else:pred=forecast(x,u,coeff[m])[0]
        err=np.max(np.abs(pred-u[4]));assert err<1.e-4,(m,c,err)
        max_error=max(max_error,float(err))
        if mode=='mesh':mesh[float(r['spacing_m']),m]=seconds
        elif mode=='start':seed[road,m]=seconds
        elif mode=='dry_steps':step[c,m]=seconds
        else:
            assert mode=='conventional' and road=='dry'
            extra[c,m]=seconds
    for info,table in [(extra,'conventional'),(step,'dry_step_laps')]:
        rows=diag(table)
        assert len(rows)==len(info)
        for r in rows:
            c,m=r['circuit'],r['method']
            near(info[c,m],r['lap_time_s']);near((historical[c,'equal'] if table=='dry_step_laps' else laps['dry',c,'equal'])-info[c,m],r['saving_s'])
    for m in ('fitted_dry','constant_dry'):mesh[3.,m]=laps['dry','zhejiang',m]
    for r in diag('mesh_pairs'):
        h=float(r['spacing_m'])
        near(mesh[h,'constant_dry'],r['constant_s']);near(mesh[h,'fitted_dry'],r['surface_s'])
        near(mesh[h,'constant_dry']-mesh[h,'fitted_dry'],r['constant_minus_surface_s'])
    for r in diag('initialisation_pairs'):
        s,a,b=r['surface'],r['first'],r['second']
        st=laps[s,'zhejiang',a]-laps[s,'zhejiang',b]
        second=seed[s,a]-seed[s,b]
        near(st,r['main_gap_s']);near(second,r['alternative_gap_s']);near(second-st,r['shift_s'])
    print('Additional laps, nodes, interior points, peak difference error (N m)',len(collection),nn,ni,max_error)
    for k in ('load_proportional','yaw_rounded_200ms'):
        print(k,fsum(laps['dry',c,'equal']-x for (c,m),x in extra.items() if m==k))
    return laps

def times(root,laps):
    def diag(n):return read(root/('diagnostics/'+n+'.csv'))
    subset={'all':[],'development':[],'held_out':[]}
    for row in read(root/'calibration/circuits.csv'):
        c=row['circuit'];subset[c]=[c];subset['all'].append(c);subset[row['role']].append(c)
    old={(r['surface'],r['circuit'],r['strategy']):float(r['archived_time_s']) for r in diag('comparable_cases')}
    assert len(old)==63
    historical={(a['circuit'],a['strategy']):float(a['lap_time_s']) for a in diag('historical_baseline')}
    oldsave={(r['circuit'],r['method']):float(r['saving_s']) for r in diag('dry_step_laps')}
    for r in diag('dry_decomposition'):
        cs=subset[r['subset']]
        k=r['law']+'_dry'
        historic='original_surface' if k=='fitted_dry' else 'original_constant'
        before=fsum(old['dry',c,'equal']-old['dry',c,k] for c in cs)
        fixed=fsum(oldsave[c,historic] for c in cs)
        current=fsum(historical[c,'equal']-historical[c,k] for c in cs)
        prev=current if k=='constant_dry' else fsum(oldsave[c,'refitted_previous_surface'] for c in cs)
        for a,key in zip([before,fixed,prev,current,fixed-before,prev-fixed,current-prev],['archived_nodal_s','archived_law_resolved_s','new_reference_previous_fit_s','new_reference_common_fit_s','constraints_and_resolve_s','new_reference_change_s','calibration_rule_change_s']):
            near(a,r[key])
    sums=defaultdict(list)
    for r in diag('regions'):
        sums[r['surface'],r['subset'],r['strategy'],r['cutoff']].append(float(r['saving_s']))
    assert len(sums)==300
    for (s,part,k,cut),values in sums.items():
        assert len(values)==4
        near(fsum(values),fsum(laps[s,c,'equal']-laps[s,c,k] for c in subset[part]))
    for q in read(root/'results/summary.csv'):
        s,p,k=q['surface'],q['subset'],q['strategy']
        total=lambda m:fsum(laps[s,c,m] for c in subset[p])
        save=total('equal')-total(k)
        near(total(k),q['time_s']);near(save,q['saving_s'])
        near(100*save/(total('equal')-total('free')),q['retained_pct'])
        near(100*save/total('equal'),q['gain_pct'])
    print('Time contrasts, decomposition and region sums OK')

def windows(root):
    def tab(f):return read(root/('validation/'+f+'.csv'))
    gr=defaultdict(dict)
    def key(r):return r['circuit'],r['trajectory_id'],float(r['start_s'])
    def event(v):return int(v) if v else 501
    for x in tab('first_crossings'):
        group=gr[x['model'],x['policy'],x['road']]
        h=event(x['first_exceedance_ms'])
        assert 1<=h<=501 and key(x) not in group
        group[key(x)]=h
    starts=set(gr['reduced','map','dry'])
    assert len(starts)==381 and len(gr)==len(tab('window_counts'))==35
    for row in tab('window_counts'):
        a=gr[row['model'],row['policy'],row['road']]
        assert set(a)==starts
        u=[x for x in a.values() if x<=500]
        assert len(u)==int(row['cross_any']) and sum(x<=200 for x in u)==int(row['cross_by_200ms'])
        if u:near(min(u),row['minimum_ms']);near(np.median(u),row['p50_ms'])
    for a in tab('integration_check'):
        assert int(a['changed'])==0 and int(a['n'])==381
        assert int(a['tick_1ms'])==int(a['tick_half_ms'])==sum(x<=500 for x in gr[a['model'],'map',a['road']].values())
    flags=tab('yaw_switch_points')
    assert len({(x['model'],x['road'],key(x)) for x in flags})==1905
    for r in flags:
        assert event(r['original_ms'])==gr[r['model'],'dyc200',r['road']][key(r)]
    pairs=tab('smooth_comparison')
    assert len(pairs)==5
    for v in pairs:
        cases=[a for a in flags if a['road']==v['road'] and a['model']==v['model']]
        complete=[a for a in cases if not a['original_ms'] and not a['smooth_ms']]
        assert len(complete)==int(v['both_complete']) and len(cases)==int(v['n'])
        changed=sum(bool(a['original_ms'])!=bool(a['smooth_ms']) for a in cases)
        assert changed==int(v['event_diff'])==0
        assert sum(a['original_ms']!=a['smooth_ms'] for a in cases)==int(v['time_or_event_diff'])
        for col in ['driver_yaw','common_yaw']:
            def rootmean(name):return np.sqrt(np.mean([float(a[col+'_'+name+'_mse']) for a in complete]))
            near(rootmean('smooth')-rootmean('hard'),v[col+'_rmse_change_radps'],1e-12)
    print('时间窗事件核对通过',len(starts)*len(gr),len(flags))

    for row in tab('paired_crossings'):
        m,road=row['model'],row['road']
        a,b=gr[m,'map',road],gr[m,row['other_policy'],road]
        tally=Counter((a[k]<=500,b[k]<=500) for k in starts)
        for tag,bit in [('both',(1,1)),('map_only',(1,0)),('other_only',(0,1)),('neither',(0,0))]:
            assert tally[bit]==int(row[tag])
    def vals(rows,key):return np.array([float(q[key]) for q in rows])
    def rms(x):return np.mean(x*x)**.5
    assert len(tab('paired_crossings'))==30
    for source,target,group in [('dry_complete_windows','dry_windows',['model','policy']),('actuator_windows','actuator',['case'])]:
        groups=defaultdict(list)
        for r in tab(source):groups[tuple(r[k] for k in group)].append(r)
        for r in tab(target):
            ident=tuple(r[k] for k in group)
            rows=groups.pop(ident)
            keys=set(map(key,rows))
            assert len(keys)==len(rows)
            if len(group)==1:
                assert keys==starts and len(keys)==int(r['n'])
                for tag,op in [('mae_nm',np.mean),('rms_nm',rms),('instant_max_nm',np.max),('max_slip',np.max)]:
                    near(op(vals(rows,tag)),r[tag])
                near(np.mean(vals(rows,'rate_steps'))/5,r['rate_active_pct'])
                near(rms(vals(rows,'yaw_end_difference_radps')),r['yaw_end_rms_radps'])
            else:
                assert keys=={k for k,h in gr[ident+('dry',)].items() if h==501} and len(keys)==int(r['complete'])
                near(np.mean(vals(rows,'bias_mae_nm')),r['bias_mae_nm'])
                for tag in ['rms_to_lap_radps','rms_to_reference_radps','speed_rms_to_lap_mps']:
                    near(rms(vals(rows,tag)),r[tag])
        assert not groups
    print('Paired classifications, dry window metrics, actuator effects OK')

def nested(root):
    def tab(n):return read(root/(n+'.csv'))
    pos={a['trajectory_id']:a for a in tab('results/surface_transfer')}
    idx={a['trajectory_id']:a for a in tab('trajectories/index')}
    basechecks={a['trajectory_id']:a for a in tab('diagnostics/full_collocation')}
    refits={a['trajectory_id']:a for a in tab('diagnostics/interpolation')}
    def exact(a,b):
        assert all(a[k]==b[k] for k in ['strategy','surface','circuit'])
    seen=set()
    for a in tab('diagnostics/common_constraints'):
        i=a['trajectory_id'];q=pos[i];free=pos[a['reference_id']]
        assert i not in seen and q['strategy']!='free'
        seen.add(i)
        exact(q,a)
        assert free['strategy']=='free' and free['surface']==a['surface'] and free['circuit']==a['circuit']
        assert int(a['common_rows'])>int(a['allocation_rows_removed'])==int(idx[i]['mesh_nodes'])
        assert 0<=float(a['max_violation'])<=1e-9 and abs(float(a['max_change']))<=1e-9
        near(a['clock_error_s'],0);near(a['objective_change'],0)
        near(float(q['lap_time_s'])-float(free['lap_time_s']),a['gap_to_free_s'])
        near(float(q['objective'])-float(free['objective']),a['objective_gap'])
        assert min(float(a[k]) for k in ['gap_to_free_s','objective_gap'])>0
    assert len(seen)==56
    seen=set()
    for a in tab('diagnostics/reinserted_commands'):
        i=a['trajectory_id'];exact(pos[i],a)
        assert i not in seen and int(a['nodes'])==int(idx[i]['mesh_nodes'])
        seen.add(i)
        near(a['old_max_violation'],basechecks[i]['max_constraint_violation'],1e-11)
        near(a['max_change_Nm'],refits[i]['peak_node_Nm'],1e-8)
        assert 0<=float(a['mae_change_Nm'])<=float(a['max_change_Nm'])<=1e-4
        assert max(abs(float(a[k])) for k in ('new_max_violation','bounds_violation','max_law_error_Nm','objective_change'))<=1e-9
    assert seen==set(refits) and len(seen)==42
    print('Common constraints and independent law records OK')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run with assertions enabled')
    lap=readsets(base,base)
    times(base,lap)
    windows(base)
    nested(base)
