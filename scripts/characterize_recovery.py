"""Controlled body-diode commutation; definitions explicit, no fitted recovery claim."""
import json
import hashlib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from spice import ROOT, executable, simulate, version
from fit_irfp240 import card

OUT=ROOT/'results/reverse_recovery'
START=2e-6

def crossing(t,y,level,start=0,direction='down'):
    good=np.where((t[:-1]>=start) & ((y[:-1]>=level)&(y[1:]<level) if direction=='down' else (y[:-1]<=level)&(y[1:]>level)))[0]
    if not len(good): raise ValueError(f'Missing {direction} crossing at {level}')
    k=int(good[0])
    return float(t[k]+(level-y[k])*(t[k+1]-t[k])/(y[k+1]-y[k]))

def integral(t,y,a,b):
    inside=(t>a)&(t<b)
    tx=np.r_[a,t[inside],b];yx=np.r_[np.interp(a,t,y),y[inside],np.interp(b,t,y)]
    return float(np.trapezoid(yx,tx))

def extract(data,forward,start=START):
    t,amps,voltage=data[:,0],data[:,1],data[:,2]
    t0=crossing(t,amps,0,start)
    ids=np.where(t>=t0)[0];peak_index=ids[np.argmin(amps[ids])]
    peak=float(-amps[peak_index]); tp=float(t[peak_index])
    if peak<=0: raise ValueError('No reverse current peak')
    tail={}
    for fraction in [.75,.25,.1,.02]:
        tail[str(fraction)]=crossing(t,amps,-peak*fraction,tp,'up')
    extrap=tail['0.25']+.5*(tail['0.25']-tail['0.75'])
    ramp=(t>=start)&(t<t0)&(amps>=.1*forward)&(amps<=.9*forward)
    if ramp.sum()<3: raise ValueError('Insufficient measured ramp samples')
    slope=float(-np.polyfit(t[ramp]-start,amps[ramp],1)[0])
    pre=(t>=start*.5)&(t<start*.9)
    return dict(zero_crossing_s=t0,peak_time_s=tp,peak_reverse_A=peak,
                trr_25_s=tail['0.25']-t0,trr_10_s=tail['0.1']-t0,
                trr_extrapolated_75_25_s=extrap-t0,
                qrr_25_C=integral(t,np.maximum(-amps,0),t0,tail['0.25']),
                qrr_10_C=integral(t,np.maximum(-amps,0),t0,tail['0.1']),
                qrr_full_window_C=integral(t,np.maximum(-amps,0),t0,t[-1]),
                measured_slew_A_per_s=slope,forward_A=float(np.mean(amps[pre])),
                final_reverse_V=float(voltage[-1]),final_current_A=float(amps[-1]),
                tail_2pct_s=tail['0.02'])

def fixture(p,tt,vp,forward=18,slew=100e6,bus=100,temp=25,step=1e-9,tight=False):
    model=card(dict(p,TT=tt,VP=vp),name='IRFP240_RR')
    ramp_end=START+(forward+60)/slew
    body=model+f'''
M1 d 0 0 IRFP240_RR temp={temp}
VSENSE comm d 0
IF comm 0 {forward}
VCM drive comm 0
ICOM 0 drive PWL(0 0 {START:.12g} 0 {ramp_end:.12g} {forward+60} 8u {forward+60})
VREVERSE bus 0 {bus}
BCLAMP comm bus I=v(comm,bus)*(1+v(comm,bus)/sqrt(v(comm,bus)*v(comm,bus)+1e-4))/.04
.temp {temp}
'''
    body+='\n.options method=gear maxord=2\n'
    control=('option reltol=5e-7 abstol=5e-13 vntol=5e-9\n' if tight else '')
    control+=f'tran {step:.12g} 8u 0 {step:.12g}\nlet ifwd=-i(vsense)\nwrdata data.txt ifwd v(d) i(vreverse) i(vcm)'
    return body,control

def extraction_test():
    # A triangle with known area and linear recovery tail, on a nonuniform grid.
    t=np.r_[np.linspace(0,2e-6,87,endpoint=False),np.linspace(2e-6,5e-6,263)]
    amps=np.interp(t,[0,1e-6,2e-6,3e-6,4e-6,5e-6],[10,10,0,-10,0,0])
    # Insert exact breakpoints to avoid integration across a missed corner.
    t=np.unique(np.r_[t,[1e-6,2e-6,3e-6,4e-6]])
    amps=np.interp(t,[0,1e-6,2e-6,3e-6,4e-6,5e-6],[10,10,0,-10,0,0])
    m=extract(np.column_stack([t,amps,np.zeros_like(t)]),10,start=1e-6)
    assert abs(m['qrr_full_window_C']/10e-6-1)<1e-10
    assert abs(m['trr_10_s']/1.9e-6-1)<1e-10
    assert abs(m['trr_extrapolated_75_25_s']/2e-6-1)<1e-10
    assert abs(m['measured_slew_A_per_s']/1e7-1)<1e-10
    try: crossing(t,np.ones_like(t),0)
    except ValueError: pass
    else: raise AssertionError('A missing crossing must not be silently accepted')

def run():
    extraction_test()
    protocol_path=ROOT/'reference/reverse_recovery_protocol.json'
    protocol=json.loads(protocol_path.read_text())
    fit_path=ROOT/'results/irfp240_calibration/fit_parameters.json'
    fit=json.loads(fit_path.read_text());p=fit['parameters']
    OUT.mkdir(parents=True,exist_ok=True)
    (OUT/'summary.json').unlink(missing_ok=True)
    result=dict(status='running',device='IRFP240',base_fit_sha256=hashlib.sha256(fit_path.read_bytes()).hexdigest(),
                protocol_sha256=hashlib.sha256(protocol_path.read_bytes()).hexdigest(),
                recovery_calibrated=False,extraction_analytical_test_passed=True,cases=[],checks=[],metrics=[])
    exe=executable()
    if version(exe)!='47': raise RuntimeError('Requires ngspice 47')
    def execute(name,**args):
        body,control=fixture(p,**args)
        data,meta=simulate(name,body,control,exe,OUT)
        result['cases'].append(meta)
        m=extract(data,args.get('forward',18));m.update(name=name,settings=args)
        result['metrics'].append(m)
        kcl=float(np.max(abs(-data[:,1]+data[:,3]+args.get('forward',18)-data[:,4])))
        for label,value,limit in [('forward current',abs(m['forward_A']/args.get('forward',18)-1),.002),
                                  ('current slew',abs(m['measured_slew_A_per_s']/args.get('slew',100e6)-1),.02),
                                  ('terminal KCL',kcl,1e-5),
                                  ('settled reverse current',abs(m['final_current_A']),.001),
                                  ('reverse clamp voltage',abs(m['final_reverse_V']/args.get('bus',100)-1),.03)]:
            result['checks'].append(dict(name=name+' '+label,value=value,limit=limit,passed=value<=limit))
        np.savetxt(OUT/(name+'.csv'),data,delimiter=',',header='time_s,forward_diode_A,drain_V,clamp_A,commutator_A',comments='')
        return data,m
    waves=[]
    for tt,vp in [(0,0),(100e-9,0),(250e-9,0),(250e-9,.1),(250e-9,1),(500e-9,.1)]:
        name=f'tt{tt*1e9:.0f}ns_vp{vp:g}'
        data,m=execute(name,tt=tt,vp=vp)
        waves.append((name,data,m))
    # Fixed exploratory setting chosen in the protocol, not selected by
    # agreement with the two datasheet numbers.
    selected=waves[3][2]
    refined,ref=execute('refined',tt=250e-9,vp=.1,step=.5e-9,tight=True)
    for key in ['qrr_10_C','qrr_full_window_C','trr_10_s','peak_reverse_A']:
        relative=abs(selected[key]/ref[key]-1)
        result['checks'].append(dict(name='numerical refinement '+key,value=relative,limit=.02,passed=relative<=.02))
    for name,args in [('half_slew',dict(slew=50e6)),('double_slew',dict(slew=200e6)),
                      ('half_current',dict(forward=9)),('half_bus',dict(bus=50)),
                      ('temperature_125C',dict(temp=125))]:
        execute(name,tt=250e-9,vp=.1,**args)
    fig,axes=plt.subplots(2,1,figsize=(10,8),constrained_layout=True)
    for name,data,m in waves:
        axes[0].plot((data[:,0]-START)*1e6,data[:,1],label=name)
        axes[1].plot((data[:,0]-START)*1e6,data[:,2],label=name)
    axes[0].set(ylabel='Forward diode current (A)',xlim=(-.05,1.3))
    axes[1].set(ylabel='Drain voltage (V)',xlabel='Time from commutation start (us)',xlim=(-.05,1.3))
    for ax in axes: ax.grid(alpha=.25);ax.legend(fontsize=8)
    fig.suptitle('Controlled reverse recovery: illustrative TT / VP settings, not fitted to hardware')
    fig.savefig(OUT/'reverse_recovery.png',dpi=150);plt.close(fig)
    result['failed_checks']=[c['name'] for c in result['checks'] if not c['passed']]
    result['passed']=not result['failed_checks']
    result['status']='fixture and measurement checks passed; recovery parameters remain uncalibrated' if result['passed'] else 'fixture validation failed'
    result['datasheet_context']=protocol['datasheet_context']
    (OUT/'summary.json').write_text(json.dumps(result,indent=2))
    print(json.dumps(dict(status=result['status'],cases=len(result['cases']),checks=len(result['checks']),
                         failed=result['failed_checks'],illustrative_case=ref),indent=2))
    return result['passed']

if __name__=='__main__':
    raise SystemExit(0 if run() else 1)
