"""Fit a documented candidate to training points only, using numpy.

The analytical channel and capacitance equations reproduce the qualified
ngspice 47 VDMOS source. They accelerate fitting; validate_irfp240.py must
independently exercise the resulting card in ngspice before qualification.
"""
import csv
import hashlib
import json
from pathlib import Path
import numpy as np
from spice import ROOT

DATA=ROOT/'reference/irfp240_curves'

def read_curve(name, training=False):
    with (DATA/(name+'.csv')).open() as f: rows=list(csv.DictReader(f))
    if training: rows=[r for r in rows if r['role']=='fit']
    return np.array([float(r['x']) for r in rows]),np.array([float(r['y']) for r in rows]),rows

def least_squares(fun, initial, lower, upper, iterations=100):
    """Bounded damped Gauss-Newton in scaled coordinates; no scipy dependency."""
    lower,upper=np.asarray(lower,float),np.asarray(upper,float)
    span=upper-lower; u=np.clip((np.asarray(initial)-lower)/span,0,1)
    def eval_at(v):
        out=np.asarray(fun(lower+v*span),float)
        if not np.all(np.isfinite(out)): raise FloatingPointError('Nonfinite fit residual')
        return out
    residual=eval_at(u); damping=.01; trace=[]
    for k in range(iterations):
        cost=float(residual@residual)
        jac=np.empty((len(residual),len(u)))
        for j in range(len(u)):
            trial=u.copy(); step=1e-5 if u[j]<.99999 else -1e-5; trial[j]+=step
            jac[:,j]=(eval_at(trial)-residual)/step
        lhs=jac.T@jac; diag=np.maximum(np.diag(lhs),1e-8)
        delta=np.linalg.solve(lhs+damping*np.diag(diag),-jac.T@residual)
        trial=np.clip(u+delta,0,1); candidate=eval_at(trial)
        new_cost=float(candidate@candidate)
        trace.append(dict(iteration=k,cost=cost,damping=damping))
        if new_cost<cost:
            change=np.max(abs(trial-u)); u,residual=trial,candidate
            damping=max(damping/3,1e-9)
            if change<1e-7 or cost-new_cost<1e-12: break
        else:
            damping*=8
            if damping>1e14: break
    return lower+u*span,dict(cost=float(residual@residual),iterations=len(trace),trace=trace)

def channel_params(p,temp):
    dt=np.asarray(temp)-25
    return (p['VTO']+p['TCVTH']*dt,p['KP']*((np.asarray(temp)+273.15)/298.15)**p['MU'],
            p['RD']*(1+p['TRD1']*dt+p['TRD2']*dt*dt))

def intrinsic(vds,vgs,threshold,beta,p):
    over=vgs-threshold
    eff=.1*np.logaddexp(0,over/.1)
    gain=beta*(1+p['LAMBDA']*vds)/(1+p['THETA']*np.maximum(over,0))
    return gain*np.where(eff<=vds,.5*eff*eff,vds*(eff-.5*vds))

def current(vds,vgs,temp,p):
    vds,vgs,temp=np.broadcast_arrays(np.asarray(vds,float),np.asarray(vgs,float),np.asarray(temp,float))
    threshold,beta,rd=channel_params(p,temp)
    low=np.zeros_like(vds); high=vds/(rd+p['RS'])
    for _ in range(55):
        mid=(low+high)/2
        predicted=intrinsic(np.maximum(vds-mid*(rd+p['RS']),0),vgs-mid*p['RS'],threshold,beta,p)
        high=np.where(mid>predicted,mid,high); low=np.where(mid<=predicted,mid,low)
    return (low+high)/2

def on_resistance(temp,p,amps=18):
    temp=np.asarray(temp,float); threshold,beta,rd=channel_params(p,temp)
    vg=10-amps*p['RS']; lo=np.zeros_like(temp); hi=np.full_like(temp,200.)
    for _ in range(55):
        mid=(lo+hi)/2; pred=intrinsic(mid,vg,threshold,beta,p)
        hi=np.where(pred>amps,mid,hi);lo=np.where(pred<=amps,mid,lo)
    return (lo+hi)/(2*amps)+rd+p['RS']

def diode_voltage(amps,temp,p):
    tempK=np.asarray(temp)+273.15; vt=8.617333262145e-5*tempK
    sat=p['IS']*np.exp((tempK/298.15-1)*p['EG']/(p['N']*vt)
                       +p['XTI']/p['N']*np.log(tempK/298.15))
    return p['N']*vt*np.log1p(np.asarray(amps)/sat)+np.asarray(amps)*p['RB']*(1+p['TRB1']*(tempK-298.15))

def capacitances(voltage,p):
    voltage=np.asarray(voltage)
    s=(p['CGDMAX']-p['CGDMIN'])/(1+np.pi/2)
    crss=p['CGDMIN']+s*(np.pi/2-np.arctan(p['A']*voltage))
    cds=p['CJO']/(1+voltage/p['VJ'])**p['M']
    return dict(ciss=p['CGS']+crss,crss=crss,coss=cds+crss)

def cauer_response(t,resistances,capacities):
    r,c=np.asarray(resistances),np.asarray(capacities)
    g=np.zeros((len(r),len(r)))
    for j in range(len(r)):
        g[j,j]+=1/r[j]
        if j<len(r)-1:
            g[j+1,j+1]+=1/r[j]; g[j,j+1]-=1/r[j];g[j+1,j]-=1/r[j]
    inv=1/np.sqrt(c)
    values,vectors=np.linalg.eigh(-g*inv[:,None]*inv[None,:])
    weights=vectors[0,:]**2/(-values*c[0])
    return np.sum(weights[None,:]*(-np.expm1(np.asarray(t)[:,None]*values[None,:])),axis=1)

def card(p,name='IRFP240_FIT'):
    return '.model '+name+' VDMOS Nchan\n'+'\n'.join('+ '+ ' '.join(f'{k}={p[k]:.12g}' for k in list(p)[i:i+5]) for i in range(0,len(p),5))+'\n'

def thermal_block(r,c):
    lines=['.subckt IRFP240_THERMAL tj tc']
    for j,(res,cap) in enumerate(zip(r,c)):
        node='tj' if j==0 else f'th{j}'
        following='tc' if j==len(r)-1 else f'th{j+1}'
        lines += [f'RTH{j} {node} {following} {res:.12g}',f'CTH{j} {node} 0 {cap:.12g}']
    return '\n'.join(lines+['.ends IRFP240_THERMAL',''])

def run():
    out=ROOT/'results/irfp240_calibration';out.mkdir(parents=True,exist_ok=True)
    (out/'fit_parameters.json').unlink(missing_ok=True)
    p=dict(VTO=4.1,KP=7.,THETA=.04,RD=.08,RS=.01,RG=1.,LAMBDA=.002,
           TCVTH=-.008,MU=-1.5,TRD1=.008,TRD2=.000025,TNOM=25.,KSUBTHRES=.1,
           IS=1e-10,N=1.4,RB=.008,EG=1.11,XTI=3.,TRB1=.001,
           CGS=1.2e-9,CGDMIN=1e-12,CGDMAX=3.5e-9,A=.2,CJO=2e-9,VJ=.8,M=.5,
           BV=200.,IBV=.00025,TT=0.,RTHJC=1e12,RTHCA=1e12,CTHJ=1e-15)
    # TT is deliberately zero until a separately qualified recovery fit exists.
    names=['VTO','KP','THETA','RD','LAMBDA','TCVTH','MU','TRD1','TRD2']
    bounds=([3.6,3,0,.02,0,-.015,-4,0,0],[4.6,20,.35,.18,.015,-.001,0,.02,.0001])
    sets=[(name,*read_curve(name,True)[:2]) for name in ['transfer_25','transfer_150','output_7V']]
    rt,ry,_=read_curve('rds_normalized',True)
    def dc_residual(x):
        q=dict(p,**dict(zip(names,x))); e=[]
        for name,a,b in sets:
            temp=150 if name.endswith('150') else 25
            pred=current(a,7,temp,q) if name.startswith('output') else current(50,a,temp,q)
            e.extend((pred-b)/np.maximum(b,1)/np.sqrt(len(a)))
        norm=on_resistance(rt,q)/on_resistance(25.,q)
        e.extend((norm-ry)/ry/np.sqrt(len(rt)))
        # Tabulated maximum is only a one-sided constraint, never a target.
        e.append(max(float(on_resistance(25.,q,12))/.18-1,0))
        return np.asarray(e)
    dc,dc_trace=least_squares(dc_residual,[p[n] for n in names],*bounds)
    p.update(zip(names,dc)); print('DC fit',dc_trace['cost'],flush=True)

    names=['IS','N','RB','EG','TRB1']
    def decode_diode(x):
        return dict(p,IS=10**x[0],N=x[1],RB=10**x[2],EG=x[3],TRB1=x[4])
    sets=[(temp,*read_curve(f'diode_{temp}',True)[:2]) for temp in [25,150]]
    def diode_residual(x):
        q=decode_diode(x)
        return np.concatenate([(diode_voltage(amps,temp,q)-volts)/.04/np.sqrt(len(amps)) for temp,volts,amps in sets])
    dv,diode_trace=least_squares(diode_residual,[-10,1.4,np.log10(.008),1.11,.001],
        [-16,1,-4,.6,-.003],[ -5,3,-1,1.3,.01])
    q=decode_diode(dv);p.update({n:q[n] for n in names});print('Diode fit',diode_trace['cost'],flush=True)

    def decode_cap(x):
        return dict(p,CGS=x[0]*1e-9,CGDMIN=x[1]*1e-12,CGDMAX=x[2]*1e-9,
                    A=10**x[3],CJO=x[4]*1e-9,VJ=x[5],M=x[6])
    sets=[(name,*read_curve(name,True)[:2]) for name in ['ciss','coss','crss']]
    def cap_residual(x):
        q=decode_cap(x)
        return np.concatenate([(capacitances(v,q)[name]*1e12-y)/np.maximum(y,100)/np.sqrt(len(y)) for name,v,y in sets])
    cv,cap_trace=least_squares(cap_residual,[1.2,1,3.5,np.log10(.2),2,.8,.5],
        [.5,0,1,-2,.1,.1,.2],[2,100,12,1,10,10,1.5])
    q=decode_cap(cv);p.update({n:q[n] for n in ['CGS','CGDMIN','CGDMAX','A','CJO','VJ','M']})
    print('Capacitance fit',cap_trace['cost'],flush=True)

    t,z,_=read_curve('zth_single_pulse',True)
    def decode_thermal(x):
        weights=np.exp(np.r_[x[:4],0]);return .83*weights/weights.sum(),np.exp(x[4:])
    def thermal_residual(x):
        r,c=decode_thermal(x);return np.log(cauer_response(t,r,c)/z)
    start=np.r_[np.log(np.array([.02,.05,.1,.2])/.46),np.log([.0006,.003,.01,.04,.12])]
    tv,thermal_trace=least_squares(thermal_residual,start,[-9]*4+[-12]*5,[5]*4+[3]*5,iterations=180)
    r,c=decode_thermal(tv)
    print('Thermal fit',thermal_trace['cost'],flush=True)
    taus=np.logspace(-6,0,2000)
    single=.83*(-np.expm1(-t[:,None]/taus[None,:]))
    errors=np.mean(np.log(single/z[:,None])**2,axis=0); best=int(np.argmin(errors))
    fitted=dict(model='IRFP240_FIT',status='candidate awaiting independent ngspice validation',
        parameters={k:float(v) for k,v in p.items()},thermal_R_K_per_W=r.tolist(),thermal_C_J_per_K=c.tolist(),
        thermal_reference='Maximum effective impedance from Figure 11, absolute K/W; total R fixed to the specified 0.83 K/W maximum',
        fit_traces=dict(dc=dc_trace,diode=diode_trace,capacitance=cap_trace,thermal=thermal_trace),
        single_pole_comparison=dict(best_tau_s=float(taus[best]),best_C_J_per_K=float(taus[best]/.83),
                                    training_log_rms=float(np.sqrt(errors[best]))),
        source_sha256={name:hashlib.sha256((ROOT/'reference'/name).read_bytes()).hexdigest()
                       for name in ['irfp240_digitization.json','irfp240_acceptance.json']},
        limitations=['Not a manufacturer model or hardware validation.',
            'Typical electrical curves combined with a maximum-envelope thermal network.',
            'Internal thermal paths are disabled; the external fitted Cauer network supplies junction-to-case impedance.',
            'RG=1 ohm is an estimate; switching timing is not calibrated.',
            'TT=0 disables stored-charge recovery until the independent recovery stage is implemented.',
            'RS=.01 ohm is a fixed regularization assumption; fitting does not uniquely identify physical resistances.',
            'No independently measured electrical curves at intermediate temperatures.'])
    (out/'fit_parameters.json').write_text(json.dumps(fitted,indent=2))
    header='* IRFP240 datasheet-derived candidate, NOT a manufacturer or hardware-validated model.\n'
    header+='* ngspice 47 only. Thermal ports are absolute degC.\n'
    header+='* TT=0: reverse recovery is NOT calibrated. RG is estimated.\n'
    header+='* Use IRFP240_ET wrapper for self heating; native thermal RC paths disabled.\n'
    model=header+card(p)+thermal_block(r,c)+'''.subckt IRFP240_ET d g s tj tc
Mcore d g s tj tc IRFP240_FIT thermal
XTHERM tj tc IRFP240_THERMAL
.ends IRFP240_ET
'''
    (ROOT/'models/irfp240_candidate.lib').write_text(model)
    print(json.dumps({k:float(v) for k,v in p.items()},indent=2))

if __name__=='__main__': run()
