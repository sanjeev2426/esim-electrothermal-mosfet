"""Isothermal double-pulse workflow; switching predictions remain provisional."""
import argparse, hashlib, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from spice import ROOT, executable, simulate, version
from fit_irfp240 import card

OUT=ROOT/'results/double_pulse'
COLUMNS=['time_s','vds_V','vgs_V','drain_A','diode_reverse_A','load_A','bus_V',
         'gate_A','package_drain_V','driver_V','driver_A','source_A',
         'capacitor_V','busloop_A','gatelead_A','upper_source_A','bus_source_A',
         'supply_V','feed_node_V','loop_node_V','load_node_V','source_resistor_V',
         'gate_resistor_V','upper_vds_V']

def model_cards():
    source=ROOT/'results/irfp240_calibration/fit_parameters.json'
    return json.loads(source.read_text())['parameters'],source

def parameters(**kwargs):
    base=dict(bus=100.,target_current=18.,rg=9.1,temp=25.,load_L=100e-6,load_R=.05,
              bus_L=20e-9,bus_R=.02,drain_L=5e-9,source_L=13e-9,gate_L=10e-9,
              source_R=.005,dc_C=100e-6,dc_ESR=.02,feed_R=1.,tt=250e-9,vp=.1,
              gate_V=10.,edge=10e-9,deadtime=2e-6,second_width=1.5e-6,
              step=1e-9,method='gear',tight=False)
    base.update(kwargs)
    return base

def timing(c):
    on1=.5e-6
    off1=on1+c['edge']+c['target_current']*c['load_L']/c['bus']
    on2=off1+c['edge']+c['deadtime']
    off2=on2+c['edge']+c['second_width']
    return dict(on1=on1,off1=off1,on2=on2,off2=off2,stop=off2+2e-6)

def drive_value(c):
    t=timing(c);edge=c['edge'];g=c['gate_V']
    points=[(0,0),(t['on1'],0),(t['on1']+edge,g),(t['off1'],g),
            (t['off1']+edge,0),(t['on2'],0),(t['on2']+edge,g),
            (t['off2'],g),(t['off2']+edge,0),(t['stop'],0)]
    return 'PWL('+' '.join(f'{a:.12g} {b:.12g}' for a,b in points)+')'

def components(c):
    return [
        ('VBUS','supply','0',f'{c["bus"]:.12g}'),
        ('RFEED','supply','feed',f'{c["feed_R"]:.12g}'),
        ('RESR','feed','cap',f'{c["dc_ESR"]:.12g}'),
        ('CDC','cap','0',f'{c["dc_C"]:.12g}'),
        ('LBUS','feed','loop',f'{c["bus_L"]:.12g}'),
        ('RBUS','loop','bus',f'{c["bus_R"]:.12g}'),
        ('LLOAD','bus','load',f'{c["load_L"]:.12g}'),
        ('RLOAD','load','sw',f'{c["load_R"]:.12g}'),
        ('VDL','sw','dl','0'),
        ('LD','dl','d',f'{c["drain_L"]:.12g}'),
        ('LS','s','sr',f'{c["source_L"]:.12g}'),
        ('RSOURCE','sr','0',f'{c["source_R"]:.12g}'),
        ('VDRIVE','drive','0',drive_value(c)),
        ('RG','drive','gr',f'{c["rg"]:.12g}'),
        ('LG','gr','gm',f'{c["gate_L"]:.12g}'),
        ('VGSENSE','gm','g','0'),
        ('VDH','bus','dhlead','0'),
        ('LDH','dhlead','dh',f'{c["drain_L"]:.12g}'),
        ('LSH','sh','sw',f'{c["source_L"]:.12g}')]

def fixture(c):
    p,_=model_cards()
    text='* Exploratory DPT; upper recovery TT/VP assumed.\n'
    text+=card(p,'DPT_LOW')+card(dict(p,TT=c['tt'],VP=c['vp']),'DPT_UPPER')
    text+='\n'.join(' '.join(row) for row in components(c))
    text+=f'\nMLOW d g s DPT_LOW temp={c["temp"]}\nMHIGH dh sh sh DPT_UPPER temp={c["temp"]}\n'
    text+=f'.temp {c["temp"]}\n.options method={c["method"]} maxord=2\n'
    return text,control(c)

def control(c):
    cmd=f'option reltol={1e-4 if c["tight"] else 1e-3} abstol=1e-12 vntol=1e-6\n'
    cmd+=f'tran {c["step"]:.12g} {timing(c)["stop"]:.12g} 0 {c["step"]:.12g}\n'
    cmd+='let vds=v(d)-v(s)\nlet vgs=v(g)-v(s)\nlet vhigh=v(dh)-v(sh)\n'
    cmd+='wrdata data.txt vds vgs i(vdl) i(vdh) i(lload) v(bus) i(vgsense) v(sw) v(drive) i(vdrive) i(ls) v(cap) i(lbus) i(lg) i(lsh) i(vbus) v(supply) v(feed) v(loop) v(load) v(sr) v(gr) vhigh'
    return cmd

def crossing(t,y,threshold,a,b,direction):
    if a>=b:raise ValueError('Reversed crossing window')
    idx=np.where((t[:-1]>=a)&(t[1:]<=b)&
                 (((y[:-1]<=threshold)&(y[1:]>threshold)) if direction=='up'
                  else ((y[:-1]>=threshold)&(y[1:]<threshold))))[0]
    if not len(idx):raise ValueError(f'Missing {direction} crossing at {threshold:g} in {a:g}..{b:g}')
    k=int(idx[0]);return float(t[k]+(threshold-y[k])*(t[k+1]-t[k])/(y[k+1]-y[k]))

def integral(t,y,a,b):
    if not t[0]<=a<b<=t[-1]:raise ValueError('Integration outside trace or nonpositive window')
    mask=(t>a)&(t<b);tx=np.r_[a,t[mask],b];yx=np.r_[np.interp(a,t,y),y[mask],np.interp(b,t,y)]
    return float(np.trapezoid(yx,tx))

def extract(data,c):
    if data.shape[1]!=len(COLUMNS):raise ValueError('Unexpected vector count')
    w=dict(zip(COLUMNS,data.T));t=w['time_s'];events=timing(c)
    ds=w['vds_V'];ids=w['drain_A'];gs=w['vgs_V'];ih=w['diode_reverse_A']
    ion=float(np.interp(events['on2']-50e-9,t,w['load_A']))
    command_ioff=float(np.interp(events['off1']-50e-9,t,w['load_A']))
    bus=float(np.interp(events['on2']-50e-9,t,w['bus_V']))
    power=ds*ids
    off_start=crossing(t,ds,.1*bus,events['off1'],events['off1']+1e-6,'up')
    ioff=float(np.interp(off_start,t,w['load_A']))
    on_start=crossing(t,ids,.1*ion,events['on2'],events['on2']+1e-6,'up')
    on_end=crossing(t,ds,.1*bus,on_start,events['on2']+1e-6,'down')
    off_end=crossing(t,ids,.1*ioff,off_start,events['off1']+1e-6,'down')
    windows=dict(on=[on_start,on_end],off=[off_start,off_end])
    metrics=dict(actual_turn_on_current_A=ion,actual_turn_off_current_A=ioff,command_turn_off_current_A=command_ioff,
                 Eon_J=integral(t,power,*windows['on']),Eoff_J=integral(t,power,*windows['off']),
                 gate_on_energy_J=integral(t,gs*w['gate_A'],*windows['on']),
                 gate_off_energy_J=integral(t,gs*w['gate_A'],*windows['off']),
                 windows_s=windows,bus_at_turn_on_V=bus)
    for frac in [.05,.2]:
        a=crossing(t,ids,frac*ion,events['on2'],events['on2']+1e-6,'up')
        b=crossing(t,ds,frac*bus,a,events['on2']+1e-6,'down')
        x=crossing(t,ds,frac*bus,events['off1'],events['off1']+1e-6,'up')
        y=crossing(t,ids,frac*ioff,x,events['off1']+1e-6,'down')
        metrics[f'energy_endpoints_{frac:g}']=dict(Eon_J=integral(t,power,a,b),Eoff_J=integral(t,power,x,y))
    rr_window=(t>=events['on2'])&(t<=events['on2']+1e-6)
    off_window=(t>=events['off1'])&(t<=events['off1']+1e-6)
    metrics.update(peak_reverse_A=float(ih[rr_window].max()),
                   reverse_terminal_charge_C=integral(t,np.maximum(ih,0),events['on2'],events['on2']+1e-6),
                   peak_drain_current_A=float(ids[rr_window].max()),
                   peak_vds_V=float(ds[off_window].max()),
                   peak_vds_full_sequence_V=float(ds.max()),
                   peak_package_voltage_V=float(w['package_drain_V'][off_window].max()),
                   vgs_min_V=float(gs.min()),vgs_max_V=float(gs.max()),
                   residual_diode_current_A=float(np.mean(ih[(t>events['on2']+.9e-6)&(t<events['on2']+1e-6)])))
    metrics['switch_kcl_A']=float(np.max(abs(w['load_A']+w['upper_source_A']-ids)))
    metrics['source_kcl_A']=float(np.max(abs(ids+w['gate_A']-w['source_A'])))
    storage=.5*(c['load_L']*w['load_A']**2+c['bus_L']*w['busloop_A']**2+
        c['drain_L']*(ids**2+ih**2)+c['source_L']*(w['source_A']**2+w['upper_source_A']**2)+
        c['gate_L']*w['gatelead_A']**2+c['dc_C']*w['capacitor_V']**2)
    resistor=((w['supply_V']-w['feed_node_V'])**2/c['feed_R']+
        (w['feed_node_V']-w['capacitor_V'])**2/c['dc_ESR']+
        (w['loop_node_V']-w['bus_V'])**2/c['bus_R']+
        (w['load_node_V']-w['package_drain_V'])**2/c['load_R']+
        w['source_resistor_V']**2/c['source_R']+
        (w['driver_V']-w['gate_resistor_V'])**2/c['rg'])
    sources=-(w['supply_V']*w['bus_source_A']+w['driver_V']*w['driver_A'])
    mos=power+gs*w['gate_A']+w['upper_vds_V']*ih
    es=float(np.trapezoid(sources,t));er=float(np.trapezoid(resistor,t));em=float(np.trapezoid(mos,t))
    delta=float(storage[-1]-storage[0])
    metrics['network_energy']=dict(source_J=es,resistors_J=er,mos_terminal_J=em,external_storage_change_J=delta,
                                  residual_J=es-er-em-delta,
                                  relative_residual=abs(es-er-em-delta)/max(abs(es),abs(delta),1e-12))
    return metrics

def run_case(name,c,exe):
    body,cmd=fixture(c);data,meta=simulate(name,body,cmd,exe,OUT,timeout=120)
    metrics=extract(data,c)
    np.savetxt(OUT/(name+'.csv'),data,delimiter=',',header=','.join(COLUMNS),comments='')
    return data,dict(name=name,settings=c,simulation=meta,metrics=metrics)


METRICS=['Eon_J','Eoff_J','peak_vds_V','peak_reverse_A','reverse_terminal_charge_C']
PROTOCOL={
 'version':2,'scope':'isothermal switching workflow, not hardware-calibrated switching loss',
 'temperature_meaning':'both model junction temperatures fixed throughout each pulse sequence',
 'reference_model':'original candidate; revision 2 not promoted',
 'matrix':{'target_current_A':[6,12,18],'gate_R_ohm':[4.7,9.1,22],'junction_C':[25,75,125]},
 'criteria':{'current_target_fraction':.10,'current_pair_fraction':.02,'kcl_A':1e-5,
             'energy_balance_fraction':.005,'residual_diode_A':.01,'peak_vds_limit_V':180,
             'gate_absolute_limit_V':20,'refinement_fraction':.02,'export_agreement_fraction':.002},
 'energy_windows':'First turn-off: VDS rising through 10% of bus to ID falling through 10% of load current at the VDS 10% rising crossing. Second turn-on: ID rising through 10% of pre-on load current to VDS falling through 10% of bus.',
 'energy_sign':'Signed integral VDS*ID; gate-port energy reported separately. Terminal switching energy is not automatically irreversible heat.',
 'sensitivity':'5% and 20% endpoint energies; timestep 1/.5/.25 ns; relative tolerance 1e-3/1e-4; Gear/trapezoidal; assumed TT=0 versus 250 ns; loop inductance 10/20/40 nH.',
 'upper_recovery':'TT=250 ns, VP=.1 illustrative; Q includes displacement current, positive reverse-current area over fixed 1 us window',
 'parasitics':'LD=5 nH and LS=13 nH per device from Vishay package table. Gate L, bus L, all external resistances and storage components are declared fixture assumptions.',
 'very_tight_solver_limit':'Initial probes using reltol=1e-6 and vntol=1e-8 failed at PWL breakpoints. Logs retained. Accepted settings require independent refinement and energy-balance checks.',
 'sources':['https://www.vishay.com/docs/91210/irfp240.pdf',
            'https://www.tek.com/en/documents/application-note/double-pulse-test-tektronix-afg31000-arbitrary-function-generator']}
def protocol():
    path=ROOT/'reference/double_pulse_protocol.json'
    text=json.dumps(PROTOCOL,indent=2)+'\n'
    if path.exists() and path.read_text()!=text:raise RuntimeError('Protocol changed: version and document any change before rerun')
    if not path.exists():path.write_text(text)
    return path

def extraction_tests():
    t=np.array([0.,.2,.7,1.,1.3,1.7,2.])
    # Signed linear power -3..+1 W over two seconds has integral -2 J.
    assert abs(integral(t,2*t-3,.1,1.9)+1.8)<1e-12
    assert abs(crossing(t,2*t-3,-1,.1,1.9,'up')-1)<1e-12
    for action in [lambda:crossing(t,np.ones_like(t),0,0,2,'up'),lambda:integral(t,t,-1,1)]:
        try:action()
        except ValueError:continue
        raise AssertionError('Invalid extraction input was accepted')
    return dict(name='analytical_extraction',passed=True,details='Signed integral, interpolated crossing, missing crossing and out-of-range rejection')

def case_checks(result):
    c=result['settings'];m=result['metrics'];lim=PROTOCOL['criteria'];checks=[]
    def check(label,value,limit,passed=None):
        checks.append(dict(name=result['name']+'/'+label,value=value,limit=limit,
                           passed=bool(value<=limit if passed is None else passed)))
    check('load_target',abs(m['actual_turn_off_current_A']/c['target_current']-1),lim['current_target_fraction'])
    check('paired_current',abs(m['actual_turn_on_current_A']/m['actual_turn_off_current_A']-1),lim['current_pair_fraction'])
    for key in ['switch_kcl_A','source_kcl_A']:check(key,m[key],lim['kcl_A'])
    check('network_energy',m['network_energy']['relative_residual'],lim['energy_balance_fraction'])
    check('diode_settled',abs(m['residual_diode_current_A']),lim['residual_diode_A'])
    check('vds_guard',m['peak_vds_full_sequence_V'],lim['peak_vds_limit_V'])
    check('gate_guard',max(abs(m['vgs_min_V']),abs(m['vgs_max_V'])),lim['gate_absolute_limit_V'])
    check('positive_nominal_switching_energy',min(m['Eon_J'],m['Eoff_J']),0,min(m['Eon_J'],m['Eoff_J'])>0)
    return checks

def plots(data,results):
    w=dict(zip(COLUMNS,data.T));t=w['time_s'];c=parameters();ev=timing(c)
    fig,ax=plt.subplots(3,1,figsize=(10,8),sharex=True,layout='constrained')
    ax[0].plot(t*1e6,w['vds_V'],label='DUT VDS');ax[0].set_ylabel('Voltage (V)')
    ax[1].plot(t*1e6,w['drain_A'],label='DUT drain')
    ax[1].plot(t*1e6,w['load_A'],label='Inductor')
    ax[1].plot(t*1e6,w['diode_reverse_A'],label='Upper drain (reverse +)')
    ax[1].set_ylabel('Current (A)');ax[2].plot(t*1e6,w['vgs_V'],label='DUT VGS')
    ax[2].set_ylabel('Gate voltage (V)');ax[2].set_xlabel('Time (us)')
    for a in ax:a.grid(alpha=.25);a.legend(loc='best')
    fig.suptitle('IRFP240 candidate double pulse: 100 V, target 18 A, 25 C\nRecovery and fixture parasitics are assumptions')
    fig.savefig(OUT/'nominal_sequence.png',dpi=160);plt.close(fig)
    nominal=next(r for r in results if r['name']=='i18_rg9p1_t25')
    fig,ax=plt.subplots(3,2,figsize=(11,8),layout='constrained')
    for col,key in enumerate(['off','on']):
        event=ev['off1'] if key=='off' else ev['on2'];mask=(t>=event-50e-9)&(t<=event+600e-9)
        x=(t[mask]-event)*1e9
        ax[0,col].plot(x,w['vds_V'][mask]);ax[0,col].set_title('First turn-off' if col==0 else 'Second turn-on')
        ax[1,col].plot(x,w['drain_A'][mask],label='DUT');ax[1,col].plot(x,w['diode_reverse_A'][mask],label='Upper reverse')
        ax[1,col].legend();ax[2,col].plot(x,(w['vds_V']*w['drain_A'])[mask]/1000)
        a,b=nominal['metrics']['windows_s'][key]
        for row in range(3):
            ax[row,col].axvspan((a-event)*1e9,(b-event)*1e9,alpha=.12,color='orange')
            ax[row,col].grid(alpha=.25)
        ax[2,col].set_xlabel('Time from driver edge (ns)')
    for row,label in enumerate(['VDS (V)','Current (A)','Drain terminal power (kW)']):ax[row,0].set_ylabel(label)
    fig.suptitle('Shading: declared 10% integration window')
    fig.savefig(OUT/'switching_windows.png',dpi=160);plt.close(fig)
    fig,ax=plt.subplots(2,3,figsize=(12,7),layout='constrained',sharex=True)
    for col,temp in enumerate([25,75,125]):
        for rg in [4.7,9.1,22]:
            group=sorted([r for r in results if r['name'].startswith('i') and r['settings']['temp']==temp and r['settings']['rg']==rg],key=lambda r:r['settings']['target_current'])
            for row,key in enumerate(['Eon_J','Eoff_J']):
                ax[row,col].plot([r['metrics']['actual_turn_on_current_A'] for r in group],[r['metrics'][key]*1e6 for r in group],'o-',label=f'Rg={rg} ohm')
                ax[row,col].grid(alpha=.25)
        ax[0,col].set_title(f'Fixed junction {temp} C');ax[0,col].legend(fontsize=8)
        ax[1,col].set_xlabel('Pre-turn-on load current (A)')
    ax[0,0].set_ylabel('Turn-on terminal energy (uJ)');ax[1,0].set_ylabel('Turn-off terminal energy (uJ)')
    fig.suptitle('Exploratory switching map: assumed upper-diode TT=250 ns')
    fig.savefig(OUT/'energy_sweep.png',dpi=160);plt.close(fig)

def report(summary):
    rows=summary['cases'];nom=next(r for r in rows if r['name']=='i18_rg9p1_t25')['metrics']
    lines=['# Double-pulse workflow qualification','',
      'This stage measures switching behavior of the original IRFP240 candidate in an isothermal inductive fixture. It does not establish hardware switching-loss accuracy or remove the known 5 V channel-fit limitation.','',
      f"Execution: {len(rows)} completed simulations; {summary['passed_checks']}/{len(summary['checks'])} checks passed. Suite passed: {summary['passed']}.",
      '','## Circuit and assumptions','',
      '100 V supply, 100 uF local DC-link capacitor with 20 milliohm ESR, 100 uH load with 50 milliohm winding resistance. Bus loop: 20 nH and 20 milliohm. Each MOSFET has external 5 nH drain and 13 nH source inductance. Lower-source return resistance is 5 milliohm, gate lead inductance 10 nH, external gate resistance 9.1 ohm nominal plus the candidate internal RG=1 ohm. Driver is 0/10 V with 10 ns linear edges. The upper MOSFET gate is shorted to its source so its body diode freewheels.','',
      'Drain/source inductances come from the package table; other fixture components are declared assumptions. The lower candidate retains TT=0; the upper copy uses illustrative TT=250 ns and VP=0.1. These are not calibrated recovery parameters. A TT=0 comparison retains displacement current.','',
      'Both junctions are fixed at the selected temperature; no self-heating is integrated in this stage. First pulse width is target current times load inductance divided by bus voltage. Actual currents are recorded because the finite voltage drops and switching delays shift that target. Deadtime is 2 us and the second pulse lasts 1.5 us.','',
      '## Measurement definitions','',PROTOCOL['energy_windows'],'',
      'The signed drain-terminal power integral is reported without clipping negative power. Gate-port energy is separate. These transition-window energies include capacitor charging and discharging and omit parts outside the stated thresholds; they must not be inserted directly as irreversible heat into the thermal ladder. The next loss-map stage must account for stored energy and conduction consistently.','',
      'Recovery charge here is the integral of positive upper-drain terminal current in the 1 us following the second gate edge. It includes Coss/Cgd displacement and any positive ringing and is not a uniquely extracted stored minority-carrier charge. 5% and 20% energy endpoints are reported to expose convention sensitivity.','',
      '## Nominal result','',
      '| Quantity | Value |','|---|---:|',
      f"| Load current at turn-off / before turn-on | {nom['actual_turn_off_current_A']:.3f} / {nom['actual_turn_on_current_A']:.3f} A |",
      f"| Turn-on / turn-off terminal energy | {nom['Eon_J']*1e6:.3f} / {nom['Eoff_J']*1e6:.3f} uJ |",
      f"| Peak model VDS / switch-node voltage to ground (first turn-off) | {nom['peak_vds_V']:.3f} / {nom['peak_package_voltage_V']:.3f} V |",
      f"| Peak upper-diode reverse current | {nom['peak_reverse_A']:.3f} A |",
      f"| Reverse terminal charge, fixed window | {nom['reverse_terminal_charge_C']*1e6:.3f} uC |",
      f"| Whole-network energy residual | {nom['network_energy']['relative_residual']*100:.5f}% |",
      '','## Checks and reproducibility','',
      'Protocol v1 was frozen before the full sweep. Its current-pair check failed in three 6 A / 22 ohm cases because the pre-command sample preceded the actual turn-off. Protocol v2 samples turn-off current at the VDS 10% crossing; every original numerical limit is unchanged. Version 1 summaries and the change record are retained. The matrix covers target current 6/12/18 A, external gate resistance 4.7/9.1/22 ohm, and fixed junction temperature 25/75/125 C. Additional runs test timestep, tolerance, integration method, assumed diode transit time, and loop inductance. All cases retain decks, logs and numeric waveforms.','',
      'Whole-circuit energy balance includes both voltage sources, every external resistor, both MOSFET multiport terminal powers, and the change in all explicit L/C stored energy. This checks bookkeeping and integration, not device dissipation accuracy. Guard checks limit the simulated waveforms below the declared voltage bounds; they are not a safe-operating-area qualification.','',
      'Initial very-tight solver probes failed at PWL breakpoints and are retained under raw/probe_* and raw/nominal. The accepted baseline explicitly uses RELTOL=1e-3, VNTOL=1e-6, ABSTOL=1e-12, Gear order 2 and 1 ns maximum/output step. A separate RELTOL=1e-4 run and step refinements assess metric stability. No failed trace is accepted as a completed simulation.','',
      '## Numerical comparisons','',
      '| Comparison | Largest change across energy, overshoot and recovery metrics |','|---|---:|']
    for name,values in summary['comparisons'].items():lines.append(f"| {name} | {max(values.values())*100:.5f}% |")
    lines+=['','## Sources','',
      '- [Vishay IRFP240 datasheet](https://www.vishay.com/docs/91210/irfp240.pdf): reference device and package inductances.',
      '- [Tektronix double-pulse testing application note](https://www.tek.com/en/documents/application-note/double-pulse-test-tektronix-afg31000-arbitrary-function-generator): pulse sequence and switching measurement context.',
      '', '![Sequence](nominal_sequence.png)','![Switching windows](switching_windows.png)','![Energy sweep](energy_sweep.png)','']
    if summary['failures']:lines+=['## Failures',json.dumps(summary['failures'],indent=2)]
    (OUT/'REPORT.md').write_text('\n'.join(lines),encoding='utf-8')

def run(probe=False,reanalyze=False):
    OUT.mkdir(parents=True,exist_ok=True);exe=executable()
    if version(exe)!='47':raise RuntimeError('Requires ngspice 47')
    if probe:
        data,result=run_case('probe_accepted',parameters(),exe)
        (OUT/'probe.json').write_text(json.dumps(result,indent=2));print(json.dumps(result['metrics'],indent=2));return True
    frozen=protocol()
    previous=json.loads((OUT/'summary.json').read_text()) if reanalyze else {}
    cached={r['name']:r for r in previous.get('cases',[])}
    (OUT/'summary.json').unlink(missing_ok=True)
    cases=[];checks=[extraction_tests()];failures=[];traces={}
    matrix=[]
    for temp in [25,75,125]:
        for rg in [4.7,9.1,22]:
            for current in [6,12,18]:
                name=f'i{current}_rg{str(rg).replace(".","p")}_t{temp}'
                matrix.append((name,parameters(target_current=current,rg=rg,temp=temp)))
    matrix += [(name,parameters(**settings)) for name,settings in [
        ('step_half',dict(step=.5e-9)),('step_quarter',dict(step=.25e-9)),
        ('tolerance',dict(tight=True)),('trapezoidal',dict(method='trap')),
        ('upper_tt_zero',dict(tt=0)),('loop_10n',dict(bus_L=10e-9)),('loop_40n',dict(bus_L=40e-9))]]
    for name,c in matrix:
        try:
            if reanalyze:
                prior=cached[name]
                if prior['settings']!=c:raise RuntimeError('Cached settings differ')
                meta=prior['simulation'];deck=(ROOT/meta['data_file']).parent/'circuit.cir'
                text=deck.read_text();body,cmd=fixture(c)
                if hashlib.sha256(text.encode('ascii')).hexdigest()!=meta['deck_sha256'] or body not in text or cmd not in text:
                    raise RuntimeError('Cached deck does not match current fixture')
                data=np.loadtxt(ROOT/meta['data_file'],skiprows=1,ndmin=2)
                if not np.all(np.isfinite(data)):raise ValueError('Nonfinite cached trace')
                res=dict(name=name,settings=c,simulation=meta,metrics=extract(data,c))
            else:
                data,res=run_case(name,c,exe)
            cases.append(res);checks.extend(case_checks(res))
            if name=='i18_rg9p1_t25':traces['nominal']=data
            print(name,'completed',flush=True)
        except Exception as e:
            failures.append(dict(name=name,error=str(e)));checks.append(dict(name=name+'/completed',passed=False))
            print(name,'FAILED',str(e)[-160:],flush=True)
    indexed={r['name']:r for r in cases};comparisons={}
    for name,ref in [('step_half','i18_rg9p1_t25'),('step_quarter','step_half'),
                     ('tolerance','i18_rg9p1_t25'),('trapezoidal','i18_rg9p1_t25')]:
        if name not in indexed or ref not in indexed:continue
        differences={k:abs(indexed[name]['metrics'][k]/indexed[ref]['metrics'][k]-1) for k in METRICS}
        comparisons[name]=differences
        for k,v in differences.items():checks.append(dict(name=name+'/'+k,value=v,limit=.02,passed=v<=.02))
    p,source=model_cards()
    summary=dict(passed=not failures and all(c['passed'] for c in checks),
                 passed_checks=sum(c['passed'] for c in checks),cases=cases,checks=checks,failures=failures,
                 comparisons=comparisons,ngspice=version(exe),gui_interaction_tested=False,reanalyzed_existing_decks=reanalyze,
                 device_switching_calibrated=False,protocol_sha256=hashlib.sha256(frozen.read_bytes()).hexdigest(),
                 model_parameters_sha256=hashlib.sha256(source.read_bytes()).hexdigest())
    (OUT/'summary.json').write_text(json.dumps(summary,indent=2))
    if 'nominal' in traces:plots(traces['nominal'],cases);report(summary)
    print(f"Completed {len(cases)}/{len(matrix)} simulations; {summary['passed_checks']}/{len(checks)} checks passed.")
    for chk in checks:
        if not chk['passed']:print('FAILED CHECK',chk)
    return summary['passed']

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--probe',action='store_true');parser.add_argument('--reanalyze',action='store_true')
    args=parser.parse_args();raise SystemExit(0 if run(args.probe,args.reanalyze) else 1)
