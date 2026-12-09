"""Portable R3 DC, double-pulse and recovery measurements in a fresh directory."""
from pathlib import Path
import argparse,csv,hashlib,json,os,sys
ROOT=Path(__file__).resolve().parents[1]
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'runs/mpl_cache'))
import numpy as np
import spice
import double_pulse as dpt
import characterize_recovery as recovery

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--suite',choices=['dc','dpt','recovery','all'],default='dc')
    ap.add_argument('--ngspice');ap.add_argument('--output',type=Path,default=Path('runs/measurements001'))
    a=ap.parse_args();out=(ROOT/a.output).resolve()
    if not out.is_relative_to(ROOT.resolve()):ap.error('Output must be inside this project/package')
    out.mkdir(parents=True,exist_ok=False)
    portable=ROOT/'models/irfp240_r3_parameters.json'
    source=portable if portable.is_file() else ROOT/'results/irfp240_revision3/fit_parameters.json'
    p=json.loads(source.read_text())['parameters'];exe=spice.executable(a.ngspice)
    if spice.version(exe)!='47':raise RuntimeError('This qualified workflow requires ngspice 47')
    dpt.model_cards=lambda:(p,source);dpt.OUT=out
    checks=[];cases=[]
    def check(name,value,limit):checks.append(dict(name=name,value=float(value),limit=limit,passed=bool(value<=limit)))
    def save(status='running',error=None):
        record=dict(status=status,passed=status=='completed' and all(c['passed'] for c in checks),
            checks=checks,cases=cases,model_parameters_sha256=sha(source),simulator_sha256=sha(exe),ngspice='47',
            scope='New portable measurements; full historical qualification remains separate. 5 V is calibration data; switching/recovery assumptions are not hardware calibration.')
        if error:record['error']=error
        (out/'result.json').write_text(json.dumps(record,indent=2)+'\n')
    save()
    try:
        if a.suite in ('dc','all'):
            limits=json.loads((ROOT/'reference/irfp240_acceptance.json').read_text())['dc_current']
            library=ROOT/'models/irfp240_revision3.lib'
            if not library.exists():library=ROOT/'results/irfp240_revision3/irfp240_revision3.lib'
            for vg in [5,6]:
                name=f'output_{vg}V';body='.include "'+library.as_posix()+'"\n'+f'VD d 0 0\nVG g 0 {vg}\nM1 d g 0 IRFP240_R3 temp=25\n'
                # Binary-exact increments avoid a cumulative decimal-step
                # roundoff that can omit the requested final DC point.
                data,meta=spice.simulate(name,body,'dc VD 0 20 .0078125\nlet id=-i(vd)\nwrdata data.txt v(d) id',exe,out,timeout=60)
                check(name+'/sweep_endpoint_V',abs(data[-1,0]-20),1e-8)
                with (ROOT/'reference/irfp240_curves'/(name+'.csv')).open() as stream:rows=list(csv.DictReader(stream))
                x=np.array([float(r['x']) for r in rows]);y=np.array([float(r['y']) for r in rows])
                error=(np.interp(x,data[:,1],data[:,2])-y)/np.maximum(abs(y),limits['normalization_floor_A'])
                check(name+'/RMS_fraction',np.sqrt(np.mean(error**2)),limits['rms_relative'])
                check(name+'/maximum_fraction',abs(error).max(),limits['maximum_relative'])
                np.savetxt(out/(name+'.csv'),data,delimiter=',',header='sweep_V,vds_V,id_A',comments='')
                cases.append(dict(name=name,simulation=meta,role='calibration verification' if vg==5 else 'regression'));save()
        if a.suite in ('dpt','all'):
            results=[]
            for name,step in [('dpt_1ns',1e-9),('dpt_0p5ns',.5e-9)]:
                c=dpt.parameters(step=step);data,result=dpt.run_case(name,c,exe)
                check(name+'/complete_trace_s',abs(data[-1,0]-dpt.timing(c)['stop']),1e-10)
                checks.extend(dpt.case_checks(result));results.append(result);cases.append(result);save()
            for metric in dpt.METRICS:
                x,y=[r['metrics'][metric] for r in results]
                check('dpt/refinement/'+metric,abs(x-y)/max(abs(y),1e-30),.02)
        if a.suite in ('recovery','all'):
            body,control=recovery.fixture(p,250e-9,.1)
            data,meta=spice.simulate('recovery',body,control,exe,out,timeout=120)
            check('recovery/complete_trace_s',abs(data[-1,0]-8e-6),1e-10)
            metrics=recovery.extract(data,18)
            cases.append(dict(name='recovery',simulation=meta,metrics=metrics,TT_s=250e-9,VP=.1))
            np.savetxt(out/'recovery.csv',data,delimiter=',',header='time_s,forward_A,diode_V,bus_A,commutation_A',comments='');save()
        save('completed')
        if not all(c['passed'] for c in checks):raise RuntimeError('A measurement acceptance check failed; inspect result.json')
        print('Portable R3 measurements:',len(checks),'checks PASS; output',out)
    except Exception as error:save('failed',str(error));raise

if __name__=='__main__':main()
