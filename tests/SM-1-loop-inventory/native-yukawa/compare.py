#!/usr/bin/env python3
"""Compare signed, independently integrated rates. No MadGraph installation needed."""
import argparse
import csv
import math
from pathlib import Path
import statistics
import sys

HERE = Path(__file__).resolve().parent
CASES = ('hhu','hhd','hhs','Ahu')
# Seed base and calls per iteration in the recorded campaign.
SETTINGS = {
    # seed base, samples per iteration, grid training
    ('OS',13):(152101,2**19,16384), ('MS',13):(156101,2**19,16384),
    ('EW',13):(162101,2**16,4096),
    ('OS',12):(166101,2**18,8192), ('MS',12):(170101,2**18,8192),
    ('EW',12):(174101,2**15,4096),
}


def read(path):
    with path.open() as src:
        return list(csv.DictReader(src, delimiter='\t'))


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sample(value, error):
    value, error = float(value), float(error)
    require(math.isfinite(value) and 0 < error < math.inf, 'Invalid signed estimate')
    return value, error


def estimate(rows, name):
    pairs = [sample(r[name+'_pb'],r[name+'_error_pb']) for r in rows]
    if len(pairs)==1:
        return pairs[0]
    values = [v for v,_ in pairs]
    return sample(statistics.mean(values),statistics.stdev(values)/math.sqrt(len(values)))


def pull(a,b):
    return (a[0]-b[0])/math.hypot(a[1],b[1])


def order_id(row):
    require(row['order'] in ('QCD','QED'),'Unexpected coupling order')
    if row['order']=='QED':
        return 'EW'
    return 'MS' if row['mu_y'] else 'OS'


def native_rates(path):
    masses, = [r for r in read(HERE.parent/'yukawa-inputs/crundec.tsv')
               if float(r['scale_GeV'])==500]
    rates = {}
    for row in read(path):
        case, exponent = row['case'],int(row['angular_exponent'])
        order = order_id(row)
        base, points, grid = SETTINGS[order,exponent]
        require(int(row['grid'])==grid and row['pole']=='stable' and row['angle_map']=='log',
                'Wrong training grid or external pole prescription')
        require(int(row['mint_rejected'])==0, 'Investigate MINT fluctuations')
        q = case[-1]
        key = case,order,exponent
        require(key not in rates and int(row['seed'])==base+CASES.index(case) and
                int(row['points'])==points and int(row['iterations'])==4,'Unexpected run '+str(key))
        require(int(row['pole_pass'])==20 and int(row['soft_pass'])==2 and
                int(row['madloop_calls'])>int(row['rescued'])>=0 and int(row['exceptional'])==0,
                'Missing checks or unresolved virtual')
        m = dict(u=.00216,d=.0047,s=.095)[q]
        strong = order!='EW'
        slot = ('t' if q=='u' else 'b') if strong else q
        target = float(masses[q+'_GeV']) if order=='MS' else m
        require(row['slot']==slot and float(row['mass'])==m and
                math.isclose(float(row['inv_alpha']),4*math.pi/.31333**2,rel_tol=1e-13) and
                math.isclose(float(row['yukawa_mass']),target,rel_tol=1e-13),
                'Mass, Yukawa coupling or electric charge mismatch')
        if strong:
            require((order=='OS' or float(row['mu_y'])==500) and
                    math.isclose(float(row['alpha_s']),1.117**2/(4*math.pi),rel_tol=1e-8),
                    'Incorrect QCD scheme')
        else:
            require(not row['mu_y'] and not row['alpha_s'],'Unexpected EW running')
        rates[key] = sample(row['signed_pb'],row['error_pb'])
    require(len(rates)==len(CASES)*len(SETTINGS),'Incomplete native scan')
    return rates


def compare(path):
    rates = native_rates(path)
    direct = read(HERE.parent/'yukawa-orders.tsv')
    original = read(HERE.parent/'jet-orders.tsv')
    hosts = read(HERE.parent/'yukawa-hosts.tsv')
    for case in CASES:
        a,b,q = case
        process = f'{a} {b} -> {q} {q.upper()}'
        rows = [r for r in direct if r['process']==process and float(r['yukawa_scale_GeV'])==500]
        require(len(rows)==len({r['seed'] for r in rows})==(8 if a=='A' else 1),
                'Incomplete direct sample')
        # Use the recorded uncertainty of the total, retaining correlations
        # within the HEPCAT calculation. Native orders have separate grids.
        ref = [estimate(rows,k) for k in ('born_qcd','ew_change','sum')]
        results = {}
        for exp in (13,12):
            s,e = [rates[case,o,exp] for o in ('MS','EW')]
            results[exp] = [s,e,sample(s[0]+e[0], math.hypot(s[1],e[1]))]
        main,control = results[13],results[12]
        record = dict(case=case)
        for name,(v,err) in zip(('hepcat','native','control'),(ref[2],main[2],control[2])):
            record[name+'_pb'],record[name+'_error_pb'] = v,err
        for i,k in enumerate(('born_qcd','ew','total')):
            record[k+'_pull'] = pull(main[i],ref[i])
            record[k+'_control_pull'] = pull(control[i],ref[i])
            record[k+'_resolution_pull'] = pull(main[i],control[i])
        for host in ('n_calchep','MadEvent'):
            # The two hosts share radiation with one another, never with MadFKS.
            r, = [r for r in hosts if r['process']==process and r['host']==host
                   and int(r['jet_draws'])==2**20 and int(r['radiation_samples'])==128]
            record[host+'_pull'] = pull(main[2],sample(r['value_pb'],r['error_pb']))
        # Pair the OS and running comparisons with the same EW calculation.
        # The EW sampling error cancels from the difference between schemes.
        def run_key(r):
            return tuple(r[k] for k in ('process','points','draws','seed','angle_seed','jet_seed'))
        keys = {run_key(r) for r in rows}
        old = [r for r in original if run_key(r) in keys]
        require(len(old)==len(rows),'Missing on-shell control')
        old_ref = estimate(old,'sum')
        qcd_os = rates[case,'OS',13]
        os_scan = rates[case,'OS',12]
        os_total = sample(qcd_os[0]+main[1][0],math.hypot(qcd_os[1],main[1][1]))
        os_alt = sample(os_scan[0]+control[1][0],math.hypot(os_scan[1],control[1][1]))
        record.update(hepcat_os_pb=old_ref[0],hepcat_os_error_pb=old_ref[1],
                      native_os_pb=os_total[0],native_os_error_pb=os_total[1],
                      control_os_pb=os_alt[0],control_os_error_pb=os_alt[1],
                      os_qcd_pull=pull(qcd_os,estimate(old,'born_qcd')),
                      os_control_qcd_pull=pull(os_scan,estimate(old,'born_qcd')),
                      os_total_pull=pull(os_total,old_ref),
                      os_control_total_pull=pull(os_alt,old_ref),
                      os_resolution_pull=pull(os_total,os_alt),
                      native_shift_pb=main[0][0]-qcd_os[0],
                      native_shift_error_pb=math.hypot(main[0][1],qcd_os[1]))
        yield record


def check_replays(path):
    checks = read(path.parent/'soft-replay.tsv')
    require(len(checks)==48, 'Incomplete soft replays')
    for r in read(path):
        order = order_id(r)
        case = r['case']
        name = ('fixed' if int(r['angular_exponent'])==13 else 'scan')+order+'-'+str(CASES.index(case))
        for i in ('1','2'):
            row, = [c for c in checks if c['run']==name and c['sector']==i]
            require(row['export']=='ref'+case and int(row['soft_seed'])==32 and
                    int(row['trials'])==100 and int(row['original_sum_fail'])==
                    round(100*float(r['soft_fail'+i])) and all(int(row[k])==0 for k in
                    ('original_split_fail','replayed_sum_fail','replayed_split_fail')),
                    'Soft-test replay mismatch')
    seen = set()
    for line in (path.parent/'ew-points.txt').read_text().splitlines():
        beam,q,energy,angle,status,*errors = line.split()
        k = beam+q, int(float(energy)), status
        require(k not in seen and len(errors)==3 and
                float(angle)=={300:.3,500:-.4,800:.27}[k[1]],'Invalid fixed point')
        seen.add(k)
        for value,limit in zip(errors,[1e-9,1e-8,1e-12 if status=='329' else 1e-5]):
            require(0<=float(value)<limit,'Failed EW replay')
    require(seen=={(c,e,s) for c in CASES for e in (300,500,800) for s in ('211','329')},
            'Missing ordinary or quadruple-precision checks')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('report',type=Path,nargs='?',default=HERE/'native.tsv')
    args=p.parse_args()
    rows=list(compare(args.report))
    check_replays(args.report)
    if args.report==HERE/'native.tsv':
        saved=read(HERE/'comparison.tsv')
        require(len(rows)==len(saved),'Incomplete stored comparisons')
        for row,expected in zip(rows,saved):
            require(row.keys()==expected.keys() and row['case']==expected['case'] and
                    all(math.isclose(v,float(expected[k]),rel_tol=1e-10,abs_tol=1e-20)
                        for k,v in row.items() if k!='case'),'Stale comparison table')
    writer=csv.DictWriter(sys.stdout,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
    for r in rows:
        for k,v in r.items():
            if k.endswith('_pull'):
                require(abs(v)<4,f"Investigate {r['case']} {k} = {v}")
