#!/usr/bin/env python3
"""Exercise the actual freeze, independent signed screen, and full audit before launching a new study."""
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import argparse
import os

spec = spec_from_file_location("direct_campaign",Path(__file__).with_name("direct-campaign.py"))
driver = module_from_spec(spec)
spec.loader.exec_module(driver)


def run(work, workers):
    plan = driver.read(work/'study/plan.json')
    driver.verify_inputs(work, plan)
    target = next(row for row in plan['rows'] if row['legs'] == ['h']*6)
    for stage, expected in [('freeze','DIRECT_FROZEN'),('screen','SCREEN_AGREES'),('audit','NATIVE_PASS')]:
        result = driver.run_stage(work,target,stage,workers)
        if result['status'] != expected:
            raise RuntimeError(f"Six-Higgs {stage} pilot returned {result['status']}. Inspect {result['output']}")
    print('All three pilot stages passed.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--work',type=Path,required=True)
    p.add_argument('--workers',type=int,default=int(os.getenv('SLURM_CPUS_PER_TASK','1')))
    args=p.parse_args()
    run(args.work.resolve(),args.workers)
