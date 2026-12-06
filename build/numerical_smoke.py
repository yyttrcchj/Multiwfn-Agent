#!/usr/bin/env python3
"""Prompt-driven numerical smoke for the compiled Multiwfn binary (scratch QA)."""
import argparse, os
from pathlib import Path
import pexpect

p=argparse.ArgumentParser()
p.add_argument('--exe', required=True)
p.add_argument('--input', required=True)
p.add_argument('--analysis', choices=['adch','aim','esp'], required=True)
p.add_argument('--work', required=True)
a=p.parse_args()
root=Path(__file__).resolve().parent.parent; work=root/a.work; work.mkdir(parents=True,exist_ok=True)
(work/'settings.ini').write_text('  nthreads= 1\n  isilent= 1\n  iaddprefix= 0\n')
env=os.environ.copy(); env.update(OMP_NUM_THREADS='1',OMP_STACKSIZE='256M')
with open(root/'build'/f'{a.analysis}-{work.name}.log','w') as log:
    c=pexpect.spawn(str(Path(a.exe).resolve()),[str(Path(a.input).resolve())],cwd=str(work),env=env,encoding='utf-8',codec_errors='replace',timeout=300,dimensions=(40,160))
    c.logfile_read=log
    c.expect('Main function menu')
    if a.analysis=='adch':
        c.sendline('7'); c.expect('Population analysis and atomic charges'); c.sendline('11')
        c.expect('built-in sphericalized atomic densities'); c.sendline('1')
        c.expect('If outputting atom coordinates'); c.sendline('n')
        c.expect('Population analysis and atomic charges'); c.sendline('0')
    elif a.analysis=='aim':
        c.sendline('2'); c.expect('Topology analysis'); c.sendline('-11')
        c.expect('Available real space functions'); c.sendline('1'); c.expect('Topology analysis')
        c.sendline('3'); c.expect('Topology analysis')
        c.sendline('2'); c.expect('Topology analysis')
        c.sendline('8'); c.expect('Topology analysis',timeout=600)
        c.sendline('7'); c.expect('Input the index of the CP'); c.sendline('-1')
        c.expect('Topology analysis',timeout=600)
        c.sendline('-4'); c.expect('Modify or export CPs')
        c.sendline('4'); c.expect('Modify or export found CPs'); c.sendline('0'); c.expect('Topology analysis')
        c.sendline('-10')
    else:
        c.sendline('12'); c.expect('Quantitative Molecular Surface Analysis')
        c.sendline('3'); c.expect('Spacing of grid points'); c.sendline('0.25')
        c.expect('Quantitative Molecular Surface Analysis'); c.sendline('0')
        c.expect('Post-processing menu',timeout=600); c.sendline('1')
        c.expect('Post-processing menu'); c.sendline('-1')
        c.expect('Quantitative Molecular Surface Analysis'); c.sendline('-1')
    c.expect('Main function menu'); c.sendline('q'); c.expect(pexpect.EOF,timeout=30); c.close()
    print(a.analysis,'exit',c.exitstatus,c.signalstatus,'log',log.name)
