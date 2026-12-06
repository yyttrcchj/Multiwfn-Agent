import argparse, os, pexpect, sys, time
p=argparse.ArgumentParser(); p.add_argument('--cwd',required=True); p.add_argument('--exe',required=True); p.add_argument('--input',required=True); p.add_argument('--log',required=True); a=p.parse_args()
env=os.environ.copy(); env.update(OMP_NUM_THREADS='1',OMP_STACKSIZE='256M')
c=pexpect.spawn(a.exe,[a.input],cwd=a.cwd,env=env,encoding='utf-8',codec_errors='replace',timeout=120,dimensions=(40,160))
c.logfile=open(a.log,'w')
c.expect('Main function menu'); c.sendline('7'); c.expect('Population analysis and atomic charges'); c.sendline('11'); c.expect('built-in sphericalized atomic densities'); c.sendline('1'); c.expect('If outputting atom coordinates'); c.sendline('n'); c.expect('Population analysis and atomic charges'); c.sendline('0'); c.expect('Main function menu'); c.sendline('0'); c.expect(pexpect.EOF,timeout=30); c.close(); print('exit',c.exitstatus,c.signalstatus)
