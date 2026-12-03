import subprocess, time, sys
cmd = sys.argv[1]
p = subprocess.Popen(cmd, shell=True, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
time.sleep(0.05)
# find the wave child
import os
def kids(pid):
    try:
        return [int(x) for x in open(f'/proc/{pid}/task/{pid}/children').read().split()]
    except Exception: return []
pid = None
samples = []
t0 = time.time()
while p.poll() is None:
    if pid is None:
        k = kids(p.pid)
        pid = k[0] if k else p.pid
    try:
        for l in open(f'/proc/{pid}/status'):
            if l.startswith('VmRSS'): samples.append((time.time()-t0, int(l.split()[1])/1024))
    except Exception: pass
    time.sleep(0.05)
err = p.stderr.read().decode()
mx = max(samples, key=lambda x: x[1])
print('peak sampled', round(mx[1],1), 'MB at', round(mx[0],2), 's of', round(samples[-1][0],2))
for t, r in samples[::max(1,len(samples)//25)]: print(f'{t:6.2f}s {r:6.1f}')
