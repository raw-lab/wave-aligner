#!/usr/bin/env python3
"""Run benchmark jobs sequentially; record wall time + peak RSS (wait4) + eval.

Usage: runjobs.py JOBS.json RESULTS.jsonl
Each job: {"id":..., "cmd":..., "out": path|null, "timeout": s,
           "eval": ["truth", truth_path] | ["real"] | [script.py, args...] | null,
           "evals": {name: [script.py, args...], ...},   # several scorings
           "pre": shell command run before timing starts (not timed),
           "post": shell command run after scoring (not timed)}
In a script's args, {out} stands for the job's output path.
"""
import sys, json, os, time, subprocess, signal

jobs = json.load(open(sys.argv[1]))
res_path = sys.argv[2]
here = os.path.dirname(os.path.abspath(__file__))
def score(spec, out):
    if spec[0].endswith('.py'):
        cmd = [sys.executable, spec[0]] + [x.replace('{out}', out or '') for x in spec[1:]]
    else:
        cmd = [sys.executable, os.path.join(here, 'evalsam.py'), spec[0], out] + spec[1:]
    return json.loads(subprocess.check_output(cmd))


for job in jobs:
    out = job.get('out')
    if job.get('pre'):
        subprocess.run(job['pre'], shell=True, check=False)
    t0 = time.time()
    fo = open(out, 'wb') if out else subprocess.DEVNULL
    fe = open(job.get('err', '/dev/null'), 'wb')
    p = subprocess.Popen(job['cmd'], shell=True, stdout=fo, stderr=fe, preexec_fn=os.setsid)
    timeout = job.get('timeout', 3600)
    timed_out = False
    while True:
        pid, status, ru = os.wait4(p.pid, os.WNOHANG)
        if pid != 0:
            break
        if time.time() - t0 > timeout:
            os.killpg(p.pid, signal.SIGKILL)
            pid, status, ru = os.wait4(p.pid, 0)
            timed_out = True
            break
        time.sleep(0.05)
    wall = time.time() - t0
    if out: fo.close()
    fe.close()
    r = dict(id=job['id'], wall_s=round(wall, 2), peak_rss_mb=round(ru.ru_maxrss / 1024, 1),
             exit=os.waitstatus_to_exitcode(status), timed_out=timed_out)
    ev = job.get('eval')
    if ev and not timed_out and r['exit'] == 0:
        try:
            r['eval'] = score(ev, out)
        except Exception as e:
            r['eval_error'] = str(e)
    for name, spec in (job.get('evals') or {}).items():
        if not timed_out and r['exit'] == 0:
            try:
                r.setdefault('evals', {})[name] = score(spec, out)
            except Exception as e:
                r.setdefault('eval_errors', {})[name] = str(e)
    if job.get('post'):
        subprocess.run(job['post'], shell=True, check=False)
    with open(res_path, 'a') as f:
        f.write(json.dumps(r) + '\n')
    print(json.dumps(r), flush=True)
