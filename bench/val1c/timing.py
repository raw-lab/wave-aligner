import os, sys, time, statistics, json, subprocess
# usage: timing.py reps label=cmd ...   (cmds run alternately; stdout to /dev/null)
reps = int(sys.argv[1]); jobs = [a.split('=',1) for a in sys.argv[2:]]
res = {l: [] for l, _ in jobs}
for r in range(reps):
    for l, cmd in jobs:
        t0 = time.perf_counter()
        pid = os.fork()
        if pid == 0:
            fd = os.open('/dev/null', os.O_WRONLY); os.dup2(fd, 1); os.dup2(fd, 2)
            os.execvp('/bin/sh', ['/bin/sh', '-c', cmd])
        _, st, ru = os.wait4(pid, 0)
        wall = time.perf_counter() - t0
        res[l].append((wall, ru.ru_utime + ru.ru_stime, ru.ru_maxrss / 1024))
for l, v in res.items():
    print(f"{l:24s} wall {statistics.median(x[0] for x in v):7.2f}s  cpu {statistics.median(x[1] for x in v):7.2f}s  rss {max(x[2] for x in v):7.1f} MB   walls {[round(x[0],2) for x in v]}")
