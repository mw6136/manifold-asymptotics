"""Run a command and record its cost: wall and CPU time and the peak resident memory of the command (its largest
process), as JSON.

  python3 meter.py OUT.json [--timeout S] -- CMD ARGS...

The command inherits stdin/stdout/stderr; on timeout it is killed and "code" is "timeout".
"""
from paths import OUT
import sys, json, time, resource, subprocess

i = sys.argv.index("--")
opts, cmd = sys.argv[1:i], sys.argv[i + 1:]
out = opts[0]
timeout = float(opts[opts.index("--timeout") + 1]) if "--timeout" in opts else None
t0 = time.time()
try:
    code = subprocess.run(cmd, timeout=timeout).returncode
except subprocess.TimeoutExpired:
    code = "timeout"
ru = resource.getrusage(resource.RUSAGE_CHILDREN)
json.dump(dict(wall_s=round(time.time() - t0, 2), user_s=round(ru.ru_utime, 2), sys_s=round(ru.ru_stime, 2),
               peak_rss_MB=round(ru.ru_maxrss / 1024.0, 1), code=code, cmd=cmd), open(out, "w"), indent=1)
sys.exit(code if isinstance(code, int) else 124)
