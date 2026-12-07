import sys
import zl_tools as Z, json
s = Z.run_case('B0_chi1000_ll1', 'start_h2dil_41x49.prof', chizz=1000.0, chill=1.0, transient=True,
               enforce=True, reset_ref=True, rtol=1e-4, atol=1e-9, attempts=6, timeout=6*3600)
print(json.dumps(s))
