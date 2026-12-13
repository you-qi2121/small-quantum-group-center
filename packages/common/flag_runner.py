"""Run unchanged flag-induction scripts, including on Windows.

The Unix resource module is used only for peak-memory telemetry. On Windows
we explicitly report that measurement as unavailable; no mathematical
calculation or resource guard is replaced.
"""
from pathlib import Path
import os
import runpy
import sys
import types

def main():
    script = Path(sys.argv[1]).resolve()
    if os.name == 'nt':
        resource = types.ModuleType('resource')
        resource.RUSAGE_SELF = 0
        resource.getrusage = lambda who: types.SimpleNamespace(ru_maxrss=None)
        sys.modules['resource'] = resource
        print('Windows: peak RSS telemetry unavailable (null); original mathematical code unchanged.', flush=True)
    sys.path.insert(0, str(script.parent))
    os.chdir(script.parent)
    sys.argv = [str(script)]
    runpy.run_path(str(script), run_name='__main__')

if __name__ == '__main__':
    main()
