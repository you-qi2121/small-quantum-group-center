#!/usr/bin/env python3
"""Reproduce the SL7 b=1,2 support computation (not full-center equality)."""
from pathlib import Path
import subprocess
import sys

if __name__=='__main__':
    root=Path(__file__).resolve().parent
    subprocess.run([sys.executable,str(root/'typeA_support_audit.py'),
                    '--n','7','--max-b','2','--output',
                    str(root/'sl7_support_audit.json')],check=True,cwd=root)
