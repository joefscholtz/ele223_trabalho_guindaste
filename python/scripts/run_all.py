"""Roda todas as etapas."""
import subprocess
import sys
from pathlib import Path

for script in sorted(Path(__file__).parent.glob("0*.py")):
    print(f"\n########## {script.name}")
    subprocess.run([sys.executable, str(script)], check=True)
