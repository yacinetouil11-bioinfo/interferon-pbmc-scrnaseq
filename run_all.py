import os
import subprocess
import sys
import time
from pathlib import Path

root = Path(__file__).parent
env = {**os.environ, "PYTHONPATH": str(root), "PYTHONWARNINGS": "ignore", "OMP_NUM_THREADS": "1"}

for script in sorted((root / "scripts").glob("*.py")):
    start = time.time()
    subprocess.run([sys.executable, str(script)], check=True, cwd=root, env=env, stdout=subprocess.DEVNULL)
    print(f"{script.name}: {time.time() - start:.0f} s", flush=True)
