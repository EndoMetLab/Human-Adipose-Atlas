import subprocess,sys
for c in ['C1','C2']:
 subprocess.run([sys.executable,'score.py',c],check=True)
