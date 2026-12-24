import subprocess
from pathlib import Path
root=Path(__file__).resolve().parents[1]
command=['conda','list','-n','ogs2go-dating','--explicit','--md5']
result=subprocess.run(command,text=True,stdout=subprocess.PIPE,check=True)
(root/'environment/dating-linux-64.explicit.txt').write_text(result.stdout)
