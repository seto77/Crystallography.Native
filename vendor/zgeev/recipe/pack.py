from pathlib import Path
import subprocess as sp,struct,hashlib
# 261203Cl 追加
def pack(stage,objects,order,out):
 stage.mkdir(exist_ok=True,parents=True);manifest=[]
 for name in order:
  raw=bytearray(objects[name].read_bytes())
  if raw[:2]!=b'\x64\x86':raise ValueError(name+' is not ordinary AMD64 COFF')
  raw[4:8]=b'\0'*4 # COFF TimeDateStamp, outside every section.
  (stage/name).write_bytes(raw)
  manifest.append(hashlib.sha256(raw).hexdigest()+'  '+name)
 args=stage/'members.rsp';args.write_text('\n'.join(order)+'\n')
 (out.parent/'members.sha256').write_text('\n'.join(manifest)+'\n')
 sp.run(['llvm-lib','/nologo','/out:'+str(out),'@members.rsp'],cwd=stage,check=True)
