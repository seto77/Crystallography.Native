"""Build one fixed numerical COFF archive. Run under a VS 18 x64 developer shell."""
from pathlib import Path
import argparse,hashlib,re,shutil,subprocess as sp,os,concurrent.futures as ex
here=Path(__file__).resolve().parent
ap=argparse.ArgumentParser();ap.add_argument('archive',type=Path);ap.add_argument('build',type=Path);ap.add_argument('flang_env',type=Path);ap.add_argument('--vsroot',type=Path,required=True);args=ap.parse_args()
base=args.build.resolve();base.mkdir(parents=True,exist_ok=False);src=base/'OpenBLAS-0.3.34';build=base/'ninja';lib=args.flang_env.resolve()/'Library';vs=args.vsroot.resolve()
llvm=vs/'VC/Tools/Llvm/x64/bin';cmakebin=vs/'Common7/IDE/CommonExtensions/Microsoft/CMake'
os.environ['PATH']=os.pathsep.join(map(str,[llvm,cmakebin/'CMake/bin',cmakebin/'Ninja',lib/'bin']))+os.pathsep+os.environ['PATH']
# 261203Cl 追加
def run(cmd,cwd=base):sp.run(cmd,cwd=cwd,check=True)
tar=args.archive.resolve();assert hashlib.sha256(tar.read_bytes()).hexdigest()=='cd7e129868320cc2d033afa920e31202dfe0b8066a5b66661900ccc0f197dfed'
for exe,version in [('clang-cl','22.1.3'),('flang','22.1.8')]:
 assert version in sp.check_output([exe,'--version'],text=True)
run(['tar.exe','-xf',str(tar)]);patch=base/'source.patch';patch.write_bytes((here/'source.patch').read_bytes().replace(b'\r\n',b'\n'))
run(['git','apply','--no-index','--whitespace=nowarn',str(patch)],src)
# 261203Cl: share the packing buffer configuration with the parent lease.
config=(here.parents[2]/'FixedBlas/slot_config.h').read_text(encoding='utf-8')
exponent=int(re.search(r'^#define RECIPRO_BLAS_BUFFER_EXPONENT (\d+)$',config,re.M)[1])
# Verify the *actual* upstream definitions while compiling driver/others/parameter.c.
param=src/'driver/others/parameter.c'
with param.open('a', encoding='ascii') as probe:
 probe.write(f'\n#if BUFFER_SIZE != {32<<exponent}UL\n#error inconsistent OpenBLAS BUFFER_SIZE\n#endif\n#pragma detect_mismatch("ReciproBlasBufferExponent", "{exponent}")\n#pragma message("verified OpenBLAS BUFFER_SIZE={32<<exponent}")\n')
flags=(here/'cmake-options.txt').read_text().splitlines()
flags=[f+' /DBUFFERSIZE='+str(exponent) if f.startswith('-DCMAKE_C_FLAGS_RELEASE=') else f for f in flags]
run(['cmake','-G','Ninja','-S',str(src),'-B',str(build),*flags])
f=build/'CMakeFiles/rules.ninja';s=f.read_text()
# 261203Cl 追加
def asm(m):
 cmd=m[2].split('}')[-1].strip().split()[0]
 assert cmd.lower().endswith('clang.exe'),cmd
 return m[1]+'command = '+cmd+f' -DBUFFERSIZE={exponent} $DEFINES $INCLUDES -DMS_ABI -DUSE_LOCKING -DMAX_CPU_NUMBER=64 -DMAX_PARALLEL_NUMBER=1 -DSMALL_MATRIX_OPT -DNO_AFFINITY -DNO_WARMUP -march=haswell -O2 -MD -MT $out -MF $DEP_FILE -c $in -o $out'
s,count=re.subn(r'(rule ASM_COMPILER[^\n]*\n(?:  (?!command =)[^\n]*\n)*  )command = ([^\n]*)',asm,s);assert count;f.write_text(s)
order=(here/'members.txt').read_text().splitlines();required=set(order);objects={};fort={}
for m in re.finditer(r'^build (\S+\.obj): (C|ASM|Fortran)_COMPILER', (build/'build.ninja').read_text(),re.M):
 t=m[1];name=Path(t).name
 if 'utest/' in t or 'ctest/' in t or name not in required or name in objects or name in fort:continue
 if m[2]=='Fortran':
  fort[name]=next(f for f in [src/'lapack-netlib'/sub/name[:-4] for sub in ('SRC','INSTALL')] if f.is_file())
 else:objects[name]=build/t
assert set(objects)|set(fort)==required
# 261203Cl 追加: preserve both invocations, including the reconstructed ASM rule.
commands=[]
for name in ('parameter.c.obj', next(n for n in order if n.lower().endswith('.s.obj'))):
 target=objects[name].relative_to(build).as_posix()
 commands.append(sp.check_output(['ninja','-C',str(build),'-t','commands',target],text=True).splitlines()[-1])
(base/'packing-build.txt').write_text(f'BUFFER_SIZE={32<<exponent} bytes; BUFFERSIZE={exponent}\n'+'\n'.join(commands)+'\n',encoding='utf-8')

run(['ninja','-C',str(build),'-j4',*[str(f.relative_to(build)).replace('\\','/') for f in objects.values()]])
stage=base/'members';stage.mkdir()
# 261203Cl 追加
def fc(f):
 dest=stage/(f.name+'.obj')
 run(['flang','-O3','-march=haswell','-fms-runtime-lib=static','-c',str(f),'-o',str(dest)],stage)
 return dest
fc(src/'lapack-netlib/SRC/la_constants.f90');fc(fort['la_xisnan.F90.obj'])
with ex.ThreadPoolExecutor(4) as pool:
 for f in pool.map(fc,[f for n,f in fort.items() if n!='la_xisnan.F90.obj']):objects[f.name]=f
objects['la_xisnan.F90.obj']=stage/'la_xisnan.F90.obj'
# 261203Cl 変更前: the following parent-owned objects used to be built and packed here.
# adapt=stage/'adapter-static.obj';run(['clang-cl','/nologo','/O2','/MT','/arch:AVX2','/DLLVM_FORTRAN','/DF_STATIC','/c',str(here/'adapter.c'),'/Fo'+str(adapt)],stage)
# run(['clang-cl','/nologo','/O2','/std:c++20','/MT','/EHsc','/arch:AVX2','/DRECIPRO_FIXED_GEMM','/c','GemmChecked.cpp','/Fo'+str(gemm)],stage)
# pack(stage,objects,order+[adapt.name,div.name,gemm.name],base/'zgeev-s.lib')
# 261203Cl: adapter.c and checked GEMM are compiled by the parent. Keep the compiler builtin in this archive.
bi=lib/'lib/clang/22/lib/windows/clang_rt.builtins-x86_64.lib';mem=next(m for m in sp.check_output(['llvm-ar','t',str(bi)],text=True).splitlines() if m.endswith('divdc3.c.obj'))
div=stage/'divdc3.c.obj';div.write_bytes(sp.check_output(['llvm-ar','p',str(bi),mem]))
objects[div.name]=div
from pack import pack
pack(stage,objects,order+[div.name],base/'zgeev-s.lib')
print('SHA256',hashlib.sha256((base/'zgeev-s.lib').read_bytes()).hexdigest(),flush=True)
