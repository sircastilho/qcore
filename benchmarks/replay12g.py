"""Rebuild 11J using a local dependency closure with no cached prior results."""
import ast
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import numpy as np

OUT=Path("results/task_12G")
MODULES="maps11g probe11h area11h visible11h weights11i edges11j shaft11j heterogeneous11j compare11j targets12g".split()


def local_files():
    todo=[Path("benchmarks",n+".py") for n in MODULES]
    seen=set()
    while todo:
        f=todo.pop()
        if f in seen:
            continue
        seen.add(f)
        for node in ast.walk(ast.parse(f.read_text())):
            if isinstance(node,ast.ImportFrom):
                names=[node.module or ""]
            elif isinstance(node,ast.Import):
                names=[x.name for x in node.names]
            else:
                continue
            for name in names:
                if name.startswith(("qcore","benchmarks.")):
                    p=Path(name.replace(".","/")+".py")
                    if p.is_file():
                        todo.append(p)
    return sorted(seen|{Path("benchmarks/structures/6IQZ/6IQZ.pdb")})


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def run():
    if not __debug__:
        raise RuntimeError("Replay requires enabled assertions")
    OUT.mkdir(exist_ok=True,parents=True)
    with tempfile.TemporaryDirectory(prefix="qcore12g-") as temp:
        root=Path(temp)
        files=local_files()
        for f in files:
            (root/f).parent.mkdir(exist_ok=True,parents=True)
            shutil.copyfile(f,root/f)
        tracked=set(subprocess.check_output(["git","ls-files"],text=True).splitlines())
        inventory={str(f):dict(sha256=digest(f),tracked=str(f) in tracked) for f in files}
        (OUT/"inputs.json").write_text(json.dumps(inventory,indent=2))
        env=dict(os.environ,OPENBLAS_NUM_THREADS="1",MPLCONFIGDIR=str(root/"mpl"),PYTHONDONTWRITEBYTECODE="1")
        env.pop("PYTHONPATH",None)
        manifest=Path("results/task_11J/manifest.json")
        (OUT/"provenance.json").write_text(json.dumps(dict(executable=sys.executable,version=sys.version,
            runner=digest(Path(__file__)),manifest=digest(manifest)),indent=2))
        for m in MODULES:
            if m=="targets12g":
                shutil.copyfile(manifest,root/manifest)
                for key,value in json.loads(manifest.read_text())["files"].items():
                    if digest(root/key)!=value:
                        raise ValueError(f"Manifest mismatch: {key}")
                if digest(root/"results/task_11I/shares.json")!=digest(Path("results/task_11I/shares.json")):
                    raise ValueError("Geometric baseline mismatch")
            print("Rebuilding",m,flush=True)
            with (OUT/(m+".log")).open("w") as log:
                subprocess.run([sys.executable,"-s","-m","benchmarks."+m],cwd=temp,env=env,
                               stdout=log,stderr=subprocess.STDOUT,check=True,timeout=300)
        result={}
        names={"edges.json","shaft.json","heterogeneous.json","comparison.json"}
        shapes=("flat","sphere","cone","rounded")
        names.update(s+ending for s in shapes for ending in (".npy","-log-area.npy","-shares.json"))
        for shape in shapes:
            path=OUT/(shape+".npz")
            with np.load(root/path) as a,np.load(path) as b:
                assert set(a.files)==set(b.files)=={"mass","unreachable","conditional_hops"}
                for key in a.files:
                    np.testing.assert_array_equal(a[key],b[key])
        assert json.loads((root/OUT/"summary.json").read_text())==json.loads((OUT/"summary.json").read_text())
        for f in sorted(root/"results/task_11J"/name for name in names):
            path=f.relative_to(root)
            if f.suffix==".npy":
                np.testing.assert_array_equal(np.load(f),np.load(path))
            elif f.suffix==".json":
                assert json.loads(f.read_text())==json.loads(path.read_text()),path
            else:
                continue
            result[str(path)]=dict(replay=digest(f),original=digest(path))
        assert len(result)==16
        (OUT/"replay.json").write_text(json.dumps(result,indent=2))
        print("Validated",len(result),"outputs",flush=True)


if __name__=="__main__":
    run()
