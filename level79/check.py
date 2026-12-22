"""Read-only checks on the supplied level-79 data. Python 3.10+, standard library only."""
from pathlib import Path
import hashlib
import json
import subprocess
import sys

if not __debug__:
    raise RuntimeError("Run without -O")
HERE = Path(__file__).resolve().parent
SIEVE = HERE / "sieve"
TRIALS = HERE / "trials"


def replay(script, *args, must):
    command = [sys.executable, "-I", "-B", str(script), *args]
    proc = subprocess.run(command, text=True, capture_output=True, check=False)
    if proc.returncode or any(s not in proc.stdout for s in must):
        raise RuntimeError(f"{script.name} did not pass\n{proc.stdout}\n{proc.stderr}")
    print(script.name, "OK")


def labels():
    lines = (SIEVE / "labels79.txt").read_text(encoding="ascii").splitlines()
    data = {}
    for line in lines:
        s,h,*v = map(int, line.split())
        assert (s,h) not in data and len(v)==6 and all(0<=x<79 for x in v)
        data[s,h] = v
    assert set(data)=={(s,h) for s in [15,17,21,64,69] for h in range(79)}
    # D, j-invariant in characteristic zero, expected bad label, two one-based table rows
    expected = [
        (-4,1728,(69,0),202,477), (-8,8000,(21,22),105,690),
        (-11,-32768,(17,59),216,1068), (-16,287496,(15,5),75,533),
        (-19,-884736,(64,18),46,194), (-67,-5280**3,(64,28),162,974),
        (-163,-640320**3,(17,78),227,428),
    ]
    for field in (317,1423):
        rows = [s.split() for s in (SIEVE / f"psi5_{field}.txt").read_text().splitlines()]
        ref, = [list(map(int, r[1:7])) for r in rows if r[0]==str((-5280**3)%field)]
        assert all(ref)
        for D,j,b,i,k in expected:
            assert b == ((69,0) if D==-4 else (j%79,j//79%79))
            row=rows[(i if field==317 else k)-1]
            assert row[0]==str(j%field)
            z=[int(row[t+1])*data[64,28][t]*pow(ref[t],-1,79)%79 for t in range(6)]
            assert z[0]
            hit = [key for key,g in data.items() if g[0] and
                   all((g[t]*pow(z[0],t+1,79)-z[t]*pow(g[0],t+1,79))%79==0 for t in [1,3])]
            assert hit==[b],(field,D,hit)
    print("Unique matching bad labels for all seven pairs in both tables")


def packet():
    p,q=79,317
    d=json.loads((TRIALS/"O48_trial.json").read_bytes())
    assert (d["D"],d["cmtrace"],d["j"])==(-48,0,[138,6])
    rows=d["rows"]
    assert len(rows)==39
    pts=set()
    marks=set()
    def mm(M,N):
        a,b,c,t=M
        e,f,g,h=N
        return ((a*e+b*g)%p,(a*f+b*h)%p,(c*e+t*g)%p,(c*f+t*h)%p)
    H=d["H"]
    assert mm(H,H)==(31,0,0,31)
    for v in rows:
        assert v["type"]=="O"
        J=tuple(v["J"])
        assert mm(J,J)==(3,0,0,3) and mm(J,H)==tuple(-u%p for u in mm(H,J))
        marks.add(min(J,tuple(-u%p for u in J)))
        for t,n in [("P",266),("tan",228),("log",228)]:
            assert len(v[t])==n and all(len(z)==2 and all(0<=u<q for u in z) for z in v[t])
        X=tuple(map(tuple,v["P"]))
        assert next(a for a in X if any(a))==(1,0)
        pts.update([X,tuple((a,-b%q) for a,b in X)])
    assert len(pts)==78 and len(marks)==39
    assert [2*sum(r["log"][i][0] for r in rows)%q for i in range(228)]==d["v"]["O"]
    print("39 outer labels, 78 distinct geometric coordinates, 228 trace entries OK")


if __name__=="__main__":
    manifest=HERE/"SHA256SUMS.txt"
    entries=manifest.read_text(encoding="ascii").splitlines()
    for line in entries:
        h,f=line.split("  ",1)
        path=(HERE/f).resolve()
        assert HERE in path.parents and hashlib.sha256(path.read_bytes()).hexdigest()==h,f
    print(len(entries),"packaged file hashes OK")
    replay(SIEVE/"cross79.py",must=["PASS seven good-place pairs", "PASS all 391*18"])
    labels()
    replay(SIEVE/"common79.py","--norms",must=["PASS norm test"])
    replay(SIEVE/"fixed79.py",must=["PASS counts conditional"])
    packet()
    replay(TRIALS/"transport79.py",must=["PASS T2","Conditional candidates only"])
    print("PASS for the selected finite tests. Uniqueness in the seven discs remains open here.")
