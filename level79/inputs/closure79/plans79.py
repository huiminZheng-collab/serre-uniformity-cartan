import sys,json,os,time
from pathlib import Path
from array import array
from collections import defaultdict
from forms79 import base,po,mat,piv,jets,q,p,g,read,h,c,vec,table,kernel,mdeg
here=Path(__file__).resolve().parent
start=time.monotonic()
def note(*t):print(round(time.monotonic()-start,2),*t,flush=True)
def load(f):return json.loads((here/f).read_bytes())
def get(b,N):return base(b,N)
