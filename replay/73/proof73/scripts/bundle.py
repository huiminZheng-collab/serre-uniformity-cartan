"""Assemble the English proof. Check local Markdown links and table widths."""
from pathlib import Path
from posixpath import normpath
import re
root=Path(__file__).resolve().parent.parent
parts=['Proof73.md','notes/Criterion.md','notes/Localization.md','notes/Parameters.md',
       'rank/RANK.md','height/CM.md','rank/PHI.md','notes/Correspondences.md',
       'jets/local293.md','height/HEIGHT.md','notes/ThirdKind.md','notes/Transfer79.md','Evidence.md']
out='Proof73-complete.md'
def check(s):
    cols=None
    for l in s.splitlines():
        if l.startswith('|') and l.rstrip().endswith('|'):
            if cols is None:cols=l.count('|')
            assert cols==l.count('|'),(cols,l)
        else:cols=None
def link(fn):
    def rewrite(m):
        key=m.group(1)
        if key.startswith(('https://','http://','#')) or '.' not in key:return m[0]
        path=normpath(str(Path(fn).parent/key))
        if path==out:return '](#part-1)'
        assert '..' not in Path(path).parts and (root/path).is_file(),(fn,path)
        return '](' + ('#part-'+str(1+parts.index(path)) if path in parts else path) + ')'
    return rewrite
index=['# Level 73 · Proof and supporting calculations','',
       'The theorem and its proof come first. Parts 2–11 supply the lemmas and computations. Part 12 is independent of the theorem. Part 13 gives the evidence index and dependencies. Relative file links assume the saved directory layout.','']
sections=[]
for number,fn in enumerate(parts+['Conclusion-zh.md','height/README.md'],1):
    s=(root/fn).read_text().strip()
    assert s.startswith('# ')
    check(s)
    s=re.sub(r'\]\(([^\s()]+(?:\([^\s()]*\)[^\s()]*)?)\)',link(fn),s)
    if number>len(parts):continue
    title=s.splitlines()[0][2:]
    index.append(f'{number}. [{title}](#part-{number})')
    sections.append(f'<a id="part-{number}"></a>\n\n'+s)
    print(number,fn,len(s))
full='\n'.join(index)+'\n\n---\n\n'+'\n\n---\n\n'.join(sections)+'\n'
mathtext=full.replace('\\\\',' ')
assert mathtext.count(r'\[')==mathtext.count(r'\]') and mathtext.count(r'\(')==mathtext.count(r'\)')
(root/out).write_text(full)
print('PASS links, tables and math delimiters',len(full.encode()),'bytes')
