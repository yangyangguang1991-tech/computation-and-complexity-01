"""Read the three tables back from the PDF and compare each decoded item."""
from pathlib import Path
from pypdf import PdfReader
import re, json
here=Path(__file__).resolve().parent

def collect(f,index):
    doc=PdfReader(f)
    txt=[doc.pages[index+i-1].extract_text() for i in [4,7,8]]
    seeds={'4':{},'5':{}}
    rows=txt[0].splitlines()
    for i,row in enumerate(rows):
        m=re.fullmatch(r'([45]) ([AB]) ([0-9 |]+)',row.strip())
        if m:
            k,tag,v=m.groups()
            if v.strip().endswith('|'):v+=' '+rows[i+1]
            short,long=[list(map(int,r.split())) for r in v.split('|')]
            assert len(short)==(11 if k=='4' else 16)
            seeds[k]['menu' if tag=='A' else 'top']=short+long
    classical={}
    for line in txt[1].splitlines():
        m=re.fullmatch(r'([0-9]+) ([0-9]) ([0-9A-F ]+)',line.strip())
        if m:
            size,q,hexline=m.groups()
            hexline=hexline.replace(' ','')
            assert len(hexline)==3*int(size)
            classical[size]=[int(q),[int(hexline[i:i+3],16) for i in range(0,len(hexline),3)]]
    arrays={}
    rows=[list(map(int,s.split())) for s in txt[2].splitlines() if re.fullmatch(r'[0-9 ]{12,}',s)]
    assert len(rows)==15
    for size in (3,5,7):
        assert rows[0].pop(0)==size
        arrays[str(size)]=rows[:size]
        rows=rows[size:]
    obj=dict(seeds=seeds,classical=classical,arrays=arrays)
    assert obj==json.loads((here/'bitflip_inputs.json').read_text(encoding='utf8'))
    return dict(f=f.name,columns=sum(len(C) for x in seeds.values() for C in x.values()),
        classical_words=sum(len(L) for q,L in classical.values()),
        array_points=sum(len(L) for v in arrays.values() for L in v))
if __name__=='__main__':
    if not __debug__:raise SystemExit('Assertions must be enabled')
    folder=here.parent
    meta=json.loads((folder/'ENTRY.json').read_bytes())
    paper=next(p for p in meta['papers'] if p['source']=='papers/0002/main.tex')
    obj=dict(passed=True,tables=[collect(folder/paper['path'],0)])
    print(json.dumps(obj,indent=2))
