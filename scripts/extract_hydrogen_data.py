from pathlib import Path
import json
import hashlib
import sys
from collections import Counter
from decimal import Decimal
REF_COMMIT="bca1eaabf8aac1baa10a014aed6f54a44c56caa2"
NUCLEAR_SOURCE=[
("pp",4,"p p","d","bet+",0.2668,"pp"),
("pep",4,"p p","d","ec",1.445,"pp"),
("pd",4,"p d","he3",None,0,"pp"),
("he3he3",5,"he3 he3","p p he4",None,0,"pp"), # actual chapter checked below dynamically
("he3he4",4,"he3 he4","be7",None,0,"pp"),
("be7ec",1,"be7","li7","ec",0.814,"pp"),
("li7p",5,"p li7","he4 he4",None,0,"pp"),
("be7p",4,"p be7","b8",None,0,"pp"),
("b8decay",2,"b8","he4 he4","wc12",6.735,"pp"),
("hep",4,"p he3","he4","bet+",9.628,"pp"),
("c12p",4,"p c12","n13",None,0,"cno"),
("n13decay",1,"n13","c13","wc12",0.7063,"cno"),
("c13p",4,"p c13","n14",None,0,"cno"),
("n14p",4,"p n14","o15",None,0,"cno"),
("o15decay",1,"o15","n15","wc12",0.9964,"cno"),
("n15pa",5,"p n15","he4 c12",None,0,"cno"),
("n15pg",4,"p n15","o16",None,0,"cno"),
("o16p",4,"p o16","f17",None,0,"cno"),
("f17decay",1,"f17","o17","wc12",0.9977,"cno"),
("o17pa",5,"p o17","he4 n14",None,0,"cno"),
]
# Reaclib chapter 6 is 2->3; chapter 5 is 2->2. Infer from exact graph.
CHAPTERS={1:(1,1),2:(1,2),3:(1,3),4:(2,1),5:(2,2),6:(2,3),7:(2,4),8:(3,1),9:(3,2),10:(4,2),11:(1,4)}
ISOTOPES=[("p",1,1),("d",2,1),("he3",3,2),("he4",4,2),("li7",7,3),("be7",7,4),("b8",8,5),("c12",12,6),("n13",13,7),("c13",13,6),("n14",14,7),("o15",15,8),("n15",15,7),("o16",16,8),("f17",17,9),("o17",17,8)]
def main(rate_file,mass_file,out):
    rb=Path(rate_file).read_bytes(); mb=Path(mass_file).read_bytes()
    if len(rb)!=18667277: raise ValueError("wrong source size")
    # Match immutable Git blob digest too, then record SHA256.
    if hashlib.sha1(b"blob "+str(len(rb)).encode()+b"\0"+rb).hexdigest()!="a5c649c0ca5b1555323c7a5fa27a144eee056cff": raise ValueError("wrong source blob")
    if hashlib.sha256(mb).hexdigest()!="2f202b6407b9c47bcf390445c663d783280fb4636d44891ad8f902fe91f68959": raise ValueError("wrong mass source")
    table={}
    for ln in mb.decode().splitlines()[5:]:
        a,z,m=ln.split();table[(int(a),int(z))]=Decimal(m)
    m={n:table[(a,z)] for n,a,z in ISOTOPES}
    rows=rb.decode().splitlines()
    assert len(rows)%4==0
    result=[]
    for name,_,rs,ps,tag,nu,group in NUCLEAR_SOURCE:
        rs=rs.split();ps=ps.split();sets=[]; actual_chapter=None; q=[]
        for j in range(0,len(rows),4):
            chapter=int(rows[j])
            if CHAPTERS[chapter]!=(len(rs),len(ps)):continue
            h=rows[j+1]
            ns=[h[i:i+5].strip() for i in range(5,35,5) if h[i:i+5].strip()]
            if Counter(ns[:len(rs)])!=Counter(rs) or Counter(ns[len(rs):])!=Counter(ps):continue
            if h[48:49]=="v" or (tag is not None and h[43:47].strip()!=tag):continue
            if tag is None and h[47]=="w":continue
            actual_chapter=chapter
            sets.append({"label":h[43:50].strip(),"a":[float(rows[j+2][i:i+13]) for i in range(0,52,13)]+[float(rows[j+3][i:i+13]) for i in range(0,39,13)]})
            q.append(float(h[52:64]))
        if not sets: raise ValueError(name)
        result.append({"id":name,"reactants":rs,"products":ps,"group":group,"weak":"capture" if tag=="ec" else ("beta_plus" if tag else "none"),"chapter":actual_chapter,"reaclib_q_mev":q,"q_mev":float(sum(m[i] for i in rs)-sum(m[i] for i in ps)),"neutrino_mev":nu,"sets":sets})
    manifest={"source_commit":REF_COMMIT,"rate_file":"reaclib_default2_20250330","rate_blob_sha1":"a5c649c0ca5b1555323c7a5fa27a144eee056cff","rate_sha256":hashlib.sha256(rb).hexdigest(),"mass_file":"mass_excess2020.txt","mass_sha256":hashlib.sha256(mb).hexdigest(),"isotopes":[{"name":n,"A":a,"Z":z,"atomic_mass_excess_mev":float(m[n])} for n,a,z in ISOTOPES],"reactions":result}
    Path(out).write_text(json.dumps(manifest,indent=2)+"\n",encoding="utf-8")
if __name__=="__main__": main(*sys.argv[1:])
