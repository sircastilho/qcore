"""Independent two-layer scattering reference with Decimal real/imaginary blocks."""
from decimal import Decimal as D, localcontext
import json
from pathlib import Path

PI=D("3.1415926535897932384626433832795028841971693993751058209749445923078164062862089986280348253421170679")
M=D("9.1093837139e-31")
H=D("6.62607015e-34")
EV=D("1.602176634e-19")


def solve(widths,barriers):
    # Unknown order r,A,B,C,D,t, with layer exponentials based at left ends.
    k=(2*M*EV).sqrt()*2*PI/H*D("1e-9")
    u,v=[k*D(q).sqrt() for q in barriers]
    x,y=[a*D(w) for a,w in zip((u,v),widths)]
    a,b=x.exp(),(-x).exp()
    c,d=y.exp(),(-y).exp()
    real=[[1,-1,-1,0,0,0],[0,-u,u,0,0,0],[0,a,b,-1,-1,0],
          [0,u*a,-u*b,-v,v,0],[0,0,0,c,d,-1],[0,0,0,v*c,-v*d,0]]
    imag=[[D(0)]*6 for _ in range(6)]
    imag[1][0]=imag[5][5]=-k
    rhs=[-1,0,0,0,0,0,0,-k,0,0,0,0]
    mat=[list(map(D,r))+[-z for z in i] for r,i in zip(real,imag)]
    mat+=[i+list(map(D,r)) for r,i in zip(real,imag)]
    mat=[row+[D(t)] for row,t in zip(mat,rhs)]
    for j in range(12):
        p=max(range(j,12),key=lambda i:abs(mat[i][j]))
        mat[j],mat[p]=mat[p],mat[j]
        mat[j]=[z/mat[j][j] for z in mat[j]]
        for i in range(12):
            if i!=j:
                mat[i]=[z-mat[i][j]*w for z,w in zip(mat[i],mat[j])]
    coeff=[row[-1] for row in mat]
    T=coeff[5]**2+coeff[11]**2
    R=coeff[0]**2+coeff[6]**2
    assert abs(T+R-1)<D("1e-48")
    exponent=2*(x+y)
    W=(-exponent).exp()
    return dict(T=T,R=R,exponent=exponent,wkb=W,ratio=T/W)


def run():
    cases={"base":(["0.2","0.3"],[1,4]),"reversed":(["0.3","0.2"],[4,1]),
           "equal_width":(["0.25","0.25"],[1,4]),"zero":(["0","0"],[1,4]),
           "split":(["0.25","0.25"],[1,1]),"single":(["0.5","0"],[1,1]),
           "first":(["0.2","0"],[1,4]),"second":(["0","0.3"],[1,4])}
    result={}
    for prec in (60,90):
        with localcontext() as ctx:
            ctx.prec=prec
            rows={key:solve(*params) for key,params in cases.items()}
            for key,row in rows.items():
                if result:
                    assert all(abs(value-result[key][field])<D("1e-48") for field,value in row.items())
            result=rows
            assert abs(rows["base"]["T"]-rows["reversed"]["T"])<D("1e-48")
            assert abs(rows["split"]["T"]-rows["single"]["T"])<D("1e-48")
            assert abs(rows["zero"]["T"]-1)<D("1e-48")
            ratio=rows["base"]["T"]/(rows["first"]["T"]*rows["second"]["T"])
    data=dict(precisions=[60,90],m_kg=str(M),h_Js=str(H),eV_J=str(EV),lead_kinetic_eV=1,
              ratio_definition="T/wkb",base_over_product=str(ratio),cases={})
    for name,row in result.items():
        widths,barriers=cases[name]
        data["cases"][name]=dict(width_nm=widths,excess_eV=barriers,**{k:str(v) for k,v in row.items()})
        print(name,{k:float(v) for k,v in row.items()})
    print("base_over_product",float(ratio))
    path=Path("results/task_13/oracle.json")
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(data,indent=2)+"\n")


if __name__=="__main__":
    run()
