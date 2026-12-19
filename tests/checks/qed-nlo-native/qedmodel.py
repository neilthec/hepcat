"""Generate a one-species comparison UFO in a private copy of MG5 3.8.1.

Follow the OS external-leg convention of loop_sm, with the Abelian rules
of Ossola, Papadopoulos and Pittau, 0802.1876. The tree and Lorentz
structures come from MadGraph, never from HEPCAT.
"""
from pathlib import Path
import shutil,re,sys
mg = Path(sys.argv[1] if len(sys.argv)>1 else "MG")
base = mg/'models/loop_sm'
d = mg/'models/QEDmass'
d.mkdir()
for f in base.glob('*.py'):
    shutil.copyfile(f,d/f.name)
def put(f,s):
    (d/(f+'.py')).write_text(s)
def read(f):
    return (base/(f+'.py')).read_text()
orders=read('coupling_orders')
put('coupling_orders',orders[:orders.index("QCD =")]+"""
QED=CouplingOrder(name='QED',hierarchy=2,expansion_order=99,perturbative_expansion=1)
QCD=CouplingOrder(name='QCD',hierarchy=1,expansion_order=99,perturbative_expansion=0)
""")
s=read("vertices")
put('vertices',s[:s.index('# ===')]+s[s.index('V_18 ='):s.index('V_19 =')])
put('particles',read('particles').split('# Wavefunction renormalization')[0]+'''
e__minus__.loop_particles = [[[11,22]]]
e__minus__.counterterm = {(1,0,0):CTParam.eWave.value}
A.loop_particles = [[[11]]]
A.counterterm = {(1,0,0):CTParam.aWave.value}
''')
put('CT_parameters',read('CT_parameters').split('################')[0]+r'''
u = '(ee**2/(16.0*cmath.pi**2))'
L = '(-reglog(Me**2/MU_R**2))'
B = '(4.0+3.0*'+L+')'
eWave = CTParameter(name='eWave',type='real',value={-1:'-1.5*'+u,0:'-0.5*'+u+'*'+B},texname='de')
aWave = CTParameter(name='aWave',type='real',value={-1:'-2.0/3.0*'+u,0:'-2.0/3.0*'+u+'*'+L},texname='da')
massOS = CTParameter(name='massOS',type='complex',value={-1:'3.0*complex(0,1)*Me*'+u,0:'complex(0,1)*Me*'+u+'*'+B},texname='dm')
chargeOS = CTParameter(name='chargeOS',type='real',value={-1:'2.0/3.0*'+u,0:'2.0/3.0*'+u+'*'+L},texname='dq')
''')
put('CT_couplings',read('CT_couplings').split('################')[0]+'''
def ct(name, n, expr):
    return Coupling(name=name, value=expr, order={'QED':n})
iU = '(complex(0,1)*ee**2/(16.0*cmath.pi**2))'
QEEp=ct('QEEp',2,iU)
QEEm=ct('QEEm',2,'2.0*Me*'+iU)
QEEA=ct('QEEA',3,'2.0*ee*'+iU)
QAAp=ct('QAAp',2,'(2.0/3.0)*'+iU)
QAAm=ct('QAAm',2,'-4.0*Me**2*'+iU)
QAAAA=ct('QAAAA',4,'(4.0/3.0)*ee**2*'+iU)
QMass=ct('QMass',2,'massOS')
QCharge=ct('QCharge',3,'-complex(0,1)*ee*chargeOS')
''')
put('CT_vertices',read('CT_vertices').split('################')[0]+'''
f,g,a=P.e__plus__,P.e__minus__,P.A
def vertex(name,legs,structures,loops,coeffs,kind='R2'):
    return CTVertex(name=name, particles=legs, color=['1'], lorentz=structures,
        loop_particles=loops, couplings={(0,j,0):x for j,x in enumerate(coeffs)},type=kind)
R2ee=vertex('R2ee',[f,g],[L.R2_QQ_1,L.R2_QQ_2],[[[g,a]]],[C.QEEp,C.QEEm])
R2eeA=vertex('R2eeA',[f,g,a],[L.FFV1],[[[g,a]]],[C.QEEA])
R2aa=vertex('R2aa',[a,a],[L.R2_GG_1,L.R2_GG_3],[[[g]]],[C.QAAp,C.QAAm])
R2aaaa=vertex('R2aaaa',[a,a,a,a],[L.R2_GGVV],[[[g]]],[C.QAAAA])
UVe=vertex('UVe',[f,g],[L.R2_QQ_2],[[[g,a]]],[C.QMass],'UVmass')
UVq=vertex('UVq',[f,g,a],[L.FFV1],[],[C.QCharge],'UVtree')
''')
