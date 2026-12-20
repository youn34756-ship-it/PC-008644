"""Independent physical-coordinate and polynomial checks. No files written."""
import csv
from pathlib import Path
from decimal import Decimal, ROUND_HALF_UP
from math import comb
import numpy as np
from scipy.stats import binomtest

ROOT = Path(__file__).resolve().parents[1]


def check_projector(a, count):
    f = a.f
    model = a.geometry(count)
    w,v,n,cov,L,tau = model
    assert np.allclose(w@f.ev,1)
    H = f.hd
    I = np.eye(count)
    K = H-.5*I
    assert np.linalg.eigvalsh(K).min()>-1.e-12
    mats = []
    for r in a.diag(a.T)/v:
        u = np.linalg.inv(H+r*I)
        m = u@H@u
        mats.append(m/np.trace(m@H))
    M = np.stack(mats)
    def contract(B,U,C,V):
        sp = np.einsum('iab,jba->ij',M@B,M@C)
        time = np.array([[np.sum(U[i:i+2,j:j+2]*V[i:i+2,j:j+2])
                          for j in range(0,30,2)] for i in range(0,30,2)])
        return sp*time/2
    E = contract(K,a.V,K,a.V)
    P = contract(I/2,a.V,I/2,a.V)
    EP = 2*contract(K,a.V,I/2,a.V)
    ref = np.stack([contract(I,a.T,I,a.T),2*contract(H,a.V,I,a.T),E+P+EP])
    np.testing.assert_allclose(cov,ref,rtol=1.e-9,atol=1.e-28)
    k, = np.flatnonzero(f.K[1:-1]==10)
    g = a.A[k]
    x = [g@m@g for m in ref[::-1]]
    if count==32:
        np.testing.assert_allclose(x,[.961387668,.866276664,.2342004354],rtol=2e-9)
    print('P',count,'k=10 variance GW, mixed, timing',*(round(val,9) for val in x))
    # Couple the unit Gaussian signal and timing terms, compare to direct squaring.
    rng = np.random.default_rng(102+count)
    draw = lambda: rng.standard_normal((19,30,count))
    s = a.symroot(a.V)@draw()@a.symroot(H)
    t = a.symroot(a.T)@draw()
    def raw(x,y):
        xx = (x@f.rot).reshape(19,15,2,count)
        yy = (y@f.rot).reshape(xx.shape)
        return (xx*yy*w[:,None,:]).sum((2,3))/2
    poly = np.stack([raw(t,t),2*raw(t,s),raw(s,s)])
    num,den = a.polynomials(poly,model)
    for j in range(128):
        mat = a.bernstein(j/128,(j+1)/128)
        c,d = num@mat,den@mat
        assert np.min(d)>0
        for r in (0.,.37,1.):
            u = (j+r)/128
            b = np.array([comb(4,i)*r**i*(1-r)**(4-i) for i in range(5)])
            expected = np.array([u**i*(1-u)**(4-i) for i in range(5)])
            np.testing.assert_allclose(mat@b,expected,atol=5.e-15)
            if j in (0,1,42,64,75,100,127):
                y = (u*s+(1-u)*t).reshape(19,15,2,count)
                power = ((y@M)*y).sum((2,3))/2
                score = a.score(power,(1-u)**2,model)
                np.testing.assert_allclose((c@b)/(d@b),score,rtol=1.e-9,atol=1.e-11)
                assert np.all(score<=(c/d).max(1)+1.e-9)
    # The legacy interface now explicitly turns off both timing terms.
    assert not f.noise_cov(0,0).any()
    assert f.noise_cov(0).any()
    assert np.isfinite(f.experiment(4,.35,0,70,True,red_amp=0.)).all()


def check_table(a, count):
    path = ROOT/'results'/f'array{count}.csv'
    with path.open() as stream:
        rows = list(csv.DictReader(stream))
    expected = {(reg,rule,e,1.) for reg in ('fixed','add') for rule in ('matched','unknown')
                for e in a.f.eta_grid}
    expected.update(('stress',r,.5,t) for r in ('unknown','frozen') for t in (.9,1.1))
    vals = {}
    for row in rows:
        key = row['regime'],row['test'],float(row['eta']),float(row['strain_ratio'])
        expected.remove(key)
        assert int(row['pulsars'])==count and int(row['n'])==12000
        assert 0<float(row['cutoff'])<1.e4
        for label,x,y,z in [('false','fpr','fpr_lo','fpr_hi'),('hits','power','lo','hi')]:
            hits = int(row[label])
            ci = binomtest(hits,12000).proportion_ci()
            np.testing.assert_allclose([hits/12000,*ci],[float(row[col]) for col in (x,y,z)],
                                       rtol=0,atol=1.e-10)
        vals[key] = row
    assert not expected
    assert len({r['cutoff'] for r in rows if r['test']=='unknown'})==1
    for rule in ['matched','unknown']:
        for col in ['hits','false','cutoff']:
            assert vals['fixed',rule,0.,1.][col]==vals['add',rule,0.,1.][col]
    for t in (.9,1.1):
        assert vals['stress','frozen',.5,t]['cutoff']==vals['add','matched',.5,1.]['cutoff']
    doc = (ROOT/'Arrays.md').read_text()
    for reg in ('fixed','add'):
        for rule in ('matched','unknown'):
            values = [vals[reg,rule,e,1.]['hits'] for e in a.f.eta_grid]
            pct = [(Decimal(v)/120).quantize(Decimal('.01'),rounding=ROUND_HALF_UP) for v in values]
            assert '|'+ '|'.join([str(count),reg,rule,*map(str,pct)])+'|' in doc
    for reg,rule,t in [('add','unknown',1.),('add','matched',1.),('stress','unknown',.9),
                       ('stress','unknown',1.1),('stress','frozen',.9),('stress','frozen',1.1)]:
        row = vals[reg,rule,.5,t]
        assert f"|{count}|{rule}|{t:.1f}|{row['false']}|{row['hits']}|" in doc


def main():
    import arrays as a
    try:
        for p in (32,100,200):
            check_projector(a,p)
            check_table(a,p)
        print('Checked 96 forecasts, 192 intervals, the 3 geometries and all 128 calibration cells.')
    finally:
        a.f.configure(32)
