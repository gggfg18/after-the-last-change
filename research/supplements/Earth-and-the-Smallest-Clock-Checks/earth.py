"""2024 UT1 analysis. Run python earth.py offline, or --extract with the C04 file and wheel."""
from pathlib import Path
from datetime import date, timedelta
from decimal import Decimal as D
from hashlib import sha256
import csv, sys, zipfile

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'rotation-2024.csv'
start = date(2024,1,1)
columns=['utc_date','mjd','ut1_utc_s','formal_error_s','bulletin_b_s']
def extract():
    main=ROOT/'eopc04.1962-now'
    wheel=ROOT/'astropy_iers_data-0.2026.12.7.0.34.41-py3-none-any.whl'
    for p in [main,wheel]:
        print(p.name,sha256(p.read_bytes()).hexdigest())
    def get(text):
        seq={}
        for line in text.splitlines():
            if not line.strip() or line.startswith('#'):continue
            a=line.split()
            mjd=int(D(a[4]))
            if 60310<=mjd<=60676:
                assert int(a[3])==0 and mjd not in seq
                seq[mjd]=(date(*map(int,a[:3])).isoformat(),mjd,a[7],a[15])
        return seq
    daily=get(main.read_text("ascii"))
    with zipfile.ZipFile(wheel) as z:
        read=lambda x:z.read("astropy_iers_data/data/"+x).decode("ascii")
        assert get(read('eopc04.1962-now'))==daily
        b={int(t[7:12]):t[154:165].strip() for t in read("finals2000A.all").splitlines()
           if t[7:12].strip().isdigit() and 60310<=int(t[7:12])<=60676}
        assert len(daily)==len(b)==367
        leaps=[int(D(t.split()[0])) for t in read("Leap_Second.dat").splitlines()
               if t.strip() and not t.startswith('#')]
        assert not any(60310<i<=60676 for i in leaps)
    with OUT.open('w',newline='',encoding='ascii') as fp:
        w=csv.writer(fp,lineterminator='\n')
        w.writerow(columns)
        for i in range(60310,60677):w.writerow((*daily[i],b[i]))


def analyze():
    with OUT.open(encoding='ascii') as f:
        data=list(csv.DictReader(f))
    assert len(data)==367
    for i,x in enumerate(data):
        assert x['utc_date']==(start+timedelta(days=i)).isoformat()
        assert int(x['mjd'])==60310+i
    def offsets(key):
        origin=D(data[0][key])
        return {x['utc_date']:1000*(D(x[key])-origin) for x in data}
    y=offsets('ut1_utc_s')
    other=offsets('bulletin_b_s')
    for a in [y,other]:
        for k in [min(a,key=a.get),max(a,key=a.get),'2025-01-01']:
            print(k,a[k],"ms")
    err=max(abs(D(x['ut1_utc_s'])-D(x['bulletin_b_s'])) for x in data)
    print('max absolute series difference, microseconds',err*10**6)
    print('largest tabulated C04 formal error, ms',max(D(x['formal_error_s']) for x in data)*1000)
    print('first and last C04 formal errors, ms',*[D(x['formal_error_s'])*1000 for x in (data[0],data[-1])])
    assert y['2025-01-01']==D('37.5649') and min(y.values())==D('-30.6874')
    assert max(y.values())==D('51.7805') and err<=D('0.000005')
    print('PASS')
    return y

if __name__=='__main__':
    if '--extract' in sys.argv:extract()
    analyze()

