"""Compare independent local regenerations with the three archived arrays."""
import csv
import sys
from pathlib import Path


def read(folder, p):
    with (folder/f'array{p}.csv').open() as src:
        rows = list(csv.DictReader(src))
    data = {(r['pulsars'],r['regime'],r['test'],r['eta'],r['strain_ratio'],r['n']):r for r in rows}
    if len(data)!=32 or len(rows)!=32:
        raise ValueError(f'Expected 32 unique rows for {p} pulsars')
    return data


def main(folder):
    success = True
    for p in (32,100,200):
        ref = read(Path(__file__).resolve().parents[1]/'results',p)
        new = read(folder,p)
        if ref.keys()!=new.keys():
            raise ValueError(f'Incompatible design for {p} pulsars')
        for key in ('hits','false','cutoff'):
            diff = [abs(float(ref[k][key])-float(new[k][key])) for k in ref]
            print(p,key,'rows changed',sum(x!=0 for x in diff),'max absolute change',max(diff))
            if key!='cutoff' and max(diff):
                success = False
    return 0 if success else 1


if __name__=='__main__':
    sys.exit(main(Path(sys.argv[1])))
