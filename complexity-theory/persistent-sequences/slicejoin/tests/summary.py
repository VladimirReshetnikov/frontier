"""Summarize paired benchmark data. Also check published deterministic work counts."""
import sys,csv,statistics
from pathlib import Path
def main(path):
    def rows(name):
        with (path/(name+'.csv')).open() as f:
            return list(csv.DictReader(f))
    for row in rows('work'):
        n=int(row['n'])
        if row['operation']=='split':
            assert int(row['element_lifts'])==(n//8+int(n**0.5) if row['method']=='DirectSparseDeque' else 0)
    for row in rows('cross_scale'):
        n=int(row['larger_n'])
        if row['method']=='DirectSparseDeque':
            assert int(row['lifts'])>=n//16-int(n**0.5)//4
        else:
            assert int(row['lifts'])==0 and int(row['products'])==2
    a=rows('repeat')
    print('n   APFT_us   SJ2_us   SJ3_us   ratio_APFT_to_SJ3   SJ2_wins   SJ3_wins')
    for n in sorted(set(int(t['n']) for t in a)):
        q=[t for t in a if int(t['n'])==n]
        assert len(q)==len({t['seed'] for t in q})==7
        values=[statistics.median(float(t[k]) for t in q) for k in ('APFT_us','SJ_us','SJ3_us')]
        wins=[sum(float(t[k])<float(t['APFT_us']) for t in q) for k in ('SJ_us','SJ3_us')]
        print(n,*values,round(values[0]/values[-1],3),*wins)
if __name__=='__main__':
    main(Path(sys.argv[1] if len(sys.argv)>1 else 'results'))
