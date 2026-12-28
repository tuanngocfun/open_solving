"""Exercise Track08 parser/schema via mock process output, not a census replay."""
from pathlib import Path
import contextlib,io,runpy,subprocess,sys
from unittest.mock import patch

def require(c,m):
    if not c:raise RuntimeError(m)
def main():
    m=runpy.run_path(str(Path(sys.argv[1])))
    lines=['CENSUS 3001132']
    for (q,pool,mode),nums in m['EXPECTED_66'].items():
        fields=dict(zip(m['FIELDS'],(q,pool,mode,*nums)))
        lines.append('RES '+' '.join(f'{k}={v}' for k,v in fields.items()))
    def invoke(items):
        with patch.object(subprocess,'run',return_value=None), patch.object(subprocess,'check_output',return_value='\n'.join(items)+'\n'), contextlib.redirect_stdout(io.StringIO()):
            m['main']()
    invoke(lines)
    row=lines[1]
    cases={
        'header_wrong': ['CENSUS 3001131',*lines[1:]],
        'missing_row': lines[:-1],
        'duplicate_row_same_length': [*lines[:-1],row],
        'extra_field': [lines[0],row+' bogus=0',*lines[2:]],
        'duplicate_field': [lines[0],row.replace('ch2=', 'ch1='),*lines[2:]],
        'negative_count': [lines[0],row.replace('surv=7202','surv=-7202'),*lines[2:]],
        'wrong_charge': [lines[0],row.replace('ch2=474345799','ch2=474345800'),*lines[2:]],
        'wrong_mode': [lines[0],row.replace('W73_EXACT','FAKE'),*lines[2:]],
        'wrong_pool': [lines[0],row.replace('pool=A','pool=Z'),*lines[2:]],
        'nonzero_mode_c3': [lines[0],row.replace('grp_c3=0','grp_c3=1'),*lines[2:]],
        'wrong_depth': [lines[0],row.replace('d1=0','d1=1'),*lines[2:]],
        'blank_row': [lines[0],'',*lines[2:]],
    }
    for name,ls in cases.items():
        try:invoke(ls)
        except (AssertionError, ValueError, KeyError) as e:
            print(f'REJECTED {name}: {e}')
        else:raise RuntimeError(f'accepted {name}')
    print(f'PASS known-good mock plus {len(cases)}/{len(cases)} malformed mock process outputs rejected (not numerical proof)')
if __name__=='__main__':main()
