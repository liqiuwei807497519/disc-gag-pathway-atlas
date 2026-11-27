"""Run the original SMR binary on matched FinnGen data with FIN and EUR LD sensitivities."""
from pathway_inputs import *
from path_harmonize import TISSUES
import subprocess
from scipy.stats import norm
def command(cmd,log):
    with Path(log).open('w',encoding='utf8') as f:
        p=subprocess.run([str(x)for x in cmd],cwd=W,stdout=f,stderr=subprocess.STDOUT)
    return p.returncode
def run():
    ld=W/'ld'
    if not all((ld/(panel+'.bed')).exists()for panel in ['FIN','EUR']):
        from path_ld import build
        build()
    exe=next(p for p in (PROJECT/'eQTL/software').rglob('smr-1.3.1-win.exe')if '__MACOSX'not in p.parts)
    target=exe.resolve()
    argv=[]
    for panel in ['FIN','EUR']:
        for tissue in TISSUES:
            pre=W/tissue/'qtl';out=W/tissue/('result_'+panel);log=out.with_suffix('.log')
            cmd=[target,'--bfile',ld/panel,'--gwas-summary',W/'IDD.ma','--beqtl-summary',pre,'--peqtl-smr','5e-8','--thread-num','2','--out',out]
            rc=command(cmd,log);f=out.with_suffix('.smr');print(tissue,panel,rc,f.exists(),flush=True)
            argv.append([tissue,panel,rc,f.exists(),len(pd.read_csv(f,sep=r'\s+'))if f.exists()else 0])
    put('SMR job status',pd.DataFrame(argv,columns=['tissue','LD','exit','result_written','rows']))
if __name__=='__main__':run()

