"""Build local replay inputs separately from submission attachments."""
from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED,ZIP_STORED
from pathway_inputs import W,ROOT
from path_harmonize import TISSUES
from path_joint_regions import CODES
def pack(name,members,directory):
    with ZipFile(directory/name,'w',ZIP_DEFLATED,compresslevel=2)as z:
        for f in members:z.write(f,f.relative_to(W),compress_type=ZIP_STORED if f.suffix in ['.gz','.npz']else ZIP_DEFLATED)
    with ZipFile(directory/name)as z:assert z.testzip()is None
def main():
    out=ROOT/'Analysis inputs';out.mkdir(exist_ok=True)
    for cohort in sorted((W/'cells').iterdir()):
        if (cohort/'X.npz').exists():
            pack('Cells '+cohort.name+'.zip',[cohort/f for f in ['X.npz','obs.tsv','genes.txt','excluded_markers.txt']],out)
    def common(b):return [b/(p+'.'+ext)for p in ['FIN','EUR']for ext in ['fam','bed','bim']]
    def assays(b,g):return [b/g/f for f in ['qtl.besd','qtl.esi','qtl.epi','result_FIN.smr','result_EUR.smr']]
    pack('Blood and GTEx SMR inputs.zip',[W/'IDD.ma',*common(W/'ld'),*[f for t in TISSUES for f in assays(W,t)]],out)
    b=W/'joint_SMR';pack('Joint tissue SMR inputs.zip',[b/'disease.ma',*common(b),*[f for t in CODES for f in assays(b,t)]],out)
    print('Nine checked, independently extractable numerical input archives.')
if __name__=='__main__':main()

