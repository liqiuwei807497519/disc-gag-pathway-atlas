"""Assign the additional questions to physical space before any figure is rendered."""
from focus_layout import X,Y
MAIN={1:['Age at maximum burden by SDI','National share by sex'],2:['SDI contributions to net growth','Older-age share at both endpoints'],
3:['Frequency and effect in credible sets','Focal Finnish genotype combinations'],4:['Library depth and co-detection','Donor cell mixture by disease status','Within-donor matrix-state gradient'],
5:['Directional heterogeneity in outer AF','CHST3 identification mode and intensity'],6:['Concentration and composition components'],
7:['Primer recognition at polymer initiation','Catalytic subunit complementation'],8:['Within-preparation biosynthetic balance','Leading-edge pathway overlap'],
9:['Spatial gradient by ligand breadth','Enzyme affinity and turnover','Shared ligand partners under load']}
SUPP={
'S1':['Peptide repertoire sharing','Identification support per sequence','CHST3 detection mode by site','Peptide proximity to attachment sites','Reference abundance and enrichment','Reproducibility across lumbar levels','MRI association after omitting a level'],
'S2':['Age adjustment and expression coupling','Whole-tissue cell mixture and matrix associations','Conditional SMAD3–B3GAT3 coupling','Matched-gene correlation background','Inter-component correlation differences','Full-library depth and donor size','Paired anatomical allocation','Age–severity association','Detection eligibility by cohort'],
'S3':['Control and patient lysate activity','Purified linker acceptors','Phosphorylation-dependent rate','Product recovery versus catalytic activity','Branch choice on the parent peptide','Sequence-dependent acceptor retention','Clinical bikunin ions','Urinary core-protein linker products','Linker knockout and product allocation'],
'S4':['CS/DS and HS co-production','Unmodified versus monosulfated CS','HS positional products','Catalytic dKO complementation','Purified polymerase basic-patch perturbation','Partner dKO chromatographic fingerprints','FAM20C variant product spectrum','C6ST-1 clone composition','Relative substrate affinity and turnover'],
'S5':['Direct versus matched peptide signal','MRI anatomy by level and zone','Transport and synthesis gradients','Direct confirmation among quantified sites','Isolated-cell permutation reference','Intact tissue disease contrasts','Regional transcript allocation','CHST3 abundance and proteome coverage'],
'S6':['Credible-set localization in NP chromatin','MVP phenotype and ancestry profiles','Activity and allele-specific reporter calls','Focal GTEx eQTL slopes','Prior sensitivity of regional colocalization','GTEx signal-pair priors','Variant selection across credible sets','SMAD3 cis regulation by context'],
'S7':['Within-preparation covariance','Peptide/protein contrast agreement','Matrix pathways in the ranked proteome','Human NP stimulus responses','SMAD3 signal by stimulus','Retained versus released caprine sGAG','Programme scores under two backgrounds']}
def partition(tree,x,y,w,h,boxes):
    if isinstance(tree,str):boxes[tree]=(x,y,w,h);return
    axis,parts=tree;d=w if axis=='x'else h;total=sum(t for t,_ in parts);i=0.
    for weight,child in parts:
        v=d*weight/total
        if axis=='x':partition(child,x+i,y,v,h,boxes)
        else:partition(child,x,y+i,w,v,boxes)
        i+=v
def add_main(specs,names):
    # Insert a registered analytical row between existing sections (never below the whole legacy page).
    breaks={1:137,2:153,3:138,4:182,5:121,6:127,7:132,8:132,9:124}
    for n,questions in MAIN.items():
        H,old=specs[n];keys=[chr(ord('a')+len(old)+i) for i in range(len(questions))]
        H2=248 if n not in (2,4,7) else 253;added=33 if n!=6 else 28
        factor=(H2-added)/H;cut=breaks[n];boxes={}
        for k,(x,y,w,h) in old.items():
            assert y+h<=cut+.001 or y>=cut-.001,(n,k,y,h,cut)
            boxes[k]=(x,y*factor+(added if y>=cut-.001 else 0),w,h*factor)
        proportions={1:[.52,.48],2:[.45,.55],3:[.53,.47],4:[.33,.30,.37],5:[.55,.45],6:[1.],7:[.46,.54],8:[.50,.50],9:[.31,.34,.35]}[n]
        x=0
        for k,q in zip(keys,proportions):boxes[k]=(x,cut*factor,180*q,added);x+=180*q
        if n==3:
            lower=boxes['m'][1]
            upper=lower*.625
            boxes.update(a=(0,0,68,upper),c=(68,0,112,upper),
                         b=(0,upper,47,lower-upper),d=(47,upper,48,lower-upper),
                         e=(95,upper,47,lower-upper),i=(142,upper,38,lower-upper))
        if n==4:
            _,y,_,h=boxes['a']
            boxes.update(a=(0,y,65,h),b=(65,y,70,h))
        names[n]=names[n]+questions;specs[n]=(H2,boxes)
def add_supp(specs,names):
    layouts={
    'S1':Y((49,X((94,'a'),(86,'b'))),(94,X((100,Y((64,'e'),(30,'g'))),(80,Y((44,X((44,'d'),(36,'i'))),(50,'c'))))),
           (89,X((59,Y((45,'f'),(44,'l'))),(121,Y((39,X((52,'h'),(69,'j'))),(50,X((72,'k'),(49,'m')))))))),
    'S2':Y((43,X((66,'a'),(63,'b'),(51,'j'))),(94,X((114,Y((64,'c'),(30,'e'))),(66,Y((50,'d'),(44,'f'))))),
           (96,X((55,Y((49,'g'),(47,'l'))),(125,Y((46,X((70,'h'),(55,'k'))),(50,X((74,'i'),(51,'m')))))))),
    'S3':Y((98,X((114,'a'),(66,Y((48,'b'),(50,'c'))))),
           (135,X((61,Y((47,'d'),(45,'e'),(43,'j'))),(119,Y((48,X((60,'f'),(59,'g'))),(44,X((58,'h'),(61,'i'))),(43,X((68,'k'),(51,'l')))))))),
    'S4':Y((112,X((128,'a'),(52,Y((53,'b'),(59,'c'))))),
           (126,X((65,Y((40,'d'),(43,'e'),(43,'k'))),(115,Y((35,X((54,'f'),(61,'l'))),(47,X((69,'g'),(46,'h'))),(44,X((60,'i'),(55,'j')))))))),
    'S5':Y((39,X((106,'a'),(74,'b'))),(80,X((110,'c'),(70,Y((40,'d'),(40,'e'))))),
           (110,X((58,Y((37,'f'),(39,'h'),(34,'l'))),(122,Y((39,'g'),(35,X((70,'i'),(52,'j'))),(36,'k')))))),
    'S6':Y((120,X((95,Y((83,'a'),(37,'e'))),(85,Y((43,'b'),(77,X((36,'c'),(49,'d'))))))),
           (112,X((55,Y((40,'f'),(34,'g'),(38,'h'))),(125,Y((52,X((80,'i'),(45,'j'))),(60,X((65,'k'),(60,'l')))))))),
    'S7':Y((41,X((92,'a'),(88,'b'))),(85,X((110,'e'),(70,Y((41,'c'),(44,'d'))))),
           (111,X((61,Y((63,'f'),(48,'g'))),(119,Y((36,X((59,'h'),(60,'j'))),(43,X((69,'i'),(50,'k'))),(32,'l'))))))}
    for n,questions in SUPP.items():
        H=235 if n not in ['S4','S6'] else 242
        boxes={};partition(layouts[n],0,0,180,H,boxes)
        names[n]=names[n]+questions;assert sorted(boxes)==[chr(97+i) for i in range(len(names[n]))],(n,boxes.keys(),len(names[n]))
        specs[n]=(H,boxes)

