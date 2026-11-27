"""Physical panel geometry. Units are mm at journal double-column width."""
SPECS={}
def place(n,rows):
    boxes={}
    for x,y,w,h,parts in rows:
        offset=x
        for k,fraction in parts:
            assert k not in boxes
            boxes[k]=(offset,y,w*fraction,h);offset+=w*fraction
        assert abs(offset-x-w)<1e-5
    hd=max(y+h for x,y,w,h in boxes.values())
    SPECS[n]=(hd,boxes)
def row(y,h,*items):
    names,weights=zip(*items);s=sum(weights);return (0,y,180,h,list(zip(names,[w/s for w in weights])))
def chunk(x,y,w,h,*items):
    names,weights=zip(*items);s=sum(weights);return (x,y,w,h,list(zip(names,[q/s for q in weights])))
place(1,[chunk(0,0,121,72,('a',1)),chunk(121,0,59,34,('b',1)),chunk(121,34,59,38,('c',1)),
         chunk(0,72,61,76,('d',1)),chunk(61,72,119,40,('e',.45),('f',.55)),chunk(61,112,119,36,('g',.65),('h',.35)),
         row(148,33,('i',.65),('j',.35)),row(181,36,('k',.66),('l',.34))])
place(2,[chunk(0,0,92,66,('a',1)),chunk(0,66,92,23,('b',1)),chunk(92,0,88,89,('c',1)),
         chunk(0,89,60,68,('d',1)),chunk(60,89,120,34,('e',.40),('f',.60)),chunk(60,123,120,34,('g',.64),('h',.36)),
         row(157,40,('i',.42),('j',.58)),row(197,34,('k',.65),('l',.35))])
place(3,[row(0,43,('a',1)),chunk(0,43,68,44,('b',1)),chunk(68,43,112,78,('c',1)),chunk(0,87,68,34,('d',1)),
         row(121,37,('e',.34),('f',.31),('g',.35)),row(158,34,('h',.58),('i',.42)),row(192,36,('j',.44),('k',.28),('l',.28))])
place(4,[row(0,62,('a',.33),('b',.43),('c',.24)),row(62,65,('d',1)),
         row(127,36,('e',.56),('f',.44)),row(163,36,('g',.33),('h',.34),('i',.33)),row(199,38,('j',.67),('k',.33))])
place(5,[row(0,60,('a',.31),('b',.69)),row(60,44,('c',.59),('d',.41)),row(104,36,('e',.59),('f',.19),('g',.22)),
         row(140,44,('h',.51),('i',.23),('j',.26)),row(184,34,('k',.38),('l',.62))])
place(6,[row(0,39,('a',1)),row(39,49,('b',.33),('c',.33),('d',.34)),row(88,38,('e',.39),('f',.36),('g',.25)),
         row(126,41,('h',.32),('i',.35),('j',.33)),row(167,47,('k',.39),('l',.26),('m',.35))])
place(7,[row(0,38,('a',.5),('b',.5)),row(38,67,('c',1)),row(105,39,('d',.39),('e',.305),('f',.305)),
         row(144,38,('g',.38),('h',.62)),row(182,45,('i',.31),('j',.22),('k',.22),('l',.25))])
place(8,[chunk(0,0,64,111,('a',1)),chunk(64,0,116,60,('b',.53),('c',.47)),chunk(64,60,116,51,('d',1)),
         row(111,40,('e',.45),('f',.22),('g',.33)),row(151,42,('h',.39),('i',.34),('j',.27)),row(193,36,('k',.45),('l',.55))])
place(9,[chunk(0,0,115,87,('a',1)),chunk(115,0,65,48,('b',1)),chunk(115,48,65,39,('c',1)),row(87,40,('d',.28),('e',.38),('f',.34)),
         row(127,46,('g',.49),('h',.25),('i',.26)),row(173,45,('j',.55),('k',.45))])
NAMES={
1:['Age-standardized prevalence','Global YLDs','Cases and rate','Burden across regions','DALY rate by SDI','Age-specific prevalence','Prevalent cases by age','Sex disparity','Concentration of cases','DALYs per case','Female-to-male prevalence by age and SDI','Global prevalent cases'],
2:['Change in age-standardized prevalence','Global YLD change','Counts versus rates','Regional gains in cases','National rank shifts','Age contributions to growth','Age-specific change','DALYs across SDI','Sex-specific changes','Drivers of global growth','Disability-rate change by age and SDI','Female share of cases'],
3:['Genome-wide disc-disorder association','FinnGen and MVP','CHST3 disease and synovial signals','Joint-tissue cis effects','Disease–expression colocalization','Allelic RNA in human NP','miR-513a-5p reporter','Resolution of 48 credible sets','Variant consequence','Matrix gene associations','Two clinical phenotypes','NP-accessible posterior mass'],
4:['Disc cell populations','Lineage-marker expression','Joint CHST3 and ACAN detection','CHST3 and matrix expression by donor','CHST3–ACAN across four cohorts','Donor rank relationship','Paired NP and AF RNA','GAG program contrasts','Sulfate supply and assembly','Matrix synthesis and turnover','Joint detection by donor'],
5:['Sampling the central disc','Spatial expression of matrix proteins','Radial abundance relative to outer AF','CHST3 and MRI signal','Aggrecan domains and peptide coverage','Isolated NP cells','Intact tissue','Central CHST3 after reference adjustment','Protein gradients','Matrix proteins and MRI','Clinical tissue proteome','Aggrecan domain coverage'],
6:['Chondroitin assembly and sulfate position','Mono-6S per dry mass','Mono-4S per dry mass','L2/3 central-to-annular ratios','Independent human series','Total disaccharide pool','Amount and molar share','Unsulfated chondroitin','Annular 4S asymmetry','Urinary 6S:4S','Fibroblast composition','Total pool and 6S:4S','FAM20C perturbations'],
7:['Fibroblast enzyme activity','Fibroblast products','GAGOme disaccharides across engineered genotypes','Sulfation responses to perturbation','B3GALT6 kinetics','B3GAT3 kinetics','p.Arg304Gln fibroblasts','CS/DS and HS allocation','B3GALT6 complementation','GlcAT-I bypass','Apparent Km','Positional enzymes'],
8:['Matrix proteins under load','Hydrostatic exposure','Protein associations','GAG and CS/DS enrichment','Precursor supply','Golgi transport','ER processing','Structural matrix','ECM pathways','Peptide contrasts','Human NP substrate response','Proteoglycan cores'],
9:['GAG partners and their disc gradients','Shared ligand partners','Hyaluronan partners','Experimental binding records','Glycan turnover enzymes','Within-compartment covariation','Substrate-specific hydrolysis','SPAM1 at pH 5.5','Hydrolases and MRI','Proteoglycans and link protein','HYAL1 relative to type I collagen']}


from focus_layout import install
install(SPECS,range(1,10))

from expansion_layout import add_main
add_main(SPECS,NAMES)

from panel_sequence import layout as configure_story
configure_story(SPECS,NAMES)

for ident,items in {1:{'l':'Published global prevalent cases'},2:{'c':'Age-specific components of global case growth','n':'Age coverage in human NP cohorts'},3:{'m':'MVP ancestry-specific disc-disorder effects','n':'Three-marker reference haplotypes'},4:{'m':'Donor age and CHST3 within severity grades'},9:{'m':'Conditional sulfate turnover trajectories','n':'Modelled charge and water responses'}}.items():
    for key,question in items.items():NAMES[ident][ord(key)-97]=question

NAMES[9][ord('l')-97]='Tissue-constrained turnover input bounds'

for ident,changes in {3:{'h':'Genome-wide gene scores in the GAG family','j':'Tissue-specific shared genetic signals','l':'Phenome-wide index associations'},4:{'d':'Genetic enrichment across disc cell states','h':'Published cell-label sensitivity'},9:{'b':'Genetic candidates and biosynthetic RNA contrasts'}}.items():
    for k,v in changes.items():NAMES[ident][ord(k)-97]=v
