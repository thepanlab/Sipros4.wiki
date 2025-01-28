This tutorial shows how to perform stable isotope labeling (SIP) proteomics search using Sipros on 13C-labeled E. coli DDA mass spectrometry data. This workflow works on WSL Ubuntu 20.04 in Windows 11 and CentOS 7.

### install sipros conda environment for linux (recommand)

[sipros on bioconda](https://anaconda.org/bioconda/sipros)

You can replace the command and cfg files like the following code in the next steps within the sipros conda environment.

```bash
conda create -n sipros bioconda::sipros
conda activate sipros
# get help
copyConfigTemplate -h
configGenerator -h
Raxport -h
SiprosEnsembleOMP -h
EnsembleScripts_sipros_prepare_protein_database -h
EnsembleScripts_sipros_psm_tabulating -h
EnsembleScripts_sipros_ensemble_filtering -h
EnsembleScripts_sipros_peptides_assembling -h
V4Scripts_refineProteinFDR -help
V4Scripts_getSpectraCountInEachFT -help
V4Scripts_makeDBforLabelSearch -help
SiprosV4OMP -h
V4Scripts_sipros_peptides_filtering -h
V4Scripts_sipros_peptides_assembling -h
V4Scripts_ClusterSip -h
V4Scripts_getLabelPCTinEachFT -help
```

### Install environment (if you don't want to install sipros conda environment)

```
conda create -n py2 scikit-learn python=2.7
conda create -n mono -c conda-forge mono
conda create -n r -c conda-forge -c bioconda r-base r-stringr r-tidyr bioconductor-biostrings
```

### Make folder for the workflow

fasta is for protein sequence fasta file. raw is for raw files. ft is for converted MS1 and MS2 scan. regular is for regular search result. sip is for SIP search result. configs is for .cfg files. sipros is for Sipros program.

```
mkdir fasta raw ft regular sip configs sipros
```
### Download raw file

```
# Download raw file with 1% 13C
wget ftp://ftp.pride.ebi.ac.uk/pride/data/archive/2024/06/PXD041414/Pan_062822_X1iso5.raw -P raw
# Download raw file with 50% 13C  
wget ftp://ftp.pride.ebi.ac.uk/pride/data/archive/2024/06/PXD041414/Pan_052322_X13.raw -P raw
```

### Download Sipros program (if you don't want to install sipros conda environment)

```
wget https://github.com/xyz1396/SiprosToolKits/releases/download/4.0/siprosRelease.zip
unzip siprosRelease.zip -d sipros
chmod +x sipros/bin/*
```

"FASTA_Database = " in .cfg file in sipros/configTemplates/ may need to be changed to your fasta file path but there is no need for revising it in this tutorial

### Convert Raw files

```
conda activate mono
# -j is the threads that you want to limit
mono sipros/bin/Raxport.exe -i raw -o ft -j 8
# The .FT1 file is MS1 scan. The .FT2 file is MS2 scan
```

### Make fasta database with reverse decoy

```
# download E. coli protein fasta sequence
wget https://ftp.uniprot.org/pub/databases/uniprot/knowledgebase/reference_proteomes/Bacteria/UP000000625/UP000000625_83333.fasta.gz -P fasta
gunzip fasta/*.fasta.gz

conda activate py2
# make reverse
python sipros/EnsembleScripts/sipros_prepare_protein_database.py \
    -i fasta/UP000000625_83333.fasta \
    -o fasta/Decoy.fasta \
    -c sipros/configTemplates/SiprosEnsembleConfig.cfg
```

### Unlabeled search

```
# OMP_NUM_THREADS is the threads that you want to limit
export OMP_NUM_THREADS=10
# search the scans in FT2 file against the fasta database, this command will take a long time
sipros/bin/SiprosEnsembleOMP -f ft/Pan_062822_X1iso5.FT2 -c sipros/configTemplates/SiprosEnsembleConfig.cfg -o regular

conda activate py2
# convert .Spe2Pep.txt file to .tab file
python sipros/EnsembleScripts/sipros_psm_tabulating.py \
    -i regular -c sipros/configTemplates/SiprosEnsembleConfig.cfg \
    -o regular
# output file is the .tab file
    
# filter PSMs, output qualified PSMs to *.psm.txt file
python sipros/EnsembleScripts/sipros_ensemble_filtering.py \
       -i regular \
       -c sipros/configTemplates/SiprosEnsembleConfig.cfg \
       -o regular
       
# assembly protein groups from peptide, output proteins to *.pro.txt file
python sipros/EnsembleScripts/sipros_peptides_assembling.py \
    -c sipros/configTemplates/SiprosEnsembleConfig.cfg \
    -w regular

conda activate r
# control FDR, output qualified protein groups to *.proRefineFDR.txt file
Rscript sipros/V4Scripts/refineProteinFDR.R -pro regular/*.pro.txt -psm regular/*.psm.txt -fdr 0.005 -o regular/coli

# get spectra count of each protein groups, output spectra count to .SPcount.txt
Rscript sipros/V4Scripts/getSpectraCountInEachFT.R -pro regular/*.proRefineFDR.txt -psm regular/*.psm.txt -o regular/coli
```

### Labeled search

```
# generate configs
sipros/bin/configGenerator -i sipros/configTemplates/SiprosV4Config.cfg -o configs -e C

conda activate r

# make db of identified proteins by SiprosEnsemble
# if protein database is small, this step can be ignored
# orginal protein database, for example, UP000000625_83333.fasta is also OK. You can change this in .cfg file
Rscript sipros/V4Scripts/makeDBforLabelSearch.R \
    -pro regular/Pan_062822_X1iso5.SE.pro.txt \
    -faa fasta/UP000000625_83333.fasta \
    -o fasta/db.faa

# search the scans against the fasta database, this command will take a long time
# OMP_NUM_THREADS is the threads that you want to limit
export OMP_NUM_THREADS=10
configs=(configs/*.cfg)
# OMP_NUM_THREADS is the process number that you want to limit
echo "${configs[@]}" | xargs -n 1 -P 8 \
        bash -c 'sipros/bin/SiprosV4OMP -f ft/Pan_052322_X13.FT2 -c $0 -o sip'

conda activate py2

# filter PSMs
python sipros/V4Scripts/sipros_peptides_filtering.py \
    -c sipros/configTemplates/SiprosV4Config.cfg \
    -w sip

# filter proteins
python sipros/V4Scripts/sipros_peptides_assembling.py \
    -c sipros/configTemplates/SiprosV4Config.cfg \
    -w sip

# cluster SIP abundance of protein
python sipros/V4Scripts/ClusterSip.py \
    -c sipros/configTemplates/SiprosV4Config.cfg \
    -w sip

conda activate r

# refine protein FDR
Rscript sipros/V4Scripts/refineProteinFDR.R \
    -pro sip/*.pro.txt \
    -psm sip/*.psm.txt \
    -fdr 0.01 \
    -o sip/coli

# get SIP abundance of each protein in each FT2 file or raw file. -thr set the threshold of isotopic atom%
Rscript sipros/V4Scripts/getLabelPCTinEachFT.R \
    -pro sip/coli.proRefineFDR.txt \
    -psm sip/*.psm.txt \
    -thr 5 \
    -o sip/coli
```

The isotopic abundance of PSMs and peptides is in the "SearchName" column in *.psm.txt. The percentage in "SearchName" is multiplied by 1000

The isotopic abundance of Proteins is in the "AverageEnrichmentLevel" column in "\*.pro.cluster.txt" and in "\*.LabelPCTcount.txt". The percentage in the "AverageEnrichmentLevel" column is multiplied by 1000. The "\*_PCTcount" column is isotopic abundance (%) of PSMs (splitted by ",") identified for each protein in each raw file. The "\*_medianPCTcount" column is the isotopic median abundance (%) of each protein. "\*_labeledCount" is SIP-labeled PSMs count of each protein in each raw file.