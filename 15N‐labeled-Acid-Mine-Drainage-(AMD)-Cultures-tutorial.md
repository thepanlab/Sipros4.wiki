This tutorial shows how to perform stable isotope labeling (SIP) proteomics search using Sipros on 15N-labeled Acid Mine Drainage (AMD) Cultures mass spectrometry data. This workflow works on WSL Ubuntu 20.04 in Windows 11 and CentOS 7.

### Install environment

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

#### for reviewer

login link: https://www.ebi.ac.uk/pride/
>  **Username:** reviewer_pxd041958@ebi.ac.uk
>
>  **Password:** VVmWPYSV

#### following link has not been public yet

```
# Download raw file with 1% 13C
wget ftp://ftp.pride.ebi.ac.uk/pride/data/archive/2023/04/AMD_DynamicSIP_SampleD_TimePoint0_BRmixed_WC_Velos_OrbiMS2_Run2_020210_08.raw -P raw
# Download raw file with 50% 13C  
wget ftp://ftp.pride.ebi.ac.uk/pride/data/archive/2023/04/PXD041414/AMD_StandardEnrichment_SampleBeta_50Percent15N_Velos_OrbiMS2_Run2_020110_04.raw -P raw
```

### Download Sipros program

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
# download AMD protein fasta sequence
# this link has not been public now, you can download it from reviwer link
wget ftp://ftp.pride.ebi.ac.uk/pride/data/archive/2023/04/PXD041414/db.faa -P fasta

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
sipros/bin/SiprosEnsembleOMP -f ft/AMD_DynamicSIP_SampleD_TimePoint0_BRmixed_WC_Velos_OrbiMS2_Run2_020210_08.FT2 -c sipros/configTemplates/SiprosEnsembleConfig.cfg -o regular

conda activate py2
# convert .Spe2Pep.txt file to .tab file
python sipros/EnsembleScripts/sipros_psm_tabulating.py \
    -i regular -c sipros/configTemplates/SiprosEnsembleConfig.cfg \
    -o regular
# output file is . Spe2Pep.txt
    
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
Rscript sipros/V4Scripts/refineProteinFDR.R -pro regular/*.pro.txt -psm regular/*.psm.txt -fdr 0.005 -o regular/AMD

# get spectra count of each protein groups, output spectra count to .SPcount.txt
Rscript sipros/V4Scripts/getSpectraCountInEachFT.R -pro regular/*.proRefineFDR.txt -psm regular/*.psm.txt -o regular/AMD
```

### Labeled search

```
# generate configs
# change "Search_Name = C13" in sipros/configTemplates/SiprosV4Config.cfg to "Search_Name = N15"
sipros/bin/configGenerator -i sipros/configTemplates/SiprosV4Config.cfg -o configs -e N

conda activate r

# make db of identified proteins by SiprosEnsemble
# if protein database is small, this step can be ignored
# orginal protein database, for example, db.fasta is also OK. You can change this in .cfg file
Rscript sipros/V4Scripts/makeDBforLabelSearch.R \
    -pro regular/*.pro.txt \
    -faa fasta/db.fasta \
    -o fasta/db.faa

# search the scans against the fasta database, this command will take a long time
# OMP_NUM_THREADS is the threads that you want to limit
export OMP_NUM_THREADS=10
configs=(configs/*.cfg)
# OMP_NUM_THREADS is the process number that you want to limit
echo "${configs[@]}" | xargs -n 1 -P 8 \
        bash -c 'sipros/bin/SiprosV4OMP -f ft/AMD_StandardEnrichment_SampleBeta_50Percent15N_Velos_OrbiMS2_Run2_020110_04.FT2 -c $0 -o sip'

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
    -o sip/AMD

# get SIP abundance of each protein in each FT2 file or raw file. -thr set the treshold of isotopic atom%
Rscript sipros/V4Scripts/getLabelPCTinEachFT.R \
    -pro sip/AMD.proRefineFDR.txt \
    -psm sip/*.psm.txt \
    -thr 5 \
    -o sip/AMD
```

The isotopic abundance of PSMs and peptides is in the "SearchName" column in *.psm.txt. The percentage in "SearchName" is multiplied by 1000

The isotopic abundance of Proteins is in the "AverageEnrichmentLevel" column in *.pro.cluster.txt and in *.LabelPCTcount.txt. The percentage in "AverageEnrichmentLevel" is multiplied by 1000