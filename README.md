# Estimating the mutation prevalence in the ageing human proteome

(2026)

Contact: Sebastian Pechmann\
Email: sebastian@pechmannlab.net\
Web: www.pechmannlab.net 



## Reproduction of all analyses, results, and figures

Please use the computer code provided after reading the paper and the documentation file. 


## Computing the mutation risk

A computer programme with sample input data is provided in the folder MR that can be run 
as standalone or integrated into own pipelines. Please note the different intput file formats
required for the different run modi.  \
\



usage: MR.py [-h] [-m {geno,pheno}] [-r R] -i [INPUT [INPUT ...]] [-o OUTPUT]\

Computes the mutation risk (MR) from preformatted input data\

optional arguments:
|   |   |
|---|---|
| -h, --help                             | show this help message and exit  |
| -m {geno,pheno}, --modus {geno,pheno}  | genotypic or phenotypic MR |
| -r R                                   | custom phenotypic mutation rate matrix  |
| -i [INPUT [INPUT ...]], --input [INPUT [INPUT ...]]  | input file  |
| -o OUTPUT, --output OUTPUT             | output file  |


Example 1: genotypic MR from single input\
`python MR.py -m geno -i B4GALT7_alpha_geno.txt -o result.txt`                        

Example 2: genotypic MR score as average from two different VEPs:\
`python MR.py -m geno -i B4GAlT7_alpha_geno.txt B4GALT7_ems1b_geno.txt -o result.txt`

Example 3: phenotypic MR from single input\
`python MR.py -m pheno -i B4GALT7_alpha.phenot.txt -o result.txt`

Example 4: phenotypic MR score as average from two different VEPs:\
`python MR.py -m pheno -i B4GALT7_alpha_pheno.txt B4GALT7_ems1b_pheno.txt -o result.txt`
