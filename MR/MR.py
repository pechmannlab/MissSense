import os, sys
import numpy as np
import pandas as pd
import argparse

# S Pechmann (2026)


#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
def geno_riskscore(df):
    """
    Compute genotypic mutation risk score
    Input: 
    - preformatted data frame with variant predictions
    	required columns:
    		- Pos: sequence position
    		- WT: wild type nucleic acid in coding sequence
    		- MUT: mutated nucleic acid in coding sequence
    		- codon_wt: wild type codon at position
    		- codon_mut: mutated codon at position
    		- prediciton: variant effect prediction stratified into ['damaging', 'benign', '.']
    Output: 
    - mutation risk score
    - average mutation risk score (i.e. normalized by sequence length)
    - neutral mutation rate as quality control, should be similar to 0.46 (*10e-9)
    - coverage of the fraction of mutations that have variant effect predictions

    Comment: 
    - the mutation rate matrix can be replace to test other hypothesis
    - the result omits the factor *10e-9, i.e. a MR=0.2 means p=0.2*10e-9 to acquire a damaging mutation
    """

    # mutation rates from Lynch PNAS
    # normalized to 0.46 * 10e-9 mutations per site per generation
    mutrate = pd.DataFrame(data=np.array([[0., 0.07054, 0.19986, 0.06059],
                       [0.09948, 0., 0.11304, 0.36897],
                       [0.36897, 0.11304, 0., 0.09948],
                       [0.06059, 0.19986, 0.07054, 0.]
                        ]), columns=['A', 'C', 'G', 'T'], index=['A', 'C', 'G', 'T'])

    A = 0.
    P = 0.
    tot = 0.
    cov = 0.
    N = 0.

    list_positions = sorted(list(set(df['Pos'])))
    for i in list_positions:
        current_df = df[df['Pos']==i]
        current_df = current_df[current_df['WT']!=current_df['MUT']]		# only mutations
        current_wt = list(set(current_df['WT']))[0]
        current_mut = np.array(list(current_df['MUT']))
        current_pred = np.array(list(current_df['prediction']))

        N += np.sum( np.array(mutrate.loc[current_wt]) )

        tot += 3
        cov += np.sum(current_pred != '.')

        sel_mut = current_pred != '.'
        if np.sum(sel_mut) > 0:
            sel_patho = current_pred == 'damaging'

            current_rate_mut = np.sum( mutrate.loc[current_wt][current_mut[sel_mut]] )
            current_rate_patho = np.sum( mutrate.loc[current_wt][current_mut[sel_patho]] )

            A += current_rate_mut
            P += current_rate_patho

    if cov > 0:
        neutral = np.around( (A / cov ) * tot /len(list_positions), 3)
        full = np.around( (P / cov) * tot , 3)
        average = np.around( (P / cov) * tot/len(list_positions) , 3)
        coverage = np.around(cov/tot*100, 3)

    else:
        neutral = np.nan
        full = np.nan 
        average = np.nan 
        coverage = 0

    return full, average, neutral, coverage



#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
def pheno_riskscore(df, mutmat):
    """
    Phenotypic mutation risk with 'AlphaMissense' and 'ESM1b'
    Required inputs: 
    - df: dataframe with columns ['codon_pos', 'codon_wt', 'aa_wt', 'aa_mut', 'prediction']
    		codon_pos: codon position in reference sequence
    		codon_wt: wild type codon in reference sequence
    		aa_wt: wild type amino acid in reference sequence
    		aa_mut: amino acid misincorporation by phenotypic mutation
    		prediciton: 'damaging', 'benign', 'missing'

    - mutmat: mutation matrix with estimated rates of phenotypic mutations from codon to aa
			[the provided matrix uses parameters estimated from both human and yeast]

    Outputs: 
    - mutation risk: expected number of damaging mutations per copy translated
    - qc: overall rate of aa changes due to phenotypic mutations, which should be ca. 1 in 400

    Important: this function requires complete input, i.e. variant effect predictions for all 
    			possible phenotypic mutations without provision for missing values. Incomplete 
    			data risks leading to misleading results. 
    """

    exp_all = 0.
    exp_del = 0.
    for i in range(len(df)):
        current_pos = df.iloc[i]['codon_pos'] 
        current_codon = df.iloc[i]['codon_wt']
        current_aawt = df.iloc[i]['aa_wt']
        current_aamut = df.iloc[i]['aa_mut']
        current_pred = df.iloc[i]['prediction']

        if current_aawt != current_aamut:					# only mutations
            exp_all += mutmat.loc[current_codon][current_aamut]

            if current_pred == "damaging":
                exp_del += mutmat.loc[current_codon][current_aamut]

    L = np.max(df['codon_pos']) 		# len(set(list(df['codon_pos']))) 	# seq length

    result_MR = np.around(exp_del,3) 
    result_avrgMR = np.around(exp_del/L, 5)
    result_qc = np.around(exp_all / L * 400, 3)			# 1 in 400 codons

    result = [result_MR, result_avrgMR, result_qc]

    return result


# code snippets for integration into own pipeline: 

#data = pd.read_csv(B4GALT7_alpha_geno.txt, header=0, index_col=None, sep='\t')
#MR, avrgMR, qc, coverage = geno_riskscore(data)

#mm = pd.read_csv("phenorates_human_yeast.txt", header=0, index_col=0, sep='\t')
#data = pd.read_csv(B4GALT7_alpha_pheno.txt, header=0, index_col=None, sep='\t')
#result = pheno_riskscore(data, mm)
    


if __name__ == '__main__':

    parser = argparse.ArgumentParser(description="Computes the mutation risk (MR) from preformatted input data")
    parser.add_argument("-m", "--modus", type=str, choices=['geno', 'pheno'], help="genotypic or phenotypic MR")
    parser.add_argument("-r", nargs=1, help="custom phenotypic mutation rate matrix")
    parser.add_argument("-i", "--input", type=str, nargs="*", help="input file", required=True)
    parser.add_argument("-o", "--output", type=str, nargs=1, help="output file", default='stdout')

    args = parser.parse_args()
    list_input = (vars(args)['input'])

    if args.modus == "geno":

        if len(list_input) == 1:
            print('single')
            data = pd.read_csv(list_input[0], header=0, index_col=None, sep='\t')
            MR, avrgMR, qc, coverage = geno_riskscore(data)

            print("Mutation risk: ", MR)
            print("Average mutation risk: ", avrgMR)
            print("Reference mutation rate:", qc)
            print("Coverage of predictions:", coverage)

            if args.output:
                Fout = vars(args)['output'][0]
                output = pd.DataFrame({'MR_geno': MR, 
                	 					'avrgMR_geno': avrgMR,
                						'qc': qc, 
                						'coverage': coverage}, 
                						index=[list_input[0]])
                output.to_csv(Fout, header=True, index=True, sep='\t')

        elif len(list_input) == 2:

            data1 = pd.read_csv(list_input[0], header=0, index_col=None, sep='\t')
            MR1, avrgMR1, qc1, coverage1 = geno_riskscore(data1)
            data2 = pd.read_csv(list_input[1], header=0, index_col=None, sep='\t')
            MR2, avrgMR2, qc2, coverage2 = geno_riskscore(data2)
            
            scoreMR = np.around( (MR1 + MR2)/2., 3 )
            scoreAMR = np.around( (avrgMR1 + avrgMR2)/2., 5 )
            scoreQC = np.around( (qc1 + qc2)/2., 3 )
            scoreCOV = np.around( (coverage1 + coverage2)/2., 3)


            print("Consensus mutation risk: ", scoreMR)
            print("Consensus average mutation risk: ", scoreAMR)
            print("Consensus reference mutation rate:", scoreQC)
            print("Consensus coverage of predictions:", scoreCOV)

            if args.output:
                Fout = vars(args)['output'][0]
                output = pd.DataFrame({'MR_pheno': list([MR1, MR2, scoreMR]), 
                						'avrgMR_pheno': list([avrgMR1, avrgMR2, scoreAMR]),
                						'qc': list([qc1, qc2, scoreQC]),
                						'coverage': list([coverage1, coverage2, scoreCOV])}, 
                						index=[list_input[0], list_input[1], 'score'])
                output.to_csv(Fout, header=True, index=True, sep='\t')
         
        else:
            print('incorrect number of input files')


    elif args.modus == "pheno":

        mm = pd.read_csv("phenorates_human_yeast.txt", header=0, index_col=0, sep='\t')
        if vars(args)['r'] != None:
            fn = vars(args)['r'][0]
            mm = pd.read_csv(fn, header=0, index_col=0, sep='\t')

        if len(list_input) == 1:            
            data = pd.read_csv(list_input[0], header=0, index_col=None, sep='\t')
            result = pheno_riskscore(data, mm)
            print("Mutation risk: ", result[0])
            print("Average mutation risk: ", result[1])
            print("Pheno rate per 400:", result[2])

            if args.output:
                Fout = vars(args)['output'][0]
                output = pd.DataFrame({'MR_pheno': result[0], 
                	 					'avrgMR_pheno': result[1],
                						'qc': result[2]}, 
                						index=[list_input[0]])
                output.to_csv(Fout, header=True, index=True, sep='\t')

        elif len(list_input) == 2:
            data1 = pd.read_csv(list_input[0], header=0, index_col=None, sep='\t')
            data2 = pd.read_csv(list_input[1], header=0, index_col=None, sep='\t')

            result1 = pheno_riskscore(data1, mm)
            result2 = pheno_riskscore(data2, mm)

            scoreMR = np.around( (result1[0] + result2[0])/2., 3 )
            scoreAMR = np.around( (result1[1] + result2[1])/2., 5 )
            scorePR = np.around( (result1[2] + result2[2])/2., 3 )

            print("Consensus mutation risk: ",scoreMR)
            print("Consensus average mutation risk:", scoreAMR)
            print("Pheno rate per 400:", scorePR)

            if args.output:
                Fout = vars(args)['output'][0]
                output = pd.DataFrame({'MR_pheno': list([result1[0], result2[0], scoreMR]), 
                						'avrgMR_pheno': list([result1[1], result2[1], scoreAMR]),
                						'qc': list([result1[2], result2[2], scorePR])}, 
                						index=[list_input[0], list_input[1], 'score'])
                output.to_csv(Fout, header=True, index=True, sep='\t')

        else:
            print('incorrect number of input files')
