# Modified By Daeun Noh, PhD and originally written by Robert W. Newberry, PhD
# Last Update: 2025.08.05 15:10
#
# Purpose: plot residual fitness scores from two different conditions of deep mutational scanning time course experiments
#
# Inputs:
#    1) A pickle dictionary generated from the previous step4. final_residuals_modified.py, containing residual fitness scores of each variant
#    2) A pickle dictionary relating amino acids to positions in a list,
#	    which is used to order the amino acids on the resulting heatmap
#	    **Must be named 'aminotonumber.pkl'
#    3) A pickle dictionary relating amino acids to positions in the protein,
#	    which is used to color the WT residues in the heatmap
#	    **Must be named 'wt_residues.pkl'
#
# Output: create a csv file including a residual heatmap describing the residual fitness scores for each mutation at each position
#
# Usage: Run make_heatmap (AA_number)
#
# Environment: Python 3.11

import pickle as pickle
import numpy as np
import matplotlib
import matplotlib.pyplot as plt
import pandas as pd


# Make a heatmap for the deep mutational scanning data
def make_heatmap(residue_number): # requires the number of residues from user and the WT median from calc_fitness

    fitness_scores=pickle.load(open('fitness_scores_residuals.pkl','rb')) # load the fitness score file
    aa_to_number=pickle.load(open('aminotonumber.pkl','rb')) # load the amino acid order
    wt_residues=pickle.load(open('wt_residues.pkl','rb')) # load the wild-type residues

    amino_acids=20
    fitness_array=np.zeros(shape=(amino_acids,residue_number)) # create an array the size of the protein
    fitness_array[:]=np.nan #initalize all the values to NaN

        
    for variant in fitness_scores: # for each variant
        if variant[1] != 'WT' and variant[1] != '*': # for variants other than WT
            fitness_array[aa_to_number[variant[1]]][variant[0]-1] = fitness_scores[variant][0]
    for position in wt_residues: # for the WT residues
            fitness_array[aa_to_number[wt_residues[position]]][position-1]=0 # set the normalized fitness to 
            
    df=pd.DataFrame(fitness_array)
     
    df.to_csv("residuals.csv", na_rep='nan')   
    cmap=matplotlib.cm.RdBu # start with a red-white-blue colormap
    color_endpoint=max(2*abs(np.nanmin(fitness_array)),np.nanmax(fitness_array)) # 2* is added to have the same scale bar with the absolute heatmapfind the max value to scale the colorbar
    cmap.set_bad(color='lightgrey') # use white for missing values
    masked_array=np.ma.masked_invalid(fitness_array) # mask the missing values
    plt.imshow(masked_array,cmap=cmap, interpolation='nearest') # draw the heatmap
    plt.clim(-color_endpoint,color_endpoint) # set the colorbar range to reflect the most extreme value in the data
    plt.colorbar() # include the colorbar
    plt.savefig('heatmap_residuals.pdf',dpi=600)
    plt.show() # and show
          
make_heatmap(140)

