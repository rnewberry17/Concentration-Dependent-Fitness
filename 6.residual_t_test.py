# By Daeun Noh, Ph.D
# Last update: 2025.08.05 17:36
#
# Purpose: run one sample t-test using residual fitness scores to calculate p-values for volcano plots.
#
#Input: residual fitness scores (pkl file)
#Outputs: 1) volcano_p.value.csv file with positions, substitutions, average residual fitness scores, standard deviations, sums of number of barcodes, and p-values as t-test outcome
#2)volcano_residuals_plot.csv file with positions, substitutions, average residual fitness scores, -log10 (p-value)
#
#Environment: Python 3.11



import pickle as pickle
import math
import statistics
from scipy import stats # for ttest
import numpy as np

import matplotlib.pyplot as plt

# read fitness score data
file_name = "fitness_scores_0.01con_residuals.pkl"
my_pickle = pickle.load(open(file_name,'rb'))


# 20 aminos
amino_list = ["W","Y","F","L","I","V","M","C","A","G","P","S","T","N","Q","H","R","K","D","E"]


# Need to find positions for 7 repeats
pos_list = [10,21,32,43,58,69,80]


pval_analysis_list = []

for pos_add in range(0,11):
    
    new_pos_list = []
    for pos in pos_list:
        new_pos_list.append(pos + pos_add)
        
    print(new_pos_list)
    
    cal_avg_list = []
    cal_std_list = []
    cal_bar_sum_list = []
    cal_ttest_pval_list = []

    for amino in amino_list:
        fitness = []
        std_dv = []
        barcode_numbers = []
        
        # key = (residue,amino)
        for key in my_pickle:
            for this in new_pos_list:
                if key[0] == this and key[1] == amino:
                    #print(key)
                    #print(my_pickle[key])
                    fitness.append(my_pickle[key][0])
                    std_dv.append(my_pickle[key][1])
                    barcode_numbers.append(my_pickle[key][2])
        
        
        cal_avg = statistics.mean(fitness)
        
        # Total error =  sqrt(a^2 + b^2 + ...)
        total = 0
        num = len(std_dv)
        for value in std_dv:
            total = total + value**2
        
        cal_std = math.sqrt(total)
        
        cal_bar_sum = sum(barcode_numbers)
        
        
        # ttest usage
        # ttest_ind_from_stats(mean1, std1, nobs1, mean2, std2, nobs2, equal_var=True, alternative='two-sided')
        try:
            ttest_result = stats.ttest_1samp(cal_avg_list, popmean=0)
            pval = ttest_result[1]    
        except ZeroDivisionError:
           pval = np.nan

     
        
        cal_avg_list.append(cal_avg)
        cal_std_list.append(cal_std)
        cal_bar_sum_list.append(cal_bar_sum)
        
        cal_ttest_pval_list.append(pval)

        
    for i in range(0,len(amino_list)):
        #print("pos = ", pos_add+1, ", amino:", amino_list[i], ", average =", cal_avg_list[i], 
        #      ", error =", cal_std_list[i], ", bar_sum =", cal_bar_sum_list[i], ", p-val =", cal_ttest_pval_list[i])
        pval_analysis_list.append([pos_add+1,amino_list[i],cal_avg_list[i],cal_std_list[i],cal_bar_sum_list[i],cal_ttest_pval_list[i]])
    


print(pval_analysis_list)

with open('condition0.01%__residuals_volcano_pvalue.csv','w') as fout: # and as text
    for entry in pval_analysis_list:
        fout.write(str(entry[0]) + ',' + str(entry[1]) + ',' + str(entry[2]) 
                   + ',' + str(entry[3]) + ',' + str(entry[4]) + ',' + str(entry[5])+'\n')
        
        
        
# Plotting

xvalues = []
yvalues = []

for entry in pval_analysis_list:
    xvalues.append(entry[2])
    yvalues.append(-math.log10(entry[5]))

plt.plot(xvalues, yvalues, 'ko', mfc='none')
plt.axis([-0.2, 0.2, -1, 7.5]) # [xmin, xmax, ymin, ymax]
plt.show()



with open('condition0.01%_volcano_residuals_plot.csv','w') as fout: # and as text
    for entry in pval_analysis_list:
        val_x = entry[2]
        val_y = -math.log10(entry[5])
        val_pos = entry[0]
        val_amino = entry[1]
        fout.write(str(val_pos) + ',' + str(val_amino) + ',' + str(val_x) + ',' + str(val_y) +'\n')