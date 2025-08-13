# By Daeun Noh, Ph.D
# Last update: 2025.08.05 10:57
#
# Purpose: extract sequence lines only from raw NGS fastq files.
#
#Input: raw fastq files
#Output: fastq files with only sequence lines, which will be used for input files to run step2.fitness score.py.
#
#Environment: Python 3.11


library = open("filename.fastq", "r")
lines = library.readlines()

#print(len(lines))
#print(lines[0])
#print(lines[numLines-1])

numLines1 = len(lines)

print(numLines1)

library.close()

#for x in range(1,numLines1-1,4):
 #  print(lines[x])
    
library_sequence = open("filename.fastq", "w")

for x in range(1,numLines1-1,4):
    library_sequence.write(lines[x])

library_sequence.close()

library_sequence = open("filename.fastq", "r")
lines = library_sequence.readlines()

#print(len(lines))
#print(lines[0])
#print(lines[numLines-1])

numLines2 = len(lines)

print(numLines2)

print(numLines1/numLines2)

library_sequence.close()