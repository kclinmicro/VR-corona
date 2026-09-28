# import necessary modules

import pandas as pd
from Bio import SeqIO
import os
import numpy as np

# name of the sequence to read
name = "01_SE100_26CS500190"

try:
    os.mkdir(name+"/")
except:
    "directory exists"

# read the sequence fasta file
sequence = SeqIO.read(open(name+".fasta"), "fasta")

#if len(sequence) != 29903:
#    raise ValueError(f"Unexpected length of sequence, please align to reference using Nextclade.")

# read the iVar variants table
iVar = pd.read_table(name + ".tsv")

# filter variants with PASS == TRUE
df1 = iVar[iVar["FILTER"] == "PASS"]

# drop positions with indel variants
df1 = df1[df1['ALT'].str.len() <= 1]

# drop positions with minor variants less than 5%
df2 = df1[(df1['ALT_FREQ']<0.95) & (df1['ALT_FREQ']>0.05) ]

#do not resolve if exactly 50%
df2 = df2[df2['ALT_FREQ']!=0.5]

#check if there are two mutations on same position
counts = df2['POS'].value_counts()

# Create a new column 'counts' in the original DataFrame
df2['counts'] = df2['POS'].map(counts)

# create  dataframe for minor variant
minor_df = df2.loc[((df2['counts']==2) & (df2['ALT_FREQ']<0.5) | (df2['counts']==1))]

n= minor_df.shape[0]
i = 0
minor_list = []

minor_list = list(
    zip(
        minor_df["POS"],
        np.where(minor_df["ALT_FREQ"] < 0.5, minor_df["ALT"], minor_df["REF"])
    )
)

minor_df = pd.DataFrame(minor_list)
minor_df.columns=['POS','minor']

# create  dataframe for major variant
major_df = df2.loc[((df2['counts']==2) & (df2['ALT_FREQ']>0.5) | (df2['counts']==1))]

n= major_df.shape[0]
i = 0
major_list = []

major_list = list(
    zip(
        major_df["POS"],
        np.where(major_df["ALT_FREQ"] > 0.5, major_df["ALT"], major_df["REF"])
    )
)

major_df = pd.DataFrame(major_list)
major_df.columns=['POS','major']

#create dataframe with minor and major variant nucleotides
variants_df = minor_df.join(major_df.set_index('POS'), on='POS')

# reconstruct the minor and major variant
n = variants_df.shape[0]
i = 0
minor = sequence
major = sequence

while i < n:
    pos = variants_df.iloc[i,0]
    minor = minor[:pos-1] + variants_df.iloc[i,1] + minor[pos:]
    major = major[:pos-1] + variants_df.iloc[i,2] + major[pos:]
    #print(variants_df.iloc[i,0],variants_df.iloc[i,2])
    i = i + 1

# add label to reconstructed sequences
minor.description = "_minor"
major.description = "_major"

# collect sequences
# sequences = [major, minor,sequence]
sequences = [major, minor]

# output sequences to fasta file
with open(name+"/"+name+"_reconstructed.fasta", "w") as output_file:
    SeqIO.write(sequences, output_file, "fasta")
