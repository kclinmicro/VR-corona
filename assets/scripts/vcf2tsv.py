# Define input vcf-file
name = '01_SE100_26CS500190'
file = name+".vcf"

import pandas as pd

# Read input vcf-file into pandas dataframe, skip comment rows 
df = pd.read_csv(file, skiprows=18,sep="\t")

df = df[df['#CHROM']=='MN908947.3']

# Split the column containing values
to_split = df.columns[9]
df[["GT","REF_DP","REF_RV","REF_QUAL","ALT_DP","ALT_RV","ALT_QUAL","ALT_FREQ","BCSQ"]] = df[to_split].str.split(':',expand=True)

# Split the column containing depth-value
to_split = df.columns[7]
df[["depth","discard_1"]] = df[to_split].str.split(';',expand=True)

# Remove string "DP=" from depth value
df['depth'] = df['depth'].str.replace("DP=","",regex=True)

# Extract columns of interest
to_df2= df.columns[[1,3,4,6,17,19]]
df2 = df[to_df2]

df2 = df2[df2['REF'].apply(lambda x: len(x) <= 1)]

df2 = df2[df2['ALT'].apply(lambda x: len(x) <= 1)]

# Export columns of interest to tsv-file
df2.to_csv(name+".tsv",sep="\t",index=False)


