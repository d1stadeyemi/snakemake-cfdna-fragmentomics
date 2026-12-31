"""Sex, age, stage and DNA yield per person from the supplementary tables of
Cristiano et al. 2019 (Excel) as TSV.  clinical_table.py IN.xlsx OUT.tsv"""
import sys

import pandas as pd

COLUMNS = {"Patient": "donor", "Sample Type": "sample_type", "Gender": "sex", "Age at Diagnosis": "age",
           "Stage": "stage", "cfDNA Extracted (ng/ml)": "dna_per_ml"}

source, target = sys.argv[1:]
table = pd.read_excel(source, sheet_name="1", header=1)
table.columns = [str(c).strip() for c in table.columns]
table = table[list(COLUMNS)].rename(columns=COLUMNS)
table = table[table["donor"].astype(str).str.match(r"^CG[A-Z]+\d+$")]
for c in ("age", "dna_per_ml"):
    table[c] = pd.to_numeric(table[c], errors="coerce")
table["stage"] = table["stage"].astype(str).str.strip().replace("nan", "NA")
# Table 5 lists the pilot group, which was sequenced deeper than all others.
pilot = pd.read_excel(source, sheet_name="5", header=1)["Patient"].astype(str)
table["pilot"] = table["donor"].isin(set(pilot))
# Some healthy donors were prepared twice; the first row is kept, and "rows"
# says how many there were.
table["rows"] = table.groupby("donor")["donor"].transform("size")
clash = table.groupby("donor")["sex"].nunique().gt(1)
if clash.any():
    sys.exit(f"different sex on rows of the same donor: {clash.index[clash].tolist()}")
table = table.drop_duplicates("donor")
table.to_csv(target, sep="\t", index=False, na_rep="NA")
print(f"{len(table)} people, {table['pilot'].sum()} in the pilot group, {(table['rows'] > 1).sum()} prepared twice")
