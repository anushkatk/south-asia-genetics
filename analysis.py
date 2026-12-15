# Calculates the percentages shown on the final map.
# In Colab, upload gwas-catalog-ancestry.tsv first.
import pandas as pd

# Published sample counts
genomes = {"South Asian": 489, "European": 503, "East Asian": 504,
           "African": 661, "Latin American": 347, "Middle Eastern": 0}
genomes_total = 2504
gnomad = {"South Asian": 45546, "European": 590031 + 32026, "East Asian": 22448,
          "African": 37545, "Latin American": 30019, "Middle Eastern": 3031}
gnomad_total = 807162

# GWAS Catalog. One paper can list the same people many times, so keep the
# largest count for each paper, stage and ancestry. This is an estimate.
a = pd.read_csv("gwas-catalog-ancestry.tsv", sep="\t", low_memory=False)
N = "NUMBER OF INDIVDUALS"  # spelled this way in the file
A = "BROAD ANCESTRAL CATEGORY"
df = a.groupby(["PUBMEDID", "STAGE", A], dropna=False)[N].max().reset_index()
total = df[N].sum()
ancestry = df[A].fillna("")

def share(label):
    return 100 * df.loc[ancestry == label, N].sum() / total

middle_east = (ancestry.str.startswith("Greater Middle Eastern")
               & ~ancestry.str.contains("), ", regex=False))
gwas = {
    "South Asian": share("South Asian"),
    "European": share("European"),
    "East Asian": share("East Asian"),
    "African": sum(share(x) for x in ["African American or Afro-Caribbean",
                                      "African unspecified", "Sub-Saharan African"]),
    "Latin American": share("Hispanic or Latin American"),
    "Middle Eastern": 100 * df.loc[middle_east, N].sum() / total,
}

results = pd.DataFrame({
    "1000 Genomes %": {k: 100 * v / genomes_total for k, v in genomes.items()},
    "gnomAD %": {k: 100 * v / gnomad_total for k, v in gnomad.items()},
    "GWAS Catalog %": gwas,
}).round(2)
print(results)
results.to_csv("results.csv")
