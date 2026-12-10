import re

# Local file names of a Pallares dataset (the keys of config["urls"][dataset];
# the values are the file names on Edmond)
def pallares_files(dataset):
    return list(config["urls"][dataset])

# Marker chromosomes of a dataset, comma-separated: with the X chromosome when all
# flies of the dataset are female (config: female_only)
def marker_chromosomes(dataset):
    key = "chromosomes_female" if dataset in config["female_only"] else "chromosomes"
    return config["filters"][key]

# All files of the download step
def download_files():
    files = ["data/initial/dgrp/geneexpression.txt",
             "data/initial/dgrp/genes.tsv"]
    files += expand("data/initial/dgrp/genotypes.{ext}", ext = plinkextensions)
    for dataset in PALLARES:
        files += expand("data/initial/{dataset}/{file}", dataset = dataset, file = pallares_files(dataset))
        files.append(f"data/initial/{dataset}/genes.tsv")
    return files
