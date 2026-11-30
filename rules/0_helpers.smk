import re

# Pallares datasets (one per tissue) downloaded from Edmond
PALLARES = ["pallares_body", "pallares_head"]

# Local file names of a Pallares dataset (the keys of config["urls"][dataset];
# the values are the file names on Edmond)
def pallares_files(dataset):
    return list(config["urls"][dataset])

# All files of the download step
def download_files():
    files = ["data/initial/dgrp/geneexpression.txt",
             "data/initial/dgrp/genes.tsv"]
    files += expand("data/initial/dgrp/genotypes.{ext}", ext = plinkextensions)
    for dataset in PALLARES:
        files += expand("data/initial/{dataset}/{file}", dataset = dataset, file = pallares_files(dataset))
    return files
