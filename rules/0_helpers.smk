import re

# Local file names of the Pallares data (the keys of config["urls"]["pallares"];
# the values are the file names on Edmond)
def pallares_files():
    return [f for f in config["urls"]["pallares"] if f not in ("doi", "api")]

# All files of the download step
def download_files():
    return ["data/initial/dgrp/geneexpression.txt",
            "data/initial/dgrp/genes.tsv"] + \
           expand("data/initial/dgrp/genotypes.{ext}", ext = plinkextensions) + \
           expand("data/initial/pallares/{file}", file = pallares_files())
