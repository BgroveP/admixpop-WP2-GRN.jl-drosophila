import re

# Local file names of the Pallares data (the keys of config["urls"]["pallares"];
# the values are the file names on Edmond)
def pallares_files():
    return [f for f in config["urls"]["pallares"] if f not in ("doi", "api")]
