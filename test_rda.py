import pyreadr
import os

DATA_DIR = 'data'
for fname in os.listdir(DATA_DIR):
    if fname.endswith('.rda'):
        result = pyreadr.read_r(os.path.join(DATA_DIR, fname))
        print(f"Contents of {fname}:")
        for key in result.keys():
            print(f"  Variable: {key}")
            print(result[key])
