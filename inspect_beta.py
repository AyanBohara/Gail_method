import pyreadr
result = pyreadr.read_r('data/BrCa_beta.rda')
for key in result.keys():
    print(f"Variable: {key}")
    print(result[key].index)
    print(result[key].columns)
    print(result[key].head())
