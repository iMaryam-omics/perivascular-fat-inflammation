"""Download the public files used in this pilot into data/."""
from pathlib import Path
from urllib.request import urlretrieve

FILES = {
    "GSE152326_series_matrix.txt.gz":
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE152nnn/GSE152326/matrix/GSE152326_series_matrix.txt.gz",
    "Homo_sapiens.gene_info.gz":
        "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz",
}

out = Path("data"); out.mkdir(exist_ok=True)
for name, url in FILES.items():
    if not (out / name).exists():
        print("downloading", name)
        urlretrieve(url, out / name)
print("done")
