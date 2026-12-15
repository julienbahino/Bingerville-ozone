# Bingerville Ozone — analysis code v0.2.0

Data creator: Julien Bahino (UFHB/LASMES, DACCIWA). The dataset is a separate Zenodo raw-data deposit, published on 15 December 2026 (version 1.0.0); the version-specific DOI is https://doi.org/10.5281/zenodo.25246441. The all-versions DOI is https://doi.org/10.5281/zenodo.25246440. The data licence CC BY 4.0 does not automatically license this software; no public code licence has been selected. Do not publish this repository before confirming software rights and intended licence.

Install dependencies with `pip install -r requirements.txt`. Extract the Zenodo dataset ZIP locally, then use:

```bash
python analyse_ozone.py /path/to/extracted_dataset --out results --dpi 600
```

The default dataset DOI is `10.5281/zenodo.25246441`; override it with `--dataset-doi` for another version. The program reads original Brt ZIP archives recursively, without changing them. It reproduces the provisional screening and plots from analysis v0.2.0; the DOI option only changes figure attribution. The updated code has been syntax-checked but not fully rerun. It is not a metrological validation pipeline. Keep data and derived results out of Git; consult the dataset documentation for limitations. Do not interpret candidate MDA8 as regulatory compliance. For methods, see the v0.2.0 audit documentation retained by the custodian.
