# Bingerville Ozone — Analysis Software v0.2.0

Reproducible Python tools for ground-level ozone data processing, quality screening, statistical analysis and scientific visualization in Bingerville, Abidjan, Côte d'Ivoire.

## Author and affiliation

Julien Bahino  
Université Félix Houphouët-Boigny (UFHB)  
Laboratoire des Sciences de la Matière, de l'Environnement et de l'Énergie (LASMES)  
Côte d'Ivoire

## Associated scientific dataset

The original ozone observations were collected during the DACCIWA programme using a Thermo Scientific Model 49i ozone analyser.

- Measurement period: 13 December 2015 – 16 February 2016.
- Nominal temporal resolution: 10 seconds.
- Concentration unit: ppb.
- Time zone: UTC+0.
- Raw observations: 358,529.
- Instrument diagnostic records: 12,088.
- Dataset version: 1.0.0.
- Publication date: 15 December 2026.

**Dataset DOI:** https://doi.org/10.5281/zenodo.25246441

**All versions:** https://doi.org/10.5281/zenodo.25246440

## Installation

Install the required Python dependencies:

`pip install -r requirements.txt`

## Usage

Download and extract the associated dataset from Zenodo.

Run the analysis pipeline:

`python analyse_ozone.py /path/to/extracted_dataset --out results --dpi 600`

The default dataset DOI can be overridden using the `--dataset-doi` option.

## Scientific capabilities

- Raw data inventory and integrity verification.
- Temporal resolution and data completeness assessment.
- Instrument diagnostic and event analysis.
- Exploratory quality screening.
- Quality-control sensitivity analysis.
- Temporal aggregation and descriptive statistics.
- Diurnal, daily and monthly ozone variability.
- Exploratory maximum daily eight-hour average (MDA8).
- Reproducible scientific figures in PNG, PDF and SVG formats.

## Scientific limitations

The software implements exploratory quality-screening procedures rather than definitive metrological validation.

The DOI-enabled software was successfully tested on the complete Zenodo dataset, reproducing the numerical results and generating all 13 scientific figures in PNG, PDF and SVG formats.
Users should consider incomplete temporal coverage, instrument alarms and the limitations of the available calibration documentation. Exploratory MDA8 values should not be interpreted as evidence of regulatory compliance.

Original instrumental files remain unchanged.

## Licensing

The software is released under the MIT License.

Copyright (c) 2026 Julien Bahino.

The associated scientific dataset is independently distributed under the Creative Commons Attribution 4.0 International License (CC BY 4.0).

## Citation

Bahino, J. (2026). Ground-level ozone observations at Bingerville, Abidjan, Côte d'Ivoire (December 2015–February 2016): High-resolution measurements and instrument diagnostics (Version 1.0.0) [Data set]. Zenodo. https://doi.org/10.5281/zenodo.25246441

Please cite both the original dataset and the software when reproducing or extending this research.

## Acknowledgements

DACCIWA programme, Université Félix Houphouët-Boigny and LASMES.
