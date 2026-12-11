# AraDiv guided practice data

These two compact CSVs are a reproducible practice subset from the AraDiv dataset. They can be loaded in the app with **Load AraDiv practice data** when the page is served over HTTP (including GitHub Pages), or downloaded and uploaded separately.

## What is included

- `aradiv_spectra_practice.csv`: 160 plant spectra with 2,151 bands from 350–2,500 nm. Wavelengths are numeric CSV headers in nanometers.
- `aradiv_traits_practice.csv`: one row per matching plant, with `leaf_nitrogen_pct` as the response and `accession_group` as the repeated-accession grouping column.
- The 160 plants represent 80 accessions, with two plants per accession. Accessions were sampled reproducibly from quintiles of group mean leaf nitrogen, using seed 2026.

Use `verbatimOccurrenceID` as the sample ID. For the first practice run, select `accession_group`, use repeated 5-fold CV, and keep raw reflectance. Try SNV or mean centering as a comparison, and record the change in your run manifest.

## Important interpretation context

AraDiv provides functional traits and leaf NIRS reflectance for *Arabidopsis thaliana* plants grown in a common garden. In the published dataset, leaf nitrogen content per leaf dry mass was itself predicted using an existing NIRS model. This example is useful for practicing file alignment, grouped validation, and result inspection. It is not an independent validation of leaf chemistry and does not show transfer to other species, sites, instruments, or acquisition settings.

## Provenance and license

Source data: Przybylska, M. S. et al. (2023). “AraDiv: a dataset of functional traits and leaf hyperspectral reflectance of *Arabidopsis thaliana*.” *Scientific Data* 10, 314. [Paper](https://doi.org/10.1038/s41597-023-02189-w) · [Data repository](https://doi.org/10.48579/PRO/SW1OQD).

The repository record declares CC BY 4.0. These adapted practice files are shared under CC BY 4.0 with attribution to the dataset and paper. The source records are tab separated and encode decimals with commas; `tools/prepare_aradiv_practice.py` converts them to UTF-8 CSV, converts decimal commas to decimal points, selects the leaf nitrogen trait, and creates the reproducible practice subset.

To regenerate the files, download `nirs_datarecord.txt` and `phenotypic_datarecord.txt` from the repository and run:

```bash
python3 tools/prepare_aradiv_practice.py \
  --spectra /path/to/nirs_datarecord.txt \
  --traits /path/to/phenotypic_datarecord.txt
```
