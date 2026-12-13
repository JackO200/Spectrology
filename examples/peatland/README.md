# Peatland species comparison sample

This compact Spectrology sample is derived from the raw vascular-plant spectra in Salko et al. (2024), [“Spectral properties of 16 peatland plant species and litter”](https://doi.org/10.17632/kg7627wgp6.1), Mendeley Data V1. The dataset is licensed [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

## Included rows

- 144 leaf spectra: nine samples for each of 16 vascular-plant classes.
- Adaxial-side reflectance measurements (`Side = Adaxial`, `Quantity = R`) only, to keep the comparison on one measurement type.
- 40 wavelength columns from 350 to 2,300 nm at 50 nm intervals, sampled from the supplied raw source spectra. The 2,311–2,500 nm tail is omitted because the raw file contains extreme outliers there that dominate the mean spectrum and PCA.
- Site, country, date, side, quantity, source species label, and original sample ID retained as metadata.
- `Record_ID` is `Site::Sample_ID`; this composite key is unique for the selected records. `Sample_ID` alone is not used as the record key.

The source CSV has two citation/description rows before its header. The preparation script skips those rows and keeps the documented data columns. In the source CSV, `Vaccinum_uliginosum` is used as a species label; the compact sample displays it as *Vaccinium uliginosum*, following the species list in `Data_description.pdf`, and preserves the original spelling in `Source_Species`.

The comparison demo assigns six samples per species to the reference set and three interleaved samples per species to the held-out set. This split is for demonstrating the UI and classification methods; it is not a benchmark of independent generalization. Each species in this subset was sampled at only one site, so species and site are confounded. Separation may reflect site differences as well as species, and this sample cannot establish species-level transfer across sites. The main workbench also loads all 144 rows for grouped spectra, PCA, band separation, and cross-validated PLS-DA.

## Rebuild

Download the Mendeley file `Reflectance_and_transmittance_spectra_of_16_peatland_vascular_plant_species_raw.csv`, then run:

```bash
python3 tools/prepare_peatland_demo.py \
  /path/to/Reflectance_and_transmittance_spectra_of_16_peatland_vascular_plant_species_raw.csv \
  examples/peatland/peatland-species-demo-data.js
```

Citation: Salko, S.-S., Hovi, A., Burdun, I., Juola, J., & Rautiainen, M. (2024). *Spectral properties of 16 peatland plant species and litter*. Mendeley Data, V1. https://doi.org/10.17632/kg7627wgp6.1
