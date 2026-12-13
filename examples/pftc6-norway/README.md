# PFTC6 Norway guided practice

This example uses the public PFTC6 data from western Norway described by Vandvik et al. (2025). The study combines plant functional traits and ecological measurements from an elevation gradient, a global change experiment, and warming experiments. The handheld hyperspectral readings linked here were collected on the Elevation Gradient; the trait tables cover the Elevation Gradient and Global Change Experiment.

## Source files

Download the authors' cleaned files from the PFTC6 OSF project:

- [Elevation Gradient handheld hyperspectral readings](https://osf.io/xek87/download) (OSF file `xek87`; 577 readings from 12 species)
- [Elevation Gradient / Global Change Experiment morphological traits](https://osf.io/z4brx/download) (OSF file `z4brx`)
- [Elevation Gradient / Global Change Experiment chemical traits](https://osf.io/g7625/download) (OSF file `g7625`)
- [Complete OSF project](https://doi.org/10.17605/OSF.IO/FCBW4)
- [Data descriptor](https://doi.org/10.1038/s41597-025-05509-4)

The data paper reports CC BY licensing. Cite the data paper and dataset when reusing the files. These source files are hosted on OSF and are not mirrored in this repository.

## Prepare an analysis pair

1. Download the hyperspectral file and one trait file relevant to your question.
2. Inspect the column names, data dictionary, sample keys, flags, and notes in both source files.
3. Upload both files in the app. Select an identifier present in both tables. Confirm the matched and unmatched counts before interpreting a model. Do not match records using species name alone: multiple individuals can belong to one species.
4. Choose a grouping variable such as site or plot only when it is present in the matched data and reflects the population or spatial transfer you want to evaluate. Otherwise choose an appropriate independent validation design in a researcher-managed workflow.
5. Resolve pooled chemical samples, repeated measurements, and any long-form trait layout before fitting. The app expects one row per matched sample and numeric response columns.

The hyperspectral and trait datasets have linked but not necessarily identical sampling coverage. Confirm that rows refer to the same sampled individuals before modeling. A successful join does not by itself establish that validation is independent or that a model transfers to other sites, species, instruments, or experiments.

## In-app sample

The guided examples link to a compact reference-classification demo generated from the handheld spectra file (`xek87`). It contains 24 source spectra from four species and 36 wavelength columns sampled across the measured axis. Six spectra per species are selected at regular intervals through that species' source rows; four are references and two are held out for the demo. The page can load the data directly in the browser or in Spectrology's local launcher, without an OSF download step.

This is a spectral classification walkthrough. The separate PFTC6 trait tables do not contain matching individual sample keys for these handheld spectra, so this subset is not a paired PLSR spectra-to-traits example and must not be presented as one. The small subset is derived from the authors' public data and retains the study citation below.

## Citation

Vandvik, V., Halbritter, A. H., Macias-Fauria, M., et al. (2025). Plant traits and associated ecological data from global change experiments and climate gradients in Norway. *Scientific Data*, 12, 1477. https://doi.org/10.1038/s41597-025-05509-4
