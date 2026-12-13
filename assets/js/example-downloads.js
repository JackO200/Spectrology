/*
 * Guided-example data downloader.
 *
 * Starts downloads for Spectrology's bundled compact samples and the public files
 * used by supported full-data workflows. Files come directly from their
 * source repositories; the Dryad archive and user-provided scene/trait files
 * are intentionally omitted. This page is shared by browser and Local users.
 */
(() => {
  const button = document.getElementById('downloadAllExampleData');
  const status = document.getElementById('downloadAllExampleStatus');
  if (!button || !status) return;

  const downloads = [
    {
      label: 'Compact Spectrology examples',
      url: 'examples/downloads/spectrology-example-data.zip'
    },
    {
      label: 'GreenHyperSpectra labeled reference (183 MB)',
      url: 'https://huggingface.co/datasets/Avatarr05/GreenHyperSpectra/resolve/main/labeled_all/all.csv?download=true'
    },
    {
      label: 'PFTC6 Norway handheld spectra',
      url: 'https://osf.io/xek87/download'
    },
    {
      label: 'PFTC6 Norway morphological traits',
      url: 'https://osf.io/z4brx/download'
    },
    {
      label: 'PFTC6 Norway chemical traits',
      url: 'https://osf.io/g7625/download'
    },
    {
      label: 'Public Tanager orthorectified scene (922 MB)',
      url: 'https://storage.googleapis.com/open-cogs/planet-stac/tanager1-release2-core-imagery/ortho_sr_hdf5/20250301_143913_32_4001_ortho_sr_hdf5.h5'
    }
  ];

  /** Trigger one direct file download from its bundled or source URL. */
  function startDownload(item) {
    const link = document.createElement('a');
    link.href = item.url;
    link.download = '';
    link.style.display = 'none';
    document.body.append(link);
    link.click();
    link.remove();
  }

  /** Start the full supported data set and explain browser download prompts. */
  function downloadAll() {
    button.disabled = true;
    status.textContent = `Starting ${downloads.length} downloads: bundled samples, GreenHyperSpectra (183 MB), three Norway tables, and the public Tanager scene (922 MB). Allow multiple downloads if your browser asks; the full set is about 1.1 GB.`;
    downloads.forEach(startDownload);
    button.disabled = false;
    status.textContent = 'Download requests sent as separate files. Use the supplied Indonesia Tanager scene instead of the public sample if you already have it. Dryad and user-provided spectra/trait files are excluded.';
  }

  button.addEventListener('click', downloadAll);
})();
